"""
Graph attention network (GATv2) used to learn cell embeddings for the
SDN and sSDN steps.

Usage:
    python gat/gatconv.py config/params_SDN.json
    python gat/gatconv.py config/params_sSDN.json

Inputs (paths given in the JSON file, relative to the folder you run from):
    adj_list_file  CSV with columns `from`, `to` (cell IDs); every undirected
                   edge listed in both directions (R/01_build_spatial_graph.R)
    features_file  CSV, first column = cell ID, remaining columns = binary node
                   features (R/02_... for SDN, R/06_... for sSDN)

Outputs (in `outdir`, file names start with
<outprefix>-<hidden>hidden-<output>output-<heads>head-<layers>layer-<sampling>sample-<epochs>epoch):
    -embedding-bayes<n>.csv   cells x output_features embedding (no header)
    -barcodes.csv             cell IDs, same row order as the embedding
    -loss.csv                 training loss per epoch
    -model.pt                 trained model (state_dict)
    -attention_weights.csv    last-layer attention per edge (from, to, weight;
                              mean over heads; row/column indices are 0-based
                              positions in -barcodes.csv)
    -seconds.txt, -log.txt

Model and training (published settings in config/*.json):
  * `num_layers` GATv2Conv layers. Hidden layers have `hidden_features`
    channels per head and concatenate heads; the last layer outputs
    `output_features` channels and averages heads. LeakyReLU + dropout(0.25)
    between layers, dropout(0.25) on attention coefficients. No self-loops, so
    a cell's embedding is built only from its neighbours' features.
  * Unsupervised GraphSAGE-style objective (Hamilton et al. 2017): for each
    target cell, a positive cell is drawn uniformly from its 1-hop neighbours
    (random walk of length 1) and a negative cell uniformly from all cells;
    loss = -log sigmoid(z_t . z_pos) - log sigmoid(-z_t . z_neg).
  * Mini-batches of `batch_size` target cells; for message passing, `sampling`
    neighbours are sampled per cell per layer (PyG NeighborSampler).
  * Adam, learning rate `lr`, StepLR decay by `lr_gamma` after epochs/2.
  * After training, embeddings for all cells are computed with the full graph
    (all neighbours). As in the published runs, this pass is made with the
    model still in training mode, i.e. dropout is active (Monte-Carlo dropout)
    and the embedding is the mean over `n_inference_iters` passes (1 in the
    publication). Set "mc_dropout_inference": 0 for a deterministic pass.

Differences from the script used for the published runs (behaviour unchanged):
  * fixed a duplicated input-parsing block that made the cleaned copy fail;
  * edges whose end points are absent from the feature table are dropped
    (and counted in the log) instead of raising an error;
  * a `seed` parameter seeds Python, NumPy and PyTorch. The published runs
    seeded only Python's `random`, so a retrain gives embeddings that differ
    from the deposited ones; use the deposited embeddings to reproduce the
    published SDN/sSDN labels exactly;
  * the model is saved as a state_dict; paths are read from the JSON file.

Software used for the published runs: Python 3.10, CUDA 11.3 / cuDNN 8.2.1,
PyTorch + PyTorch Geometric (GATv2Conv, NeighborSampler) + torch_cluster.
"""
import argparse
import json
import logging
import os
import random
import sys
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.optim.lr_scheduler import StepLR
from torch_cluster import random_walk
from torch_geometric.data import Data
from torch_geometric.nn import GATv2Conv

try:  # PyG >= 2.0
    from torch_geometric.loader import NeighborSampler as RawNeighborSampler
except ImportError:  # older PyG (used for the published runs)
    from torch_geometric.data import NeighborSampler as RawNeighborSampler

try:
    from tqdm.auto import trange
except ImportError:
    trange = range

DEFAULTS = {
    "seed": 123,
    "n_inference_iters": 1,
    "mc_dropout_inference": 1,
    "lr_step": None,
    "attn_add_self_loops": 0,
    "dropout": 0.25,
    "inference": 0,
    "model_version": None,
}


class NeighborSampler(RawNeighborSampler):
    """Adds one positive (random 1-hop neighbour) and one negative (random cell)
    example per target cell before standard neighbour sampling."""

    def sample(self, batch):
        batch = torch.tensor(batch)
        row, col, _ = self.adj_t.coo()
        pos_batch = random_walk(row, col, batch, walk_length=1, coalesced=False)[:, 1]
        neg_batch = torch.randint(0, self.adj_t.size(1), (batch.numel(),), dtype=torch.long)
        batch = torch.cat([batch, pos_batch, neg_batch], dim=0)
        return super().sample(batch)


class GAT(nn.Module):
    def __init__(self, in_channels, hidden_channels, output_channels, heads,
                 num_layers, self_loops, dropout=0.25):
        super().__init__()
        self.num_layers = num_layers
        self.dropout = dropout
        self.convs = nn.ModuleList()
        for i in range(num_layers):
            last = i == num_layers - 1
            self.convs.append(GATv2Conv(
                in_channels=in_channels if i == 0 else hidden_channels * heads,
                out_channels=output_channels if last else hidden_channels,
                heads=heads,
                concat=not last,           # concatenate heads except in the last layer
                add_self_loops=bool(self_loops),
                dropout=dropout))          # dropout on attention coefficients

    def forward(self, x, adjs):
        """Mini-batch forward pass on sampled bipartite blocks (training)."""
        for i, (edge_index, _, size) in enumerate(adjs):
            x_target = x[:size[1]]
            x = self.convs[i]((x, x_target), edge_index)
            if i != self.num_layers - 1:
                x = F.leaky_relu(x)
                x = F.dropout(x, p=self.dropout, training=self.training)
        return x

    def full_forward(self, x, edge_index):
        """Forward pass on the full graph; returns last-layer attention."""
        for i, conv in enumerate(self.convs):
            if i != self.num_layers - 1:
                x = conv(x, edge_index)
                x = F.leaky_relu(x)
                x = F.dropout(x, p=self.dropout, training=self.training)
            else:
                x, (edge_index, att) = conv(x, edge_index, return_attention_weights=True)
        return x, (edge_index, att)


def train_epoch(model, x, optimizer, loader, device, num_nodes):
    model.train()
    total = 0.0
    for batch_size, n_id, adjs in loader:
        adjs = [adj.to(device) for adj in adjs]
        optimizer.zero_grad()
        out = model(x[n_id], adjs)
        out, pos_out, neg_out = out.split(out.size(0) // 3, dim=0)
        pos_loss = F.logsigmoid((out * pos_out).sum(-1)).mean()
        neg_loss = F.logsigmoid(-(out * neg_out).sum(-1)).mean()
        loss = -pos_loss - neg_loss
        loss.backward()
        optimizer.step()
        total += float(loss) * out.size(0)
    return total / num_nodes


def load_params(path):
    with open(path) as f:
        p = {**DEFAULTS, **json.load(f)}
    if p["lr_step"] in ("None", "", None):
        p["lr_step"] = None
    return argparse.Namespace(**p)


def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def load_graph(params, logger):
    feats = pd.read_csv(params.features_file, index_col=0, header=0)
    feats.index = feats.index.astype(str)
    # tables written by the original R scripts carry a spurious column "X"
    feats = feats.drop(columns=[c for c in feats.columns if c == "X"])
    adj = pd.read_csv(params.adj_list_file, header=0, usecols=["from", "to"],
                      dtype={"from": str, "to": str})

    # map cell IDs to 0..N-1 in feature-table order
    pos = pd.Series(np.arange(len(feats)), index=feats.index)
    src, dst = adj["from"].map(pos), adj["to"].map(pos)
    keep = src.notna() & dst.notna()
    if (~keep).any():
        logger.info(f"Dropping {int((~keep).sum())} edges with cells absent from the feature table")
    edge_index = torch.tensor(np.vstack([src[keep].to_numpy(), dst[keep].to_numpy()]).astype(np.int64))
    x = torch.tensor(feats.to_numpy(dtype=np.float32))
    return Data(x=x, edge_index=edge_index), feats.index.to_numpy(), list(feats.columns)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("params", help="JSON parameter file")
    ap.add_argument("--seed", type=int, help="override the seed in the JSON file")
    args = ap.parse_args()
    params = load_params(args.params)
    if args.seed is not None:
        params.seed = args.seed

    os.makedirs(params.outdir, exist_ok=True)
    outbase = os.path.join(params.outdir,
                           f"{params.outprefix}-{params.hidden_features}hidden-"
                           f"{params.output_features}output-{params.attention_heads}head-"
                           f"{params.num_layers}layer-{params.sampling}sample-{params.epochs}epoch")

    logger = logging.getLogger("gat")
    logger.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")
    for h in (logging.FileHandler(f"{outbase}-log.txt"), logging.StreamHandler(sys.stdout)):
        h.setFormatter(fmt)
        logger.addHandler(h)

    logger.info("PARAMETERS:")
    for k, v in vars(params).items():
        logger.info(f"\t{k}: {v}")
    logger.info(f"torch {torch.__version__}")

    set_seed(params.seed)
    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")

    data, cell_ids, feature_names = load_graph(params, logger)
    logger.info(f"Num features = {data.num_node_features}")
    logger.info(f"Num nodes = {data.num_nodes}")
    logger.info(f"Num edges (directed) = {data.num_edges}")

    t0 = time.time()
    history = []
    if params.inference:
        logger.info(f"INFERENCE MODE: loading {params.model_version}")
        model = GAT(data.num_node_features, params.hidden_features, params.output_features,
                    params.attention_heads, params.num_layers, params.attn_add_self_loops,
                    params.dropout)
        model.load_state_dict(torch.load(params.model_version, map_location="cpu"))
    else:
        logger.info("TRAINING MODE")
        model = GAT(data.num_node_features, params.hidden_features, params.output_features,
                    params.attention_heads, params.num_layers, params.attn_add_self_loops,
                    params.dropout).to(device)
        optimizer = torch.optim.Adam(model.parameters(), lr=params.lr)
        lr_step = params.lr_step if params.lr_step is not None else int(params.epochs / 2)
        scheduler = StepLR(optimizer, step_size=lr_step, gamma=params.lr_gamma)
        loader = NeighborSampler(data.edge_index, sizes=[params.sampling] * params.num_layers,
                                 batch_size=params.batch_size, shuffle=True,
                                 num_nodes=data.num_nodes)
        x = data.x.to(device)
        for epoch in trange(params.epochs):
            loss = train_epoch(model, x, optimizer, loader, device, data.num_nodes)
            history.append(loss)
            scheduler.step()
            logger.info(f"epoch {epoch + 1}: loss = {loss:.4e}")
        logger.info("Finished training")

    # Embeddings for all cells on the full graph (CPU)
    model = model.to("cpu")
    if params.mc_dropout_inference:
        model.train()   # as in the published runs: dropout active at inference
    else:
        model.eval()
    reps = []
    with torch.no_grad():
        for _ in range(params.n_inference_iters):
            z, (edge_index, att) = model.full_forward(data.x, data.edge_index)
            reps.append(z.numpy())
    embedding = np.mean(reps, axis=0)

    np.savetxt(f"{outbase}-embedding-bayes{params.n_inference_iters}.csv", embedding, delimiter=",")
    pd.Series(cell_ids).to_csv(f"{outbase}-barcodes.csv", index=False, header=False)
    np.savetxt(f"{outbase}-loss.csv", np.asarray(history), delimiter=",")
    if not params.inference:
        torch.save(model.state_dict(), f"{outbase}-model.pt")

    att = att.numpy()
    if att.ndim > 1:
        att = att.mean(axis=1)  # average over heads
    edge_index = edge_index.numpy()
    pd.DataFrame({"from": edge_index[0], "to": edge_index[1], "attention": att}).to_csv(
        f"{outbase}-attention_weights.csv", index=False)

    dt = time.time() - t0
    with open(f"{outbase}-seconds.txt", "w") as f:
        f.write(f"{dt}")
    logger.info(f"{dt:.1f} seconds elapsed. Outputs: {outbase}-*")


if __name__ == "__main__":
    main()
