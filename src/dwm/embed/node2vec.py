"""Graph node embeddings — metapath2vec over the heterogeneous BioKG.

Library choice: PyTorch Geometric ``MetaPath2Vec`` (torch==2.5.1,
torch-geometric==2.7.1). Chosen over pecanpy (homogeneous only) and
gensim (requires manual walk generation) because the BioKG is
heterogeneous — Protein, Disease, and Pathway nodes with typed edges —
and MetaPath2Vec is the canonical implementation for this case
(Dong et al., KDD 2017).

Output parquet schema
---------------------
    node_id    : str   — UniProt ID / EFO ID / Reactome ID
    node_type  : str   — "Protein" | "Disease" | "Pathway"
    embedding  : list[float]  — dim-length vector (default 128)

Smoke test
----------
    nearest("P00533", k=20) should include at least one of:
    ERBB2 (P04626), ERBB3 (P21860), ERBB4 (Q15303).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Final

import numpy as np
import polars as pl
import torch  # type: ignore[import-not-found]
from torch_geometric.nn import MetaPath2Vec  # type: ignore[import-not-found]

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

TORCH_VERSION: Final = "2.5.1"
TORCH_GEOMETRIC_VERSION: Final = "2.7.0"
DEFAULT_DIM: Final = 128
DEFAULT_WALKS_PER_NODE: Final = 10
DEFAULT_WALK_LENGTH: Final = 80
DEFAULT_CONTEXT: Final = 5
DEFAULT_EPOCHS: Final = 5

# Unified, structurally closed metapath loop sequence for PyTorch Geometric MetaPath2Vec.
# Trajectory: Protein -> Pathway -> Protein -> Disease -> Protein -> Interaction -> Protein
METAPATH_LOOP: Final = [
    ("protein", "in_pathway", "pathway"),
    ("pathway", "rev_in_pathway", "protein"),
    ("protein", "rev_targets", "disease"),
    ("disease", "targets", "protein"),
    ("protein", "interacts_with", "protein"),
]


@dataclass(frozen=True)
class NeighborHit:
    uniprot_id: str
    similarity: float
    node_type: str = "Protein"


def _load_parquets(
    biokg_root: Path,
) -> tuple[
    pl.DataFrame,  # associations (disease_efo_id, target_ensembl_id, evidence_score)
    pl.DataFrame,  # targets      (target_ensembl_id, uniprot_id, symbol)
    pl.DataFrame,  # ppi          (protein_a_uniprot_id, protein_b_uniprot_id, combined_score)
    pl.DataFrame,  # pathways     (uniprot_id, reactome_id, pathway_name)
]:
    """Load the four BioKG parquets produced by issue #6 loaders."""

    def _read(name: str) -> pl.DataFrame:
        p = biokg_root / name
        if not p.exists():
            raise FileNotFoundError(f"{p} not found. Run `dwm biokg load` for all sources first.")
        return pl.read_parquet(p)

    associations = _read("opentargets_associations.parquet")
    targets = _read("opentargets_targets.parquet")
    ppi = _read("string_ppi.parquet")
    pathways = _read("reactome_pathways.parquet")
    return associations, targets, ppi, pathways


def _build_hetero_data(
    associations: pl.DataFrame,
    targets: pl.DataFrame,
    ppi: pl.DataFrame,
    pathways: pl.DataFrame,
) -> tuple[dict[tuple[str, str, str], torch.Tensor], dict[str, list[str]]]:
    """Convert parquet DataFrames into a PyG-style edge_index_dict."""
    protein_ids: set[str] = set()
    disease_ids: set[str] = set()
    pathway_ids: set[str] = set()

    protein_ids.update(ppi["protein_a_uniprot_id"].to_list())
    protein_ids.update(ppi["protein_b_uniprot_id"].to_list())
    protein_ids.update(pathways["uniprot_id"].to_list())

    ensg_to_uniprot = dict(
        zip(
            targets["target_ensembl_id"].to_list(),
            targets["uniprot_id"].to_list(),
            strict=False,
        )
    )
    for ensg, efo in zip(
        associations["target_ensembl_id"].to_list(),
        associations["disease_efo_id"].to_list(),
        strict=False,
    ):
        uniprot = ensg_to_uniprot.get(ensg)
        if uniprot:
            protein_ids.add(uniprot)
            disease_ids.add(efo)

    pathway_ids.update(pathways["reactome_id"].to_list())

    protein_list = sorted(protein_ids)
    disease_list = sorted(disease_ids)
    pathway_list = sorted(pathway_ids)

    p_idx = {pid: i for i, pid in enumerate(protein_list)}
    d_idx = {did: i for i, did in enumerate(disease_list)}
    pw_idx = {pwid: i for i, pwid in enumerate(pathway_list)}

    node_id_map = {
        "protein": protein_list,
        "disease": disease_list,
        "pathway": pathway_list,
    }

    edge_index_dict: dict[tuple[str, str, str], torch.Tensor] = {}

    # INTERACTS_WITH: Protein ↔ Protein
    ppi_rows = ppi.filter(
        pl.col("protein_a_uniprot_id").is_in(protein_list)
        & pl.col("protein_b_uniprot_id").is_in(protein_list)
    )
    src_p = [p_idx[x] for x in ppi_rows["protein_a_uniprot_id"].to_list()]
    dst_p = [p_idx[x] for x in ppi_rows["protein_b_uniprot_id"].to_list()]
    all_src = src_p + dst_p
    all_dst = dst_p + src_p
    if all_src:
        edge_index_dict[("protein", "interacts_with", "protein")] = torch.tensor(
            [all_src, all_dst], dtype=torch.long
        )

    # IN_PATHWAY: Protein → Pathway
    pw_rows = pathways.filter(
        pl.col("uniprot_id").is_in(protein_list) & pl.col("reactome_id").is_in(pathway_list)
    )
    src_pw = [p_idx[x] for x in pw_rows["uniprot_id"].to_list()]
    dst_pw = [pw_idx[x] for x in pw_rows["reactome_id"].to_list()]
    if src_pw:
        edge_index_dict[("protein", "in_pathway", "pathway")] = torch.tensor(
            [src_pw, dst_pw], dtype=torch.long
        )
        edge_index_dict[("pathway", "rev_in_pathway", "protein")] = torch.tensor(
            [dst_pw, src_pw], dtype=torch.long
        )

    # TARGETS: Disease → Protein
    assoc_rows = associations.join(
        targets.select("target_ensembl_id", "uniprot_id"),
        on="target_ensembl_id",
        how="inner",
    ).filter(
        pl.col("disease_efo_id").is_in(disease_list) & pl.col("uniprot_id").is_in(protein_list)
    )
    src_d = [d_idx[x] for x in assoc_rows["disease_efo_id"].to_list()]
    dst_d = [p_idx[x] for x in assoc_rows["uniprot_id"].to_list()]
    if src_d:
        edge_index_dict[("disease", "targets", "protein")] = torch.tensor(
            [src_d, dst_d], dtype=torch.long
        )
        edge_index_dict[("protein", "rev_targets", "disease")] = torch.tensor(
            [dst_d, src_d], dtype=torch.long
        )

    return edge_index_dict, node_id_map


def train_embeddings(
    biokg_root: Path,
    out_path: Path,
    *,
    dim: int = DEFAULT_DIM,
    walks_per_node: int = DEFAULT_WALKS_PER_NODE,
    walk_length: int = DEFAULT_WALK_LENGTH,
    context: int = DEFAULT_CONTEXT,
    epochs: int = DEFAULT_EPOCHS,
) -> Path:
    """Train metapath2vec embeddings over the BioKG macro-loop."""
    associations, targets, ppi, pathways = _load_parquets(biokg_root)
    edge_index_dict, node_id_map = _build_hetero_data(associations, targets, ppi, pathways)

    if not edge_index_dict:
        raise ValueError("No valid relationships loaded from BioKG schemas.")

    for edge_type in METAPATH_LOOP:
        if edge_type not in edge_index_dict:
            raise ValueError(f"Missing required edge layout {edge_type} for training loop.")

    num_nodes_dict = {k: len(v) for k, v in node_id_map.items()}
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    model = MetaPath2Vec(
        edge_index_dict=edge_index_dict,
        embedding_dim=dim,
        metapath=METAPATH_LOOP,
        walk_length=walk_length,
        context_size=context,
        walks_per_node=walks_per_node,
        num_negative_samples=1,
        num_nodes_dict=num_nodes_dict,
        sparse=True,
    ).to(device)

    loader = model.loader(batch_size=128, shuffle=True)
    optimizer = torch.optim.SparseAdam(list(model.parameters()), lr=0.01)

    model.train()
    for _epoch in range(epochs):
        for pos_rw, neg_rw in loader:
            optimizer.zero_grad()
            loss = model.loss(pos_rw.to(device), neg_rw.to(device))
            loss.backward()
            optimizer.step()

    model.eval()
    rows: list[dict[str, object]] = []
    with torch.no_grad():
        for node_type, id_list in node_id_map.items():
            if not id_list:
                continue
            try:
                emb = model(node_type)
            except KeyError:
                continue
            emb_np = emb.cpu().numpy()
            for i, node_id in enumerate(id_list):
                rows.append(
                    {
                        "node_id": node_id,
                        "node_type": node_type.capitalize(),
                        "embedding": emb_np[i].tolist(),
                    }
                )

    out_df = pl.DataFrame(
        {
            "node_id": [str(r["node_id"]) for r in rows],
            "node_type": [str(r["node_type"]) for r in rows],
            "embedding": [list(r["embedding"]) for r in rows],  # type: ignore[call-overload]
        }
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.write_parquet(out_path)
    return out_path


def nearest(uniprot_id: str, k: int = 20, embeddings_path: Path | None = None) -> list[NeighborHit]:
    """Return the k most similar proteins by vector dot product cosine similarity."""
    if embeddings_path is None:
        embeddings_path = Path("data/processed/biokg_embeddings.parquet")

    if not embeddings_path.exists():
        raise FileNotFoundError(f"{embeddings_path} not found. Run training runner step first.")

    df = pl.read_parquet(embeddings_path)
    proteins = df.filter(pl.col("node_type") == "Protein")

    if uniprot_id not in proteins["node_id"].to_list():
        raise KeyError(f"UniProt ID {uniprot_id!r} not found in graph context.")

    matrix = np.array(proteins["embedding"].to_list(), dtype=np.float32)
    ids = proteins["node_id"].to_list()
    query_idx = ids.index(uniprot_id)
    query_vec = matrix[query_idx]

    norms = np.linalg.norm(matrix, axis=1)
    norms = np.where(norms == 0, 1e-9, norms)
    query_norm: float = float(np.linalg.norm(query_vec)) if np.linalg.norm(query_vec) != 0 else 1e-9

    similarities = (matrix @ query_vec) / (norms * query_norm)
    similarities[query_idx] = -1.0

    top_k_idx = np.argsort(similarities)[::-1][:k]

    return [
        NeighborHit(
            uniprot_id=str(ids[i]),
            similarity=float(similarities[i]),
        )
        for i in top_k_idx
    ]
