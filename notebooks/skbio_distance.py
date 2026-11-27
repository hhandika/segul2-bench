"""Pairwise distances per locus with scikit-bio, written like SEGUL's matrices.

Usage: skbio_distance.py <nexus_dir> <output_dir> <model>

Model is one of p, jc69, k2p, tn93. Sites are compared with pairwise deletion
(`shared_by_all=False`). TN93 base frequencies come from the whole alignment.
"""

import sys
from pathlib import Path

import numpy as np
from skbio.alignment import TabularMSA, align_dists
from skbio.sequence import DNA

METRICS = {"p": "pdist", "jc69": "jc69", "k2p": "k2p", "tn93": "tn93"}


def read_nexus(path: Path) -> tuple[list[str], list[str]]:
    """Read a sequential NEXUS matrix. Returns sample IDs and sequences."""
    ids, seqs = [], []
    in_matrix = False
    for line in path.read_text().splitlines():
        line = line.strip()
        if not in_matrix:
            in_matrix = line.lower() == "matrix"
            continue
        if line.startswith(";"):
            break
        if line:
            name, seq = line.split()
            ids.append(name)
            seqs.append(seq)
    return ids, seqs


def locus_distances(path: Path, metric: str) -> tuple[list[str], np.ndarray]:
    """Distance matrix of one locus. Undefined distances are NaN."""
    ids, seqs = read_nexus(path)
    # skbio DNA is uppercase and has no `?`; treat it as a gap.
    msa = TabularMSA([DNA(s.upper().replace("?", "-")) for s in seqs])
    dm = align_dists(msa, metric, shared_by_all=False)
    return ids, dm.data


def write_matrix(path: Path, ids: list[str], data: np.ndarray) -> None:
    """Write a square matrix with 6 decimals and NA for undefined values."""
    with open(path, "w") as out:
        out.write("," + ",".join(ids) + "\n")
        for name, row in zip(ids, data):
            cells = ("NA" if np.isnan(v) else f"{v:.6f}" for v in row)
            out.write(name + "," + ",".join(cells) + "\n")


def main() -> None:
    nexus_dir, out_dir, model = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    out_dir.mkdir(parents=True, exist_ok=True)
    for path in sorted(nexus_dir.glob("*.nex")):
        ids, data = locus_distances(path, METRICS[model])
        write_matrix(out_dir / f"{path.stem}.csv", ids, data)


if __name__ == "__main__":
    main()
