"""LAMMPS text dumps in, CSV out."""
import csv

import numpy as np


def read_dump(path):
    """Step, lower corner of the box, its lengths and the positions (n, 3) of a dump with one frame. Orthogonal periodic box, columns x y z."""
    with open(path) as f:
        head = [f.readline() for _ in range(9)]
        if not head[0].startswith("ITEM: TIMESTEP") or not head[8].startswith("ITEM: ATOMS"):
            raise ValueError(f"not a LAMMPS text dump: {path}")
        if head[4].split()[3:] != ["pp", "pp", "pp"]:
            raise ValueError(f"only orthogonal, fully periodic boxes (pp pp pp), got: {head[4].strip()}")
        cols = head[8].split()[2:]
        if not {"x", "y", "z"} <= set(cols):
            raise ValueError(f"the dump needs the columns x y z, it has: {' '.join(cols)}")
        step, n = int(head[1]), int(head[3])
        box = np.array([q.split()[:2] for q in head[5:8]], float)
        if n < 1:
            raise ValueError("the dump has no atoms")
        try:
            x = np.loadtxt(f, usecols=[cols.index(q) for q in "xyz"], max_rows=n, ndmin=2, comments=None)
        except ValueError as e:
            raise ValueError(f"broken rows of atoms: {e}") from None
        rest = next((q for q in f if q.strip()), "")
    if rest.startswith("ITEM: TIMESTEP"):
        raise ValueError("the dump has more than one frame: write the one to analyse to its own file")
    if len(x) != n or rest:
        raise ValueError(f"the header says {n} atoms and the dump has {'more' if len(x) == n else len(x)} rows")
    with open(path, "rb") as f:
        f.seek(-1, 2)
        if f.read() != b"\n":
            raise ValueError("the dump is cut: its last row does not end")
    return step, box[:, 0], box[:, 1] - box[:, 0], x


def write_csv(path, r):
    """One row per site: x, y, z, cluster (0 is the largest; empty for a doubtful site), kind. Does not overwrite."""
    with open(path, "x", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x", "y", "z", "cluster", "kind"])
        w.writerows([*(f"{q:.4f}" for q in p), c, "vacancy"] for p, c in zip(r.vacancies, r.clusters))
        w.writerows([*(f"{q:.4f}" for q in p), "", "doubtful"] for p in r.doubtful)
