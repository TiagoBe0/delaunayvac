"""One call for the three methods.

  delaunay  holes of the Delaunay tessellation and a rigid lattice around each (delaunay.py). The base method
  sba       Site Balance Analysis: numbers all the sites of the crystal, so vacancies minus interstitials is a balance (sba.py)
  lsa       Local Site Analysis: Delaunay holes and a numbered patch around each, for a crystal that flowed (lsa.py)
  auto      sba, or lsa if the crystal flowed

auto starts with `support`: walks once around the box end on the same atom with another number, the period of that axis. In one crystal all give the same
period; where it slipped they differ by Burgers vectors. With most walks (MAJORITY) for one answer it is sba. Fewer do not prove that it flowed: heat makes
walks go wrong, more the longer they are. Then sba is tried if the number of sites is certain, and kept unless it had to take out many pairs (DISORDER).

Units: Angstrom. Orthogonal periodic box. The crystal is scaled to a0 along the axes of the box if its planes are seen there, so homogeneous strain is undone."""
import re
from collections import Counter
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.spatial import cKDTree

from . import delaunay, lsa, sba
from .io import read_dump

METHODS = ("delaunay", "sba", "lsa", "auto")
MAJORITY = 0.5   # support from which auto takes sba at once
DISORDER = 1e-3  # pairs taken out by sba, per atom, up to which auto keeps it when support is low: 5e-4 at most in hot Fe, 2.4e-3 in an alloy that flowed
TURN = 0.15      # largest element of the mean gradient of the bonds, less the identity, in a crystal scaled along its cube axes
PEAK = 0.02      # least Fourier peak of the planes along an axis, per atom: 0.05 or more in crystals that flowed, 0.003 or less in turned ones
NOISE = 5        # and in units of 1 / sqrt(atoms), what atoms without order give
CRYSTAL = 0.5    # lsa: share of atoms with all their bonds below which it says so; 0.68 in the worst frame it was tested on


@dataclass
class Result:
    """vacancies     positions (n, 3) in the coordinates of the input
    doubtful      sites that only lsa gives: they may be vacancies or free volume. Not counted
    clusters      cluster of each vacancy, 0 the largest: sites up to the midpoint of second and third neighbours, in the crystal at rest
    method        delaunay, sba or lsa: the one that gave the answer
    status        confirmed: sba, and nothing to warn about. flagged: see warnings. estimate: lsa. unchecked: delaunay, which cannot tell if it is right (it is flagged if a group of vacancies is too wide for the box)
    support       share of the walks around the box that agree on its periods; None for delaunay
    a0, scale     lattice parameter, and factors that take the crystal to it along each axis"""
    vacancies: np.ndarray
    doubtful: np.ndarray
    clusters: np.ndarray
    method: str
    status: str
    support: float | None
    a0: float
    scale: np.ndarray
    warnings: list

    @property
    def size_histogram(self):
        """{size: number of clusters}"""
        return dict(sorted(Counter(np.bincount(self.clusters).tolist()).items())) if len(self.clusters) else {}


def lattice_a(x, L, a0):
    """Lattice parameter along each axis: maximum of |sum exp(4 pi i x / a)|, the {200} planes, for a in [0.6, 1.4] a0. a0 / 2, a0 / 3... also peak, so
    the largest a with a peak is taken. The scan uses up to 20000 atoms at random: taking one of every m aliases with the order in which they were created."""
    grid, a = np.linspace(0.6, 1.4, 801) * a0, np.empty(3)
    for k in range(3):
        q = x[:, k]
        few = q[np.random.default_rng(0).permutation(len(q))[:20000]]
        S = np.array([np.abs(np.exp(1j * (4 * np.pi / g) * few).sum()) for g in grid])
        peak = np.flatnonzero((S[1:-1] >= S[:-2]) & (S[1:-1] >= S[2:]) & (S[1:-1] >= 0.9 * S.max())) + 1
        g = grid[peak[-1]]
        a[k] = minimize_scalar(lambda t: -np.abs(np.exp(1j * (4 * np.pi / t) * q).sum()), bounds=(g - 0.002 * a0, g + 0.002 * a0), method="bounded",
                               options={"xatol": 1e-6}).x
    return a


def _axis_scale(x, L, a0):
    """Factors that take the crystal to a0 along each axis, and whether its {200} planes are seen along all three. If not, (1, 1, 1)."""
    try:
        a = lattice_a(x, L, a0)
    except IndexError:  # no peak at all
        return np.ones(3), False
    peak = np.abs(np.exp(4j * np.pi * x / a).mean(0))
    return (a0 / a, True) if peak.min() >= max(PEAK, NOISE / np.sqrt(len(x))) else (np.ones(3), False)


def _along_axes(x, L, a0, lattice, crystal):
    """Whether the bonds say that the cube axes are those of the box and the scale is right. Other planes than {200} also give a peak, as {110} at 0.71 a0."""
    (i, j, k, w, _), full = crystal
    e = full[i]
    if not e.any():
        return False
    V = sba._bond_vectors(lattice)[k[e]] * 0.5 * a0
    G = np.linalg.lstsq(V, x[j[e]] - x[i[e]] + w[e] * L, rcond=None)[0].T
    return bool(np.abs(G - np.eye(3)).max() < TURN)


def _moved(text, scale):
    """A warning of sba with its position in the box of the input."""
    return re.sub(r"\[([-\d.e]+), ([-\d.e]+), ([-\d.e]+)\]", lambda m: str((np.array(m.groups(), float) / scale).round(1).tolist()), text)


def _clusters(v, L, a0, lattice):
    if len(v) == 0:
        return np.zeros(0, int)
    third = np.sqrt(2) if lattice == "bcc" else np.sqrt(1.5)
    lab = sba._pieces(v, L, (1 + third) * a0 / 2)
    rank = np.empty(lab.max() + 1, int)
    rank[np.argsort(-np.bincount(lab), kind="stable")] = np.arange(len(rank))
    return rank[lab]


def _torn(centers, L, a0, lattice):
    """Whether a group of holes is so wide that delaunay.local_lattice, which takes the images closest to its first hole, puts linked holes on opposite sides."""
    if len(centers) == 0:
        return False
    c, reach = delaunay._canonical(centers), a0 * delaunay.D1NN_REL[lattice] + delaunay.LINK
    _, first, lab = np.unique(sba._pieces(c, L, reach), return_index=True, return_inverse=True)
    c = c - L * np.round((c - c[first[lab]]) / L)
    pairs = cKDTree(np.mod(c, L), boxsize=L).query_pairs(reach, output_type="ndarray")
    return bool((np.abs(c[pairs[:, 0]] - c[pairs[:, 1]]) > L / 2).any())


def find(positions, box, lattice, a0=None, method="delaunay"):
    """Vacancies of one snapshot, as a Result.

    positions, box  (n, 3) and the three lengths of the periodic box, whose lower corner is the origin
    lattice         bcc or fcc
    a0              approximate lattice parameter; default, from the volume per atom
    method          delaunay, sba, lsa or auto. delaunay and lsa need the cube axes along the box"""
    if method not in METHODS:
        raise ValueError(f"method must be one of {', '.join(METHODS)}, got {method}")
    pos, L = np.asarray(positions, float), np.asarray(box, float)
    sba._checked(pos, L, 1.0 if a0 is None else a0, lattice)  # stops here if the input is not valid
    if a0 is None:
        a0 = float((len(delaunay.BASIS[lattice]) * np.prod(L) / len(pos)) ** (1 / 3))

    def numbered(scale):
        x, box = sba._checked(sba._inbox(pos * scale, L * scale), L * scale, a0, lattice)
        return x, box, sba._crystal(x, box, a0, lattice, None)

    scale, aligned = _axis_scale(sba._inbox(pos, L), L, a0)
    x, box, crystal = numbered(scale)
    if aligned and not _along_axes(x, box, a0, lattice, crystal):
        scale, aligned = np.ones(3), False
        x, box, crystal = numbered(scale)

    def result(found, doubtful, used, status, support, said):
        back = lambda p: sba._inbox(np.reshape(p, (-1, 3)) / scale, L)
        found = back(found)
        lab = _clusters(sba._inbox(found * scale, box), box, a0, lattice)
        return Result(found, back(doubtful), lab, used, status, support, a0, scale, said)

    none, turned = np.zeros((0, 3)), "the cube axes of the crystal are not those of the box, or are not seen"
    if method == "delaunay":
        if not aligned:
            raise ValueError(f"{turned}: delaunay needs them there. If a0 and the lattice are right, try sba")
        centers, _ = delaunay.void_centers_widening(x, box, delaunay.delaunay_threshold(a0, lattice))  # with local_lattice, what delaunay.detect does
        torn = _torn(centers, box, a0, lattice)
        said = ["a group of vacancies is too wide for this box and the count is probably too high: use sba"] if torn else []
        return result(delaunay.local_lattice(x, box, centers, a0, lattice), none, "delaunay", "flagged" if torn else "unchecked", None, said)
    M, support, _, certain = sba.periods(x, box, a0, lattice, *crystal[0][:4])
    support = float(support)
    if M is None:
        raise ValueError("no atom has all its neighbours: a0 or the lattice is wrong, or this is not a crystal")
    r, said, used = None, [], method
    if method == "auto":
        used = "sba" if support > MAJORITY else "lsa"
        if used == "lsa" and certain:
            try:
                r = sba.analyse(x, box, a0, lattice)
            except MemoryError:
                said.append("sba needs more memory than there is, so it was not tried")
            if r is not None and r["certain"] and r["dropped"] <= DISORDER * len(x):
                used = "sba"
    if used == "sba":
        r = sba.analyse(x, box, a0, lattice) if r is None else r
        said = [_moved(q, scale) for q in r["warnings"]]
        status = "confirmed" if r["certain"] and not said else "flagged"
        if not aligned:
            said.append(f"{turned}: strain was not undone before counting")
            status = "flagged"
        return result(r["vacancies"], none, "sba", status, support, said)
    if not aligned:
        raise ValueError(f"{turned}: lsa needs them there" + (", and the crystal is slipped or very disordered, so sba is not safe" if method == "auto" else ""))
    found, doubtful = lsa.analyse(x, box, a0, lattice, crystal)
    said.append("the count is an estimate, not a balance of sites and atoms"
                + (f": the crystal is slipped or very disordered (only {100 * support:.0f} % of the walks around the box agree). If it is only hot, lsa misses"
                   " most vacancies: compare with sba" if method == "auto" else ""))
    if crystal[1].mean() < CRYSTAL:
        said.append(f"only {100 * crystal[1].mean():.0f} % of the atoms have all their neighbours: lsa was never tested on so much disorder")
    return result(found, doubtful, "lsa", "estimate", support, said)


def find_dump(path, lattice, a0=None, method="delaunay"):
    """find() on a LAMMPS text dump with one frame. Positions in the coordinates of the dump."""
    _, lo, L, x = read_dump(path)
    r = find(x - lo, L, lattice, a0, method)
    r.vacancies, r.doubtful = r.vacancies + lo, r.doubtful + lo
    return r
