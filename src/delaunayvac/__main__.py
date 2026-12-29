"""Command line: delaunayvac DUMP --lattice bcc [--method delaunay|sba]"""
import argparse
import json
import os
import sys

from . import METHODS, __version__, find_dump
from .io import write_csv


def main(argv=None):
    ap = argparse.ArgumentParser(prog="delaunayvac", description="Vacancies of a bcc or fcc crystal in one LAMMPS dump, without a reference configuration.")
    ap.add_argument("dump", help="text dump: one frame, orthogonal periodic box, columns x y z (Angstrom)")
    ap.add_argument("--lattice", required=True, choices=("bcc", "fcc"))
    ap.add_argument("--a0", type=float, help="approximate lattice parameter (Angstrom); default, from the volume per atom")
    ap.add_argument("--method", default="delaunay", choices=METHODS, help="delaunay (default), or sba, Site Balance Analysis: it numbers the whole crystal, or "
                    "around each hole if it finds that the crystal flowed")
    ap.add_argument("--out", help="CSV file for the sites; it must not exist")
    ap.add_argument("--json", action="store_true", help="print the result as JSON")
    ap.add_argument("--version", action="version", version=__version__)
    a = ap.parse_args(argv)
    if a.out and os.path.exists(a.out):  # before the calculation
        sys.exit(f"delaunayvac: {a.out} exists")
    try:
        r = find_dump(a.dump, a.lattice, a.a0, a.method)
        if a.out:
            write_csv(a.out, r)
    except (ValueError, OSError) as e:
        sys.exit(f"delaunayvac: {e}")
    if a.json:
        print(json.dumps(dict(version=__version__, method=r.method, mode=r.mode, status=r.status, n_vacancies=len(r.vacancies), n_doubtful=len(r.doubtful),
                              size_histogram=r.size_histogram, support=r.support, a0=r.a0, scale=r.scale.tolist(), warnings=r.warnings,
                              vacancies=r.vacancies.tolist(), clusters=r.clusters.tolist(), doubtful=r.doubtful.tolist())))
        return
    print(f"vacancies  {len(r.vacancies)}" + (f"  (and {len(r.doubtful)} doubtful sites)" if len(r.doubtful) else ""))
    print(f"method     {r.method}" + (f", {r.mode} mode" if r.mode else "") + f"\nstatus     {r.status}")
    print("clusters   " + (", ".join(f"{n} of size {s}" for s, n in r.size_histogram.items()) or "none"))
    for q in r.warnings:
        print("warning    " + q)


if __name__ == "__main__":
    main()
