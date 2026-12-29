# delaunayvac

Vacancies of a bcc or fcc crystal from one MD snapshot. It needs no initial configuration: only the positions, the box and the lattice.

## Install

    pip install git+https://github.com/TiagoBe0/delaunayvac.git

Python 3.10 or later, NumPy and SciPy. (Not on PyPI yet.)

## Use

    delaunayvac dump.file --lattice bcc                            # Delaunay
    delaunayvac dump.file --lattice bcc --method sba               # Site Balance Analysis
    delaunayvac dump.file --lattice bcc --method lsa               # Local Site Analysis
    delaunayvac dump.file --lattice fcc --a0 3.52 --method auto --out sites.csv

    import delaunayvac as dv
    r = dv.find_dump("dump.file", "bcc", method="sba")             # or dv.find(positions, box, "bcc", method="sba")
    len(r.vacancies), r.size_histogram, r.status, r.warnings

Input: LAMMPS text dump with one frame, orthogonal periodic box, columns `x y z` in Angstrom. `--a0` is approximate; by default it comes from the volume per atom.

## Methods

| `--method` | What it does | When |
|---|---|---|
| `delaunay` (default) | finds the holes of the Delaunay tessellation and lays a rigid lattice around each | crystals at rest, thermal, or homogeneously strained |
| `sba` | numbers every site of the crystal by walking its bonds: vacancies minus interstitials is the number of sites minus that of atoms | also displacement waves and high temperature |
| `lsa` | Delaunay holes, each with its own numbered patch that follows the local deformation | crystals that flowed plastically |
| `auto` | `sba`, or `lsa` if the crystal flowed | when you do not know |

`status` says how far to trust the count: `confirmed` (sba, nothing to warn about), `flagged` (read the warnings), `estimate` (lsa) or `unchecked` (delaunay cannot
tell whether it is right: compare with `sba`; it is `flagged` if a cluster is too wide for the box).

## Examples

`examples/` has three simulations with a known number of removed atoms. The counts are those with `--a0 2.8569` (Fe) and `--a0 3.533` (Ni):

| File | Removed | delaunay | sba | lsa | auto |
|---|---|---|---|---|---|
| `fe_300K.dump`: Fe at 300 K, one compact cluster | 20 | 20 | 20 | 20 | 20 |
| `ni_wave.dump`: Ni at 300 K, displaced by a shear wave of 0.5 a0 | 20 | 27 | 20 | 20 | 20 |
| `fe_flowed.dump`: Fe stretched by MD until it flowed | 100 | 108 | 107 | 104 | 104 |

    delaunayvac examples/ni_wave.dump --lattice fcc --a0 3.533 --method sba

In a crystal that flowed no method is exact, the count depends a little on `--a0` (`lsa` gives 106 without it), and the flow itself can create vacancies.

## Limits

- Single bcc or fcc crystals in an orthogonal box, periodic along the three axes. No surfaces, grain boundaries or hcp.
- `delaunay` and `lsa` need the cube axes along the box, and stop with an error if they are not. `sba` does not.
- `delaunay` counts too many when a cluster is wider than about half the box, or so many vacancies touch that they cross it: the result is `flagged`. In one
  cluster of 500 in a larger box it missed one. `sba` was exact in both.
- `lsa` misses vacancies in crystals that are only hot: use `sba` there.

## Tests

    python tests/test_delaunayvac.py

## License

MIT, see `LICENSE`.
