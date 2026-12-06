#!/usr/bin/env python
"""Cut a finite H+Fe cluster from a relaxed periodic cell (replaces the lost cluster_avas.py `cut`).

    python cluster_cut.py <withH.xyz> <noH.xyz> --radius 2.0 --out gb_R2

Selects every Fe within `radius` of H (minimum image), unwraps each one to the image
nearest H, and applies the SAME Fe indices and the SAME lattice shifts to the H-free
structure, so the two clusters differ only by H and by relaxation.
Assumes the H-free file lists Fe in the same order as the H file minus H (true for our
build: H appended last). Writes <out>_H.xyz and <out>_noH.xyz (plain xyz, centred).
"""
import argparse
import numpy as np
from ase import Atoms
from ase.io import read, write

p = argparse.ArgumentParser()
p.add_argument("withH")
p.add_argument("noH")
p.add_argument("--radius", type=float, default=2.0)
p.add_argument("--out", required=True)
a = p.parse_args()

aH, a0 = read(a.withH), read(a.noH)
sym = aH.get_chemical_symbols()
iH = [i for i, s in enumerate(sym) if s == "H"]
assert len(iH) == 1, f"expected exactly one H, got {iH}"
iH = iH[0]
fe = [i for i, s in enumerate(sym) if s == "Fe"]
assert len(a0) == len(fe) and all(s == "Fe" for s in a0.get_chemical_symbols()), \
    "H-free file must hold the same Fe atoms"
assert np.allclose(aH.cell, a0.cell), "cells differ"
# H-free index of Fe atom i in the H file (H appended last, so i maps to rank in `fe`)
rank = {i: k for k, i in enumerate(fe)}

cell = np.array(aH.cell)
inv = np.linalg.inv(cell)
pH = aH.positions[iH]
sel = []
for i in fe:
    d = aH.positions[i] - pH
    n = -np.round(d @ inv)                      # integer lattice shift to nearest image
    dv = d + n @ cell
    r = np.linalg.norm(dv)
    if r <= a.radius:
        sel.append((r, i, n))
sel.sort()

# sanity: the Fe sitting at the H site's neighbours should also be close in the H-free cell
print(f"{a.withH}: {len(sel)} Fe within {a.radius} A of H (index {iH})")
mH = aH.get_initial_magnetic_moments()
try:
    mfin = aH.arrays.get("magmoms")
except Exception:
    mfin = None
posH, pos0 = [pH], []
symc = ["H"]
for r, i, n in sel:
    shift = n @ cell
    posH.append(aH.positions[i] + shift)
    pos0.append(a0.positions[rank[i]] + shift)
    symc.append("Fe")
    dmove = np.linalg.norm(aH.positions[i] - a0.positions[rank[i]])
    m = f"  m_GPAW={mfin[i]:.2f}" if mfin is not None else ""
    print(f"  Fe{i:3d}  d(H-Fe)={r:.3f} A  |shift|={np.abs(n).sum():.0f}  "
          f"moved vs H-free {dmove:.3f} A{m}")

cH = Atoms(symc, positions=posH)
c0 = Atoms(symc[1:], positions=pos0)
ctr = cH.positions.mean(0)
cH.positions -= ctr
c0.positions -= ctr
dd = cH.get_all_distances()
np.fill_diagonal(dd, 9e9)
print(f"  min distance in H cluster {dd.min():.3f} A; Fe-Fe min "
      f"{dd[1:,1:].min():.3f} A")
if mfin is not None:
    print(f"  sum GPAW moments on cluster Fe: {sum(mfin[i] for _, i, _ in sel):.2f} muB")
write(f"{a.out}_H.xyz", cH)
write(f"{a.out}_noH.xyz", c0)
print(f"  wrote {a.out}_H.xyz ({len(cH)} atoms), {a.out}_noH.xyz ({len(c0)} atoms)")
