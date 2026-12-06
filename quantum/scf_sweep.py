#!/usr/bin/env python
"""HANDOFF Step 1: SCF variants for a cluster.  python scf_sweep.py <xyz> <variant> <2S>

Variants: roks_atom | uks_atom | rohf_then_roks | roks_newton
Writes <tag>.chk (mean field, for AVAS later) and appends one JSON line to results.jsonl.
Accept only converged=True AND E clearly below the separated-atom sum (bind_eV < 0, a few eV).
"""
import sys, json, time, os
from pyscf import gto, dft, scf
from ase.io import read

E_ATOM = {"Fe": -123.4028, "H": -0.4994}          # Ha, ccECP + ccecp-cc-pvdz (CLAUDE.md §5)
HA2EV = 27.211386

xyz, variant, spin = sys.argv[1], sys.argv[2], int(sys.argv[3])
tag = f"{os.path.basename(xyz).removesuffix('.xyz')}_{variant}_2S{spin}"
a = read(xyz)
syms = a.get_chemical_symbols()
e_sep = sum(E_ATOM[s] for s in syms)
mol = gto.M(atom=[(s, tuple(p)) for s, p in zip(syms, a.positions)],
            basis="ccecp-cc-pvdz", ecp="ccecp", spin=spin, verbose=4,
            max_memory=3000, output=f"{tag}.log")

dm0 = None
if variant == "roks_atom":
    mf = dft.ROKS(mol).density_fit(); mf.init_guess = "atom"
    mf.level_shift = 0.5; mf.diis_start_cycle = 6   # no damp: PySCF ROHF has no Fock damping
elif variant == "uks_atom":                     # no smearing (collapses to S=0)
    mf = dft.UKS(mol).density_fit(); mf.init_guess = "atom"; mf.level_shift = 0.5
elif variant == "rohf_then_roks":
    hf = scf.ROHF(mol).density_fit(); hf.init_guess = "atom"; hf.level_shift = 0.5
    hf.max_cycle = 200; hf.kernel()
    dm0 = hf.make_rdm1()
    mf = dft.ROKS(mol).density_fit(); mf.level_shift = 0.3
elif variant == "roks_newton":
    mf = dft.ROKS(mol).density_fit(); mf.xc = "pbe"; mf.init_guess = "atom"
    mf = mf.newton()
else:
    sys.exit(f"unknown variant {variant}")

mf.xc = "pbe"; mf.max_cycle = 300; mf.conv_tol = 1e-7
mf.chkfile = f"{tag}.chk"
t0 = time.time()
e = mf.kernel(dm0)
s2 = mf.spin_square()[0] if hasattr(mf, "spin_square") else None
rec = dict(xyz=xyz, variant=variant, spin=spin, e_tot=e, converged=bool(mf.converged),
           e_sep=e_sep, bind_eV=(e - e_sep) * HA2EV, s2=s2, minutes=(time.time() - t0) / 60)
print("RESULT", json.dumps(rec))
with open("results.jsonl", "a") as f:
    f.write(json.dumps(rec) + "\n")
