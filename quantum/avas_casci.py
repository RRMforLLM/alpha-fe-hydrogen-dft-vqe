#!/usr/bin/env python
"""HANDOFF Step 2: AVAS-style active space + CASCI on a high-spin ROKS cluster.

    python avas_casci.py <chk> [--nocc 2] [--nvir 2] [--labels auto] [--fcidump out]

Why not plain avas.avas + CASCI: PySCF AVAS keeps ALL singly-occupied orbitals active
(openshell_option 2 and 3), so a 2S=19 cluster would need >= 19 active orbitals.
Instead:
  * SOMOs go into a spin-polarised frozen core (alpha core only)      -> mcscf.UCASCI
  * the active space is picked by AVAS projection (with_iao=False, MINAO) separately in
    the doubly-occupied and the virtual blocks; a FIXED count (nocc, nvir) is kept so
    every system gets the same (2e,2e)/4-orbital = 8-qubit space.
  * AO labels (auto): H 1s (if H present) + 3d and 4s of every Fe in the cluster.
  * reference energy E_ref = <Phi_ROKS|H|Phi_ROKS> (HF functional at the ROKS density),
    so delta = E_CASCI - E_ref is a pure wavefunction correlation correction
    (never subtract the DFT e_tot from a CI energy).
"""
import argparse, json, sys
import numpy as np
from pyscf import gto, scf, lib, mcscf, fci

p = argparse.ArgumentParser()
p.add_argument("chk")
p.add_argument("--nocc", type=int, default=2)
p.add_argument("--nvir", type=int, default=2)
p.add_argument("--labels", default="auto")
p.add_argument("--fcidump", default=None)
p.add_argument("--proj", default="minao", choices=["minao", "self"],
               help="project onto MINAO AOs (AVAS default) or onto the computational basis itself")
a = p.parse_args()

mol = lib.chkfile.load_mol(a.chk)
mol.verbose = 0
d = lib.chkfile.load(a.chk, "scf")
mo, occ, e_dft = d["mo_coeff"], d["mo_occ"], float(d["e_tot"])
assert mo.ndim == 2, "expects a restricted open-shell (ROKS) checkpoint"
idoc, isom, ivir = (np.where(occ == k)[0] for k in (2, 1, 0))
nsomo = len(isom)
assert nsomo == mol.spin, (nsomo, mol.spin)

syms = [mol.atom_symbol(i) for i in range(mol.natm)]
if a.labels == "auto":
    labels = [f"{i} H 1s" for i, s in enumerate(syms) if s == "H"]
    labels += [f"{i} Fe {o}" for i, s in enumerate(syms) if s == "Fe" for o in ("3d", "4s")]
else:
    labels = a.labels.split(",")

# AVAS projector (with_iao=False variant): P = S21^T S2^-1 S21 onto the MINAO subset
if a.proj == "self":
    pmol = mol
else:
    pmol = mol.copy(); pmol.basis = "minao"; pmol.build(False, False)
bl = pmol.search_ao_label(labels)
assert len(bl), labels
s2 = pmol.intor_symmetric("int1e_ovlp")[bl][:, bl]
s21 = gto.intor_cross("int1e_ovlp", pmol, mol)[bl]

def pick(idx, n):
    c = mo[:, idx]
    x = s21 @ c
    sa = x.T @ np.linalg.solve(s2, x)
    w, u = np.linalg.eigh(sa)
    order = np.argsort(-w)
    rot = c @ u[:, order]
    return rot[:, :n], rot[:, n:], w[order]

act_o, core_d, w_o = pick(idoc, a.nocc)
act_v, rest_v, w_v = pick(ivir, a.nvir)
somo = mo[:, isom]
ncas = a.nocc + a.nvir
nd = core_d.shape[1]
mo_a = np.hstack([core_d, somo, act_o, act_v, rest_v])
mo_b = np.hstack([core_d, act_o, act_v, somo, rest_v])

# Everything with the SAME density-fitted Hamiltonian as the SCF (no 4-index AO ERIs:
# outcore ao2mo wrote ~8 GB of scratch per run and filled the EC2 disk).
uhf = scf.UHF(mol).density_fit()
nact_a, nact_b = nd + nsomo, nd                       # frozen-core sizes (alpha, beta)
occ_a = np.zeros(mo.shape[1]); occ_a[:nact_a + a.nocc] = 1
occ_b = np.zeros(mo.shape[1]); occ_b[:nact_b + a.nocc] = 1
dm = uhf.make_rdm1((mo_a, mo_b), (occ_a, occ_b))
e_ref = float(uhf.energy_tot(dm))

hcore = uhf.get_hcore()
dmc = (mo_a[:, :nact_a] @ mo_a[:, :nact_a].T, mo_b[:, :nact_b] @ mo_b[:, :nact_b].T)
vc = uhf.get_veff(mol, dmc)
ecore = float(mol.energy_nuc() + uhf.energy_elec(dmc, hcore, vc)[0])
cact = np.hstack([act_o, act_v])                     # same spatial orbitals for alpha/beta
h1 = (cact.T @ (hcore + vc[0]) @ cact, cact.T @ (hcore + vc[1]) @ cact)
eri = uhf.with_df.ao2mo((cact,) * 4, compact=False).reshape((ncas,) * 4)
h2 = (eri, eri, eri)

fs = fci.direct_uhf.FCI(); fs.conv_tol = 1e-12
e_cas, ci = fs.kernel(h1, h2, ncas, (a.nocc, a.nocc), ecore=ecore)
e_cas = float(e_cas)
na = fci.cistring.num_strings(ncas, a.nocc)
ci0 = np.zeros((na, na)); ci0[0, 0] = 1
e_det = float(fci.direct_uhf.energy(h1, h2, ci0, ncas, (a.nocc, a.nocc)) + ecore)

rec = dict(chk=a.chk, proj=a.proj, spin=mol.spin, nao=mol.nao, labels=labels, ncas=ncas,
           nelecas=[a.nocc, a.nocc], qubits=2 * ncas,
           w_occ_top=[round(float(x), 4) for x in w_o[:a.nocc + 2]],
           w_vir_top=[round(float(x), 4) for x in w_v[:a.nvir + 2]],
           e_dft=e_dft, e_ref=e_ref, e_det_in_cas=e_det, e_casci=e_cas,
           delta_Ha=e_cas - e_ref, delta_eV=(e_cas - e_ref) * 27.211386,
           c0_sq=float(ci[0, 0] ** 2))
print(json.dumps(rec))
assert abs(e_det - e_ref) < 1e-6, f"reference mismatch {e_det - e_ref:.2e}"
assert e_cas <= e_ref + 1e-8, "CASCI above its own reference"
with open("casci_results.jsonl", "a") as f:
    f.write(json.dumps(rec) + "\n")
if a.fcidump:  # integrals for the VQE step (alpha/beta active blocks + core energy)
    np.savez(a.fcidump, h1a=h1[0], h1b=h1[1], h2aa=h2[0], h2ab=h2[1], h2bb=h2[2],
             ecore=ecore, ncas=ncas, nelec=(a.nocc, a.nocc), e_casci=e_cas, e_ref=e_ref)
