"""Max Lowdin H weight among the SOMOs (and of the top 3), per ROKS checkpoint."""
import sys, numpy as np, scipy.linalg as sl
from pyscf import lib
for f in sys.argv[1:]:
    mol = lib.chkfile.load_mol(f); d = lib.chkfile.load(f, "scf")
    C, occ = d["mo_coeff"], d["mo_occ"]
    if C.ndim == 3: print(f, "UHF-type chk, skip"); continue
    S = mol.intor("int1e_ovlp"); X = sl.sqrtm(S).real @ C
    iH = [i for i, l in enumerate(mol.ao_labels()) if l.split()[1] == "H"]
    w = (X[iH] ** 2).sum(0); isom = np.where(abs(occ - 1) < 1e-6)[0]
    ws = np.sort(w[isom])[::-1]
    print(f"{f:40s} nsomo={len(isom):2d} somo_H_top3={np.round(ws[:3],3)}  e={d['e_tot']:.6f}")
