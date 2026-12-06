#!/usr/bin/env python
"""HANDOFF Step 3: VQE on an active-space Hamiltonian written by avas_casci.py --fcidump.

    python vqe.py <ham.npz> [--optimizer SLSQP] [--seed 7]

Unrestricted (alpha/beta) integrals in chemists' order from PySCF -> qiskit-nature
ElectronicEnergy -> Jordan-Wigner -> UCCSD on a Hartree-Fock initial state -> VQE with
the exact statevector estimator. Pass criterion (HANDOFF): |E_VQE - E_CASCI| < 1 mHa.
Also checks: <HF|H|HF> = E_ref and exact diagonalisation in the (na, nb) sector = E_CASCI.
"""
import argparse, json, time
import numpy as np
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import Statevector
from qiskit_algorithms import VQE
from qiskit_algorithms.optimizers import SLSQP, L_BFGS_B, COBYLA
from qiskit_nature.second_q.hamiltonians import ElectronicEnergy
from qiskit_nature.second_q.mappers import JordanWignerMapper
from qiskit_nature.second_q.circuit.library import HartreeFock, UCCSD

p = argparse.ArgumentParser()
p.add_argument("ham")
p.add_argument("--optimizer", default="SLSQP", choices=["SLSQP", "L_BFGS_B", "COBYLA"])
p.add_argument("--seed", type=int, default=7)
a = p.parse_args()

z = np.load(a.ham)
ncas, (na, nb) = int(z["ncas"]), [int(x) for x in z["nelec"]]
ecore, e_cas, e_ref = float(z["ecore"]), float(z["e_casci"]), float(z["e_ref"])

ham = ElectronicEnergy.from_raw_integrals(z["h1a"], z["h2aa"], z["h1b"], z["h2bb"], z["h2ab"])
mapper = JordanWignerMapper()
qop = mapper.map(ham.second_q_op())
nq = qop.num_qubits

hf = HartreeFock(ncas, (na, nb), mapper)
e_hf = float(np.real(Statevector(hf).expectation_value(qop))) + ecore

# exact energy in the right particle sector (guards against integral-order mistakes)
H = qop.to_matrix(sparse=False)
idx = [i for i in range(2 ** nq)
       if bin(i & ((1 << ncas) - 1)).count("1") == na and bin(i >> ncas).count("1") == nb]
e_exact = float(np.linalg.eigvalsh(H[np.ix_(idx, idx)])[0].real) + ecore

ansatz = UCCSD(ncas, (na, nb), mapper, initial_state=hf)
opt = {"SLSQP": SLSQP(maxiter=500), "L_BFGS_B": L_BFGS_B(maxiter=500),
       "COBYLA": COBYLA(maxiter=3000)}[a.optimizer]
hist = []
vqe = VQE(StatevectorEstimator(seed=a.seed), ansatz, opt,
          initial_point=np.zeros(ansatz.num_parameters),
          callback=lambda n, x, e, m: hist.append(float(e)))
t0 = time.time()
res = vqe.compute_minimum_eigenvalue(qop)
e_vqe = float(res.eigenvalue.real) + ecore

rec = dict(ham=a.ham, qubits=nq, ncas=ncas, nelec=[na, nb], ansatz="UCCSD",
           n_params=ansatz.num_parameters, optimizer=a.optimizer,
           evaluations=int(res.cost_function_evals), seconds=round(time.time() - t0, 1),
           e_ref=e_ref, e_hf_circuit=e_hf, e_exact_sector=e_exact, e_casci=e_cas, e_vqe=e_vqe,
           err_vqe_mHa=(e_vqe - e_cas) * 1e3, corr_recovered=(e_vqe - e_ref) / (e_cas - e_ref)
           if abs(e_cas - e_ref) > 1e-12 else None,
           delta_vqe_eV=(e_vqe - e_ref) * 27.211386, delta_casci_eV=(e_cas - e_ref) * 27.211386,
           passed=abs(e_vqe - e_cas) < 1e-3)
print(json.dumps(rec))
assert abs(e_hf - e_ref) < 1e-6, f"HF circuit != E_ref ({e_hf - e_ref:.2e} Ha)"
assert abs(e_exact - e_cas) < 1e-6, f"exact sector != CASCI ({e_exact - e_cas:.2e} Ha)"
with open("vqe_results.jsonl", "a") as f:
    f.write(json.dumps(rec) + "\n")
