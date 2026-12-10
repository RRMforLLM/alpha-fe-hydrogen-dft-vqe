#!/usr/bin/env python
"""What happens to the 8-qubit VQE off a perfect simulator (for the talk; no new physics).

    python noisy_vqe.py <ham.npz> [--reopt 1e-3]

1. Noiseless VQE (same setup as vqe.py) -> optimal parameters theta*.
2. Circuit cost: theta*-bound UCCSD transpiled to {cx, rz, sx, x} (optimization_level 3).
3. Shot noise, analytic: measuring each Pauli term P_i separately with N shots gives
   Var(E) = sum_i c_i^2 (1 - <P_i>^2) / N. Reports sigma(N) and the N needed for 1 and 0.1 mHa.
4. Gate noise: depolarizing error p on every 2-qubit gate (p/10 on 1-qubit gates), exact
   density-matrix expectation (no shots) at theta* and at theta = 0 (the reference determinant).
   Also with symmetry post-selection: keep only the (n_alpha, n_beta) sector of the noisy state
   (what discarding shots with the wrong electron count does) and renormalise.
5. Optional: re-optimise under noise p (COBYLA, exact density matrix) to see how much of the
   bias the variational loop absorbs.
Appends one JSON line per run to noisy_vqe_results.jsonl.
"""
import argparse, json, time
import numpy as np
from qiskit import transpile
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import Statevector, DensityMatrix
from qiskit_algorithms import VQE
from qiskit_algorithms.optimizers import SLSQP, COBYLA
from qiskit_nature.second_q.hamiltonians import ElectronicEnergy
from qiskit_nature.second_q.mappers import JordanWignerMapper
from qiskit_nature.second_q.circuit.library import HartreeFock, UCCSD
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error

HA2MHA = 1e3
p = argparse.ArgumentParser()
p.add_argument("ham")
p.add_argument("--reopt", type=float, default=None)
a = p.parse_args()

z = np.load(a.ham)
ncas, (na, nb) = int(z["ncas"]), [int(x) for x in z["nelec"]]
ecore, e_cas, e_ref = float(z["ecore"]), float(z["e_casci"]), float(z["e_ref"])
ham = ElectronicEnergy.from_raw_integrals(z["h1a"], z["h2aa"], z["h1b"], z["h2bb"], z["h2ab"])
qop = JordanWignerMapper().map(ham.second_q_op()).simplify()
mapper = JordanWignerMapper()
hf = HartreeFock(ncas, (na, nb), mapper)
ansatz = UCCSD(ncas, (na, nb), mapper, initial_state=hf)

# 1. noiseless VQE
res = VQE(StatevectorEstimator(), ansatz, SLSQP(maxiter=500),
          initial_point=np.zeros(ansatz.num_parameters)).compute_minimum_eigenvalue(qop)
theta = np.array(res.optimal_point)
e_vqe = float(res.eigenvalue.real) + ecore

# 2. circuit cost
BASIS = ["cx", "rz", "sx", "x"]
def compile_(th):
    return transpile(ansatz.assign_parameters(th), basis_gates=BASIS, optimization_level=3, seed_transpiler=1)
qc = compile_(theta)
ops = qc.count_ops()
cost = dict(n_cx=int(ops.get("cx", 0)), n_1q=int(sum(v for k, v in ops.items() if k != "cx")),
            depth=int(qc.depth()), n_pauli=len(qop), n_qwc_groups=len(qop.group_commuting(qubit_wise=True)))

# 3. shot noise (analytic, term-by-term measurement)
sv = Statevector(qc)
coeffs = np.real(qop.coeffs)
expv = np.array([np.real(sv.expectation_value(P)) for P in qop.paulis])
mask = np.array([any(P.x) or any(P.z) for P in qop.paulis])        # identity term needs no shots
var1 = float(np.sum((coeffs[mask] ** 2) * (1 - expv[mask] ** 2)))   # Var(E) * N, in Ha^2
nterm = int(mask.sum())
shots = {str(N): round(np.sqrt(var1 / N) * HA2MHA, 4) for N in (10**3, 10**4, 10**5, 10**6)}
need = {f"{t}mHa": dict(per_term=int(np.ceil(var1 / (t / HA2MHA) ** 2)),
                        total=int(np.ceil(var1 / (t / HA2MHA) ** 2)) * nterm) for t in (1.0, 0.1)}

# 4. gate noise, exact density matrix
# JW: qubits 0..ncas-1 alpha, ncas..2ncas-1 beta; Qiskit basis index bit q = qubit q
SECTOR = np.array([bin(i & ((1 << ncas) - 1)).count("1") == na and bin(i >> ncas).count("1") == nb
                   for i in range(2 ** (2 * ncas))])
HMAT = qop.to_matrix(sparse=False)


def noisy_energy(circ, p2, post=False):
    nm = NoiseModel()
    nm.add_all_qubit_quantum_error(depolarizing_error(p2, 2), ["cx"])
    nm.add_all_qubit_quantum_error(depolarizing_error(p2 / 10, 1), ["sx", "x"])
    c = circ.copy(); c.save_density_matrix()
    sim = AerSimulator(method="density_matrix", noise_model=nm)
    rho = np.asarray(DensityMatrix(sim.run(c).result().data()["density_matrix"]).data)
    if post:
        r = rho[np.ix_(SECTOR, SECTOR)]; keep = float(np.real(np.trace(r)))
        return float(np.real(np.trace(r @ HMAT[np.ix_(SECTOR, SECTOR)])) / keep) + ecore, keep
    return float(np.real(np.trace(rho @ HMAT))) + ecore

qc0 = compile_(np.zeros(ansatz.num_parameters))
gate = {}
for p2 in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2):
    e_t, e_0 = noisy_energy(qc, p2), noisy_energy(qc0, p2)
    (e_ps, keep), (e_ps0, _) = noisy_energy(qc, p2, True), noisy_energy(qc0, p2, True)
    gate[str(p2)] = dict(E_theta=e_t, E_ref_circuit=e_0, bias_mHa=(e_t - e_vqe) * HA2MHA,
                         delta_noisy_eV=(e_t - e_ref) * 27.211386,
                         post_E=e_ps, post_kept=keep, post_bias_mHa=(e_ps - e_vqe) * HA2MHA,
                         post_ref_bias_mHa=(e_ps0 - e_ref) * HA2MHA,
                         post_delta_eV=(e_ps - e_ref) * 27.211386)

# 5. re-optimisation under noise
reopt = None
if a.reopt:
    t0, hist = time.time(), []
    f = lambda th: hist.append(noisy_energy(compile_(th), a.reopt, True)[0]) or hist[-1]
    from scipy.optimize import minimize
    r = minimize(f, theta, method="COBYLA", options=dict(maxiter=300, rhobeg=0.05))
    reopt = dict(p2=a.reopt, start="theta*", objective="post-selected", E=float(r.fun), bias_mHa=(float(r.fun) - e_vqe) * HA2MHA,
                 evals=len(hist), seconds=round(time.time() - t0, 1),
                 delta_noisy_eV=(float(r.fun) - e_ref) * 27.211386)

rec = dict(ham=a.ham, e_ref=e_ref, e_casci=e_cas, e_vqe=e_vqe, corr_mHa=(e_cas - e_ref) * HA2MHA,
           delta_vqe_eV=(e_vqe - e_ref) * 27.211386, cost=cost, sigma_mHa_vs_shots_per_term=shots,
           shots_needed=need, gate_noise=gate, reopt=reopt)
print(json.dumps(rec, indent=1))
with open("noisy_vqe_results.jsonl", "a") as fh:
    fh.write(json.dumps(rec) + "\n")
