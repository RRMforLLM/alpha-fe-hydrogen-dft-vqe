# Quantum stage: results (2026-12-06)

HANDOFF Steps 1–3 are done for the R = 2.0 Å clusters. All numbers are **preliminary**. Everything here can be regenerated from the `.chk` files in `runs/` with the scripts in this folder.

## Bottom line

- **Correlation correction to ΔE_seg:** δE_corr = **+0.01 to +0.08 eV** for the main configuration-matched pair, and between −0.09 and +0.08 eV over every matched pair and active-space size tested.
- **Size and sign:** |δE_corr| ≲ 0.1 eV, sign not resolved.
- **Corrected value:** ΔE_seg ≈ −0.284 + δE_corr ≈ **−0.38 to −0.21 eV**.
- **Conclusion:** H still segregates to the GB. The correlation treated here does not overturn the DFT result.
- **VQE:** 8 qubits, UCCSD. It reproduces CASCI to within 0.002 mHa on both clusters (criterion: 1 mHa), so it passes as a workflow demonstration. As planned, it has no advantage over CASCI at this size.

## Pipeline as implemented

| Step | Script | What it does |
|---|---|---|
| Cut | `cluster_cut.py` | Fe within 2.0 Å of H (minimum image). Same atoms and shifts applied to the H-free cell. GB: H + 5 Fe at 1.770–1.842 Å. Bulk: H + 4 Fe at 1.664–1.668 Å |
| Mean field | `scf_sweep.py` (`roks_newton`) | ROKS-PBE with density fitting, ccECP / ccecp-cc-pvdz, atomic guess, second-order (Newton) solver. 300 cycles, conv_tol 1e-7 |
| Active space + CASCI | `avas_casci.py` | Details below |
| VQE | `vqe.py` | qiskit-nature with unrestricted integrals, Jordan–Wigner mapping, UCCSD on a Hartree–Fock initial state, SLSQP optimizer, exact statevector estimator |

### Why it differs from the original plan (AVAS on Fe 3d, then plain CASCI)

1. **The clusters are high-spin.** The 2S values are 15–19. PySCF's AVAS keeps every singly occupied orbital (SOMO) in the active space, so plain CASCI would need ≥ 19 orbitals. Instead, the SOMOs are frozen in a spin-polarized core, with alpha electrons only. This is UHF-type CASCI, built by hand from the density-fitted integrals.
2. **δ is measured against a wavefunction reference.** δ = E_CASCI − E_ref, where E_ref = ⟨Φ_ROKS|Ĥ|Φ_ROKS⟩ is the Hartree–Fock functional evaluated at the ROKS determinant. Subtracting the ROKS (DFT) energy instead would mix two different Hamiltonians. Both scripts verify that the reference determinant reproduces E_ref (to < 1e-6 Ha) and that E_CASCI ≤ E_ref.
3. **The active space is centred on H, not on Fe 3d.** AVAS on H 1s + Fe 3d/4s is ill-defined here, because about 20 occupied orbitals have > 98% projection weight. The choice was arbitrary, and the GB+H δ changed by 0.63 eV between 2S=17 and 19, two states only 8 meV apart. The final choice projects onto all of the H basis functions (`--labels "0 H" --proj self`) and grows the space to test convergence.
4. **δ for the H-free clusters is taken as 0.** An H-centred active space has no counterpart in a cluster without H. With the Fe-centred space, the H-free δ came out at 0.000 and −0.001 eV. So δE_corr = δ_GB+H − δ_bulk+H.

## Mean-field results (all converged)

| Cluster | 2S scanned | Lowest | E (Ha) | Binding vs free atoms |
|---|---|---|---|---|
| GB+H (H+5Fe) | 9–21 | 19 (17 is +8 meV) | −617.88577 | −10.1 eV |
| GB (5Fe) | 14–20 | 18 | −617.33580 | −8.8 eV |
| bulk+H (H+4Fe) | 11–17 | 15 | −494.37042 | −7.1 eV |
| bulk (4Fe) | 12–18 | 16 | −493.82953 | −5.9 eV |

The mean-field ΔE_seg from these clusters is **−0.247 eV**, against −0.284 eV from GPAW. The small clusters reproduce the periodic result.

Only the Newton solver converged. The other variants (DIIS-based ROKS, UKS, ROHF→ROKS) hit 300 cycles. The earlier "atom guess" recipe crashed because PySCF does not implement Fock damping for ROHF/ROKS.

## Correlation correction: active-space convergence

δE_corr = δ_GB+H − δ_bulk+H in eV, by active-space size (n_occ, n_vir), with 2 n_occ active electrons:

| Pairing (GB 2S / bulk 2S) | (1,1) | (1,4) | (2,2) = 8 qubits | (2,5) | (3,8) |
|---|---|---|---|---|---|
| **17 / 15 (matched, main)** | +0.002 | +0.009 | **+0.013** | +0.073 | +0.076 |
| 15 / 13 (matched) | +0.003 | +0.008 | +0.015 | −0.009 | −0.094 |
| 19 / 17 (matched, σ*-like SOMO) | +0.001 | −0.000 | +0.010 | +0.047 | +0.028 |
| 19 / 15 (mismatched; lowest-energy spins) | +0.001 | +0.028 | +0.006 | +0.565 | +0.641 |

**"Matched" means the same configuration of the H bond.** In the highest-spin state of each cluster (GB 19, bulk 17), the extra unpaired electron goes into an orbital with H-antibonding character:
- The SOMO H weight doubles (GB 0.066 → 0.137; bulk 0.094 → 0.155).
- That orbital drops out of the correlated virtual space: the 5th virtual's H weight falls from about 0.045 to about 0.01.

Comparing a GB state with that orbital occupied against a bulk state without it measures the change of configuration, not correlation. That is the 0.6 eV of the mismatched row.

At the GB the two configurations are degenerate at the ROKS level (8 meV apart), while in bulk the σ*-empty one is lower by 0.47 eV. That is a hint that the GB modifies the H–Fe bonding. It is not a quantitative result.

**The per-cluster δ itself is not converged with active-space size.** It grows from about −0.04 to −1.3 eV between (1,1) and (3,8). Only the GB−bulk difference is small. Treat δE_corr as a bounded estimate, not as a converged number.

## VQE (8 qubits: CAS(4e,4o), 2 α + 2 β)

| Cluster | Params | Evals | E_CASCI − E_VQE | Correlation recovered | δ_VQE |
|---|---|---|---|---|---|
| GB+H 2S=17 | 26 | 113 | 0.0005 mHa | 99.99% | −0.1332 eV |
| bulk+H 2S=15 | 26 | 85 | 0.0014 mHa | 99.97% | −0.1458 eV |

δE_corr from VQE is **+0.0126 eV**; CASCI at the same size gives +0.0134 eV.

## Limitations (for the paper)

- These are small clusters (R = 2.0 Å) with a frozen high-spin Fe environment. The Step 4 robustness check (R ≈ 3 Å) has not been done.
- The correlation is wavefunction correlation on top of a PBE determinant. Possible double counting cancels only to the extent that the double difference cancels it.
- The VQE is an exact statevector simulation: no noise and no shot noise.
- The virtual orbitals of the (2,2) space are not unique. Three near-degenerate H-2p-like orbitals have weights 0.86–0.89. The larger spaces include all of them.

## Files

- `runs/*.chk`: ROKS checkpoints for all 19 converged runs.
- `runs/casci_results_fe_centred.jsonl`: the first, Fe-centred CASCI runs (superseded).
- `runs/*.log`: SCF logs.
- `results.jsonl`: SCF sweep results.
- `runs/casci_results.jsonl`: the 30-run convergence grid plus the VQE Hamiltonian runs.
- `runs/vqe_results.jsonl`: VQE results.
- `runs/vqeham_*.npz`: 8-qubit Hamiltonians used for VQE.
- `runs/ham_*.npz`: earlier Fe-centred and CAS(2,2) Hamiltonians. Superseded; kept for the record.
