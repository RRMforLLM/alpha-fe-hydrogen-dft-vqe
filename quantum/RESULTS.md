# Quantum stage: results (2026-12-06)

HANDOFF Steps 1–3 are done for the R = 2.0 Å clusters. All numbers are **preliminary**. Everything here can be regenerated from the `.chk` files in `runs/` with the scripts in this folder.

## Bottom line

- **Correlation correction to ΔE_seg:** δE_corr = **+0.01 to +0.08 eV** for the main configuration-matched pair, and between −0.09 and +0.08 eV over every matched pair and active-space size tested.
- **Size and sign:** |δE_corr| ≲ 0.1 eV, sign not resolved.
- **Corrected value:** ΔE_seg ≈ −0.284 + δE_corr ≈ **−0.38 to −0.21 eV**.
- **Conclusion:** H still segregates to the GB. The correlation treated here does not overturn the DFT result.
- **Update after Step 4 (R = 3 Å, 2026-12-08):** for the lowest state of each configuration, δE_corr is −0.04 to +0.13 eV (−0.16 to +0.27 eV over all matched pairs). Corrected ΔE_seg is about −0.32 to −0.15 eV, or −0.41 to −0.24 eV with ZPE. The 8-qubit correction (+0.01 eV) doesn't change with cluster size. Details below.
- **VQE:** 8 qubits, UCCSD. It reproduces CASCI to within 0.002 mHa on all six clusters (R = 2 and 3 Å) (criterion: 1 mHa), so it passes as a workflow demonstration. As planned, it has no advantage over CASCI at this size.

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

**R = 3 Å (2026-12-09, on the Mac, about 1 min per run):**

| Cluster | Evals | E_CASCI − E_VQE | Correlation recovered | δ_VQE |
|---|---|---|---|---|
| GB+H 2S=19 (σ*-empty) | 113 | 0.0005 mHa | 99.99% | −0.1364 eV |
| bulk+H 2S=21 (σ*-empty) | 113 | 0.0006 mHa | 99.99% | −0.1455 eV |
| GB+H 2S=21 (σ*-like) | 85 | 0.0012 mHa | 99.98% | −0.1395 eV |
| bulk+H 2S=23 (σ*-like) | 85 | 0.0015 mHa | 99.97% | −0.1480 eV |

δE_corr from VQE is **+0.0091 eV** for the σ*-empty pair and **+0.0085 eV** for the σ*-like pair; CASCI gives +0.009 and +0.008. The Hamiltonians are in `runs/vqeham_*_R3_*.npz`.

## Step 4: larger clusters, R = 3.0 Å (2026-12-08)

Same recipe (`cluster_cut.py` with R = 3.0, `roks_newton`, `--labels "0 H" --proj self`). GB: H + 6 Fe (the extra Fe at 2.82 Å). Bulk: H + 7 Fe (extra Fe at 2.55–2.62 Å).

### Mean field (all 20 runs converged; every minimum bracketed)

| Cluster | 2S scanned | Lowest | E (Ha) |
|---|---|---|---|
| GB+H | 19–25 | 21 (19 is +0.23 eV) | −741.40131 |
| GB | 18–26 | 20 | −740.84575 |
| bulk+H | 19–29 | 23 (21 is +0.44 eV) | −864.89476 |
| bulk | 22–30 | 22 (24 is +0.06 eV; the energy gain shrinks from 64 to 2 mHa per step, so 20 is almost certainly higher) | −864.34869 |

Mean-field ΔE_seg = **−0.258 eV**. R = 2.0 Å gave −0.247 eV and GPAW gives −0.284 eV. The cluster result is stable with size.

### Configuration matching at R = 3 Å

Here the configuration is identified with a Löwdin check: the largest H weight among the SOMOs (`somo_hw.py`). This measure differs from the one used for the R = 2 Å numbers above. On R = 2 Å it gives σ*-like 0.061–0.065 and σ*-empty 0.008–0.010.

| State | SOMO H weight | δ at (2,5) | Class |
|---|---|---|---|
| GB+H 19 | 0.010 | −1.18 eV | σ*-empty |
| GB+H 21, 23, 25 | 0.040–0.043 | −0.51 to −0.63 eV | σ*-like |
| bulk+H 19, 21 | 0.006–0.009 | −1.04 to −1.14 eV | σ*-empty |
| bulk+H 23–29 | 0.023–0.026 | −0.60 to −0.76 eV | σ*-like |

The large-space δ separates the two classes cleanly (≈ −1.1 eV for σ*-empty states, ≈ −0.6 eV for σ*-like ones). That is a second, independent signature of the configuration.

**The ground-state ordering changed with cluster size.** At R = 3 Å the σ*-like configuration is lowest in both clusters. At R = 2 Å the bulk preferred σ*-empty by 0.47 eV. The earlier hint that "the GB modifies the H–Fe bonding" therefore does not survive the larger cluster. Drop it.

### δE_corr (eV) at R = 3 Å

| Pairing (GB 2S / bulk 2S) | (1,1) | (1,4) | (2,2) = 8 qubits | (2,5) | (3,8) |
|---|---|---|---|---|---|
| **19 / 21: σ*-empty, lowest of each (analogue of R = 2 Å main pair)** | −0.001 | −0.014 | **+0.009** | −0.035 | −0.036 |
| **21 / 23: σ*-like, lowest of each = ground states** | −0.000 | +0.005 | **+0.008** | +0.130 | +0.073 |
| 19 / 19 (σ*-empty) | −0.001 | −0.023 | +0.009 | −0.135 | −0.157 |
| other σ*-like pairs (GB 21–25 × bulk 23–29) | ≈ −0.001 | −0.014 to +0.011 | +0.007 to +0.011 | −0.03 to +0.24 | −0.08 to +0.27 |
| mismatched (GB 19 × bulk 23–29) | ≈ 0 | −0.01 to −0.03 | +0.010 to +0.012 | −0.42 to −0.58 | −0.46 to −0.63 |

**R = 2 Å vs R = 3 Å, for the lowest state of each configuration:**

| | R = 2.0 Å | R = 3.0 Å |
|---|---|---|
| (2,2), 8 qubits | +0.010 to +0.013 | +0.008 to +0.009 |
| (3,8), σ*-empty pair | +0.076 | −0.036 |
| (3,8), σ*-like pair | +0.028 | +0.073 |

### Step 4 conclusion

- **The 8-qubit correction is robust** to cluster size: about +0.01 eV at both radii.
- **At the largest active space the correction moves by ~0.1 eV** between radii, and its sign still depends on the configuration. Lowest-state matched pairs: **δE_corr ≈ −0.04 to +0.13 eV**. Including every matched pair: −0.16 to +0.27 eV.
- **Corrected ΔE_seg** = −0.284 + (−0.04 … +0.13) ≈ **−0.32 to −0.15 eV**. With ΔZPE = −0.09 eV this becomes **−0.41 to −0.24 eV**. Worst matched pair with ZPE: about −0.10 eV. Segregation stays favourable in every matched case.
- **On DMET:** CLAUDE.md says to switch to DMET "only if δE_corr depends strongly on cluster size". It doesn't: the shift is about 0.1 eV, comparable to the spread from configuration choice. The AVAS-on-cluster approach is defensible as it stands. The "DMET" title is still Ricardo's call; the method as implemented isn't DMET.

Files: `runs/casci_results_R3.jsonl` (50 runs), `somo_hw.py`. The R = 3 Å `.chk` files are on EC2 in `~/quantum/` and are pulled at the end.

## Limitations (for the paper)

- These are small clusters (R = 2.0 and 3.0 Å) with a frozen high-spin Fe environment. Going from 2 to 3 Å shifts the large-space δE_corr by about 0.1 eV (see Step 4).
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

## VQE off a perfect simulator (2026-12-09, for the talk)

`noisy_vqe.py` on the main R = 2 Å pair (GB 17 / bulk 15). Results are in `runs/noisy_vqe_results.jsonl`; `runs/noisy_vqe_results_v0.jsonl` is an earlier GB-only run without post-selection. It needs `qiskit-aer`, now installed in `h-emb`. It doesn't change the physics; it shows why this runs on a simulator.

**Circuit:** the optimized UCCSD (26 parameters), transpiled to {cx, rz, sx, x} at optimization level 3, has **598 CNOTs** and depth about 1000. The Hamiltonian has 361 Pauli terms, which fall into 73 qubit-wise commuting groups.

**Shot noise** (analytic, each term measured separately):
- σ = 24 mHa at 10³ shots per term; 0.77 mHa at 10⁶.
- 1 mHa needs about 6×10⁵ shots per term, **≈ 2×10⁸ in total**.
- δE_corr itself is only about 0.5 mHa (+0.013 eV), so resolving it needs about 0.1 mHa, **≈ 2×10¹⁰ shots**.
- Grouping commuting terms cuts this by roughly 5×.

**Gate noise** (depolarizing with error p on each CNOT and p/10 on each 1-qubit gate; exact density matrix; "post" = keep only the right (n_α, n_β) sector, i.e. discard shots with the wrong electron count):

| p (CNOT) | GB bias, raw | GB bias, post | shots kept | bulk bias, post | δE_corr, post (exact +0.013 eV) |
|---|---|---|---|---|---|
| 1e-4 | 158 mHa | 46 mHa | 96% | 43 mHa | +0.09 eV |
| 3e-4 | 462 | 139 | 89% | 131 | +0.24 eV |
| 1e-3 | 1398 | 489 | 69% | 459 | **+0.81 eV** |
| 3e-3 | 3228 | 1619 | 37% | 1526 | +2.6 eV |
| 1e-2 | 5237 | 4446 | 15% | 4219 | +6.2 eV |

- **The bias doesn't cancel in the GB − bulk difference.** At p = 1e-3, roughly today's hardware, the "correction" (+0.8 eV) is larger than ΔE_seg itself (−0.28 eV), so a hardware run would flip the conclusion.
- The reference determinant (θ = 0) has no CNOTs after transpilation, so it is essentially unbiased. The whole error comes from the correlating part of the circuit.
- **Re-optimizing under noise doesn't help.** COBYLA from θ*, with the post-selected objective at p = 1e-3, gains only 1–5 mHa in about 150 evaluations, and δE_corr stays at +0.91 eV.

**Caveats:**
- Depolarizing noise is a crude model.
- No mitigation beyond post-selection: zero-noise extrapolation, PEC and better compilation weren't tried.
- A hardware-efficient or adaptive ansatz (ADAPT-VQE) would need far fewer CNOTs.
- The point stands for the talk: the correlation we want is a few mHa, and plain UCCSD on today's noise levels is off by hundreds.

## Correlation on the free surface: W_sep and Rice–Wang potency (2026-12-10)

**Clusters** (`cluster_cut.py` on `ec2-home/gbH_0_cr_relaxed.xyz`, the last frame of `gbH_0_cr.traj`, fmax 0.036): the surface H sits in a threefold site.
- R = 2 Å: H + 3 Fe at 1.75–1.99 Å.
- R = 3 Å: H + 4 Fe (the extra one at 3.00 Å).

**SCF:** all 18 converged and every minimum is bracketed.

| Cluster | Lowest 2S | Configuration | σ*-empty alternative |
|---|---|---|---|
| FS+H R = 2 Å | 13 | σ*-like (SOMO H 0.076) | 11, +51 meV (0.004) |
| FS+H R = 3 Å | 15 | σ*-like (0.058) | 13, +0.26 eV (0.004) |
| FS (no H) | 12 at R = 2 Å; 14 at R = 3 Å | | |

The (2,5) signature holds here too: σ*-empty −1.02 to −1.19 eV, σ*-like −0.51 to −0.58 eV.

**Cluster mean-field check:**
- To-surface segregation: −0.90 eV (R = 2 Å) and −1.00 eV (R = 3 Å), against −0.80 eV from GPAW.
- Potency: −0.66 and −0.74 eV, against −0.52 eV.
- Same sign as GPAW, but the surface clusters overshoot. They are crude (3–4 Fe, no slab around them), so use them only as a double difference.

**Correction.** With the H-centred space, the H-free terms are zero, so:
- δ_potency = δ_FS+H − δ_GB+H.
- δΔW_sep = δ_potency / A (1 eV ↔ 0.81 J/m²).
- δ_segFS = δ_FS+H − δ_bulk+H.

The configuration-matched pairs use the lowest state of each configuration.

| Pair (FS / GB 2S) | (1,1) | (1,4) | (2,2) = 8 qubits | (2,5) | (3,8) |
|---|---|---|---|---|---|
| R = 2 Å σ*-empty (11 / 17) | −0.015 | −0.064 | −0.005 | +0.014 | +0.098 |
| R = 2 Å σ*-like (13 / 19) | −0.018 | −0.064 | −0.007 | +0.033 | +0.045 |
| R = 3 Å σ*-empty (13 / 19) | −0.015 | −0.065 | −0.004 | −0.016 | −0.019 |
| R = 3 Å σ*-like (15 / 21) | −0.017 | −0.075 | −0.004 | +0.043 | +0.076 |

δ_segFS at (3,8) is −0.055 to +0.17 eV.

**VQE (8 qubits)** on FS R2 11 and 13, GB R2 19, and FS R3 13 and 15: all pass (error 0.0005–0.0006 mHa, 99.99% of the correlation recovered). The potency correction from VQE is −0.0054, −0.0069, −0.0044 and −0.0037 eV for the four pairs, identical to CASCI.

**Bottom line:**
- Potency −0.520 + (−0.02 … +0.10) = **−0.54 to −0.42 eV**, or −0.56 to −0.44 eV with ZPE. Still embrittling in every matched case.
- ΔW_sep by H: −0.42 + (−0.02 … +0.08) = **−0.44 to −0.34 J/m²**.
- As for segregation, the per-cluster δ is not converged with active-space size. Only the difference is small.

Files: `runs/casci_results_fs.jsonl`, `runs/fs_*.chk`, `runs/vqeham_fs_*.npz`, `jobs_fs.txt`.
