#!/usr/bin/env python
"""HANDOFF Step 6.6: 2x1 in-plane cell (half the H coverage). Writes ONLY to results_wide.json.

Same settings as gpaw_workflow.make_calc (PW 500, PBE, FD 0.1, Mixer(0.05,5,50), 2.2 muB/Fe,
k = ceil(25/L), kz=1 for slabs, FMAX 0.04). No leading dashes (the `gpaw` launcher swallows them).

    python wide.py build                         # plain python, no MPI: writes w_*.xyz
    mpirun -np 8 gpaw python wide.py sp <name> [slab] [relaxed]
    mpirun -np 8 gpaw python wide.py relax <name>        # periodic, all atoms free
    mpirun -np 8 gpaw python wide.py relaxcr <name>      # slab: H + Fe within 6 A of the gap free

Geometries (x doubled, 4.02 -> 8.04 A):
  w_bulk, w_gb, w_gb_cr : exact 2x1 repeats of the relaxed 1x1 clean cells (single points only)
  w_bulkH, w_gbH, w_gbH_cr : relaxed 1x1 H cell + the relaxed clean cell shifted by a_x; H last
Each task is skipped if its key is already in results_wide.json. Relaxations checkpoint to
<key>.gpw every BFGS step and resume from it.
"""
import sys, os, json
import numpy as np
from ase.io import read, write

RES = "results_wide.json"
ECUT, SIGMA, KD, MAGMOM, FMAX, WIN = 500, 0.1, 25.0, 2.2, 0.04, 6.0


def build():
    def pair(withH, clean, out):
        aH, a0 = read(withH), read(clean)
        assert np.allclose(aH.cell, a0.cell, atol=1e-4), (withH, clean)
        iH = [i for i, s in enumerate(aH.get_chemical_symbols()) if s == "H"]
        assert iH == [len(aH) - 1], iH
        # rigid x-shift (same for both cells) so H sits mid-cell: its whole first shell then
        # comes from the relaxed H copy, not from the clean copy across the seam
        dx = aH.cell[0, 0] / 2 - aH.positions[-1, 0]
        for a in (aH, a0):
            a.positions[:, 0] += dx; a.wrap()
        fe = aH[:-1]
        sh = a0.copy(); sh.positions += aH.cell[0]
        at = fe + sh + aH[-1:]
        at.set_cell(aH.cell * [[2], [1], [1]], scale_atoms=False); at.pbc = True
        write(out, at, format="extxyz")
        d = at.get_all_distances(mic=True); np.fill_diagonal(d, 99)
        print(f"{out}: {len(at)} atoms, cell {np.round(at.cell.lengths(), 4)}, "
              f"min d {d.min():.3f}, H-Fe {np.round(np.sort(d[-1])[:6], 3)}")

    def rep(src, out):
        at = read(src).repeat((2, 1, 1)); write(out, at, format="extxyz")
        print(f"{out}: {len(at)} atoms, cell {np.round(at.cell.lengths(), 4)}")

    rep("bulk_relaxed.xyz", "w_bulk.xyz")
    rep("gb_relaxed.xyz", "w_gb.xyz")
    rep("gb_cr_relaxed.xyz", "w_gb_cr.xyz")
    pair("bulkH_0_relaxed.xyz", "bulk_relaxed.xyz", "w_bulkH.xyz")
    pair("gbH_0_relaxed.xyz", "gb_relaxed.xyz", "w_gbH.xyz")
    pair("gbH_0_cr_relaxed.xyz", "gb_cr_relaxed.xyz", "w_gbH_cr.xyz")


if __name__ == "__main__" and sys.argv[1] == "build":
    build(); sys.exit(0)

from ase.parallel import world, parprint
from ase.optimize import BFGS


def load():
    return json.load(open(RES)) if os.path.exists(RES) else {}


def save(key, val):
    if world.rank == 0:
        r = load(); r[key] = val
        json.dump(r, open(RES + ".tmp", "w"), indent=2); os.replace(RES + ".tmp", RES)
    world.barrier()


def make_calc(at, txt, slab):
    from gpaw import GPAW, PW, FermiDirac, Mixer
    kpts = [max(1, int(np.ceil(KD / l))) for l in at.cell.lengths()]
    if slab:
        kpts[2] = 1
    parprint("k-mesh:", kpts)
    return GPAW(mode=PW(ECUT), xc="PBE", kpts=kpts, spinpol=True, occupations=FermiDirac(SIGMA),
                mixer=Mixer(0.05, 5, 50.0), convergence={"energy": 1e-5, "density": 1e-4}, txt=txt), kpts


def magmoms(at):
    at.set_initial_magnetic_moments([MAGMOM if s == "Fe" else 0.0 for s in at.get_chemical_symbols()])


stage, name = sys.argv[1], sys.argv[2]
flags = sys.argv[3:]
slab = "slab" in flags or stage == "relaxcr"

if stage == "sp":
    src = f"w_{name}_relaxed.xyz" if "relaxed" in flags else f"w_{name}.xyz"
    key = f"w_{name}" + ("_k1" if slab and "cr" not in name else "")
    if key in load():
        parprint("skip", key); sys.exit(0)
    at = read(src); magmoms(at)
    at.calc, kpts = make_calc(at, f"{key}.txt", slab)
    e = float(at.get_potential_energy())
    save(key, {"E": e, "src": src, "kpts": kpts, "natoms": len(at), "mag": float(at.get_magnetic_moment()),
               "area": float(at.cell[0, 0] * at.cell[1, 1])})
    parprint(f"{key}: E = {e:.6f}")

elif stage in ("relax", "relaxcr"):
    from gpaw import restart
    from ase.constraints import FixAtoms
    key = f"w_{name}"
    if key in load():
        parprint("skip", key); sys.exit(0)
    ref = read(f"{key}.xyz")
    gpw = f"{key}.gpw"
    if os.path.exists(gpw):
        at, calc = restart(gpw, txt=f"{key}_restart.txt")
        kpts = [max(1, int(np.ceil(KD / l))) for l in at.cell.lengths()]
        if slab:
            kpts[2] = 1
    else:
        at = ref.copy(); magmoms(at)
        calc, kpts = make_calc(at, f"{key}.txt", slab); at.calc = calc
    if stage == "relaxcr":
        z, sym = ref.positions[:, 2], ref.get_chemical_symbols()
        zs = np.sort(z[[i for i, s in enumerate(sym) if s == "Fe"]])
        k = int(np.argmax(np.diff(zs))); z_lo, z_hi = zs[k], zs[k + 1]
        free = [i for i in range(len(ref)) if sym[i] == "H" or z_lo - WIN < z[i] <= z_lo + 0.5
                or z_hi - 0.5 <= z[i] < z_hi + WIN]
        parprint(f"{len(free)} free of {len(ref)}; gap {z_lo:.2f}-{z_hi:.2f}")
        at.set_constraint(FixAtoms(indices=[i for i in range(len(at)) if i not in set(free)]))
    opt = BFGS(at, trajectory=f"{key}.traj", logfile=f"{key}_relax.log", append_trajectory=True)
    opt.attach(lambda: calc.write(gpw), interval=1)
    conv = opt.run(fmax=FMAX, steps=150)
    e = float(at.get_potential_energy())
    fmax = float(np.linalg.norm(at.get_forces(), axis=1).max())
    write(f"{key}_relaxed.xyz", at, format="extxyz")
    save(key, {"E": e, "fmax": fmax, "converged": bool(conv), "kpts": kpts, "natoms": len(at),
               "mag": float(at.get_magnetic_moment()), "area": float(at.cell[0, 0] * at.cell[1, 1])})
    parprint(f"{key}: E = {e:.6f}, fmax {fmax:.3f}")
else:
    raise SystemExit(f"unknown stage {stage}")
