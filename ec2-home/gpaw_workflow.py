#!/usr/bin/env python
"""
GPAW plane-wave workflow for H at a Sigma3(112) twin boundary in BCC Fe.
MPI-safe version.
"""
import sys, json, os
import numpy as np
from ase.io import read, write
from ase.build import bulk
from ase.eos import EquationOfState
from ase.optimize import BFGS
from ase.units import J
from ase.parallel import world, parprint

ECUT = 500          # eV
SIGMA = 0.1         # eV Fermi-Dirac width
KD = 25.0           # k-mesh: n_i = ceil(KD / L_i[A])
MAGMOM = 2.2        # initial Fe moment (muB)
FMAX = 0.04         # eV/A
N_HALF = 9
VAC = 15.0
RES = "results.json"


def load():
    if os.path.exists(RES):
        with open(RES, "r") as f:
            return json.load(f)
    return {}


def save(r):
    if world.rank == 0:
        with open(RES, "w") as f:
            json.dump(r, f, indent=2)
    world.barrier()


def make_calc(atoms, txt, is_slab=False):
    from gpaw import GPAW, PW, FermiDirac, Mixer
    kpts = [max(1, int(np.ceil(KD / l))) for l in atoms.cell.lengths()]
    if is_slab:
        kpts[2] = 1  # Strictly enforce kz=1 when vacuum is present
    parprint("k-mesh:", kpts)
    return GPAW(mode=PW(ECUT), xc="PBE", kpts=kpts, spinpol=True,
                occupations=FermiDirac(SIGMA), mixer=Mixer(0.05, 5, 50.0),
                convergence={"energy": 1e-5, "density": 1e-4}, txt=txt)


def set_magmoms(atoms):
    atoms.set_initial_magnetic_moments([MAGMOM if s == "Fe" else 0.0 for s in atoms.get_chemical_symbols()])


def stage_eos():
    r = load()
    vols, ens = [], []
    for a in np.linspace(2.78, 2.88, 6):
        at = bulk("Fe", "bcc", a=a)
        at.set_initial_magnetic_moments([MAGMOM])
        from gpaw import GPAW, PW, FermiDirac, Mixer
        at.calc = GPAW(mode=PW(ECUT), xc="PBE", kpts=(14, 14, 14), spinpol=True,
                       occupations=FermiDirac(SIGMA), mixer=Mixer(0.05, 5, 50.0), txt=f"eos_{a:.3f}.txt")
        vols.append(at.get_volume())
        ens.append(at.get_potential_energy())
        m = at.get_magnetic_moment()
        parprint(f"a={a:.3f}  E={ens[-1]:.5f}  m={m:.3f} muB")
    v0, e0, B = EquationOfState(vols, ens).fit()
    a0 = (2 * v0) ** (1 / 3)
    parprint(f"a0 = {a0:.4f} A  (expect ~2.83 PBE),  B = {B / J * 1e24:.0f} GPa")
    r["a0"] = a0
    save(r)


def stage_build():
    if world.rank == 0:
        a0 = load()["a0"]
        sys.argv = ["sigma3_build.py", str(a0), str(N_HALF)]
        exec(open("sigma3_build.py").read(), {"__name__": "__main__"})
    world.barrier()


def stage_relax(name):
    from gpaw import restart
    if os.path.exists(f"{name}.gpw"):
        at, calc = restart(f"{name}.gpw", txt=f"{name}_restart.txt")   # resume from checkpoint
    else:
        at = read(f"{name}.xyz")
        set_magmoms(at)
        calc = make_calc(at, f"{name}.txt", is_slab=False)
        at.calc = calc
    opt = BFGS(at, trajectory=f"{name}.traj", logfile=f"{name}_relax.log")
    opt.attach(lambda: calc.write(f"{name}.gpw"), interval=1)       # checkpoint every relaxation step
    opt.run(fmax=FMAX, steps=150)
    e = at.get_potential_energy()
    mag = float(at.get_magnetic_moment())
    write(f"{name}_relaxed.xyz", at)
    r = load()
    r[name] = {"E": float(e), "natoms": len(at), "area": float(at.cell[0, 0] * at.cell[1, 1]), "mag": mag}
    save(r)
    parprint(f"{name}: E = {e:.5f} eV, total moment = {mag:.2f} muB")


def stage_cleave(name):
    sys.path.insert(0, os.getcwd()); import sigma3_build as sb
    at = read(f"{name}_relaxed.xyz")
    z_gb = N_HALF * (load()["a0"] / np.sqrt(6))
    cl = sb.cleave(at, z_gb, vac=VAC, h_side="below")
    set_magmoms(cl)
    cl.calc = make_calc(cl, f"{name}_cleaved.txt", is_slab=True)
    e = cl.get_potential_energy()
    write(f"{name}_cleaved.xyz", cl)
    r = load()
    r[f"{name}_cleaved"] = {"E": float(e), "area": float(at.cell[0, 0] * at.cell[1, 1])}
    save(r)
    parprint(f"{name}_cleaved: E = {e:.5f} eV")


def stage_report():
    if world.rank != 0:
        return
    r = load()
    ev_A2_to_Jm2 = 16.0218
    out = {}
    if "gb" in r and "bulk" in r:
        A = r["gb"]["area"]
        out["gamma_GB (J/m2)"] = (r["gb"]["E"] - r["bulk"]["E"]) / (2 * A) * ev_A2_to_Jm2
    if "gb_cleaved" in r and "gb" in r:
        A = r["gb"]["area"]
        out["W_sep clean (J/m2), rigid"] = (r["gb_cleaved"]["E"] - r["gb"]["E"]) / A * ev_A2_to_Jm2
    gbH = {k: v for k, v in r.items() if k.startswith("gbH_") and not k.endswith("cleaved")}
    bH = {k: v for k, v in r.items() if k.startswith("bulkH_")}
    if gbH and bH and "gb" in r and "bulk" in r:
        kg = min(gbH, key=lambda k: gbH[k]["E"])
        kb = min(bH, key=lambda k: bH[k]["E"])
        out[f"dE_seg (eV) [{kg} vs {kb}], no ZPE"] = (
            (r[kg]["E"] - r["gb"]["E"]) - (r[kb]["E"] - r["bulk"]["E"]))
        ck = f"{kg}_cleaved"
        if ck in r:
            A = r["gb"]["area"]
            out["W_sep with H (J/m2), rigid"] = (r[ck]["E"] - r[kg]["E"]) / A * ev_A2_to_Jm2
    for k, v in out.items():
        print(f"{k:55s} {v: .4f}")
    if "mag" in r.get("gb", {}):
        print(f"total moment gb: {r['gb']['mag']:.2f} muB ({r['gb']['mag'] / r['gb']['natoms']:.2f} per atom)")


def stage_sp(name):
    """Single point of the relaxed structure at the slab k-mesh (kz=1), the reference for W_sep."""
    at = read(f"{name}_relaxed.xyz")
    set_magmoms(at)
    at.calc = make_calc(at, f"{name}_k1.txt", is_slab=True)
    e = at.get_potential_energy()
    r = load()
    r[f"{name}_k1"] = {"E": float(e), "area": float(at.cell[0, 0] * at.cell[1, 1])}
    save(r)
    parprint(f"{name}_k1: E = {e:.5f} eV")


def stage_relaxcleaved(name):
    """Relax cleaved cell, atoms near surfaces free."""
    from ase.constraints import FixAtoms
    from gpaw import restart
    ref = read(f"{name}_cleaved.xyz")
    z = ref.positions[:, 2]
    sym = ref.get_chemical_symbols()
    fe = [i for i, s in enumerate(sym) if s == "Fe"]
    zs = np.sort(z[fe])
    k = int(np.argmax(np.diff(zs)))
    z_lo, z_hi = zs[k], zs[k + 1]
    WIN = 6.0
    free = []
    for i in range(len(ref)):
        low = z_lo - WIN < z[i] <= z_lo + 0.5
        high = z_hi - 0.5 <= z[i] < z_hi + WIN
        if sym[i] == "H" or low or high:
            free.append(i)
    parprint(f"{len(free)} free of {len(ref)}; gap {z_lo:.2f}-{z_hi:.2f}")
    gpw = f"{name}_cr.gpw"
    if os.path.exists(gpw):
        at, calc = restart(gpw, txt=f"{name}_cr_restart.txt")
    else:
        at = ref.copy()
        set_magmoms(at)
        calc = make_calc(at, f"{name}_cr.txt", is_slab=True)
        at.calc = calc
    fixed = [i for i in range(len(at)) if i not in set(free)]
    at.set_constraint(FixAtoms(indices=fixed))
    opt = BFGS(at, trajectory=f"{name}_cr.traj",
               logfile=f"{name}_cr_relax.log")
    opt.attach(lambda: calc.write(gpw), interval=1)
    opt.run(fmax=FMAX, steps=120)
    e = at.get_potential_energy()
    write(f"{name}_cr_relaxed.xyz", at)
    r = load()
    area = float(at.cell[0, 0] * at.cell[1, 1])
    r[f"{name}_cleaved_relaxed"] = {"E": float(e), "area": area}
    save(r)
    parprint(f"{name}_cleaved_relaxed: E = {e:.5f} eV")


if __name__ == "__main__":
    s = sys.argv[1]
    {"eos": stage_eos, "build": stage_build, "report": stage_report}.get(
        s, lambda: {"relax": stage_relax, "cleave": stage_cleave, "sp": stage_sp, "relaxcleaved": stage_relaxcleaved}[s](sys.argv[2]))()
    