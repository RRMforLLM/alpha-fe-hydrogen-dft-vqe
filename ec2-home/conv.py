#!/usr/bin/env python
"""HANDOFF Step 6: DFT convergence tests. Writes ONLY to results_conv.json (results.json untouched).

    mpirun -np 8 gpaw python conv.py sp   <geom> <tag> [ecut=600] [kd=35] [slab] [dipole]
    mpirun -np 8 gpaw python conv.py zpe  <gpw-name> [delta=0.01]
(no leading dashes: the `gpaw` launcher swallows --options)

sp : single point of a fixed (relaxed) geometry with changed settings. Same settings as
     gpaw_workflow.make_calc otherwise. Stores the Extrapolated energy (get_potential_energy).
zpe: harmonic H-only vibrations (finite differences, nfree=2) restarted from <name>.gpw;
     stores ZPE = sum(hbar*w)/2 over real modes, and the frequencies (meV).
Each task is skipped if its key is already in results_conv.json.
"""
import sys, os, json
import numpy as np
from ase.io import read
from ase.parallel import world, parprint

RES = "results_conv.json"


def load():
    return json.load(open(RES)) if os.path.exists(RES) else {}


def save(key, val):
    if world.rank == 0:
        r = load(); r[key] = val
        json.dump(r, open(RES + ".tmp", "w"), indent=2); os.replace(RES + ".tmp", RES)
    world.barrier()


class A: pass
a = A(); argv = sys.argv[1:]
a.stage, a.name = argv[0], argv[1]
pos = [x for x in argv[2:] if "=" not in x and x not in ("slab", "dipole")]
a.tag = pos[0] if pos else None
kv = dict(x.split("=", 1) for x in argv[2:] if "=" in x)
a.ecut, a.kd, a.delta = float(kv.get("ecut", 500)), float(kv.get("kd", 25.0)), float(kv.get("delta", 0.01))
a.slab, a.dipole = "slab" in argv[2:], "dipole" in argv[2:]
assert a.stage in ("sp", "zpe"), a.stage

if a.stage == "sp":
    from gpaw import GPAW, PW, FermiDirac, Mixer
    key = a.tag
    if key in load():
        parprint("skip", key); sys.exit(0)
    at = read(a.name)
    at.set_initial_magnetic_moments([2.2 if s == "Fe" else 0.0 for s in at.get_chemical_symbols()])
    kpts = [max(1, int(np.ceil(a.kd / l))) for l in at.cell.lengths()]
    if a.slab:
        kpts[2] = 1
    kw = dict(mode=PW(a.ecut), xc="PBE", kpts=kpts, spinpol=True,
              occupations=FermiDirac(0.1), mixer=Mixer(0.05, 5, 50.0),
              convergence={"energy": 1e-5, "density": 1e-4}, txt=f"conv_{key}.txt")
    if a.dipole:
        # DipoleLayerPWPoissonSolver needs pbc_z=False and the vacuum straddling z=0:
        # rigid z-translation putting the middle of the largest vacuum gap on the cell boundary
        Lz = at.cell.lengths()[2]; z = np.sort(at.positions[:, 2] % Lz)
        gaps = np.diff(np.r_[z, z[0] + Lz]); i = int(gaps.argmax())
        at.positions[:, 2] = (at.positions[:, 2] - (z[i] + gaps[i] / 2)) % Lz
        at.pbc = [True, True, False]
        kw["poissonsolver"] = {"dipolelayer": "xy"}
    at.calc = GPAW(**kw)
    e = float(at.get_potential_energy())
    save(key, {"E": e, "geom": a.name, "ecut": a.ecut, "kd": a.kd, "kpts": kpts,
               "slab": a.slab, "dipole": a.dipole, "mag": float(at.get_magnetic_moment())})
    parprint(f"{key}: E = {e:.6f} eV  kpts={kpts}")

else:
    from gpaw import restart
    from ase.vibrations import Vibrations
    key = f"zpe_{a.name}"
    if key in load():
        parprint("skip", key); sys.exit(0)
    at, calc = restart(f"{a.name}.gpw", txt=f"conv_{key}.txt")
    iH = [i for i, s in enumerate(at.get_chemical_symbols()) if s == "H"]
    vib = Vibrations(at, indices=iH, name=f"vib_{a.name}", delta=a.delta, nfree=2)
    vib.run()
    en = vib.get_energies()                       # eV, complex for imaginary modes
    real = [float(e.real) for e in en if abs(e.imag) < 1e-6 and e.real > 0]
    zpe = 0.5 * sum(real)
    save(key, {"ZPE": zpe, "modes_meV": [round(1000 * float(abs(e)), 2) * (1 if abs(e.imag) < 1e-6 else -1)
                                         for e in en], "H_index": iH, "delta": a.delta})
    parprint(f"{key}: ZPE = {zpe:.4f} eV, modes (meV) {[round(1000 * abs(e), 1) for e in en]}")
