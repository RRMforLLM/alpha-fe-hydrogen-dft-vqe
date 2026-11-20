import json, os, re, sys
name = sys.argv[1]
fs = [f for f in (f"{name}_cr_restart.txt", f"{name}_cr.txt") if os.path.exists(f)]
txt = open(max(fs, key=os.path.getmtime)).read()
free = [float(x) for x in re.findall(r"Free energy:\s+(-?\d+\.\d+)", txt)]
ext = [float(x) for x in re.findall(r"Extrapolated:\s+(-?\d+\.\d+)", txt)]
log = [l.split() for l in open(f"{name}_cr_relax.log") if l.startswith("BFGS")]
e_log, fmax = float(log[-1][3]), float(log[-1][4])
print("last logged step: E_free=%.6f fmax=%.3f; last SCF: E_free=%.6f E_extrap=%.6f" % (e_log, fmax, free[-1], ext[-1]))
assert abs(free[-1] - e_log) < 2e-4, "last SCF is not the last logged step, do not record"
r = json.load(open("results.json"))
r[f"{name}_cleaved_relaxed"] = {"E": ext[-1], "area": r["gb"]["area"], "fmax": fmax, "stopped_early": True}
json.dump(r, open("results.json", "w"), indent=2)
print("recorded")
