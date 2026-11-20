import json
r = json.load(open('results.json')); ev = 16.0218   # eV/A^2 -> J/m^2
def w(c, ref): return (r[c]['E'] - r[ref]['E']) / r[c]['area'] * ev
if 'gb_k1' in r:
    print(f"kz effect on gb: E(kz=1) - E(kz=2) = {r['gb_k1']['E'] - r['gb']['E']:+.4f} eV")
for name in ('gb', 'gbH_0'):
    if f'{name}_cleaved' in r and f'{name}_k1' in r:
        print(f"W_sep {name:6s} (same k-mesh, rigid): {w(f'{name}_cleaved', f'{name}_k1'):.3f} J/m2")
if all(k in r for k in ('gb_cleaved', 'gb_k1', 'gbH_0_cleaved', 'gbH_0_k1')):
    print(f"change from H: {w('gbH_0_cleaved','gbH_0_k1') - w('gb_cleaved','gb_k1'):+.3f} J/m2")
