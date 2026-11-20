import json
r = json.load(open('results.json'))
ev = 16.0218
A = r['gb']['area']
def have(*k):
    return all(x in r for x in k)
def w(c, ref):
    return (r[c]['E'] - r[ref]['E']) / A * ev
if have('gb_cleaved_relaxed', 'gb_k1', 'gb_cleaved'):
    print("W_sep clean: rigid %.3f  relaxed %.3f J/m2" % (
        w('gb_cleaved', 'gb_k1'), w('gb_cleaved_relaxed', 'gb_k1')))
if have('gbH_0_cleaved_relaxed', 'gbH_0_k1', 'gbH_0_cleaved'):
    print("W_sep with H: rigid %.3f  relaxed %.3f J/m2" % (
        w('gbH_0_cleaved', 'gbH_0_k1'),
        w('gbH_0_cleaved_relaxed', 'gbH_0_k1')))
need = ('gbH_0_cleaved_relaxed', 'gb_cleaved_relaxed',
        'bulkH_0', 'bulk', 'gbH_0', 'gb')
if have(*need):
    e_bulk = r['bulkH_0']['E'] - r['bulk']['E']
    e_gb = (r['gbH_0']['E'] - r['gb']['E']) - e_bulk
    e_fs = (r['gbH_0_cleaved_relaxed']['E']
            - r['gb_cleaved_relaxed']['E']) - e_bulk
    print("H segregation to GB:           %+.3f eV" % e_gb)
    print("H segregation to free surface: %+.3f eV" % e_fs)
    print("change in W_sep per H = E_FS - E_GB = %+.3f eV" % (e_fs - e_gb))
    print("(negative = embrittling)")
