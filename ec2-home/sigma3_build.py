#!/usr/bin/env python
"""
Periodic Sigma3 (112) coherent twin bicrystal in BCC Fe (two boundaries per cell),
a matching perfect-bulk reference cell, interstitial-site finder, and rigid cleaver.

Frame: x=[1-10], y=[11-1], z=[112].
  Lx = a*sqrt(2), Ly = a*sqrt(3), (112) layer spacing d = a/sqrt(6), 2 atoms/layer.

Construction: grain A = layers 0..N-1 (N = n_half+1). Reflect A about its top layer
(z' = 2*z_top - z), drop the duplicated mirror layers, cell height c = 2*n_half*d.
Boundaries sit at z = 0 (== c) and z = n_half*d, both on atomic layers.
n_half must be a multiple of 3 so the perfect-bulk reference (2*n_half layers) is periodic.

Usage: python sigma3_build.py [a=2.83] [n_half=9]
"""
import sys
import numpy as np
from ase import Atoms
from ase.neighborlist import neighbor_list
from ase.geometry import get_distances


def _rot():
    ex = np.array([1, -1, 0]) / np.sqrt(2)
    ey = np.array([1, 1, -1]) / np.sqrt(3)
    ez = np.array([1, 1, 2]) / np.sqrt(6)
    return np.vstack([ex, ey, ez])


def _oriented_lattice(a, nlayers):
    """BCC atoms in the (x,y,z)=([1-10],[11-1],[112]) frame, layers 0..nlayers-1, one xy cell."""
    R = _rot()
    Lx, Ly, d = a * np.sqrt(2), a * np.sqrt(3), a / np.sqrt(6)
    pts = []
    rng = range(-3 * nlayers - 6, 3 * nlayers + 7)
    for i in rng:
        for j in range(-8, 9):
            for k in range(-8, 9):
                for b in ((0, 0, 0), (0.5, 0.5, 0.5)):
                    p = a * (np.array([i, j, k]) + np.array(b))
                    pts.append(R @ p)
    pts = np.array(pts)
    eps = 1e-4
    m = (
        (pts[:, 0] > -eps) & (pts[:, 0] < Lx - eps)
        & (pts[:, 1] > -eps) & (pts[:, 1] < Ly - eps)
        & (pts[:, 2] > -eps) & (pts[:, 2] < (nlayers - 1) * d + eps)
    )
    pts = pts[m]
    pts[:, 0] %= Lx
    pts[:, 1] %= Ly
    layer = np.rint(pts[:, 2] / d).astype(int)
    assert np.allclose(pts[:, 2], layer * d, atol=1e-6), "z not on (112) layers"
    for L in range(nlayers):
        assert (layer == L).sum() == 2, f"layer {L} has {(layer == L).sum()} atoms, expected 2"
    return pts, layer


def build_bicrystal(a=2.83, n_half=9):
    assert n_half % 3 == 0, "n_half must be a multiple of 3 (bulk reference periodicity)"
    d = a / np.sqrt(6)
    N = n_half + 1
    pts, layer = _oriented_lattice(a, N)
    zt = (N - 1) * d
    grainA = pts.copy()
    keep = (layer >= 1) & (layer <= N - 2)             # layers to mirror, excluding both planes
    refl = pts[keep].copy()
    refl[:, 2] = 2 * zt - refl[:, 2]
    pos = np.vstack([grainA, refl])
    cell = [a * np.sqrt(2), a * np.sqrt(3), 2 * n_half * d]
    at = Atoms("Fe" * len(pos), positions=pos, cell=cell, pbc=True)
    at.info["z_gb"] = [0.0, n_half * d]
    return at


def build_bulk_cell(a=2.83, n_half=9):
    """Perfect crystal in the identical cell (same atom count, same k-mesh)."""
    assert n_half % 3 == 0
    d = a / np.sqrt(6)
    nl = 2 * n_half
    pts, _ = _oriented_lattice(a, nl + 1)
    pts = pts[pts[:, 2] < nl * d - 1e-6]
    cell = [a * np.sqrt(2), a * np.sqrt(3), nl * d]
    return Atoms("Fe" * len(pts), positions=pts, cell=cell, pbc=True)


def check_structure(at, a, label=""):
    """Sanity checks. Returns True if everything is within sane bounds."""
    ok = True
    n = len(at)
    v_atom = at.get_volume() / n
    v_ref = a**3 / 2
    dmin = neighbor_list("d", at, 3.0).min()
    nn_ref = a * np.sqrt(3) / 2
    i, d = neighbor_list("id", at, 0.9 * a * 1.0 + 0.0)  # first-shell cutoff ~0.9a (nn=0.866a, nnn=1.0a)
    cn = np.bincount(i, minlength=n)
    print(f"[{label}] atoms={n}  V/atom={v_atom:.3f} (bulk {v_ref:.3f})  "
          f"min dist={dmin:.3f} (bulk nn {nn_ref:.3f})  CN(8) fraction={(cn == 8).mean():.2f}")
    if abs(v_atom / v_ref - 1) > 0.03:
        print("  !! volume/atom deviates >3% from bulk"); ok = False
    if dmin < 0.9 * nn_ref:
        print("  !! atoms too close (possible overlapping duplicated layer)"); ok = False
    if (cn == 0).any():
        print("  !! isolated atoms"); ok = False
    return ok


def find_sites(at, z0, halfwidth=1.5, step=0.2, n=4, min_sep=1.5):
    """Largest interstitial holes within |z-z0|<halfwidth (orthorhombic cell). Returns [(pos, dist_to_nearest_Fe)]."""
    L = at.cell.lengths()
    xs = np.arange(0, L[0], step)
    ys = np.arange(0, L[1], step)
    zs = np.arange(z0 - halfwidth, z0 + halfwidth + 1e-9, step)
    G = np.array([[x, y, z] for x in xs for y in ys for z in zs])
    _, D = get_distances(G, at.positions, cell=at.cell, pbc=True)
    dm = D.min(axis=1)
    order = np.argsort(-dm)
    picked = []
    for idx in order:
        p = G[idx]
        if all(np.linalg.norm(get_distances(p, q, cell=at.cell, pbc=True)[1]) > min_sep for q, _ in picked):
            picked.append((p, dm[idx]))
        if len(picked) == n:
            break
    return picked


def add_H(at, pos):
    new = at.copy()
    new.info = dict(at.info)
    new += Atoms("H", positions=[pos])
    return new


def cleave(at, z_plane, vac=15.0, h_side="below", d_tol=0.6):
    """Rigidly open a gap right above the atomic layer at z_plane. Everything above shifts by vac.
    H stays with the lower grain if h_side == 'below' (else moves with the upper one)."""
    new = at.copy()
    pos = new.positions
    for i, s in enumerate(new.get_chemical_symbols()):
        if s == "H":
            if h_side == "above":
                pos[i, 2] += vac
        elif pos[i, 2] > z_plane + d_tol:
            pos[i, 2] += vac
    new.positions = pos
    cell = new.cell.copy()
    cell[2, 2] += vac
    new.set_cell(cell, scale_atoms=False)
    return new


if __name__ == "__main__":
    a = float(sys.argv[1]) if len(sys.argv) > 1 else 2.83
    n_half = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    from ase.io import write

    gb = build_bicrystal(a, n_half)
    bk = build_bulk_cell(a, n_half)
    ok1 = check_structure(gb, a, "bicrystal")
    ok2 = check_structure(bk, a, "bulk")
    assert len(gb) == len(bk), f"atom-count mismatch {len(gb)} vs {len(bk)}"
    print(f"cell (A): {gb.cell.lengths().round(3)}  boundary planes at z = {gb.info['z_gb']}")
    write("gb.xyz", gb)
    write("bulk.xyz", bk)
    z_gb = gb.info["z_gb"][1]
    print("candidate H sites at GB (x, y, z, dist-to-Fe):")
    for k, (p, dd) in enumerate(find_sites(gb, z_gb)):
        print(f"  gbH_{k}: {p.round(3)}  {dd:.3f}")
        write(f"gbH_{k}.xyz", add_H(gb, p))
    print("candidate H sites in bulk:")
    for k, (p, dd) in enumerate(find_sites(bk, z_gb, n=2)):
        print(f"  bulkH_{k}: {p.round(3)}  {dd:.3f}")
        write(f"bulkH_{k}.xyz", add_H(bk, p))
    print("ALL CHECKS PASSED" if (ok1 and ok2) else "CHECKS FAILED, do not run DFT")
