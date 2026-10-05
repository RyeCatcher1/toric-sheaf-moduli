"""
find_d0_n0gt1.py -- small, fast search for a VECTOR BUNDLE (d=0, no torsion)
locus of M(r=2,c1,c2) with n_zero > 1, i.e. a torus-fixed component
F = (P^1)^n //_w PGL_2 of complex dimension >= 2 (n >= 5 active rays),
restricted to the bundle layer only (search_stable never touches torsion
sheaves, so every hit here is automatically d=0).

Small & fast: c1 in a +-1 box, one fixed ample H per surface,
search_stable(max_delta=1).  Stops at the first hit.

Run:  python find_d0_n0gt1.py
"""
import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_general import build_fan_from_rays, build_bundle, search_stable, compute_ext1
from betti_helpers import classify_weights_fast

# (name, rays, ample H in the Pic basis) -- smallest surfaces first
SURFACES = [
    ("P2",    [(1, 0), (0, 1), (-1, -1)], [1]),
    ("F0",    [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 1]),
    ("F1",    [(1, 0), (0, 1), (-1, 1), (0, -1)], [1, 2]),
    ("dP7",   [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [2, 3, 2]),
    ("dP6",   [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)], [1, 2, 2, 1]),
    ("dP6b7", [(1, 0), (0, 1), (-1, 2), (-1, 1), (-1, 0), (0, -1), (1, -1)],
     [1, 2, 4, 3, 1]),
]
C1_BOX = 1
MAX_DELTA = 1
MIN_NZERO = 2                    # n_zero > 1


def iv_factory(M, k):
    def iv(a, b):
        return sum(a[x] * b[y] * M[x][y] for x in range(k) for y in range(k))
    return iv


def hunt():
    for name, rays, H in SURFACES:
        fan, D, M = build_fan_from_rays(rays)
        e, k = len(rays), len(fan.pic_basis)
        iv = iv_factory(M, k)
        HD = [iv(H, D[i]) for i in range(e)]
        print(f"[{name}] {e} rays, Pic rank {k}, H={H}, H.D_i={HD}", flush=True)

        for c1 in itertools.product(range(-C1_BOX, C1_BOX + 1), repeat=k):
            if all(x % 2 for x in c1):                # all-odd c1: skip (twist)
                continue
            if iv(list(c1), H) % 2 == 0:               # need c1.H odd
                continue
            vbs = search_stable(fan, D, M, list(c1), H, max_delta=MAX_DELTA)
            for vb in vbs:
                bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
                ext1 = compute_ext1(bundle, fan)
                wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
                if wc["zero"] >= MIN_NZERO:
                    active = [i for i in range(e) if vb["deltas"][i] > 0]
                    w = [HD[i] * vb["deltas"][i] for i in active]
                    c1sq = iv(list(c1), c1)
                    dimM = 4 * vb["c2"] - c1sq - 3
                    print("\n*** HIT: vector-bundle locus (d=0) with n_zero > 1 ***")
                    print(f"  surface = {name}   rays = {rays}")
                    print(f"  H = {H}   c1 = {list(c1)}   c1^2 = {c1sq}   c2 = {vb['c2']}"
                         f"   dim M = {dimM}")
                    print(f"  A = {vb['A']}   Delta = {vb['deltas']}   "
                         f"pattern = {vb['pattern']}")
                    print(f"  active rays (Delta>0) = {active}   n = {len(active)}   "
                         f"weights w_rho=(H.D)*Delta = {w}")
                    print(f"  n_i = {wc['n_i']}   n_zero = {wc['zero']}   "
                         f"(complex dim of F)")
                    print(f"  F = (P^1)^{len(active)} //_w PGL_2")
                    print(f"  BB contribution: t^{2*wc['n_i']} * (1+t^2)^{wc['zero']}")
                    return
    print("no hit in this small box -- widen C1_BOX / MAX_DELTA, or add surfaces")


if __name__ == "__main__":
    print(f"searching for a d=0 (bundle) locus with n_zero >= {MIN_NZERO}   "
         f"(c1_box={C1_BOX}, max_delta={MAX_DELTA})\n")
    hunt()
