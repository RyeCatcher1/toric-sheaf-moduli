"""
find_n0_example.py -- minimal, fast search for the SMALLEST example where a
torus-fixed VECTOR BUNDLE locus of M(r=2,c1,c2) has n_zero >= MIN_NZERO, i.e.
where a positive-dimensional fixed component  F=(P^1)^n //_w PGL_2  (a
polygon-space / Mbar_{0,n}-type locus) of complex dimension >= MIN_NZERO
first shows up in the moduli of bundles.

Small & fast: c1 in a +-C1_BOX box, ONE fixed (known-ample) H per surface,
search_stable(max_delta=MAX_DELTA).  Stops at the first hit.

Run:  python find_n0_example.py [MIN_NZERO] [C1_BOX] [MAX_DELTA]
      python find_n0_example.py 2          # look for n_zero >= 2 (dim F >= 2)
"""
import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_general import build_fan_from_rays, build_bundle, search_stable, compute_ext1
from betti_helpers import classify_weights_fast

# (name, rays, ample H in the Pic basis)  -- smallest surfaces first
SURFACES = [
    ("P2",    [(1, 0), (0, 1), (-1, -1)], [1]),
    ("F0",    [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 1]),
    ("F1",    [(1, 0), (0, 1), (-1, 1), (0, -1)], [1, 2]),
    ("dP7",   [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [2, 3, 2]),
    ("dP6",   [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)], [1, 2, 2, 1]),
    ("dP6b7", [(1, 0), (0, 1), (-1, 2), (-1, 1), (-1, 0), (0, -1), (1, -1)],
     [1, 2, 4, 3, 1]),
]
def iv_factory(M, k):
    def iv(a, b):
        return sum(a[x] * b[y] * M[x][y] for x in range(k) for y in range(k))
    return iv


def hunt(min_nzero=1, c1_box=1, max_delta=1):
    for name, rays, H in SURFACES:
        fan, D, M = build_fan_from_rays(rays)
        e, k = len(rays), len(fan.pic_basis)
        iv = iv_factory(M, k)
        HD = [iv(H, D[i]) for i in range(e)]
        print(f"[{name}] {e} rays, Pic rank {k}, H={H}, H.D_i={HD}", flush=True)

        for c1 in itertools.product(range(-c1_box, c1_box + 1), repeat=k):
            if all(x % 2 for x in c1):                # all-odd c1: skip (twist)
                continue
            if iv(list(c1), H) % 2 == 0:               # need c1.H odd
                continue
            vbs = search_stable(fan, D, M, list(c1), H, max_delta=max_delta)
            for vb in vbs:
                bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
                ext1 = compute_ext1(bundle, fan)
                wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
                if wc["zero"] >= min_nzero:
                    active = [i for i in range(e) if vb["deltas"][i] > 0]
                    w = [HD[i] * vb["deltas"][i] for i in active]
                    print("\n*** HIT ***")
                    print(f"  surface = {name}   rays = {rays}")
                    print(f"  H = {H}   c1 = {list(c1)}   c2 = {vb['c2']}")
                    print(f"  A = {vb['A']}   Delta = {vb['deltas']}   "
                         f"pattern = {vb['pattern']}")
                    print(f"  active rays (Delta>0) = {active}   "
                         f"n = {len(active)}   weights w_rho=(H.D)*Delta = {w}")
                    print(f"  n_i = {wc['n_i']}   n_zero = {wc['zero']}   "
                         f"(= complex dim of the fixed component F)")
                    print(f"  F = (P^1)^{len(active)} //_w PGL_2   "
                         f"[Mbar_0,{len(active)}-type polygon space]")
                    print(f"  BB contribution: t^{2*wc['n_i']} * (1+t^2)^{wc['zero']}")
                    return
    print("no hit in this small box -- widen c1_box / max_delta, or add surfaces")


if __name__ == "__main__":
    nz = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    box = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    md = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    print(f"searching for n_zero >= {nz}   (c1_box={box}, max_delta={md})\n")
    hunt(min_nzero=nz, c1_box=box, max_delta=md)
