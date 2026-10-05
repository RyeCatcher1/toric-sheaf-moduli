"""
find_c2min_n0gt1.py -- search for M(r=2,c1,c2) made ENTIRELY of vector
bundles (d=0 only) that still has a torus-fixed component with n_zero > 1
(dim F >= 2, n >= 5 active rays).

"c2 minimal" is NOT "c2=1": the real condition for max_d=0 (no torsion
layer possible at all) is the Bogomolov bound c2_base >= ceil(c1^2/4) -- see
betti_general.compute_betti / moduli_viewer_general.precompute_all_loci,
which now derive max_d from this bound.  So here we take, for each c1, the
UNIQUE Bogomolov-minimal c2 = ceil(c1^2/4): by construction max_d =
c2 - ceil(c1^2/4) = 0, so if stable bundles exist there at all, that moduli
is honestly pure d=0, no torsion strata to worry about.

Small & fast: c1 in a +-C1_BOX box, a short list of H per surface,
search_stable(max_delta=MAX_DELTA), filtered to c2 == ceil(c1^2/4).  Stops
at the first hit.

Run:  python find_c2min_n0gt1.py [C1_BOX] [MAX_DELTA]
"""
import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_general import build_fan_from_rays, build_bundle, search_stable, compute_ext1
from betti_helpers import classify_weights_fast

SURFACES = [
    ("P2",  [(1, 0), (0, 1), (-1, -1)], [[1]]),
    ("F0",  [(1, 0), (0, 1), (-1, 0), (0, -1)], [[1, 1], [1, 2], [2, 1]]),
    ("F1",  [(1, 0), (0, 1), (-1, 1), (0, -1)], [[1, 2], [2, 3], [1, 1]]),
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
     [[2, 3, 2], [1, 1, 1], [2, 1, 2], [1, 2, 1]]),
    ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
     [[1, 2, 2, 1], [2, 3, 3, 2], [1, 1, 1, 1]]),
]
MIN_NZERO = 2


def iv_factory(M, k):
    def iv(a, b):
        return sum(a[x] * b[y] * M[x][y] for x in range(k) for y in range(k))
    return iv


def bogomolov_min_c2(c1sq):
    """ceil(c1sq/4): the smallest c2 for which a semistable rank-2 sheaf
    with this c1^2 can possibly exist (Delta_Bog = 4c2-c1^2 >= 0)."""
    return -(-c1sq // 4)


def hunt(c1_box=2, max_delta=1):
    for name, rays, Hs in SURFACES:
        fan, D, M = build_fan_from_rays(rays)
        e, k = len(rays), len(fan.pic_basis)
        iv = iv_factory(M, k)
        print(f"[{name}] {e} rays, Pic rank {k}", flush=True)

        for c1 in itertools.product(range(-c1_box, c1_box + 1), repeat=k):
            if all(x % 2 for x in c1):
                continue
            c1sq = iv(list(c1), c1)
            c2_bogo = bogomolov_min_c2(c1sq)
            dimM = 4 * c2_bogo - c1sq - 3
            if dimM < 2:                 # can't fit an n_zero>=2 component
                continue
            for H in Hs:
                HD = [iv(H, D[i]) for i in range(e)]
                if any(h <= 0 for h in HD):
                    continue
                if iv(list(c1), H) % 2 == 0:
                    continue
                vbs = search_stable(fan, D, M, list(c1), H, max_delta=max_delta)
                for vb in vbs:
                    if vb["c2"] != c2_bogo:   # Bogomolov-minimal: max_d=0, pure bundles
                        continue
                    bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
                    ext1 = compute_ext1(bundle, fan)
                    wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
                    if wc["zero"] >= MIN_NZERO:
                        active = [i for i in range(e) if vb["deltas"][i] > 0]
                        w = [HD[i] * vb["deltas"][i] for i in active]
                        print("\n*** HIT: c2 = ceil(c1^2/4) (Bogomolov-minimal, "
                             f"max_d=0, PURE vector-bundle moduli) with "
                             f"n_zero={wc['zero']} ***")
                        print(f"  surface = {name}   rays = {rays}")
                        print(f"  H = {H}   c1 = {list(c1)}   c1^2 = {c1sq}   "
                             f"c2 = {c2_bogo}   dim M = {dimM}")
                        print(f"  A = {vb['A']}   Delta = {vb['deltas']}   "
                             f"pattern = {vb['pattern']}")
                        print(f"  active rays = {active}   n = {len(active)}   "
                             f"weights w_rho = {w}")
                        print(f"  n_i = {wc['n_i']}   n_zero = {wc['zero']}")
                        print(f"  F = (P^1)^{len(active)} //_w PGL_2")
                        print(f"  BB contribution: t^{2*wc['n_i']} * (1+t^2)^{wc['zero']}")
                        return
    print("no hit -- widen c1_box / max_delta, or add surfaces")


if __name__ == "__main__":
    box = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    md = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    print(f"searching c2=ceil(c1^2/4) (Bogomolov-minimal, pure v.b. moduli) "
         f"for n_zero >= {MIN_NZERO}   (c1_box={box}, max_delta={md})\n")
    hunt(c1_box=box, max_delta=md)
