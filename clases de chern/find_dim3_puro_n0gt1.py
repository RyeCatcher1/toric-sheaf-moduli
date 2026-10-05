"""
find_dim3_puro_n0gt1.py -- search for M(r=2,c1,c2) with dim M >= 2 that has
a fixed component with n_zero = 2, AND for which M = \\bar M genuinely (no
torsion sheaf is actually stable at any lower c2_base down to the
Bogomolov floor) -- checked empirically, not assumed from the Bogomolov
bound alone (Bogomolov is necessary, not sufficient, for a stable bundle
to exist at a given c2_base -- c2 can sit well above the Bogomolov floor,
with plenty of room for dim M, while every c2_base below it still happens
to be empty for this particular surface/c1/H).

Small & fast: c1 in a +-C1_BOX box, a short H list per surface,
search_stable(max_delta=MAX_DELTA) ONCE per (c1,H) (gives every c2 that
occurs in one pass); for each c2 present with room (dim M >= 2) and above
the Bogomolov floor, check for an n_zero=2 hit at that c2 layer and verify
every c2_base below it (down to the Bogomolov floor) is empty.

Run:  python find_dim3_puro_n0gt1.py [C1_BOX] [MAX_DELTA]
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
    ("P2",  [(1, 0), (0, 1), (-1, -1)], [[1], [2], [3]]),
    ("F0",  [(1, 0), (0, 1), (-1, 0), (0, -1)], [[1, 1], [1, 2], [2, 1], [1, 3], [3, 1]]),
    ("F1",  [(1, 0), (0, 1), (-1, 1), (0, -1)], [[1, 2], [2, 3], [1, 1], [3, 4]]),
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
     [[2, 3, 2], [1, 1, 1], [2, 1, 2], [1, 2, 1], [1, 2, 2]]),
    ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
     [[1, 2, 2, 1], [2, 3, 3, 2], [1, 1, 1, 1]]),
]
TARGET_NZERO = 2


def iv_factory(M, k):
    def iv(a, b):
        return sum(a[x] * b[y] * M[x][y] for x in range(k) for y in range(k))
    return iv


def bogomolov_min_c2(c1sq):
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
            c2_floor = bogomolov_min_c2(c1sq)

            for H in Hs:
                HD = [iv(H, D[i]) for i in range(e)]
                if any(h <= 0 for h in HD):
                    continue
                if iv(list(c1), H) % 2 == 0:
                    continue

                vbs = search_stable(fan, D, M, list(c1), H, max_delta=max_delta)
                c2_present = sorted(set(v["c2"] for v in vbs))

                for c2 in c2_present:
                    if c2 <= c2_floor:
                        continue
                    dimM = 4 * c2 - c1sq - 3
                    if dimM < TARGET_NZERO:
                        continue

                    target_vbs = [v for v in vbs if v["c2"] == c2]
                    hit = None
                    for vb in target_vbs:
                        bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
                        ext1 = compute_ext1(bundle, fan)
                        wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
                        if wc["zero"] == TARGET_NZERO:
                            hit = (vb, wc)
                            break
                    if hit is None:
                        continue

                    lower_nonempty = [c2b for c2b in range(c2 - 1, c2_floor - 1, -1)
                                      if c2b in c2_present]
                    if lower_nonempty:
                        print(f"  (skip) {name} c1={list(c1)} H={H} c2={c2} "
                             f"dimM={dimM}: n_zero=2 hit, but c2_base="
                             f"{lower_nonempty} ALSO has stable bundles -> not "
                             f"pure d=0", flush=True)
                        continue

                    vb, wc = hit
                    active = [i for i in range(e) if vb["deltas"][i] > 0]
                    w = [HD[i] * vb["deltas"][i] for i in active]
                    print(f"\n*** HIT: dim M = {dimM}, M = Mbar (verified empty "
                         f"below), n_zero = {wc['zero']} ***")
                    print(f"  surface = {name}   rays = {rays}")
                    print(f"  H = {H}   c1 = {list(c1)}   c1^2 = {c1sq}   c2 = {c2}   "
                         f"(Bogomolov floor c2 >= {c2_floor}, checked c2_base "
                         f"{c2 - 1}..{c2_floor} all empty)")
                    print(f"  A = {vb['A']}   Delta = {vb['deltas']}   "
                         f"pattern = {vb['pattern']}")
                    print(f"  active rays = {active}   n = {len(active)}   "
                         f"weights w_rho = {w}")
                    print(f"  n_i = {wc['n_i']}   n_zero = {wc['zero']}")
                    print(f"  F = (P^1)^{len(active)} //_w PGL_2")
                    return
    print("no hit -- widen c1_box / max_delta, or add surfaces")


if __name__ == "__main__":
    box = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    md = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    print(f"searching dim M>={TARGET_NZERO}, n_zero={TARGET_NZERO}, M=Mbar verified "
         f"empty below   (c1_box={box}, max_delta={md})\n")
    hunt(c1_box=box, max_delta=md)
