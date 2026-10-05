"""
find_smallest_n0gt1.py -- among (surface, c1, H, c2) with an n_zero>=2
bundle locus, find the one with the SMALLEST dim M (a proxy for smallest
chi(Mbar), since chi grows with dim).  Then hands the winner to
fixed_loci_report.py / loci_cache.py (which now use the Bogomolov-correct
max_d) to compute the honest chi(Mbar) over ALL layers.

Run:  python find_smallest_n0gt1.py [C1_BOX] [MAX_DELTA]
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
     [[2, 3, 2], [1, 1, 1], [2, 1, 2], [1, 2, 1], [1, 2, 2], [1, 1, 2]]),
    ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
     [[1, 2, 2, 1], [2, 3, 3, 2], [1, 1, 1, 1]]),
]
TARGET_NZERO = 2


def iv_factory(M, k):
    def iv(a, b):
        return sum(a[x] * b[y] * M[x][y] for x in range(k) for y in range(k))
    return iv


def scan(c1_box=3, max_delta=1, top=8):
    hits = []      # (dimM, name, rays, H, c1, c2, vb, wc)
    for name, rays, Hs in SURFACES:
        fan, D, M = build_fan_from_rays(rays)
        e, k = len(rays), len(fan.pic_basis)
        iv = iv_factory(M, k)
        print(f"[{name}] {e} rays, Pic rank {k}", flush=True)

        for c1 in itertools.product(range(-c1_box, c1_box + 1), repeat=k):
            if all(x % 2 for x in c1):
                continue
            c1sq = iv(list(c1), c1)
            for H in Hs:
                HD = [iv(H, D[i]) for i in range(e)]
                if any(h <= 0 for h in HD):
                    continue
                if iv(list(c1), H) % 2 == 0:
                    continue
                vbs = search_stable(fan, D, M, list(c1), H, max_delta=max_delta)
                for vb in vbs:
                    dimM = 4 * vb["c2"] - c1sq - 3
                    if dimM < TARGET_NZERO:
                        continue
                    if hits and dimM > hits[-1][0] + 2 and len(hits) >= top:
                        continue          # cheap prune once we have candidates
                    bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
                    ext1 = compute_ext1(bundle, fan)
                    wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
                    if wc["zero"] == TARGET_NZERO:
                        hits.append((dimM, name, rays, H, list(c1), vb["c2"], vb, wc))
                        hits.sort(key=lambda r: r[0])
                        hits[:] = hits[:top]
        if hits:
            print(f"  best dim M so far: {hits[0][0]}  ({hits[0][1]} c1={hits[0][4]} "
                 f"H={hits[0][3]} c2={hits[0][5]})", flush=True)
    return hits


if __name__ == "__main__":
    box = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    md = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    print(f"scanning for smallest dim M with n_zero={TARGET_NZERO}   "
         f"(c1_box={box}, max_delta={md})\n")
    hits = scan(c1_box=box, max_delta=md)
    print("\n" + "=" * 70)
    print(f"top {len(hits)} smallest-dimM hits:")
    for dimM, name, rays, H, c1, c2, vb, wc in hits:
        print(f"  dimM={dimM:3d}  {name:5s} c1={c1} H={H} c2={c2}  "
             f"n_i={wc['n_i']} n_zero={wc['zero']}  A={vb['A']} D={vb['deltas']}")
