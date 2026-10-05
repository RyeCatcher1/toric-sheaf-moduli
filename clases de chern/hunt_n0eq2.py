"""
hunt_n0eq2.py  --  scan (surface, c1, c2, H) for a torus-fixed VECTOR-BUNDLE
locus of M(r=2,c1,c2) whose Ext^1 has n_zero >= 2, i.e. a positive-dimensional
torus-fixed component F of complex dimension >= 2  (n = #active rays >= 5).

Fast: uses search_stable with max_delta=1 (so Delta_rho in {0,1}), which is a
tiny enumeration, and only calls the (slow, symbolic) compute_ext1 on the
handful of stable bundles it returns.

Run:   python hunt_n0eq2.py
"""
import os
import sys
import itertools

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_general import (build_fan_from_rays, build_bundle, search_stable,
                           compute_ext1)
from betti_helpers import classify_weights_fast

SURFS = [
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]),
    ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]),
    ("F2",  [(1, 0), (0, 1), (-1, 2), (0, -1)]),                 # rho=2, only n<=4
    ("dP5t", [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]),
]

C1_BOX = 2
H_LIST_RHO = {                     # a few ample H per Picard rank
    1: [[1], [2], [3]],
    2: [[1, 1], [1, 2], [2, 1], [1, 3], [3, 1], [2, 3]],
    3: [[1, 1, 1], [2, 3, 2], [1, 2, 1], [2, 1, 2], [3, 2, 3], [1, 3, 2]],
    5: [[1, 1, 1, 1, 1], [2, 3, 5, 3, 2], [1, 2, 3, 2, 1], [2, 2, 3, 2, 2],
        [1, 2, 2, 2, 1]],
}
C2_MAX = 3
MAX_DELTA = 1


def iv_factory(int_matrix, k):
    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y]
                   for x in range(k) for y in range(k))
    return iv


def scan_surface(name, rays):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e = len(rays)
    k = len(fan.pic_basis)
    iv = iv_factory(int_matrix, k)
    Hs = H_LIST_RHO.get(k, [[1] * k])

    hits = []
    best = (-1, None)          # (max n_zero seen, context)
    seen_c1 = set()

    for c1 in itertools.product(range(-C1_BOX, C1_BOX + 1), repeat=k):
        if all(x % 2 for x in c1):            # all-odd c1 -> nothing (twist)
            continue
        c1 = tuple(c1)
        c1sq = iv(c1, c1)
        # need some c2<=C2_MAX with dim M >= 2
        if not any(2 <= 4 * c2 - c1sq - 3 for c2 in range(1, C2_MAX + 1)):
            continue
        key = tuple(sorted((c1[i] % 2, i) for i in range(k)))   # c1 mod 2 rep
        if (key, c1sq) in seen_c1:
            continue
        seen_c1.add((key, c1sq))

        for H in Hs:
            HD = [iv(H, D_in_basis[i]) for i in range(e)]
            if any(h <= 0 for h in HD):
                continue
            if iv(list(c1), H) % 2 == 0:      # c1.H must be odd
                continue
            try:
                vbs = search_stable(fan, D_in_basis, int_matrix, list(c1), H,
                                    max_delta=MAX_DELTA)
            except Exception:
                continue
            for vb in vbs:
                c2 = vb["c2"]
                if not (1 <= c2 <= C2_MAX):
                    continue
                dimM = 4 * c2 - c1sq - 3
                if dimM < 2:
                    continue
                nactive = sum(1 for d in vb["deltas"] if d > 0)
                if nactive < 5:
                    continue
                try:
                    bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
                    ext1 = compute_ext1(bundle, fan)
                except Exception:
                    continue
                wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
                nz = wc["zero"]
                w = [HD[i] * vb["deltas"][i] for i in range(e) if vb["deltas"][i] > 0]
                ctx = dict(surface=name, rays=rays, H=list(H), c1=list(c1), c2=c2,
                           dimM=dimM, A=vb["A"], deltas=vb["deltas"],
                           pattern=str(vb["pattern"]), nactive=nactive,
                           weights=w, n_i=wc["n_i"], n_zero=nz,
                           ext1dim=sum(v for v in ext1.values() if v > 0) if ext1 else 0)
                if nz > best[0]:
                    best = (nz, ctx)
                if nz >= 2:
                    hits.append(ctx)
                    print("  *** HIT n_zero =", nz)
                    for kk, vv in ctx.items():
                        print(f"      {kk} = {vv}")
                    sys.stdout.flush()
    return hits, best


def main():
    all_hits = []
    for name, rays in SURFS:
        print("=" * 70)
        print(name, rays)
        print("=" * 70, flush=True)
        hits, best = scan_surface(name, rays)
        all_hits += hits
        print(f"  {name}: {len(hits)} hits with n_zero>=2;  "
              f"max n_zero seen = {best[0]}")
        if best[1] and best[0] >= 1:
            b = best[1]
            print(f"    best: c1={b['c1']} H={b['H']} c2={b['c2']} "
                  f"nactive={b['nactive']} n_i={b['n_i']} n_zero={b['n_zero']} "
                  f"weights={b['weights']}")
        sys.stdout.flush()

    print("\n" + "=" * 70)
    print(f"TOTAL n_zero>=2 hits: {len(all_hits)}")
    for h in all_hits:
        print(f"  {h['surface']} c1={h['c1']} H={h['H']} c2={h['c2']} "
              f"n_zero={h['n_zero']} weights={h['weights']} pattern={h['pattern']}")


if __name__ == "__main__":
    main()
