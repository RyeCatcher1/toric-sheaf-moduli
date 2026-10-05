"""
hunt_n0eq2_surface.py  --  find a case where M(r=2,c1,c2) is a SURFACE
(dim M = 2, c2 = 1) that is itself a positive-dimensional torus-fixed
component, i.e. every fixed locus has n_zero = 2.  Then M IS a polygon space
(P^1)^5 //_w PGL_2 and its Betti numbers are fully checkable against
polygon_space.polygon_poincare.

Fast: search_stable(max_delta=1), compute_ext1 only on the few stable bundles.

Run:  python hunt_n0eq2_surface.py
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
    ("dP5t", [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]),
    ("dP6",  [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]),
    ("dP7",  [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]),
]
C1_BOX = 3
H_TRY = {
    3: [[2, 3, 2], [1, 2, 1], [2, 1, 2], [1, 1, 1], [3, 2, 3], [2, 3, 3], [3, 3, 2]],
    4: [[1, 2, 2, 1], [2, 3, 3, 2], [1, 1, 1, 1], [2, 1, 1, 2], [1, 2, 1, 2]],
    5: [[2, 3, 5, 3, 2], [1, 2, 3, 2, 1], [2, 2, 3, 2, 2], [1, 2, 2, 2, 1],
        [3, 4, 5, 4, 3], [2, 3, 4, 3, 2]],
}


def main():
    for name, rays in SURFS:
        fan, D, M = build_fan_from_rays(rays)
        e, k = len(rays), len(fan.pic_basis)

        def iv(a, b):
            return sum(a[x] * b[y] * M[x][y] for x in range(k) for y in range(k))

        print("=" * 70)
        print(name, rays, " Pic rank", k)
        print("=" * 70, flush=True)

        for c1 in itertools.product(range(-C1_BOX, C1_BOX + 1), repeat=k):
            if all(x % 2 for x in c1):
                continue
            if iv(c1, c1) != -1:          # dim M = 4*1 - c1^2 - 3 = 2
                continue
            for H in H_TRY.get(k, [[1] * k]):
                HD = [iv(H, D[i]) for i in range(e)]
                if any(h <= 0 for h in HD):
                    continue
                if iv(list(c1), H) % 2 == 0:
                    continue
                try:
                    vbs = search_stable(fan, D, M, list(c1), H, max_delta=1)
                except Exception:
                    continue
                vbs = [v for v in vbs if v["c2"] == 1]
                if not vbs:
                    continue
                nzs = []
                details = []
                for vb in vbs:
                    try:
                        b = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
                        ext1 = compute_ext1(b, fan)
                    except Exception:
                        continue
                    wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
                    nzs.append(wc["zero"])
                    details.append((vb, wc, ext1))
                if not nzs:
                    continue
                print(f"[{name}] c1={list(c1)} H={H}  HD={HD}  "
                      f"#stable(c2=1)={len(details)}  n_zero set={sorted(set(nzs))}",
                      flush=True)
                if max(nzs) >= 2:
                    for vb, wc, ext1 in details:
                        act = [i for i in range(e) if vb["deltas"][i] > 0]
                        w = [HD[i] * vb["deltas"][i] for i in act]
                        print(f"    A={vb['A']} D={vb['deltas']} pat={vb['pattern']}")
                        print(f"      active={act}  w={w}  n_i={wc['n_i']} "
                              f"n_zero={wc['zero']}  "
                              f"ext1dim={sum(v for v in ext1.values() if v>0) if ext1 else 0}")
                    print("    ^^^ CANDIDATE: M is (or contains) a polygon-space surface",
                          flush=True)


if __name__ == "__main__":
    main()
