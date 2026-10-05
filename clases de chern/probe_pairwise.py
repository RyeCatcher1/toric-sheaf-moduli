"""
probe_pairwise.py -- for the dim-3 scan region (c1^2 = -2, c2 = 1), does the
"weights pairwise linearly independent at each fixed point" check (CHECK 1)
EVER fail?  Prints every evaluated (surface, c1, H) with the 4 check flags and
dumps the offending weight pairs whenever CHECK 1 fails.
"""
import io
import os
import sys
import time
from contextlib import redirect_stdout
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_general import build_fan_from_rays
from gkm_kx import (fixed_points_from_moduli, check_pairwise_independent,
                    check_finitely_many_fixed_points, bb_poincare, is_palindromic,
                    build_edges, default_general_weight)
from search_km3_ample import (generate_surfaces, make_iv, enumerate_c1,
                              enumerate_H)

MAXRAYS = int(sys.argv[1]) if len(sys.argv) > 1 else 6
NSURF = int(sys.argv[2]) if len(sys.argv) > 2 else 30
NC1 = int(sys.argv[3]) if len(sys.argv) > 3 else 6
NH = int(sys.argv[4]) if len(sys.argv) > 4 else 3
MAXD = int(sys.argv[5]) if len(sys.argv) > 5 else 4
TBUD = float(sys.argv[6]) if len(sys.argv) > 6 else 900.0

surfaces = generate_surfaces(MAXRAYS, NSURF)
print(f"{len(surfaces)} surfaces (<= {MAXRAYS} rays)\n", flush=True)

n_eval = 0
n_c1_fail = 0
n_c2_fail = 0
fails = []
t0 = time.time()

for nm, rays in surfaces:
    if time.time() - t0 > TBUD:
        print("[time budget hit]")
        break
    e = len(rays)
    k = e - 2
    fan, D_in_basis, int_matrix = build_fan_from_rays(list(rays))
    c1s = enumerate_c1(int_matrix, k, 3, -2, NC1)
    Hs = enumerate_H(int_matrix, D_in_basis, k, e, 5, NH)
    for c1 in c1s:
        for H in Hs:
            if time.time() - t0 > TBUD:
                break
            n_eval += 1
            try:
                with redirect_stdout(io.StringIO()):
                    fps, extra = fixed_points_from_moduli(rays, list(H), list(c1),
                                                          1, max_delta=MAXD)
                if not fps:
                    continue
                ok1, per_pt = check_pairwise_independent(fps)
                ok2, offs = check_finitely_many_fixed_points(fps)
                xi = default_general_weight(2)
                pal = uniq = None
                if ok2:
                    poin = bb_poincare(fps, xi)
                    pal = is_palindromic(poin, fps[0].dim)
                if ok1 and ok2:
                    uniq = build_edges(fps, xi)["unique"]
            except Exception as ex:
                print(f"  [err] {nm} c1={list(c1)} H={list(H)}: {ex}", flush=True)
                continue

            if not ok1:
                n_c1_fail += 1
            if not ok2:
                n_c2_fail += 1
            flag = "" if ok1 else "   <<< CHECK1 FAIL (proportional weights)"
            print(f"  {nm:<12} c1={str(list(c1)):<14} H={str(list(H)):<14} "
                  f"dim={fps[0].dim} pts={len(fps)}  "
                  f"pairwise={ok1} finite={ok2} palindromic={pal} unique={uniq}{flag}",
                  flush=True)
            if not ok1:
                for name, bad in per_pt.items():
                    if not bad:
                        continue
                    fp = next(f for f in fps if f.name == name)
                    for (a, b) in bad:
                        print(f"        {name}: weight[{a}]={fp.weights[a]}  ||  "
                              f"weight[{b}]={fp.weights[b]}", flush=True)
                fails.append((nm, list(c1), list(H)))

print("\n" + "=" * 70)
print(f"evaluated {n_eval}   CHECK1 (pairwise l.i.) failures: {n_c1_fail}   "
      f"CHECK2 (finite) failures: {n_c2_fail}   ({time.time()-t0:.0f}s)")
if fails:
    print("cases with proportional weights:")
    for f in fails:
        print("   ", f)
else:
    print("=> in this whole region, CHECK 1 never failed: at every fixed point "
          "the tangent weights were pairwise linearly independent.")
