"""
probe_fano_check1.py -- restrict to FANO toric base surfaces, enforce the two
validity rules

    * c1 . H  must be ODD   (rank-2: stable == semistable, fine moduli)
    * the moduli Betti polynomial must be PALINDROMIC (Poincare duality)

and look for a case where the tangent weights at some fixed point of  M  are
NOT pairwise linearly independent (CHECK 1 fails).

Scans  c2 = 1  and  c1^2 in {-2,-1,0}  (dim M = 3,2,1).
"""
import io, os, sys, time
from contextlib import redirect_stdout
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "calculo_numeros_de_betti"))

from betti_general import build_fan_from_rays
from gkm_kx import (fixed_points_from_moduli, bb_poincare, is_palindromic,
                    check_pairwise_independent, default_general_weight)

def fps_i(fps, name):
    return next(f for f in fps if f.name == name)


FANO = {
    "P2":  [(1, 0), (0, 1), (-1, -1)],
    "F0":  [(1, 0), (0, 1), (-1, 0), (0, -1)],
    "F1":  [(1, 0), (0, 1), (-1, 1), (0, -1)],
    "dP7": [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
    "dP6": [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
}

R      = int(sys.argv[1]) if len(sys.argv) > 1 else 3     # |c1 coeff| bound
NC1    = int(sys.argv[2]) if len(sys.argv) > 2 else 14
HMAX   = int(sys.argv[3]) if len(sys.argv) > 3 else 5
NH     = int(sys.argv[4]) if len(sys.argv) > 4 else 6
MAXD   = int(sys.argv[5]) if len(sys.argv) > 5 else 4
TBUD   = float(sys.argv[6]) if len(sys.argv) > 6 else 1200.0
C1SQ   = {-2, -1, 0}

t0 = time.time()
n_eval = 0
n_valid = 0          # odd parity AND palindromic
check1_fail_valid = []
check1_fail_any = []

for nm, rays in FANO.items():
    e = len(rays)
    k = e - 2
    fan, D_in_basis, int_matrix = build_fan_from_rays(list(rays))

    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y] for x in range(k) for y in range(k))

    mK = [sum(D_in_basis[i][a] for i in range(e)) for a in range(k)]   # -K
    fano = all(iv(mK, D_in_basis[i]) > 0 for i in range(e))
    print(f"\n### {nm}: {rays}   -K={mK}   Fano(-K ample)={fano}", flush=True)
    if not fano:
        print("    (skip: base not Fano)")
        continue

    # c1 with small square
    c1s, seen = [], set()
    for coeff in product(range(-R, R + 1), repeat=k):
        if all(c == 0 for c in coeff):
            continue
        if iv(coeff, coeff) not in C1SQ:
            continue
        if tuple(-c for c in coeff) in seen:
            continue
        seen.add(coeff)
        c1s.append(coeff)
        if len(c1s) >= NC1:
            break

    # ample H
    Hs = []
    if all(iv(mK, D_in_basis[i]) > 0 for i in range(e)):
        Hs.append(tuple(mK))
    for coeff in product(range(1, HMAX + 1), repeat=k):
        if all(iv(coeff, D_in_basis[i]) > 0 for i in range(e)):
            Hs.append(coeff)
        if len(Hs) >= NH * 4:
            break
    Hs = Hs[:NH * 4]

    for c1 in c1s:
        if time.time() - t0 > TBUD:
            break
        used_H = 0
        for H in Hs:
            if used_H >= NH or time.time() - t0 > TBUD:
                break
            par = iv(c1, H)
            if par % 2 == 0:          # RULE 1: need c1.H odd
                continue
            used_H += 1
            n_eval += 1
            try:
                with redirect_stdout(io.StringIO()):
                    fps, extra = fixed_points_from_moduli(rays, list(H), list(c1),
                                                          1, max_delta=MAXD)
            except Exception as ex:
                print(f"  [err] {nm} c1={list(c1)} H={list(H)}: {ex}", flush=True)
                continue
            if not fps:
                continue
            dm = fps[0].dim
            xi = default_general_weight(2)
            poin = bb_poincare(fps, xi)
            b = {kk: v for kk, v in extra["betti"].items() if v}
            pal = is_palindromic(poin, dm) and (b == poin)
            ok1, per = check_pairwise_independent(fps)
            valid = pal                      # parity already enforced
            if valid:
                n_valid += 1
            tag = ""
            if not ok1:
                tag = "   <<< CHECK1 FAIL"
                check1_fail_any.append((nm, list(c1), list(H), par, pal, dm, len(fps)))
                if valid:
                    check1_fail_valid.append((nm, list(c1), list(H), par, dm, len(fps),
                                              {n: [(fps_i(fps, n).weights[a], fps_i(fps, n).weights[bb])
                                                    for a, bb in bad]
                                               for n, bad in per.items() if bad}))
            if (not ok1) or (n_eval % 15 == 0):
                print(f"  {nm:<5} c1={str(list(c1)):<15} H={str(list(H)):<13} "
                      f"c1.H={par:<3} dim={dm} pts={len(fps):<2} "
                      f"pairwise={ok1} palindromic={pal}{tag}", flush=True)


print("\n" + "=" * 72)
print(f"evaluated (odd c1.H) = {n_eval}   valid (odd & palindromic) = {n_valid}   "
      f"({time.time()-t0:.0f}s)")
print(f"CHECK1 failures overall (odd c1.H) : {len(check1_fail_any)}")
for r in check1_fail_any:
    print("   any :", r[:5], f"dim={r[5]} pts={r[6]}")
print(f"CHECK1 failures on VALID cases (odd c1.H AND palindromic) : {len(check1_fail_valid)}")
for r in check1_fail_valid:
    print("   VALID:", r[:6])
    for n, pairs in r[6].items():
        for w1, w2 in pairs:
            print(f"          {n}: {w1}  ||  {w2}")
if not check1_fail_valid:
    print("=> on a Fano base, with c1.H odd and palindromic Betti, the tangent "
          "weights were ALWAYS pairwise linearly independent in this scan.")
