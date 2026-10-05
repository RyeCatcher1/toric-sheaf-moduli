"""
quickstart.py -- the whole pipeline on one example, in six short steps.

    python quickstart.py

The same six steps, in Macaulay2 notation, are in  m2/quickstart.m2 .

THE EXAMPLE
    X  = Bl_2 P^2, the toric surface with rays (1,0),(0,1),(-1,1),(0,-1),(1,-1)
    M  = M_H(2, c1, c2), stable rank-2 sheaves on X with
         c1 = (1,1,0)  in the Picard basis {D3, D4, D5}
         c2 = 2
         H  = (1,3,1)

The answer is the del Pezzo threefold V_7 = Bl_pt P^3: a Fano threefold with
Picard rank 2, Fano index 2 and (-K)^3 = 56.
"""
import os
import sys
from contextlib import redirect_stdout
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from numerical_walls_v2 import build_surface      # step 1
from exact_chambers import exact_chambers          # step 3
import gkm_kx                                      # steps 4-6


def quiet(fn, *args, **kwargs):
    """Run fn without its progress output."""
    with open(os.devnull, "w") as devnull, redirect_stdout(devnull):
        return fn(*args, **kwargs)


def poincare(betti):
    terms = []
    for k, b in sorted(betti.items()):
        if b:
            terms.append(str(b) if k == 0 else
                         f"t^{k}" if b == 1 else f"{b}t^{k}")
    return " + ".join(terms)


rays = [(1, 0), (0, 1), (-1, 1), (0, -1), (1, -1)]
c1 = [1, 1, 0]
c2 = 2
H = [1, 3, 1]
MAX_DELTA = 4      # search bound for the fixed-point enumeration (step 4)

# ---------------------------------------------------------------------------
print("1. The surface")
X = build_surface(rays)
mK = [-k for k in X.K]
print(f"   rho = {X.rho}   intersection form on {{D3,D4,D5}} = {X.Q}")
print(f"   D_i^2 = {[X.sq(d) for d in X.D]}")
print(f"   -K = {mK}   (-K)^2 = {X.sq(mK)}")

# ---------------------------------------------------------------------------
print("\n2. The moduli numbers")
c1H = X.dot(c1, H)
print(f"   c1^2 = {X.sq(c1)}   c1.H = {c1H}   (odd, so no strictly semistables)")
print(f"   dim M = 4c2 - c1^2 - 3 = {4 * c2 - X.sq(c1) - 3}")
print(f"   H ample: {all(X.dot(H, d) > 0 for d in X.D)}")

# ---------------------------------------------------------------------------
print("\n3. Walls and chambers (exact, no grid)")
walls, chambers = exact_chambers(rays, c1, c2)
print(f"   {len(walls)} numerical wall(s): {walls}")
print(f"   {len(chambers)} chamber(s); one H per chamber with c1.H odd:")
for signs, Hc in chambers:
    mark = "   <- our H" if Hc == H else ""
    print(f"      signs {signs}  H = {Hc}{mark}")

# ---------------------------------------------------------------------------
print("\n4. Torus-fixed points and their tangent weights Ext^1(E,E)")
fps, extra = quiet(gkm_kx.fixed_points_from_moduli, rays, H, c1, c2, MAX_DELTA)
for fp in fps:
    print(f"   {fp.name}: {fp.weights}")
more, _ = quiet(gkm_kx.fixed_points_from_moduli, rays, H, c1, c2, MAX_DELTA + 1)
print(f"   saturation check: max_delta {MAX_DELTA} -> {len(fps)} points, "
      f"{MAX_DELTA + 1} -> {len(more)} points "
      f"({'OK' if len(more) == len(fps) else 'NOT saturated: raise MAX_DELTA'})")

# ---------------------------------------------------------------------------
res = gkm_kx.analyze(fps, log=lambda *a: None)

print("\n5. Betti numbers (Bialynicki-Birula)")
print(f"   P_t(M) = {poincare(res['poincare'])}   palindromic: {res['palindromic']}")
print(f"   rho(M) = b_2 = {res['pic_rank']}")

# ---------------------------------------------------------------------------
print("\n6. GKM graph and the anticanonical class")
print(f"   graph forced (unique): {res['unique']}")
kc = sorted(int(e["KC"]) for e in res["edges"])
print(f"   K_M.C over the {len(kc)} invariant curves: {kc}")
index = 0
for k in kc:
    index = gcd(index, abs(k))
print(f"   -K_M is {res['minusK']}   Fano index = {index}   "
      f"(-K_M)^3 = {res['km_top']}")
print("\n   rho 2, index 2, (-K)^3 = 56: this is V_7 = Bl_pt P^3.")
