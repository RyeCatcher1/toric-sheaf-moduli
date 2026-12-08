"""kool_S5a.py — Cor 2.4.6 para S5a, c1=D1, c2=1."""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                'calculo_numeros_de_betti'))
from kool_quadratic import analyze_quadratics

rays = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1)]
# D1 in Pic basis: build_fan_from_rays gives D_in_basis[0]
# Let's just pass c1 as the Pic-basis coords of D1.
# For this surface, build_fan_from_rays sets D1 = [ray3_x component...]
# We need to compute it. Let's import and check.
from betti_general import build_fan_from_rays
fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
e, k = len(rays), len(fan.pic_basis)
print(f"D1 in Pic basis = {D_in_basis[0]}")
print(f"D2 in Pic basis = {D_in_basis[1]}")
for i in range(e):
    print(f"  D{i+1} = {D_in_basis[i]}")

c1 = D_in_basis[0]  # D1
c2 = 1

print(f"\nc1 = D1 = {c1}")
print(f"c2 = {c2}")
print()

analyze_quadratics(rays, c1, c2, max_p=6, max_coeff=10)
