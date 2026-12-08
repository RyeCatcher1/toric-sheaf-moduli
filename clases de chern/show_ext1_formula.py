"""
show_ext1_formula.py — Show the full Ext1 computation step by step for VB 0
on rays (1,0),(0,1),(-1,-1),(0,-1).

For each cone: show rays, dual basis, m_dict, E(x_sigma) polynomial, E_bar,
denominator, and the contribution to Ext1.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import numpy as np
from sympy import symbols, expand, cancel
from betti_general import build_fan_from_rays, build_bundle, compute_dual_basis
from toric_stability import KlyachkoFiltration, KlyachkoBundle
from betti_helpers import compute_E_intersection, m_from_E_intersection

rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
e = len(rays); nc = fan.num_cones()

# VB 0 from the debug data: A=(0,0,-3,-2), deltas=(1,2,2,1),
# pattern=(frozenset({0,3}), frozenset({1}), frozenset({2}))
A_vals = (0, 0, -3, -2)
deltas = (1, 2, 2, 1)
# Lines: group {0,3} share L0, group {1} gets L1, group {2} gets L2
L = [np.array([[1.0, float(i)]]) for i in range(e)]
lines = [L[0], L[1], L[2], L[0]]  # rays 0,3 share L0

bundle = build_bundle(fan, A_vals, deltas, lines)

print(f"Surface: rays={rays}")
print(f"Cones: {fan.cones}")
print(f"VB: A={A_vals}, deltas={deltas}")
print(f"Lines: ray0=L0, ray1=L1, ray2=L2, ray3=L0")
print()

# Show filtrations
print("Klyachko filtrations:")
for i in range(e):
    filt = bundle.filtrations[i]
    keys = sorted(filt.levels.keys())
    parts = []
    for k in keys:
        mat = filt.levels[k]
        dim = np.linalg.matrix_rank(mat, tol=1e-8)
        if dim == 2:
            parts.append(f"E^rho{i}({k})=C^2")
        else:
            parts.append(f"E^rho{i}({k})=<{mat[0].tolist()}>")
    print(f"  Ray {i} {rays[i]}: {', '.join(parts)}")
print()

# Ext1 formula step by step
t1, t2 = symbols('t1 t2')
total_expr = 1

print("=" * 70)
print("Ext1 computation: 1 - sum_sigma E_sigma * E_sigma_bar / denom_sigma")
print("=" * 70)

for ci in range(nc):
    r1, r2 = fan.cones[ci]
    n1, n2 = rays[r1], rays[r2]
    o1, o2 = compute_dual_basis(n1, n2)
    
    print(f"\nCone {ci}: rays ({r1},{r2}) = {n1}, {n2}")
    print(f"  Dual basis: omega1={o1}, omega2={o2}")
    
    # E-intersection and m_dict
    E_int = compute_E_intersection(bundle, ci, padding=6)
    m_dict = m_from_E_intersection(E_int)
    nonzero_m = {k: v for k, v in sorted(m_dict.items()) if v != 0}
    
    print(f"  m_dict (nonzero): {nonzero_m}")
    
    # Build E(x_sigma) = sum m(i,j) * t1^(i*o1[0]+j*o2[0]) * t2^(i*o1[1]+j*o2[1])
    E_expr = 0
    print(f"  E(x_sigma) terms:")
    for (i, j), m in sorted(nonzero_m.items()):
        exp1 = i * o1[0] + j * o2[0]
        exp2 = i * o1[1] + j * o2[1]
        term = m * t1**exp1 * t2**exp2
        E_expr += term
        print(f"    m({i},{j})={m}: exponent = ({i}*{o1[0]}+{j}*{o2[0]}, {i}*{o1[1]}+{j}*{o2[1]}) = ({exp1},{exp2}) -> {m}*t1^{exp1}*t2^{exp2}")
    
    print(f"  E = {E_expr}")
    
    # E_bar = E(t1^-1, t2^-1)
    E_bar = E_expr.subs({t1: 1/t1, t2: 1/t2})
    print(f"  E_bar = {E_bar}")
    
    # Denominator
    denom = (1 - t1**(-o1[0]) * t2**(-o1[1])) * (1 - t1**(-o2[0]) * t2**(-o2[1]))
    print(f"  denom = (1 - t1^{-o1[0]}*t2^{-o1[1]}) * (1 - t1^{-o2[0]}*t2^{-o2[1]})")
    print(f"        = {expand(denom)}")
    
    # Contribution
    contrib = E_expr * E_bar / denom
    print(f"  E*E_bar/denom = {cancel(contrib)}")
    
    total_expr -= contrib

# Final result
print(f"\n{'='*70}")
print(f"Ext1 = 1 - sum = cancel(total_expr)")
result = expand(cancel(total_expr))
print(f"Ext1 (expanded) = {result}")

# Convert to dict
result_dict = {}
for mono, c in result.as_coefficients_dict().items():
    p = mono.as_powers_dict()
    e1 = int(p.get(t1, 0))
    e2 = int(p.get(t2, 0))
    if int(c) != 0:
        result_dict[(e1, e2)] = int(c)

print(f"\nExt1 as dict: {dict(sorted(result_dict.items()))}")
print(f"dim Ext1 = {sum(result_dict.values())}")
