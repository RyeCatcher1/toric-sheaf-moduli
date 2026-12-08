"""
kool_corollary.py — Implementacion del Corolario 2.4.6 de Kool:

  d(xi) = -k  iff  xi^2 + xi.K_X + 2 + 2p = 0  y  xi^2 = c1^2 - 4c2 - 4(p-k)
  para algun 0 <= p <= k.

Dado (X, c1, c2), queremos encontrar todos los xi = sum a_i D_i (en base de Pic)
tales que existan k >= 0 y 0 <= p <= k satisfaciendo ambas ecuaciones.

De la segunda:  xi^2 = c1^2 - 4c2 - 4(p - k) = disc + 4(k - p)
donde disc = c1^2 - 4c2 (el discriminante).

De la primera:  xi^2 + xi.K_X + 2 + 2p = 0
                => p = -(xi^2 + xi.K_X + 2) / 2

Combinando:  p = -(xi^2 + xi.K_X + 2) / 2  y  xi^2 = disc + 4(k - p)
             => k = p + (xi^2 - disc) / 4

Las condiciones son:
  (C1) xi^2 + xi.K_X + 2 + 2p = 0  con p entero >= 0
       => xi^2 + xi.K_X + 2 <= 0  y  par (es decir -(xi^2+xi.K_X+2) par y >= 0)
  (C2) k = p + (xi^2 - disc)/4 >= p >= 0
       => xi^2 - disc divisible por 4 y >= 0
       => xi^2 >= disc  (siempre: disc < 0 para moduli no vacio de dim >= 1)

Veamos F_1, c1 = D_1, c2 = 2.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
from fractions import Fraction
from itertools import product as iterproduct

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                'calculo_numeros_de_betti'))
from betti_general import build_fan_from_rays

# ============ F_1 ============
# Rayos en orden ciclico: (1,0),(0,1),(-1,1),(0,-1)
# Pic basis: D3, D4  (k=2)
# D1 = [-n3_x, -n3_x]... let's compute properly

RAYS = [(1, 0), (0, 1), (-1, 1), (0, -1)]
fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)

print(f"F_1: rayos = {RAYS}")
print(f"Pic basis: D3, D4  (k={k})")
print(f"D_in_basis:")
for i in range(e):
    print(f"  D{i+1} = {D_in_basis[i]}")
print(f"Intersection matrix (on Pic basis D3,D4):")
for row in int_matrix:
    print(f"  {row}")

# Self-intersections
def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))

si = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
print(f"Self-intersections: D1^2={si[0]}, D2^2={si[1]}, D3^2={si[2]}, D4^2={si[3]}")

# Canonical class: K_X = -sum D_i
# In Pic basis: K = -(D1 + D2 + D3 + D4) in Pic basis
K = [0] * k
for i in range(e):
    for j in range(k):
        K[j] -= D_in_basis[i][j]
print(f"\nK_X = {K} (in Pic basis)")
print(f"K_X^2 = {iv(K, K)}")

# c1 = D_1 in Pic basis
# From SESSION_SUMMARY: F1 con c1=D_1... but D_1 in our basis is D_in_basis[0]
c1_pic = D_in_basis[0]
c2 = 2
c1sq = iv(c1_pic, c1_pic)
disc = c1sq - 4 * c2

print(f"\nc1 = D1 = {c1_pic} (in Pic basis)")
print(f"c1^2 = {c1sq}")
print(f"c2 = {c2}")
print(f"disc = c1^2 - 4c2 = {disc}")
print(f"dim M = 4c2 - c1^2 - 3 = {4*c2 - c1sq - 3}")

# K_X . D_i
print(f"\nK_X . D_i:")
for i in range(e):
    print(f"  K.D{i+1} = {iv(K, D_in_basis[i])}")

# xi = a*D3 + b*D4  (general element of Pic)
# xi^2 = a^2 D3^2 + 2ab D3.D4 + b^2 D4^2
# xi.K_X = a (K.D3) + b (K.D4)

D3D3 = int_matrix[0][0]
D3D4 = int_matrix[0][1]
D4D4 = int_matrix[1][1]
KD3 = iv(K, [1, 0])
KD4 = iv(K, [0, 1])

print(f"\nFormas cuadraticas:")
print(f"  D3^2 = {D3D3},  D3.D4 = {D3D4},  D4^2 = {D4D4}")
print(f"  K.D3 = {KD3},  K.D4 = {KD4}")
print(f"\n  xi = a*D3 + b*D4")
print(f"  xi^2 = {D3D3}a^2 + {2*D3D4}ab + {D4D4}b^2")
print(f"  xi.K = {KD3}a + {KD4}b")

print(f"\n{'='*70}")
print(f"Buscando xi con d(xi) = -k para k = 0, 1, 2, ...")
print(f"Condiciones:")
print(f"  (1) p = -(xi^2 + xi.K + 2) / 2 >= 0 y entero")
print(f"  (2) xi^2 = disc + 4(k - p)  =>  k = p + (xi^2 - disc)/4")
print(f"  (3) k >= p >= 0")
print(f"{'='*70}")

# Search over xi = a*D3 + b*D4 with bounded coefficients
MAX_COEFF = 10
results = []
for a in range(-MAX_COEFF, MAX_COEFF + 1):
    for b in range(-MAX_COEFF, MAX_COEFF + 1):
        xi_sq = D3D3 * a**2 + 2 * D3D4 * a * b + D4D4 * b**2
        xi_K = KD3 * a + KD4 * b
        
        # (1) p = -(xi^2 + xi.K + 2) / 2
        num = -(xi_sq + xi_K + 2)
        if num < 0 or num % 2 != 0:
            continue
        p = num // 2
        
        # Condicion clave: xi^2 < 0
        if xi_sq >= 0:
            continue
        
        # (2) k = p + (xi^2 - disc) / 4
        diff = xi_sq - disc
        if diff < 0 or diff % 4 != 0:
            continue
        k_val = p + diff // 4
        
        # (3) k >= p >= 0
        if k_val < p:
            continue
        
        results.append({
            'a': a, 'b': b, 'xi_sq': xi_sq, 'xi_K': xi_K,
            'p': p, 'k': k_val, 'd': -k_val
        })

# Sort by k, then by xi^2
results.sort(key=lambda r: (r['k'], r['xi_sq'], r['a'], r['b']))

print(f"\n{len(results)} soluciones encontradas (|a|,|b| <= {MAX_COEFF}):\n")
print(f"{'xi=(a,b)':<12} {'xi^2':<6} {'xi.K':<6} {'p':<4} {'k':<4} {'d(xi)':<6}")
print("-" * 46)
for r in results:
    print(f"({r['a']:>2},{r['b']:>2})      {r['xi_sq']:<6} {r['xi_K']:<6} "
          f"{r['p']:<4} {r['k']:<4} {r['d']:<6}")

# Group by k
from collections import defaultdict
by_k = defaultdict(list)
for r in results:
    by_k[r['k']].append(r)

print(f"\n{'='*70}")
print("Agrupado por k (d(xi) = -k):")
print(f"{'='*70}")
for kk in sorted(by_k):
    entries = by_k[kk]
    print(f"\n  k = {kk}  (d(xi) = {-kk}):  {len(entries)} soluciones")
    for r in entries:
        print(f"    xi = {r['a']}*D3 + {r['b']}*D4 = ({r['a']},{r['b']})"
              f"   xi^2={r['xi_sq']}  xi.K={r['xi_K']}  p={r['p']}")
