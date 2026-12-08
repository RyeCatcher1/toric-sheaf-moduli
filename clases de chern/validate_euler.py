"""
validate_euler.py — Compare euler_char_general against known results.

1. P²: c1=H=[1], known chi(M(c2)) = 1, 3, 3, 6, 3, ...  (for c1=-H, r=2)
   Actually for P² with c1=H (odd), the sequence is different.
   Let's use c1=[1] and compare with search_kool_p2.

2. F_0: c1=E=[1,0], H=[1,1], compare with search_gui / search_kool_Fa results.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from euler_char_general import search_euler
from betti_general import build_fan_from_rays
import math

def compute_chi(by_c2, max_c2):
    """Compute chi with weight (-1)^{m+1}*(m-3)! for m distinct lines."""
    result = {}
    for c2 in range(1, max_c2 + 1):
        bundles = by_c2.get(c2, [])
        chi = 0
        for b in bundles:
            m = b['n_groups']
            if m <= 2:
                w = 1
            else:
                w = ((-1)**(m + 1)) * math.factorial(m - 3)
            chi += w
        result[c2] = chi
    return result


# === Test 1: P² ===
print("=" * 60)
print("TEST 1: P², c1=[1] (= H), rank 2")
print("=" * 60)
rays_P2 = [(1, 0), (0, 1), (-1, -1)]
H_P2 = [1]
c1_P2 = [1]

by_c2, elapsed, h_weights = search_euler(rays_P2, H_P2, c1_P2, max_c2=8, max_delta=10)
print(f"  Search: {elapsed:.1f}s, H.D_i={h_weights}")
chi_P2 = compute_chi(by_c2, 8)

print(f"\n  c2 | total | chi")
print(f"  ---|-------|----")
for c2 in range(1, 9):
    total = len(by_c2.get(c2, []))
    print(f"  {c2:2d} | {total:5d} | {chi_P2[c2]}")

# Known: on P², c1=-H (odd), chi(M(c2)) should be:
# c2=1: 1, c2=2: 3, c2=3: 3 (from SESSION_SUMMARY)
# Actually session says "Stable bundle counts on P² (c₁=-H): c₂=1:1, c₂=2:3, c₂=3:3, c₂=4:6, c₂=5:3"
# But that was counting bundles, not euler char with weights.
# For P² with 3 rays: max n_groups = 3, so weight for m=3 is (-1)^4*0!=1.
# All patterns on P² have at most 3 groups, so weight is always 1.
# => chi = total count on P².
print("\n  Note: On P² max 3 groups possible, weight always 1, so chi=total.")


# === Test 2: F_0 ===
print("\n" + "=" * 60)
print("TEST 2: F_0 = P¹×P¹, c1=[1,0] (=E), H=[1,1] (=E+F), rank 2")
print("=" * 60)
rays_F0 = [(1, 0), (0, 1), (-1, 0), (0, -1)]
H_F0 = [1, 1]
c1_F0 = [1, 0]

by_c2, elapsed, h_weights = search_euler(rays_F0, H_F0, c1_F0, max_c2=6, max_delta=10)
print(f"  Search: {elapsed:.1f}s, H.D_i={h_weights}")
chi_F0 = compute_chi(by_c2, 6)

print(f"\n  c2 | total | 4grp | chi | detail")
print(f"  ---|-------|------|-----|-------")
for c2 in range(1, 7):
    bundles = by_c2.get(c2, [])
    total = len(bundles)
    n4 = sum(1 for b in bundles if b['n_groups'] == 4)
    n3 = sum(1 for b in bundles if b['n_groups'] == 3)
    n2 = sum(1 for b in bundles if b['n_groups'] == 2)
    n1 = sum(1 for b in bundles if b['n_groups'] == 1)
    # chi with weights: m=1,2 -> +1; m=3 -> +1; m=4 -> -1
    chi_manual = n1 + n2 + n3 - n4
    print(f"  {c2:2d} | {total:5d} | {n4:4d} | {chi_F0[c2]:3d} | 1grp:{n1} 2grp:{n2} 3grp:{n3} 4grp:{n4} manual:{chi_manual}")

# From search_gui.py on F_0 (a=0, alpha=1, beta=1, c1_E=1, c1_F=0):
# The euler char formula there was: euler = total - 2*nA
# where nA = "4active all_distinct" = our n4 when all 4 rays are active
# total - 2*nA = (n1+n2+n3+n4) - 2*n4 = n1+n2+n3-n4
# Our formula: m=4 -> (-1)^5 * 1! = -1. So chi = n1+n2+n3*1 + n4*(-1) = n1+n2+n3-n4.
# MATCHES!
print("\n  Formula check: (-1)^{m+1}*(m-3)! for m=4 gives -1.")
print("  So chi = total - 2*n4 = n1+n2+n3-n4. Same as search_gui.py!")


# === Test 3: F_1 ===
print("\n" + "=" * 60)
print("TEST 3: F_1, c1=[0,1] (=D4), H=[1,2], rank 2")
print("=" * 60)
rays_F1 = [(1, 0), (0, 1), (-1, 1), (0, -1)]
H_F1 = [1, 2]
c1_F1 = [0, 1]

by_c2, elapsed, h_weights = search_euler(rays_F1, H_F1, c1_F1, max_c2=6, max_delta=10)
print(f"  Search: {elapsed:.1f}s, H.D_i={h_weights}")
chi_F1 = compute_chi(by_c2, 6)

print(f"\n  c2 | total | 4grp | 3grp | chi")
print(f"  ---|-------|------|------|----")
for c2 in range(1, 7):
    bundles = by_c2.get(c2, [])
    total = len(bundles)
    n4 = sum(1 for b in bundles if b['n_groups'] == 4)
    n3 = sum(1 for b in bundles if b['n_groups'] == 3)
    print(f"  {c2:2d} | {total:5d} | {n4:4d} | {n3:4d} | {chi_F1[c2]:3d}")
