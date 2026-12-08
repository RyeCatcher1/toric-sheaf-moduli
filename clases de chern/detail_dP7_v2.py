"""
detail_dP7_v2.py — Detailed loci for dP7, c1=[0,1,0], c2=1, dim=2.

For c2=1 we only have the VB layer (no torsion-free sheaves since max_d=0).
Uses max_delta=2 which is sufficient for c2=1.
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

from math import comb
from fractions import Fraction
from itertools import product as iterproduct
import numpy as np

from betti_general import (
    build_fan_from_rays, build_bundle, compute_ext1, compute_dual_basis,
)
from toric_stability import KlyachkoFiltration, KlyachkoBundle
from betti_helpers import compute_E_intersection, m_from_E_intersection, classify_weights_fast

rays = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
H = [2, 3, 2]
c1 = [0, 1, 0]
c2_target = 1
MAX_DELTA = 2  # sufficient for c2=1

fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
e = len(rays); k = len(fan.pic_basis); nc = fan.num_cones()

def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t

h_weights = [iv(H, D_in_basis[i]) for i in range(e)]

print(f"=== dP7: c1=D4=[0,1,0], c2={c2_target}, H=[2,3,2] ===")
print(f"  Rays: {rays}")
print(f"  Pic basis: D3, D4, D5")
print(f"  Int matrix: {int_matrix}")
print(f"  c1^2={iv(c1,c1)}, c1.H={iv(c1,H)}, H^2={iv(H,H)}, exp dim=2")
print(f"  H.D_i = {h_weights}")
print(f"  D_in_basis: {D_in_basis}")
print()

# --- Manual fast search for stable VBs with c2=c2_target ---
# Gauge: A1=A2=0. Solve for A3..A5 from c1 constraint:
#   ch1_j = -sum_i (2*A_i + d_i) * D_in_basis[i][j] = c1[j]
# With A1=A2=0:
#   For j=0..k-1: -(d1*D1[j] + d2*D2[j] + (2*A_{j+2}+d_{j+2})*1) = c1[j]
#   => 2*A_{j+2} = -(c1[j] + d1*D1[j] + d2*D2[j] + d_{j+2})

def gen_pats(active):
    """Generate all set partitions of active rays."""
    n = len(active)
    if n == 0:
        return [None]
    if n == 1:
        return ['single']
    
    def partitions(items):
        if len(items) <= 1:
            yield [items]
            return
        first = items[0]
        for part in partitions(items[1:]):
            yield [[first]] + part
            for i in range(len(part)):
                new = [list(g) for g in part]
                new[i] = [first] + new[i]
                yield new
    
    result = []
    for part in partitions(active):
        result.append(tuple(frozenset(g) for g in part))
    return result


def c2_arith(A_vals, deltas, pat):
    """Compute c2 via arithmetic formula."""
    cones = fan.cones
    
    def sl(r1, r2):
        if pat in (None, 'single'):
            return False
        for g in pat:
            if r1 in g and r2 in g:
                return True
        return False
    
    sA = [sum(A_vals[i] * D_in_basis[i][j] for i in range(e)) for j in range(k)]
    sAD = [sum((A_vals[i] + deltas[i]) * D_in_basis[i][j] for i in range(e)) for j in range(k)]
    t1 = Fraction(iv(sA, sA), 2)
    t2 = Fraction(iv(sAD, sAD), 2)
    
    pi = 0
    for ci, (r1, r2) in enumerate(cones):
        a1, a2, dd1, dd2 = A_vals[r1], A_vals[r2], deltas[r1], deltas[r2]
        leq = sl(r1, r2)
        for j in range(1, 3):
            for l1 in range(a1 - 1, a1 + dd1 + 1):
                for l2 in range(a2 - 1, a2 + dd2 + 1):
                    def dv(l, a, dd):
                        return 0 if l < a else (2 if (dd == 0 or l >= a + dd) else 1)
                    dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)
                    def chi_fn(d1, d2):
                        if d1 == 0 or d2 == 0: return 0
                        if d1 == 2 and d2 == 2: return 2
                        if d1 == 2: return d2
                        if d2 == 2: return d1
                        return 1 if leq else 0
                    cv = chi_fn(dr1, dr2)
                    if cv >= j:
                        continue
                    rok = any(chi_fn(dv(l1p, a1, dd1), dr2) >= j for l1p in range(l1, a1 + dd1 + 1))
                    if not rok:
                        continue
                    cok = any(chi_fn(dr1, dv(l2p, a2, dd2)) >= j for l2p in range(l2, a2 + dd2 + 1))
                    if cok:
                        pi += 1
    
    ch1 = [0] * k
    for i in range(e):
        w = 2 * A_vals[i] + deltas[i]
        for j in range(k):
            ch1[j] -= w * D_in_basis[i][j]
    c1sq = iv(ch1, ch1)
    ch2 = t1 + t2 - pi
    return int(Fraction(c1sq, 2) - ch2)


print("Searching stable VBs...")
t0 = time.time()
results = []
L = [np.array([[1.0, float(i)]]) for i in range(e)]

for deltas in iterproduct(*([range(0, MAX_DELTA + 1)] * e)):
    if sum(deltas) == 0:
        continue
    
    # Solve for A_vals
    A_vals = [0, 0] + [0] * (e - 2)
    valid = True
    for j in range(k):
        num = -(c1[j] + deltas[0] * D_in_basis[0][j] + deltas[1] * D_in_basis[1][j] + deltas[j + 2])
        if num % 2 != 0:
            valid = False
            break
        A_vals[j + 2] = num // 2
    if not valid:
        continue
    
    A_vals = tuple(A_vals)
    active = [i for i in range(e) if deltas[i] > 0]
    
    for pat in gen_pats(active):
        # Stability check
        weighted = [h_weights[i] * deltas[i] for i in range(e)]
        total = sum(weighted)
        if total == 0:
            continue
        
        if pat in (None, 'single'):
            if len(active) > 1:
                continue
            # Single ray: weight = total, NOT stable
            continue
        
        stable = True
        for g in pat:
            if 2 * sum(weighted[i] for i in g) >= total:
                stable = False
                break
        if not stable:
            continue
        
        # Compute c2
        c2_val = c2_arith(A_vals, deltas, pat)
        if c2_val != c2_target:
            continue
        
        # Build lines
        lines = [None] * e
        li = 0
        for g in pat:
            for ray in g:
                lines[ray] = L[li]
            li += 1
        for i in range(e):
            if lines[i] is None:
                lines[i] = L[0]
        
        results.append({'A': A_vals, 'deltas': deltas, 'pattern': pat, 'lines': lines})

elapsed = time.time() - t0
print(f"Found {len(results)} stable VBs with c2={c2_target} in {elapsed:.1f}s")
print()

# --- Compute Ext1 for each ---
all_loci = []
for vi, vb in enumerate(results):
    bundle = build_bundle(fan, vb['A'], vb['deltas'], vb['lines'])
    ext1 = compute_ext1(bundle, fan)
    wc = classify_weights_fast(ext1) if ext1 else {'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}
    all_loci.append({
        'A': vb['A'], 'deltas': vb['deltas'], 'pattern': vb['pattern'],
        'ext1': ext1, 'n_i': wc['n_i'], 'n0': wc['zero'],
        'n_plus': wc['positive'], 'n_minus': wc['negative'],
    })
    print(f"  VB {vi+1}/{len(results)}: n_i={wc['n_i']}, n0={wc['zero']}")

# --- Summary ---
poincare = {}
for loc in all_loci:
    ni, n0 = loc['n_i'], loc['n0']
    for kk in range(n0 + 1):
        deg = 2 * ni + 2 * kk
        poincare[deg] = poincare.get(deg, 0) + comb(n0, kk)

betti = {kk: v for kk, v in sorted(poincare.items()) if v > 0}
keys = sorted(betti.keys())
terms = [f"{betti[kk]}t^{kk}" if kk > 0 else str(betti[kk]) for kk in keys]

print(f"\n{'='*60}")
print(f"P_t = {' + '.join(terms)}")
print(f"b_2 = {betti.get(2, 0)}, chi = {sum(betti.values())}")
print(f"{'='*60}\n")

# --- Detail of each locus ---
for i, loc in enumerate(all_loci):
    ni, n0 = loc['n_i'], loc['n0']
    ltype = "point" if n0 == 0 else f"(P^1)^{n0}"
    contrib = f"t^{2*ni}" if n0 == 0 else f"t^{2*ni}*(1+t^2)^{n0}"

    print(f"--- Locus {i+1} ---")
    print(f"  A={loc['A']}, Delta={loc['deltas']}")
    print(f"  Pattern: {loc['pattern']}")
    
    ext1 = loc['ext1']
    if ext1:
        terms_e = []
        for (e1, e2), c in sorted(ext1.items()):
            if c == 0: continue
            parts = []
            if e1 == 1: parts.append("t1")
            elif e1 == -1: parts.append("t1^-1")
            elif e1 != 0: parts.append(f"t1^{e1}")
            if e2 == 1: parts.append("t2")
            elif e2 == -1: parts.append("t2^-1")
            elif e2 != 0: parts.append(f"t2^{e2}")
            mono = "*".join(parts) if parts else "1"
            if c == 1: terms_e.append(mono)
            else: terms_e.append(f"{c}*{mono}")
        print(f"  Ext1 = {' + '.join(terms_e)}")
    else:
        print(f"  Ext1 = 0")
    
    print(f"  n_i={ni}, n+={loc['n_plus']}, n-={loc['n_minus']}, n0={n0}")
    print(f"  Type: {ltype}, contributes {contrib}")
    print()
