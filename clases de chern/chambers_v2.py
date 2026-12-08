"""
chambers_v2.py — Subdivision del cono amplio en camaras GIT, CORRECTO.

Bug anterior: no se filtraba por c2=1 al enumerar paredes, asi que entraban
cientos de paredes espurias de candidatos con c2 != 1.

FIX: la enumeracion de paredes ahora usa c2_of() y solo incluye candidatos
con c1 y c2 correctos. Resultado esperado: pocas paredes relevantes (2 segun
walls_neg_e5.py que si lo hacia bien).

Limitado a 4 iteraciones de calculo de Betti (una por camara detectada).

dP7, c1 = [0,0,-1], c2 = 1.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io
from math import gcd
from fractions import Fraction
from itertools import product as iterproduct, combinations
import numpy as np

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [0, 0, -1]
C2 = 1
MAX_DELTA = 5

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)


def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))


def functional(V):
    return tuple(sum(int_matrix[j][l] * V[l] for l in range(k)) for j in range(k))


def hw(H):
    return [iv(H, D_in_basis[i]) for i in range(e)]


def ample(H):
    return all(x > 0 for x in hw(H))


def prim(v):
    g = 0
    for c in v:
        g = gcd(g, abs(int(c)))
    return tuple(int(c) // g for c in v) if g > 1 else tuple(int(c) for c in v)


# ===== c2 arithmetic (copypasted from betti_general) =====
cones_f = fan.cones


def c2_of(A_vals, deltas, pat):
    def sl(r1, r2):
        if not isinstance(pat, tuple):
            return False
        return any(r1 in g and r2 in g for g in pat)
    sA = [sum(A_vals[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    sAD = [sum((A_vals[i]+deltas[i])*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    t1 = Fraction(iv(sA, sA), 2)
    t2 = Fraction(iv(sAD, sAD), 2)
    pi = 0
    for ci, (r1, r2) in enumerate(cones_f):
        a1, a2, dd1, dd2 = A_vals[r1], A_vals[r2], deltas[r1], deltas[r2]
        leq = sl(r1, r2)
        for j in range(1, 3):
            for l1 in range(a1-1, a1+dd1+1):
                for l2 in range(a2-1, a2+dd2+1):
                    def dv(l, a, dd):
                        return 0 if l < a else (2 if (dd == 0 or l >= a+dd) else 1)
                    dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)
                    def chi_fn(d1, d2):
                        if d1 == 0 or d2 == 0: return 0
                        if d1 == 2 and d2 == 2: return 2
                        if d1 == 2: return d2
                        if d2 == 2: return d1
                        return 1 if leq else 0
                    if chi_fn(dr1, dr2) >= j: continue
                    if not any(chi_fn(dv(x, a1, dd1), dr2) >= j for x in range(l1, a1+dd1+1)):
                        continue
                    if any(chi_fn(dr1, dv(x, a2, dd2)) >= j for x in range(l2, a2+dd2+1)):
                        pi += 1
    ch1 = [0]*k
    for i in range(e):
        w = 2*A_vals[i] + deltas[i]
        for j in range(k):
            ch1[j] -= w*D_in_basis[i][j]
    c1sq = iv(ch1, ch1)
    return int(Fraction(c1sq, 2) - (t1 + t2 - pi)), ch1


# ===== 1) Enumerar candidatos con c1 y c2 CORRECTOS =====
print("=" * 80)
print(f"dP7, c1={C1}, c2={C2}, max_delta={MAX_DELTA}")
print("=" * 80)
print("1) Enumerando candidatos con c1 y c2 correctos...")

candidates = []
for deltas in iterproduct(range(0, MAX_DELTA+1), repeat=e):
    if sum(deltas) == 0:
        continue
    A = [0, 0] + [0]*(e-2)
    ok = True
    for j in range(k):
        num = -(C1[j] + deltas[0]*D_in_basis[0][j] + deltas[1]*D_in_basis[1][j] + deltas[j+2])
        if num % 2:
            ok = False
            break
        A[j+2] = num // 2
    if not ok:
        continue
    A = tuple(A)
    active = [i for i in range(e) if deltas[i] > 0]
    if len(active) < 2:
        continue
    # Generar patrones
    def rgs(n):
        def h(c, mx):
            if len(c) == n: yield list(c); return
            for v in range(mx+1): c.append(v); yield from h(c, max(mx, v+1)); c.pop()
        yield from h([], 0)
    seen = set()
    for rg in rgs(len(active)):
        gr = {}
        for idx, val in enumerate(rg):
            gr.setdefault(val, []).append(active[idx])
        pat = tuple(frozenset(g) for g in gr.values())
        if len(pat) < 2:
            continue
        pk = frozenset(pat)
        if pk in seen:
            continue
        seen.add(pk)
        c2v, ch1 = c2_of(A, deltas, pat)
        if c2v != C2 or ch1 != list(C1):
            continue
        candidates.append({'A': A, 'deltas': deltas, 'pat': pat})

print(f"   {len(candidates)} candidatos con c1={C1}, c2={C2}")

# ===== 2) Extraer paredes =====
print("2) Extrayendo paredes GIT...")
walls_set = set()
for cd in candidates:
    deltas, pat = cd['deltas'], cd['pat']
    tot = [sum(deltas[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    for g in pat:
        Vg = [tot[j] - 2*sum(deltas[i]*D_in_basis[i][j] for i in g) for j in range(k)]
        if all(x == 0 for x in Vg):
            continue
        f = functional(Vg)
        fp, fn = prim(f), prim(tuple(-x for x in f))
        walls_set.add(min(fp, fn))

print(f"   {len(walls_set)} hiperplanos distintos")

# ===== 3) Filtrar relevantes =====
facets = [functional(D_in_basis[i]) for i in range(e)]

# Vertices del cono amplio
cone_verts = []
for combo in combinations(range(e), k-1):
    A_mat = np.array([facets[i] for i in combo], dtype=float)
    if np.linalg.matrix_rank(A_mat) < k-1:
        continue
    _, _, Vt = np.linalg.svd(A_mat)
    null = Vt[-1]
    vals = [sum(facets[i][j]*null[j] for j in range(k)) for i in range(e)]
    if all(v >= -1e-10 for v in vals) and any(v > 1e-10 for v in vals):
        cone_verts.append(null)
    elif all(v <= 1e-10 for v in vals) and any(v < -1e-10 for v in vals):
        cone_verts.append(-null)

relevant = []
for f in walls_set:
    vals = [sum(f[j]*v[j] for j in range(k)) for v in cone_verts]
    if vals and min(vals) < -1e-10 and max(vals) > 1e-10:
        relevant.append(f)

print(f"   {len(relevant)} RELEVANTES (cruzan el cono amplio)")
for f in relevant:
    terms = []
    for j, (var, c) in enumerate(zip(['a','b','c'], f)):
        if c == 0: continue
        terms.append(f"{c}{var}" if abs(c) != 1 else (var if c > 0 else f"-{var}"))
    print(f"      {' + '.join(terms).replace('+ -', '- ')} = 0")

# ===== 4) Enumerar camaras y calcular (max 4) =====
all_walls = list(facets) + [f for f in relevant]

print(f"\n3) Enumerando camaras (muestreo)...")
regions = {}
for H in iterproduct(range(1, 20), repeat=k):
    H = list(H)
    if not ample(H):
        continue
    sv = tuple(1 if sum(f[j]*H[j] for j in range(k)) > 0
               else (-1 if sum(f[j]*H[j] for j in range(k)) < 0 else 0)
               for f in all_walls)
    if sv not in regions:
        regions[sv] = H

print(f"   {len(regions)} camaras")

print(f"\n4) Calculando Betti por camara (max 4 iteraciones):")
results = []
count = 0
for sv, H in sorted(regions.items(), key=lambda kv: sum(kv[1])):
    if count >= 4:
        break
    c1H = iv(C1, H)
    # Preferir c1.H impar
    if c1H % 2 == 0:
        found_odd = False
        for di in range(k):
            Hp = list(H); Hp[di] += 1
            if ample(Hp) and iv(C1, Hp) % 2 != 0:
                sv2 = tuple(1 if sum(f[j]*Hp[j] for j in range(k)) > 0
                           else (-1 if sum(f[j]*Hp[j] for j in range(k)) < 0 else 0)
                           for f in all_walls)
                if sv2 == sv:
                    H = Hp; c1H = iv(C1, H); found_odd = True; break
        if not found_odd:
            print(f"   Camara {count+1}: H={H} c1.H={c1H} PAR -> salto")
            continue

    told = sys.stdout
    sys.stdout = io.StringIO()
    try:
        layers, betti, _, total = precompute_all_loci(RAYS, H, C1, C2, max_delta=MAX_DELTA)
    except Exception as ex:
        sys.stdout = told
        print(f"   Camara {count+1}: H={H} ERROR {ex}")
        count += 1
        continue
    finally:
        sys.stdout = told

    from math import atan2
    loci = [en for L in layers for en in L['entries']]

    def weights_of(ext1):
        ws = []
        for w, c in sorted((ext1 or {}).items()):
            if c > 0: ws.extend([tuple(w)]*c)
        return ws

    def fmt(b):
        if not b: return "vacio"
        return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                          for d in sorted(b))

    pt = fmt(betti)
    count += 1
    print(f"   Camara {count}: H={H} H.D={hw(H)} c1.H={c1H}")
    print(f"      #loci={len(loci)}  P_t = {pt}")
    for i, en in enumerate(loci):
        ws = weights_of(en['ext1_weights'])
        print(f"      P{i+1}: Delta={tuple(en['deltas'])}  pat={en['pattern']}")
        print(f"          pesos={ws}  n_i={en['n_i']}")
    print()
    results.append({'H': H, 'P_t': pt, 'n_loci': len(loci), 'c1H': c1H})

print("=" * 80)
print("RESUMEN")
print("=" * 80)
print(f"  paredes relevantes: {len(relevant)}")
print(f"  camaras: {len(regions)}")
print(f"  calculadas: {len(results)}")
for r in results:
    print(f"    H={r['H']}  #loci={r['n_loci']}  P_t={r['P_t']}")
