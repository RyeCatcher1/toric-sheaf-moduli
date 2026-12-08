"""
analyze_case_dp7_122.py — Analisis completo de UN caso:
    dP7  rayos (1,0),(0,1),(-1,0),(-1,-1),(0,-1)   si = [0,0,-1,-1,-1]
    c1 = [1,2,2]  (base de Pic = D3,D4,D5),  c2 = 2

Objetivos:
  1) paredes GIT exactas (con filtro por c1 y c2) y camaras
  2) por camara: loci fijos, pesos de Ext^1, n_i, n_zero, P_t
  3) diagnostico de la naturaleza del moduli:
       - si todos los loci son aislados -> certificado de toricidad
       - si hay loci con n_zero>0 -> mirar el rango del retículo generado por
         los pesos: si es 1, un subtoro 1-dim actua trivialmente y el moduli
         NO puede ser torico (tiene curvas fijas).

Escritura incremental a plots/case_dp7_122.json
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, json
from math import gcd
from fractions import Fraction
from itertools import product as iterproduct, combinations
import numpy as np

sys.stdout.reconfigure(line_buffering=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci
from toric_cert import find_H_odd

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [1, 2, 2]
C2 = 2
MD_WALLS = 4          # max_delta para enumerar paredes
MD_BETTI = 5          # max_delta para el calculo de Betti

OUT = os.path.join(HERE, 'plots')
os.makedirs(OUT, exist_ok=True)

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)
cones_f = fan.cones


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


def c2_of(A_vals, deltas, pat):
    def sl(r1, r2):
        return any(r1 in g and r2 in g for g in pat)
    sA = [sum(A_vals[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    sAD = [sum((A_vals[i]+deltas[i])*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    t1 = Fraction(iv(sA, sA), 2)
    t2 = Fraction(iv(sAD, sAD), 2)
    pi = 0
    for (r1, r2) in cones_f:
        a1, a2, dd1, dd2 = A_vals[r1], A_vals[r2], deltas[r1], deltas[r2]
        leq = sl(r1, r2)

        def dv(l, a, dd):
            return 0 if l < a else (2 if (dd == 0 or l >= a+dd) else 1)

        def chi_fn(d1, d2):
            if d1 == 0 or d2 == 0: return 0
            if d1 == 2 and d2 == 2: return 2
            if d1 == 2: return d2
            if d2 == 2: return d1
            return 1 if leq else 0

        for j in range(1, 3):
            for l1 in range(a1-1, a1+dd1+1):
                for l2 in range(a2-1, a2+dd2+1):
                    dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)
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
    return int(Fraction(iv(ch1, ch1), 2) - (t1 + t2 - pi)), ch1


def rgs(n):
    def h(c, mx):
        if len(c) == n:
            yield list(c); return
        for v in range(mx+1):
            c.append(v); yield from h(c, max(mx, v+1)); c.pop()
    yield from h([], 0)


print("=" * 78)
print(f"dP7  c1={C1}  c2={C2}   si={[iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]}")
print(f"c1^2 = {iv(C1, C1)}   dim esperada = {4*C2 - iv(C1,C1) - 3}")
print("=" * 78)

# ---------- 1) candidatos con c1, c2 correctos (para las paredes) ----------
print(f"\n1) candidatos (max_delta={MD_WALLS}) ...")
candidates = []
for deltas in iterproduct(range(0, MD_WALLS+1), repeat=e):
    if sum(deltas) == 0:
        continue
    A = [0]*e
    ok = True
    for j in range(k):
        num = -(C1[j] + deltas[0]*D_in_basis[0][j] + deltas[1]*D_in_basis[1][j] + deltas[j+2])
        if num % 2:
            ok = False; break
        A[j+2] = num // 2
    if not ok:
        continue
    A = tuple(A)
    active = [i for i in range(e) if deltas[i] > 0]
    if len(active) < 2:
        continue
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

# ---------- 2) paredes ----------
walls_set = {}
for cd in candidates:
    deltas, pat = cd['deltas'], cd['pat']
    tot = [sum(deltas[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    for g in pat:
        Vg = [tot[j] - 2*sum(deltas[i]*D_in_basis[i][j] for i in g) for j in range(k)]
        if all(x == 0 for x in Vg):
            continue
        f = functional(Vg)
        key = min(prim(f), prim(tuple(-x for x in f)))
        walls_set.setdefault(key, []).append((deltas, pat))
print(f"2) {len(walls_set)} hiperplanos distintos")

facets = [functional(D_in_basis[i]) for i in range(e)]
cone_verts = []
for combo in combinations(range(e), k-1):
    Am = np.array([facets[i] for i in combo], dtype=float)
    if np.linalg.matrix_rank(Am) < k-1:
        continue
    null = np.linalg.svd(Am)[2][-1]
    vals = [sum(facets[i][j]*null[j] for j in range(k)) for i in range(e)]
    if all(v >= -1e-9 for v in vals) and any(v > 1e-9 for v in vals):
        cone_verts.append(null)
    elif all(v <= 1e-9 for v in vals) and any(v < -1e-9 for v in vals):
        cone_verts.append(-null)

relevant = []
for f in walls_set:
    vals = [sum(f[j]*v[j] for j in range(k)) for v in cone_verts]
    if vals and min(vals) < -1e-9 and max(vals) > 1e-9:
        relevant.append(f)


def fmt_ineq(f):
    ts = []
    for var, c in zip(['a', 'b', 'c'], f):
        if c == 0: continue
        ts.append(f"{c}{var}" if abs(c) != 1 else (var if c > 0 else f"-{var}"))
    return ' + '.join(ts).replace('+ -', '- ') + ' = 0'


print(f"   {len(relevant)} paredes RELEVANTES:")
for f in relevant:
    print(f"      {fmt_ineq(f)}")

# ---------- 3) camaras ----------
# Una CAMARA es una region ABIERTA: exigimos signo != 0 en todas las paredes
# relevantes. Un H con algun signo 0 esta SOBRE una pared, no es una camara,
# y ahi la paridad de c1.H puede estar forzada (no hay entorno donde moverse).
all_walls = list(facets) + relevant
regions, on_wall = {}, 0
for H in iterproduct(range(1, 26), repeat=k):
    H = list(H)
    if not ample(H):
        continue
    sv = tuple(int(np.sign(sum(f[j]*H[j] for j in range(k)))) for f in all_walls)
    if 0 in sv[e:]:
        on_wall += 1
        continue
    if sv not in regions or sum(H) < sum(regions[sv]):
        regions[sv] = H
print(f"3) {len(regions)} camaras abiertas  ({on_wall} muestras sobre paredes, descartadas)")


def weights_of(ext1):
    ws = []
    for w, c in sorted((ext1 or {}).items()):
        if c > 0:
            ws.extend([tuple(w)]*c)
    return ws


def fmt_pt(b):
    if not b:
        return "vacio"
    return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                      for d in sorted(b))


def is_pal(b):
    if not b: return True
    mx = max(b)
    return all(b.get(d, 0) == b.get(mx-d, 0) for d in b)


def lattice_rank(vs):
    if not vs:
        return 0
    M = np.array(vs, dtype=float)
    return int(np.linalg.matrix_rank(M))


# ---------- 4) Betti por camara ----------
print(f"\n4) Betti por camara (max_delta={MD_BETTI}):")
results = []
for idx, (sv, H) in enumerate(sorted(regions.items(), key=lambda kv: sum(kv[1]))):
    if iv(C1, H) % 2 == 0:
        # NO saltar: la camara es abierta, asi que se puede mover H dentro de
        # ella hasta que c1.H sea impar (existe siempre si c1 no es 2-divisible).
        H2 = find_H_odd(H, all_walls, C1, iv)
        if H2 is None:
            print(f"   camara {idx+1}: H={H} c1.H par y c1 ∈ 2·Pic(X) "
                  f"-> imposible tener c1.H impar, salto")
            continue
        print(f"   camara {idx+1}: H={H} c1.H={iv(C1,H)} par -> muevo a H={H2} "
              f"c1.H={iv(C1,H2)}")
        H = H2
    c1H = iv(C1, H)
    told = sys.stdout
    sys.stdout = io.StringIO()
    try:
        layers, betti, expdim, total = precompute_all_loci(RAYS, H, C1, C2, max_delta=MD_BETTI)
    except Exception as ex:
        sys.stdout = told
        print(f"   camara {idx+1}: H={H} ERROR {ex}")
        continue
    finally:
        sys.stdout = told

    loci = [en for L in layers for en in L['entries']]
    n0pos = [l for l in loci if l['n_zero'] > 0]
    allw = [w for l in loci for w in weights_of(l['ext1_weights'])]
    nzw = [w for w in allw if w != (0, 0)]
    rk = lattice_rank(nzw)

    print(f"\n   --- camara {idx+1}: H={H}  H.D={hw(H)}  c1.H={c1H} ---")
    print(f"       P_t = {fmt_pt(betti)}   palindromico={is_pal(betti)}  chi={sum(betti.values())}")
    print(f"       #loci={len(loci)}  loci con n_zero>0: {len(n0pos)}")
    print(f"       rango del reticulo de pesos != 0: {rk}")
    for i, en in enumerate(loci):
        ws = weights_of(en['ext1_weights'])
        d = en['config'].get('n_free', 0) if isinstance(en.get('config'), dict) else 0
        print(f"       L{i+1}: D={tuple(en['deltas'])} pat={en['pattern']}")
        print(f"            pesos={ws}  n_i={en['n_i']} n_zero={en['n_zero']}")

    results.append({
        'chamber': idx+1, 'H': H, 'HD': hw(H), 'c1H': c1H,
        'P_t': fmt_pt(betti), 'betti': {str(a): b for a, b in betti.items()},
        'chi': sum(betti.values()), 'pal': is_pal(betti),
        'n_loci': len(loci), 'n_loci_n0pos': len(n0pos),
        'weight_lattice_rank': rk,
        'loci': [{'deltas': list(en['deltas']), 'A': list(en['A']),
                  'pattern': en['pattern'],
                  'pesos': [list(w) for w in weights_of(en['ext1_weights'])],
                  'n_i': en['n_i'], 'n_zero': en['n_zero']} for en in loci],
    })
    tmp = os.path.join(OUT, 'case_dp7_122.json.tmp')
    with open(tmp, 'w') as fh:
        json.dump({'rays': RAYS, 'c1': C1, 'c2': C2,
                   'walls': [fmt_ineq(f) for f in relevant],
                   'n_chambers': len(regions), 'results': results}, fh, indent=1)
    os.replace(tmp, os.path.join(OUT, 'case_dp7_122.json'))

print("\n" + "=" * 78)
print("RESUMEN")
for r in results:
    print(f"  H={r['H']}  P_t={r['P_t']}  #loci={r['n_loci']} "
          f"(n0>0: {r['n_loci_n0pos']})  rank pesos={r['weight_lattice_rank']}")
print("=" * 78)
