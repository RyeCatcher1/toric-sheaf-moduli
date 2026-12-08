"""
walls_dP7_negD5.py — Análisis EXACTO de cámaras para
    dP7: rayos = (1,0),(0,1),(-1,0),(-1,-1),(0,-1)
    c1 = -D5 = [0,0,-1]   c2 = 1

Se calculan las PAREDES GIT explícitamente:
    H . V_g > 0,   V_g = Σ Δ_i D_i - 2 Σ_{i∈g} Δ_i D_i

Las cámaras son componentes conexas del cono amplio − ∪ paredes.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, json
from fractions import Fraction
from math import gcd, atan2
from itertools import product as iterproduct, combinations

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [0, 0, -1]       # = -D5
C2 = 1
MAX_DELTA = 4
MD_MIN, MD_MAX = 3, 5

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)


def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))


def hw(H):
    return [iv(H, D_in_basis[i]) for i in range(e)]


def prim(v):
    g = 0
    for c in v:
        g = gcd(g, abs(int(c)))
    return [int(c) // g for c in v] if g > 1 else [int(c) for c in v]


def functional(V):
    """Vector c tal que iv(H,V) = Σ_j H[j]*c[j]."""
    return [sum(int_matrix[j][b] * V[b] for b in range(k)) for j in range(k)]


print("=" * 100)
print("ANÁLISIS EXACTO DE CÁMARAS — dP7, c1=-D5, c2=1")
print("=" * 100)
si_base = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
print(f"  rayos = {RAYS}")
print(f"  D_i en base Pic {{D3,D4,D5}}:")
for i in range(e):
    print(f"    D{i+1} = {D_in_basis[i]}")
print(f"  int_matrix = {int_matrix}")
print(f"  autointersecciones D_i^2 = {si_base}")
print(f"  c1 = -D5 = {C1},  c1^2 = {iv(C1,C1)},  c2 = {C2}")
print(f"  dim M = 4·{C2} - ({iv(C1,C1)}) - 3 = {4*C2 - iv(C1,C1) - 3}")
negK = [sum(D_in_basis[i][j] for i in range(e)) for j in range(k)]
print(f"  -K_X = {negK},  -K.D_i = {hw(negK)},  amplio = {all(x>0 for x in hw(negK))}")
print()

# ================================================================ 1) CONO AMPLIO
print("=" * 100)
print("1) CONO AMPLIO:  H.D_i > 0  para i=1..5")
print("=" * 100)
facet = [functional(D_in_basis[i]) for i in range(e)]
for i in range(e):
    print(f"   H.D{i+1} = {facet[i]} · H   > 0")


def cross3(u, v):
    return [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]


extremal = []
for i, j in combinations(range(e), 2):
    r = cross3(facet[i], facet[j])
    if all(x == 0 for x in r):
        continue
    for cand in (r, [-x for x in r]):
        vals = [sum(facet[l][t]*cand[t] for t in range(k)) for l in range(e)]
        if all(v >= 0 for v in vals) and any(v > 0 for v in vals):
            p = prim(cand)
            if p not in extremal:
                extremal.append(p)
print()
print(f"   Rayos extremales del cono nef ({len(extremal)}):")
for r in extremal:
    print(f"      {r}   H.D_i = {hw(r)}")

bary = [sum(r[j] for r in extremal) for j in range(k)]
bary = prim(bary)
print(f"   Baricentro = {bary}   H.D_i = {hw(bary)}   amplio = {all(x>0 for x in hw(bary))}")
print()

# ================================================== 2) CANDIDATOS (sin filtro H)
print("=" * 100)
print("2) CANDIDATOS con c1=-D5 y c2=1 (independiente de H)")
print("=" * 100)
cones_f = fan.cones


def gen_pats(active):
    n = len(active)
    if n == 0:
        return [None]
    if n == 1:
        return ['single']

    def rgs(length):
        def h(c, mx):
            if len(c) == length:
                yield list(c)
                return
            for v in range(mx + 1):
                c.append(v)
                yield from h(c, max(mx, v + 1))
                c.pop()
        yield from h([], 0)
    res = []
    for rg in rgs(n):
        gr = {}
        for idx, val in enumerate(rg):
            gr.setdefault(val, []).append(active[idx])
        res.append(tuple(frozenset(g) for g in gr.values()))
    return res


def c2_of(A_vals, deltas, pat):
    def sl(r1, r2):
        if pat in (None, 'single'):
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
                    def chi(d1, d2):
                        if d1 == 0 or d2 == 0: return 0
                        if d1 == 2 and d2 == 2: return 2
                        if d1 == 2: return d2
                        if d2 == 2: return d1
                        return 1 if leq else 0
                    if chi(dr1, dr2) >= j: continue
                    if not any(chi(dv(x, a1, dd1), dr2) >= j for x in range(l1, a1+dd1+1)):
                        continue
                    if any(chi(dr1, dv(x, a2, dd2)) >= j for x in range(l2, a2+dd2+1)):
                        pi += 1
    ch1 = [0]*k
    for i in range(e):
        w = 2*A_vals[i] + deltas[i]
        for j in range(k):
            ch1[j] -= w*D_in_basis[i][j]
    return int(Fraction(iv(ch1, ch1), 2) - (t1 + t2 - pi)), ch1


cands = []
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
    seen = set()
    for pat in gen_pats(active):
        pk = frozenset(frozenset(g) for g in pat) if pat not in (None, 'single') else pat
        if pk in seen:
            continue
        seen.add(pk)
        if pat in (None, 'single'):
            continue
        c2v, ch1 = c2_of(A, deltas, pat)
        if c2v != C2 or ch1 != C1:
            continue
        cands.append({'A': A, 'deltas': deltas, 'pat': pat})

print(f"   {len(cands)} candidatos (Δ hasta {MAX_DELTA}) con c1={C1}, c2={C2}")
print()

# ============================================================== 3) PAREDES GIT
print("=" * 100)
print("3) PAREDES GIT:   H·V_g = 0,   V_g = Σ Δ_i D_i − 2 Σ_{i∈g} Δ_i D_i")
print("=" * 100)
walls = {}
for cd in cands:
    deltas, pat = cd['deltas'], cd['pat']
    tot = [sum(deltas[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    for g in pat:
        Vg = [tot[j] - 2*sum(deltas[i]*D_in_basis[i][j] for i in g) for j in range(k)]
        if all(x == 0 for x in Vg):
            continue
        key = tuple(prim(Vg))
        neg = tuple(prim([-x for x in Vg]))
        kk = min(key, neg)
        walls.setdefault(kk, []).append((cd, g))

print(f"   {len(walls)} hiperplanos distintos (antes de filtrar)")

relevant = []
for w in walls:
    vals = [sum(functional(list(w))[t]*r[t] for t in range(k)) for r in extremal]
    pos = any(v > 0 for v in vals)
    ngt = any(v < 0 for v in vals)
    if pos and ngt:
        relevant.append(list(w))

print(f"   RELEVANTES (cruzan el cono amplio): {len(relevant)}")
for w in relevant:
    f = functional(w)
    print(f"      V = {w}   funcional {f}   en extremales: "
          f"{[sum(f[t]*r[t] for t in range(k)) for r in extremal]}")
print()

if not relevant:
    print("   *** NINGUNA pared corta el cono amplio.")
    print("   *** => UNA SOLA CÁMARA (demostrado, no muestreado)")
    print()

# ====================================================== 4) MUESTREO GUIADO
print("=" * 100)
print("4) MUESTREO GUIADO (baricentro, extremales, pegado a paredes)")
print("=" * 100)


def ample(H):
    return all(x > 0 for x in hw(H))


def signature(H):
    return tuple(0 if (v := sum(functional(w)[t]*H[t] for t in range(k))) == 0
                 else (1 if v > 0 else -1) for w in relevant)


samples, seen_H = [], set()


def add(H, tag):
    H = prim(H)
    if any(c == 0 for c in H) and not ample(H):
        return
    t = tuple(H)
    if t in seen_H or not ample(H):
        return
    if iv(C1, H) % 2 == 0:
        return
    seen_H.add(t)
    samples.append((H, tag))


add(bary, "baricentro")
for idx, r in enumerate(extremal):
    for m in (1, 4, 20, 100):
        add([m*x + y for x, y in zip(r, bary)], f"cerca extremal{idx}")
for i, j in combinations(range(len(extremal)), 2):
    mid = [extremal[i][t] + extremal[j][t] for t in range(k)]
    add(mid, f"medio ext{i},{j}")
    for m in (3, 10):
        add([m*extremal[i][t] + extremal[j][t] for t in range(k)], f"borde ext{i},{j}")
        add([extremal[i][t] + m*extremal[j][t] for t in range(k)], f"borde ext{j},{i}")
for wi, w in enumerate(relevant):
    f = functional(w)
    for r in extremal:
        vr = sum(f[t]*r[t] for t in range(k))
        for r2 in extremal:
            v2 = sum(f[t]*r2[t] for t in range(k))
            if vr * v2 < 0:
                base = [v2*r[t] - vr*r2[t] for t in range(k)]
                for eps in (1, 2, 5):
                    add([base[t]*10 + eps*r[t] for t in range(k)], f"pared{wi}+")
                    add([base[t]*10 - eps*r[t] for t in range(k)], f"pared{wi}-")
import random
rnd = random.Random(42)
for _ in range(3000):
    co = [rnd.randint(1, 40) for _ in extremal]
    H = [sum(co[i]*extremal[i][t] for i in range(len(extremal))) for t in range(k)]
    add(H, "aleatorio")
    if len(samples) > 700:
        break

print(f"   {len(samples)} polarizaciones amplias con c1·H impar")
bysig = {}
for H, tag in samples:
    bysig.setdefault(signature(H), []).append((H, tag))
print(f"   {len(bysig)} vectores de signo distintos = cámaras candidatas")
for sig, ms in bysig.items():
    print(f"      sig={sig}  ({len(ms)} H)  ej {ms[0][0]} H.D={hw(ms[0][0])}")
print()

# ========================================== 5) BETTI una vez por cámara
print("=" * 100)
print("5) BETTI por cámara")
print("=" * 100)


def fmt(b):
    if not b:
        return "0"
    return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                      for d in sorted(b))


def pal(b):
    if not b:
        return True
    ks = sorted(b); mx = ks[-1]
    return all(b.get(d, 0) == b.get(mx-d, 0) for d in ks)


results = []
for sig, ms in bysig.items():
    H, tag = ms[0]
    layers = betti = None
    conv, mdu = False, None
    for md in range(MD_MIN, MD_MAX+1):
        told = sys.stdout
        sys.stdout = io.StringIO()
        try:
            L_, b_, _, tot_ = precompute_all_loci(RAYS, H, C1, C2, max_delta=md)
        except Exception:
            sys.stdout = told
            break
        finally:
            sys.stdout = told
        layers, betti, mdu = L_, b_, md
        if pal(b_) and b_ and 0 in b_:
            conv = True
            break
    if layers is None:
        continue
    loci = [en for L in layers for en in L['entries']]
    results.append({'sig': sig, 'H': H, 'hw': hw(H), 'c1H': iv(C1, H),
                    'n_loci': len(loci), 'betti': betti,
                    'P_t': fmt(betti), 'b2': betti.get(2, 0), 'pal': pal(betti),
                    'maxd': mdu, 'converged': conv,
                    'n_H': len(ms), 'tag': tag})
    print(f"   sig={sig}  H={H}  H.D={hw(H)}  #loci={len(loci)}  md={mdu}")
    print(f"      P_t = {fmt(betti)}   b2={betti.get(2,0)}   "
          f"{'conv' if conv else '*** NO conv'}")

print()
print("=" * 100)
print("RESUMEN")
print("=" * 100)
print(f"   Paredes GIT relevantes: {len(relevant)}")
print(f"   Cámaras detectadas: {len(bysig)}")
print()
for r in results:
    print(f"   Cámara sig={r['sig']}:  P_t = {r['P_t']}  "
          f"(chi={sum(r['betti'].values())}, pal={r['pal']})")
    print(f"      ej H={r['H']}, H·D_i={r['hw']}, c1·H={r['c1H']}, #loci={r['n_loci']}")
print()

# Guardar
with open('walls_dP7_negD5.json', 'w') as f:
    json.dump({'rays': [list(r) for r in RAYS], 'c1': C1, 'c2': C2,
               'int_matrix': int_matrix,
               'extremal_rays': extremal,
               'n_candidates': len(cands), 'n_walls_total': len(walls),
               'relevant_walls': relevant,
               'chambers': [{'sig': list(r['sig']), 'H': r['H'], 'hw': r['hw'],
                             'P_t': r['P_t'], 'b2': r['b2'], 'pal': r['pal'],
                             'n_loci': r['n_loci'], 'converged': r['converged']}
                            for r in results]}, f, indent=2)
print("   Guardado en walls_dP7_negD5.json")
