"""
walls_neg_e5.py — Analisis EXACTO de camaras para
    rayos = (1,0),(0,1),(-1,1),(-1,0),(-1,-1)   c1 = [-1,0,1]   c2 = 1

En vez de muestrear H al azar, se calculan las PAREDES GIT explicitamente.

IDEA
----
La condicion de estabilidad de un fibrado con datos (Delta, patron) es, para
cada bloque g del patron:
      2 * sum_{i in g} (H.D_i) Delta_i  <  sum_i (H.D_i) Delta_i
que es LINEAL en H. Reescribiendo:
      H . V_g > 0,      V_g := sum_i Delta_i D_i - 2 sum_{i in g} Delta_i D_i
o sea cada bloque define un hiperplano {H : H.V_g = 0} en Pic(X) ⊗ R.

Las camaras son las componentes conexas del cono amplio menos la union de esas
paredes. Un fibrado aparece/desaparece exactamente al cruzar una.

PLAN
----
1. Cono amplio: 5 desigualdades H.D_i > 0. Se calculan sus RAYOS EXTREMALES
   resolviendo pares de ecuaciones H.D_i = H.D_j = 0 (producto cruzado en 3D)
   y quedandose con los que cumplen el resto.
2. Candidatos: todos los (A, Delta, patron) con el c1 pedido y c2 correcto
   (el calculo de c2 NO depende de H, solo la estabilidad).
3. Paredes: los V_g de cada candidato. Una pared es RELEVANTE solo si cambia
   de signo sobre el cono amplio; se testea evaluando en los rayos extremales.
   Si ninguna es relevante => hay UNA sola camara, y esta demostrado, no
   muestreado.
4. Muestreo guiado: baricentro, rayos extremales perturbados hacia adentro,
   puntos pegados a cada pared (ambos lados) y a las intersecciones de paredes.
   Cada H se etiqueta con su VECTOR DE SIGNOS sobre las paredes relevantes:
   eso identifica la camara combinatoriamente, asi que Betti se calcula una
   sola vez por camara.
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

RAYS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1)]
C1 = [-1, 0, 1]
C2 = 1
MAX_DELTA = 5
MD_MIN, MD_MAX = 3, 6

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


# funcional de H asociado a una clase V:  H -> iv(H, V)
def functional(V):
    """Vector c tal que iv(H,V) = sum_j H[j]*c[j]."""
    return [sum(int_matrix[j][b] * V[b] for b in range(k)) for j in range(k)]


print("=" * 100)
print("ANALISIS EXACTO DE CAMARAS")
print("=" * 100)
si_base = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
print(f"  rayos = {RAYS}")
print(f"  autointersecciones de la base = {si_base}")
print(f"  c1 = {C1}, c1^2 = {iv(C1,C1)}, c2 = {C2}, dim = {4*C2 - iv(C1,C1) - 3}")
negK = [sum(D_in_basis[i][j] for i in range(e)) for j in range(k)]
print(f"  -K = {negK}, -K.D_i = {hw(negK)}, -K amplio = {all(x>0 for x in hw(negK))}")
print()

# ---------------------------------------------------------------- 1) cono amplio
print("=" * 100)
print("1) CONO AMPLIO:  H.D_i > 0  para i=1..5")
print("=" * 100)
facet = [functional(D_in_basis[i]) for i in range(e)]
for i in range(e):
    print(f"   H.D{i+1} = {facet[i]} . H   > 0")


def cross3(u, v):
    return [u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0]]


extremal = []
for i, j in combinations(range(e), 2):
    r = cross3(facet[i], facet[j])
    if all(x == 0 for x in r):
        continue
    for cand in (r, [-x for x in r]):
        vals = [sum(facet[l][t] * cand[t] for t in range(k)) for l in range(e)]
        if all(v >= 0 for v in vals) and any(v > 0 for v in vals):
            p = prim(cand)
            if p not in extremal:
                extremal.append(p)
print()
print(f"   rayos extremales del cono nef ({len(extremal)}):")
for r in extremal:
    print(f"      {r}   H.D_i = {hw(r)}")
if not extremal:
    print("   *** no pude calcular los rayos extremales")
    raise SystemExit

bary = [sum(r[j] for r in extremal) for j in range(k)]
bary = prim(bary)
print(f"   baricentro (suma de extremales) = {bary}   H.D_i = {hw(bary)}   "
      f"amplio = {all(x>0 for x in hw(bary))}")
print()

# ------------------------------------------------- 2) candidatos (sin filtro H)
print("=" * 100)
print("2) CANDIDATOS con c1 correcto y c2 = 1  (independiente de H)")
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
        A[j+2] = num//2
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

print(f"   {len(cands)} candidatos (Delta hasta {MAX_DELTA}) con c1={C1}, c2={C2}")
print()

# ------------------------------------------------------------------- 3) paredes
print("=" * 100)
print("3) PAREDES GIT:   H.V_g = 0,   V_g = sum_i D_i*Delta_i - 2*sum_{i in g} D_i*Delta_i")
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

print(f"   de esos, RELEVANTES (cambian de signo sobre el cono amplio): {len(relevant)}")
for w in relevant[:20]:
    f = functional(w)
    print(f"      V = {w}   funcional {f}   en extremales: "
          f"{[sum(f[t]*r[t] for t in range(k)) for r in extremal]}")
print()

if not relevant:
    print("   *** NINGUNA pared corta el cono amplio.")
    print("   *** => HAY UNA SOLA CAMARA, y esto es una DEMOSTRACION, no un muestreo:")
    print("   ***    toda H amplia da el mismo conjunto de fibrados estables.")
    print()

# ---------------------------------------------------- 4) muestreo guiado
print("=" * 100)
print("4) MUESTREO GUIADO  (baricentro, extremales, pegado a paredes)")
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
# pegado a cada pared relevante, de los dos lados
for wi, w in enumerate(relevant):
    f = functional(w)
    for r in extremal:
        vr = sum(f[t]*r[t] for t in range(k))
        for r2 in extremal:
            v2 = sum(f[t]*r2[t] for t in range(k))
            if vr*v2 < 0:
                # combinacion que cruza la pared: v2*r - vr*r2 la anula
                base = [v2*r[t] - vr*r2[t] for t in range(k)]
                for eps in (1, 2, 5):
                    add([base[t]*10 + eps*r[t] for t in range(k)], f"pared{wi}+")
                    add([base[t]*10 - eps*r[t] for t in range(k)], f"pared{wi}-")
# aleatorio dentro del cono
import random
rnd = random.Random(5)
for _ in range(3000):
    co = [rnd.randint(1, 40) for _ in extremal]
    H = [sum(co[i]*extremal[i][t] for i in range(len(extremal))) for t in range(k)]
    add(H, "aleatorio")
    if len(samples) > 700:
        break

print(f"   {len(samples)} polarizaciones amplias con c1.H impar")
bysig = {}
for H, tag in samples:
    bysig.setdefault(signature(H), []).append((H, tag))
print(f"   {len(bysig)} vectores de signo distintos = camaras candidatas")
for sig, ms in bysig.items():
    print(f"      sig={sig}  ({len(ms)} H)  ej {ms[0][0]} H.D={hw(ms[0][0])}")
print()

# -------------------------------------------- 5) Betti una vez por camara
print("=" * 100)
print("5) BETTI Y MODULO, una vez por camara")
print("=" * 100)


def selfints(rr):
    n = len(rr)
    out = []
    for i in range(n):
        pr, cu, nx = rr[(i-1) % n], rr[i], rr[(i+1) % n]
        sx, sy = pr[0]+nx[0], pr[1]+nx[1]
        if cu[0] != 0:
            if sx % cu[0]: return None
            a = -sx//cu[0]
            if sy != -a*cu[1]: return None
        else:
            if sy % cu[1]: return None
            a = -sy//cu[1]
            if sx != -a*cu[0]: return None
        out.append(a)
    return out


def weights_of(x):
    ws = []
    for w, c in sorted((x or {}).items()):
        if c > 0:
            ws.extend([tuple(w)]*c)
    return ws


def reconstruct(loci):
    if not loci or any(l['n_zero'] != 0 for l in loci):
        return {'ok': False, 'reason': 'loci con n0>0 o vacio'}
    cn = []
    for l in loci:
        ws = weights_of(l['ext1_weights'])
        if len(ws) != 2:
            return {'ok': False, 'reason': f'{len(ws)} pesos'}
        (a, b), (c, d) = ws
        det = a*d - b*c
        if det not in (1, -1):
            return {'ok': False, 'reason': 'det no unimodular'}
        cn.append(((d//det, (-c)//det), ((-b)//det, a//det)))
    rr = sorted({x for c in cn for x in c}, key=lambda v: atan2(v[1], v[0]))
    n = len(rr)
    if n != len(loci):
        return {'ok': False, 'reason': f'{n} rayos vs {len(loci)} puntos'}
    for i in range(n):
        p, q = rr[i], rr[(i+1) % n]
        if abs(p[0]*q[1]-p[1]*q[0]) != 1:
            return {'ok': False, 'reason': 'no completo'}
    if {frozenset(c) for c in cn} != {frozenset((rr[i], rr[(i+1) % n])) for i in range(n)}:
        return {'ok': False, 'reason': 'conos != adyacentes'}
    si = selfints(rr)
    if si is None:
        return {'ok': False, 'reason': 'si no entera'}
    a_val = None
    if n == 3:
        ident = "P^2"
    elif n == 4:
        if all(s == 0 for s in si):
            ident, a_val = "F_0", 0
        else:
            ng = [s for s in si if s < 0]
            if len(ng) == 1:
                a_val = -ng[0]; ident = f"F_{a_val}"
            else:
                ident = f"4rayos si={si}"
    else:
        ident = f"{n}rayos si={si}"
    return {'ok': True, 'rays': [list(x) for x in rr], 'si': si,
            'identification': ident, 'a': a_val}


def fmt(b):
    if not b: return "0"
    return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                      for d in sorted(b))


def pal(b):
    if not b: return True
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
    rec = reconstruct(loci)
    results.append({'sig': sig, 'H': H, 'hw': hw(H), 'c1H': iv(C1, H),
                    'n_loci': len(loci), 'betti': {str(x): v for x, v in betti.items()},
                    'P_t': fmt(betti), 'b2': betti.get(2, 0), 'pal': pal(betti),
                    'maxd': mdu, 'converged': conv,
                    'moduli': rec['identification'] if rec['ok'] else 'no recon',
                    'reason': rec.get('reason', ''), 'a': rec.get('a'),
                    'n_H': len(ms), 'tag': tag, 'fan': rec})
    print(f"   sig={sig}  H={H}  H.D={hw(H)}  #loci={len(loci)}  md={mdu}")
    print(f"      P_t = {fmt(betti)}   b2={betti.get(2,0)}   "
          f"{'conv' if conv else '*** NO conv'}   modulo = {results[-1]['moduli']}")

print()
print("=" * 100)
print("RESULTADO")
print("=" * 100)
from collections import Counter
print(f"   paredes GIT relevantes: {len(relevant)}")
print(f"   camaras detectadas (por vector de signos): {len(bysig)}")
print(f"   resultados distintos (P_t, modulo): "
      f"{len({(r['P_t'], r['moduli']) for r in results})}")
print()
for (pt, mod), n in Counter((r['P_t'], r['moduli']) for r in results).most_common():
    print(f"      {mod:<18} {pt:<24} en {n} camara(s)")
print()
avals = sorted({r['a'] for r in results if r.get('a') is not None})
print(f"   valores de a: {avals}")

with open('walls_neg_e5.json', 'w') as f:
    json.dump({'rays': [list(r) for r in RAYS], 'c1': C1, 'c2': C2,
               'base_si': si_base, 'extremal_rays': extremal,
               'n_candidates': len(cands), 'n_walls_total': len(walls),
               'relevant_walls': relevant, 'results': results}, f, indent=2)
print()
print("   guardado en walls_neg_e5.json")
