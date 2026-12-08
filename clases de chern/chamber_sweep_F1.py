"""
chamber_sweep_F1.py — Estructura de camaras para M(r=2, c1=F, c2=1) sobre F_1,
barriendo divisores amplios H = a*E + b*F.

Convencion: E^2=0, E.F=1, F^2=-1 (F es la (-1)-curva en F_1).
  D3 = E,  D4 = E + F   =>   E = D3,  F = D4 - D3
En la base de Pic {D3, D4}:
  H = a*E + b*F = [a-b, b]
  c1 = F        = [-1, 1]

H.D_i = (b, a-b, b, a)  =>  H amplio  <=>  a > b > 0
c1.H = a - b            =>  impar evita semiestables estrictos
c1^2 = -1               =>  dim = 4*c2 - c1^2 - 3 = 2  para c2 = 1

Como las condiciones de estabilidad son homogeneas en H, solo importa el
cociente a/b: barremos pares coprimos con a > b > 0 ordenados por a/b.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, time
from math import gcd
from fractions import Fraction

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import numpy as np
from betti_general import (
    build_fan_from_rays, search_stable, build_bundle, compute_ext1, compute_betti,
)
from betti_helpers import classify_weights_fast

RAYS = [(1, 0), (0, 1), (-1, 1), (0, -1)]
C1 = [-1, 1]          # = F
C2 = 1
MAX_DELTA = 6
MAX_A = 13            # barrer a <= MAX_A

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e = len(RAYS)
k = len(fan.pic_basis)
RAY_LABEL = {0: "D1", 1: "D2", 2: "D3", 3: "D4"}


def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t


def H_of(a, b):
    """H = a*E + b*F en la base de Pic {D3, D4}."""
    return [a - b, b]


def fmt_pt(betti):
    if not betti:
        return "0"
    keys = sorted(betti)
    out = []
    for d in keys:
        c = betti[d]
        if d == 0:
            out.append(str(c))
        elif c == 1:
            out.append(f"t^{d}")
        else:
            out.append(f"{c}t^{d}")
    return " + ".join(out)


def is_pal(betti):
    if not betti:
        return True
    keys = sorted(betti)
    mx = keys[-1]
    return all(betti.get(d, 0) == betti.get(mx - d, 0) for d in keys)


def quiet_betti(H):
    old = sys.stdout
    sys.stdout = io.StringIO()
    try:
        return compute_betti(RAYS, H, C1, C2, MAX_DELTA)
    except Exception:
        return None
    finally:
        sys.stdout = old


# ==========================================================================
# PARTE 1: el caso H = 2E + F en detalle
# ==========================================================================
print("=" * 74)
print("PARTE 1 — F_1,  r=2,  H = 2E+F,  c1 = F,  c2 = 1")
print("=" * 74)

a0, b0 = 2, 1
H0 = H_of(a0, b0)
print(f"  rayos = {RAYS}")
print(f"  matriz de interseccion en {{D3,D4}} = {int_matrix}")
print(f"  E = [1,0]: E^2={iv([1,0],[1,0])}   F = [-1,1]: F^2={iv([-1,1],[-1,1])}"
      f"   E.F={iv([1,0],[-1,1])}")
print(f"  H = {a0}E + {b0}F = {H0} en base (D3,D4),  H^2 = {iv(H0, H0)}")
print(f"  c1 = F = {C1},  c1^2 = {iv(C1,C1)},  c1.H = {iv(C1,H0)}"
      f" ({'impar' if iv(C1,H0) % 2 else 'PAR'})")
print(f"  H.D_i = {[iv(H0, D_in_basis[i]) for i in range(e)]}")
print(f"  dim esperada = {4*C2 - iv(C1,C1) - 3}   (c2=1 => solo fibrados, sin capas singulares)")
print()

old = sys.stdout
sys.stdout = io.StringIO()
vbs = [v for v in search_stable(fan, D_in_basis, int_matrix, C1, H0, MAX_DELTA)
       if v['c2'] == C2]
sys.stdout = old
print(f"  {len(vbs)} fibrados estables con c2={C2}:")
print()
for idx, vb in enumerate(vbs):
    bundle = build_bundle(fan, vb['A'], vb['deltas'], vb['lines'])
    ext1 = compute_ext1(bundle, fan)
    wc = classify_weights_fast(ext1) if ext1 else {
        'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}
    pat = vb['pattern']
    if pat in (None, 'single'):
        pat_str, m = str(pat), 1
    else:
        pat_str = " | ".join(sorted(
            "{" + ",".join(RAY_LABEL[r] for r in sorted(g)) + "}" for g in pat))
        m = len(pat)
    print(f"    #{idx+1}: A={vb['A']}  Delta={vb['deltas']}")
    print(f"         rectas: {pat_str}   (m={m} distintas)")
    print(f"         Ext^1 pesos = {dict(sorted(ext1.items())) if ext1 else 0}")
    print(f"         n_i={wc['n_i']}  n0={wc['zero']}  -> "
          f"{'punto' if wc['zero']==0 else f'(P^1)^{wc[chr(39)+chr(39)]}'}"
          if False else
          f"         n_i={wc['n_i']}  n0={wc['zero']}  -> "
          f"{'punto aislado' if wc['zero']==0 else '(P^1)^' + str(wc['zero'])}")
print()
b0_res = quiet_betti(H0)
print(f"  ==> P_t = {fmt_pt(b0_res)}   b_2 = {b0_res.get(2,0)}   "
      f"chi = {sum(b0_res.values())}   palindromico = {is_pal(b0_res)}")
print()


# ==========================================================================
# PARTE 2: barrido de camaras
# ==========================================================================
print("=" * 74)
print("PARTE 2 — barrido de H = a*E + b*F amplios (a > b > 0, coprimos)")
print("=" * 74)

pairs = []
for a in range(2, MAX_A + 1):
    for b in range(1, a):
        if gcd(a, b) == 1:
            pairs.append((a, b))
pairs.sort(key=lambda ab: Fraction(ab[0], ab[1]))

print(f"  {len(pairs)} polarizaciones (ordenadas por a/b creciente)")
print()
print(f"  {'a':>3} {'b':>3} {'a/b':>7} {'H(Pic)':>10} {'H^2':>4} {'c1.H':>5} "
      f"{'par?':>5} {'#loci':>6}  P_t")
print("  " + "-" * 88)

rows = []
t_start = time.time()
for (a, b) in pairs:
    H = H_of(a, b)
    ratio = Fraction(a, b)
    c1H = iv(C1, H)
    Hsq = iv(H, H)

    old = sys.stdout
    sys.stdout = io.StringIO()
    try:
        vbs_n = len([v for v in search_stable(fan, D_in_basis, int_matrix, C1, H, MAX_DELTA)
                     if v['c2'] == C2])
    except Exception:
        vbs_n = -1
    finally:
        sys.stdout = old

    betti = quiet_betti(H)
    if betti is None:
        print(f"  {a:>3} {b:>3} {str(ratio):>7} {str(H):>10} {Hsq:>4} {c1H:>5} "
              f"{'':>5} {'':>6}  ERROR")
        continue

    rows.append({'a': a, 'b': b, 'ratio': ratio, 'H': H, 'Hsq': Hsq,
                 'c1H': c1H, 'nloci': vbs_n, 'betti': betti})
    print(f"  {a:>3} {b:>3} {str(ratio):>7} {str(H):>10} {Hsq:>4} {c1H:>5} "
          f"{'PAR' if c1H % 2 == 0 else '':>5} {vbs_n:>6}  {fmt_pt(betti)}")

print()
print(f"  tiempo total: {time.time()-t_start:.1f}s")
print()

# --- agrupar en camaras por P_t identico y consecutivo en a/b ---
print("=" * 74)
print("CAMARAS (agrupando polarizaciones consecutivas con igual P_t)")
print("=" * 74)
print()

chambers = []
for r in rows:
    key = tuple(sorted(r['betti'].items()))
    if chambers and chambers[-1]['key'] == key:
        chambers[-1]['members'].append(r)
    else:
        chambers.append({'key': key, 'betti': r['betti'], 'members': [r]})

for i, ch in enumerate(chambers):
    ms = ch['members']
    lo = ms[0]['ratio']
    hi = ms[-1]['ratio']
    reps = ", ".join(f"{m['a']}E+{m['b']}F" for m in ms[:6])
    if len(ms) > 6:
        reps += f", ... (+{len(ms)-6})"
    b2 = ch['betti'].get(2, 0)
    print(f"  Camara {i+1}:  a/b en [{lo}, {hi}]   ({len(ms)} polarizaciones)")
    print(f"     P_t = {fmt_pt(ch['betti'])}")
    print(f"     b_2 = {b2}   chi = {sum(ch['betti'].values())}   "
          f"palindromico = {is_pal(ch['betti'])}")
    print(f"     ej: {reps}")
    print()

print(f"  Total de valores distintos de P_t: "
      f"{len({tuple(sorted(r['betti'].items())) for r in rows})}")
print()

# --- resumen: P_t distintos y donde aparecen ---
print("=" * 74)
print("RESUMEN — cada P_t distinto y en que cocientes a/b aparece")
print("=" * 74)
print()
bykey = {}
for r in rows:
    bykey.setdefault(tuple(sorted(r['betti'].items())), []).append(r)
for key, ms in sorted(bykey.items(), key=lambda kv: -len(kv[1])):
    betti = dict(key)
    ratios = sorted({m['ratio'] for m in ms})
    print(f"  P_t = {fmt_pt(betti)}")
    print(f"     b_2={betti.get(2,0)}  chi={sum(betti.values())}  "
          f"#polarizaciones={len(ms)}")
    print(f"     a/b: {', '.join(str(x) for x in ratios[:14])}"
          + (" ..." if len(ratios) > 14 else ""))
    print()
