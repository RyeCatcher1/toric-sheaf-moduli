"""
diag_dim2_bigbase.py — Por que no hay casos dim=2 en bases de 7..12 rayos?
Diagnostico: que valores de c1^2 aparecen, y cuantos c1 dan c1^2 = 4c2-5.
No calcula Betti, solo aritmetica: es instantaneo.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
from math import gcd
from itertools import product as iterproduct, combinations
from collections import Counter

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays


def blowup(rays, i):
    n = len(rays)
    a, b = rays[i], rays[(i + 1) % n]
    return rays[:i + 1] + [(a[0] + b[0], a[1] + b[1])] + rays[i + 1:]


def smooth(rays):
    n = len(rays)
    return all(abs(rays[i][0] * rays[(i + 1) % n][1]
                   - rays[i][1] * rays[(i + 1) % n][0]) == 1 for i in range(n))


P2 = [(1, 0), (0, 1), (-1, -1)]
surfs = []
seen = set()
for strat in ('cadena0', 'rotativo', 'cadenaFin'):
    r = list(P2)
    for step in range(10):
        r = blowup(r, 0 if strat == 'cadena0'
                   else (step % len(r) if strat == 'rotativo' else len(r) - 1))
        if 7 <= len(r) <= 12 and smooth(r) and tuple(r) not in seen:
            seen.add(tuple(r))
            surfs.append((f"e{len(r)}_{strat}", list(r)))
surfs.sort(key=lambda t: len(t[1]))

print("Diagnostico: valores de c1^2 alcanzables y cuantos dan dim=2")
print("dim=2  <=>  c1^2 = 4*c2 - 5  =>  c2=1: c1^2=-1;  c2=2: c1^2=3;  c2=3: c1^2=7")
print()

TARGETS = {-1: 1, 3: 2, 7: 3}

for sname, rays in surfs[:12]:
    e = len(rays)
    try:
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    except AssertionError:
        continue
    k = len(fan.pic_basis)

    def iv(d1, d2):
        return sum(d1[a] * d2[b] * int_matrix[a][b]
                   for a in range(k) for b in range(k))

    # autointersecciones de la base
    base_si = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]

    # c1 dispersos (como en hunt_Fa_bigbase)
    sparse = []
    for i in range(k):
        for s in (1, -1):
            v = [0] * k; v[i] = s; sparse.append(v)
            v = [0] * k; v[i] = 2 * s; sparse.append(v)
    for i, j in combinations(range(k), 2):
        for si in (1, -1):
            for sj in (1, -1):
                v = [0] * k; v[i] = si; v[j] = sj; sparse.append(v)

    sq_sparse = Counter(iv(c, c) for c in sparse)
    hits_sparse = {t: sq_sparse.get(t, 0) for t in TARGETS}

    # c1 = -D_i  (los divisores invariantes, en base de Pic)
    Dsq = Counter(iv(D_in_basis[i], D_in_basis[i]) for i in range(e))
    hitsD = {t: Dsq.get(t, 0) for t in TARGETS}

    print(f"{sname}  (e={e}, Pic rango {k})")
    print(f"   autointersecciones de la base: {base_si}")
    print(f"   c1^2 con c1 disperso: {dict(sorted(sq_sparse.items()))}")
    print(f"      -> aciertos dim2 {hits_sparse}")
    print(f"   c1^2 con c1 = D_i:    {dict(sorted(Dsq.items()))}")
    print(f"      -> aciertos dim2 {hitsD}  "
          f"(los D_i con D_i^2=-1 sirven para c2=1)")
    print()

print("=" * 80)
print("CONCLUSION")
print("=" * 80)
print("Para dim=2 con c2=1 hace falta c1^2 = -1.")
print("Los c1 = +-D_i con D_i^2 = -1 lo cumplen SIEMPRE (toda (-1)-curva sirve).")
print("El problema del script anterior: usaba c1 en coordenadas de la BASE DE PIC")
print("(+-e_i, +-e_i+-e_j), que NO son los D_i. Hay que usar las clases de los")
print("divisores invariantes D_i expresadas en la base de Pic.")
