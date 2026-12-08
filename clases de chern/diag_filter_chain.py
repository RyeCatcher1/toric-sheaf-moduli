"""
diag_filter_chain.py — Donde se corta la cadena de filtros en hunt_Fa_bigbase?
Cuenta, para una superficie de 7 rayos:
  cuantos c1 candidatos -> cuantos con dim=2 -> cuantos con H amplio -> con c1.H impar
Todo aritmetico, instantaneo.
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
from itertools import combinations

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays


def blowup(rays, i):
    n = len(rays)
    a, b = rays[i], rays[(i + 1) % n]
    return rays[:i + 1] + [(a[0] + b[0], a[1] + b[1])] + rays[i + 1:]


P2 = [(1, 0), (0, 1), (-1, -1)]
r = list(P2)
for _ in range(4):
    r = blowup(r, 0)
rays = r
e = len(rays)
print(f"superficie de prueba: e={e}, rayos={rays}")

fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
k = len(fan.pic_basis)


def iv(d1, d2):
    return sum(d1[a] * d2[b] * int_matrix[a][b] for a in range(k) for b in range(k))


print(f"  Pic rango k={k}")
print(f"  D_in_basis = {D_in_basis}")
print(f"  autointersecciones = {[iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]}")
print()

# candidatos c1
c1s = []
for i in range(k):
    for s in (1, -1):
        v = [0]*k; v[i] = s; c1s.append(('sparse', v))
        v = [0]*k; v[i] = 2*s; c1s.append(('sparse', v))
for i, j in combinations(range(k), 2):
    for si in (1, -1):
        for sj in (1, -1):
            v = [0]*k; v[i] = si; v[j] = sj; c1s.append(('sparse', v))
for i in range(e):
    c1s.append(('D_i', list(D_in_basis[i])))
    c1s.append(('-D_i', [-c for c in D_in_basis[i]]))

print(f"1) c1 candidatos: {len(c1s)}")

dim2 = []
for tag, c1 in c1s:
    sq = iv(c1, c1)
    for c2 in (1, 2):
        if 4*c2 - sq - 3 == 2:
            dim2.append((tag, c1, sq, c2))
print(f"2) con dim=2: {len(dim2)}")
if dim2:
    from collections import Counter
    print(f"   por c2: {dict(Counter(d[3] for d in dim2))}")
    print(f"   ejemplos: {[(d[1], d[2], d[3]) for d in dim2[:5]]}")

# -K y amplitud
negK = [sum(D_in_basis[i][j] for i in range(e)) for j in range(k)]
hwK = [iv(negK, D_in_basis[i]) for i in range(e)]
print()
print(f"3) -K = {negK}")
print(f"   -K.D_i = {hwK}")
print(f"   -K amplio? {all(w > 0 for w in hwK)}   "
      f"(hay {sum(1 for w in hwK if w <= 0)} con -K.D_i <= 0)")

# buscar CUALQUIER H amplio por fuerza bruta chica
print()
print("4) busqueda de H amplio por fuerza bruta (coef 1..4):")
from itertools import product as ip
found = []
for co in ip(range(1, 5), repeat=k):
    H = list(co)
    if all(iv(H, D_in_basis[i]) > 0 for i in range(e)):
        found.append(H)
        if len(found) >= 5:
            break
print(f"   {len(found)} encontrados (busqueda cortada en 5): {found[:5]}")
if not found:
    print("   *** NINGUNO: esta superficie NO tiene H amplio de coeficientes chicos")
    print("   (tiene curvas muy negativas; el cono amplio es muy estrecho)")

if found and dim2:
    print()
    print("5) combinaciones (c1,c2,H) con c1.H impar:")
    n_ok = 0
    for tag, c1, sq, c2 in dim2:
        for H in found:
            if iv(c1, H) % 2 != 0:
                n_ok += 1
                if n_ok <= 6:
                    print(f"   c1={c1} (c1^2={sq}) c2={c2} H={H} c1.H={iv(c1,H)}")
    print(f"   total: {n_ok}")
    if n_ok == 0:
        print("   *** todas dan c1.H PAR")
