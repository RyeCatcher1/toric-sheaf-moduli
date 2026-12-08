"""
check_walls_not_chambers.py — Las "camaras 2 y 4" de dP7 c1=[1,2,2] c2=2 NO
eran camaras: eran puntos SOBRE una pared.

Paredes relevantes:   -a - b + 2c = 0    y    -3a + b = 0
  H=[2,4,3]:  -2 - 4 + 2*3  = 0     <- esta EN la pared
  H=[2,6,5]:  -3*2 + 6      = 0     <- esta EN la pared

El enumerador de regiones agrupaba por vector de signos SIN exigir que todas
las entradas fueran != 0, asi que los puntos de pared aparecian como
"regiones" propias. Y justamente en una pared c1.H tiene paridad forzada:
un punto de pared no tiene entorno dentro de una camara, asi que ahi si es
legitimo no poder mover H manteniendo el "vector de signos".

CONCLUSION: hay 3 camaras (no 5 regiones), y las 3 se calcularon.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
sys.stdout.reconfigure(line_buffering=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'calculo_numeros_de_betti'))

from itertools import product as iterproduct
from toric_cert import surface_data, sign_vec, find_H_odd

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [1, 2, 2]
sd = surface_data(RAYS)
D, iv, e, k = sd['D'], sd['iv'], sd['e'], sd['k']
facets = [tuple(sum(sd['M'][j][l] * D[i][l] for l in range(k)) for j in range(k))
          for i in range(e)]
REL = [(-1, -1, 2), (-3, 1, 0)]
walls = facets + REL


def lbl(f):
    t = []
    for var, c in zip('abc', f):
        if c:
            t.append(f"{c}{var}" if abs(c) != 1 else (var if c > 0 else f"-{var}"))
    return ' + '.join(t).replace('+ -', '- ')


print("Paredes relevantes:")
for f in REL:
    print(f"   {lbl(f)} = 0")

print("\nLos H que antes se reportaban como 'camara par':")
for H in ([2, 4, 3], [2, 6, 5]):
    vals = [sum(f[j] * H[j] for j in range(k)) for f in REL]
    print(f"   H={H}  c1.H={iv(C1,H)}   valores en las paredes: "
          f"{[f'{lbl(f)} = {v}' for f, v in zip(REL, vals)]}")
    print(f"       -> {'EN UNA PARED (no es camara)' if 0 in vals else 'interior'}")

print("\nRegiones exigiendo signo != 0 en TODAS las paredes (camaras de verdad):")
regions = {}
for H in iterproduct(range(1, 26), repeat=k):
    H = list(H)
    if not all(iv(H, D[i]) > 0 for i in range(e)):
        continue
    sv = sign_vec(H, walls)
    if 0 in sv:
        continue
    if sv not in regions:
        regions[sv] = H
    elif sum(H) < sum(regions[sv]):
        regions[sv] = H

print(f"   {len(regions)} camaras abiertas")
for i, (sv, H0) in enumerate(sorted(regions.items(), key=lambda kv: sum(kv[1]))):
    H = find_H_odd(H0, walls, C1, iv)
    sgn = [('+' if s > 0 else '-') for s in sv[e:]]
    print(f"   camara {i+1}: H0={H0} c1.H0={iv(C1,H0)}  signos paredes={sgn}")
    print(f"        -> H impar = {H}  c1.H={iv(C1,H) if H else None}  "
          f"misma camara={sign_vec(H, walls) == sv if H else None}")
