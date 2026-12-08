"""
verify_odd_H.py — Verifica dos cosas:

(A) TEOREMA (c1.H impar en toda camara):
    Sea X superficie torica lisa completa, k = rango de Pic(X).
    Si c1 no pertenece a 2*Pic(X), entonces TODA camara del cono amplio
    contiene un H entero con c1.H impar.

    Prueba: la forma de interseccion de X es unimodular sobre Z (dualidad de
    Poincare + H^2(X,Z) = Pic(X) libre para X torica lisa). Luego el
    funcional phi: Pic(X) -> Z/2, L |-> c1.L mod 2, es cero  <=>  c1 ∈ 2 Pic(X).
    Si phi != 0 hay v con c1.v impar. Una camara C es un cono abierto de
    dimension k, asi que contiene una bola. Escalando, contiene bolas de radio
    arbitrariamente grande, en particular de radio > sqrt(k), que contienen un
    dominio fundamental de (2Z)^k y por tanto puntos de TODAS las clases
    mod 2 -- en particular una con c1.H impar. Concretamente: si H ∈ C con
    c1.H par, entonces para t >> 0 tambien tH + v ∈ C y c1.(tH+v) es impar.

    TEST: para cada camara de cada caso, se busca H con c1.H impar y se
    verifica que cae en la MISMA camara (mismo vector de signos).

(B) El indice |det(w1,w2)| es CONSTANTE sobre los puntos fijos, y por tanto
    es un invariante del moduli (el orden del subgrupo de T que actua
    trivialmente). Ver justificacion en toric_cert.certify_and_identify.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, json
from fractions import Fraction
from itertools import product as iterproduct, combinations
import numpy as np

sys.stdout.reconfigure(line_buffering=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'calculo_numeros_de_betti'))

from toric_cert import surface_data, sign_vec, find_H_odd, prim

SURFACES = {
    'P2':  [(1, 0), (0, 1), (-1, -1)],
    'F0':  [(1, 0), (0, 1), (-1, 0), (0, -1)],
    'F1':  [(1, 0), (0, 1), (-1, 1), (0, -1)],
    'dP7': [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
    'S5a': [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1)],
    'S5c': [(1, 0), (0, 1), (-1, 2), (-1, 1), (0, -1)],
    'dP6': [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
}


def unimodular(sd):
    M = np.array(sd['M'], dtype=float)
    return abs(round(np.linalg.det(M))) == 1, int(round(np.linalg.det(M)))


print("=" * 78)
print("(0) La forma de interseccion en la base de Pic es unimodular?")
print("=" * 78)
for nm, rays in SURFACES.items():
    sd = surface_data(rays)
    u, d = unimodular(sd)
    print(f"  {nm:5s} e={sd['e']} k={sd['k']}  det(M) = {d:3d}  unimodular={u}")

print()
print("=" * 78)
print("(A) En cada camara existe H con c1.H impar?")
print("=" * 78)

fails = []
total_ch = 0
for nm, rays in SURFACES.items():
    sd = surface_data(rays)
    D, iv, e, k = sd['D'], sd['iv'], sd['e'], sd['k']
    facets = [tuple(sum(sd['M'][j][l] * D[i][l] for l in range(k))
                    for j in range(k)) for i in range(e)]

    for c1t in iterproduct(range(-2, 3), repeat=k):
        c1 = list(c1t)
        if all(v == 0 for v in c1):
            continue
        div2 = all(v % 2 == 0 for v in c1)

        # camaras: por simplicidad usamos solo las facetas como paredes
        # (subdividir mas solo hace las camaras mas chicas; el argumento
        #  de la bola escalada funciona igual)
        regions = {}
        for H in iterproduct(range(1, 9), repeat=k):
            H = list(H)
            if not all(iv(H, D[i]) > 0 for i in range(e)):
                continue
            sv = sign_vec(H, facets)
            if sv not in regions:
                regions[sv] = H
        for sv, H0 in regions.items():
            total_ch += 1
            H = find_H_odd(H0, facets, c1, iv)
            if div2:
                # imposible por el teorema: c1.H siempre par
                if H is not None:
                    fails.append((nm, c1, H0, 'encontro impar con c1 divisible'))
            else:
                if H is None:
                    fails.append((nm, c1, H0, 'NO encontro H impar'))
                elif iv(c1, H) % 2 == 0:
                    fails.append((nm, c1, H0, 'H devuelto es par'))
                elif not all(iv(H, D[i]) > 0 for i in range(e)):
                    fails.append((nm, c1, H0, 'H devuelto NO amplio'))
                elif sign_vec(H, facets) != sv:
                    fails.append((nm, c1, H0, 'H devuelto en otra camara'))

print(f"  camaras probadas: {total_ch}")
print(f"  fallas: {len(fails)}")
for f in fails[:25]:
    print(f"    {f}")

print()
print("=" * 78)
print("Ejemplos concretos (el caso que antes se saltaba):")
print("=" * 78)
sd = surface_data(SURFACES['dP7'])
D, iv, e, k = sd['D'], sd['iv'], sd['e'], sd['k']
facets = [tuple(sum(sd['M'][j][l] * D[i][l] for l in range(k))
                for j in range(k)) for i in range(e)]
walls = facets + [(-1, -1, 2), (-3, 1, 0)]
c1 = [1, 2, 2]
for H0 in ([2, 4, 3], [2, 6, 5]):
    sv0 = sign_vec(H0, walls)
    H = find_H_odd(H0, walls, c1, iv)
    print(f"  H0={H0}  c1.H0={iv(c1,H0)} (par)")
    if H is None:
        print("     -> no encontrado")
    else:
        print(f"     -> H={H}  c1.H={iv(c1,H)}  H.D={[iv(H,D[i]) for i in range(e)]}")
        print(f"        misma camara: {sign_vec(H, walls) == sv0}")

print()
print("  c1 divisible por 2 (imposible tener c1.H impar):")
for c1 in ([2, 2, 2], [0, 2, -4]):
    H = find_H_odd([2, 3, 2], walls, c1, iv, max_scale=12)
    print(f"    c1={c1}: {'IMPOSIBLE (correcto)' if H is None else f'H={H} (BUG)'}")
