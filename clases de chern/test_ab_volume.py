"""
test_ab_volume.py -- (-K)^3 por Atiyah-Bott (gkm_kx.km_top_via_localization)
contra valores CONOCIDOS, con pesos construidos sin pasar por el codigo de
moduli:

  * 3-folds toricos lisos desde su abanico: en el punto fijo del cono
    sigma = <v1, v2, v3> los pesos tangentes son la base dual de (v1, v2, v3).
    Se restringen a un subtoro de RANGO 2 con una proyeccion entera aleatoria
    Z^3 -> Z^2 (como en los moduli; muchas veces da pesos DEPENDIENTES).
  * la cuadrica Q en P^4 (indice 3, no torica con este toro) y la variedad
    de banderas W = SL_3/B (no torica), con su toro maximal de rango 2.

Tambien int c_1 c_2 = 24 (variedades racionales: chi(O) = 1).

    python -m pytest test_ab_volume.py -q
"""
import os
import random
import sys
from fractions import Fraction
from itertools import permutations

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "calculo_numeros_de_betti"))

import gkm_kx                                                  # noqa: E402

XIS = [gkm_kx.default_general_weight(2), gkm_kx.alt_general_weight(2),
       (17, -29), (101, 37)]


# --------------------------------------------------------------- toricos
def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def dual_basis3(v1, v2, v3):
    """m_i con <m_i, v_j> = delta_ij (cono liso: det = +-1)."""
    d = det3(v1, v2, v3)
    assert d in (1, -1), "cono no liso"

    def cross(a, b):
        return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0])
    return [tuple(x * d for x in cross(v2, v3)),
            tuple(x * d for x in cross(v3, v1)),
            tuple(x * d for x in cross(v1, v2))]


def toric_weights(cones, rays):
    return [dual_basis3(*(rays[i] for i in c)) for c in cones]


def project(pts, P):
    return [[(P[0][0] * w[0] + P[0][1] * w[1] + P[0][2] * w[2],
              P[1][0] * w[0] + P[1][1] * w[1] + P[1][2] * w[2]) for w in p]
            for p in pts]


# abanicos: (nombre, rayos, conos maximales, (-K)^3 conocido)
E1, E2, E3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
N1, N2, N3 = (-1, 0, 0), (0, -1, 0), (0, 0, -1)
M111 = (-1, -1, -1)
TORIC = [
    ("P3", [E1, E2, E3, M111],
     [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)], 64),
    ("P1xP1xP1", [E1, N1, E2, N2, E3, N3],
     [(a, b, c) for a in (0, 1) for b in (2, 3) for c in (4, 5)], 48),
    ("P1xP2", [E1, N1, E2, E3, (0, -1, -1)],
     [(a, b, c) for a in (0, 1) for b, c in ((2, 3), (2, 4), (3, 4))], 54),
    # Bl de P^3 en el punto del cono <e1,e2,e3>: rayo nuevo e1+e2+e3
    ("Bl_pt P3", [E1, E2, E3, M111, (1, 1, 1)],
     [(0, 1, 4), (1, 2, 4), (0, 2, 4), (0, 1, 3), (0, 2, 3), (1, 2, 3)], 56),
    # Bl de P^3 en dos puntos (conos <e1,e2,e3> y <e1,e2,-111>)
    ("Bl_2pts P3", [E1, E2, E3, M111, (1, 1, 1), (0, 0, -1)],
     [(0, 1, 4), (1, 2, 4), (0, 2, 4), (0, 1, 5), (0, 3, 5), (1, 3, 5),
      (0, 2, 3), (1, 2, 3)], 48),
    # Bl de P^3 en la recta del cono <e1,e2>: rayo nuevo e1+e2
    ("Bl_line P3", [E1, E2, E3, M111, (1, 1, 0)],
     [(0, 4, 2), (4, 1, 2), (0, 4, 3), (4, 1, 3), (0, 2, 3), (1, 2, 3)], 54),
    # P(O + O(2)) sobre P^2 (2-36): rayos e1, e2, -e1-e2+2e3?, +-e3
    ("P(O+O(2))/P2", [E1, E2, (-1, -1, 2), E3, N3],
     [(a, b, c) for a, b in ((0, 1), (1, 2), (0, 2)) for c in (3, 4)], 62),
    ("F1xP1", [E1, E2, (-1, 1, 0), N2, E3, N3],
     [(a, b, c) for a, b in ((0, 1), (1, 2), (2, 3), (3, 0)) for c in (4, 5)], 48),
]


def vol(pts):
    fps = [gkm_kx.FixedPoint(f"p{i}", w) for i, w in enumerate(pts)]
    v, vals = gkm_kx.km_top_via_localization(fps, 3, XIS)
    return v, vals


def c1c2(pts, xi):
    tot = Fraction(0)
    for w in pts:
        x = [a * xi[0] + b * xi[1] for a, b in w]
        s1 = sum(x)
        s2 = sum(x[i] * x[j] for i in range(3) for j in range(i + 1, 3))
        tot += Fraction(s1 * s2, x[0] * x[1] * x[2])
    return tot


@pytest.mark.parametrize("name,rays,cones,expected", TORIC)
def test_toricos_proyectados_a_rango_2(name, rays, cones, expected):
    pts3 = toric_weights(cones, rays)
    rng = random.Random(name)
    n_dep = 0
    for trial in range(60):
        P = [[rng.randint(-3, 3) for _ in range(3)] for _ in range(2)]
        pts = project(pts3, P)
        if any(w == (0, 0) for p in pts for w in p):
            continue                       # punto fijo no aislado: no aplica
        if any(sum(w[0] * xi[0] + w[1] * xi[1] == 0 for p in pts for w in p)
               for xi in XIS):
            continue                       # xi no generico para esos pesos
        fps = [gkm_kx.FixedPoint("p", w) for w in pts]
        n_dep += not gkm_kx.check_pairwise_independent(fps)[0]
        v, vals = vol(pts)
        assert v == expected, (name, P, vals)
        for xi in XIS:
            assert c1c2(pts, xi) == 24, (name, P, xi)
    assert n_dep > 0, "ninguna proyeccion dio pesos dependientes"


# --------------------------------------------------------------- no toricos
def test_cuadrica_Q():
    # Q: x0 x4 + x1 x3 + x2^2 = 0 en P^4; toro (a, b): caracteres de x_i
    chi = [(1, 0), (0, 1), (0, 0), (0, -1), (-1, 0)]
    pts = []
    for i in (0, 1, 3, 4):                 # e_2 no esta en Q
        partner = 4 - i                    # termino lineal de la ecuacion en e_i
        pts.append([(chi[j][0] - chi[i][0], chi[j][1] - chi[i][1])
                    for j in range(5) if j not in (i, partner)])
    v, vals = vol(pts)
    assert v == 54, vals
    assert all(c1c2(pts, xi) == 24 for xi in XIS)


def test_banderas_W():
    # W = SL3/B, toro maximal; caracteres e_i en Z^3/(1,1,1) ~ Z^2
    e = [(1, 0), (0, 1), (0, 0)]
    pts = []
    for w in permutations(range(3)):
        wts = []
        for i in range(3):
            for j in range(i + 1, 3):
                a, b = e[w[j]], e[w[i]]    # -w(e_i - e_j)
                wts.append((a[0] - b[0], a[1] - b[1]))
        pts.append(wts)
    v, vals = vol(pts)
    assert v == 48, vals
    assert all(c1c2(pts, xi) == 24 for xi in XIS)
