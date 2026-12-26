"""
exact_chambers.py -- un representante H de CADA cámara, exactamente.

El método viejo (chambers_general.sample_chambers) recorría una rejilla de H y
agrupaba por vector de signos: una cámara fina podía escaparse.  Aquí no hay
rejilla ni caja.

LAS CÁMARAS
-----------
El cono amplio es  {H : H.D_i > 0  para todo rayo i}.  Las paredes numéricas
son hiperplanos  {f.H = 0}, enumerados EXHAUSTIVAMENTE con la cota de Hodge
(numerical_walls_v2), y solo dependen del discriminante 4c2 - c1^2.  Una
cámara es una componente conexa del cono amplio menos las paredes, es decir un
cono abierto

    C_sigma = { H : H.D_i > 0,  sigma_j (f_j . H) > 0 }

para un vector de signos sigma en {+1,-1}^m.  Enumerar las cámaras = enumerar
los sigma para los que C_sigma no es vacío.

CÓMO SE DECIDE SI C_sigma ES VACÍO
----------------------------------
Un sistema homogéneo estricto {A x > 0} es factible si y solo si lo es
{A x >= 1} (basta escalar).  Eso es un LP de factibilidad, que aquí se
resuelve con un SIMPLEX FASE I en aritmética exacta (Fraction): sin errores de
redondeo, sin tolerancias.  Se enumeran los sigma incrementalmente y se poda en
cuanto un prefijo es infactible, así que no se recorren los 2^m.

DEL PUNTO RACIONAL AL H ENTERO
------------------------------
El LP da un x racional del interior.  Se escala al primitivo entero y se
verifica EXACTAMENTE que cumple todas las desigualdades estrictas.  Después se
busca, alrededor de él, un H entero de la misma cámara con c1.H IMPAR (que es
lo que hace falta para que no haya semiestables estrictos).  Si en esa cámara
c1.H es par para todo punto del retículo, se dice y se descarta.

    python exact_chambers.py --selftest
    python exact_chambers.py --rays "(1,0),(0,1),(-1,1),(0,-1)" --c1 1,1 --c2 2
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import argparse
import os
import sys
from fractions import Fraction
from itertools import product
from math import gcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))


# ------------------------------------------------------------ simplex exacto
def _solve_phase1(A, b):
    """¿Existe x (libre) con A x >= b?  Devuelve x racional o None.

    Se pasa a forma estándar con x = u - v (u,v >= 0), holguras s >= 0 y
    artificiales, y se minimiza la suma de artificiales con el simplex de
    Bland (anti-ciclado).  Todo en Fraction: exacto."""
    m = len(A)
    if m == 0:
        return []
    n = len(A[0])
    # columnas: u (n), v (n), s (m), a (m).  El tableau es T / d con T entero:
    # pivoteo de Edmonds-Bareiss, division exacta.  Mismos pivotes que con
    # Fraction, unas 15 veces mas rapido.
    ncols = 2 * n + 2 * m
    d = 1
    T = []
    for i in range(m):
        Ai = [Fraction(x) for x in A[i]] + [Fraction(b[i])]
        den = 1
        for x in Ai:
            den = den * x.denominator // gcd(den, x.denominator)
        Ai = [int(x * den) for x in Ai]             # misma desigualdad
        row = Ai[:n] + [-x for x in Ai[:n]] + [0] * (2 * m) + [Ai[n]]
        row[2 * n + i] = -1                         # holgura
        if row[-1] < 0:                             # mantener b >= 0
            row = [-x for x in row]
        row[2 * n + m + i] = 1                      # artificial
        T.append(row)
    basis = [2 * n + m + i for i in range(m)]
    # objetivo: minimizar suma de artificiales
    cost = [-sum(c) for c in zip(*T)]
    for i in range(m):
        cost[2 * n + m + i] = 0

    for _ in range(20000):
        piv = next((j for j in range(ncols) if cost[j] < 0), -1)   # Bland
        if piv < 0:
            break
        row = -1
        for i in range(m):
            t = T[i][piv]
            if t > 0:
                if row >= 0:
                    c = T[i][-1] * T[row][piv] - T[row][-1] * t
                if row < 0 or c < 0 or (c == 0 and basis[i] < basis[row]):
                    row = i
        if row < 0:
            return None                             # no acotado (no debería)
        R = T[row]
        P = R[piv]
        for i in range(m):
            if i != row:
                f = T[i][piv]
                T[i] = ([(x * P - f * y) // d for x, y in zip(T[i], R)] if f
                        else [x * P // d for x in T[i]])
        f = cost[piv]
        cost = [(x * P - f * y) // d for x, y in zip(cost, R)]
        d = P
        basis[row] = piv

    if cost[-1] != 0:                               # valor óptimo > 0
        return None
    sol = [Fraction(0)] * ncols
    for i, bi in enumerate(basis):
        sol[bi] = Fraction(T[i][-1], d)
    return [sol[j] - sol[n + j] for j in range(n)]


def strictly_feasible(rows):
    """Punto racional con <r, x> > 0 para toda r en `rows`, o None."""
    if not rows:
        return None
    return _solve_phase1(rows, [Fraction(1)] * len(rows))


# ------------------------------------------------------------ enteros
def _primitive(v):
    g = 0
    for x in v:
        g = gcd(g, abs(int(x)))
    return [int(x) // g for x in v] if g else [int(x) for x in v]


def _to_integer(x):
    den = 1
    for f in x:
        den = den * f.denominator // gcd(den, f.denominator)
    return _primitive([int(f * den) for f in x])


# ------------------------------------------------------------ cámaras
def exact_chambers(rays, c1, c2, want_odd=True, max_shift=3):
    """[(sigma, H)] con un H entero exacto por cámara no vacía."""
    from chambers_general import surface_data, numerical_walls

    sd = surface_data(rays)
    D, M, e, k, iv = sd["D"], sd["M"], sd["e"], sd["k"], sd["iv"]
    facets = [[sum(M[j][l] * D[i][l] for l in range(k)) for j in range(k)]
              for i in range(e)]
    walls = [list(f) for f in numerical_walls(sd, c1, c2)]

    out = []
    from effective_bound import feasible_point

    def rec(idx, signs, pt):
        # pt: punto estrictamente interior del prefijo.  El lado de la pared
        # siguiente en que esta pt es factible sin resolver nada; el otro se
        # decide con un simplex entero condensado (feasible_point).
        rows = list(facets) + [[s * x for x in walls[j]]
                               for j, s in enumerate(signs)]
        if idx == len(walls):
            x = strictly_feasible(rows)
            if x is None:                            # no puede pasar
                raise ArithmeticError("los dos simplex discrepan")
            H = _to_integer(x)
            if not all(iv(H, D[i]) > 0 for i in range(e)):
                return
            if not all(sum(s * a * b for a, b in zip(walls[j], H)) > 0
                       for j, s in enumerate(signs)):
                return
            if want_odd and iv(c1, H) % 2 == 0:
                H = _make_odd(H, rows, iv, c1, D, e, k, max_shift)
                if H is None:
                    out.append((tuple(signs), None))
                    return
            out.append((tuple(signs), H))
            return
        side = sum(a * b for a, b in zip(walls[idx], pt))
        for s in (1, -1):
            q = pt if side * s > 0 else feasible_point(
                rows + [[s * x for x in walls[idx]]])
            if q is not None:                        # si no, podar
                rec(idx + 1, signs + [s], q)

    pt0 = feasible_point(facets)
    if pt0 is not None:
        rec(0, [], pt0)
    return walls, out


def chambers_by_sign(rays, c1, c2):
    """(paredes, {vector de signos: H}) de TODAS las camaras, con c1.H impar.

    Mismo formato que chambers_general.sample_chambers (signos de las e
    facetas y luego de las paredes), sin rejilla: no se pierde ninguna."""
    walls, ch = exact_chambers(rays, c1, c2)
    e = len(rays)
    return ([tuple(w) for w in walls],
            {(1,) * e + tuple(s): H for s, H in ch if H is not None})


def _make_odd(H, rows, iv, c1, D, e, k, max_shift):
    """Busca en el entorno de H un punto de la MISMA cámara con c1.H impar."""
    def inside(P):
        return all(sum(a * b for a, b in zip(r, P)) > 0 for r in rows)

    for scale in (1, 2, 3, 5, 7):
        base = [scale * x for x in H]
        for shift in product(range(-max_shift, max_shift + 1), repeat=k):
            P = [b + s for b, s in zip(base, shift)]
            if any(x == 0 for x in P) and all(x == 0 for x in P):
                continue
            if iv(c1, P) % 2 and inside(P):
                return _primitive(P) if iv(c1, _primitive(P)) % 2 else P
    # Camara muy fina: H + u/N con c1.u impar y N par grande esta dentro.
    # Solo falla si c1.u es par para todo u, es decir si c1 esta en 2 Pic(X).
    u = next(([int(i == j) for i in range(k)] for j in range(k)
              if iv(c1, [int(i == j) for i in range(k)]) % 2), None)
    if u is None:
        return None
    N = 8
    while True:
        P = [N * x + y for x, y in zip(H, u)]
        if inside(P):
            return P
        N *= 2


# ------------------------------------------------------------ selftest
def selftest():
    cases = [
        ("F1  c1=[1,1] c2=2", [(1, 0), (0, 1), (-1, 1), (0, -1)], [1, 1], 2),
        ("dP6 c1=[1,0,0,1] c2=1",
         [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)], [1, 0, 0, 1], 1),
        ("dP7 c1=[0,1,0] c2=1",
         [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, 1, 0], 1),
        ("P2  c1=[1] c2=2", [(1, 0), (0, 1), (-1, -1)], [1], 2),
    ]
    from chambers_general import surface_data, numerical_walls, sample_chambers
    ok = True
    for name, rays, c1, c2 in cases:
        walls, ch = exact_chambers(rays, c1, c2)
        good = [(s, H) for s, H in ch if H is not None]
        sd = surface_data(rays)
        D, M, e, k = sd["D"], sd["M"], sd["e"], sd["k"]
        facets = [tuple(sum(M[j][l] * D[i][l] for l in range(k))
                        for j in range(k)) for i in range(e)]
        old = sample_chambers(sd, c1, numerical_walls(sd, c1, c2), facets)
        print(f"  {name:26s} paredes={len(walls):2d}  "
              f"cámaras exactas={len(ch):2d} (con c1.H impar: {len(good)})  "
              f"rejilla vieja={len(old):2d}")
        for s, H in ch:
            tag = f"H={H}" if H else "sin H con c1.H impar"
            print(f"       signos {s}: {tag}")
        if len(ch) < len(old):
            print("       MAL: la rejilla encontró más cámaras que el LP")
            ok = False
    print("\nSELFTEST:", "PASA" if ok else "FALLA")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--rays")
    ap.add_argument("--c1")
    ap.add_argument("--c2", type=int)
    argv = sys.argv[1:]
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--rays") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}"); i += 2
        else:
            fx.append(argv[i]); i += 1
    a = ap.parse_args(fx)
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    from presets import parse_rays
    rays = parse_rays(a.rays)
    c1 = [int(x) for x in a.c1.split(",")]
    walls, ch = exact_chambers(rays, c1, a.c2)
    print(f"paredes numéricas: {len(walls)}   cámaras: {len(ch)}")
    for s, H in ch:
        print(f"   signos {s}:  H = {H}")
