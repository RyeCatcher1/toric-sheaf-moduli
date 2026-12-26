"""
effective_bound.py -- cota DEMOSTRADA para los Delta_i de la enumeracion de
haces toricos de rango 2 mu_H-estables, y la linea de estado que dice por que
se detuvo una busqueda.

QUE SE DEMUESTRA (documentos/effective_bound.tex).  Sea E un fibrado torico de
rango 2, mu_H-estable, con 4c_2 - c_1^2 <= D, y P la particion de los rayos
activos (Delta_i > 0) segun su recta.  Entonces el vector Delta cumple

    |(Gamma_P Delta)_i| <= B_i = ( D - D_i^2 + (H.D_i - 1)^2 / H^2 ) / 2 ,
    2 W_g <= W - 1    para cada bloque g de P,

y ese poliedro es ACOTADO.  Luego  Delta_i <= N(X, H, D), con N el maximo de
finitos programas lineales.  Una enumeracion con max_delta >= N esta completa;
si ademas no encuentra nada, M_H(2, c_1, c_2) es vacio.

Dos mejoras validas que se usan aqui (el lado izquierdo es entero):
  * B_i se redondea hacia abajo a un entero;
  * (Gamma_P Delta)_i es el salto a - b de E|_{D_i} = O(a) + O(b), y
    a + b = c_1.D_i, asi que tiene la paridad de c_1.D_i.

ARITMETICA.  Todo es exacto: los programas lineales se resuelven con un
simplex sobre enteros (regla de Bland, pivoteo sin fracciones).  No hay coma
flotante, asi que "DEMOSTRADO" no depende de ninguna tolerancia.

    python effective_bound.py --rays "(1,0),(0,1),(-1,0),(-1,-1),(0,-1)" \
        --H 2,4,3 --c1 1,0,1 --c2 1
    python effective_bound.py --selftest

H y c_1 van en la base de Picard {D3, ..., De}, como en el resto del proyecto.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import sys
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd

MODES = ("bound", "converge", "fixed")
MODE_HELP = ("bound: llega hasta la cota demostrada N (resultado completo); "
             "converge: sube max_delta hasta que el resultado se estabiliza "
             "(heuristico); fixed: un solo max_delta, el que se pase")

# El numero de particiones crece como los numeros de Bell: la cota tarda ~0,3 s
# con 7 rayos, ~2 s con 8, ~10 s con 9 y minutos con 10.  Por encima de esto
# solo se calcula si se pide mode="bound".
MAX_RAYS = 9


# ------------------------------------------------------------- la superficie
def intersection_matrix(rays):
    """Matriz (D_i . D_j) de una superficie torica lisa y completa."""
    n = len(rays)
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        a, b, v = rays[i - 1], rays[(i + 1) % n], rays[i]
        s = (a[0] + b[0], a[1] + b[1])
        k = s[0] // v[0] if v[0] else s[1] // v[1]
        if (k * v[0], k * v[1]) != s:
            raise ValueError("el abanico no es liso, completo y ordenado")
        M[i][i] = -k
        M[i][(i + 1) % n] = M[(i + 1) % n][i] = 1
    return M


def _partitions(S):
    """Particiones del conjunto S (lista de listas)."""
    if not S:
        yield []
        return
    for p in _partitions(S[1:]):
        yield [[S[0]]] + p
        for j in range(len(p)):
            yield p[:j] + [[S[0]] + p[j]] + p[j + 1:]


def gamma_rows(M, block, n):
    """Filas de Gamma_P.  `block` manda cada rayo activo a su bloque."""
    out = []
    for i in range(n):
        r = [0] * n
        l, m = (i - 1) % n, (i + 1) % n
        if i in block:                                  # xi_g . D_i
            r[i] = -M[i][i]
            for j in (l, m):
                if j in block:
                    r[j] += -1 if block[j] == block[i] else 1
        else:                                           # rayo inactivo
            if l in block:
                r[l] = 1
            if m in block:
                r[m] = 1 if (l not in block or block[l] == block[m]) else -1
        out.append(r)
    return out


# ------------------------------------------------- simplex exacto (enteros)
def _pivot(T, d, r, s):
    """Pivote (r, s) en el tableau condensado T/d.  Devuelve (T, d) nuevos.

    La division por d es exacta (identidad de Edmonds-Bareiss)."""
    P, R = T[r][s], T[r]
    sg = 1 if P > 0 else -1
    out = []
    for i, row in enumerate(T):
        if i == r:
            nr = list(row)
            nr[s] = d
        else:
            q = row[s]
            nr = [(x * P - q * y) // d for x, y in zip(row, R)]
            nr[s] = -q
        out.append(nr if sg > 0 else [-x for x in nr])
    return out, abs(P)


def _optimize(T, d, m, obj, basis, nonb):
    """Maximiza la fila objetivo `obj` desde un tableau factible.  False si no
    esta acotado.  Regla de Bland: termina siempre."""
    while True:
        cand = [j for j in range(len(nonb)) if T[obj][j] < 0]
        if not cand:
            return T, d, True
        s = min(cand, key=lambda j: nonb[j])
        best = None
        for i in range(m):
            if T[i][s] > 0:
                q = (Fraction(T[i][-1], T[i][s]), basis[i])
                if best is None or q < best[0]:
                    best = (q, i)
        if best is None:
            return T, d, False
        r = best[1]
        T, d = _pivot(T, d, r, s)
        basis[r], nonb[s] = nonb[s], basis[r]


def box_maxima(A, b):
    """max x_j para cada j sobre {A x <= b, x >= 0} (datos enteros), exacto.

    None si el poliedro es vacio; lanza ArithmeticError si no es acotado."""
    m, n = len(A), len(A[0])
    AUX = -1                                            # variable de fase I
    objs = [[-1 if k == j else 0 for k in range(n)] + [0, 0] for j in range(n)]
    T = ([list(A[i]) + [-1, b[i]] for i in range(m)] + objs
         + [[0] * n + [1, 0]])                          # fase I: max -x_aux
    basis, nonb = [n + i for i in range(m)], list(range(n)) + [AUX]
    d, last = 1, m + n
    worst = min(range(m), key=lambda i: b[i])
    if b[worst] < 0:
        T, d = _pivot(T, d, worst, n)
        basis[worst], nonb[n] = nonb[n], basis[worst]
        T, d, _ = _optimize(T, d, m, last, basis, nonb)
        if T[last][-1] < 0:
            return None
        if AUX in basis:                                # degenerado: sacarla
            r = basis.index(AUX)
            s = next(j for j in range(n + 1) if T[r][j] != 0)
            T, d = _pivot(T, d, r, s)
            basis[r], nonb[s] = nonb[s], basis[r]
    k = nonb.index(AUX)
    T = [row[:k] + row[k + 1:] for row in T[:last]]
    nonb.pop(k)
    out = []
    for j in range(n):
        T, d, ok = _optimize(T, d, m, m + j, basis, nonb)
        if not ok:
            raise ArithmeticError("poliedro no acotado: contradice el teorema")
        out.append(Fraction(T[m + j][-1], d))
    return out


# --------------------------------------------------------------------- cota
@lru_cache(maxsize=None)
def _ray_bounds(rays, H, disc, parity):
    """(N_1, ..., N_e) con Delta_i <= N_i.  H: un coeficiente por rayo."""
    n = len(rays)
    if disc < 0:
        return (0,) * n                 # Bogomolov: no hay haces estables
    M = intersection_matrix(rays)
    g = 0
    for x in H:
        g = gcd(g, x)
    h = [sum(H[j] // g * M[i][j] for j in range(n)) for i in range(n)]
    if min(h) <= 0:
        raise ValueError(f"H no es amplio: H.D_i = {h}")
    H2 = sum(H[i] // g * h[i] for i in range(n))
    B = []
    for i in range(n):
        q = (Fraction(disc - M[i][i], 2) + Fraction((h[i] - 1) ** 2, 2 * H2))
        q = q.numerator // q.denominator
        if parity is not None and (q - parity[i]) % 2:
            q -= 1
        B.append(q)
    best = [0] * n
    if min(B) < 0:
        return tuple(best)              # algun salto no puede existir
    for size in range(3, n + 1):
        for S in combinations(range(n), size):
            hS = [h[i] for i in S]
            for P in _partitions(list(S)):
                if len(P) < 3:
                    continue
                block = {i: k for k, b in enumerate(P) for i in b}
                A, rhs = [], []
                for i, r in enumerate(gamma_rows(M, block, n)):
                    rs = [r[j] for j in S]
                    A += [rs, [-x for x in rs]]
                    rhs += [B[i], B[i]]
                for k in range(len(P)):
                    A.append([(2 * hi if block[i] == k else 0) - hi
                              for i, hi in zip(S, hS)])
                    rhs.append(-1)
                # Delta_i >= 1 en S:  Delta = 1 + x,  x >= 0
                rhs = [c - sum(row) for row, c in zip(A, rhs)]
                mx = box_maxima(A, rhs)
                if mx is None:
                    continue
                for i, v in zip(S, mx):
                    best[i] = max(best[i], 1 + v.numerator // v.denominator)
    return tuple(best)


def ray_bounds(rays, H, c1, c2):
    """Cotas (N_1, ..., N_e) para el problema (rays, H, c1, c2).

    H y c1 en la base de Picard {D3, ..., De}.  Valen para todos los E^{**}
    de los puntos fijos de M_H(2, c1, c2): mismo c1 y discriminante <= D."""
    rays = tuple((int(x), int(y)) for x, y in rays)
    n = len(rays)
    if len(H) != n - 2 or len(c1) != n - 2:
        raise ValueError(f"H y c1 deben tener {n - 2} coordenadas")
    M = intersection_matrix(rays)
    full = [0, 0] + [int(x) for x in c1]
    c1D = [sum(full[j] * M[i][j] for j in range(n)) for i in range(n)]
    disc = 4 * int(c2) - sum(full[i] * c1D[i] for i in range(n))
    return _ray_bounds(rays, (0, 0) + tuple(int(x) for x in H), disc,
                       tuple(x % 2 for x in c1D))


def theoretical_bound(rays, H, c1, c2):
    """N = max_i N_i: con max_delta >= N la enumeracion esta completa."""
    return max(ray_bounds(rays, H, c1, c2))


def search_size(rays, max_delta):
    """Numero aproximado de vectores Delta que recorre una busqueda."""
    e = len(rays)
    return (max_delta + 1) ** e // 2 ** (e - 2)


# --------------------------------------------------------- linea de estado
def stop_info(rays, H, c1, c2, max_delta, mode="fixed", converged=None,
              empty=False):
    """Por que se detuvo la busqueda.  `proven` es True si y solo si
    la caja recorrida contiene a la de la cota, sea cual sea el modo.
    max_delta: un entero, o un tope por rayo (lo que usa el modo bound)."""
    if len(rays) > MAX_RAYS and mode != "bound":        # no colgar la salida
        md = max_delta if isinstance(max_delta, int) else max(max_delta)
        return dict(mode=mode, proven=False, max_delta=md, bound=None,
                    reason="converged" if converged else "not_converged"
                    if converged is False else "fixed", empty=bool(empty))
    Ns = ray_bounds(rays, H, c1, c2)
    N = max(Ns)
    box = ((max_delta,) * len(Ns) if isinstance(max_delta, int)
           else tuple(max_delta))
    max_delta = max(box)
    if converged and max_delta + 1 == N:
        # saturar en N - 1 exige haber recorrido N y no encontrar nada nuevo
        box, max_delta = (N,) * len(Ns), N
    proven = all(m >= n for m, n in zip(box, Ns))
    reason = ("bound" if proven else "converged" if converged
              else "not_converged" if converged is False else "fixed")
    return dict(mode=mode, reason=reason, proven=proven, max_delta=max_delta,
                bound=N, empty=bool(empty))


_TXT = {
    "es": {
        "bound": "COMPLETO (demostrado): max_delta = {md} alcanza la cota "
                 "teórica {N}",
        "converged": "CONVERGIÓ (heurístico): mismo resultado con max_delta = "
                     "{md} y {md1}, sin alcanzar la cota teórica {N}",
        "not_converged": "NO CONVERGIÓ hasta max_delta = {md} (cota teórica "
                         "{N}): resultado posiblemente TRUNCADO",
        "fixed": "SIN COMPROBAR: max_delta = {md} fijo, sin alcanzar la cota "
                 "teórica {N}",
        "e1": "; M es VACÍO, demostrado", "e0": "; el vacío NO está demostrado",
    },
    "en": {
        "bound": "COMPLETE (proven): max_delta = {md} reaches the theoretical "
                 "bound {N}",
        "converged": "CONVERGED (heuristic): same result at max_delta = {md} "
                     "and {md1}, short of the theoretical bound {N}",
        "not_converged": "NOT CONVERGED up to max_delta = {md} (theoretical "
                         "bound {N}): result possibly TRUNCATED",
        "fixed": "NOT CHECKED: fixed max_delta = {md}, short of the "
                 "theoretical bound {N}",
        "e1": "; M is EMPTY, proven", "e0": "; emptiness is NOT proven",
    },
}


def stop_line(stop, lang="es"):
    """La linea que acompaña a cada resultado impreso."""
    t = _TXT[lang]
    N = (f"N = {stop['bound']}" if stop["bound"] is not None else
         "(no calculada: demasiados rayos)" if lang == "es" else
         "(not computed: too many rays)")
    s = t[stop["reason"]].format(md=stop["max_delta"], N=N,
                                 md1=stop["max_delta"] + 1)
    if stop["empty"]:
        s += t["e1"] if stop["proven"] else t["e0"]
    return ("[búsqueda] " if lang == "es" else "[search] ") + s


def stop_tag(stop):
    """Version corta, para tablas y barridos con una linea por caso."""
    N, md = stop["bound"], stop["max_delta"]
    return {"bound": f"[demostrado, N={N}]",
            "converged": f"[convergió en {md}, N={N}]",
            "not_converged": f"[NO convergió, md={md}, N={N}]",
            "fixed": f"[sin comprobar, md={md}, N={N}]"}[stop["reason"]]


def add_mode_args(ap):
    """--mode / --max-delta / --md-max, iguales en todas las herramientas."""
    ap.add_argument("--mode", choices=MODES, default=None,
                    help=MODE_HELP + ".  Por defecto: bound, salvo que se "
                         "pase --max-delta")
    ap.add_argument("--max-delta", "--max_delta", dest="max_delta", type=int,
                    default=None,
                    help="converge: valor inicial (4); fixed: el valor usado; "
                         "bound: se ignora")
    ap.add_argument("--md-max", "--md_max", dest="md_max", type=int, default=14,
                    help="converge: tope de max_delta")


def resolve_mode(a, legacy="fixed", start=4):
    """(mode, max_delta) a partir de los argumentos de add_mode_args.

    Sin --mode: la cota demostrada; pero si se pasa --max-delta a secas, se
    conserva lo que esa opcion hacia antes en cada herramienta (`legacy`)"""
    mode = a.mode or (legacy if a.max_delta is not None else "bound")
    return mode, (start if a.max_delta is None else a.max_delta)


# ----------------------------------------------------------------- selftest
def selftest():
    """Contra fuerza bruta: ningun fibrado estable enumerado muy por encima
    de N se sale de la caja (N_1, ..., N_e)."""
    import contextlib
    import io
    from betti_general import build_fan_from_rays, search_stable
    P2 = [(1, 0), (0, 1), (-1, -1)]
    F1 = [(1, 0), (0, 1), (-1, 1), (0, -1)]
    F2 = [(1, 0), (0, 1), (-1, 2), (0, -1)]
    dP7 = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
    BF2 = [(1, 0), (0, 1), (-1, 2), (0, -1), (1, -1)]
    dP6 = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    cases = [(P2, [1], [1], 1, 8), (P2, [1], [1], 3, 14), (F1, [1, 2], [0, 1], 2, 12),
             (F2, [1, 3], [1, 0], 2, 14), (dP7, [2, 4, 3], [1, 0, 1], 1, 11),
             (dP7, [2, 3, 2], [0, 1, 0], 2, 11), (BF2, [1, 2, 1], [0, 0, 1], 2, 12),
             (dP6, [1, 2, 2, 1], [0, 1, 0, 0], 1, 7)]
    bad = 0
    for rays, H, c1, c2, md in cases:
        N = ray_bounds(rays, H, c1, c2)
        fan, D, Q = build_fan_from_rays(rays)
        lo = -(-sum(a * b * Q[i][j] for i, a in enumerate(c1)
                    for j, b in enumerate(c1)) // 4)
        with contextlib.redirect_stdout(io.StringIO()):
            vbs = search_stable(fan, D, Q, c1, H, md,
                                c2_keep=set(range(min(lo, c2), c2 + 1)))
        seen = [max((v["deltas"][i] for v in vbs), default=0)
                for i in range(len(rays))]
        ok = all(s <= n for s, n in zip(seen, N)) and md > max(N)
        bad += not ok
        print(f"  {len(rays)} rayos H={H} c1={c1} c2={c2}: cota {N}, máximo "
              f"encontrado {tuple(seen)} con max_delta={md} "
              f"({len(vbs)} fibrados)  {'ok' if ok else 'FALLA'}")
    print("SELFTEST:", "PASA" if not bad else "FALLA")
    return not bad


if __name__ == "__main__":
    import argparse
    import re
    ap = argparse.ArgumentParser(description="cota demostrada para max_delta")
    ap.add_argument("--rays")
    ap.add_argument("--H")
    ap.add_argument("--c1")
    ap.add_argument("--c2", type=int)
    ap.add_argument("--selftest", action="store_true")
    argv, fx, i = sys.argv[1:], [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--H", "--rays") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}")
            i += 2
        else:
            fx.append(argv[i])
            i += 1
    a = ap.parse_args(fx)
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    if not (a.rays and a.H and a.c1 and a.c2 is not None):
        ap.error("faltan --rays, --H, --c1 y --c2 (o usa --selftest)")
    R = [(int(x), int(y)) for x, y in
         re.findall(r"\((-?\d+),\s*(-?\d+)\)", a.rays)]
    Ns = ray_bounds(R, [int(x) for x in a.H.split(",")],
                    [int(x) for x in a.c1.split(",")], a.c2)
    print(f"cota por rayo: {Ns}\nN = {max(Ns)}   (una enumeración con "
          f"max_delta >= {max(Ns)} está completa; ~{search_size(R, max(Ns)):,} "
          "vectores Delta)")
