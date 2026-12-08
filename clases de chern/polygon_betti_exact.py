"""
polygon_betti_exact.py -- numeros de Betti EXACTOS y dependientes de los pesos
del espacio de poligonos

        F_w = (P^1)^n //_w PGL_2 ,      w en Z_{>0}^n generico,

sin usar la formula de Hausmann-Knutson y sin la cota de la camara de
Deligne-Mumford.  Cierra el unico hueco que le quedaba al ensamblaje BB: para
n >= 6, polygon_space.polygon_poincare devolvia el valor de la camara DM, que
fuera de ella es solo una COTA SUPERIOR.

EL METODO, en tres pasos.

1. TIPO TATE.  F_w es proyectiva lisa (w generico) con cohomologia solo par y
   de tipo Tate: la sobreyectividad de Kirwan
   H*_{PGL_2}((P^1)^n) ->> H*(F_w) fuerza h^{p,q} = 0 fuera de la diagonal.
   Por tanto el polinomio de Poincare esta determinado por el conteo de
   puntos sobre cuerpos finitos:

        # F_w(F_q)  =  sum_i  b_{2i} q^i .

2. EL CONTEO ES COMBINATORIO.  Una configuracion (p_1..p_n) en P^1(F_q)^n es
   w-estable si en CADA punto de P^1 el peso acumulado es < W/2, o sea si cada
   BLOQUE de la particion "que indices comparten posicion" es CORTO.  Y una
   configuracion estable tiene >= 3 posiciones distintas -- con 2 bloques uno
   pesaria >= W/2 y seria largo -- luego su estabilizador en PGL_2 fija >= 3
   puntos de P^1 y es TRIVIAL.  La accion es libre sobre los estables, asi que

        # F_w(F_q) * |PGL_2(F_q)|  =  # configuraciones estables,
        |PGL_2(F_q)| = q^3 - q,

   y agrupando por la particion inducida (las posiciones de los bloques son
   distintas dos a dos):

        # estables  =  sum_{pi: todo bloque corto}  (q+1)_{|pi|}

   con (x)_k = x(x-1)...(x-k+1).  Son Bell(n) particiones: 203 para n=6,
   4140 para n=8, 115975 para n=10.  Es la MISMA combinatoria de particiones
   estables que ya usa la enumeracion de Klyachko (su poda 2w(B) < W).

3. SE RESUELVE Y SE AUTO-VALIDA.  dim F_w = n-3, asi que hay n-2 incognitas
   b_0..b_{2(n-3)}.  Se cuenta para MAS valores de q que incognitas y se
   exige que el mismo polinomio sirva para todos: si el conteo no fuese
   polinomial en q (o el metodo estuviese mal) los sistemas no coincidirian.
   Controles adicionales, todos necesarios y ninguno impuesto:
     * (q^3 - q) divide al conteo para cada q
     * b_0 = b_{2(n-3)} = 1
     * palindromico
     * los b_{2i} son enteros >= 0

    python polygon_betti_exact.py --selftest
    python polygon_betti_exact.py --w 2,1,2,2,2,2
"""
import argparse
import sys
from fractions import Fraction
from itertools import combinations


def stable_partitions(w):
    """Particiones de {0..n-1} con TODO bloque corto (2 w(B) < W).

    Se generan por restricted growth strings y se poda en cuanto un bloque
    alcanza W/2, igual que fast_arith.stable_patterns.  Con todos los bloques
    cortos hay automaticamente >= 3 bloques (con 2, uno pesaria >= W/2).
    """
    n = len(w)
    W = sum(w)
    out = []
    rg = []
    blocks = []

    def rec(mx):
        if len(rg) == n:
            out.append(len(blocks))
            return
        wi = w[len(rg)]
        for v in range(mx + 1):
            new = v == len(blocks)
            if new:
                blocks.append(0)
            blocks[v] += wi
            if 2 * blocks[v] < W:
                rg.append(v)
                rec(max(mx, v + 1))
                rg.pop()
            blocks[v] -= wi
            if new:
                blocks.pop()

    rec(0)
    return out                      # solo hace falta el NUMERO de bloques


def count_stable(nblocks_list, q):
    """sum_pi (q+1)_{|pi|} sobre las particiones estables."""
    fall = {}

    def falling(k):
        if k not in fall:
            v = 1
            for i in range(k):
                v *= (q + 1 - i)
            fall[k] = v
        return fall[k]

    return sum(falling(k) for k in nblocks_list)


def on_wall(w):
    """Subconjuntos con 2 w(S) = W exactamente: los pesos no son genericos."""
    W = sum(w)
    n = len(w)
    bad = []
    for k in range(1, n):
        for S in combinations(range(n), k):
            if 2 * sum(w[i] for i in S) == W:
                bad.append(S)
    return bad


def solve_poly(pts, deg):
    """Interpolacion exacta: coeficientes b_0..b_deg con sum b_i q^i = N(q)."""
    import itertools
    qs = [q for q, _ in pts][:deg + 1]
    Ns = [N for _, N in pts][:deg + 1]
    # eliminacion de Gauss sobre Q en la matriz de Vandermonde
    A = [[Fraction(q) ** i for i in range(deg + 1)] + [Fraction(Ns[r])]
         for r, q in enumerate(qs)]
    m = deg + 1
    for c in range(m):
        p = next((r for r in range(c, m) if A[r][c] != 0), None)
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(m):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][m] for i in range(m)]


PRIME_POWERS = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31]


def polygon_betti(w, nq_extra=3, verbose=False):
    """([b_0, b_2, ...], info).  Lanza ValueError si algun control falla."""
    w = [int(x) for x in w]
    n = len(w)
    if n <= 3:
        return [1], "punto (n <= 3)"
    wall = on_wall(w)
    if wall:
        raise ValueError("pesos NO genericos: 2w(S) = W para %s" % (wall[:4],))
    nb = stable_partitions(w)
    if not nb:
        raise ValueError("ninguna particion estable: F_w vacio")
    deg = n - 3
    need = deg + 1 + nq_extra
    pts, divis = [], []
    for q in PRIME_POWERS[:need]:
        tot = count_stable(nb, q)
        order = q ** 3 - q
        if tot % order:
            raise ValueError("q=%d: el conteo %d NO es divisible por "
                             "|PGL_2(F_q)| = %d" % (q, tot, order))
        divis.append(q)
        pts.append((q, tot // order))
    b = solve_poly(pts, deg)
    if b is None:
        raise ValueError("el sistema de Vandermonde es singular")
    for x in b:
        if x.denominator != 1 or x < 0:
            raise ValueError("Betti no entero o negativo: %s" % (b,))
    b = [int(x) for x in b]
    # el polinomio obtenido de los primeros deg+1 debe servir para TODOS
    for q, N in pts:
        if sum(b[i] * q ** i for i in range(deg + 1)) != N:
            raise ValueError("no es polinomial en q: falla en q=%d "
                             "(predice %d, cuenta %d)"
                             % (q, sum(b[i] * q ** i
                                       for i in range(deg + 1)), N))
    if b[0] != 1 or b[-1] != 1:
        raise ValueError("b_0 = %d, b_top = %d (deberian ser 1)"
                         % (b[0], b[-1]))
    if any(b[i] != b[deg - i] for i in range(deg + 1)):
        raise ValueError("no palindromico: %s" % b)
    info = ("exacto por conteo de puntos; %d particiones estables, "
            "%d valores de q (%s)" % (len(nb), len(pts),
                                      ",".join(map(str, divis))))
    return b, info


def fmt(b):
    return " + ".join(("%dt^%d" % (c, 2 * i) if i else str(c))
                      for i, c in enumerate(b) if c) or "0"


# ------------------------------------------------------------------ pruebas
def selftest():
    ok = True

    def chk(label, w, expect):
        nonlocal ok
        try:
            b, info = polygon_betti(w)
        except ValueError as e:
            print("  %-46s ERROR: %s" % (label, e))
            ok = False
            return
        good = (b == expect)
        ok &= good
        print("  %-46s %-26s %s%s" % (label, fmt(b), "OK" if good else "MAL",
                                      "" if good else "  esperado %s"
                                      % fmt(expect)))

    print("n = 4:  P^1  si NINGUN peso domina (2w_i < W para todo i)")
    for w in ([1, 1, 1, 2], [1, 2, 3, 5], [2, 3, 4, 6], [1, 2, 2, 2]):
        chk("w=%s" % w, w, [1, 1])

    print("")
    print("n = 4 degenerados: deben RECHAZARSE, no dar P^1")
    for w, why in (([3, 4, 5, 6], "no generico: 3+6 = 4+5"),
                   ([5, 1, 1, 2], "vacio: 5 > 1+1+2, no hay cuadrilatero"),
                   ([1, 1, 1, 1], "no generico: W par, pares medianos")):
        try:
            b, _i = polygon_betti(w)
            print("  w=%-14s %-34s NO lo rechazo: %s" % (w, why, fmt(b)))
            ok = False
        except ValueError:
            print("  w=%-14s %-34s rechazado OK" % (w, why))

    print("")
    print("n = 5:  1 + (5-L)t^2 + t^4,  L = #pares largos  (formula exacta")
    print("        ya implementada en polygon_space, independiente de esta)")
    from polygon_space import _pairs_long
    for w in ([1, 1, 1, 1, 1], [1, 1, 1, 1, 3], [1, 1, 1, 2, 4],
              [1, 1, 2, 3, 6], [1, 1, 1, 3, 3], [2, 3, 4, 5, 7],
              [1, 2, 2, 3, 3], [1, 1, 4, 4, 4]):
        try:
            L = _pairs_long(w)
        except Exception:                                 # noqa: BLE001
            continue
        chk("w=%-18s L=%d" % (w, L), w, [1, max(5 - L, 1), 1])

    print("")
    print("n = 6:  F_w NO es Mbar_0,6 (Mbar es una explosion de el: coinciden")
    print("        solo hasta n = 5).  La cota DM debe quedar por ENCIMA.")
    from poincare_m0n import poincare_M0
    dm6 = poincare_M0(6)
    print("        cota DM, P_t(Mbar_0,6) = %s" % fmt(dm6))
    for w in ([2, 1, 2, 2, 2, 2], [1, 1, 1, 1, 1, 2], [3, 3, 3, 3, 3, 4],
              [1, 1, 1, 1, 1, 4], [1, 1, 1, 1, 4, 5], [1, 1, 2, 2, 5, 6]):
        try:
            b, _i = polygon_betti(w)
        except ValueError as e:
            print("  w=%-20s ERROR: %s" % (w, e))
            ok = False
            continue
        L = sum(1 for S in combinations(range(6), 2)
                if 2 * sum(w[i] for i in S) > sum(w))
        menor = all(x <= y for x, y in zip(b, dm6))
        ok &= menor
        print("  w=%-20s pares largos=%-2d %-26s %s"
              % (w, L, fmt(b),
                 "<= DM, como debe" if menor else "EXCEDE la cota DM (!)"))

    print("")
    print("n = 4..8:  contra la FORMULA PUBLICADA (Farber-Schutz), que es un")
    print("        algoritmo totalmente independiente: combinatoria de")
    print("        subconjuntos cortos, sin conteo de puntos ni F_q.")
    from polygon_betti_hk import polygon_betti_hk
    na = nd = 0
    for w in ([1, 1, 1, 2], [1, 2, 3, 5], [1, 1, 1, 1, 1],
              [1, 1, 1, 3, 3], [2, 3, 4, 5, 7], [2, 1, 2, 2, 2, 2],
              [1, 1, 1, 1, 1, 4], [1, 1, 2, 2, 5, 6],
              [1, 1, 1, 1, 1, 1, 3], [2, 2, 3, 3, 4, 4, 5],
              [1, 1, 1, 1, 1, 1, 1, 2], [3, 1, 4, 1, 5, 9, 2, 6]):
        try:
            b1, _i = polygon_betti(w)
            b2, _j = polygon_betti_hk(w)
        except ValueError as e:
            print("  w=%-26s ERROR: %s" % (w, e))
            nd += 1
            ok = False
            continue
        if b1 == b2:
            na += 1
            print("  w=%-26s %-26s = formula publicada" % (w, fmt(b1)))
        else:
            nd += 1
            ok = False
            print("  w=%-26s %-26s DISCREPA de %s" % (w, fmt(b1), fmt(b2)))
    print("        -> %d coinciden, %d discrepan" % (na, nd))
    print("")
    print("SELFTEST: %s" % ("TODO OK" if ok else "HAY FALLOS"))
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--w", help="pesos separados por comas")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass
    if a.selftest or not a.w:
        return selftest()
    w = [int(x) for x in a.w.split(",")]
    b, info = polygon_betti(w)
    print("w = %s   n = %d   dim F = %d" % (w, len(w), len(w) - 3))
    print("P_t(F_w) = %s" % fmt(b))
    print("  %s" % info)
    return 0


if __name__ == "__main__":
    sys.exit(main())
