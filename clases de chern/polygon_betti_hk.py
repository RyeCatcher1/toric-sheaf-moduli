"""
polygon_betti_hk.py -- numeros de Betti del espacio de poligonos por la
FORMULA PUBLICADA (Farber-Schutz / Hausmann-Knutson), implementada aqui como
SEGUNDO ALGORITMO INDEPENDIENTE para contrastar con el conteo de puntos de
polygon_betti_exact.py.

NO EXISTE LIBRERIA.  Se busco: no hay paquete de Sage ni repositorio publicado
que calcule estos numeros.  Lo que si existe es la formula cerrada.  La
version implementada aqui es la que recoge Dombry-Mazza, "Some remarks on
Betti numbers of random polygon spaces", seccion 1.2, ecuaciones (5) y (6)
(ellos la atribuyen a Farber-Schutz, "Topology of random linkages"), para

    N_w = { (u_1..u_n) en (S^2)^n : sum_i w_i u_i = 0 } / SO(3),

que es el mismo espacio que (P^1)^n //_w PGL_2 por Kempf-Ness.

LA FORMULA.  Con [n] = {1..n} y W = sum w_i:

    J CORTO    <=>   sum_{j en J} w_j  <  sum_{j no en J} w_j
    J MEDIANO  <=>   sum_{j en J} w_j  =  sum_{j no en J} w_j

    a_j(w)  =  # { J corto : |J| = j+1,  n en J }        (j = 0..n-1)

    b_{2p}  =  sum_{j=0}^{p}  ( a_j  -  a_{n-j-2} ) ,     p = 0..n-3

y la cohomologia impar se anula.  Genericidad: sum_i eps_i w_i != 0 para todo
eps en {-1,+1}^n, o sea que no haya ningun subconjunto mediano.

OJO -- ERRATA DEL PAPER.  Su total cerrado para el caso equilatero,
p_N(1) = sum_{i<k} C(2k,i)(k-i) con n = 2k+1, da 6 para n = 5; pero (5) da
1 + 5t^2 + t^4, total 7, y ESE es el correcto: el espacio de pentagonos
equilateros es la del Pezzo de grado 5, con b = 1,5,1.  Se implementa (5).

LO QUE ESTO VALIDA.  (5) y el conteo de puntos no comparten NADA: una es
combinatoria de subconjuntos cortos (2^{n-1} subconjuntos), el otro cuenta
configuraciones estables sobre F_q agrupadas por particiones (Bell(n)) y
divide por |PGL_2(F_q)| = q^3-q.  Si coinciden en todos los pesos probados,
el resultado queda confirmado por dos caminos independientes.

Controles extra que se verifican aqui y que el paper no impone:
  * la formula no debe depender de QUE indice se distinga (ella fija n);
    se comprueba con TODAS las rotaciones de w
  * b_0 = b_{2(n-3)} = 1, palindromico, enteros >= 0

    python polygon_betti_hk.py --selftest
    python polygon_betti_hk.py --w 2,1,2,2,2,2
    python polygon_betti_hk.py --crosscheck --nmax 8
"""
import argparse
import itertools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def short_counts(w):
    """a_j = # subconjuntos cortos de tamano j+1 que contienen el ULTIMO indice.

    J contiene n, asi que J = {n} union S con S incluido en [n-1] y
    |J| = |S|+1: se recorren los 2^{n-1} subconjuntos de los primeros n-1.
    """
    n = len(w)
    W = sum(w)
    wn = w[n - 1]
    a = [0] * n
    rest = list(range(n - 1))
    for r in range(n):                  # |S| = r -> |J| = r+1 -> j = r
        for S in itertools.combinations(rest, r):
            if 2 * (wn + sum(w[i] for i in S)) < W:     # w(J) < W - w(J)
                a[r] += 1
    return a


def medians(w):
    """Subconjuntos medianos: 2 w(J) = W.  Si hay alguno, w NO es generico."""
    n = len(w)
    W = sum(w)
    out = []
    for k in range(1, n):
        for S in itertools.combinations(range(n), k):
            if 2 * sum(w[i] for i in S) == W:
                out.append(S)
    return out


def _betti_from_last(ww):
    a = short_counts(ww)
    n = len(ww)
    deg = n - 3
    b = []
    for p in range(deg + 1):
        tot = 0
        for j in range(p + 1):
            k = n - j - 2
            tot += a[j] - (a[k] if 0 <= k < n else 0)
        b.append(tot)
    return b


def polygon_betti_hk(w, check_rotations=True):
    """([b_0, b_2, ..., b_{2(n-3)}], info) por la formula (5).

    Lanza ValueError si w no es generico o si algun control falla.
    """
    w = [int(x) for x in w]
    n = len(w)
    if n <= 3:
        return [1], "punto (n <= 3)"
    med = medians(w)
    if med:
        raise ValueError("pesos NO genericos: 2w(S) = W para %s" % (med[:4],))
    b = _betti_from_last(w)
    for x in b:
        if x < 0:
            raise ValueError("Betti negativo: %s" % b)
    if b[0] != 1 or b[-1] != 1:
        raise ValueError("b_0 = %d, b_top = %d (deberian ser 1)"
                         % (b[0], b[-1]))
    deg = n - 3
    if any(b[i] != b[deg - i] for i in range(deg + 1)):
        raise ValueError("no palindromico: %s" % b)
    nrot = 0
    if check_rotations:
        for r in range(1, n):
            ww = w[r:] + w[:r]
            bb = _betti_from_last(ww)
            if bb != b:
                raise ValueError("la formula depende del indice distinguido: "
                                 "rotando %d da %s en vez de %s" % (r, bb, b))
            nrot += 1
    info = ("formula (5) Farber-Schutz via Dombry-Mazza; %d subconjuntos"
            "%s" % (2 ** (n - 1),
                    "; invariante en las %d rotaciones" % nrot
                    if check_rotations else ""))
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
            b, _i = polygon_betti_hk(w)
        except ValueError as e:
            print("  %-44s ERROR: %s" % (label, e))
            ok = False
            return
        good = (b == expect)
        ok &= good
        print("  %-44s %-24s %s%s" % (label, fmt(b), "OK" if good else "MAL",
                                      "" if good else "  esperado %s"
                                      % fmt(expect)))

    print("n = 4:  P^1 si NINGUN peso domina (2w_i < W para todo i)")
    for w in ([1, 1, 1, 2], [1, 2, 3, 5], [2, 3, 4, 6], [1, 2, 2, 2]):
        chk("w=%s" % w, w, [1, 1])

    print("")
    print("n = 4 degenerados: deben RECHAZARSE, no dar P^1")
    for w, why in (([3, 4, 5, 6], "no generico: 3+6 = 4+5"),
                   ([5, 1, 1, 2], "vacio: 5 > 1+1+2, no hay cuadrilatero"),
                   ([1, 1, 1, 1], "no generico: W par, pares medianos")):
        try:
            b, _i = polygon_betti_hk(w)
            print("  w=%-14s %-34s NO lo rechazo: %s" % (w, why, fmt(b)))
            ok = False
        except ValueError as e:
            print("  w=%-14s %-34s rechazado OK" % (w, why))
            del e

    print("")
    print("n = 5:  del Pezzo de grado 5-L,  1 + (5-L)t^2 + t^4,  L = #pares")
    print("        largos.  (formula independiente, ya en polygon_space)")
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
    print("n = 5 equilatero: 1,5,1 (del Pezzo de grado 5).  El total cerrado")
    print("        del paper da 6 -> es errata; (5) da 7.")
    b, _i = polygon_betti_hk([1, 1, 1, 1, 1])
    good = (b == [1, 5, 1])
    ok &= good
    print("  w=[1,1,1,1,1] -> %-18s total %d   %s"
          % (fmt(b), sum(b), "OK" if good else "MAL"))

    print("")
    print("SELFTEST HK: %s" % ("TODO OK" if ok else "HAY FALLOS"))
    return ok


def crosscheck(nmax, nsamples, seed):
    """La prueba de verdad: formula publicada  vs  conteo de puntos."""
    import random
    from polygon_betti_exact import polygon_betti
    rng = random.Random(seed)
    print("CONTRASTE   formula (5) publicada   vs   conteo de puntos /F_q")
    print("=" * 74)
    agree = dis = skip = 0
    bad = []
    for n in range(4, nmax + 1):
        ws = []
        allw = list(itertools.product((1, 2, 3), repeat=n))
        rng.shuffle(allw)
        ws.extend(allw[:nsamples])
        for _ in range(nsamples):                 # pesos grandes y sesgados
            ws.append(tuple(rng.randint(1, 4 * n) for _ in range(n)))
        seen, na, nd, ns, nv = set(), 0, 0, 0, 0
        for w in ws:
            if w in seen:
                continue
            seen.add(w)
            if medians(list(w)):                  # no generico: fuera de (5)
                ns += 1
                continue
            # VACIO: algun peso domina.  Ambos metodos deben decir vacio, y
            # eso tambien es una coincidencia, no un caso saltado.
            hk_empty = (_betti_from_last(list(w)) == [0] * (n - 2))
            try:
                b2, _i2 = polygon_betti(list(w))
                pc_empty = False
            except ValueError as e:
                if "vacio" not in str(e):
                    nd += 1
                    bad.append((w, "-", "conteo ERROR: %s" % e))
                    continue
                b2, pc_empty = None, True
            if hk_empty or pc_empty:
                if hk_empty and pc_empty:
                    nv += 1
                else:
                    nd += 1
                    bad.append((w, "vacio" if hk_empty else "no vacio",
                                "vacio" if pc_empty else fmt(b2)))
                continue
            b1, _i1 = polygon_betti_hk(list(w))
            if b1 == b2:
                na += 1
            else:
                nd += 1
                bad.append((w, fmt(b1), fmt(b2)))
        print("  n=%-3d  coinciden %5d  (+%4d vacios en los dos)   "
              "DISCREPAN %-6d (no genericos: %d)"
              % (n, na, nv, nd, ns), flush=True)
        agree += na + nv
        dis += nd
        skip += ns
    print("")
    print("  TOTAL: %d coinciden, %d discrepan, %d no genericos (saltados)"
          % (agree, dis, skip))
    if bad:
        print("")
        print("  DISCREPANCIAS:")
        for w, b1, s2 in bad[:20]:
            print("    w=%-28s HK=%-22s conteo=%s" % (list(w), fmt(b1), s2))
    return not bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--w", help="pesos separados por comas")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--crosscheck", action="store_true")
    ap.add_argument("--nmax", type=int, default=8)
    ap.add_argument("--nsamples", type=int, default=60)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass
    if a.crosscheck:
        return 0 if crosscheck(a.nmax, a.nsamples, a.seed) else 1
    if a.selftest or not a.w:
        return 0 if selftest() else 1
    w = [int(x) for x in a.w.split(",")]
    b, info = polygon_betti_hk(w)
    print("w = %s   n = %d   dim F = %d" % (w, len(w), len(w) - 3))
    print("P_t(F_w) = %s      e = %d" % (fmt(b), sum(b)))
    print("  %s" % info)
    return 0


if __name__ == "__main__":
    sys.exit(main())
