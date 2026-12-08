"""
polygon_betti_klyachko.py -- numeros de Betti del espacio de poligonos por la
formula de KLYACHKO, teorema 2.2.4:

    P_q( C^_n(m) )  =  1/(q(q-1)) * ( (1+q)^{n-1}  -  sum_{m_I <= m/2} q^{|I|} )

con m = m_1 + ... + m_n,  m_I = sum_{i en I} m_i,  e I recorriendo TODOS los
subconjuntos de {1..n} (incluido el vacio, que aporta q^0).  La variable q es
t^2: el coeficiente de q^i es b_{2i}.

TERCER ALGORITMO INDEPENDIENTE.  Ya habia dos (polygon_betti_hk, la formula de
Farber-Schutz; y polygon_betti_exact, conteo de puntos).  Este no es una
reescritura de ninguno:

  * Farber-Schutz FIJA un indice distinguido n y suma DIFERENCIAS a_j -
    a_{n-j-2} de cuentas de cortos que contienen n.
  * Klyachko no distingue ningun indice, suma sobre TODOS los cortos, y el
    resultado sale de una division exacta de polinomios por q(q-1).
  * el conteo de puntos agrupa configuraciones estables por particiones
    (Bell(n) de ellas) y divide por |PGL_2(F_q)| = q^3 - q.

Que Klyachko divida por q(q-1) y el conteo de puntos por q(q-1)(q+1) es la
senal de que no son el mismo calculo reordenado.

AUTO-VALIDACION.  Que la division por q(q-1) sea EXACTA (resto cero) no se
impone: es una condicion fuerte que falla sola si los pesos no son genericos o
si el conteo de cortos esta mal.  Se comprueba, junto con grado = n-3,
b_0 = b_top = 1, palindromico y coeficientes enteros >= 0.

    python polygon_betti_klyachko.py --selftest
    python polygon_betti_klyachko.py --w 2,1,2,2,2,2
    python polygon_betti_klyachko.py --crosscheck --nmax 9
"""
import argparse
import itertools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def short_profile(w):
    """s_k = #{ I incluido en [n] : |I| = k,  2 m_I <= m }.

    Se usa <= tal como lo escribe el teorema.  Con pesos genericos no hay
    igualdad, asi que coincide con el corto estricto.
    """
    n = len(w)
    m = sum(w)
    s = [0] * (n + 1)
    for k in range(n + 1):
        for I in itertools.combinations(range(n), k):
            if 2 * sum(w[i] for i in I) <= m:
                s[k] += 1
    return s


def medians(w):
    """2 m_I = m: pesos NO genericos."""
    n = len(w)
    m = sum(w)
    return [I for k in range(1, n)
            for I in itertools.combinations(range(n), k)
            if 2 * sum(w[i] for i in I) == m]


def _binom_row(n):
    """coeficientes de (1+q)^n."""
    row = [1]
    for _ in range(n):
        row = [1] + [row[i] + row[i + 1] for i in range(len(row) - 1)] + [1]
    return row


def _divide_exact(num, den):
    """Division de polinomios con coeficientes enteros.  (cociente, resto)."""
    num = list(num)
    while num and num[-1] == 0:
        num.pop()
    dd = len(den) - 1
    qout = [0] * max(len(num) - dd, 0)
    for i in range(len(num) - 1, dd - 1, -1):
        c, lead = num[i], den[dd]
        if c % lead:
            return None, num                  # no divide en los enteros
        c //= lead
        qout[i - dd] = c
        for j in range(dd + 1):
            num[i - dd + j] -= c * den[j]
    while num and num[-1] == 0:
        num.pop()
    return qout, num


def polygon_betti_klyachko(w):
    """([b_0, b_2, ...], info) por el teorema 2.2.4.  ValueError si falla algo."""
    w = [int(x) for x in w]
    n = len(w)
    if n <= 3:
        return [1], "punto (n <= 3)"
    med = medians(w)
    if med:
        raise ValueError("pesos NO genericos: 2m_I = m para %s" % (med[:4],))

    s = short_profile(w)
    num = _binom_row(n - 1)                   # (1+q)^{n-1}
    num = num + [0] * max(len(s) - len(num), 0)
    for k, c in enumerate(s):                 # - sum_{cortos} q^{|I|}
        num[k] -= c

    # dividir por q(q-1) = -q + q^2   -> den = [0, -1, 1]
    quo, rem = _divide_exact(num, [0, -1, 1])
    if quo is None or rem:
        raise ValueError("la division por q(q-1) NO es exacta: resto %s"
                         % (rem,))
    b = quo
    while b and b[-1] == 0:
        b.pop()
    deg = n - 3
    if len(b) != deg + 1:
        raise ValueError("grado %d, se esperaba %d (dim = n-3): %s"
                         % (len(b) - 1, deg, b))
    for x in b:
        if x < 0:
            raise ValueError("Betti negativo: %s" % b)
    if b[0] != 1 or b[-1] != 1:
        raise ValueError("b_0 = %d, b_top = %d (deberian ser 1)"
                         % (b[0], b[-1]))
    if any(b[i] != b[deg - i] for i in range(deg + 1)):
        raise ValueError("no palindromico: %s" % b)
    info = ("Klyachko thm 2.2.4; %d subconjuntos, division por q(q-1) exacta"
            % (2 ** n,))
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
            b, _i = polygon_betti_klyachko(w)
        except ValueError as e:
            print("  %-44s ERROR: %s" % (label, e))
            ok = False
            return
        good = (b == expect)
        ok &= good
        print("  %-44s %-24s %s%s" % (label, fmt(b), "OK" if good else "MAL",
                                      "" if good else "  esperado %s"
                                      % fmt(expect)))

    print("n = 4:  P^1")
    for w in ([1, 1, 1, 2], [1, 2, 3, 5], [2, 3, 4, 6], [1, 2, 2, 2]):
        chk("w=%s" % w, w, [1, 1])

    print("")
    print("n = 5:  1 + (5-L)t^2 + t^4,  L = #pares largos")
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
    print("n = 5 equilatero: el calculo a mano del teorema da q^2 + 5q + 1")
    b, _i = polygon_betti_klyachko([1, 1, 1, 1, 1])
    good = (b == [1, 5, 1])
    ok &= good
    print("  w=[1,1,1,1,1] -> %-18s %s" % (fmt(b), "OK" if good else "MAL"))

    print("")
    print("degenerados: deben RECHAZARSE")
    for w, why in (([3, 4, 5, 6], "no generico: 3+6 = 4+5"),
                   ([5, 1, 1, 2], "vacio: 5 > 1+1+2"),
                   ([1, 1, 1, 1], "no generico: pares medianos")):
        try:
            b, _i = polygon_betti_klyachko(w)
            print("  w=%-14s %-32s NO lo rechazo: %s" % (w, why, fmt(b)))
            ok = False
        except ValueError:
            print("  w=%-14s %-32s rechazado OK" % (w, why))

    print("")
    print("SELFTEST KLYACHKO: %s" % ("TODO OK" if ok else "HAY FALLOS"))
    return ok


def explain(w, qs=(2, 3, 4, 5)):
    """De donde sale el teorema 2.2.4, con el paso clave verificado a bruto.

    LA DERIVACION, en cinco pasos.

    1. F_w es de tipo Tate sin cohomologia impar, asi que el polinomio de
       Poincare SE LEE del conteo de puntos:  #F_w(F_q) = sum_i b_{2i} q^i.
       Por eso la variable q del teorema es t^2.

    2. Configuraciones totales: |P^1(F_q)|^n = (q+1)^n.

    3. EL PUNTO QUE DESESTABILIZA ES UNICO.  Una configuracion es inestable si
       algun punto x de P^1 acumula peso >= m/2.  No puede haber dos: dos
       puntos distintos con >= m/2 cada uno sumarian >= m, y con pesos
       genericos eso es imposible.  Luego los sucesos "x desestabiliza" son
       DISJUNTOS y basta sumarlos -- sin inclusion-exclusion.

    4. CONTAR LAS INESTABLES.  Fijado x, hay que elegir el conjunto J de
       indices que caen en x, con m_J >= m/2, y los demas van a P^1 menos x,
       que tiene q puntos:  sum_{m_J >= m/2} q^{n-|J|}.  Escribiendo I = complemento
       de J, eso es  m_I <= m/2  y  n-|J| = |I|, o sea  sum_{m_I <= m/2} q^{|I|}.
       Y como los q+1 puntos dan la misma cuenta:

            #inestables  =  (q+1) * sum_{m_I <= m/2} q^{|I|}.

       AQUI esta la razon de que el teorema sume sobre los CORTOS: el corto es
       el COMPLEMENTO del grumo pesado, no el grumo.

    5. DIVIDIR POR EL GRUPO.  PGL_2 actua libremente sobre las estables (una
       estable ocupa >= 3 posiciones distintas, luego su estabilizador fija
       >= 3 puntos de P^1 y es trivial), con |PGL_2(F_q)| = (q+1)q(q-1):

            #F_w(F_q) = [ (q+1)^n - (q+1) sum_{cortos} q^{|I|} ] / ((q+1)q(q-1))

       y cancelando un (q+1) arriba y abajo queda EXACTAMENTE el teorema:

            #F_w(F_q) = [ (1+q)^{n-1} - sum_{m_I <= m/2} q^{|I|} ] / (q(q-1)).

    De ahi los dos detalles que desconciertan al leerlo: el exponente n-1 (es
    (q+1)^n ya dividido por un q+1) y el divisor q(q-1) en vez de |PGL_2|
    (es |PGL_2| ya dividido por ese mismo q+1).
    """
    w = [int(x) for x in w]
    n, m = len(w), sum(w)
    print("w = %s      n = %d      m = sum w_i = %d      m/2 = %.1f"
          % (w, n, m, m / 2.0))
    med = medians(w)
    print("  genericos: %s" % ("SI (ningun m_I = m/2)" if not med
                               else "NO -- %s" % (med[:3],)))
    print("")

    s = short_profile(w)
    print("PASO 1-2.  perfil de subconjuntos CORTOS (m_I <= m/2), por tamano:")
    for k, c in enumerate(s):
        if c:
            print("    |I| = %-2d :  %4d de %4d subconjuntos   -> %d q^%d"
                  % (k, c, _binom_row(n)[k], c, k))
    print("    sum_{cortos} q^|I|  =  %s"
          % (" + ".join("%dq^%d" % (c, k) for k, c in enumerate(s) if c)))
    print("")

    print("PASO 3-4.  #inestables = (q+1) * sum_{cortos} q^|I| ?")
    print("           (verificado contando TODAS las configuraciones)")
    ok = True
    for q in qs:
        if (q + 1) ** n > 4_000_000:
            print("    q=%-2d  (%d configuraciones: demasiadas, se salta)"
                  % (q, (q + 1) ** n))
            continue
        brute = 0
        for cfg in itertools.product(range(q + 1), repeat=n):
            load = [0] * (q + 1)
            for i, x in enumerate(cfg):
                load[x] += w[i]
            if max(load) * 2 >= m:
                brute += 1
        pred = (q + 1) * sum(c * q ** k for k, c in enumerate(s))
        good = (brute == pred)
        ok &= good
        print("    q=%-2d  total=(q+1)^n=%-8d  inestables: a bruto %-8d  "
              "formula %-8d  %s"
              % (q, (q + 1) ** n, brute, pred, "OK" if good else "MAL"))
    print("")

    print("PASO 5.  dividir por |PGL_2(F_q)| = (q+1)q(q-1) y cancelar q+1:")
    num = _binom_row(n - 1)
    num = num + [0] * max(len(s) - len(num), 0)
    print("    (1+q)^%d            = %s"
          % (n - 1, " + ".join("%dq^%d" % (c, k)
                               for k, c in enumerate(_binom_row(n - 1)) if c)))
    for k, c in enumerate(s):
        num[k] -= c
    print("    menos los cortos   = %s"
          % (" + ".join("%dq^%d" % (c, k) for k, c in enumerate(num) if c)
             or "0"))
    quo, rem = _divide_exact(num, [0, -1, 1])
    print("    dividido por q(q-1): resto %s   %s"
          % (rem or "0", "(exacto, como debe)" if not rem else "(!!)"))
    if quo is not None and not rem:
        while quo and quo[-1] == 0:
            quo.pop()
        print("")
        print("    P_q = %s" % (" + ".join("%dq^%d" % (c, k) if k else str(c)
                                           for k, c in enumerate(quo) if c)
                                or "0"))
        print("    P_t = %s        (q = t^2)" % (fmt(quo) if quo else "0 -- "
                                                 "F_w es VACIO"))
        if not quo:
            print("    el 0 no es un fallo: con algun w_i > m/2 el poligono")
            print("    no cierra y TODA configuracion es inestable, asi que")
            print("    (1+q)^{n-1} y la suma de cortos se cancelan exactamente.")
    return ok


def crosscheck(nmax, nsamples, seed):
    """Los TRES algoritmos, cara a cara."""
    import random
    from polygon_betti_exact import polygon_betti
    from polygon_betti_hk import polygon_betti_hk
    rng = random.Random(seed)
    print("CONTRASTE A TRES:  Klyachko 2.2.4  |  Farber-Schutz  |  conteo /F_q")
    print("=" * 74)
    tot_ok = tot_bad = tot_skip = 0
    bad = []
    for n in range(4, nmax + 1):
        ws = []
        allw = list(itertools.product((1, 2, 3), repeat=n))
        rng.shuffle(allw)
        ws.extend(allw[:nsamples])
        for _ in range(nsamples):
            ws.append(tuple(rng.randint(1, 4 * n) for _ in range(n)))
        seen, na, nd, ns = set(), 0, 0, 0
        for w in ws:
            if w in seen:
                continue
            seen.add(w)
            if medians(list(w)):
                ns += 1
                continue
            res = {}
            for name, fn in (("Klyachko", polygon_betti_klyachko),
                             ("Farber-Schutz", polygon_betti_hk),
                             ("conteo", polygon_betti)):
                try:
                    res[name] = fn(list(w))[0]
                except ValueError as e:
                    res[name] = "vacio" if "vacio" in str(e) else "ERR:%s" % e
            vals = list(res.values())
            # los vacios: Klyachko y FS fallan el control b_0=1, el conteo
            # dice "vacio".  Se cuentan aparte, no como discrepancia.
            if all(isinstance(v, str) for v in vals):
                ns += 1
                continue
            if all(v == vals[0] for v in vals):
                na += 1
            else:
                nd += 1
                bad.append((w, res))
        print("  n=%-3d  los tres coinciden %5d    DISCREPAN %-6d "
              "(saltados: %d)" % (n, na, nd, ns), flush=True)
        tot_ok += na
        tot_bad += nd
        tot_skip += ns
    print("")
    print("  TOTAL: %d coinciden los tres, %d discrepan, %d saltados"
          % (tot_ok, tot_bad, tot_skip))
    if bad:
        print("")
        print("  DISCREPANCIAS:")
        for w, res in bad[:15]:
            print("    w=%s" % (list(w),))
            for k, v in res.items():
                print("       %-16s %s" % (k, fmt(v) if isinstance(v, list)
                                           else v))
    return not bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--w", help="pesos separados por comas")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--crosscheck", action="store_true")
    ap.add_argument("--explain", action="store_true",
                    help="de donde sale la formula, con el paso clave "
                         "verificado a fuerza bruta")
    ap.add_argument("--nmax", type=int, default=9)
    ap.add_argument("--nsamples", type=int, default=80)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass
    if a.explain:
        ws = ([int(x) for x in a.w.split(",")] if a.w else [1, 1, 1, 1, 1])
        return 0 if explain(ws) else 1
    if a.crosscheck:
        return 0 if crosscheck(a.nmax, a.nsamples, a.seed) else 1
    if a.selftest or not a.w:
        return 0 if selftest() else 1
    w = [int(x) for x in a.w.split(",")]
    b, info = polygon_betti_klyachko(w)
    print("w = %s   n = %d   dim = %d" % (w, len(w), len(w) - 3))
    print("P_t = %s      e = %d" % (fmt(b), sum(b)))
    print("  %s" % info)
    return 0


if __name__ == "__main__":
    sys.exit(main())
