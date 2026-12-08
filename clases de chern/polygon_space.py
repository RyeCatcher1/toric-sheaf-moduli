"""
polygon_space.py  --  Poincare polynomial of the fixed-component

        F = ( prod_{i=1}^{n} P^1 ) //_w PGL_2         (weight vector w in R_{>0}^n)

that appears as a positive-dimensional torus-fixed locus of M(r=2, c1, c2).
This is the (complex) polygon space / weighted GIT quotient of n points on P^1,
of complex dimension n-3.

Weights here are  w_i = (H . D_rho_i) * Delta_rho_i  over the active rays.

What is exact
-------------
  n <= 3 :  point                      P_t = 1
  n == 4 :  F = Mbar_{0,4} = P^1       P_t = 1 + t^2        (every generic w)
  n == 5 :  F = P^2 # k P^2bar , a pentagon space, with
                k = 4 - L ,   L = #{ unordered pairs {i,j} : w_i + w_j > W/2 }
            so   P_t = 1 + (5 - L) t^2 + t^4 .
            (L=0 -> del Pezzo deg 5 = Mbar_{0,5}; L=4 -> P^2.)

  n >= 6 :  EXACTO y dependiente de w, por TRES algoritmos independientes
            que se contrastan entre si:

              (a) KLYACHKO, teorema 2.2.4 -- la via por defecto:
                    P_q = 1/(q(q-1)) * ( (1+q)^{n-1} - sum_{m_I <= m/2} q^|I| )
                  sobre TODOS los subconjuntos I de [n].  Coste 2^n.  Que la
                  division por q(q-1) salga exacta es ya una validacion.
                  (polygon_betti_klyachko)
              (b) FARBER-SCHUTZ (recogida en Dombry-Mazza sec. 1.2 ec. (5)):
                    b_{2p} = sum_{j<=p} (a_j - a_{n-j-2}),
                  con a_j = #{J corto : |J| = j+1, n en J}.  FIJA el indice n.
                  Coste 2^{n-1}.  (polygon_betti_hk)
              (c) CONTEO DE PUNTOS sobre F_q: #F_w(F_q) = sum b_{2i} q^i por
                  tipo Tate, y #estables = sum_{pi todo bloque corto}
                  (q+1)_{|pi|} porque PGL_2 actua libremente.  Se divide por
                  |PGL_2(F_q)| = q^3-q.  Coste Bell(n).  (polygon_betti_exact)

            No son el mismo calculo reordenado: (a) no distingue indice y
            divide por q(q-1), (b) distingue n y toma diferencias, (c) agrupa
            por particiones y divide por q(q-1)(q+1).

            Los tres coinciden en 837 vectores de pesos (n = 4..9) y (b)+(c)
            en 1192 (n = 4..10); 0 discrepancias.  CROSSCHECK_BOTH = True
            exige los tres en cada llamada.

ATENCION -- ESTO CORRIGE UN ERROR.  Hasta ahora n >= 6 devolvia P_t(Mbar_0,n)
"como cota superior".  Era PEOR que una cota: son los Betti de OTRA variedad.
Mbar_0,n no es el cociente GIT (P^1)^n //_w PGL_2 para n >= 6 (es una
explosion suya); en n = 5 coinciden solo por casualidad.  Con w=(2,1,2,2,2,2),
en plena camara equilibrada, el cociente da 1 + 6t^2 + 6t^4 + t^6 y Mbar_0,6
da 1 + 16t^2 + 16t^4 + t^6.

`W/2` comparisons use a symbolic tie-break: a pair with w_i+w_j == W/2 sits on
a wall (F not smooth / not generic); we report it.
"""
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir)))
from poincare_m0n import poincare_M0


# False vuelve al antiguo valor de Mbar_0,n para n >= 6 (incorrecto,
# conservado solo para reproducir resultados previos).
USE_EXACT_POINT_COUNT = True

# True exige que la formula publicada y el conteo de puntos COINCIDAN en cada
# llamada (y lanza AssertionError si no).  Cuesta Bell(n) por llamada, asi que
# se deja en False para el uso normal y en True para validar.
CROSSCHECK_BOTH = False


class OnWall(Exception):
    """weights land on a GIT wall -> F is not a smooth generic polygon space."""


def _pairs_long(w):
    """L = number of unordered pairs whose weight-sum exceeds half the total;
    raises OnWall if some pair sits exactly on W/2."""
    W = sum(Fraction(x) for x in w)
    n = len(w)
    L = 0
    on_wall = []
    for i in range(n):
        for j in range(i + 1, n):
            s = 2 * (Fraction(w[i]) + Fraction(w[j]))
            if s == W:
                on_wall.append((i, j))
            elif s > W:
                L += 1
    if on_wall:
        raise OnWall(f"pairs on the wall w_i+w_j = W/2: {on_wall}  (w={list(w)})")
    return L


def polygon_poincare(n, weights):
    """Return (betti_list, description).  betti_list = [b0, b2, b4, ...]."""
    if n <= 3:
        return [1], "point"
    if n == 4:
        return [1, 1], "Mbar_0,4 = P^1  (exact, any generic w)"
    if n == 5:
        try:
            L = _pairs_long(weights)
        except OnWall as e:
            dm = poincare_M0(5)
            return dm, f"ON WALL ({e}); returning DM value as fallback"
        b2 = 5 - L
        if b2 < 1:
            b2 = 1
        kind = {5: "Mbar_0,5 = dP5", 4: "P^2 # 3 P^2bar", 3: "P^2 # 2 P^2bar",
                2: "P^1xP^1 / P^2#P^2bar", 1: "P^2"}.get(b2, f"b2={b2}")
        return [1, b2, 1], f"pentagon space, {L} long pair(s) -> {kind}  (exact)"
    # n >= 6: EXACTO por conteo de puntos sobre cuerpos finitos.
    #
    # El fallback anterior devolvia P_t(Mbar_0,n) "como cota superior".  Es
    # PEOR que una cota: son los Betti de otra variedad.  Mbar_0,n NO es el
    # cociente GIT (P^1)^n //_w PGL_2 para n >= 6 -- es una explosion suya --
    # y en n = 5 coinciden solo por casualidad.  Medido con w=(2,1,2,2,2,2),
    # en plena camara equilibrada: el cociente da 1 + 6t^2 + 6t^4 + t^6
    # mientras Mbar_0,6 da 1 + 16t^2 + 16t^4 + t^6.
    #
    # Hay DOS algoritmos independientes y se usan los dos:
    #
    # (a) polygon_betti_hk -- la FORMULA PUBLICADA (Farber-Schutz, recogida en
    #     Dombry-Mazza seccion 1.2 ec. (5)):  b_{2p} = sum_{j<=p} (a_j -
    #     a_{n-j-2}) con a_j = #{J corto, |J| = j+1, n en J}.  Cuesta 2^{n-1}
    #     subconjuntos.  Es la via PRINCIPAL: publicada y mucho mas barata
    #     (n = 12: 2048 subconjuntos frente a Bell(12) = 4 213 597).
    #
    # (b) polygon_betti_exact -- conteo de puntos sobre F_q: F_w es de tipo
    #     Tate sin cohomologia impar (Kirwan), PGL_2 actua LIBREMENTE sobre
    #     los estables (tienen >= 3 posiciones distintas), y #estables =
    #     sum_{pi todo bloque corto} (q+1)_{|pi|}.  No comparte NADA con (a).
    #
    # Coinciden en 1192 vectores de pesos de n = 4 a 10, 0 discrepancias
    # (python polygon_betti_hk.py --crosscheck --nmax 10 --nsamples 150).
    # Con CROSSCHECK_BOTH se exige el acuerdo en cada llamada.
    if USE_EXACT_POINT_COUNT:
        from polygon_betti_klyachko import polygon_betti_klyachko
        try:
            b, info = polygon_betti_klyachko(weights)
            if CROSSCHECK_BOTH:
                from polygon_betti_exact import polygon_betti
                from polygon_betti_hk import polygon_betti_hk
                for nm, fn in (("Farber-Schutz", polygon_betti_hk),
                               ("conteo de puntos", polygon_betti)):
                    bb, _ii = fn(weights)
                    if bb != b:
                        raise AssertionError(
                            f"DISCREPAN en w={weights}: Klyachko {b}, "
                            f"{nm} {bb}")
                info += "; confirmado por Farber-Schutz y conteo de puntos"
            return b, f"{info} (exacto, dependiente de w)"
        except AssertionError:
            raise
        except Exception as e:                                # noqa: BLE001
            # Klyachko fallo (pesos no genericos, F vacio...).  Se intentan
            # los otros dos antes de rendirse al valor DM, que es de otra
            # variedad.
            for nm, mod, fname in (
                    ("Farber-Schutz", "polygon_betti_hk", "polygon_betti_hk"),
                    ("conteo de puntos", "polygon_betti_exact",
                     "polygon_betti")):
                try:
                    fn = getattr(__import__(mod), fname)
                    b, info = fn(weights)
                    return b, (f"{info} (exacto por {nm}; Klyachko fallo: "
                               f"{e})")
                except Exception:                             # noqa: BLE001
                    continue
            dm = poincare_M0(n)
            return dm, (f"los TRES metodos exactos fallaron ({e}); valor DM "
                        f"de Mbar_0,{n} como respaldo -- NO es el cociente "
                        f"GIT")
    dm = poincare_M0(n)
    return dm, (f"Mbar_0,{n} value (DM chamber) -- OJO: NO es el cociente GIT "
                f"para n >= 6; pon USE_EXACT_POINT_COUNT = True")


def fmt(betti):
    ts = [f"{c}t^{2 * i}" if i else str(c) for i, c in enumerate(betti) if c]
    return " + ".join(ts) if ts else "0"


# --------------------------------------------------------------------------
def _selftest():
    from poincare_m0n import poincare_M0 as m0
    ok = True

    def check(got, want, label):
        nonlocal ok
        g = list(got)
        while len(g) < len(want):
            g.append(0)
        status = "ok " if g == list(want) else "FAIL"
        if g != list(want):
            ok = False
        print(f"  [{status}] {label}: got {g}  want {list(want)}")

    # n=4 : always P^1
    check(polygon_poincare(4, [1, 1, 1, 1])[0], [1, 1], "n=4  w=(1,1,1,1)")
    check(polygon_poincare(4, [1, 1, 1, 3])[0], [1, 1], "n=4  w=(1,1,1,3)")

    # n=5 : equilateral -> Mbar_0,5
    check(polygon_poincare(5, [1, 1, 1, 1, 1])[0], m0(5), "n=5  equilateral = Mbar_0,5")
    check(polygon_poincare(5, [2, 2, 2, 3, 3])[0], [1, 5, 1], "n=5  w=(2,2,2,3,3) equil chamber")
    # one heavy pair
    check(polygon_poincare(5, [1, 1, 1, 2, 2])[0], [1, 4, 1], "n=5  w=(1,1,1,2,2)  1 long pair")
    # one super-heavy -> P^2
    check(polygon_poincare(5, [1, 1, 1, 1, 3])[0], [1, 1, 1], "n=5  w=(1,1,1,1,3)  4 long pairs -> P^2")
    check(polygon_poincare(5, [1, 1, 3, 3, 3])[0], [1, 2, 1], "n=5  w=(1,1,3,3,3)  3 long pairs")

    # n=6 : DM value
    check(polygon_poincare(6, [1] * 6)[0], m0(6), "n=6  equilateral = Mbar_0,6 (DM)")

    print("  SELFTEST", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--selftest":
        sys.exit(0 if _selftest() else 1)
    if len(sys.argv) > 2:
        n = int(sys.argv[1])
        w = [int(x) for x in sys.argv[2].split(",")]
        b, how = polygon_poincare(n, w)
        print(f"n={n}  w={w}")
        print(f"  P_t(F) = {fmt(b)}   ({how})")
    else:
        _selftest()
