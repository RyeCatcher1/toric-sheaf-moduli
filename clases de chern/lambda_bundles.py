"""
lambda_bundles.py -- MODO TEST de los fibrados determinante lambda(u) sobre el
moduli, para alimentar la condición (C2) de gkm_general_edges.

IDEA
----
Sobre M x X vive el haz universal E (existe porque gcd(r, c1.H) = gcd(2, impar)
= 1).  Para cada clase u en K(X),

    lambda(u) = det( Rp_{M*}( E (x) q^* u ) )   in Pic(M).

En un punto fijo [F] la fibra es det R Gamma(X, F (x) u): un espacio de
dimensión 1 con acción de T, o sea UN CARÁCTER.  Si

    chi^T(X, F (x) u) = sum_m a_m e^m        (polinomio de Laurent en Z[M])

entonces el peso de lambda(u) en [F] es el PRIMER MOMENTO

    mu_{lambda(u)}([F]) = sum_m a_m * m.

CÓMO SE CALCULA chi^T
---------------------
Klyachko: Gamma(U_sigma, F) tiene carácter  M_sigma(t) / d_sigma(t), donde
M_sigma es el m_dict (la segunda diferencia de E^{rho1 rho2}(i,j)) y
d_sigma = (1 - chi^{-o1})(1 - chi^{-o2}).  Por localización,

    chi^T(X, F) = sum_sigma  M_sigma(t) / d_sigma(t)

como función racional, que se simplifica a un polinomio de Laurent.  Es el
MISMO esqueleto que betti_general.compute_ext1, quitando el factor Ebar.

Torcer por O(D) con D = sum a_rho D_rho desplaza los índices del m_dict:
(i,j) -> (i + a_{rho1}, j + a_{rho2}).  (El signo queda fijado por el test B:
O(D) tiene m_dict {(a_{rho1}, a_{rho2}): 1}.)

LA LINEALIZACIÓN NO IMPORTA
---------------------------
E está determinado salvo torcer por un carácter de T, lo que desplaza TODOS
los pesos por el mismo carácter; en la diferencia mu(F) - mu(F') se cancela.

TESTS (--selftest)
------------------
  A  chi^T(X, O_X) = 1  en varias superficies   [valida el esqueleto]
  B  chi^T(P^2, O(D_1)) = los 3 puntos de red del politopo  [fija el signo]
  C  dim chi^T(X, F) = chi(F) por Riemann-Roch, en haces fijos reales
  D  en un caso con grafo FORZADO, toda arista verdadera da
     deg lambda(u)|_C = (mu(F) - mu(F'))/delta ENTERO, para varias u
     [si esto falla, el convenio o la fórmula están mal]

    python lambda_bundles.py --selftest
    python lambda_bundles.py --case ambiguo
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import argparse
import io
import os
import sys
from contextlib import redirect_stdout
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_general import build_fan_from_rays, compute_dual_basis
from betti_helpers import m_from_E_intersection


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# ------------------------------------------------------------------ chi^T
def chi_T(rays, m_dicts, a=None):
    """Carácter de chi^T(X, F (x) O(D)), D = sum a_rho D_rho.

    m_dicts: {indice de cono: {(i,j): m}}.  Devuelve {(e1,e2): coef}."""
    from sympy import symbols, expand, cancel, Poly

    t1, t2 = symbols("t1 t2")
    fan, _, _ = build_fan_from_rays(rays)
    R = fan.rays                       # ya normalizados
    a = list(a) if a is not None else [0] * len(R)
    expr = 0
    for ci in range(fan.num_cones()):
        r1, r2 = fan.cones[ci]
        o1, o2 = compute_dual_basis(R[r1], R[r2])
        E = 0
        for (i, j), m in m_dicts[ci].items():
            if m == 0:
                continue
            ii, jj = i + a[r1], j + a[r2]          # torcer por O(D)
            E += m * t1 ** (ii * o1[0] + jj * o2[0]) * t2 ** (ii * o1[1] + jj * o2[1])
        d = ((1 - t1 ** (-o1[0]) * t2 ** (-o1[1]))
             * (1 - t1 ** (-o2[0]) * t2 ** (-o2[1])))
        expr += E / d
    r = expand(cancel(expr))
    out = {}
    for mono, c in r.as_coefficients_dict().items():
        p = mono.as_powers_dict()
        out[(int(p.get(t1, 0)), int(p.get(t2, 0)))] = int(c)
    return {k: v for k, v in out.items() if v != 0}


def first_moment(char):
    """mu = sum_m a_m * m."""
    return (sum(c * m[0] for m, c in char.items()),
            sum(c * m[1] for m, c in char.items()))


def trivial_m_dicts(rays, a=None):
    """m_dict de O(D):  {(a_{rho1}, a_{rho2}): 1} en cada cono."""
    fan, _, _ = build_fan_from_rays(rays)
    a = list(a) if a is not None else [0] * len(rays)
    return {ci: {(a[fan.cones[ci][0]], a[fan.cones[ci][1]]): 1}
            for ci in range(fan.num_cones())}


def sheaf_m_dicts(entry):
    """m_dicts de un punto fijo del caché (aplica la singularidad si la hay)."""
    base = entry["base_E"]
    pos = (entry.get("config") or {}).get("positions", {}) or {}
    md = {}
    for ci, E in base.items():
        Em = dict(E)
        for pt in pos.get(ci, ()):
            Em[pt] = Em.get(pt, 0) - 1
        md[ci] = m_from_E_intersection(Em)
    return md


# ------------------------------------------------------------------ tests
P2 = [(1, 0), (0, 1), (-1, -1)]
F0 = [(1, 0), (0, 1), (-1, 0), (0, -1)]
DP6 = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
DP7 = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]


def test_A():
    print("A) chi^T(X, O_X) debe ser 1 (el carácter trivial)")
    ok = True
    for name, rays in [("P2", P2), ("F0", F0), ("dP7", DP7), ("dP6", DP6)]:
        ch = chi_T(rays, trivial_m_dicts(rays))
        good = ch == {(0, 0): 1}
        ok &= good
        print(f"   {name:5s}: chi^T = {ch}   {'OK' if good else 'MAL'}")
    return ok


def test_B():
    print("\nB) chi^T(P^2, O(D_1)) = puntos de red de {m : <m,v_rho> <= a_rho}")
    ch = chi_T(P2, trivial_m_dicts(P2, [1, 0, 0]))
    pts = sorted(ch)
    want = sorted([(0, 0), (1, 0), (1, -1)])
    good = pts == want and all(v == 1 for v in ch.values())
    print(f"   monomios = {pts}   (esperado {want})")
    print(f"   h^0(O(1)) = {sum(ch.values())}  (debe 3)   {'OK' if good else 'MAL'}")
    return good


def _case(rays, H, c1, c2, md=3):
    from loci_cache import get_loci
    return quiet(get_loci, rays, H, c1, c2, md, verbose=False)


def test_C():
    print("\nC) dim chi^T(X, F) = chi(F) por Riemann-Roch, en haces fijos")
    rays, H, c1, c2 = DP7, [2, 3, 2], [0, 1, 0], 1
    fan, D, Mx = build_fan_from_rays(rays)
    k = len(fan.pic_basis)
    iv = lambda x, y: sum(x[p] * y[q] * Mx[p][q] for p in range(k) for q in range(k))
    K = [-sum(D[i][j] for i in range(len(rays))) for j in range(k)]
    chi_rr = 2 * 1 + Fraction(iv(c1, c1) - iv(c1, K), 2) - c2
    d = _case(rays, H, c1, c2)
    ok, n = True, 0
    for L in d["layers"]:
        for e in L["entries"]:
            ch = chi_T(rays, sheaf_m_dicts(e))
            tot = sum(ch.values())
            good = tot == chi_rr
            ok &= good
            n += 1
            if n <= 4 or not good:
                print(f"   punto fijo {n}: dim chi^T = {tot}   (RR = {chi_rr})   "
                      f"{'OK' if good else 'MAL'}")
    print(f"   {n} puntos fijos comprobados   {'OK' if ok else 'MAL'}")
    return ok


def _fixed_points(d, rays):
    out = []
    for L in d["layers"]:
        for e in L["entries"]:
            w = []
            for kk, m in (e.get("ext1_weights") or {}).items():
                if m > 0:
                    w.extend([tuple(int(x) for x in kk)] * m)
            out.append(dict(name=f"p{len(out)}", weights=w, entry=e))
    return out


def lambda_table(rays, pts, twists):
    """mu_{lambda(O(D))}([F]) para cada punto fijo y cada twist."""
    tab = []
    for p in pts:
        md = sheaf_m_dicts(p["entry"])
        tab.append({nm: first_moment(chi_T(rays, md, a)) for nm, a in twists})
    return tab


def test_D():
    print("\nD) en un grafo FORZADO, toda arista verdadera debe dar")
    print("   deg lambda(u)|_C = (mu(F) - mu(F'))/delta  ENTERO")
    import gkm_kx
    from gkm_general_edges import multiple_of
    rays, H, c1, c2 = DP7, [2, 3, 2], [0, 1, 0], 1
    d = _case(rays, H, c1, c2)
    pts = _fixed_points(d, rays)
    fps = [gkm_kx.FixedPoint(p["name"], p["weights"]) for p in pts]
    res = quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    print(f"   {len(pts)} puntos fijos, grafo forzado: {res['unique']}, "
          f"{len(res['edges'] or [])} aristas")
    if not res["unique"]:
        print("   (el caso elegido no está forzado; test no concluyente)")
        return False
    e = len(rays)
    twists = [("O", [0] * e)] + [(f"O(D{i})", [1 if j == i else 0 for j in range(e)])
                                 for i in range(min(e, 3))]
    tab = lambda_table(rays, pts, twists)
    ok = True
    for ed in res["edges"]:
        i, j = ed["pair"]
        chi = None
        for w in pts[i]["weights"]:
            if any(x != 0 for x in w) and tuple(-x for x in w) in pts[j]["weights"]:
                chi = w
                break
        if chi is None:
            continue
        degs = {}
        for nm, _ in twists:
            k = multiple_of(tuple(a - b for a, b in zip(tab[i][nm], tab[j][nm])), chi)
            degs[nm] = k
            if k is None:
                ok = False
        print(f"   arista {pts[i]['name']}--{pts[j]['name']} delta={chi} "
              f"K.C={ed['KC']}  grados lambda = {degs}"
              + ("   <-- NO ENTERO" if None in degs.values() else ""))
    print(f"   {'OK: todos enteros' if ok else 'MAL: algún grado no entero'}")
    return ok


def selftest():
    ok = test_A()
    ok &= test_B()
    ok &= test_C()
    ok &= test_D()
    print("\nSELFTEST:", "PASA" if ok else "FALLA")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    ap.print_help()
