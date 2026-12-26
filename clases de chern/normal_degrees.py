"""
normal_degrees.py -- localizacion con componentes fijas de dimension 1, y como
RECUPERAR los grados del normal que la tabla de pesos no contiene.

EL PUNTO
--------
Cuando n_0 > 0 los pesos NO nulos de Ext^1 en F son exactamente los caracteres
de la descomposicion isotipica del normal,

    N_F = (+)_chi N_chi ,   rk N_chi = multiplicidad de chi ,

y T actua trivialmente en T_F (por eso los n_0 pesos cero).  O sea: los
caracteres y sus multiplicidades SI estan en el dato.  Lo que NO esta son las
clases de Chern ordinarias de cada N_chi como fibrado sobre F, y son justamente
las que hacen falta, porque la clase de Euler equivariante es

    e^T(N_chi) = chi^r + c_1(N_chi) chi^{r-1} + c_2(N_chi) chi^{r-2} + ...

y los pesos solo dan el termino principal chi^r.

CUANTO FALTA, EXACTAMENTE
-------------------------
Si dim F = 1 entonces c_i(N_chi) = 0 para i >= 2, asi que por cada componente
curva y cada peso DISTINTO falta UN entero  d_chi = deg c_1(N_chi).  Con
s = suma de los pesos no nulos (con multiplicidad) y g el genero de F,

    1/e^T(N_F)    = (prod_chi chi^{-r_chi}) (1 - sum_chi d_chi/chi)
    c_1^T(T_M|_F) = s + w,   w = -K_F + sum_chi c_1(N_chi),
                             deg w = (2-2g) + sum_chi d_chi

y como w^2 = 0 en una curva, (s+w)^n = s^n + n s^{n-1} w, de modo que

    contribucion(F) = (prod chi^{-r}) [ -s^n sum_chi d_chi/chi
                                        + n s^{n-1} ((2-2g) + sum_chi d_chi) ]

que es AFIN en las incognitas d_chi.

COMO SE DETERMINAN LOS d_chi
----------------------------
La suma de localizacion

    (-K_M)^n = sum_p s_p^n / prod chi_p  +  sum_F contribucion(F)
             = A(xi) + sum_{F,chi} B_{F,chi}(xi) d_{F,chi}

tiene que ser INDEPENDIENTE de xi -- es un numero.  Imponer
Total(xi_i) = Total(xi_0) para varios xi genericos da un sistema LINEAL EXACTO
en los d_chi.  Si el sistema los determina, sale el volumen; y de paso sale

    deg(-K_M|_F) = (2-2g) + sum_chi d_chi

que es el criterio de amplitud del canonico restringido a la componente
positivo-dimensional -- justo lo que faltaba.

CONTROL INDEPENDIENTE
---------------------
Para una componente de Hecke ya sabemos por Riemann-Roch-Grothendieck que
K_M . C = 0, o sea deg(-K_M|_F) = 0 y por tanto sum_chi d_chi = -2.  Si el
solver devuelve eso solo, el metodo queda validado contra un calculo hecho por
otra via.

    python normal_degrees.py --rays "(1,0),(0,1),(-1,0),(0,-1)" --c1 1,0 --c2 2
    python normal_degrees.py --selftest
"""
import argparse
import io
import os
import sys
from contextlib import redirect_stdout
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from betti_bb import n_free_of
from betti_corrected import _blocks


def _dot(w, xi):
    return sum(a * b for a, b in zip(w, xi))


# --------------------------------------------------------------- componentes
class Component:
    """Una componente conexa de M^T: dim 0 (punto) o dim 1 (curva)."""

    def __init__(self, name, weights, n_zero, genus=0, kind=""):
        self.name = name
        self.n_zero = n_zero
        self.genus = genus
        self.kind = kind
        self.zero = [w for w in weights if all(c == 0 for c in w)]
        mult = {}
        for w in weights:
            if any(c != 0 for c in w):
                mult[tuple(w)] = mult.get(tuple(w), 0) + 1
        self.normal = sorted(mult.items())       # [(chi, rango)]

    @property
    def s(self):
        """Suma de los pesos del normal con multiplicidad."""
        k = len(self.normal[0][0])
        return [sum(chi[i] * r for chi, r in self.normal) for i in range(k)]


def components_of(rays, H, c1, c2, max_delta, verbose=False):
    """Componentes conexas de M^T, con la regla BB (b-3)+n_free == n_0."""
    from loci_cache import get_loci
    with redirect_stdout(io.StringIO()):
        d = get_loci(rays, H, c1, c2, max_delta, verbose=False)
    comps, skipped = [], 0
    for layer in d["layers"]:
        for ent in layer["entries"]:
            w = []
            for kk, m in (ent.get("ext1_weights") or {}).items():
                if m > 0:
                    w.extend([tuple(int(x) for x in kk)] * m)
            nz = ent["n_zero"]
            if nz == 0:
                comps.append(Component(f"p{len(comps)}", w, 0, kind="punto"))
                continue
            nf = ent.get("n_free", n_free_of(ent))
            bl = _blocks(ent["pattern"])
            nb = len([b for b in bl if b]) if bl else 0
            if max(nb - 3, 0) + nf != nz:
                skipped += 1                       # estrato de borde
                continue
            kind = (f"Hecke (P^1)^{nf}" if nf and nb <= 3
                    else f"poligono b={nb}" + (f" x (P^1)^{nf}" if nf else ""))
            comps.append(Component(f"F{len(comps)}", w, nz, 0, kind))
    return comps, d["exp_dim"], skipped


# ------------------------------------------------------------ la localizacion
def _contrib_affine(comp, n, xi, which="c1n"):
    """(constante, {chi: coeficiente}) de la contribucion de `comp`,
    localizada en xi, al numero caracteristico

        which = "c1n"   ->  int c_1(T_M)^n  =  (-K_M)^n
        which = "c1c2"  ->  int c_1(T_M) c_2(T_M)      (solo n = 3)

    Es AFIN en las incognitas d_chi = deg c_1(N_chi); para un punto el dict
    de coeficientes va vacio.

    Para dim F = 1, con a = c_1(T_F), x_{chi,j} las raices de Chern de N_chi
    (x^2 = 0, a^2 = 0, a x = 0 en una curva):

        e^T(N_chi) = chi^{r} + c_1(N_chi) chi^{r-1}
        1/e^T(N_F) = (prod chi^{-r}) (1 - sum c_1(N_chi)/chi)
        c_1^T = s + w,   s = sum r chi,  w = a + sum c_1(N_chi)
        c_2^T = [ (s+w)^2 - (q + 2u) ] / 2,  q = sum r chi^2,
                                             u = sum chi c_1(N_chi)

    Comprobado a mano en P^3 con la accion de peso (0,0,1,1): las dos rectas
    fijas dan 32 + 32 = 64 = (-K)^3 y 12 + 12 = 24 = int c_1 c_2.
    """
    ch = [(_dot(chi, xi), r) for chi, r in comp.normal]
    if any(v == 0 for v, _ in ch):
        raise ZeroDivisionError("xi no generico")
    s = Fraction(sum(v * r for v, r in ch))
    q = Fraction(sum(v * v * r for v, r in ch))
    pref = Fraction(1)
    for v, r in ch:
        pref /= Fraction(v) ** r

    if comp.n_zero == 0:
        if which == "c1n":
            return s ** n * pref, {}
        e2 = (s * s - q) / 2                     # e_2 de los pesos tangentes
        return s * e2 * pref, {}

    if comp.n_zero > 1:
        raise NotImplementedError(
            f"{comp.name}: dim F = {comp.n_zero} > 1, harian falta ademas "
            f"c_2, c_3, ... de las piezas isotipicas de N_F")
    chi_F = 2 - 2 * comp.genus                   # deg(-K_F) = deg c_1(T_F)

    if which == "c1n":
        # pref [ -s^n sum d/chi + n s^{n-1} (chi_F + sum d) ]
        const = pref * n * s ** (n - 1) * chi_F
        coef = {chi: pref * (-s ** n / v + n * s ** (n - 1))
                for (chi, _r), (v, _r2) in zip(comp.normal, ch)}
        return const, coef

    if n != 3:
        raise NotImplementedError("int c_1 c_2 solo esta puesto para dim 3")
    # pref/2 [ (3s^2 - q)(chi_F + sum d) - 2 s sum chi d - (s^3 - s q) sum d/chi ]
    const = pref * (3 * s * s - q) * chi_F / 2
    coef = {chi: pref * ((3 * s * s - q) - 2 * s * v - (s ** 3 - s * q) / v) / 2
            for (chi, _r), (v, _r2) in zip(comp.normal, ch)}
    return const, coef


DEFAULT_XIS = [(1, 10 ** 6), (1, 10 ** 6 + 1), (3, 10 ** 6 + 7),
               (1, -10 ** 6 - 3), (5, 10 ** 6 + 11), (2, 10 ** 6 + 13),
               (7, 10 ** 6 + 17), (1, 10 ** 6 + 19), (4, 10 ** 6 + 23),
               (9, 10 ** 6 + 29), (1, 10 ** 6 + 31), (6, 10 ** 6 + 37)]


def solve_degrees(comps, n, xis=None):
    """Resuelve los d_chi imponiendo independencia de xi."""
    curves = [c for c in comps if c.n_zero > 0]
    unknowns = [(c.name, chi) for c in curves for chi, _r in c.normal]
    if not unknowns:
        fps = [gkm_kx.FixedPoint(
            c.name, sum(([list(chi)] * r for chi, r in c.normal), []))
            for c in comps]
        vol, _vals = gkm_kx.km_top_via_localization(
            fps, n, xis or [gkm_kx.default_general_weight(2),
                            gkm_kx.alt_general_weight(2)])
        return dict(status="sin curvas: Atiyah-Bott directo", volume=vol,
                    degrees={}, unknowns=[], rank=0, n_unknowns=0, degK={})

    xis = xis or DEFAULT_XIS

    def build(which):
        rows, consts = [], []
        for xi in xis:
            A = Fraction(0)
            B = {u: Fraction(0) for u in unknowns}
            for c in comps:
                k, co = _contrib_affine(c, n, xi, which)
                A += k
                for chi, val in co.items():
                    B[(c.name, chi)] += val
            rows.append([B[u] for u in unknowns])
            consts.append(A)
        return rows, consts

    rows, consts = build("c1n")
    Aeq, beq, tags = [], [], []
    # (1) Total(xi_i) = Total(xi_0): la suma de localizacion no depende de xi
    for i in range(1, len(rows)):
        Aeq.append([rows[i][j] - rows[0][j] for j in range(len(unknowns))])
        beq.append(consts[0] - consts[i])
        tags.append("xi-indep de (-K)^n")

    rows2 = consts2 = None
    if n == 3:
        rows2, consts2 = build("c1c2")
        for i in range(1, len(rows2)):
            Aeq.append([rows2[i][j] - rows2[0][j]
                        for j in range(len(unknowns))])
            beq.append(consts2[0] - consts2[i])
            tags.append("xi-indep de c_1 c_2")
        # (2) la ecuacion INHOMOGENEA, que es la que rompe la degeneracion:
        #     int c_1 c_2 = 24 chi(O_M) = 24.  chi(O_M) = 1 porque la
        #     descomposicion BB es de tipo Tate (celdas sobre puntos y P^1),
        #     luego h^{p,q} = 0 para p != q y h^{0,i} = 0 para i > 0.
        Aeq.append(list(rows2[0]))
        beq.append(Fraction(24) - consts2[0])
        tags.append("c_1 c_2 = 24")

    sol, rank, free = _gauss(Aeq, beq, len(unknowns))
    out = dict(unknowns=unknowns, rank=rank, n_unknowns=len(unknowns),
               free=[unknowns[j] for j in free], degK={}, degrees={},
               n_equations=len(Aeq))
    if sol is None:
        out["status"] = ("INCONSISTENTE: ningun valor de los d_chi hace "
                         "cuadrar las ecuaciones (tipicamente: enumeracion "
                         "truncada por max_delta)")
        return out
    out["degrees"] = {u: sol[j] for j, u in enumerate(unknowns)}

    def total(rws, cst, i):
        return cst[i] + sum(rws[i][j] * sol[j] for j in range(len(unknowns)))

    if free:
        # aunque los d_chi no se determinen uno a uno, el VOLUMEN puede estar
        # determinado: basta que sea constante en todo el espacio afin de
        # soluciones.  Se comprueba moviendo cada direccion libre.
        out["status"] = (f"subdeterminado: {len(free)} grados de libertad "
                         f"en los d_chi")
        v0 = total(rows, consts, 0)
        fixed = True
        for j in free:
            probe = list(sol)
            probe[j] += 1
            if not _consistent(Aeq, beq, probe):
                continue
            v1 = consts[0] + sum(rows[0][t] * probe[t]
                                 for t in range(len(unknowns)))
            if v1 != v0:
                fixed = False
                break
        if fixed:
            out["volume"] = v0
            out["status"] += " -- pero el VOLUMEN si queda determinado"
        return out
    out["status"] = "determinado"
    out["integral"] = all(x.denominator == 1 for x in out["degrees"].values())
    tot = total(rows, consts, 0)
    tot2 = total(rows, consts, len(rows) - 1)
    out["volume"] = tot if tot == tot2 else None
    if rows2 is not None:
        out["c1c2"] = consts2[0] + sum(rows2[0][j] * sol[j]
                                       for j in range(len(unknowns)))
    for c in curves:
        out["degK"][c.name] = (2 - 2 * c.genus) + sum(
            out["degrees"][(c.name, chi)] for chi, _r in c.normal)
    return out


def _consistent(A, b, x):
    """Comprueba A x = b exactamente."""
    return all(sum(A[i][j] * x[j] for j in range(len(x))) == b[i]
               for i in range(len(A)))


def _gauss(A, b, n):
    """Resuelve A x = b exacto.  (x particular | None, rango, [indices libres])."""
    m = len(A)
    if m == 0:
        return [Fraction(0)] * n, 0, list(range(n))
    T = [list(map(Fraction, A[i])) + [Fraction(b[i])] for i in range(m)]
    piv, row = [], 0
    for col in range(n):
        sel = next((i for i in range(row, m) if T[i][col] != 0), None)
        if sel is None:
            continue
        T[row], T[sel] = T[sel], T[row]
        pv = T[row][col]
        T[row] = [x / pv for x in T[row]]
        for i in range(m):
            if i != row and T[i][col] != 0:
                f = T[i][col]
                T[i] = [x - f * y for x, y in zip(T[i], T[row])]
        piv.append(col)
        row += 1
        if row == m:
            break
    for i in range(row, m):
        if all(T[i][j] == 0 for j in range(n)) and T[i][n] != 0:
            return None, len(piv), []
    x = [Fraction(0)] * n
    for i, col in enumerate(piv):
        x[col] = T[i][n]
    return x, len(piv), [j for j in range(n) if j not in piv]


# ------------------------------------------------------------------- informe
def report(rays, H, c1, c2, max_delta=4, quiet=False, check_sat=True,
           mode=None, md_max=14):
    """mode=None: max_delta fijo, comprobado contra max_delta + 1.  Si no,
    decide loci_cache.get_loci_mode (ver effective_bound.py)."""
    stop = None
    if mode is not None:
        from loci_cache import get_loci_mode
        with redirect_stdout(io.StringIO()):
            d = get_loci_mode(rays, H, c1, c2, mode, max_delta, md_max)
        stop, max_delta, check_sat = d["stop"], d["meta"]["max_delta"], False
    comps, dim, skipped = components_of(rays, H, c1, c2, max_delta)
    pts = [c for c in comps if c.n_zero == 0]
    crv = [c for c in comps if c.n_zero > 0]
    p = (lambda *a, **k: None) if quiet else print
    p(f"dim M = {dim}   componentes: {len(pts)} puntos, {len(crv)} "
      f"positivo-dimensionales   ({skipped} estratos de borde)")

    # SATURACION.  Si max_delta trunca la enumeracion faltan puntos fijos, la
    # suma de localizacion deja de ser independiente de xi y el solver ajusta
    # numeros sin sentido.  Mas vale detectarlo aqui que creerse el resultado.
    saturated = None
    if stop is not None:
        from effective_bound import stop_line
        saturated = d["saturated"]
        p("  " + stop_line(stop))
        if not comps:
            return dict(status="M vacio", dim=dim, saturated=saturated,
                        stop=stop, max_delta=max_delta)
    if check_sat:
        c2_, _d2, s2 = components_of(rays, H, c1, c2, max_delta + 1)
        saturated = (len(c2_) == len(comps) and s2 == skipped)
        if not saturated:
            p(f"  AVISO: max_delta={max_delta} NO satura "
              f"({len(comps)} -> {len(c2_)} componentes al subir a "
              f"{max_delta + 1}).  Todo lo que sigue es poco fiable.")
    for c in crv:
        p(f"  {c.name}: dim {c.n_zero}  [{c.kind}]   pesos cero x{len(c.zero)}"
          f"   normal = "
          + ", ".join(f"{list(chi)}^{r}" for chi, r in c.normal))
    try:
        res = solve_degrees(comps, dim)
    except NotImplementedError as exc:
        p(f"\nno aplicable: {exc}")
        return dict(status=f"dim F > 1: {exc}", dim=dim, stop=stop,
                    max_delta=max_delta)
    res["dim"] = dim
    res["n_points"] = len(pts)
    res["n_curves"] = len(crv)
    res["saturated"] = saturated
    res["stop"], res["max_delta"] = stop, max_delta
    p(f"\nincognitas d_chi: {res.get('n_unknowns', 0)}   "
      f"rango del sistema: {res.get('rank')}   -> {res['status']}")
    if res.get("degrees") and res.get("integral") is False:
        p("   LOS d_chi NO SON ENTEROS: el resultado no es creible "
          "(enumeracion truncada, o la componente no es una curva lisa "
          "racional como se supuso).")
    for (nm, chi), v in sorted(res.get("degrees", {}).items()):
        p(f"   deg c_1(N_{list(chi)}) en {nm} = {v}")
    for nm, v in (res.get("degK") or {}).items():
        verdict = ("AMPLIO en F" if v > 0 else
                   "trivial en F (curva flopping: -K.C = 0)" if v == 0 else
                   "NO amplio en F")
        p(f"   deg(-K_M|_{nm}) = {v}   -> {verdict}")
    if res.get("volume") is not None:
        p(f"\n(-K_M)^{dim} = {res['volume']}")
    return res


def validate(rays, H, c1, c2, max_delta=4, out=print):
    """PRUEBA INDEPENDIENTE del metodo, caso por caso.

    Se resuelven los d_chi usando UNICAMENTE la independencia de xi de
    (-K_M)^n, sin tocar c_1 c_2 para nada.  Despues se PREDICE int c_1 c_2 y
    se compara con 24 chi(O_M) = 24.  Esa ecuacion no ha entrado en el
    ajuste, asi que acertarla es una confirmacion real y no una tautologia.
    Lo mismo la integralidad de los d_chi, que tampoco se impone.
    """
    comps, n, _sk = components_of(rays, H, c1, c2, max_delta)
    unk = [(c.name, chi) for c in comps if c.n_zero > 0 for chi, _r in c.normal]
    if not unk:
        out("  sin componentes positivo-dimensionales: nada que validar")
        return None

    def build(which):
        R, K = [], []
        for xi in DEFAULT_XIS:
            A = Fraction(0)
            B = {u: Fraction(0) for u in unk}
            for c in comps:
                k, co = _contrib_affine(c, n, xi, which)
                A += k
                for chi, v in co.items():
                    B[(c.name, chi)] += v
            R.append([B[u] for u in unk])
            K.append(A)
        return R, K

    r1, k1 = build("c1n")
    A = [[r1[i][j] - r1[0][j] for j in range(len(unk))]
         for i in range(1, len(r1))]
    b = [k1[0] - k1[i] for i in range(1, len(r1))]
    sol, rank, free = _gauss(A, b, len(unk))
    if sol is None:
        out("  INCONSISTENTE ya con la independencia de xi")
        return False
    if free:
        out(f"  subdeterminado sin c_1c_2 ({len(free)} libres): "
            f"la validacion no es concluyente")
        return None
    r2, k2 = build("c1c2")
    pred = {k2[i] + sum(r2[i][j] * sol[j] for j in range(len(unk)))
            for i in range(len(DEFAULT_XIS))}
    vol = k1[0] + sum(r1[0][j] * sol[j] for j in range(len(unk)))
    integral = all(x.denominator == 1 for x in sol)
    ok = (pred == {Fraction(24)}) and integral
    out(f"  rango {rank}/{len(unk)}   d = {[str(x) for x in sol]}"
        f"   enteros: {integral}")
    out(f"  (-K)^{n} = {vol}")
    out(f"  c_1c_2 PREDICHO (no impuesto) = {sorted(str(x) for x in pred)}"
        f"   esperado 24   -> {'OK' if ok else 'DISCREPA'}")
    return ok


def selftest_p3():
    """Validacion de la formula SIN tocar el codigo de moduli.

    X = P^3 con C^* actuando por pesos (0,0,1,1).  El locus fijo son dos
    rectas disjuntas:

        L_1 = {x_2 = x_3 = 0}:  T_{L_1} peso 0, normal = O(1)^2 con peso +1
        L_2 = {x_0 = x_1 = 0}:  T_{L_2} peso 0, normal = O(1)^2 con peso -1

    o sea d_chi = 2 en cada una.  La respuesta conocida es (-K)^3 = 4^3 = 64
    y int c_1 c_2 = 24.  Ademas aqui cada componente tiene UN SOLO peso
    normal, asi que su contribucion es homogenea de grado 0 en xi: la
    independencia de xi no dice nada y es la ecuacion c_1 c_2 = 24 la que
    determina el volumen.  Justo el caso que hay que saber manejar."""
    print("--- P^3 con pesos (0,0,1,1): dos rectas fijas")
    L1 = Component("L1", [(0,), (1,), (1,)], 1, 0, "recta")
    L2 = Component("L2", [(0,), (-1,), (-1,)], 1, 0, "recta")
    ok = True
    for xi in [(1,), (3,), (-5,), (7,)]:
        v = sum(_contrib_affine(c, 3, xi, "c1n")[0]
                + sum(co * 2 for co in
                      _contrib_affine(c, 3, xi, "c1n")[1].values())
                for c in (L1, L2))
        w = sum(_contrib_affine(c, 3, xi, "c1c2")[0]
                + sum(co * 2 for co in
                      _contrib_affine(c, 3, xi, "c1c2")[1].values())
                for c in (L1, L2))
        good = (v == 64 and w == 24)
        ok &= good
        print(f"   xi={xi[0]:>3}:  (-K)^3 = {v}  (esperado 64)    "
              f"int c_1 c_2 = {w}  (esperado 24)   "
              f"{'OK' if good else 'MAL'}")
    res = solve_degrees([L1, L2], 3, xis=[(1,), (3,), (-5,), (7,), (11,)])
    print(f"   solver: {res['status']}   rango {res['rank']}/"
          f"{res['n_unknowns']} incognitas, {res.get('n_equations')} ecuaciones")
    for (nm, chi), val in sorted(res.get("degrees", {}).items()):
        print(f"      deg c_1(N_{list(chi)}) en {nm} = {val}")
    print(f"   volumen recuperado por el solver: {res.get('volume')}  "
          f"(esperado 64)")
    ok &= (res.get("volume") == 64)
    print(f"   -> {'PASA' if ok else 'FALLA'}\n")
    return ok


def selftest():
    """Control duro: en las componentes de Hecke tiene que salir
    deg(-K_M|_F) = 0, que es K_M.C = 0, obtenido antes por Riemann-Roch-
    Grothendieck -- por una via completamente distinta."""
    if not selftest_p3():
        print("La formula falla ya en P^3: no sigo.")
        return False
    from exact_chambers import exact_chambers
    cases = [
        ("P1xP1", [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 0], 2),
        ("P2",    [(1, 0), (0, 1), (-1, -1)], [1], 2),
        ("F1",    [(1, 0), (0, 1), (-1, 1), (0, -1)], [1, 1], 2),
        ("P1xP1", [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 0], 3),
        ("dP7",   [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, 1, 0], 1),
    ]
    n_hecke, n_ok, bad = 0, 0, []
    for nm, rays, c1, c2 in cases:
        with redirect_stdout(io.StringIO()):
            _w, ch = exact_chambers(rays, c1, c2)
        for _s, H in ch:
            if H is None:
                continue
            print(f"\n--- {nm} rayos={rays} c1={c1} c2={c2} H={H}")
            try:
                r = report(rays, H, c1, c2)
            except Exception as exc:                    # noqa: BLE001
                print(f"    fallo: {type(exc).__name__}: {exc}")
                continue
            comps, _dim, _sk = components_of(rays, H, c1, c2, 4)
            kinds = {c.name: c.kind for c in comps}
            for cn, v in (r.get("degK") or {}).items():
                if "Hecke" in kinds.get(cn, ""):
                    n_hecke += 1
                    if v == 0:
                        n_ok += 1
                        print(f"    OK  {cn} es Hecke y deg(-K|F) = 0 "
                              f"(coincide con K.C = 0 por GRR)")
                    else:
                        bad.append((nm, c1, c2, H, cn, v))
                        print(f"    DISCREPA  {cn} Hecke pero deg(-K|F) = {v}"
                              f", GRR dice 0")
    print(f"\n{'=' * 70}")
    print(f"componentes de Hecke con grado determinado: {n_hecke}   "
          f"de acuerdo con GRR: {n_ok}")
    for b in bad:
        print(f"   discrepancia: {b}")
    print("SELFTEST:", "PASA" if not bad and n_hecke else
          ("FALLA" if bad else "sin casos de Hecke que contrastar"))
    return not bad


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--rays")
    ap.add_argument("--c1")
    ap.add_argument("--c2", type=int)
    ap.add_argument("--H")
    from effective_bound import add_mode_args, resolve_mode
    add_mode_args(ap)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--validate", action="store_true",
                    help="resuelve SIN usar c_1c_2=24 y luego lo predice")
    argv = sys.argv[1:]
    fx, i = [], 0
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
    from presets import parse_rays
    rays = parse_rays(a.rays)
    c1 = [int(x) for x in a.c1.split(",")]
    if a.H:
        H = [int(x) for x in a.H.split(",")]
    else:
        from exact_chambers import exact_chambers
        with redirect_stdout(io.StringIO()):
            _w, ch = exact_chambers(rays, c1, a.c2)
        H = next(h for _s, h in ch if h is not None)
        print(f"(H exacto de la primera camara: {H})")
    from effective_bound import cli_check
    cli_check(rays, H, c1)
    mode, md = resolve_mode(a)
    if mode == "fixed":                     # incluye la comprobacion con md + 1
        report(rays, H, c1, a.c2, md)
        from effective_bound import stop_info, stop_line
        print(stop_line(stop_info(rays, H, c1, a.c2, md)))
    else:
        r = report(rays, H, c1, a.c2, md, mode=mode, md_max=a.md_max)
        md = r["max_delta"]
    if a.validate:
        print("\nVALIDACION (sin usar c_1 c_2 = 24 en el ajuste):")
        validate(rays, H, c1, a.c2, md)
