"""
fingerprints.py -- la FINGERPRINT equivariante de cada componente conexa del
locus fijo, y el grafo que inducen.

QUE ES UNA FINGERPRINT

Para una superficie torica lisa X con e rayos D_rho, el grupo de Grothendieck
equivariante K_T(X) esta generado por fibrados de linea.  Se toma la familia

    L  en  { O,  O(D_0), ..., O(D_{e-1}),  O(D_{rho1} + D_{rho2}) }

que son e + 2 fibrados (el par extra por defecto es rho1 = 0, rho2 = 1, los dos
primeros rayos, que tras la normalizacion GL_2(Z) generan el primer cono
maximal).  La FINGERPRINT de un haz fijo E es la tupla

    fp(E) = ( chi_T(X, E (x) L) )_L            -- e + 2 polinomios de Laurent

donde cada chi_T se calcula por LOCALIZACION, igual que para Ext^1: en cada
punto fijo p_sigma se toma la T-representacion del haz y se divide por
prod_i (1 - t^{-u_i}), con u_1, u_2 la base dual del cono sigma:

    chi_T(X, F) = sum_sigma  E_sigma(t) / prod_i (1 - t^{-u_i})

Esta implementado en lambda_bundles.chi_T; aqui solo se ensambla la tupla.

EL GRAFO

Un vertice por COMPONENTE CONEXA del locus fijo (no por estrato: los estratos
de borde viven en la clausura de su generico y no son componentes aparte).  La
fingerprint es localmente constante en una componente, asi que se evalua en su
estrato generico.

Hay arista entre p y q si existe un peso alpha de la representacion tangente
tal que las fingerprints "difieren solo por un multiplo de alpha".  Esa frase
admite tres lecturas que NO son equivalentes, asi que se calculan las tres:

  A  K-TEORIA:      chi_p(L) chi_q(L') == chi_p(L') chi_q(L) mod (1-e^alpha)
                    para todo par L, L' -- la forma INVARIANTE DE GAUGE de
                    "(1 - e^alpha) divide chi_p(L) - chi_q(L)".
                    Es la condicion GKM en K-teoria equivariante: si p y q
                    estan unidos por una P^1 invariante de peso alpha,
                    K_T(P^1) = {(f,g) : f = g mod (1 - e^alpha)}.

  B  MOMENTOS:      mu_p(L) - mu_q(L)  en  Z.alpha  para todo L, donde
                    mu(chi) = sum_m c_m * m  es el primer momento, que es el
                    peso de det H^*(X, E (x) L).  Es la condicion GKM para los
                    fibrados de linea lambda(L).

  C  SOPORTE:       chi_p(L) - chi_q(L)  solo involucra caracteres de Z.alpha.

Los tres criterios no son comparables entre si en general.

Las tres condiciones son simetricas en alpha <-> -alpha  (porque
1 - e^{-alpha} = -e^{-alpha}(1 - e^alpha) genera el mismo ideal, y
Z.alpha = Z.(-alpha)), asi que da igual pedir alpha en ambos tangentes o alpha
en uno y -alpha en el otro.  Se toman los alpha de la interseccion.

    python fingerprints.py --rays "(1,0),(0,1),(-1,0),(-1,-1),(0,-1)" --c1 0,1,0 --c2 1 --H 2,3,2
    python fingerprints.py --preset "dP7 = Bl_2 P2" --graph
"""
import argparse
import io
import os
import sys
from contextlib import redirect_stdout
from datetime import datetime
from fractions import Fraction
from itertools import combinations
from math import gcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

INK, GREEN, RUST, BLUE, GREY, PALE = ("#171a21", "#0d6e5c", "#a93f2b",
                                      "#35418c", "#4d5666", "#e8eaf4")


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# ===========================================================================
#  los e + 2 fibrados de linea
# ===========================================================================
def twist_family(e, extra=(0, 1)):
    """[(nombre, vector a con D = sum a_rho D_rho)] -- e + 2 entradas."""
    fam = [("O", [0] * e)]
    for i in range(e):
        a = [0] * e
        a[i] = 1
        fam.append((f"O(D{i})", a))
    a = [0] * e
    a[extra[0]] += 1
    a[extra[1]] += 1
    fam.append((f"O(D{extra[0]}+D{extra[1]})", a))
    return fam


def fingerprint(rays, entry, family):
    """fp(E) = tupla de chi_T(X, E (x) L), uno por fibrado de la familia."""
    from lambda_bundles import chi_T, sheaf_m_dicts
    md = sheaf_m_dicts(entry)
    return [(nm, chi_T(rays, md, a)) for nm, a in family]


# ===========================================================================
#  los tres tests de arista
# ===========================================================================
def _primitive2(v):
    g = gcd(abs(int(v[0])), abs(int(v[1])))
    if g == 0:
        return (0, 0), 0
    return (int(v[0]) // g, int(v[1]) // g), g


def divisible_by_1_minus_e(P, alpha):
    """?Divide (1 - e^alpha) al polinomio P de Z[M]?

    Con alpha = k * alpha0 y alpha0 primitivo, se eligen coordenadas con
    alpha0 = (1,0): P = sum_t y^t P_t(x) y hace falta (1 - x^k) | P_t para
    todo t.  Modulo (1 - x^k) se tiene x^k = 1, luego basta agrupar los
    exponentes s por su resto mod k y pedir que cada clase sume cero.

    El 'coset' t de un monomio m es el determinante  alpha0_x m_y - alpha0_y m_x
    (constante exactamente en m + Z.alpha0), y la coordenada s a lo largo de
    alpha0 se obtiene proyectando con una base complementaria.
    """
    a0, k = _primitive2(alpha)
    if k == 0:
        return all(c == 0 for c in P.values())
    ax, ay = a0
    # base complementaria: (bx, by) con  ax*by - ay*bx = 1
    g = gcd(abs(ax), abs(ay))
    if g != 1:
        raise ValueError("alpha0 no es primitivo")
    # Bezout:  ax * u + ay * v = 1
    old_r, r = ax, ay
    old_s, s_ = 1, 0
    old_t, t_ = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s_ = s_, old_s - q * s_
        old_t, t_ = t_, old_t - q * t_
    u, v = old_s, old_t                      # ax*u + ay*v = gcd = +-1
    if old_r < 0:
        u, v = -u, -v
    # m = s * a0 + t * b  con  s = u*m_x + v*m_y,  t = ax*m_y - ay*m_x
    buckets = {}
    for (mx, my), c in P.items():
        s = u * mx + v * my
        t = ax * my - ay * mx
        buckets[(t, s % k)] = buckets.get((t, s % k), 0) + c
    return all(c == 0 for c in buckets.values())


def first_moment_vec(P):
    """mu(P) = sum_m c_m * m   en M = Z^2."""
    return (sum(c * m[0] for m, c in P.items()),
            sum(c * m[1] for m, c in P.items()))


def is_multiple_of(v, alpha):
    """?Es v = n * alpha con n entero?  Devuelve n o None."""
    ax, ay = alpha
    if ax == 0 and ay == 0:
        return 0 if v == (0, 0) else None
    if ax * v[1] - ay * v[0] != 0:
        return None                          # ni siquiera paralelo
    if ax != 0:
        q = Fraction(v[0], ax)
    else:
        q = Fraction(v[1], ay)
    return int(q) if q.denominator == 1 else None


def supported_on_line(P, alpha):
    """?Todo monomio de P esta en Z.alpha?"""
    a0, _ = _primitive2(alpha)
    ax, ay = a0
    for (mx, my), c in P.items():
        if c == 0:
            continue
        if ax * my - ay * mx != 0:
            return False
    return True


def poly_sub(A, B):
    out = dict(A)
    for m, c in B.items():
        out[m] = out.get(m, 0) - c
    return {m: c for m, c in out.items() if c != 0}


def poly_shift(P, delta):
    """Multiplicar por el caracter e^delta."""
    return {(m[0] + delta[0], m[1] + delta[1]): c for m, c in P.items()}


def edge_test_gauge(fpA, fpB, alpha):
    """Criterio A con el GAUGE del haz universal tenido en cuenta.

    El haz universal E solo esta definido salvo torcer por un fibrado de linea
    de M, asi que chi_p(L) solo esta definido salvo multiplicar por un
    caracter e^{nu_p} que depende del punto.  La congruencia GKM invariante de
    gauge es entonces

        chi_p(L)  ==  e^delta * chi_q(L)   (mod 1 - e^alpha)   para TODO L

    con un MISMO delta para toda la familia de twists.  Como e^alpha == 1
    modulo (1 - e^alpha), delta solo importa modulo Z.alpha.

    Los delta candidatos se toman como diferencias de exponentes del primer
    twist (si la congruencia vale, los soportes han de alinearse), que es un
    conjunto finito y pequeno.  Devuelve (ok, delta) o (False, None).
    """
    if not fpA:
        return False, None
    # El rango de busqueda de delta se deriva del DATO: el mayor exponente que
    # aparece en cualquiera de las dos fingerprints, con margen.  Usar solo las
    # diferencias de exponentes del primer twist es INSUFICIENTE -- la
    # congruencia puede cumplirse con cancelaciones modulo (1 - e^alpha) y el
    # delta correcto cae fuera de ese conjunto.  (Lo detecto al ver un punto
    # fijo con n_+ = 1 que salia aislado: su celda BB es A^1, luego su clausura
    # es una curva invariante con DOS puntos fijos y la arista tenia que
    # existir.)
    span = 1
    for (_n, P) in fpA + fpB:
        for (mx, my) in P:
            span = max(span, abs(mx), abs(my))
    B = 2 * span + 2
    cands = [(dx, dy) for dx in range(-B, B + 1) for dy in range(-B, B + 1)]
    cands.sort(key=lambda d: (abs(d[0]) + abs(d[1]), d))
    for delta in cands:
        ok = True
        for (_na, PA), (_nb, PB) in zip(fpA, fpB):
            if not divisible_by_1_minus_e(poly_sub(PA, poly_shift(PB, delta)),
                                          alpha):
                ok = False
                break
        if ok:
            return True, delta
    return False, None


def poly_mul(A, B):
    out = {}
    for ma, ca in A.items():
        for mb, cb in B.items():
            k = (ma[0] + mb[0], ma[1] + mb[1])
            out[k] = out.get(k, 0) + ca * cb
    return {m: c for m, c in out.items() if c != 0}


def edge_test_cross(fpA, fpB, alpha):
    """Criterio A en su forma INVARIANTE DE GAUGE.

        chi_p(L) chi_q(L')  ==  chi_p(L') chi_q(L)   (mod 1 - e^alpha)

    para todo par L, L' de la familia de twists.

    POR QUE ESTA FORMA.  El haz universal solo esta definido salvo torcer por
    un fibrado de linea de M, luego chi_p(L) solo esta definido salvo
    multiplicar por un caracter e^{nu_p} que depende del punto y es el MISMO
    para toda la familia.  Al torcer, los dos lados de arriba se multiplican
    ambos por e^{nu_p + nu_q}: la condicion no cambia.

    Ademas, y esto es lo que obliga a usarla: la normalizacion de los datos de
    Klyachko (A_0 = A_1 = 0) se hace en cada estrato POR SEPARADO, asi que las
    linealizaciones NO son las inducidas por un haz universal global.  Si lo
    fueran, el gauge seria nu_p - nu_q en Z.alpha (los pesos de un fibrado
    equivariante sobre la P^1 invariante difieren en un multiplo de alpha), y
    entonces e^delta == 1 modulo (1 - e^alpha) y bastaria la forma simple
    chi_p == chi_q.  Se comprobo que NO es el caso: los delta que aparecen son
    (0,+-1), (-1,0), que no estan en Z.alpha.

    Se deduce de la forma simple, asi que sigue siendo NECESARIA para que haya
    arista.  Reproduce el grafo GKM exacto, con todos los grados iguales a
    dim M, en P^3, en dP7/dim2 y en V_7/dim3.
    """
    n = len(fpA)
    for i in range(n):
        for j in range(i + 1, n):
            lhs = poly_mul(fpA[i][1], fpB[j][1])
            rhs = poly_mul(fpA[j][1], fpB[i][1])
            if not divisible_by_1_minus_e(poly_sub(lhs, rhs), alpha):
                return False
    return True


def edge_tests(fpA, fpB, alpha):
    """(A, B, C) para un alpha concreto, sobre TODA la familia de twists."""
    okA = okB = okC = True
    for (nmA, PA), (nmB, PB) in zip(fpA, fpB):
        D = poly_sub(PA, PB)
        if okA and not divisible_by_1_minus_e(D, alpha):
            okA = False
        if okB and is_multiple_of(
                (first_moment_vec(PA)[0] - first_moment_vec(PB)[0],
                 first_moment_vec(PA)[1] - first_moment_vec(PB)[1]),
                alpha) is None:
            okB = False
        if okC and not supported_on_line(D, alpha):
            okC = False
        if not (okA or okB or okC):
            break
    return okA, okB, okC


# ===========================================================================
#  componentes + fingerprints + grafo
# ===========================================================================
def build(rays, H, c1, c2, max_delta=4, extra=(0, 1)):
    from loci_cache import get_loci
    from toric_cert import component_structure

    d = quiet(get_loci, rays, H, c1, c2, max_delta, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    cs = component_structure(rays, H, loci)
    fam = twist_family(len(rays), extra)

    # un vertice por COMPONENTE CONEXA: los puntos aislados y el estrato
    # generico de cada componente de dimension positiva.  Los de borde no.
    verts = []
    n_pt = 0
    for i, (en, r) in enumerate(zip(loci, cs["roles"])):
        if r["role"] == "borde":
            continue
        w = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                w.extend([tuple(int(x) for x in kk)] * m)
        if r["role"] == "generico":
            lab = r.get("comp") or f"F?"
        else:
            n_pt += 1
            lab = f"p{n_pt}"          # numeracion propia de los puntos
        verts.append(dict(
            idx=i, role=r["role"], label=lab,
            n_plus=en["n_plus"], n_zero=en["n_zero"],
            weights=w,
            nonzero_weights=[x for x in w if x != (0, 0)],
            fp=fingerprint(rays, en, fam)))
    return dict(dimM=d["exp_dim"], loci=loci, cs=cs, family=fam,
                vertices=verts)


def graph_edges(verts):
    """Aristas por cada uno de los tres criterios."""
    EA, EB, EC = [], [], []
    for i, j in combinations(range(len(verts)), 2):
        p, q = verts[i], verts[j]
        wp = set(p["nonzero_weights"])
        wq = set(q["nonzero_weights"])
        # las tres condiciones son simetricas en alpha <-> -alpha, asi que da
        # igual pedir alpha en ambos o alpha en uno y -alpha en el otro
        cands = sorted(wp & (wq | {(-a, -b) for a, b in wq}))
        hitA, hitB, hitC = [], [], []
        for al in cands:
            _a0, b_, c_ = edge_tests(p["fp"], q["fp"], al)
            # A se evalua en su forma INVARIANTE DE GAUGE: la normalizacion de
            # Klyachko es por estrato y no viene de un haz universal global,
            # asi que la forma simple chi_p == chi_q es demasiado estricta y
            # buscar el caracter e^delta a mano es demasiado permisivo.
            a_ = edge_test_cross(p["fp"], q["fp"], al)
            if a_:
                hitA.append(al)
            if b_:
                hitB.append(al)
            if c_:
                hitC.append(al)
        if hitA:
            EA.append((i, j, hitA))
        if hitB:
            EB.append((i, j, hitB))
        if hitC:
            EC.append((i, j, hitC))
    return EA, EB, EC


def fmt_poly(P, maxterms=6):
    it = sorted(P.items())
    s = " + ".join(f"{c}*e^{list(m)}" for m, c in it[:maxterms])
    if len(it) > maxterms:
        s += f" + ... ({len(it)} terminos)"
    return s or "0"


# ===========================================================================
#  dibujo
# ===========================================================================
def draw(path, rays, c1, c2, data, EA, EB=None, EC=None):
    """Solo el criterio A: el grafo a la izquierda y la lista de aristas a la
    derecha, para que ninguna etiqueta quede ambigua.

    B (primeros momentos) y C (soporte en Z.alpha) se descartaron: B no
    reproduce el grafo GKM en los ejemplos, y C sale practicamente vacio en
    todos los casos."""
    import math
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    verts = data["vertices"]
    n = len(verts)

    # orden en el circulo: recorrido en anchura del grafo, para que los
    # vecinos queden contiguos y bajen los cruces
    adj = {i: set() for i in range(n)}
    for (i, j, _al) in EA:
        adj[i].add(j)
        adj[j].add(i)
    order, seen = [], set()
    for start in sorted(range(n), key=lambda v: -len(adj[v])):
        if start in seen:
            continue
        queue = [start]
        while queue:
            v = queue.pop(0)
            if v in seen:
                continue
            seen.add(v)
            order.append(v)
            queue.extend(sorted(adj[v] - seen, key=lambda w: -len(adj[w])))
    slot = {v: k for k, v in enumerate(order)}

    fig = plt.figure(figsize=(14.5, 7.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.04)
    ax = fig.add_subplot(gs[0, 0])

    pos = ({i: (math.cos(2 * math.pi * slot[i] / n - math.pi / 2),
                math.sin(2 * math.pi * slot[i] / n - math.pi / 2))
            for i in range(n)} if n > 1 else {0: (0, 0)})

    cmap = plt.get_cmap("tab20")
    for k, (i, j, als) in enumerate(EA):
        xa, ya = pos[i]
        xb, yb = pos[j]
        col = cmap(k % 20)
        # arista curvada: separa las que comparten extremos
        mx, my = (xa + xb) / 2, (ya + yb) / 2
        nx, ny = -(yb - ya), (xb - xa)
        nn = math.hypot(nx, ny) or 1.0
        bow = 0.10 * ((k % 3) - 1)
        cx, cy = mx + bow * nx / nn, my + bow * ny / nn
        ts = [t / 24 for t in range(25)]
        xs = [(1 - t) ** 2 * xa + 2 * (1 - t) * t * cx + t ** 2 * xb for t in ts]
        ys = [(1 - t) ** 2 * ya + 2 * (1 - t) * t * cy + t ** 2 * yb for t in ts]
        ax.plot(xs, ys, color=col, lw=2.0, alpha=.85, zorder=1)
        ax.text(xs[5], ys[5], "e" + str(k + 1), fontsize=6.6, color=col,
                zorder=4, ha="center", va="center",
                bbox=dict(fc="white", ec=col, lw=.5, alpha=.95, pad=.3))

    for i, v in enumerate(verts):
        x, y = pos[i]
        ec = RUST if v["n_zero"] > 0 else GREEN
        lw = 2.8 if v["n_zero"] > 0 else 1.6
        ax.scatter([x], [y], s=1000, color=PALE, ec=ec, lw=lw, zorder=5)
        ax.text(x, y, v["label"] + chr(10) + "n+=" + str(v["n_plus"]),
                fontsize=8.5, ha="center", va="center", color=INK,
                zorder=6, weight="bold")
    ax.set_xlim(-1.4, 1.4)
    ax.set_ylim(-1.4, 1.4)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("criterio A   (" + str(len(EA)) + " aristas)" + chr(10)
                 + "rojo = componente de dimension positiva", fontsize=10)

    axT = fig.add_subplot(gs[0, 1])
    axT.axis("off")
    lines = ["COMPONENTES"]
    for v in verts:
        kind = ("curva" if v["n_zero"] == 1 else
                ("dim " + str(v["n_zero"])) if v["n_zero"] > 1 else "punto")
        lines.append("  {:<4} {:<6} n+={}  pesos {}".format(
            v["label"], kind, v["n_plus"], [list(w) for w in v["weights"]]))
    lines.append("")
    lines.append("ARISTAS   (alpha = peso tangente comun)")
    for k, (i, j, als) in enumerate(EA):
        lines.append("  e{:<3} {:>4} -- {:<4}  alpha = {}".format(
            k + 1, verts[i]["label"], verts[j]["label"],
            ", ".join(str(list(x)) for x in als)))
    deg = {v["label"]: 0 for v in verts}
    for (i, j, _a) in EA:
        deg[verts[i]["label"]] += 1
        deg[verts[j]["label"]] += 1
    lines.append("")
    lines.append("GRADOS   " + ", ".join(
        "{}:{}".format(k, d) for k, d in deg.items()))
    lines.append("  (en un espacio GKM honesto todos serian "
                 + str(data["dimM"]) + " = dim M)")
    axT.text(0, 1, chr(10).join(lines), va="top", ha="left", fontsize=7.6,
             family="monospace", color=INK, transform=axT.transAxes,
             linespacing=1.5)

    fig.suptitle("M(r=2, c1=" + str(c1) + ", c2=" + str(c2) + ") sobre "
                 + str(len(rays)) + " rayos   -   dim M = "
                 + str(data["dimM"]) + ",  " + str(n)
                 + " componentes conexas,  " + str(len(data["family"]))
                 + " twists", fontsize=11, y=.98)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return os.path.abspath(path)


def main():
    # la consola de Windows suele ser cp1252: que no reviente por un
    # caracter no representable
    try:
        sys.stdout.reconfigure(encoding='utf-8', errors='replace')
    except Exception:                                     # noqa: BLE001
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--rays")
    ap.add_argument("--c1")
    ap.add_argument("--c2", type=int)
    ap.add_argument("--H")
    ap.add_argument("--preset")
    ap.add_argument("--max-delta", type=int, default=4)
    ap.add_argument("--extra", default="0,1",
                    help="el par rho1,rho2 del twist extra O(D_i+D_j)")
    ap.add_argument("--graph", action="store_true", help="dibujar el grafo")
    ap.add_argument("--out", default=None)
    ap.add_argument("--full", action="store_true",
                    help="imprimir los polinomios completos")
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

    from presets import PRESETS, parse_rays
    if a.preset:
        p = PRESETS[a.preset]
        rays = parse_rays(p["rays"])
        c1 = [int(x) for x in p["c1"].split(",")]
        c2 = int(p["c2"])
        H = [int(x) for x in p["H"].split(",")]
    else:
        rays = parse_rays(a.rays)
        c1 = [int(x) for x in a.c1.split(",")]
        c2 = a.c2
        H = [int(x) for x in a.H.split(",")]
    extra = tuple(int(x) for x in a.extra.split(","))

    data = build(rays, H, c1, c2, a.max_delta, extra)
    verts = data["vertices"]
    print(f"dim M = {data['dimM']}   componentes conexas = {len(verts)}"
          f"   ({data['cs']['n_isolated']} puntos aislados"
          f" + {data['cs']['n_components']} de dim > 0,"
          f" {data['cs']['n_boundary']} estratos de borde)")
    print(f"familia de twists ({len(data['family'])}): "
          f"{', '.join(nm for nm, _ in data['family'])}")
    print()
    for v in verts:
        print(f"  {v['label']}  (estrato #{v['idx']+1})  "
              f"n+={v['n_plus']} n0={v['n_zero']}  "
              f"pesos tangentes {v['weights']}")
        for nm, P in v["fp"]:
            rk = sum(P.values())
            mu = first_moment_vec(P)
            if a.full:
                print(f"      {nm:16s} rk={rk:<4} mu={mu}   {fmt_poly(P, 99)}")
            else:
                print(f"      {nm:16s} rk={rk:<4} mu={mu}   {fmt_poly(P)}")
        print()

    EA, EB, EC = graph_edges(verts)
    print("ARISTAS")
    print(f"  A  (1-e^a) divide chi_p-chi_q : {len(EA)}")
    print(f"  B  mu_p-mu_q en Z.a           : {len(EB)}")
    print(f"  C  chi_p-chi_q soport. en Z.a : {len(EC)}")
    setA = {(i, j) for i, j, _ in EA}
    setB = {(i, j) for i, j, _ in EB}
    setC = {(i, j) for i, j, _ in EC}
    print(f"  |A \\ B| = {len(setA - setB)}   |B \\ A| = {len(setB - setA)}   |C \\ A| = {len(setC - setA)}"
          f"   |A \\ C| = {len(setA - setC)}")
    for lbl, E in (("A", EA), ("B", EB), ("C", EC)):
        print(f"\n  {lbl}:")
        for (i, j, als) in E:
            print(f"     {verts[i]['label']} -- {verts[j]['label']}   "
                  f"alpha en {[list(x) for x in als]}")

    if a.graph:
        out = a.out
        if out is None:
            d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "plots")
            os.makedirs(d, exist_ok=True)
            tag = (f"{len(rays)}rays_c1-{'_'.join(map(str, c1))}_c2{c2}"
                   f"_{datetime.now():%Y%m%d-%H%M%S}")
            out = os.path.join(d, f"fingerprints_{tag}.png")
        print(f"\nescrito {draw(out, rays, c1, c2, data, EA, EB, EC)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
