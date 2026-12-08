"""
gkm_iso_check.py -- decide si dos grafos GKM (V, E, alpha) son ISOMORFOS,
IGNORANDO LA CONEXION.

Un isomorfismo de grafos GKM es una biyeccion de vertices  sigma: V1 -> V2
que lleva aristas en aristas y para la cual existe UN SOLO  A en GL_2(Z)  con

        alpha_2( sigma(e) )  =  +- A . alpha_1(e)      para toda arista e

(el signo es libre por arista porque la arista no esta orientada: el peso de
una P^1 invariante esta definido salvo signo segun cual extremo se mire).

Busqueda COMPLETA: se recorren las 6! biyecciones; para cada una que sea
isomorfismo de grafos se despeja A a partir de dos aristas de peso
independiente (4 combinaciones de signo) y se verifica en TODAS las aristas.
No hay cajas de busqueda ni heuristicas.

    python gkm_iso_check.py
"""
import sys
from fractions import Fraction
from itertools import permutations


# ----------------------------------------------------------------- utilidades
def norm_sign(w):
    """Representante canonico de +-w: primera coordenada no nula > 0."""
    for c in w:
        if c != 0:
            return tuple(w) if c > 0 else tuple(-x for x in w)
    return tuple(w)


def solve_A(u1, u2, t1, t2):
    """A con A.u1 = t1 y A.u2 = t2, si es entera y |det| = 1; si no, None."""
    det = u1[0] * u2[1] - u2[0] * u1[1]
    if det == 0:
        return None
    a11 = Fraction(t1[0] * u2[1] - t2[0] * u1[1], det)
    a12 = Fraction(-t1[0] * u2[0] + t2[0] * u1[0], det)
    a21 = Fraction(t1[1] * u2[1] - t2[1] * u1[1], det)
    a22 = Fraction(-t1[1] * u2[0] + t2[1] * u1[0], det)
    for x in (a11, a12, a21, a22):
        if x.denominator != 1:
            return None
    A = ((int(a11), int(a12)), (int(a21), int(a22)))
    if abs(A[0][0] * A[1][1] - A[0][1] * A[1][0]) != 1:
        return None
    return A


def apply_A(A, w):
    return (A[0][0] * w[0] + A[0][1] * w[1], A[1][0] * w[0] + A[1][1] * w[1])


def adjacency(n, edges):
    adj = {i: set() for i in range(n)}
    for (i, j), _w in edges:
        adj[i].add(j)
        adj[j].add(i)
    return adj


def is_bipartite(n, edges):
    adj = adjacency(n, edges)
    col = {}
    for s in range(n):
        if s in col:
            continue
        col[s] = 0
        st = [s]
        while st:
            v = st.pop()
            for w in adj[v]:
                if w not in col:
                    col[w] = 1 - col[v]
                    st.append(w)
                elif col[w] == col[v]:
                    return None
    return (sorted(v for v in col if col[v] == 0),
            sorted(v for v in col if col[v] == 1))


def triangles(n, edges):
    adj = adjacency(n, edges)
    t = 0
    for a in range(n):
        for b in adj[a]:
            if b <= a:
                continue
            for c in adj[a] & adj[b]:
                if c > b:
                    t += 1
    return t


def gkm_isomorphisms(n, E1, E2, stop_at_first=True):
    """E1, E2: listas [((i,j), peso)].  Devuelve lista de (sigma, A)."""
    if len(E1) != len(E2):
        return []
    set2 = {frozenset(p): w for p, w in E2}
    out = []
    for sg in permutations(range(n)):
        img = []
        ok = True
        for (i, j), w in E1:
            k = frozenset((sg[i], sg[j]))
            if k not in set2:
                ok = False
                break
            img.append((w, set2[k]))
        if not ok:
            continue
        # despejar A con dos aristas de peso independiente
        base = None
        for a in range(len(img)):
            for b in range(a + 1, len(img)):
                u1, u2 = img[a][0], img[b][0]
                if u1[0] * u2[1] - u2[0] * u1[1] != 0:
                    base = (a, b)
                    break
            if base:
                break
        if base is None:
            continue
        a, b = base
        for s1 in (1, -1):
            for s2 in (1, -1):
                t1 = tuple(s1 * x for x in img[a][1])
                t2 = tuple(s2 * x for x in img[b][1])
                A = solve_A(img[a][0], img[b][0], t1, t2)
                if A is None:
                    continue
                if all(norm_sign(apply_A(A, u)) == norm_sign(v)
                       for u, v in img):
                    out.append((sg, A))
                    if stop_at_first:
                        return out
    return out


# ------------------------------------------------------- el grafo del usuario
# tabla de curvas invariantes:  C_k, extremos, peso
USER_EDGES_RAW = [
    ("C1", 1, 2, (-1, 0)),
    ("C2", 1, 3, (0, -2)),
    ("C3", 2, 4, (2, -2)),
    ("C4", 3, 4, (-1, 0)),
    ("C5", 5, 6, (2, 0)),
    ("C6", 1, 6, (-1, 1)),
    ("C7", 2, 5, (0, 1)),
    ("C8", 3, 5, (-1, 1)),
    ("C9", 4, 6, (0, 1)),
]
USER_TANGENT = {                       # tabla de pesos tangentes
    1: [(-1, 0), (0, -2), (-1, 1)],
    2: [(1, 0), (2, -2), (0, 1)],
    3: [(0, 2), (-1, 0), (-1, 1)],
    4: [(-2, 2), (1, 0), (0, 1)],
    5: [(1, -1), (2, 0), (0, -1)],
    6: [(-2, 0), (1, -1), (0, -1)],
}


def user_graph():
    E = [((i - 1, j - 1), w) for _n, i, j, w in USER_EDGES_RAW]
    return 6, E


def check_user_consistency():
    """En un grafo GKM los pesos tangentes en p son los pesos de las aristas
    en p.  Verificamos que las dos tablas del usuario concuerden."""
    inc = {v: [] for v in range(1, 7)}
    for _n, i, j, w in USER_EDGES_RAW:
        inc[i].append(norm_sign(w))
        inc[j].append(norm_sign(w))
    bad = []
    for v in range(1, 7):
        got = sorted(inc[v])
        want = sorted(norm_sign(w) for w in USER_TANGENT[v])
        if got != want:
            bad.append((v, got, want))
    return bad


# ------------------------------------------------------- nuestro grafo (V_7)
V7_CASE = dict(rays=[(1, 0), (0, 1), (-1, 1), (0, -1), (1, -1)],
               c1=[1, 1, 0], c2=2, H=[1, 3, 1], md=4)


def our_graph(case=V7_CASE):
    import io
    import os
    from contextlib import redirect_stdout
    HERE = os.path.dirname(os.path.abspath(__file__))
    for p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
        if p not in sys.path:
            sys.path.insert(0, p)
    import gkm_kx
    from loci_cache import get_loci
    with redirect_stdout(io.StringIO()):
        d = get_loci(case["rays"], case["H"], case["c1"], case["c2"],
                     case["md"], verbose=False)
    pts = []
    for L in d["layers"]:
        for en in L["entries"]:
            w = []
            for kk, m in (en.get("ext1_weights") or {}).items():
                if m > 0:
                    w.extend([tuple(int(x) for x in kk)] * m)
            pts.append(gkm_kx.FixedPoint("p%d" % (len(pts) + 1), w))
    xi = gkm_kx.default_general_weight(2)
    with redirect_stdout(io.StringIO()):
        res = gkm_kx.build_edges(pts, xi)
    if not res["unique"]:
        raise SystemExit("el grafo GKM de V_7 no salio unico")
    E = [(tuple(e["pair"]), tuple(int(x) for x in e["chi"]))
         for e in res["edges"]]
    tang = {i: [tuple(w) for w in fp.weights] for i, fp in enumerate(pts)}
    return len(pts), E, tang


# ------------------------------------------------------------------- informe
def describe(tag, n, E):
    adj = adjacency(n, E)
    bip = is_bipartite(n, E)
    print("  %s" % tag)
    print("    vertices %d   aristas %d   grados %s"
          % (n, len(E), sorted(len(adj[v]) for v in range(n))))
    print("    triangulos %d   bipartito: %s"
          % (triangles(n, E), ("SI %s" % (bip,)) if bip else "no"))
    wm = {}
    for _p, w in E:
        wm[norm_sign(w)] = wm.get(norm_sign(w), 0) + 1
    print("    pesos (salvo signo, con multiplicidad) %s"
          % dict(sorted(wm.items())))
    print("    aristas:")
    for k, (p, w) in enumerate(sorted(E), 1):
        print("      C%-2d  p%d -- p%d   peso %s"
              % (k, p[0] + 1, p[1] + 1, list(w)))


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                    # noqa: BLE001
        pass

    print("=" * 72)
    print("CONSISTENCIA de las dos tablas del usuario")
    bad = check_user_consistency()
    if not bad:
        print("  OK: en cada p_i los pesos tangentes = pesos de las aristas"
              " incidentes (salvo signo)")
    else:
        for v, a, b in bad:
            print("  p%d DESCUADRA  aristas=%s  tabla=%s" % (v, a, b))

    nu, Eu = user_graph()
    no, Eo, _tg = our_graph()

    print("")
    print("=" * 72)
    print("INVARIANTES")
    describe("grafo del usuario (tabla C_1..C_9)", nu, Eu)
    print("")
    describe("nuestro grafo (V_7 = M(2,[1,1,0],2) sobre dP7)", no, Eo)

    print("")
    print("=" * 72)
    print("ISOMORFISMO")
    if nu != no or len(Eu) != len(Eo):
        print("  NO: ni los tamanos coinciden")
        return 1
    set_o = {frozenset(p) for p, _w in Eo}
    plain = [sg for sg in permutations(range(nu))
             if all(frozenset((sg[i], sg[j])) in set_o for (i, j), _w in Eu)]
    print("  isomorfismos de grafo PELADO (sin pesos): %d" % len(plain))
    isos = gkm_isomorphisms(nu, Eu, Eo, stop_at_first=False)
    print("  isomorfismos de grafo GKM (con alpha, salvo GL_2(Z) y signo): %d"
          % len(isos))
    if isos:
        sg, A = isos[0]
        print("    ejemplo:  sigma = %s"
              % {("p%d" % (i + 1)): ("q%d" % (sg[i] + 1)) for i in range(nu)})
        print("              A = %s" % (A,))
    else:
        print("    => NO son isomorfos como grafos GKM")
    return 0


if __name__ == "__main__":
    sys.exit(main())
