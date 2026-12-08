"""
plot_chambers_slice.py -- dibuja las camaras de un moduli M(2,c1,c2) como una
SECCION del cono amplio.  Funciona para cualquier rho, sin suponer nada sobre
el cono nef.

POR QUE UNA SECCION, Y POR QUE SIEMPRE SE PUEDE

Todo aqui es un CONO: si H esta en una camara, tH tambien para t > 0, y las
paredes son hiperplanos por el origen.  Asi que la informacion vive en la
seccion proyectiva, de dimension rho - 1.

Nef(X) es un cono poliedrico racional y FUERTEMENTE CONVEXO (no contiene
rectas, por ser dual de un cono de curvas de dimension maxima).  Luego existe
un funcional u estrictamente positivo en todo Nef(X) \\ {0}, y

    S = { H en Nef(X) : u . H = 1 }

es un POLITOPO ACOTADO de dimension rho - 1, cuyos vertices son los rayos
extremales normalizados N_i / (u . N_i).  Esto vale SIEMPRE: no hace falta que
el cono sea simplicial.  (Una version anterior usaba baricentricas sobre los
rayos nef, que son redundantes cuando hay mas rayos que rho; esa limitacion
era de las coordenadas, no de la geometria.)

    rho = 2  ->  seccion de dim 1: un segmento
    rho = 3  ->  seccion de dim 2: un poligono
    rho = 4  ->  seccion de dim 3: un POLITOPO SOLIDO

COMO SE ENCUENTRA u Y LA CARTA

u sale del mismo simplex exacto que ya decide las camaras: se pide
u . N_i >= 1 para todo rayo extremal.  Despues se toma el indice k con
u_k != 0 y se usa la carta "olvidar la coordenada k", que es un isomorfismo
afin del hiperplano {u . H = 1} sobre R^{rho-1}.  Es una carta afin, no una
isometria: distorsiona angulos y longitudes, pero preserva convexidad,
incidencia, adyacencia y la particion en camaras, que es lo que se quiere leer.

LAS CAMARAS COMO SOLIDOS

En la seccion, la camara de signos sigma es

    { H : u . H = 1,  D_i . H >= 0 para todo rayo del abanico,
                      sigma_j (f_j . H) >= 0 para toda pared j }

Sus vertices se enumeran EXACTOS sobre Q: se eligen rho-1 de esas
desigualdades como igualdades, se resuelve junto con u . H = 1 (sistema
rho x rho) y se queda el punto si cumple todas las demas.  Para rho = 4 se
dibuja cada camara como un solido.

CONTROL: las camaras tienen que TESELAR la seccion.  La suma de sus volumenes
debe dar el volumen del politopo; el script lo comprueba y lo imprime.

LOS TRES PANELES

  A  la seccion con las camaras dibujadas (solido para rho = 4, poligono para
     rho = 3, segmento para rho = 2).
  B  el GRAFO DE ADYACENCIA de camaras: nodos = camaras, aristas = paredes
     compartidas, decidido exactamente por LP.  Para rho >= 4 suele ser mas
     legible que el dibujo, y es lo que hace falta para el argumento de
     transferencia entre camaras adyacentes.
  C  la tabla de paredes y el vector de signos de cada camara, que es lo que
     permite leer el panel B sin adivinar.

    python plot_chambers_slice.py --rays "(1,0),(2,1),(1,1),(0,1),(-1,-1),(0,-1)" --c1 1,0,0,0 --c2 1
    python plot_chambers_slice.py --rays "(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)" --c1 0,1,0,1 --c2 1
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
import math
import os
import sys
from contextlib import redirect_stdout
from datetime import datetime
from fractions import Fraction
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

INK, GREEN, RUST, BLUE, GREY, PALE = ("#171a21", "#0d6e5c", "#a93f2b",
                                      "#35418c", "#4d5666", "#e8eaf4")
WALLCOLS = ["#a93f2b", "#35418c", "#0d6e5c", "#8a5a2b", "#7a3f8c", "#2b7a8c",
            "#b07c2b", "#4a6b2b"]


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# ===========================================================================
#  datos exactos del caso
# ===========================================================================
def collect(rays, c1, c2):
    """Rayos nef extremales, paredes numericas y camaras exactas."""
    from chambers_general import surface_data, numerical_walls
    from exact_chambers import exact_chambers
    from numerical_walls_v2 import surface_from_QD

    sd = surface_data(rays)
    D, M, e, k = sd["D"], sd["M"], sd["e"], sd["k"]
    surf = surface_from_QD(rays, M, D)
    nef = [[int(x) for x in r] for r in surf.nef_rays]
    walls = [[int(x) for x in f] for f in numerical_walls(sd, c1, c2)]
    _w, ch = quiet(exact_chambers, rays, c1, c2)
    # funcionales de las facetas del cono amplio:  f_i . H = D_i . H
    facets = [[sum(M[j][l] * D[i][l] for l in range(k)) for j in range(k)]
              for i in range(e)]
    return dict(sd=sd, rho=k, nRays=e, nef=nef, walls=walls, facets=facets,
                chambers=[{"signs": list(s), "H": H} for s, H in ch],
                D=D, M=M)


# ===========================================================================
#  la seccion afin:  u . H = 1,  y una carta del hiperplano
# ===========================================================================
def slice_chart(geo):
    """Devuelve (u, k, base) donde

        u       funcional con u . N_i > 0 para todo rayo extremal nef
        k       indice con u_k != 0
        base    punto del hiperplano {u . H = 1}

    La carta es "olvidar la coordenada k", un isomorfismo afin del hiperplano
    sobre R^{rho-1}: preserva convexidad, incidencia y la particion en camaras.
    """
    from exact_chambers import strictly_feasible

    nef, rho = geo["nef"], geo["rho"]
    u = strictly_feasible([[Fraction(x) for x in N] for N in nef])
    if u is None:
        return None
    u = [Fraction(x) for x in u]
    k = next(i for i in range(rho) if u[i] != 0)
    # punto interior: media de los rayos extremales normalizados
    pts = []
    for N in nef:
        d = sum(u[i] * N[i] for i in range(rho))
        pts.append([Fraction(N[i], 1) / d for i in range(rho)])
    base = [sum(p[i] for p in pts) / len(pts) for i in range(rho)]
    return u, k, base


def to_chart(H, u, k, base, rho):
    """Punto del hiperplano {u . H = 1} -> coordenadas de dibujo en R^{rho-1}."""
    d = sum(u[i] * H[i] for i in range(rho))
    if d == 0:
        return None
    Hn = [Fraction(H[i], 1) / d if not isinstance(H[i], Fraction)
          else H[i] / d for i in range(rho)]
    return tuple(float(Hn[i] - base[i]) for i in range(rho) if i != k)


# ===========================================================================
#  enumeracion EXACTA de vertices
# ===========================================================================
def _solve_square(eqs, rhs):
    """Sistema cuadrado exacto sobre Q; None si es singular."""
    n = len(rhs)
    A = [list(r) + [rhs[i]] for i, r in enumerate(eqs)]
    piv = []
    row = 0
    for col in range(n):
        sel = next((r for r in range(row, n) if A[r][col] != 0), None)
        if sel is None:
            return None
        A[row], A[sel] = A[sel], A[row]
        pv = A[row][col]
        A[row] = [x / pv for x in A[row]]
        for r in range(n):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[row])]
        piv.append(col)
        row += 1
    if len(piv) < n:
        return None
    out = [Fraction(0)] * n
    for i, col in enumerate(piv):
        out[col] = A[i][n]
    return out


def polytope_vertices(cons, u, rho):
    """Vertices exactos de  { H : u.H = 1,  c.H >= 0 para toda c en cons }.

    Se eligen rho-1 restricciones como igualdades, se resuelve junto con
    u.H = 1 y se queda el punto si cumple todas las demas."""
    verts = []
    uu = [Fraction(x) for x in u]
    cons = [[Fraction(x) for x in c] for c in cons]
    for trio in combinations(range(len(cons)), rho - 1):
        eqs = [cons[t] for t in trio] + [uu]
        rhs = [Fraction(0)] * (rho - 1) + [Fraction(1)]
        H = _solve_square(eqs, rhs)
        if H is None:
            continue
        if any(sum(c[i] * H[i] for i in range(rho)) < 0 for c in cons):
            continue
        if H not in verts:
            verts.append(H)
    return verts


def chamber_constraints(geo, signs):
    """Las desigualdades que definen una camara dentro de la seccion."""
    return (list(geo["facets"])
            + [[signs[j] * x for x in geo["walls"][j]]
               for j in range(len(geo["walls"]))])


# ===========================================================================
#  adyacencia
# ===========================================================================
def adjacency(geo):
    """Pares de camaras que comparten una pared, decidido EXACTAMENTE.

    Necesario: los vectores de signos difieren en una sola coordenada.  Pero
    eso NO basta -- la faceta comun puede ser vacia -- asi que se comprueba con
    el simplex: facetas estrictas, los signos comunes estrictos, y la pared
    cruzada como IGUALDAD."""
    from exact_chambers import _solve_phase1

    walls, facets, chs = geo["walls"], geo["facets"], geo["chambers"]
    out = []
    for a, b in combinations(range(len(chs)), 2):
        sa, sb = chs[a]["signs"], chs[b]["signs"]
        diff = [j for j in range(len(walls)) if sa[j] != sb[j]]
        if len(diff) != 1:
            continue
        j0 = diff[0]
        A = list(facets)
        bb = [1] * len(facets)
        for j in range(len(walls)):
            if j == j0:
                continue
            A.append([sa[j] * x for x in walls[j]])
            bb.append(1)
        A.append(list(walls[j0]))
        bb.append(0)
        A.append([-x for x in walls[j0]])
        bb.append(0)
        if _solve_phase1(A, bb) is not None:
            out.append((a, b, j0))
    return out


# ===========================================================================
#  ordenaciones para dibujar
# ===========================================================================

def order_polygon_3d(pts):
    """Ordena los vertices de un poligono PLANO en R^3 alrededor de su
    centroide, dentro del plano que generan.

    Hace falta porque ConvexHull no sirve: un poligono plano en R^3 es
    degenerado para una envolvente tridimensional."""
    if len(pts) < 3:
        return pts
    c = [sum(p[d] for p in pts) / len(pts) for d in range(3)]
    u = [pts[0][d] - c[d] for d in range(3)]
    nu = math.sqrt(sum(x * x for x in u)) or 1.0
    u = [x / nu for x in u]
    best, w = -1.0, None
    for p in pts[1:]:
        v = [p[d] - c[d] for d in range(3)]
        pr = sum(v[d] * u[d] for d in range(3))
        r = [v[d] - pr * u[d] for d in range(3)]
        nr = math.sqrt(sum(x * x for x in r))
        if nr > best:
            best, w = nr, [x / (nr or 1.0) for x in r]
    if w is None:
        return pts

    def ang(p):
        v = [p[d] - c[d] for d in range(3)]
        return math.atan2(sum(v[d] * w[d] for d in range(3)),
                          sum(v[d] * u[d] for d in range(3)))
    return sorted(pts, key=ang)


def order_polygon_2d(pts):
    if len(pts) < 3:
        return pts
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)
    return sorted(pts, key=lambda p: math.atan2(p[1] - cy, p[0] - cx))


# ===========================================================================
#  figura
# ===========================================================================
def make_figure(path, rays, c1, c2, geo, adj, tess=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rho = geo["rho"]
    nef, walls, chs = geo["nef"], geo["walls"], geo["chambers"]
    chart = slice_chart(geo)

    fig = plt.figure(figsize=(16.0, 5.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.2, 1.0, 1.05], wspace=0.22)
    cmap = plt.get_cmap("tab20")

    # ------------------------------------------------- panel A: la seccion
    if chart is None:
        axA = fig.add_subplot(gs[0, 0])
        axA.axis("off")
        axA.text(.5, .5, "no se pudo encontrar un funcional\n"
                         "estrictamente positivo en el cono nef",
                 ha="center", va="center", fontsize=9, color=RUST,
                 transform=axA.transAxes)
    else:
        u, kk, base = chart
        if rho == 4:
            from mpl_toolkits.mplot3d.art3d import Poly3DCollection
            axA = fig.add_subplot(gs[0, 0], projection="3d")
            try:
                import numpy as np
                from scipy.spatial import ConvexHull
                have = True
            except Exception:                              # noqa: BLE001
                have = False
            # contorno: los rayos nef normalizados
            outer = [to_chart(N, u, kk, base, rho) for N in nef]
            for i, p in enumerate(outer):
                axA.scatter(*[[x] for x in p], color=INK, s=18)
                axA.text(p[0], p[1], p[2], f"  N{i+1}", fontsize=6.5, color=GREY)
            if have:
                arr = np.array(outer, dtype=float)
                try:
                    hl = ConvexHull(arr)
                    for simp in hl.simplices:
                        axA.add_collection3d(Poly3DCollection(
                            [[tuple(arr[i]) for i in simp]], alpha=.05,
                            facecolor=GREY, edgecolor=INK, linewidths=.6))
                except Exception:                          # noqa: BLE001
                    pass
            for n, ch in enumerate(chs, 1):
                cv = polytope_vertices(chamber_constraints(geo, ch["signs"]),
                                       u, rho)
                pts = [to_chart(H, u, kk, base, rho) for H in cv]
                pts = [p for p in pts if p is not None]
                if len(pts) < 4 or not have:
                    continue
                col = cmap((n - 1) % 20)
                arr = np.array(pts, dtype=float)
                try:
                    hl = ConvexHull(arr)
                    axA.add_collection3d(Poly3DCollection(
                        [[tuple(arr[i]) for i in s] for s in hl.simplices],
                        alpha=.32, facecolor=col, edgecolor=col, linewidths=.5))
                except Exception:                          # noqa: BLE001
                    continue
                cen = tuple(sum(p[d] for p in pts) / len(pts) for d in range(3))
                axA.text(cen[0], cen[1], cen[2], f"C{n}", fontsize=8.5,
                         color=INK, weight="bold", ha="center", va="center",
                         zorder=20)
            # la carta afin no es isometria: ninguna proporcion es la
            # "verdadera", se usa caja cubica porque se lee mejor
            axA.set_box_aspect((1, 1, 1))
            axA.set_axis_off()
            axA.view_init(elev=20, azim=36)
            simp = "simplicial" if len(nef) == rho else "NO simplicial"
            axA.set_title(f"sección del cono amplio: sólido de dim 3\n"
                          f"cono nef con {len(nef)} rayos extremales "
                          f"({simp})", fontsize=9)
        elif rho == 3:
            axA = fig.add_subplot(gs[0, 0])
            outer = order_polygon_2d(
                [to_chart(N, u, kk, base, rho) for N in nef])
            axA.fill([p[0] for p in outer], [p[1] for p in outer],
                     color=PALE, zorder=0)
            axA.plot([p[0] for p in outer] + [outer[0][0]],
                     [p[1] for p in outer] + [outer[0][1]], color=INK, lw=1.2)
            for n, ch in enumerate(chs, 1):
                cv = polytope_vertices(chamber_constraints(geo, ch["signs"]),
                                       u, rho)
                pts = order_polygon_2d(
                    [p for p in (to_chart(H, u, kk, base, rho) for H in cv)
                     if p is not None])
                if len(pts) < 3:
                    continue
                col = cmap((n - 1) % 20)
                axA.fill([p[0] for p in pts], [p[1] for p in pts],
                         color=col, alpha=.55, ec=col, lw=1.0, zorder=1)
                cx = sum(p[0] for p in pts) / len(pts)
                cy = sum(p[1] for p in pts) / len(pts)
                axA.text(cx, cy, f"C{n}", fontsize=8.5, color=INK,
                         weight="bold", ha="center", va="center", zorder=5)
            axA.set_aspect("equal")
            axA.axis("off")
            axA.set_title(f"sección del cono amplio: polígono\n"
                          f"({len(nef)} rayos extremales, {len(chs)} cámaras)",
                          fontsize=9)
        else:
            axA = fig.add_subplot(gs[0, 0])
            axA.axis("off")
            axA.text(.5, .5, f"rho = {rho}: la sección es de dimensión "
                             f"{rho-1}.\n\nPara rho = 2 usa chamber_gkm_report.py\n"
                             f"(dibuja el intervalo).\n\n"
                             f"Para rho >= 5 no hay dibujo posible, pero los\n"
                             f"paneles B y C siguen siendo exactos.",
                     ha="center", va="center", fontsize=9, color=GREY,
                     transform=axA.transAxes)

    # --------------------------------------- panel B: grafo de adyacencia
    axB = fig.add_subplot(gs[0, 1])
    n = len(chs)
    if n > 1:
        pos = {i: (math.cos(2 * math.pi * i / n - math.pi / 2),
                   math.sin(2 * math.pi * i / n - math.pi / 2))
               for i in range(n)}
    else:
        pos = {0: (0, 0)}
    for (a, b, j0) in adj:
        xa, ya = pos[a]
        xb, yb = pos[b]
        col = WALLCOLS[j0 % len(WALLCOLS)]
        axB.plot([xa, xb], [ya, yb], color=col, lw=1.6, alpha=.8, zorder=1)
        axB.text((xa + xb) / 2, (ya + yb) / 2, f"w{j0+1}", fontsize=6,
                 color=col, ha="center", va="center",
                 bbox=dict(fc="white", ec="none", pad=.5))
    for i in range(n):
        x, y = pos[i]
        axB.scatter([x], [y], s=520, color=PALE, ec=GREEN, lw=1.5, zorder=2)
        axB.text(x, y, f"C{i+1}", fontsize=7.5, ha="center", va="center",
                 color=INK, weight="bold", zorder=3)
    axB.set_title(f"adyacencia de cámaras\n({len(adj)} paredes compartidas, "
                  f"exactas por LP)", fontsize=9)
    axB.set_xlim(-1.4, 1.4)
    axB.set_ylim(-1.4, 1.4)
    axB.set_aspect("equal")
    axB.axis("off")

    # ------------------------------------------ panel C: paredes y signos
    axC = fig.add_subplot(gs[0, 2])
    axC.axis("off")
    txt = "paredes numéricas  (pared = {H : f·H = 0})\n"
    for wi, f in enumerate(walls):
        txt += f"   w{wi+1} = {f}\n"
    txt += "\nvector de signos por cámara\n"
    txt += "        " + " ".join(f"w{j+1}" for j in range(len(walls))) + "\n"
    for i, ch in enumerate(chs, 1):
        txt += (f"  C{i:<2} " + " ".join(f"{'+' if s > 0 else '-':>2}"
                                         for s in ch["signs"])
                + f"  H={ch['H']}\n")
    if tess is not None:
        txt += (f"\ncontrol: las cámaras {'TESELAN' if tess[0] else 'NO teselan'}"
                f" la sección\n   (error relativo {tess[1]:.1e})\n")
    txt += ("\nDos cámaras son adyacentes si sus signos difieren en UNA\n"
            "coordenada Y la faceta común es no vacía.  Lo segundo no se\n"
            "deduce de lo primero: se decide con el simplex exacto.\n")
    axC.text(0, 1, txt, va="top", ha="left", fontsize=6.9, family="monospace",
             color=INK, transform=axC.transAxes, linespacing=1.4)

    fig.suptitle(f"M(r=2, c1={c1}, c2={c2}) sobre {len(rays)} rayos   ·   "
                 f"rho={rho}, {len(walls)} paredes, {len(chs)} cámaras",
                 fontsize=10.5, y=.99)
    fig.savefig(path, dpi=145, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return os.path.abspath(path)


# ===========================================================================
#  control de teselacion
# ===========================================================================
def tessellation_check(geo):
    """Las camaras tienen que TESELAR la seccion: la suma de sus volumenes
    debe dar el volumen del politopo.  Devuelve (ok, error_relativo) o None."""
    chart = slice_chart(geo)
    if chart is None or geo["rho"] not in (3, 4):
        return None
    try:
        import numpy as np
        from scipy.spatial import ConvexHull
    except Exception:                                      # noqa: BLE001
        return None
    u, kk, base = chart
    rho = geo["rho"]
    outer = [to_chart(N, u, kk, base, rho) for N in geo["nef"]]
    try:
        tot = ConvexHull(np.array(outer, dtype=float)).volume
    except Exception:                                      # noqa: BLE001
        return None
    acc = 0.0
    for ch in geo["chambers"]:
        cv = polytope_vertices(chamber_constraints(geo, ch["signs"]), u, rho)
        pts = [p for p in (to_chart(H, u, kk, base, rho) for H in cv)
               if p is not None]
        if len(pts) < rho:
            continue
        try:
            acc += ConvexHull(np.array(pts, dtype=float)).volume
        except Exception:                                  # noqa: BLE001
            pass
    rel = abs(acc - tot) / tot if tot else 0.0
    return (rel < 1e-9, rel)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rays", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--show", action="store_true")
    argv = sys.argv[1:]
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--rays") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}")
            i += 2
        else:
            fx.append(argv[i])
            i += 1
    a = ap.parse_args(fx)

    from presets import parse_rays
    rays = parse_rays(a.rays)
    c1 = [int(x) for x in a.c1.split(",")]

    geo = collect(rays, c1, a.c2)
    adj = adjacency(geo)
    simp = "simplicial" if len(geo["nef"]) == geo["rho"] else "NO simplicial"
    print(f"rho = {geo['rho']}   rayos nef extremales = {len(geo['nef'])}  ({simp})")
    print(f"paredes = {len(geo['walls'])}   cámaras = {len(geo['chambers'])}"
          f"   adyacencias = {len(adj)}")
    for n, ch in enumerate(geo["chambers"], 1):
        print(f"   C{n}  signos {ch['signs']}  H = {ch['H']}")
    for (x, y, j0) in adj:
        print(f"   C{x+1} -- C{y+1}   por la pared w{j0+1} = {geo['walls'][j0]}")

    tess = tessellation_check(geo)
    if tess is not None:
        print("")
        print(f"control: las cámaras {'TESELAN' if tess[0] else 'NO teselan'}"
              f" la sección   (error relativo {tess[1]:.1e})")

    out = a.out
    if out is None:
        d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "plots")
        os.makedirs(d, exist_ok=True)
        tag = (f"{len(rays)}rays_c1-{'_'.join(map(str, c1))}_c2{a.c2}"
               f"_{datetime.now():%Y%m%d-%H%M%S}")
        out = os.path.join(d, f"chambers_slice_{tag}.png")
    p = make_figure(out, rays, c1, a.c2, geo, adj, tess)
    print(f"\nescrito {p}")
    if a.show:
        try:
            os.startfile(p)                       # noqa: S606  (solo Windows)
        except Exception:                         # noqa: BLE001
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
