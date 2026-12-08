"""
chamber_gkm_report.py -- UNA sola imagen (y un informe) con todo lo que
sabemos de un moduli: sus cámaras, y en cada cámara los invariantes GKM
(Fano / índice / volumen) junto al detalle de cada punto fijo.

Es la sección que se usa cuando uno quiere "entender todas las cámaras de un
moduli y ver en detalle cada punto fijo".

Las cámaras NO se buscan en una caja de H: salen de las PAREDES NUMÉRICAS
EXHAUSTIVAS (numerical_walls_v2), que se enumeran con la cota de Hodge y
dependen solo del discriminante  disc = 4c2 - c1^2  (vía T = floor(r^2/4)*
Delta_Bog, con -T <= xi^2 <= -1).  Una cámara es una componente conexa del
cono amplio menos esas paredes; chambers_general.sample_chambers da un
representante H de cada una, con c1.H impar.

Para cada cámara:

  * H representante, H.D_rho, c1.H
  * puntos fijos: d, A, Delta, patrón de rectas, pesos de Ext^1, n_+ / n_0
  * P_t por el ensamblado Bialynicki-Birula correcto  [betti_bb]
  * si los puntos fijos son aislados y los pesos independientes dos a dos:
      - grafo GKM y si queda FORZADO
      - si no, cuántas completions y si cámaras / simetrías / lambda(u) lo
        deciden                     [gkm_chamber_transfer, explore_*, lambda_*]
      - K_M.C, -K_M amplio (Fano), índice = gcd|K.C|, (-K)^dim por Atiyah-Bott
  * si hay componentes de dimensión positiva, lo dice y explica por qué GKM
    no aplica ahí (ver gkm_general_edges para las condiciones necesarias)

    python chamber_gkm_report.py --preset "dP7 = Bl_2 P2"
    python chamber_gkm_report.py --rays "(1,0),(0,1),(-1,0),(-1,-1),(0,-1)" \
        --c1 0,1,0 --c2 1 --png informe.png

max_delta: cada cámara sube max_delta desde --max-delta (4 por defecto)
hasta que la enumeración SATURA (loci_cache.get_loci_saturated).  Antes se
usaba un max_delta fijo = 3, que para c2 = 2 sobre Bl_p F_2 daba P_t
incorrectos y no palindrómicos en las 5 cámaras sin ninguna advertencia.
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
import json
import os
import sys
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product
from math import gcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import betti_bb
import gkm_kx
from betti_corrected import _fmt, _pal
from betti_general import build_fan_from_rays
from codeversion import tool_stamp
from presets import PRESETS, parse_rays


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# --------------------------------------------------------------- cámaras
def chambers_from_walls(rays, c1, c2):
    """Un H EXACTO por cámara (exact_chambers: LP racional, sin rejilla).

    Las paredes se enumeran con la cota de Hodge (solo dependen de
    disc = 4c2 - c1^2).  Cada cámara es un cono abierto
    {H.D_i > 0, sigma_j (f_j.H) > 0}; su no-vacuidad se decide con un simplex
    fase I en Fraction, y el punto racional resultante se lleva a un H entero
    de la misma cámara con c1.H impar.  Ninguna cámara puede escaparse."""
    from exact_chambers import exact_chambers
    walls, ch = exact_chambers(rays, c1, c2)
    chambers, skipped = {}, []
    for sigma, H in ch:
        if H is None:
            skipped.append(sigma)
        else:
            chambers[sigma] = H
    return walls, chambers, skipped


def load_chamber(rays, H, c1, c2, max_delta, md_max=14):
    """Carga los loci de esa cámara, subiendo max_delta hasta saturar, y
    devuelve (conjunto de haces fijos, datos).  d["max_delta_used"] y
    d["saturated"] dicen con qué max_delta se cerró y si saturó."""
    from loci_cache import get_loci_saturated
    d = quiet(get_loci_saturated, rays, H, c1, c2, max_delta, md_max,
              verbose=False)
    keys = []
    for L in d["layers"]:
        for e in L["entries"]:
            keys.append((L["d"], tuple(e["A"]), tuple(e["deltas"]),
                         str(e["pattern"])))
    return frozenset(keys), d


# --------------------------------------------------------------- análisis
def analyse_chamber(rays, H, c1, c2, d, dim):
    pts = []
    for L in d["layers"]:
        for i, e in enumerate(L["entries"]):
            w = []
            for kk, m in (e.get("ext1_weights") or {}).items():
                if m > 0:
                    w.extend([tuple(int(x) for x in kk)] * m)
            pts.append(dict(name=f"p{len(pts)}", d=L["d"], A=list(e["A"]),
                            Delta=list(e["deltas"]), pattern=str(e["pattern"]),
                            weights=w, n_plus=e["n_plus"], n_zero=e["n_zero"],
                            n_free=(e.get("config") or {}).get("n_free", 0)))
    P, comps, iso, skip = betti_bb.assemble_layers(d["layers"],
                                                   betti_bb.HD_of(rays, H))
    out = dict(H=H, n_fixed=len(pts), points=pts, P_t=_fmt(P), chi=sum(P),
               palindromic=_pal(P), n_components=len(comps), isolated=iso)

    pos = [p for p in pts if p["n_zero"] > 0]
    if pos:
        out["gkm"] = "no aplica: hay componentes fijos de dimensión positiva"
        out["n_positive"] = len(pos)
        # Aun así se puede: los pesos no nulos en F son los caracteres de
        # N_F, y los grados deg c_1(N_chi) que faltan se despejan imponiendo
        # que la suma de localización no dependa de xi, más c_1c_2 = 24.
        # De paso sale deg(-K_M|_F), que es la amplitud sobre la componente.
        try:
            import normal_degrees
            cps, dim_, _sk = normal_degrees.components_of(
                rays, H, c1, c2, d.get("max_delta_used",
                                       d["meta"]["max_delta"]))
            r = normal_degrees.solve_degrees(cps, dim_)
            out["nd_status"] = r["status"]
            if r.get("volume") is not None:
                out["volume"] = str(r["volume"])
            if r.get("degK"):
                out["degK"] = {k: str(v) for k, v in r["degK"].items()}
                out["fano_on_curves"] = all(v > 0 for v in r["degK"].values())
        except Exception as exc:                             # noqa: BLE001
            out["nd_status"] = f"no se pudo: {type(exc).__name__}: {exc}"
        return out
    fps = [gkm_kx.FixedPoint(p["name"], p["weights"]) for p in pts]
    if not fps:
        out["gkm"] = "moduli vacío"
        return out

    # Atiyah-Bott solo necesita puntos fijos AISLADOS (ya garantizado arriba):
    # los pesos dependientes no estorban, así que el volumen y rho se calculan
    # igual aunque el grafo GKM no exista.
    xi, xi2 = gkm_kx.default_general_weight(2), gkm_kx.alt_general_weight(2)
    vol0, _ = gkm_kx.km_top_via_localization(fps, dim, [xi, xi2])
    out["volume"] = str(vol0)
    out["rho"] = gkm_kx.bb_poincare(fps, xi).get(2, 0)
    if not gkm_kx.check_pairwise_independent(fps)[0]:
        out["gkm"] = ("no aplica: pesos tangentes dependientes "
                      "(volumen y rho sí, por Atiyah-Bott)")
        return out

    res = quiet(gkm_kx.build_edges, fps, xi)
    comps_ = res.get("completions") or []
    out["n_completions"] = len(comps_)
    out["forced"] = bool(res["unique"])
    if res["unique"] and res["edges"]:
        kcs = [int(e_["KC"]) for e_ in res["edges"]]
        idx = 0
        for kk in kcs:
            idx = gcd(idx, abs(kk))
        out.update(gkm="forzado", KC={str(x): kcs.count(x) for x in sorted(set(kcs))},
                   fano=all(x < 0 for x in kcs), index=idx, n_edges=len(kcs))
    else:
        kcset = {tuple(sorted((str(a), b) for a, b in c["KC_multiset"].items()))
                 for c in comps_}
        out.update(gkm=f"AMBIGUO: {len(comps_)} completions, "
                       f"{len(kcset)} multiconjuntos K.C distintos",
                   ambiguous_KC=[{a: b for a, b in k} for k in kcset])
    return out


# --------------------------------------------------------------- salida
def text_report(rays, c1, c2, max_delta, rows, dim, out=sys.stdout):
    w = out.write
    w("=" * 86 + "\n")
    w(f"MODULI  M(r=2, c1={c1}, c2={c2})   sobre  {len(rays)} rayos {rays}\n")
    w(f"dim M = {dim}      max_delta inicial = {max_delta} (se sube hasta saturar)      "
      f"paredes numéricas = {rows[0].get('n_walls', '?') if rows else '?'}"
      f"      cámaras = {len(rows)}\n")
    w(f"código: {tool_stamp(__file__)}\n")
    w("=" * 86 + "\n")
    for n, r in enumerate(rows, 1):
        w(f"\nCÁMARA {n}   H = {r['H']}\n")
        w("-" * 86 + "\n")
        w(f"  max_delta = {r.get('max_delta_used', '?')}   "
          + ("saturado\n" if r.get("saturated", True) else
             "*** NO SATURADO: resultados posiblemente TRUNCADOS ***\n"))
        w(f"  puntos fijos: {r['n_fixed']}   "
          f"(aislados {r['isolated']}, componentes {r['n_components']})\n")
        w(f"  P_t = {r['P_t']}    chi = {r['chi']}   "
          f"palindrómico = {r['palindromic']}\n")
        g = r.get("gkm", "")
        if r.get("forced"):
            w(f"  GKM: forzado, {r['n_edges']} aristas   K.C = {r['KC']}\n")
            w(f"  -K_M amplio (FANO): {r['fano']}   índice = {r['index']}   "
              f"rho = {r['rho']}   (-K)^{dim} = {r['volume']}\n")
        elif "AMBIGUO" in g:
            w(f"  GKM: {g}\n")
            for kc in r.get("ambiguous_KC", []):
                w(f"       K.C posible: {kc}\n")
            w(f"  rho = {r['rho']}   (-K)^{dim} = {r['volume']}\n")
            w("  -> usar gkm_chamber_transfer.py / explore_unresolved_case.py "
              "--symmetry / test_lambda_prune.py\n")
        else:
            w(f"  GKM: {g}\n")
            if r.get("n_positive"):
                w(f"       {r['n_positive']} loci con n_0 > 0.  Las condiciones "
                  "necesarias para las aristas están en gkm_general_edges.py;\n"
                  "       toda recta de Hecke tiene K_M.C = 0, luego -K_M no es "
                  "amplio (ver lambda_bundles.py).\n")
        w("\n  puntos fijos:\n")
        for p in r["points"]:
            w(f"    {p['name']:5s} d={p['d']}  A={p['A']} D={p['Delta']}"
              f"  n+={p['n_plus']} n0={p['n_zero']}"
              + (f" n_free={p['n_free']}" if p["n_free"] else "") + "\n")
            w(f"          patrón {p['pattern']}\n")
            w(f"          pesos  {p['weights']}\n")


def _cone_panel(ax, rays, c1, c2, rows, walls):
    """Dibuja el cono amplio con sus paredes y marca cada cámara.

    rho = 2: el cono es un intervalo, las paredes son puntos.
    rho = 3: se dibuja la sección {x+y+z=1}.
    rho >= 4: no es representable en el plano; se dice explícitamente."""
    from chambers_general import surface_data
    sd = surface_data(rays)
    D, M, e, k, iv = sd["D"], sd["M"], sd["e"], sd["k"], sd["iv"]
    ax.set_title(f"cono amplio y paredes  (rho = {k}, {len(walls)} paredes)",
                 fontsize=9)
    if k > 3:
        ax.axis("off")
        ax.text(0.5, 0.5, f"rho = {k}: el cono vive en R^{k}\n"
                          f"y no se puede dibujar en el plano.\n\n"
                          f"{len(walls)} paredes numéricas\n"
                          f"{len(rows)} cámaras",
                ha="center", va="center", fontsize=9, color="#666")
        return

    # rayos extremos del cono nef
    from numerical_walls_v2 import surface_from_QD, nef_extremal_rays
    surf = surface_from_QD(rays, M, D)
    nef = [list(map(int, r)) for r in surf.nef_rays]

    if k == 2:
        ax.set_yticks([])
        # parametrizar H(t) = (1-t) N0 + t N1
        N0, N1 = nef[0], nef[1]
        ax.plot([0, 1], [0, 0], color="#171a21", lw=2.5, zorder=1)
        ax.plot([0, 1], [0, 0], "o", color="#171a21", ms=6, zorder=2)
        ax.annotate(f"{N0}", (0, 0), xytext=(0, -22),
                    textcoords="offset points", ha="center", fontsize=7)
        ax.annotate(f"{N1}", (1, 0), xytext=(0, -22),
                    textcoords="offset points", ha="center", fontsize=7)
        for f in walls:
            a = sum(f[i] * N0[i] for i in range(k))
            b = sum(f[i] * N1[i] for i in range(k))
            if a == b:
                continue
            t = a / (a - b)
            if 0 < t < 1:
                ax.axvline(t, color="#a93f2b", ls="--", lw=1.4, zorder=3)
                ax.annotate(f"{list(f)}", (t, 0), xytext=(0, 26),
                            textcoords="offset points", ha="center",
                            fontsize=6.5, color="#a93f2b", rotation=90)
        for n, r in enumerate(rows, 1):
            H = r["H"]
            num = sum((H[i] - N0[i]) * (N1[i] - N0[i]) for i in range(k))
            den = sum((N1[i] - N0[i]) ** 2 for i in range(k)) or 1
            t = min(max(num / den, 0.02), 0.98)
            ax.plot([t], [0.12], "v", color="#0d6e5c", ms=9, zorder=4)
            ax.annotate(f"C{n}\nH={H}", (t, 0.12), xytext=(0, 12),
                        textcoords="offset points", ha="center", fontsize=7,
                        color="#0d6e5c")
        ax.set_xlim(-0.08, 1.08)
        ax.set_ylim(-0.35, 0.55)
        ax.set_xticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        return

    # k == 3: sección x+y+z=1
    def proj(v):
        t = sum(v) or 1
        x, y, _z = (c / t for c in v)
        return (x + y / 2, y * 0.8660254)
    pts = [proj(r) for r in nef]
    cx = sum(q[0] for q in pts) / len(pts)
    cy = sum(q[1] for q in pts) / len(pts)
    order = sorted(range(len(pts)),
                   key=lambda i: __import__("math").atan2(pts[i][1] - cy,
                                                          pts[i][0] - cx))
    poly = [pts[i] for i in order]
    ax.fill([q[0] for q in poly], [q[1] for q in poly],
            color="#e8eaf4", zorder=1)
    ax.plot([q[0] for q in poly] + [poly[0][0]],
            [q[1] for q in poly] + [poly[0][1]], color="#171a21", lw=1.4,
            zorder=2)
    for i, r in enumerate(nef):
        ax.annotate(f"{r}", pts[i], xytext=(4, 4), textcoords="offset points",
                    fontsize=6.5, color="#4d5666")
    for f in walls:
        seg = []
        for i in range(len(nef)):
            A, B = nef[order[i]], nef[order[(i + 1) % len(nef)]]
            a = sum(f[t] * A[t] for t in range(k))
            b = sum(f[t] * B[t] for t in range(k))
            if a == b or (a > 0) == (b > 0):
                continue
            lam = a / (a - b)
            P = [A[t] + lam * (B[t] - A[t]) for t in range(k)]
            seg.append(proj(P))
        if len(seg) >= 2:
            ax.plot([seg[0][0], seg[1][0]], [seg[0][1], seg[1][1]],
                    "--", color="#a93f2b", lw=1.4, zorder=3)
    for n, r in enumerate(rows, 1):
        q = proj(r["H"])
        ax.plot([q[0]], [q[1]], "o", color="#0d6e5c", ms=7, zorder=4)
        ax.annotate(f"C{n}", q, xytext=(5, -9), textcoords="offset points",
                    fontsize=8, color="#0d6e5c", weight="bold")
    ax.set_aspect("equal")
    ax.axis("off")


def make_png(path, rays, c1, c2, dim, rows, walls):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def chamber_text(n, r):
        t = f"CÁMARA {n}   H = {r['H']}\n"
        t += f"{r['n_fixed']} puntos fijos ({r['isolated']} aislados, " \
             f"{r['n_components']} componentes)\n"
        t += f"P_t = {r['P_t']}\nchi = {r['chi']}    " \
             f"palindrómico: {r['palindromic']}\n"
        if r.get("forced"):
            t += (f"\nGKM forzado ({r['n_edges']} aristas)\n"
                  f"K.C = {r['KC']}\n"
                  f"FANO: {r['fano']}    índice: {r['index']}\n"
                  f"rho = {r['rho']}    (-K)^{dim} = {r['volume']}\n")
        elif "AMBIGUO" in r.get("gkm", ""):
            t += f"\n{r['gkm']}\n"
            for kc in r.get("ambiguous_KC", []):
                t += f"   K.C posible: {kc}\n"
            t += f"rho = {r['rho']}    (-K)^{dim} = {r['volume']}\n"
        else:
            t += f"\nGKM: {r.get('gkm','')}\n"
            if r.get("nd_status"):
                t += f"grados del normal: {r['nd_status']}\n"
            for nm, v in (r.get("degK") or {}).items():
                vv = int(v)
                t += (f"   deg(-K_M|_{nm}) = {vv}  "
                      + ("amplio" if vv > 0 else
                         "trivial (flopping)" if vv == 0 else "NO amplio")
                      + "\n")
            if r.get("volume"):
                t += f"(-K)^{dim} = {r['volume']}\n"
        t += "\npuntos fijos:\n"
        for q in r["points"]:
            t += (f"  {q['name']}  d={q['d']}  n+={q['n_plus']} "
                  f"n0={q['n_zero']}"
                  + (f" nf={q['n_free']}" if q["n_free"] else "") + "\n")
            t += f"     A={q['A']}  D={q['Delta']}\n"
            t += f"     {q['pattern']}\n"
            t += f"     pesos {q['weights']}\n"
        return t

    texts = [chamber_text(n, r) for n, r in enumerate(rows, 1)]
    nlines = max((t.count("\n") for t in texts), default=1) + 2
    ncols = max(len(rows), 1)
    # alto proporcional al contenido: así no se corta nada
    height = max(5.0, 2.2 + nlines * 0.145)
    fig = plt.figure(figsize=(max(5.6 * ncols, 7.5), height + 4.2))
    gs = fig.add_gridspec(2, ncols, height_ratios=[4.0, height],
                          hspace=0.12, wspace=0.05)

    ax0 = fig.add_subplot(gs[0, :])
    try:
        _cone_panel(ax0, rays, c1, c2, rows, walls)
    except Exception as exc:                               # noqa: BLE001
        ax0.axis("off")
        ax0.text(0.5, 0.5, f"(no se pudo dibujar el cono: {exc})",
                 ha="center", va="center", fontsize=8, color="#a93f2b")

    for i, (r, t) in enumerate(zip(rows, texts)):
        ax = fig.add_subplot(gs[1, i])
        ax.axis("off")
        if r.get("forced"):
            col = "#0d6e5c" if r.get("fano") else "#35418c"
        elif "AMBIGUO" in r.get("gkm", ""):
            col = "#a93f2b"
        else:
            col = "#4d5666"
        ax.text(0.0, 1.0, t, va="top", ha="left", fontsize=6.6,
                family="monospace", color=col, transform=ax.transAxes,
                linespacing=1.25)

    fig.suptitle(f"M(r=2, c1={c1}, c2={c2})  sobre {len(rays)} rayos   "
                 f"dim {dim}   ·   {len(walls)} paredes, {len(rows)} cámaras"
                 f"   ·   código {tool_stamp(__file__)}", fontsize=10, y=0.995)
    fig.savefig(path, dpi=140, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return os.path.abspath(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preset", choices=list(PRESETS))
    ap.add_argument("--rays")
    ap.add_argument("--c1")
    ap.add_argument("--c2", type=int)
    ap.add_argument("--max-delta", type=int, default=4,
                    help="max_delta inicial; se sube hasta saturar")
    ap.add_argument("--md-max", type=int, default=14,
                    help="tope de max_delta en la saturación")
    ap.add_argument("--png", default=None,
                    help="por defecto plots/chamber_gkm_<caso>_<fecha>.png")
    ap.add_argument("--json", default=None)
    ap.add_argument("--show", action="store_true")
    argv = sys.argv[1:]
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--rays") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}"); i += 2
        else:
            fx.append(argv[i]); i += 1
    a = ap.parse_args(fx)

    if a.preset:
        p = PRESETS[a.preset]
        rays = parse_rays(p["rays"])
        c1 = [int(x) for x in (a.c1 or p["c1"]).split(",")]
        c2 = a.c2 if a.c2 is not None else int(p["c2"])
        print(f"preset {a.preset}: {p['note']}")
    else:
        rays = parse_rays(a.rays)
        c1 = [int(x) for x in a.c1.split(",")]
        c2 = a.c2

    fan, D, M = build_fan_from_rays(rays)
    k = len(fan.pic_basis)
    iv = lambda x, y: sum(x[p] * y[q] * M[p][q] for p in range(k) for q in range(k))
    dim = 4 * c2 - iv(c1, c1) - 3
    disc = 4 * c2 - iv(c1, c1)
    print(f"dim M = {dim}   disc = 4c2 - c1^2 = {disc}")

    walls, chambers, skipped = chambers_from_walls(rays, c1, c2)
    print(f"paredes numéricas exhaustivas (cota de Hodge): {len(walls)}")
    print(f"cámaras del cono amplio: {len(chambers) + len(skipped)}"
          f"   (con c1.H impar: {len(chambers)})", flush=True)
    for sg in skipped:
        print(f"   cámara {sg}: sin H entero con c1.H impar -> se omite")

    rows = []
    for n, (sv, H) in enumerate(sorted(chambers.items()), 1):
        key, d = load_chamber(rays, H, c1, c2, a.max_delta, a.md_max)
        sat = ("" if d["saturated"] else
               f"   *** NO SATURA hasta max_delta = {d['max_delta_used']}:"
               f" resultados posiblemente TRUNCADOS ***")
        print(f"   cámara {n}/{len(chambers)}: H={H}  ({len(key)} puntos fijos,"
              f" max_delta = {d['max_delta_used']}){sat}", flush=True)
        r = analyse_chamber(rays, H, c1, c2, d, dim)
        r["n_walls"] = len(walls)
        r["max_delta_used"] = d["max_delta_used"]
        r["saturated"] = d["saturated"]
        rows.append(r)

    text_report(rays, c1, c2, a.max_delta, rows, dim)
    if a.png is None or a.json is None:
        from datetime import datetime
        tag = (f"{len(rays)}rays_c1-{'_'.join(map(str, c1))}_c2{c2}"
               f"_{datetime.now():%Y%m%d-%H%M%S}")
        outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "plots")
        os.makedirs(outdir, exist_ok=True)
        a.png = a.png or os.path.join(outdir, f"chamber_gkm_{tag}.png")
        a.json = a.json or os.path.join(outdir, f"chamber_gkm_{tag}.json")
    png = make_png(a.png, rays, c1, c2, dim, rows, walls)
    with open(a.json, "w") as f:
        json.dump(dict(rays=[list(r) for r in rays], c1=c1, c2=c2, dim=dim,
                       code=tool_stamp(__file__), chambers=rows), f,
                  indent=1, default=str)
    print(f"\nPNG  -> {png}")
    print(f"JSON -> {os.path.abspath(a.json)}")
    if a.show:
        try:
            if sys.platform.startswith("win"):
                os.startfile(png)                       # noqa: S606
            else:
                import subprocess
                subprocess.Popen(["open" if sys.platform == "darwin"
                                  else "xdg-open", png])
        except Exception as exc:                        # noqa: BLE001
            print(f"(no se pudo abrir el visor: {exc})")


if __name__ == "__main__":
    main()
