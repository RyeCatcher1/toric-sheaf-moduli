"""
survey_what_we_get.py -- censo de QUE superficies (dim M = 2) y QUE threefolds
(dim M = 3) aparecen como moduli, cámara por cámara.

Rango: superficies toricas lisas de 4 a 6 rayos (rho <= 4), TODAS las ternas
(X, c1, c2) con la dimension pedida, y TODAS las cámaras de cada una
(exact_chambers; las paredes cuestan <= 2 s hasta rho = 4).  c1 recorre
{0,1}^rho \\ {0} -- completo salvo torcer -- y c2 = (dim+3+c1^2)/4 queda
FORZADO, asi que o hay exactamente un c2 o ninguno.

IDENTIFICACION.

dim M = 2: si M es lisa proyectiva con accion efectiva de T^2, puntos fijos
  aislados y grafo GKM unico, entonces M es TORICA y su abanico se reconstruye:
  cada arista es una P^1 invariante con N = O(C^2), luego por adjuncion en una
  superficie  C^2 = -2 - K_M.C.  Recorriendo el ciclo del grafo se obtiene la
  sucesion ciclica de autointersecciones, que determina la superficie salvo
  isomorfismo (se canonicaliza modulo rotacion y reflexion).

dim M = 3: aqui NO se puede identificar por invariantes en general.  Se
  reporta la firma ((-K)^3, e, b_2) y solo se nombra lo que la clasificacion
  de Fano fija:
    (64, 4, 1) -> P^3        (indice 4, Kobayashi-Ochiai)
    (56, 6, 2) -> V_7 = Bl_pt P^3  (grado 7, Fujita)
  El resto queda SIN NOMBRE a proposito: Bl_2 P^3 tiene la misma firma
  (48, 8, 3) que (P^1)^3, y la identidad (-K)^3 = 72 - 8 b_2 es invariante por
  explosion, asi que no distingue dentro de su clase.

    python survey_what_we_get.py --dim 2
    python survey_what_we_get.py --dim 3 --max-rays 6 --budget 600
"""
import argparse
import collections
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from hirzebruch_chambers import canonical_seq, name_surface      # noqa: E402

FANO3 = {(64, 4, 1): "P^3", (56, 6, 2): "V_7 = Bl_pt P^3"}


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def valid(bet, dim):
    if not bet:
        return False
    top = max(bet)
    if bet.get(0, 0) != 1 or top // 2 != dim:
        return False
    if any(bet.get(x, 0) != bet.get(top - x, 0) for x in bet):
        return False
    return (sum(bet.values()) % 2 == 0) if dim % 2 else True


def analyse(rays, H, c1, c2, dim, md, md_max):
    import gkm_kx
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    from search_PT_P2 import localize_robust
    from toric_cert import component_structure
    cur, bet, loci = md, {}, []
    while True:
        d = quiet(get_loci, rays, list(H), list(c1), c2, cur, verbose=False)
        loci = [en for L in d["layers"] for en in L["entries"]]
        if not loci:
            return dict(verdict="camara vacia", md=cur)
        P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
        bet = betti_dict(P_)
        if valid(bet, dim) or cur >= md_max:
            break
        cur += 1
    out = dict(md=cur, betti={str(x): y for x, y in bet.items()},
               e=sum(bet.values()), b2=bet.get(2, 0),
               valid=valid(bet, dim))
    if not out["valid"]:
        out["verdict"] = "P_t no valido (truncado?)"
        return out
    try:
        cs = quiet(component_structure, rays, list(H), loci)
        roles = [r.get("role") for r in cs["roles"]]
    except Exception:                                     # noqa: BLE001
        roles = [None] * len(loci)
    pts, npos = [], 0
    for en, role in zip(loci, roles):
        if role == "borde":
            continue
        if (en.get("n_zero") or 0) > 0:
            npos += 1
        w = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                w.extend([tuple(int(x) for x in kk)] * m)
        pts.append(w)
    out["n_comp"] = len(pts)
    out["n_pos"] = npos
    if npos:
        out["verdict"] = "componentes de dim > 0 (%d)" % npos
        return out
    vol, why, _v = localize_robust(pts, dim)
    out["volume"] = str(vol) if vol is not None else None
    if vol is None:
        out["verdict"] = "sin volumen: %s" % why
        return out
    if dim == 3:
        out["verdict"] = FANO3.get((vol, out["e"], out["b2"]),
                                   "SIN IDENTIFICAR")
        return out
    # dim 2: reconstruir el abanico desde el grafo GKM
    fps = [gkm_kx.FixedPoint("p%d" % i, w) for i, w in enumerate(pts)]
    if not gkm_kx.check_pairwise_independent(fps)[0]:
        out["verdict"] = "pesos tangentes dependientes"
        return out
    res = quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    if not res["unique"]:
        out["verdict"] = "grafo GKM no unico"
        return out
    n = len(pts)
    edges = res["edges"]
    adj, si = {}, {}
    for ed in edges:
        u, v = sorted(ed["pair"])
        adj.setdefault(u, []).append((u, v))
        adj.setdefault(v, []).append((u, v))
        si[(u, v)] = -2 - int(ed["KC"])         # adjuncion en una superficie
    if len(edges) != n or any(len(adj.get(v, [])) != 2 for v in range(n)):
        out["verdict"] = "el grafo no es un ciclo"
        return out
    seq, cur_v, prev = [], 0, None
    for _ in range(n):
        nxt = next((ee for ee in adj[cur_v] if ee != prev), None)
        if nxt is None:
            out["verdict"] = "el ciclo no se recorre"
            return out
        seq.append(si[nxt])
        prev = nxt
        cur_v = nxt[1] if nxt[0] == cur_v else nxt[0]
    can = canonical_seq(seq)
    out["selfint"] = list(can)
    out["verdict"] = name_surface(can)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dim", type=int, default=2)
    ap.add_argument("--min-rays", type=int, default=4)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--md", type=int, default=4)
    ap.add_argument("--md-max", type=int, default=7)
    ap.add_argument("--budget", type=float, default=600.0)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from exact_chambers import exact_chambers
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data

    cases, seen = [], set()
    for nm, rays in surfaces(a.min_rays, a.max_rays):
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        rr = [tuple(x) for x in rays]
        for c1 in product((0, 1), repeat=k):
            if not any(c1):
                continue
            q = iv(list(c1), list(c1))
            if (a.dim + 3 + q) % 4:
                continue
            c2 = (a.dim + 3 + q) // 4
            key = (tuple(rr), tuple(c1), c2)
            if key in seen:
                continue
            seen.add(key)
            cases.append((nm, rr, list(c1), c2))
    print("dim M = %d,  %d..%d rayos:  %d ternas (X,c1,c2)"
          % (a.dim, a.min_rays, a.max_rays, len(cases)))
    print("")

    rows, t0 = [], time.time()
    for n, (nm, rays, c1, c2) in enumerate(cases, 1):
        if time.time() - t0 > a.budget:
            print("  presupuesto agotado tras %d de %d ternas" % (n - 1,
                                                                  len(cases)))
            break
        try:
            _w, ch = quiet(exact_chambers, rays, c1, c2)
        except Exception:                                 # noqa: BLE001
            continue
        Hs = [H for _s, H in ch if H is not None]
        for H in Hs:
            r = analyse(rays, H, c1, c2, a.dim, a.md, a.md_max)
            r.update(surface=nm, rays=[list(x) for x in rays], c1=c1, c2=c2,
                     H=list(H), n_chambers=len(Hs))
            rows.append(r)
        if n % 10 == 0 or n == len(cases):
            el = time.time() - t0
            top = collections.Counter(r["verdict"] for r in rows).most_common(4)
            print("  [%d/%d ternas | %d camaras | %.0f s | %.2f s/terna | "
                  "ETA %.0f s]  parcial: %s"
                  % (n, len(cases), len(rows), el, el / n,
                     el / n * (len(cases) - n),
                     ", ".join("%s=%d" % (v[:22], c) for v, c in top)),
                  flush=True)

    out = a.out or ("survey_dim%d.json" % a.dim)
    json.dump(rows, io.open(os.path.join(HERE, out), "w", encoding="utf-8"),
              indent=1)

    print("")
    print("=" * 74)
    print("CENSO  (dim M = %d):  %d camaras evaluadas" % (a.dim, len(rows)))
    print("")
    cnt = collections.Counter(r["verdict"] for r in rows)
    named = [(v, c) for v, c in cnt.items()
             if not v.startswith(("camara vacia", "P_t no valido",
                                  "componentes", "sin volumen", "pesos",
                                  "grafo", "el "))]
    other = [(v, c) for v, c in cnt.items() if (v, c) not in named]
    tot_named = sum(c for _v, c in named)
    print("  IDENTIFICADAS: %d camaras" % tot_named)
    for v, c in sorted(named, key=lambda z: -z[1]):
        print("    %-42s %5d  (%.1f%%)" % (v, c, 100.0 * c / len(rows)))
    print("")
    print("  NO concluyentes: %d camaras" % (len(rows) - tot_named))
    for v, c in sorted(other, key=lambda z: -z[1]):
        print("    %-42s %5d" % (v[:42], c))
    if a.dim == 3:
        print("")
        print("  firmas ((-K)^3, e, b_2) de las no identificadas:")
        sg = collections.Counter((r.get("volume"), r.get("e"), r.get("b2"))
                                 for r in rows
                                 if r["verdict"] == "SIN IDENTIFICAR")
        for kk, c in sg.most_common(10):
            chern = (int(kk[0]) + 4 * kk[1]) if kk[0] else None
            print("    vol=%-5s e=%-4s b_2=%-3s  chern=%-5s -> %d camaras"
                  % (kk[0], kk[1], kk[2], chern, c))
    print("")
    print("-> %s" % os.path.join(HERE, out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
