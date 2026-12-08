"""
hirzebruch_chambers.py -- ?cambia la superficie de Hirzebruch  M_H  al mover la
polarizacion H dentro del cono ample?

dim M = 4c2 - c1^2 - 3 = 2  <=>  D := 4c2 - c1^2 = 5  <=>  c1^2 = 3 mod 4,
y entonces  c2 = (5 + c1^2)/4.

IDENTIFICACION.  Si M es lisa proyectiva con accion EFECTIVA de T^2, puntos
fijos aislados y finitas curvas invariantes, entonces M es TORICA, y una
superficie torica lisa completa con 4 conos maximales (= 4 puntos fijos) es una
F_a.  Para fijar el a:

  * cada arista del grafo GKM es una P^1 invariante C con N_{C/M} = O(C^2), y
    por adjuncion en una superficie   K_M . C = -2 - C^2,  luego

        C^2 = -2 - K_M . C                      (gkm_kx ya da K_M . C)

  * en F_a las 4 curvas invariantes son las dos fibras f (f^2 = 0), la seccion
    s (s^2 = -a) y la otra seccion s + a f (self-int +a).  O sea el
    multiconjunto de autointersecciones es

        { 0, 0, -a, +a }   ->   a = max,  y F_0 = P^1 x P^1 da {0,0,0,0}.

  * controles: 4 vertices, grafo = 4-ciclo (todo vertice de grado 2 = dim M),
    Betti (1,2,1), y pesos tangentes PRIMITIVOS (si no, la accion de T^2 no es
    efectiva y la identificacion no vale).

    python hirzebruch_chambers.py
    python hirzebruch_chambers.py --max-rays 6 --md 6 --only-varying
"""
import argparse
import io
import json
import os
import sys
from contextlib import redirect_stdout
from itertools import product
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def primitive(w):
    g = 0
    for x in w:
        g = gcd(g, abs(int(x)))
    return g in (0, 1)


def identify(rays, H, c1, c2, md):
    """-> dict con la identificacion de M_H, o el motivo de no poder."""
    import gkm_kx
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return dict(ok=False, why="vacio", n=0)
    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    bet = betti_dict(P_)
    pts = []
    for en in loci:
        w = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                w.extend([tuple(int(x) for x in kk)] * m)
        pts.append(w)
    out = dict(betti={str(k): v for k, v in bet.items()}, n=len(pts))
    if any(en.get("n_zero", 0) > 0 for en in loci):
        return dict(ok=False, why="componentes de dim > 0", **out)
    n = len(pts)
    if n < 3:
        return dict(ok=False, why="%d puntos fijos (< 3)" % n, **out)
    if bet != {0: 1, 2: n - 2, 4: 1}:
        return dict(ok=False, why="Betti %s != (1,%d,1)"
                    % (dict(sorted(bet.items())), n - 2), **out)
    noprim = [list(w) for p in pts for w in p if not primitive(w)]
    fps = [gkm_kx.FixedPoint("p%d" % (i + 1), w) for i, w in enumerate(pts)]
    if not gkm_kx.check_pairwise_independent(fps)[0]:
        return dict(ok=False, why="pesos tangentes dependientes", **out)
    xi = gkm_kx.default_general_weight(2)
    res = quiet(gkm_kx.build_edges, fps, xi)
    if not res["unique"]:
        return dict(ok=False, why="grafo GKM no unico (%d completaciones)"
                    % len(res.get("completions") or []), **out)
    edges = res["edges"]
    deg = {}
    adj = {}
    si = {}
    for e in edges:
        u, v = sorted(e["pair"])
        for w in (u, v):
            deg[w] = deg.get(w, 0) + 1
            adj.setdefault(w, []).append((u, v))
        si[(u, v)] = -2 - int(e["KC"])            # adjuncion en una superficie
    if len(edges) != n or sorted(deg.values()) != [2] * n:
        return dict(ok=False, why="%d aristas / grados %s, no un %d-ciclo"
                    % (len(edges), sorted(deg.values()), n), **out)
    # recorrer el ciclo para obtener la sucesion CICLICA de C^2
    seq, cur, prev = [], 0, None
    for _ in range(n):
        nxt = None
        for (u, v) in adj[cur]:
            e = (u, v)
            if e == prev:
                continue
            nxt = e
            break
        if nxt is None:
            return dict(ok=False, why="el ciclo no se recorre", **out)
        seq.append(si[nxt])
        prev = nxt
        cur = nxt[1] if nxt[0] == cur else nxt[0]
    can = canonical_seq(seq)
    return dict(ok=True, why="", surface=name_surface(can),
                selfint_cyclic=list(can), selfint=sorted(seq),
                KC=sorted(int(e["KC"]) for e in edges),
                edges=sorted(tuple(sorted(e["pair"])) for e in edges),
                nonprimitive=noprim, **out)


def canonical_seq(s):
    """Minimo sobre rotaciones y reflexiones: invariante del abanico."""
    n, best = len(s), None
    for q in (list(s), list(reversed(s))):
        for r in range(n):
            t = tuple(q[r:] + q[:r])
            if best is None or t < best:
                best = t
    return best


def name_surface(can):
    """Nombre de la superficie torica lisa con esa sucesion de C^2."""
    n = len(can)
    if can == canonical_seq([1, 1, 1]):
        return "P^2"
    if n == 4:
        a = max(can)
        if can == canonical_seq([0, -a, 0, a]):
            return "P^1 x P^1 = F_0" if a == 0 else "F_%d" % a
    # superficies con n rayos: buscarla entre los abanicos lisos conocidos
    try:
        from rigid_walls import enumerate_surfaces
        for s in enumerate_surfaces(max(n, 4), 6).get(n, []):
            if canonical_seq(list(s)) == can:
                return "torica de %d rayos, C^2=%s" % (n, list(can))
    except Exception:                                     # noqa: BLE001
        pass
    return "superficie C^2=%s" % list(can)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=4)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--md", type=int, default=6)
    ap.add_argument("--only-varying", action="store_true",
                    help="imprimir solo los casos donde la F_a CAMBIA")
    ap.add_argument("--out", default="hirzebruch_chambers.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from exact_chambers import exact_chambers
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data

    print("dim M = 2  <=>  D = 4c2 - c1^2 = 5.  Identificacion por "
          "C^2 = -2 - K_M.C,  F_a <-> {0,0,-a,+a}")
    print("")
    rows, seen = [], set()
    for name, rays in surfaces(a.min_rays, a.max_rays):
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        for c1 in product((0, 1), repeat=k):
            if all(x == 0 for x in c1):
                continue
            c1sq = iv(list(c1), list(c1))
            if (5 + c1sq) % 4:
                continue
            c2 = (5 + c1sq) // 4
            key = (tuple(map(tuple, rays)), tuple(c1), c2)
            if key in seen:
                continue
            seen.add(key)
            try:
                _w, ch = quiet(exact_chambers, rays, list(c1), c2)
            except Exception:                             # noqa: BLE001
                continue
            Hs = [H for _s, H in ch if H is not None]
            if len(Hs) < 2:
                continue                                  # hace falta variar
            per = [(H, identify(rays, H, c1, c2, a.md)) for H in Hs]
            good = [(H, r) for H, r in per if r.get("ok")]
            kinds = sorted({r["surface"] for _H, r in good})
            rec = dict(surface=name, rays=[list(r) for r in rays],
                       c1=list(c1), c2=c2, c1sq=c1sq,
                       n_chambers=len(Hs), n_identified=len(good),
                       kinds=kinds,
                       chambers=[dict(H=H, **{kk: vv for kk, vv in r.items()
                                              if kk != "nonprimitive"})
                                 for H, r in per])
            rows.append(rec)
            if a.only_varying and len(kinds) < 2:
                continue
            print("=" * 74)
            print("%s  rayos=%s  c1=%s c2=%d  c1^2=%d   %d camaras"
                  % (name, rec["rays"], list(c1), c2, c1sq, len(Hs)))
            for H, r in per:
                if r.get("ok"):
                    print("   H=%-14s -> %-14s  C^2 = %s   K_M.C = %s"
                          % (H, r["surface"], r["selfint"], r["KC"]))
                else:
                    print("   H=%-14s -> (%s)" % (H, r.get("why")))
            if len(kinds) >= 2:
                print("   *** LA SUPERFICIE CAMBIA ENTRE CAMARAS: %s ***"
                      % ", ".join(kinds))

    with io.open(os.path.join(HERE, a.out), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)
    var = [r for r in rows if len(r["kinds"]) >= 2]
    print("")
    print("=" * 74)
    print("casos dim 2 con >= 2 camaras: %d" % len(rows))
    print("casos donde la F_a CAMBIA al mover H: %d" % len(var))
    agg = {}
    for r in rows:
        agg[tuple(r["kinds"])] = agg.get(tuple(r["kinds"]), 0) + 1
    print("")
    print("  tipos observados por caso -> cuantos casos")
    for kk in sorted(agg, key=lambda z: -agg[z]):
        print("    %-40s %d" % (", ".join(kk) if kk else "(ninguno)", agg[kk]))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
