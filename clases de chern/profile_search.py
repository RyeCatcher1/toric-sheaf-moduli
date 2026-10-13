"""
profile_search.py -- donde se va el tiempo en una busqueda de moduli, para
decidir que optimizar antes de lanzar un barrido grande.

Mide, por caso, las cinco etapas del pipeline:

  1. exact_chambers        enumeracion exacta de camaras (LP sobre Q)
  2. get_loci              enumeracion de datos de Klyachko + Ext^1  (lo gordo)
  3. assemble_entries      ensamblaje BB -> Betti  (de ahi sale e(M))
  4. km_top_via_localizac. (-K_M)^dim por Atiyah-Bott
  5. root_system_test      test de raices de A_2

y con --prof desglosa la etapa 2 por funcion con cProfile, que es la unica
forma de saber si el coste esta en ENUMERAR o en calcular Ext^1.

OJO: get_loci esta cacheado en disco, asi que se fuerza force=True para medir
el coste real.  En un barrido la cache ayuda solo si repites (rays,H,c1,c2,md).

    python profile_search.py
    python profile_search.py --prof --case 2
    python profile_search.py --scaling        # coste vs #rayos y vs max_delta
"""
import argparse
import io
import os
import sys
import time
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# (etiqueta, rayos, c1, c2, H)  -- todos con dim M = 3
CASES = [
    ("F0 / 4 rayos  (-> P^3)",
     [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 1], 2, [1, 2]),
    ("dP7 / 5 rayos (-> V_7)",
     [(1, 0), (0, 1), (-1, 1), (0, -1), (1, -1)], [1, 1, 0], 2, [1, 3, 1]),
    ("dP6 / 6 rayos (-> (P^1)^3)",
     [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)], [1, 0, 0, 1], 1,
     [1, 3, 3, 2]),
    ("P2+3 / 6 rayos, c2=1",
     [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)], [1, 0, 0, 0], 1,
     [1, 3, 2, 1]),
]


def stages(rays, H, c1, c2, md, force=True):
    from betti_bb import HD_of, assemble_entries, betti_dict
    from exact_chambers import exact_chambers
    from loci_cache import get_loci
    import gkm_kx
    from find_PT_P2 import root_system_test
    t = {}

    t0 = time.time()
    _w, ch = quiet(exact_chambers, rays, list(c1), c2)
    t["1 exact_chambers"] = time.time() - t0

    t0 = time.time()
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, force=force,
              verbose=False)
    t["2 get_loci (enum + Ext^1)"] = time.time() - t0
    loci = [en for L in d["layers"] for en in L["entries"]]

    t0 = time.time()
    if loci:
        P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
        bet = betti_dict(P_)
    else:
        bet = {}
    t["3 ensamblaje BB (Betti, e)"] = time.time() - t0

    pts = []
    for en in loci:
        w = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                w.extend([tuple(int(x) for x in kk)] * m)
        pts.append(w)

    t0 = time.time()
    vol = None
    if pts and not any(en.get("n_zero", 0) > 0 for en in loci):
        fps = [gkm_kx.FixedPoint("p%d" % i, w) for i, w in enumerate(pts)]
        try:
            vol, _ = quiet(gkm_kx.km_top_via_localization, fps, 3,
                           [gkm_kx.default_general_weight(2),
                            gkm_kx.alt_general_weight(2)])
        except Exception:                                 # noqa: BLE001
            vol = None
    t["4 (-K)^3 localizacion"] = time.time() - t0

    t0 = time.time()
    rok, _why = root_system_test(pts)
    t["5 test de raices"] = time.time() - t0

    # el grafo GKM, que NO hace falta para identificar P(T_P2)
    t0 = time.time()
    try:
        fps = [gkm_kx.FixedPoint("p%d" % i, w) for i, w in enumerate(pts)]
        quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    except Exception:                                     # noqa: BLE001
        pass
    t["(extra) grafo GKM build_edges"] = time.time() - t0

    return t, dict(n_chambers=len(ch), n_loci=len(loci),
                   betti=dict(sorted(bet.items())), e=sum(bet.values()),
                   volume=str(vol), root_ok=rok)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md", type=int, default=6)
    ap.add_argument("--case", type=int, default=None)
    ap.add_argument("--prof", action="store_true",
                    help="cProfile de la etapa 2 (enumeracion vs Ext^1)")
    ap.add_argument("--scaling", action="store_true")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    cases = CASES if a.case is None else [CASES[a.case - 1]]

    print("=" * 76)
    print("COSTE POR ETAPA   (max_delta = %d, get_loci forzado sin cache)"
          % a.md)
    for lbl, rays, c1, c2, H in cases:
        t, info = stages(rays, H, c1, c2, a.md)
        tot = sum(v for k, v in t.items() if not k.startswith("(extra)"))
        print("")
        print("  %s   %d rayos, c1=%s c2=%d H=%s" % (lbl, len(rays), c1, c2, H))
        print("     loci=%d  e=%s  Betti=%s  (-K)^3=%s  raices=%s"
              % (info["n_loci"], info["e"], info["betti"], info["volume"],
                 info["root_ok"]))
        for k in sorted(t):
            pct = (100.0 * t[k] / tot) if tot else 0.0
            bar = "#" * int(pct / 2)
            print("     %-30s %8.3f s  %5.1f%%  %s"
                  % (k, t[k], pct if not k.startswith("(extra)") else 0, bar))
        print("     %-30s %8.3f s" % ("TOTAL (etapas 1-5)", tot))

    if a.prof:
        print("")
        print("=" * 76)
        print("DESGLOSE de get_loci por funcion (cProfile, tiempo acumulado)")
        import cProfile
        import pstats
        from loci_cache import get_loci
        lbl, rays, c1, c2, H = cases[0]
        pr = cProfile.Profile()
        pr.enable()
        quiet(get_loci, rays, list(H), list(c1), c2, a.md, force=True,
              verbose=False)
        pr.disable()
        s = io.StringIO()
        pstats.Stats(pr, stream=s).sort_stats("cumulative").print_stats(18)
        for line in s.getvalue().splitlines():
            if line.strip():
                print("  " + line)

    if a.scaling:
        print("")
        print("=" * 76)
        print("ESCALADO en max_delta  (caso %s)" % CASES[2][0])
        lbl, rays, c1, c2, H = CASES[2]
        from loci_cache import get_loci
        prev = None
        for md in (3, 4, 5, 6, 7, 8):
            t0 = time.time()
            d = quiet(get_loci, rays, list(H), list(c1), c2, md, force=True,
                      verbose=False)
            dt = time.time() - t0
            fac = ("x%.1f" % (dt / prev)) if prev else ""
            print("     md=%-3d %8.3f s  %s   loci=%d"
                  % (md, dt, fac, d["total"]))
            prev = dt
        print("")
        print("ESCALADO en numero de rayos  (c2=1, md=%d)" % a.md)
        from hunt_b5_nfree import surfaces
        from toric_cert import surface_data
        from exact_chambers import exact_chambers
        for n in (3, 4, 5, 6, 7):
            got = [(nm, r) for nm, r in surfaces(n, n)]
            if not got:
                continue
            nm, rays = got[0]
            sd = surface_data(rays)
            k = sd["k"]
            c1 = [1] + [0] * (k - 1)
            c1sq = sd["iv"](c1, c1)
            c2 = max(1, -(-(3 + c1sq) // 4))
            t0 = time.time()
            _w, ch = quiet(exact_chambers, rays, c1, c2)
            tc = time.time() - t0
            Hs = [h for _s, h in ch if h is not None]
            if not Hs:
                print("     %d rayos: sin camara con H impar" % n)
                continue
            t0 = time.time()
            d = quiet(get_loci, rays, list(Hs[0]), c1, c2, a.md, force=True,
                      verbose=False)
            tl = time.time() - t0
            print("     %d rayos (%s)  camaras=%-3d  exact_chambers %6.3f s  "
                  "get_loci %8.3f s   loci=%d"
                  % (n, nm, len(ch), tc, tl, d["total"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
