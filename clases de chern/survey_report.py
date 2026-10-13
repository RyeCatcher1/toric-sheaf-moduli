"""
survey_report.py -- informes rapidos sobre la poblacion cacheada por
rank_survey.py.  No recalcula NADA: todo sale de los pesos tangentes, los
Betti, el volumen y la estructura de componentes que ya estan en el JSON.

La caché tiene UNA FILA POR CAMARA, con `case_id` para agrupar, asi que se
pueden hacer las dos clases de pregunta:

    por CAMARA : "que fraccion de las camaras de dim 3 son GKM"
    por CASO   : "en cuantos casos el moduli fue P^n EN ALGUNA camara"

IDENTIFICACION DE P^n.  El perfil de Betti (1,1,...,1) es NECESARIO pero no
suficiente.  Se cierra con el volumen:  (-K_{P^n})^n = (n+1)^n, o sea 9, 64,
625 en dim 2, 3, 4.  Ambos datos estan cacheados.

    python survey_report.py
    python survey_report.py --pn        # solo el informe de P^n
"""
import argparse
import collections
import io
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "rank_survey_population.json")

PN_VOL = {1: 2, 2: 9, 3: 64, 4: 625, 5: 7776}


def parallel_pairs(ws):
    nz = [w for w in ws if tuple(w) != (0, 0)]
    return sum(1 for i in range(len(nz)) for j in range(i + 1, len(nz))
               if nz[i][0] * nz[j][1] - nz[i][1] * nz[j][0] == 0)


def is_gkm(r):
    """GKM = puntos fijos AISLADOS y pesos independientes 2 a 2 en cada uno."""
    cs = r.get("components") or []
    if not cs:
        return False
    if any((c.get("n_zero") or 0) > 0 for c in cs):
        return False
    return all(parallel_pairs(c["weights"]) == 0 for c in cs)


def betti_tuple(r):
    b = r.get("betti") or {}
    if not b:
        return ()
    n = max(int(k) for k in b) // 2
    return tuple(b.get(str(2 * i), 0) for i in range(n + 1))


def is_pn_profile(r):
    t = betti_tuple(r)
    return bool(t) and all(x == 1 for x in t)


def is_pn(r):
    """Perfil (1,..,1) Y volumen (n+1)^n."""
    if not is_pn_profile(r):
        return False
    d = r.get("dimM")
    try:
        v = int(str(r.get("volume")))
    except (TypeError, ValueError):
        return False
    return PN_VOL.get(d) == v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pn", action="store_true")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass
    rows = json.load(io.open(CACHE, encoding="utf-8"))
    ch = [r for r in rows if r.get("components")]
    cases = collections.defaultdict(list)
    for r in ch:
        cases[r.get("case_id")].append(r)
    print("caché: %d filas (= camaras), %d con componentes, %d CASOS "
          "distintos" % (len(rows), len(ch), len(cases)))
    print("")

    if not a.pn:
        print("=" * 74)
        print("GKM, POR CAMARA y POR CASO")
        print("")
        print("  dim  camaras  %GKM(cam)   casos  GKM en TODAS  GKM en ALGUNA"
              "  en NINGUNA")
        bd = collections.defaultdict(list)
        for r in ch:
            bd[r.get("dimM")].append(r)
        bc = collections.defaultdict(list)
        for cid, g in cases.items():
            bc[g[0].get("dimM")].append(g)
        for d in sorted(k for k in bd if k is not None):
            cams = bd[d]
            g = sum(1 for r in cams if is_gkm(r))
            cs = bc.get(d, [])
            allg = sum(1 for grp in cs if all(is_gkm(r) for r in grp))
            anyg = sum(1 for grp in cs if any(is_gkm(r) for r in grp))
            print("  %-4s %-8d %6.1f%%     %-6d %-13d %-14d %d"
                  % (d, len(cams), 100.0 * g / len(cams), len(cs), allg,
                     anyg, len(cs) - anyg))
        print("")
        print("  (un caso puede ser GKM en unas camaras y no en otras: por eso"
              " 'en TODAS' < 'en ALGUNA')")

        print("")
        print("=" * 74)
        print("EL MODULI CAMBIA ENTRE CAMARAS?")
        chg = collections.Counter()
        for cid, g in cases.items():
            if len(g) < 2:
                chg[("1 sola camara", g[0].get("dimM"))] += 1
                continue
            profs = {betti_tuple(r) for r in g}
            chg[("cambia" if len(profs) > 1 else "igual en todas",
                 g[0].get("dimM"))] += 1
        for k in sorted(chg, key=lambda z: (z[1] or 0, z[0])):
            print("    dim=%-3s %-18s %d casos" % (k[1], k[0], chg[k]))

    print("")
    print("=" * 74)
    print("P^n:  perfil de Betti (1,...,1)  +  volumen (n+1)^n")
    print("")
    prof_cam = [r for r in ch if is_pn_profile(r)]
    pn_cam = [r for r in ch if is_pn(r)]
    prof_case = [cid for cid, g in cases.items() if any(is_pn_profile(r)
                                                        for r in g)]
    pn_case = [cid for cid, g in cases.items() if any(is_pn(r) for r in g)]
    print("  camaras con perfil (1,..,1)          : %d de %d"
          % (len(prof_cam), len(ch)))
    print("  camaras CONFIRMADAS P^n (con volumen): %d" % len(pn_cam))
    print("  CASOS con P^n en ALGUNA camara       : %d de %d"
          % (len(pn_case), len(cases)))
    print("")
    print("  desglose por dimension:")
    dd = collections.Counter()
    for r in pn_cam:
        dd[r.get("dimM")] += 1
    for d in sorted(dd):
        print("    P^%s : %d camaras   (volumen esperado %d)"
              % (d, dd[d], PN_VOL.get(d, 0)))
    bad = [r for r in prof_cam if not is_pn(r)]
    print("")
    print("  perfil (1,..,1) pero NO confirmado: %d" % len(bad))
    for r in bad[:8]:
        print("    dim=%-3s %-10s c1=%-16s c2=%-3s H=%-14s vol=%-6s "
              "(esperado %s)"
              % (r.get("dimM"), r.get("surface"), str(r.get("c1")),
                 r.get("c2"), str(r.get("H")), r.get("volume"),
                 PN_VOL.get(r.get("dimM"))))
    print("")
    print("  casos con P^n en alguna camara -- que dan las OTRAS camaras:")
    shown = 0
    for cid in pn_case:
        g = cases[cid]
        if shown >= 6:
            break
        shown += 1
        r0 = g[0]
        print("    %-10s c1=%-16s c2=%-3s dim=%-3s (%d camaras)"
              % (r0.get("surface"), str(r0.get("c1")), r0.get("c2"),
                 r0.get("dimM"), len(g)))
        for r in g:
            print("        H=%-16s P_t=%-26s vol=%-6s %s"
                  % (str(r.get("H")), str(list(betti_tuple(r))),
                     r.get("volume"), "<-- P^%s" % r.get("dimM")
                     if is_pn(r) else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
