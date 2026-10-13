"""
measure_Bl6_cost.py -- cuanto costaria de verdad el caso de 12 rayos, SIN
correrlo entero.

Se genera la lista completa de vectores de deltas validos (barata: la
generacion por paridad cuesta centesimas), se toma una MUESTRA UNIFORME de
ellos -- uno de cada s, no los primeros, porque los primeros tienen deltas
pequenas, pocos rayos activos y arboles de particiones ridiculamente baratos,
y extrapolar desde ahi subestimaria el coste -- y se cronometra exactamente el
trabajo que hace search_stable por vector:

    A_vals  ->  rayos activos  ->  arbol de particiones estables  ->  c_2

Con eso se extrapola al total.  Tambien se reporta la distribucion del numero
de rayos ACTIVOS, que es lo que gobierna el tamano del arbol: el numero de
particiones de n elementos es Bell(n), y Bell(12) = 4 213 597.

    python measure_Bl6_cost.py --md 2
    python measure_Bl6_cost.py --md 4 --sample 400 --budget 120
"""
import argparse
import collections
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

RAYS = [(1, 0), (0, 1), (-1, 1), (-3, 2), (-2, 1), (-3, 1),
        (-1, 0), (0, -1), (1, -1), (3, -2), (2, -1), (3, -1)]
C1 = [-1, -1, -1, 0, 0, 2, 1, 3, 1, 2]
H = [2, 9, 8, 18, 12, 20, 10, 12, 4, 2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md", type=int, default=2)
    ap.add_argument("--sample", type=int, default=300)
    ap.add_argument("--budget", type=float, default=90.0)
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from betti_general import build_fan_from_rays, delta_vectors_parity
    from fast_arith import (c2_closed_lab, rgs_labels, stable_patterns_rgs)

    fan, D, M = build_fan_from_rays(RAYS)
    e, k = len(RAYS), len(fan.pic_basis)

    def ivec(d1, d2):
        return sum(d1[x] * d2[y] * M[x][y] for x in range(k) for y in range(k))

    hw = [ivec(H, D[i]) for i in range(e)]
    cones = [tuple(c) for c in fan.cones]

    t0 = time.time()
    dvs = list(delta_vectors_parity(e, k, a.md, C1, D))
    tgen = time.time() - t0
    N = len(dvs)
    print("12 rayos, rho=%d, md=%d" % (k, a.md))
    print("  vectores de deltas validos: %d   (generarlos: %.3f s)"
          % (N, tgen))

    step = max(1, N // a.sample)
    idx = list(range(0, N, step))
    print("  muestra UNIFORME: %d vectores (uno de cada %d)"
          % (len(idx), step))

    act_hist = collections.Counter()
    npat = 0
    done = 0
    t0 = time.time()
    for t in idx:
        if time.time() - t0 > a.budget:
            break
        deltas = dvs[t]
        A_vals = [0, 0] + [0] * (e - 2)
        ok = True
        for j in range(k):
            num = -(C1[j] + deltas[0] * D[0][j] + deltas[1] * D[1][j]
                    + deltas[j + 2])
            if num % 2:
                ok = False
                break
            A_vals[j + 2] = num // 2
        if not ok:
            print("  OJO: un vector fallo la paridad -> el generador esta mal")
            return 1
        A_vals = tuple(A_vals)
        active = [i for i in range(e) if deltas[i] > 0]
        act_hist[len(active)] += 1
        weighted = [hw[i] * deltas[i] for i in range(e)]
        total = sum(weighted)
        sA = [sum(A_vals[i] * D[i][j] for i in range(e)) for j in range(k)]
        sAD = [sum((A_vals[i] + deltas[i]) * D[i][j] for i in range(e))
               for j in range(k)]
        base = ivec(sA, sAD)
        for rg, _nb in stable_patterns_rgs(active, weighted, total):
            lab = rgs_labels(rg, active, e)
            c2_closed_lab(deltas, lab, cones, base)
            npat += 1
        done += 1
    el = time.time() - t0

    print("")
    print("  procesados %d de %d de la muestra en %.1f s" % (done, len(idx),
                                                             el))
    if not done:
        print("  (ni un vector completo dentro del presupuesto)")
        return 0
    per = el / done
    print("  particiones estables recorridas: %d  (%.0f por vector)"
          % (npat, npat / done))
    print("  coste por vector: %.4f s" % per)
    print("")
    print("  EXTRAPOLACION al total de %d vectores: %.0f s  (= %.1f min"
          " = %.2f h)" % (N, per * N, per * N / 60, per * N / 3600))
    print("")
    print("  rayos ACTIVOS (nonzero deltas) en la muestra -> frecuencia")
    for kk in sorted(act_hist):
        print("    %2d activos : %4d   (Bell(%d) acota el arbol)"
              % (kk, act_hist[kk], kk))
    return 0


if __name__ == "__main__":
    sys.exit(main())
