"""
check_fano_invariants.py -- comprobaciones INDEPENDIENTES de las aristas para
los Fano que encuentra search_fano_fp.py.

  1. int c_1 c_2 = 24 por Atiyah-Bott (M racional => chi(O_M) = 1 => Todd).
     Comprueba los pesos tangentes mismos.
  2. cota del indice por momentos: si -K = r H, el peso de -K en p es
     s_p = suma de pesos tangentes y r divide a s_p - s_q en el reticulo de
     caracteres para todo p, q.  r_mom = mcd de esas coordenadas >= indice.
  3. pseudoindice = min -K.C sobre las aristas, frente a gcd (= indice si las
     curvas invariantes generan H_2(M, Z)).

    python check_fano_invariants.py search_fano_fp.json search_fano_fp_dep.json
"""
import io
import json
import sys
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from math import gcd

from loci_cache import get_loci
import gkm_kx


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def c1c2_AB(pts, xis):
    vals = set()
    for xi in xis:
        tot = Fraction(0)
        for w in pts:
            x = [a * xi[0] + b * xi[1] for a, b in w]
            c1 = sum(x)
            c2 = sum(x[i] * x[j] for i in range(len(x)) for j in range(i + 1, len(x)))
            c3 = 1
            for v in x:
                c3 *= v
            tot += Fraction(c1 * c2, c3)
        vals.add(tot)
    return vals


def main(paths):
    xis = [gkm_kx.default_general_weight(2), gkm_kx.alt_general_weight(2)]
    seen, out = set(), Counter()
    for path in paths:
        for r in json.load(open(path))["rows"]:
            if not r["fano"]:
                continue
            key = (str(r["rays"]), str(r["c1"]), r["c2"], str(r["H"]))
            if key in seen:
                continue
            seen.add(key)
            d = quiet(get_loci, [tuple(x) for x in r["rays"]], r["H"], r["c1"],
                      r["c2"], r.get("max_delta", 4), verbose=False)
            pts = []
            for L in d["layers"]:
                for en in L["entries"]:
                    w = []
                    for kk, m in (en.get("ext1_weights") or {}).items():
                        w += [tuple(int(x) for x in kk)] * m
                    pts.append(w)        # todos aislados en estos casos
            cc = c1c2_AB(pts, xis)
            s = [(sum(w[0] for w in p), sum(w[1] for w in p)) for p in pts]
            rmom = 0
            for p in s[1:]:
                rmom = gcd(rmom, gcd(abs(p[0] - s[0][0]), abs(p[1] - s[0][1])))
            kcs = [int(x) for e in r["edges"] for x in e["mKC"]]
            row = (r["known"], r["gkm"].split(" (")[0].split(",")[0],
                   "c1c2=" + ",".join(str(x) for x in cc),
                   f"idx(gcd)={r['index']}", f"pseudo(min)={min(kcs)}",
                   f"cota momentos={rmom}")
            out[row] += 1
    for k, v in sorted(out.items(), key=str):
        print(f"  x{v:3d}  " + "  ".join(map(str, k)))


if __name__ == "__main__":
    main(sys.argv[1:])
