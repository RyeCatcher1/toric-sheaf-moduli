"""
threefold_no_empty.py -- busca (X, c1, c2) con

    dim M_H(2,c1,c2) = 3   y   NINGUNA camara vacia.

dim = 4c2 - c1^2 - 3 = 3  <=>  D := 4c2 - c1^2 = 6  <=>  c1^2 = 2 mod 4,
y entonces c2 = (6 + c1^2)/4.

"Ninguna camara vacia" se consigue exactamente cuando ningun ruling F de X
tiene c1.F impar (ver empty_chambers.py: #camaras vacias = #rulings impares).
Asi que basta recorrer el NUCLEO de  Pic/2 -> F_2^r,  c1 |-> (c1.F_i).

Para cada candidato se comprueba de verdad, camara por camara, que el moduli
no es vacio, y se confirma la dimension y la palindromicidad con el ENSAMBLAJE
BB (betti_bb.assemble_entries), no sumando sobre estratos.

    python threefold_no_empty.py
    python threefold_no_empty.py --max-rays 6 --md 6
"""
import argparse
import io
import json
import os
import sys
from contextlib import redirect_stdout
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from empty_chambers import rulings                        # noqa: E402


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def poincare(rays, H, c1, c2, md):
    """P_t del moduli por el ensamblaje BB (sobre COMPONENTES conexas)."""
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return d["total"], None
    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    return d["total"], betti_dict(P_)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=4)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--md", type=int, default=6)
    ap.add_argument("--md-check", type=int, default=8)
    ap.add_argument("--out", default="threefold_no_empty.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from exact_chambers import exact_chambers
    from hunt_b5_nfree import surfaces
    from loci_cache import get_loci
    from toric_cert import surface_data

    hits, seen = [], set()
    for name, rays in surfaces(a.min_rays, a.max_rays):
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        rs = rulings(sd)
        for c1 in product((0, 1), repeat=k):
            if all(x == 0 for x in c1):
                continue
            if any(iv(list(c1), r["F"]) % 2 for r in rs):
                continue                                  # hay ruling impar
            c1sq = iv(list(c1), list(c1))
            if (6 + c1sq) % 4:
                continue                                  # no da dim 3
            c2 = (6 + c1sq) // 4
            key = (tuple(map(tuple, rays)), tuple(c1), c2)
            if key in seen:
                continue
            seen.add(key)
            try:
                _w, ch = quiet(exact_chambers, rays, list(c1), c2)
            except Exception:                             # noqa: BLE001
                continue
            if not ch:
                continue
            per = []
            for signs, H in ch:
                if H is None:
                    per.append((None, None, None))
                    continue
                tot, bet = poincare(rays, H, c1, c2, a.md)
                if tot == 0:
                    t2 = quiet(get_loci, rays, list(H), list(c1), c2,
                               a.md_check, verbose=False)["total"]
                    if t2:
                        tot, bet = poincare(rays, H, c1, c2, a.md_check)
                per.append((list(H), tot, bet))
            good = [(H, t, b) for H, t, b in per if H is not None]
            if not good or any(t == 0 for _H, t, _b in good):
                continue
            dims = {max(b) // 2 for _H, _t, b in good if b}
            pals = all(
                all(b.get(i, 0) == b.get(max(b) - i, 0) for i in b)
                for _H, _t, b in good if b)
            rec = dict(surface=name, rays=[list(r) for r in rays],
                       c1=list(c1), c2=c2, c1sq=c1sq, delta=4 * c2 - c1sq,
                       rho=k, n_rulings=len(rs), n_chambers=len(ch),
                       dims=sorted(dims), palindromic=pals,
                       chambers=[dict(H=H, loci=t,
                                      betti=({str(x): y for x, y in b.items()}
                                             if b else None))
                                 for H, t, b in per])
            hits.append(rec)
            print("=" * 72)
            print("%s  rayos=%s  autoint=%s  rho=%d"
                  % (name, rec["rays"], sd["si"], k))
            print("  c1=%s  c2=%d  c1^2=%d  D=%d  dim esperada=3"
                  % (list(c1), c2, c1sq, rec["delta"]))
            for r in rs:
                cf = iv(list(c1), r["F"])
                print("  ruling v=%s F=%s F^2=%d -K.F=%d  c1.F=%d (%s)"
                      % (r["v"], r["F"], r["F2"], r["mKF"], cf,
                         "IMPAR" if cf % 2 else "par"))
            for H, t, b in per:
                print("    H=%-14s loci=%-5s P_t=%s"
                      % (H, t, dict(sorted(b.items())) if b else None))
            print("  -> %d camaras, ninguna vacia;  dim(es) = %s;"
                  "  palindromico: %s"
                  % (len(ch), sorted(dims), pals))

    with io.open(os.path.join(HERE, a.out), "w", encoding="utf-8") as f:
        json.dump(hits, f, indent=1)
    print("")
    print("=" * 72)
    print("threefolds con NINGUNA camara vacia: %d" % len(hits))
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
