"""
check_product_sensitivity.py -- is the BB check actually SHARP for a given
component type, or would a wrong P_t(F_alpha) have passed too?

For every component of type (b, n_free) the assembly uses

    P_t(F_alpha) = P_t((P^1)^b //_w PGL_2) * (1+t^2)^{n_free}.

This script re-assembles P_t(Mbar) with that factor REPLACED by alternatives
(wrong b_2, missing fibre, ...) and reports palindromicity and
lambda-independence for each.  If only the product formula passes, the
global tests genuinely confirm it at the level of Betti numbers.  (They can
not tell apart different Hirzebruch surfaces F_a: all have (1+t^2)^2.)

First verified case (2026-09-17), b=4, n_free=1, F_alpha = Mbar_{0,4} x P^1:
    python check_product_sensitivity.py \
        --rays "(1,0),(2,1),(1,1),(0,1),(-1,-1),(0,-1)" \
        --H 1,3,2,1 --c1 0,0,0,1 --c2 3 --max-delta 7 --b 4 --nfree 1

Alternatives are given as half-degree Betti lists, e.g. --alt 1,1,1 --alt 1,3,1
(default: b_2 - 1, b_2 + 1, and the bare base without the fibre).
"""
import argparse
import contextlib
import io
import os
import random
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import betti_bb
from betti_corrected import _blocks, _fmt, _pal, _polymul_add
from loci_cache import get_loci
from polygon_space import polygon_poincare
from verify_bb import _npm


def _times_p1(F, n):
    for _ in range(n):
        F = [(F[i] if i < len(F) else 0) + (F[i - 1] if i else 0)
             for i in range(len(F) + 1)]
    return F


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rays", required=True)
    ap.add_argument("--H", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    ap.add_argument("--max-delta", type=int, required=True)
    ap.add_argument("--b", type=int, required=True, help="component type: blocks")
    ap.add_argument("--nfree", type=int, required=True, help="component type: n_free")
    ap.add_argument("--alt", action="append", default=[],
                    help="alternative P_t(F) as comma-separated Betti numbers")
    ap.add_argument("--n-lambda", type=int, default=30)
    argv = sys.argv[1:]
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--H") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}"); i += 2
        else:
            fx.append(argv[i]); i += 1
    a = ap.parse_args(fx)

    rays = [(int(x), int(y)) for x, y in
            re.findall(r"\((-?\d+),\s*(-?\d+)\)", a.rays)]
    H = [int(x) for x in a.H.split(",")]
    c1 = [int(x) for x in a.c1.split(",")]
    with contextlib.redirect_stdout(io.StringIO()):
        d = get_loci(rays, H, c1, a.c2, a.max_delta, verbose=False)
    HD = betti_bb.HD_of(rays, H)
    ents = [e for L in d["layers"] for e in L["entries"]]

    allw = {w for e in ents for w, c in (e["ext1_weights"] or {}).items()
            if c and w != (0, 0)}
    rng = random.Random(1)
    lams = [(1, 10 ** 6)]
    while len(lams) < a.n_lambda:
        l = (rng.randint(-60, 60), rng.randint(-60, 60))
        if l != (0, 0) and all(w[0] * l[0] + w[1] * l[1] for w in allw):
            lams.append(l)

    n_target = 0
    true_F = None

    def assemble(lam, override):
        nonlocal n_target, true_F
        P, n_target = [], 0
        for e in ents:
            npl, nz = _npm(e["ext1_weights"], lam)
            if nz == 0:
                _polymul_add(P, [1], npl, 1)
                continue
            nf = (e.get("config") or {}).get("n_free", 0)
            bl = [b for b in (_blocks(e["pattern"]) or []) if b]
            nb = len(bl)
            if max(nb - 3, 0) + nf != nz:
                continue
            Fb, _ = polygon_poincare(
                nb, [sum(HD[i] * e["deltas"][i] for i in b) for b in bl])
            Fb = _times_p1(Fb, nf)
            if (nb, nf) == (a.b, a.nfree):
                n_target += 1
                true_F = Fb
                if override is not None:
                    Fb = override
            _polymul_add(P, Fb, npl, 1)
        return P

    ref = assemble(lams[0], None)
    if not n_target:
        print(f"no component of type (b={a.b}, n_free={a.nfree}) in this moduli")
        return
    alts = [[int(x) for x in s.split(",")] for s in a.alt]
    if not alts:
        b2 = true_F[1] if len(true_F) > 1 else 0
        base = _times_p1([1], 0) if a.b <= 3 else None
        alts = []
        if len(true_F) > 2:
            alts.append([true_F[0], b2 - 1] + true_F[2:])
            alts.append([true_F[0], b2 + 1] + true_F[2:])
        if a.nfree:
            Fb_base = true_F
            for _ in range(1):          # drop one P^1 factor: divide by (1+t^2)
                q, r = [], list(Fb_base)
                for k in range(len(r) - 1):
                    q.append(r[k]); r[k + 1] -= r[k]
                Fb_base = q
            alts.append(Fb_base)

    print(f"dim M = {d['exp_dim']}   loci = {d['total']}   "
          f"components of type (b={a.b}, n_free={a.nfree}): {n_target}")
    print(f"{'P_t(F) used':34s} {'P_t(Mbar)':70s} pal   lambdas off")
    for label, F in [(f"{_fmt(true_F)}  [product formula]", None)] + \
                    [(_fmt(F), F) for F in alts]:
        base = assemble(lams[0], F)
        bad = sum(1 for l in lams if assemble(l, F) != base)
        print(f"{label:34s} {_fmt(base):70s} {str(_pal(base)):5s} {bad}/{len(lams)}")


if __name__ == "__main__":
    main()
