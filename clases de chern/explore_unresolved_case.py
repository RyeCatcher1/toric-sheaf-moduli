"""
explore_unresolved_case.py -- full dump of the GKM case whose graph stays
ambiguous even after using every chamber, plus one attempt to break it.

THE CASE
    surface  dP6, rays (1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)
    c1 = [1,0,0,1]  (Pic basis D3..D6),  c2 = 1,  dim M = 3
    H  = [1,3,3,2]  (one of 10 GKM chambers, all of them ambiguous)

All 8 fixed sheaves share A = (0,0,-1,-1,-1,-1) and Delta = (1,1,1,1,1,1):
the six rays are active and fall into 3 blocks.  They differ ONLY by which
rays share a line, i.e. by the 8 ways of cutting the hexagon of rays into 3
contiguous blocks.  That symmetry is what stops the GKM compatibility axiom
from choosing partners: 4 completions survive, with 2 different multisets of
K_M . C -- one of them Fano ({-2 x12}), the others not ({-2 x10, -4, 0}).

WHY OTHER CHAMBERS DO NOT HELP
There are 10 GKM chambers for this (c1, c2) but only 2 distinct fixed-point
sets, and NONE of the chambers is forced.  Chambers of the first kind are the
same moduli (same 8 sheaves, same 4 completions).  Chambers of the second kind
share only 2 sheaves; the single shared-to-shared edge would discriminate, but
the other chamber is ambiguous in exactly the same way, so both options stay
open.  See gkm_chamber_transfer.py for the proposition being applied.

WHAT THIS SCRIPT DOES
  --dump        the 8 fixed points, their tangent weights, the 4 completions
                with every edge and its K_M . C, and the chamber landscape
  --symmetry    act with the automorphisms of the fan (the hexagon symmetries
                realised in GL_2(Z)) on the fixed points and ask which
                completions are invariant.  The true graph must be, so a
                completion that is not is ruled out.

    python explore_unresolved_case.py --dump --symmetry
"""
import argparse
import io
import os
import re
import sys
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from betti_general import build_fan_from_rays

RAYS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
C1 = [1, 0, 0, 1]
C2 = 1
H = [1, 3, 3, 2]
MAXD = 3


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def blocks_of(pattern):
    return [tuple(int(x) for x in b.replace(" ", "").split(",") if x != "")
            for b in re.findall(r"frozenset\(\{([^}]*)\}\)", pattern)]


def load(H_=None, c1_=None):
    from loci_cache import get_loci
    H_ = H_ or H
    c1_ = c1_ or C1
    d = quiet(get_loci, RAYS, H_, c1_, C2, MAXD, verbose=False)
    pts = []
    for layer in d["layers"]:
        for ent in layer["entries"]:
            wts = []
            for w, mult in (ent.get("ext1_weights") or {}).items():
                if mult > 0:
                    wts.extend([tuple(int(x) for x in w)] * mult)
            pts.append(dict(d=layer["d"], A=tuple(ent["A"]),
                            Delta=tuple(ent["deltas"]),
                            pattern=str(ent["pattern"]),
                            blocks=frozenset(frozenset(b) for b in
                                             blocks_of(str(ent["pattern"]))),
                            weights=tuple(wts)))
    pts.sort(key=lambda p: (p["d"], p["A"], p["Delta"], sorted(map(sorted, p["blocks"]))))
    fps = [gkm_kx.FixedPoint(f"q{i}", list(p["weights"])) for i, p in enumerate(pts)]
    res = quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    return pts, fps, res, d["exp_dim"]


def dump(pts, fps, res, dim):
    print("=" * 78)
    print(f"dP6  c1={C1}  c2={C2}  H={H}   dim M = {dim}   "
          f"{len(pts)} fixed points")
    print("=" * 78)
    print("\nfixed points (all share A and Delta; only the line pattern differs):")
    for i, p in enumerate(pts):
        bl = " | ".join("{" + ",".join(map(str, sorted(b))) + "}"
                        for b in sorted(p["blocks"], key=lambda b: sorted(b)))
        print(f"  q{i}: A={list(p['A'])} D={list(p['Delta'])}   {bl}")
        print(f"      Ext^1 weights = {list(p['weights'])}")

    print(f"\nGKM hypotheses: isolated="
          f"{gkm_kx.check_finitely_many_fixed_points(fps)[0]}  "
          f"pairwise independent={gkm_kx.check_pairwise_independent(fps)[0]}")
    print(f"weight slots with several admissible partners: {res['n_multi']}")
    for s in res["slots"]:
        if s["status"] == "multiple":
            print(f"   at {s['point']} weight {s['chi']} -> "
                  + ", ".join(fps[j].name for j in s["targets"]))

    print(f"\ncompletions: {len(res['completions'])}  (unique={res['unique']})")
    for n, c in enumerate(res["completions"], 1):
        kc = {str(k): v for k, v in c["KC_multiset"].items()}
        print(f"\n  completion {n}:  K_M.C multiset = {kc}")
        for e in sorted(c["edges"], key=lambda e: e["pair"]):
            i, j = e["pair"]
            print(f"     {fps[i].name} -- {fps[j].name}   K_M.C = {e['KC']}")


def chamber_landscape():
    fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
    k = len(fan.pic_basis)

    def iv(x, y):
        return sum(x[p] * y[q] * int_matrix[p][q] for p in range(k) for q in range(k))

    print("\n" + "=" * 78)
    print("chamber landscape for this (c1, c2)")
    print("=" * 78)
    print(f"{'H':14s} {'#fix':>4s} {'forced':>6s} {'completions':>11s} "
          f"{'shared with H=[1,3,3,2]':>24s}")
    base = {p["blocks"] for p in load()[0]}
    for Hc in product(range(0, 5), repeat=k):
        Hc = list(Hc)
        if not any(Hc) or not all(iv(Hc, D_in_basis[i]) > 0 for i in range(6)):
            continue
        if iv(C1, Hc) % 2 == 0:
            continue
        pts, fps, res, _ = load(Hc)
        if not fps or not gkm_kx.check_finitely_many_fixed_points(fps)[0]:
            continue
        if not gkm_kx.check_pairwise_independent(fps)[0]:
            continue
        sh = len(base & {p["blocks"] for p in pts})
        print(f"{str(Hc):14s} {len(fps):4d} {str(res['unique']):>6s} "
              f"{len(res['completions']):11d} {sh:24d}")


def fan_automorphisms():
    """GL_2(Z) matrices permuting the rays of the fan."""
    out = []
    for a, b, c, d in product(range(-2, 3), repeat=4):
        if a * d - b * c not in (1, -1):
            continue
        perm = []
        ok = True
        for (x, y) in RAYS:
            img = (a * x + b * y, c * x + d * y)
            if img not in RAYS:
                ok = False
                break
            perm.append(RAYS.index(img))
        if ok and sorted(perm) == list(range(len(RAYS))):
            out.append(((a, b, c, d), tuple(perm)))
    # dedupe by permutation
    seen, uniq = set(), []
    for g, perm in out:
        if perm in seen:
            continue
        seen.add(perm)
        uniq.append((g, perm))
    return uniq


def symmetry(pts, fps, res):
    """Act with Aut(fan) on the fixed points and keep the invariant completions.

    sigma = (twist by L) o g*  is an automorphism of M_H(c1,c2) whenever

        g in Aut(fan),  g*H in the same chamber as H,
        g*c1 = c1 mod 2   (so L := (c1 - g*c1)/2 is integral),
        c2 + (g*c1).L + L^2 = c2   (the twist keeps c2).

    sigma is equivariant for the automorphism of T induced by g, so it maps
    1-dimensional orbits to 1-dimensional orbits and fixed points to fixed
    points: THE TRUE GKM GRAPH MUST BE INVARIANT under the induced vertex
    permutation.  A completion that is not invariant is ruled out.

    The twist changes neither Delta nor the line pattern (only A, and A is
    defined modulo the character twist anyway), so the vertex permutation is
    just the permutation of the rays acting on the pattern.

    NOTE: requiring g*c1 = c1 on the nose (an earlier version) leaves only 2
    symmetries and decides nothing; allowing the twist gives 6 and decides.
    """
    fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
    k = len(fan.pic_basis)

    def iv(x, y):
        return sum(Fraction(x[p]) * y[q] * int_matrix[p][q]
                   for p in range(k) for q in range(k))

    def push(cls, perm):
        out = [0] * k
        for j in range(k):
            src = D_in_basis[perm[j + 2]]
            for t in range(k):
                out[t] += cls[j] * src[t]
        return out

    idx = {p["blocks"]: i for i, p in enumerate(pts)}
    print("\n" + "=" * 78)
    print("automorphisms of the fan acting on the fixed points")
    print("=" * 78)
    usable = []
    for g, perm in fan_automorphisms():
        if push(H, perm) != H:
            continue                                  # another chamber
        c1i = push(C1, perm)
        if any((x - y) % 2 for x, y in zip(C1, c1i)):
            continue                                  # no integral twist
        L = [(x - y) // 2 for x, y in zip(C1, c1i)]
        if C2 + iv(c1i, L) + iv(L, L) != C2:
            continue                                  # twist moves c2
        im, ok = [], True
        for p in pts:
            nb = frozenset(frozenset(perm[r] for r in b) for b in p["blocks"])
            if nb not in idx:
                ok = False
                break
            im.append(idx[nb])
        if ok:
            usable.append((g, perm, tuple(im), L))
            print(f"  g={g} rays{perm} twist L={L} -> vertices {tuple(im)}")
    print(f"\n  usable symmetries: {len(usable)}")

    good = []
    for n, c in enumerate(res["completions"], 1):
        es = {frozenset(e["pair"]) for e in c["edges"]}
        inv = [{frozenset((im[i], im[j])) for i, j in (tuple(e) for e in es)} == es
               for _, _, im, _L in usable]
        kc = {str(x): y for x, y in c["KC_multiset"].items()}
        print(f"  completion {n}: K_M.C={kc}  invariant={inv}  all={all(inv)}")
        if all(inv):
            good.append(n)
    print(f"\n  completions compatible with the symmetry: {good}")
    if len(good) == 1:
        c = res["completions"][good[0] - 1]
        kc = {str(x): y for x, y in c["KC_multiset"].items()}
        amp = all(int(x) < 0 for x in kc)
        print(f"  => DECIDED.  K_M.C = {kc}   -K_M ample: {amp}")
    elif not good:
        print("  => none invariant: something is off, or H breaks the symmetry.")
    else:
        print("  => narrows but does not decide.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", action="store_true")
    ap.add_argument("--chambers", action="store_true")
    ap.add_argument("--symmetry", action="store_true")
    a = ap.parse_args()
    if not (a.dump or a.chambers or a.symmetry):
        a.dump = a.symmetry = True
    pts, fps, res, dim = load()
    if a.dump:
        dump(pts, fps, res, dim)
    if a.chambers:
        chamber_landscape()
    if a.symmetry:
        symmetry(pts, fps, res)


if __name__ == "__main__":
    main()
