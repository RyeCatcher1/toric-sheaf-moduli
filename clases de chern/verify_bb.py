"""
verify_bb.py -- falsification suite for the BB assembly rule used in betti_bb.py.

The rule under test:
    a stratum with Klyachko pattern of b blocks, n_free free Hecke lines and
    n_0 > 0 is the GENERIC point of its connected fixed component
        <=>  (b - 3) + n_free == n_0,
    and then  F_alpha = ((P^1)^b //_w PGL_2) x (P^1)^{n_free}.

Tests (any one can kill the rule):

 T0   n_0 does not depend on the generic 1-PS lambda.
 Tref the reference lambda reproduces the stored n_+, n_0.
 T1   lambda-independence of P_t(Mbar).  n_+ depends on lambda, P_t must not;
      a wrong grouping into components generically breaks this.
 T2   every DISCARDED stratum lies in some kept component, either as a LINE
      boundary (a predicted GIT-stable coarsening of the pattern, same
      n_free) or as a HECKE boundary (fewer free Hecke lines, over the same
      pattern or a predicted coarsening).
 T3   no stratum has (b-3) + n_free > n_0 (no more moduli than Ext^1 allows).
 T4   n_+, n_0 agree between a component and every stratum lying in it.
 T5   the LINE boundary of every component is filled EXACTLY (|predicted|
      strata, no deficit, no surplus); HECKE boundary strata are counted and
      reported (the model does not predict how many special points a Hecke
      line has).  Polynomial capacitated matching -- the earlier recursive
      backtracking was exponential and hung on a 3458-stratum case.

Long phases print their stage and a progress/ETA line (progress_eta.py).

Usage:
    python verify_bb.py --rays "(1,0),(0,1),(-1,0),(-1,-1),(0,-1)" \
        --H 2,3,2 --c1 -2,-1,2 --c2 0 --max-delta 3
"""
import os
import random
import sys
from collections import Counter, defaultdict
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from loci_cache import get_loci
from betti_general import build_fan_from_rays
from polygon_space import polygon_poincare
from betti_corrected import _blocks, _fmt, _pal, _polymul_add
from progress_eta import Progress, stage


def _npm(ext1, lam):
    """(n_plus, n_zero) of the Ext^1 weights w.r.t. the 1-PS lam."""
    npl = nz = 0
    if not ext1:
        return 0, 0
    for (e1, e2), c in ext1.items():
        s = e1 * lam[0] + e2 * lam[1]
        if s > 0:
            npl += c
        elif s == 0:
            nz += c
    return npl, nz


def _is_generic(entries, lam):
    """lam is generic iff no NONZERO Ext^1 weight is killed by it."""
    for ent in entries:
        for (e1, e2), c in (ent["ext1"] or {}).items():
            if (e1, e2) != (0, 0) and e1 * lam[0] + e2 * lam[1] == 0:
                return False
    return True


def _coarsens(fine, coarse):
    """True iff every block of `fine` sits inside a block of `coarse`
    (and the two partitions cover the same set)."""
    if set().union(*fine) != set().union(*coarse):
        return False
    for b in fine:
        if not any(set(b) <= set(c) for c in coarse):
            return False
    return True


def run(rays, H, c1, c2, max_delta, n_lambda=40, seed=0, verbose=True,
        show_components=40):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e, k = len(rays), len(fan.pic_basis)

    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y] for x in range(k) for y in range(k))

    HD = [iv(H, D_in_basis[i]) for i in range(e)]

    d = get_loci(rays, H, c1, c2, max_delta, verbose=verbose)
    layers, exp_dim = d["layers"], d["exp_dim"]

    flat = []
    for layer in layers:
        for ent in layer["entries"]:
            bl = _blocks(ent["pattern"])
            blocks = [b for b in bl if b] if bl else []
            flat.append({
                "d": layer["d"], "A": tuple(ent["A"]), "Delta": tuple(ent["deltas"]),
                "pattern": ent["pattern"], "blocks": blocks, "b": len(blocks),
                "ext1": ent["ext1_weights"],
                "n_plus": ent["n_plus"], "n_zero": ent["n_zero"],
                "n_free": (ent.get("config") or {}).get("n_free", 0),
                "config": ent.get("config"),
            })

    ok = {}

    # ---------------- T3: no over-freedom -------------------------------
    bad3 = [f for f in flat
            if f["b"] and max(f["b"]-3,0) + f["n_free"] > f["n_zero"]]
    ok["T3 no (b-3)+n_free > n_0"] = (not bad3, f"{len(bad3)} violations")

    # ---------------- classify kept / discarded -------------------------
    kept, disc, iso = [], [], []
    for f in flat:
        if f["n_zero"] == 0:
            iso.append(f)
        elif f["b"] and max(f["b"]-3,0) + f["n_free"] == f["n_zero"]:
            kept.append(f)
        else:
            disc.append(f)

    # ---------------- predicted boundary of each kept component ---------
    # F_alpha = (P^1)^b //_w PGL_2.  Its boundary strata are the GIT-STABLE
    # collisions: coarsen the b blocks by merging disjoint subsets S, each
    # merged S allowed only when 2*w(S) <= W (otherwise that collision is
    # unstable and simply is not a point of F_alpha), and >= 3 blocks must
    # survive.  c1.H odd => no strictly semistable => 2*w(S) = W never
    # happens, so of each complementary pair exactly one side is stable.
    def predicted_boundary(f):
        blocks = [frozenset(b) for b in f["blocks"]]
        w = [sum(HD[i] * f["Delta"][i] for i in b) for b in blocks]
        W = sum(w)
        out = {}
        nb = len(blocks)

        def rec(idx, cur, curw):
            if idx == nb:
                if 3 <= len(cur) < nb:
                    key = frozenset(frozenset().union(*[blocks[t] for t in grp])
                                    for grp in cur)
                    out[key] = [sorted(frozenset().union(*[blocks[t] for t in grp]))
                                for grp in cur]
                return
            for gi in range(len(cur)):
                nw = curw[gi] + w[idx]
                if 2 * nw <= W:
                    cur[gi].append(idx); curw[gi] += w[idx]
                    rec(idx + 1, cur, curw)
                    cur[gi].pop(); curw[gi] -= w[idx]
            cur.append([idx]); curw.append(w[idx])
            rec(idx + 1, cur, curw)
            cur.pop(); curw.pop()

        rec(0, [], [])
        return out

    with stage(f"predicted boundaries of {len(kept)} components"):
        pred = [predicted_boundary(f) for f in kept]
    own = [frozenset(frozenset(b) for b in f["blocks"]) for f in kept]

    # ---------------- T2 / T4 / T5 --------------------------------------
    # A discarded stratum g can lie in a kept component K in two ways:
    #   LINE  : the lines of K collided -- the pattern of g is a predicted
    #           stable coarsening of the pattern of K, with the same n_free;
    #   HECKE : a free Hecke line of K specialised -- g has FEWER free lines
    #           (n_free(g) < n_free(K)), over the pattern of K itself or over
    #           one of its predicted coarsenings.
    # Either way it must carry the same (n_+, n_0) as K  [BB local constancy].
    by_ad = defaultdict(list)
    for i, f in enumerate(kept):
        by_ad[(f["A"], f["Delta"])].append(i)

    orphans, nolc = [], []
    line_c, hecke_c = [], []
    with stage(f"T2/T4 parent search ({len(disc)} discarded x {len(kept)} kept)"):
        for j, g in enumerate(disc):
            gk = frozenset(frozenset(b) for b in g["blocks"])
            lc, hc, geom = [], [], False
            for i in by_ad.get((g["A"], g["Delta"]), ()):
                f = kept[i]
                is_line = gk in pred[i] and g["n_free"] == f["n_free"]
                is_hecke = ((gk in pred[i] or gk == own[i])
                            and g["n_free"] < f["n_free"])
                if not (is_line or is_hecke):
                    continue
                geom = True
                if (f["n_plus"], f["n_zero"]) != (g["n_plus"], g["n_zero"]):
                    continue
                (lc if is_line else hc).append(i)
            line_c.append(lc)
            hecke_c.append(hc)
            if not geom:
                orphans.append(g)
            elif not lc and not hc:
                nolc.append(j)      # sits in a component but n_+ disagrees: fatal

    ok["T2 every discarded stratum is a predicted boundary point"] = (
        not orphans, f"{len(orphans)} orphans")
    ok["T4 n_+, n_0 locally constant on each component"] = (
        not nolc, f"{len(nolc)} strata violate local constancy")

    # T5: the LINE boundary of every component is predicted exactly
    # (|pred[i]| strata, no deficit, no surplus); HECKE boundary strata are
    # allowed in any number (how many special points a Hecke line has is not
    # predicted by the model -- they are counted and reported instead).
    #
    # Capacitated bipartite matching (Kuhn), polynomial.  The old version was
    # recursive backtracking over all discarded strata: exponential as soon as
    # a perfect assignment does not exist, which hung for over half an hour on
    # a 3458-stratum case.  Strata with no HECKE option are matched first; by
    # the matroid property of transversal matchings this finds a maximum
    # matching covering them whenever one exists.
    need = [len(pk) for pk in pred]
    assign = [None] * len(disc)
    kind = [None] * len(disc)
    holders = defaultdict(list)
    sys.setrecursionlimit(max(10000, sys.getrecursionlimit()))

    def try_assign(j, seen):
        for i in line_c[j]:
            if i in seen:
                continue
            seen.add(i)
            if len(holders[i]) < need[i]:
                holders[i].append(j)
                assign[j] = i
                return True
            for j2 in list(holders[i]):
                if try_assign(j2, seen):
                    holders[i].remove(j2)
                    holders[i].append(j)
                    assign[j] = i
                    return True
        return False

    order = sorted((j for j in range(len(disc)) if line_c[j]),
                   key=lambda j: (bool(hecke_c[j]), len(line_c[j])))
    with stage(f"T5 boundary matching ({len(order)} line-type strata)"):
        prog = Progress(len(order), "T5 matching", every=10.0)
        for j in order:
            if assign[j] is None:
                try_assign(j, set())
            prog.step()
        prog.finish()
    for j in range(len(disc)):
        if assign[j] is not None:
            kind[j] = "line"
        elif hecke_c[j]:
            assign[j], kind[j] = hecke_c[j][0], "hecke"

    line_only_unmatched = [j for j in order
                           if not hecke_c[j] and kind[j] != "line"]
    unsat = [i for i in range(len(kept)) if len(holders[i]) != need[i]]
    unplaced = [j for j in range(len(disc)) if assign[j] is None]
    n_hecke = sum(1 for k_ in kind if k_ == "hecke")
    matched = not (line_only_unmatched or unsat or unplaced)
    ok["T5 discarded strata exactly fill every component's boundary"] = (
        matched,
        f"line need={sum(need)} got={sum(len(v) for v in holders.values())}, "
        f"{len(unsat)} components unsaturated, {n_hecke} Hecke-boundary, "
        f"{len(unplaced)} unplaced")

    # ---------------- assembly (as betti_bb) + census -------------------
    def assemble(lam):
        P = []
        for f in iso:
            npl, nz = _npm(f["ext1"], lam)
            _polymul_add(P, [1], npl, 1)
        for f in kept:
            npl, nz = _npm(f["ext1"], lam)
            w_eff = [sum(HD[i] * f["Delta"][i] for i in blk) for blk in f["blocks"]]
            Fb, _ = polygon_poincare(f["b"], w_eff)
            for _ in range(f["n_free"]):
                Fb = [(Fb[i] if i < len(Fb) else 0) + (Fb[i-1] if i else 0)
                      for i in range(len(Fb)+1)]
            _polymul_add(P, Fb, npl, 1)
        return P

    def assemble_raw(lam):
        P = []
        for f in flat:
            npl, nz = _npm(f["ext1"], lam)
            _polymul_add(P, [comb(nz, j) for j in range(nz + 1)], npl, 1)
        return P

    # ---------------- T1: lambda-independence ---------------------------
    # reference lambda = the pipeline's own convention (lex: e2 first, then
    # e1) == (1, N) for N huge.  NOTE (0,1) is NOT generic: it kills every
    # weight with e2=0, which is exactly what the lex rule breaks ties on.
    rng = random.Random(seed)
    lams, tries = [(1, 10 ** 6)], 0
    # every nonzero Ext^1 weight, once -- genericity is a property of this
    # set, so there is no need to rescan all strata for every trial lambda
    allw = {w for f in flat for w, c in (f["ext1"] or {}).items()
            if c and w != (0, 0)}
    with stage(f"choosing {n_lambda} generic lambdas ({len(allw)} distinct weights)"):
        while len(lams) < n_lambda and tries < 4000:
            tries += 1
            lam = (rng.randint(-60, 60), rng.randint(-60, 60))
            if lam == (0, 0) or lam in lams:
                continue
            if all(w[0] * lam[0] + w[1] * lam[1] != 0 for w in allw):
                lams.append(lam)

    base = assemble(lams[0])
    base_raw = assemble_raw(lams[0])
    bad1, bad1_raw = [], []
    with stage(f"T1 lambda-independence ({len(lams)} generic lambdas)"):
        prog = Progress(len(lams), "T1 lambdas", every=10.0)
        for l in lams:
            if assemble(l) != base:
                bad1.append(l)
            if assemble_raw(l) != base_raw:
                bad1_raw.append(l)
            prog.step()
        prog.finish()
    ok["T1 P_t independent of the 1-PS lambda"] = (
        not bad1, f"{len(bad1)}/{len(lams)} lambdas disagree")

    # n_0 must itself be lambda-independent
    bad0 = []
    for f in flat:
        for l in lams:
            if _npm(f["ext1"], l)[1] != f["n_zero"]:
                bad0.append((f, l))
                break
    ok["T0 n_0 independent of lambda"] = (not bad0, f"{len(bad0)} strata vary")

    # sanity: the reference lambda must reproduce the pipeline's own n_+/n_0
    bad_ref = [f for f in flat
               if _npm(f["ext1"], lams[0]) != (f["n_plus"], f["n_zero"])]
    ok["Tref reference lambda reproduces stored n_+, n_0"] = (
        not bad_ref, f"{len(bad_ref)} strata differ")

    if verbose:
        print(f"\n{'='*74}")
        print(f"dim M = {exp_dim}   strata = {len(flat)}   "
              f"(isolated {len(iso)} | kept {len(kept)} | discarded {len(disc)})")
        print(f"generic lambdas tested: {len(lams)}")
        print(f"{'='*74}")
        for name, (good, info) in ok.items():
            print(f"  [{'PASS' if good else 'FAIL'}] {name:<52} {info}")

        print(f"\n  --- components and their boundaries "
              f"(first {show_components} of {len(kept)}) ---")
        for i, f in enumerate(kept[:show_components]):
            w_eff = [sum(HD[t] * f["Delta"][t] for t in b) for b in f["blocks"]]
            print(f"    K{i}: d={f['d']} n+={f['n_plus']} dim={f['n_zero']} "
                  f"b={f['b']} n_free={f['n_free']} w={w_eff} "
                  f"A={list(f['A'])} D={list(f['Delta'])}")
            print(f"         generic: {[sorted(b) for b in f['blocks']]}")
            for key, blk in pred[i].items():
                owner = [j for j in holders[i]
                         if frozenset(frozenset(b) for b in disc[j]["blocks"]) == key]
                for j in owner:
                    print(f"         bdry  : {blk}  <- D{j} (d={disc[j]['d']}, "
                          f"n+={disc[j]['n_plus']})")
                if not owner:
                    print(f"         bdry  : {blk}  <- *** NOT FOUND ***")
            hk = [j for j in range(len(disc))
                  if kind[j] == "hecke" and assign[j] == i]
            if f["n_free"] or hk:
                print(f"         Hecke-boundary strata: {len(hk)}  "
                      f"(n_free of those: "
                      f"{sorted(Counter(disc[j]['n_free'] for j in hk).items())})")
        if len(kept) > show_components:
            print(f"    ... {len(kept) - show_components} more components "
                  f"(use --show-components)")
        if unplaced:
            print(f"    UNPLACED discarded strata: {unplaced[:20]}"
                  + (" ..." if len(unplaced) > 20 else ""))
        if unsat:
            print("    UNSATURATED components: "
                  + ", ".join(f"K{i}({len(holders[i])}/{need[i]})"
                              for i in unsat[:20]))

        print(f"\n  component census  (b = #blocks of the generic pattern, "
              f"n_free = free Hecke lines;  dim F = (b-3) + n_free)")
        cens = Counter()
        prod_like = Counter()
        for f in kept:
            w_eff = [sum(HD[i] * f["Delta"][i] for i in blk) for blk in f["blocks"]]
            Fb, how = polygon_poincare(f["b"], w_eff)
            key = (f["b"], f["n_free"])
            cens[key] += 1
            prod = [comb(f["b"] - 3, j) for j in range(f["b"] - 2)]
            prod_like[(key, tuple(Fb) == tuple(prod))] += 1
        for key in sorted(cens):
            b, nf = key
            same = prod_like[(key, True)]
            diff = prod_like[(key, False)]
            both = "   <-- base AND Hecke fibre both non-trivial" if b >= 4 and nf else ""
            print(f"    b={b} n_free={nf}  dim={b-3+nf}  count={cens[key]:<4} "
                  f"base P_t == (1+t^2)^{b-3}: {same}   != : {diff}{both}")
        for f in kept:
            w_eff = [sum(HD[i] * f["Delta"][i] for i in blk) for blk in f["blocks"]]
            Fb, how = polygon_poincare(f["b"], w_eff)
            prod = [comb(f["b"] - 3, j) for j in range(f["b"] - 2)]
            if tuple(Fb) != tuple(prod):
                print(f"      NOT a product of lines: b={f['b']} w={w_eff} "
                      f"[{how}]  P_t={_fmt(Fb)}   vs (1+t^2)^{f['b']-3}={_fmt(prod)}")

        print(f"\n  BB-assembled P_t = {_fmt(base)}   chi={sum(base)}  "
              f"palindromic={_pal(base)}")
        print(f"  old/raw      P_t = {_fmt(base_raw)}   chi={sum(base_raw)}  "
              f"palindromic={_pal(base_raw)}")
        print(f"  old/raw is lambda-independent: "
              f"{not bad1_raw}  ({len(bad1_raw)}/{len(lams)} disagree)")
        if bad1_raw:
            print(f"      e.g. lambda={bad1_raw[0]} -> {_fmt(assemble_raw(bad1_raw[0]))}")
        print(f"{'='*74}")
        print("VERDICT:", "ALL TESTS PASS" if all(g for g, _ in ok.values())
              else "SOME TEST FAILED")

    return ok, base


if __name__ == "__main__":
    import argparse
    import re
    ap = argparse.ArgumentParser()
    ap.add_argument("--rays", required=True)
    ap.add_argument("--H", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--n-lambda", type=int, default=40)
    ap.add_argument("--show-components", type=int, default=40)
    argv = sys.argv[1:]
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--H") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}"); i += 2
        else:
            fx.append(argv[i]); i += 1
    a = ap.parse_args(fx)
    rays = [(int(x), int(y)) for x, y in re.findall(r"\((-?\d+),\s*(-?\d+)\)", a.rays)]
    run(rays, [int(x) for x in a.H.split(",")],
        [int(x) for x in a.c1.split(",")], a.c2, a.max_delta, n_lambda=a.n_lambda,
        show_components=a.show_components)
