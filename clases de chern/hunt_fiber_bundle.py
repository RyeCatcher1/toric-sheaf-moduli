"""
hunt_fiber_bundle.py -- step 1 of the fiber-bundle validation plan:
find the SMALLEST moduli M(r=2, c1, c2) containing a connected fixed component

    F_alpha  ->  B = (P^1)^b //_w PGL_2        (lines of the reflexive hull)
    fiber    =   n_free free Hecke lines        (torsion)

in which BOTH the base and the fiber are non-trivial.  Across 311 cached
cases every component with n_free >= 1 had b = 3 (point base), so the product
formula  P_t(F_alpha) = P_t(B) * (1+t^2)^{n_free}  has never been exercised
with both factors non-trivial.  Targets:

    A  b=4, n_free=1   F_alpha = P^1-bundle over Mbar_{0,4} = P^1, i.e. a
                       Hirzebruch surface F_a.  Tests R1 (fibres that jump:
                       n_free not constant over the base).
    B  b=3, n_free=2   two Hecke lines over a point.  Is the fibre (P^1)^2,
                       or P^2 / F_a / a punctual Quot?  Tests R2.
    C  b=4, n_free=2   both at once (dim F_alpha = 3).

Small dim M is the whole point: it is what makes the GLOBAL checks
(verify_bb.py: palindromic, lambda-independence, boundary matching) feasible.
In dim 11 they were not.

Two phases, so that the expensive part runs in dim order:

  phase 1 (cheap)  for each (surface, H, c1): list the stable bundles once,
                   keep those whose pattern has a target b, enumerate their
                   depth-d torsion configs and keep those with a target
                   n_free.  No Ext^1 yet.
  phase 2 (sympy)  sort the candidates by dim M and compute Ext^1 only for
                   them; a hit is a candidate with (b-3) + n_free == n_0,
                   i.e. the GENERIC stratum of a component.

Legitimate cases only: H ample (H.D_rho > 0), c1.H odd, c1 mod 2.

    python hunt_fiber_bundle.py                         # targets A,B,C
    python hunt_fiber_bundle.py --targets A --max-dim 8 --budget 600
    python hunt_fiber_bundle.py --custom 5,1            # any (b, n_free)
"""
import argparse
import io
import json
import os
import sys
import time
from collections import Counter
from contextlib import redirect_stdout
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_corrected import _blocks
from betti_general import (build_fan_from_rays, build_bundle, search_stable,
                           compute_ext1_with_m, enumerate_d_configs)
from betti_helpers import (compute_E_intersection, m_from_E_intersection,
                           classify_weights_fast)
from hunt_b5_nfree import surfaces
from progress_eta import Progress

TARGETS = {
    "A": (4, 1),
    "B": (3, 2),
    "C": (4, 2),
}


def _quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def _nblocks(pattern):
    bl = _blocks(str(pattern))
    return len([b for b in bl if b]) if bl else 0


def _rays_arg(rays):
    return ",".join(f"({x},{y})" for x, y in rays)


def _csv(v):
    return ",".join(str(int(x)) for x in v)


def _target_name(pair):
    return "/".join(k for k, v in TARGETS.items() if v == pair) or "custom"


# ---------------------------------------------------------------- phase 1
def phase1(want, a, t_end):
    """want = {b: {n_free, ...}}.  Returns (candidates, probes, cut)."""
    surfs = surfaces(a.min_rays, a.max_rays)
    surfs.sort(key=lambda s: len(s[1]))            # cheapest surfaces first

    # list every (surface, H, c1) probe up front, so progress/ETA is real
    jobs = []
    for sname, rays in surfs:
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        k = len(fan.pic_basis)

        def iv(x, y, M=int_matrix, k=k):
            return sum(x[p] * y[q] * M[p][q] for p in range(k) for q in range(k))

        amples = [list(H) for H in product(range(0, a.hbox + 1), repeat=k)
                  if any(H) and all(iv(list(H), D_in_basis[i]) > 0
                                    for i in range(len(rays)))]
        amples.sort(key=lambda H: (sum(H), H))
        for H in amples[:a.per_surface_H]:
            for c1 in product((0, 1), repeat=k):
                c1 = list(c1)
                if iv(c1, H) % 2:                 # need c1.H odd
                    jobs.append((sname, rays, fan, D_in_basis, int_matrix,
                                 iv, H, c1))
    print(f"  {len(jobs)} (surface, H, c1) probes planned "
          f"over {len(surfs)} surfaces", flush=True)
    prog = Progress(len(jobs), "phase 1 probes", every=15.0)

    cands, probes = [], 0
    for sname, rays, fan, D_in_basis, int_matrix, iv, H, c1 in jobs:
        if time.time() > t_end:
            prog.finish(note="phase-1 budget reached")
            return cands, probes, True
        probes += 1
        prog.step(note=f"candidates so far: {len(cands)}")
        c1sq = iv(c1, c1)
        try:
            vbs = _quiet(search_stable, fan, D_in_basis, int_matrix,
                         c1, H, a.max_delta)
        except Exception as exc:                  # noqa: BLE001
            print(f"  [p{probes}] ERROR {sname} H={H} c1={c1}: {exc}")
            continue
        ncand = nb_ok = 0
        e_ = len(rays)
        for vb in vbs:
            b = _nblocks(vb["pattern"])
            nfs = want.get(b)
            if not nfs:
                continue
            # For LENGTH-1 torsion (d=1) a free Hecke line at x_sigma needs the
            # two Klyachko characters of F at x_sigma to coincide, i.e.
            # Delta = 0 on BOTH rays of sigma (a "dead cone").  Checked on the
            # cache: 3282 d=1 strata, n_free>0 <=> dead cone, 0 counterexamples.
            # For d >= 2 this is FALSE -- the modified staircase itself can
            # leave free cells (a sanity run lost 16 genuine d>=2 candidates
            # when the filter was applied to every d) -- so only d=1 is skipped.
            dead = sum(1 for ci in range(e_)
                       if vb["deltas"][ci] == 0 and vb["deltas"][(ci + 1) % e_] == 0)
            skip_d1 = a.dead_cone_filter and dead == 0
            nb_ok += 1
            bundle = None
            for d in range(1, a.max_delta + 1):
                c2 = vb["c2"] + d
                dim = 4 * c2 - c1sq - 3
                if dim > a.max_dim:
                    break                 # dim grows with d
                if dim < 1 or (d == 1 and skip_d1):
                    continue
                if bundle is None:
                    bundle = build_bundle(fan, vb["A"], vb["deltas"],
                                          vb["lines"])
                cfgs = _quiet(enumerate_d_configs, bundle, d)
                sel = [c for c in cfgs if c.get("n_free", 0) in nfs]
                if sel:
                    ncand += 1
                    cands.append(dict(
                        surface=sname, rays=[tuple(r) for r in rays],
                        H=H, c1=c1, c2=c2, dim=dim, d=d, b=b,
                        vb=vb, cfgs=sel))
        if ncand:
            print(f"  [p{probes}] {sname} rays={len(rays)} H={H} c1={c1}"
                  f"  bundles(target b)={nb_ok}  candidates={ncand}",
                  flush=True)
    return cands, probes, False


# ---------------------------------------------------------------- phase 2
def phase2(cands, pairs, a, t_end):
    cands.sort(key=lambda c: (c["dim"], len(c["rays"]), c["c2"]))
    hits, strata = [], []
    found = {p: 0 for p in pairs}
    prog = Progress(len(cands), "phase 2 candidates", every=15.0)
    for ci, c in enumerate(cands, 1):
        prog.step(note=f"dim M = {c['dim']}, hits so far: {len(hits)}")
        if time.time() > t_end:
            print(f"  [phase-2 budget reached at candidate {ci}/{len(cands)}]")
            break
        if all(found[p] >= a.hits_per_target for p in pairs):
            break
        fan, _, _ = build_fan_from_rays(list(c["rays"]))
        vb = c["vb"]
        bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
        nc = fan.num_cones()
        base_E = {i: compute_E_intersection(bundle, i,
                                            padding=max(c["d"] + 2, 6))
                  for i in range(nc)}
        seen = set()
        for cfg in c["cfgs"]:
            nf = cfg["n_free"]
            pair = (c["b"], nf)
            if found.get(pair, 0) >= a.hits_per_target:
                continue
            E_mod = {}
            for i in range(nc):
                em = dict(base_E[i])
                for pt in cfg["positions"].get(i, ()):
                    em[pt] = em.get(pt, 0) - 1
                E_mod[i] = em
            md = {i: m_from_E_intersection(E_mod[i]) for i in range(nc)}
            ext1 = compute_ext1_with_m(fan, md)
            wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
            n0, npl = wc["zero"], wc["n_i"]
            rec = dict(target=_target_name(pair),
                       surface=c["surface"], rays=[list(r) for r in c["rays"]],
                       H=c["H"], c1=c["c1"], c2=c["c2"], dim=c["dim"], d=c["d"],
                       A=list(vb["A"]), Delta=list(vb["deltas"]),
                       pattern=str(vb["pattern"]), b=c["b"], n_free=nf,
                       positions={str(k): v for k, v in cfg["positions"].items()},
                       n_zero=n0, n_plus=npl,
                       is_component=(max(c["b"] - 3, 0) + nf == n0))
            strata.append(rec)
            if not rec["is_component"]:
                continue
            key = (npl, nf)                      # one report per component
            if key in seen:
                continue
            seen.add(key)
            found[pair] = found.get(pair, 0) + 1
            rec["verify_local"] = (
                f'python verify_component_local.py --rays "{_rays_arg(c["rays"])}" '
                f'--H {_csv(c["H"])} --c1 {_csv(c["c1"])} --c2 {c["c2"]} '
                f'--d {c["d"]} --A {_csv(vb["A"])} --Delta {_csv(vb["deltas"])}')
            rec["verify_global"] = (
                f'python verify_bb.py --rays "{_rays_arg(c["rays"])}" '
                f'--H {_csv(c["H"])} --c1 {_csv(c["c1"])} --c2 {c["c2"]} '
                f'--max-delta {a.max_delta + 1}')   # one above the search bound: saturation check
            hits.append(rec)
            print(f"\n*** HIT target {rec['target']}  (b={c['b']}, "
                  f"n_free={nf})   dim M = {c['dim']}", flush=True)
            print(f"    {c['surface']} rays={_rays_arg(c['rays'])}")
            print(f"    H={c['H']} c1={c['c1']} c2={c['c2']}  d={c['d']}")
            print(f"    A={list(vb['A'])} Delta={list(vb['deltas'])}")
            print(f"    pattern={vb['pattern']}")
            print(f"    torsion positions={cfg['positions']}")
            print(f"    n_0={n0} = (b-3)+n_free = {max(c['b']-3, 0)}+{nf}"
                  f"   n_+={npl}")
            print(f"    local : {rec['verify_local']}")
            print(f"    global: {rec['verify_global']}", flush=True)
    prog.finish()
    return hits, strata, found


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", default="A,B,C",
                    help="subset of A,B,C (see docstring)")
    ap.add_argument("--custom", action="append", default=[],
                    help="extra target given as b,n_free (repeatable)")
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--max-rays", type=int, default=5)
    ap.add_argument("--max-dim", type=int, default=10)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--hbox", type=int, default=3)
    ap.add_argument("--per-surface-H", type=int, default=3)
    ap.add_argument("--hits-per-target", type=int, default=1)
    ap.add_argument("--no-dead-cone-filter", dest="dead_cone_filter",
                    action="store_false",
                    help="do not skip d=1 torsion on bundles without a cone whose two rays both have Delta=0")
    ap.add_argument("--budget", type=float, default=540, help="seconds, total")
    ap.add_argument("--phase1-share", type=float, default=0.5)
    ap.add_argument("--out", default="hunt_fiber_bundle.json")
    a = ap.parse_args()

    pairs = [TARGETS[t] for t in a.targets.split(",") if t in TARGETS]
    pairs += [tuple(int(x) for x in s.split(",")) for s in a.custom]
    want = {}
    for b, nf in pairs:
        want.setdefault(b, set()).add(nf)
    print(f"targets (b, n_free): {pairs}   rays {a.min_rays}-{a.max_rays}   "
          f"dim M <= {a.max_dim}   budget {a.budget:.0f}s")

    t0 = time.time()
    print("\nphase 1: candidates (no Ext^1)")
    cands, probes, cut = phase1(want, a, t0 + a.budget * a.phase1_share)
    print(f"  {probes} probes, {len(cands)} candidates"
          + ("  [phase-1 budget reached]" if cut else "")
          + f"  ({time.time()-t0:.0f}s)")
    if cands:
        by = Counter((c["b"], min(cf["n_free"] for cf in c["cfgs"]), c["dim"])
                     for c in cands)
        print("  candidates by (b, n_free, dim):", dict(sorted(by.items())))

    print("\nphase 2: Ext^1 in increasing dim M")
    hits, strata, found = phase2(cands, pairs, a, t0 + a.budget)

    with open(a.out, "w") as f:
        json.dump(dict(targets=[list(p) for p in pairs], hits=hits,
                       strata=strata, probes=probes, n_candidates=len(cands),
                       phase1_cut=cut, seconds=time.time() - t0),
                  f, indent=1, default=str)
    print(f"\n{'='*78}")
    for p in pairs:
        hs = [h for h in hits if (h["b"], h["n_free"]) == p]
        best = min((h["dim"] for h in hs), default=None)
        print(f"  target {_target_name(p):6s} b={p[0]} n_free={p[1]} : "
              + (f"FOUND, smallest dim M = {best}" if hs else "not found"))
    ncomp = sum(1 for s in strata if s["is_component"])
    print(f"  Ext^1 computed on {len(strata)} strata "
          f"({ncomp} generic, {len(strata)-ncomp} boundary)"
          f"   total {time.time()-t0:.0f}s")
    print(f"  wrote {a.out}")


if __name__ == "__main__":
    main()
