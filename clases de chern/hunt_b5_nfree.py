"""
hunt_b5_nfree.py -- hunt for the one regime where the BB assembly rule is
still unverified: a connected fixed component with BOTH

    b >= 5   (the lines move in a polygon space that is NOT a point and NOT
              a product of lines -- pentagon space or worse)
    n_free >= 1  (the torsion ALSO moves, in a Hecke (P^1)^{n_free})

so that the assumed product structure

    F_alpha = ( (P^1)^b //_w PGL_2 )  x  (P^1)^{n_free}
    P_t(F_alpha) = P_t(polygon space) * (1+t^2)^{n_free}

is genuinely exercised.  Everywhere tested so far one factor was trivial.

A hit needs d >= 1 (torsion exists only above the bundle layer) sitting over
a bundle that still has >= 5 active rays in >= 5 distinct blocks, so it needs
a surface with >= 5 rays and c2 well above the Bogomolov floor.

Phase 1 rescans every cached case for free.  Phase 2 enumerates new ones.

    python hunt_b5_nfree.py                        # phase 1 + phase 2
    python hunt_b5_nfree.py --phase 1              # cache rescan only
    python hunt_b5_nfree.py --max-dim 12 --budget 900
"""
import argparse
import glob
import json
import os
import pickle
import random
import sys
import time
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_corrected import _blocks
from betti_general import build_fan_from_rays

BASES = {
    "P2":  [(1, 0), (0, 1), (-1, -1)],
    "F0":  [(1, 0), (0, 1), (-1, 0), (0, -1)],
    "F1":  [(1, 0), (0, 1), (-1, 1), (0, -1)],
    "F2":  [(1, 0), (0, 1), (-1, 2), (0, -1)],
}


def blowups(rays, n):
    """All smooth complete fans obtained from `rays` by n successive
    insertions of v_i + v_{i+1} between adjacent rays (= point blowups at
    torus-fixed points; always smooth)."""
    if n == 0:
        return [list(rays)]
    out, seen = [], set()
    for i in range(len(rays)):
        a, b = rays[i], rays[(i + 1) % len(rays)]
        new = list(rays[:i + 1]) + [(a[0] + b[0], a[1] + b[1])] + list(rays[i + 1:])
        for f in blowups(new, n - 1):
            key = tuple(f)
            if key not in seen:
                seen.add(key)
                out.append(f)
    return out


def surfaces(min_rays, max_rays):
    seen, out = set(), []
    for name, base in BASES.items():
        for extra in range(0, max_rays - len(base) + 1):
            for f in blowups(base, extra):
                if not (min_rays <= len(f) <= max_rays):
                    continue
                key = tuple(f)
                if key in seen:
                    continue
                seen.add(key)
                try:
                    build_fan_from_rays(f)
                except Exception:          # noqa: BLE001  (not smooth)
                    continue
                out.append((f"{name}+{extra}" if extra else name, f))
    return out


def scan_entries(layers, label, hits, any_hits):
    """Look for b>=5 & n_free>=1, both as a COMPONENT and as any stratum."""
    for L in layers:
        for e in L["entries"]:
            nf = (e.get("config") or {}).get("n_free", 0)
            bl = _blocks(e["pattern"])
            nb = len([b for b in bl if b]) if bl else 0
            if nb < 5 or nf < 1:
                continue
            nz = e["n_zero"]
            rec = dict(case=label, d=L["d"], b=nb, n_free=nf, n_zero=nz,
                       n_plus=e["n_plus"], pattern=e["pattern"],
                       deltas=list(e["deltas"]), A=list(e["A"]),
                       is_component=(max(nb - 3, 0) + nf == nz))
            any_hits.append(rec)
            if rec["is_component"]:
                hits.append(rec)


def phase1(hits, any_hits):
    n = 0
    for p in sorted(glob.glob(os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "_loci_cache", "*.pkl"))):
        try:
            d = pickle.load(open(p, "rb"))
        except Exception:                  # noqa: BLE001
            continue
        n += 1
        m = d.get("meta", {})
        scan_entries(d["layers"],
                     f"CACHE {os.path.basename(p)} c1={m.get('c1')} "
                     f"c2={m.get('c2')} rays={len(m.get('rays') or [])}",
                     hits, any_hits)
    print(f"phase 1: rescanned {n} cached cases -> "
          f"{len(hits)} components, {len(any_hits)} strata with b>=5 & n_free>=1")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", type=int, default=0, help="1 = cache rescan only")
    ap.add_argument("--min-rays", type=int, default=5)
    ap.add_argument("--max-rays", type=int, default=7)
    ap.add_argument("--max-dim", type=int, default=12)
    ap.add_argument("--min-dim", type=int, default=3)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--hbox", type=int, default=3)
    ap.add_argument("--per-surface-H", type=int, default=2)
    ap.add_argument("--budget", type=float, default=600, help="seconds")
    ap.add_argument("--stop-on-first", action="store_true")
    ap.add_argument("--out", default="hunt_b5_nfree.json")
    a = ap.parse_args()

    hits, any_hits = [], []
    phase1(hits, any_hits)
    for h in hits:
        print(f"  *** COMPONENT HIT: {h}")
    if a.phase == 1 or (hits and a.stop_on_first):
        json.dump(dict(components=hits, strata=any_hits), open(a.out, "w"), indent=1)
        return 0 if not hits else 0

    # Targeted search.  Running the FULL loci enumeration per case wastes
    # almost all its time on loci that cannot possibly qualify.  Instead:
    #   1. list the stable bundles once per (surface, H, c1)   [cheap]
    #   2. keep only those whose pattern already has b >= 5     [cheap]
    #   3. for those, enumerate the d >= 1 torsion configs and look for
    #      n_free >= 1                                          [cheap]
    #   4. only for a surviving candidate, compute Ext^1 to get n_0 / n_+
    #      and test the component condition (b-3)+n_free == n_0 [expensive]
    import io
    from contextlib import redirect_stdout

    from betti_general import (build_bundle, search_stable, compute_ext1_with_m,
                               enumerate_d_configs)
    from betti_helpers import (compute_E_intersection, m_from_E_intersection,
                               classify_weights_fast)

    def probe(rays, fan, D_in_basis, int_matrix, H, c1, max_delta, max_dim,
              min_dim, label_prefix, hits, any_hits):
        """Returns (n_bundles_b5, n_candidates)."""
        buf = io.StringIO()
        with redirect_stdout(buf):
            vbs = search_stable(fan, D_in_basis, int_matrix, c1, H, max_delta)
        nb5 = ncand = 0
        for vb in vbs:
            bl = _blocks(str(vb["pattern"]))
            blocks = [b for b in bl if b] if bl else []
            nb = len(blocks)
            if nb < 5:
                continue
            nb5 += 1
            bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
            for d in range(1, max_delta + 1):
                c2 = vb["c2"] + d
                dim = 4 * c2 - iv_of(c1, c1, int_matrix) - 3
                if not (min_dim <= dim <= max_dim):
                    continue
                with redirect_stdout(buf):
                    cfgs = enumerate_d_configs(bundle, d)
                free = [c for c in cfgs if c.get("n_free", 0) >= 1]
                if not free:
                    continue
                ncand += 1
                nc = fan.num_cones()
                base_E = {ci: compute_E_intersection(bundle, ci,
                                                     padding=max(d + 2, 6))
                          for ci in range(nc)}
                for cfg in free:
                    E_mod = {}
                    for ci in range(nc):
                        em = dict(base_E[ci])
                        for pt in cfg["positions"].get(ci, ()):
                            em[pt] = em.get(pt, 0) - 1
                        E_mod[ci] = em
                    md = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(nc)}
                    ext1 = compute_ext1_with_m(fan, md)
                    wc = classify_weights_fast(ext1) if ext1 else {
                        "n_i": 0, "zero": 0}
                    nf, nz = cfg["n_free"], wc["zero"]
                    rec = dict(case=f"{label_prefix} c2={c2} dim={dim}", d=d,
                               rays=[list(r) for r in rays], c2=c2, dim=dim,
                               b=nb, n_free=nf, n_zero=nz, n_plus=wc["n_i"],
                               pattern=str(vb["pattern"]),
                               deltas=list(vb["deltas"]), A=list(vb["A"]),
                               is_component=(max(nb - 3, 0) + nf == nz))
                    any_hits.append(rec)
                    if rec["is_component"]:
                        hits.append(rec)
        return nb5, ncand

    def iv_of(x, y, int_matrix):
        k = len(int_matrix)
        return sum(x[p] * y[q] * int_matrix[p][q] for p in range(k) for q in range(k))

    surfs = surfaces(a.min_rays, a.max_rays)
    print(f"\nphase 2: {len(surfs)} smooth toric surfaces with "
          f"{a.min_rays}-{a.max_rays} rays")

    t0 = time.time()
    tried = 0
    rng = random.Random(0)
    for sname, rays in surfs:
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        k = len(fan.pic_basis)

        def iv(x, y):
            return sum(x[p] * y[q] * int_matrix[p][q] for p in range(k) for q in range(k))

        def hw(H):
            return [iv(H, D_in_basis[i]) for i in range(len(rays))]

        amples = []
        pool = (list(product(range(0, a.hbox + 1), repeat=k)) if k <= 4 else
                [tuple(rng.randint(0, a.hbox) for _ in range(k)) for _ in range(4000)])
        for H in pool:
            if any(x for x in H) and all(x > 0 for x in hw(list(H))):
                amples.append(list(H))
        amples.sort(key=lambda H: (sum(H), H))
        amples = amples[:a.per_surface_H]

        for H in amples:
            for c1 in product((0, 1), repeat=k):
                c1 = list(c1)
                if iv(c1, H) % 2 == 0:
                    continue
                if time.time() - t0 > a.budget:
                    print(f"\nbudget reached after {tried} (surface,H,c1) probes")
                    json.dump(dict(components=hits, strata=any_hits),
                              open(a.out, "w"), indent=1)
                    print(f"  {len(hits)} components, {len(any_hits)} strata "
                          f"with b>=5 & n_free>=1")
                    return 0
                tried += 1
                label = f"{sname} rays={len(rays)} H={H} c1={c1}"
                before_c, before_s = len(hits), len(any_hits)
                try:
                    nb5, ncand = probe(rays, fan, D_in_basis, int_matrix, H, c1,
                                       a.max_delta, a.max_dim, a.min_dim,
                                       label, hits, any_hits)
                except Exception as exc:               # noqa: BLE001
                    print(f"  [{tried}] ERROR {label}: {exc}", flush=True)
                    continue
                nc = len(hits) - before_c
                ns = len(any_hits) - before_s
                mark = "***" if nc else ("  ~" if ns else "   ")
                print(f"{mark} [{tried}] {label}  bundles_b>=5={nb5} "
                      f"cand={ncand}"
                      + (f"   COMPONENTS: {nc}" if nc else "")
                      + (f"   (strata only: {ns})" if ns and not nc else ""),
                      flush=True)
                if nc:
                    for h in hits[before_c:]:
                        print(f"      {h}", flush=True)
                    if a.stop_on_first:
                        json.dump(dict(components=hits, strata=any_hits),
                                  open(a.out, "w"), indent=1)
                        return 0

    json.dump(dict(components=hits, strata=any_hits), open(a.out, "w"), indent=1)
    print(f"\ndone: {tried} cases, {len(hits)} components, "
          f"{len(any_hits)} strata with b>=5 & n_free>=1")
    return 0


if __name__ == "__main__":
    sys.exit(main())
