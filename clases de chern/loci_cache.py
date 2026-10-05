"""
loci_cache.py  --  run precompute_all_loci ONCE per (rays,H,c1,c2,max_delta)
and pickle the result, so every downstream analysis script
(fixed_loci_report.py, betti_corrected.py, ...) reuses it instead of
re-running the (slow) symbolic enumeration.

Cache dir:  clases de chern/_loci_cache/<hash>.pkl
"""
import hashlib
import os
import pickle
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from moduli_viewer_general import precompute_all_loci

CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_loci_cache")


def _key(rays, H, c1, c2, max_delta):
    raw = repr((tuple(map(tuple, rays)), tuple(H), tuple(c1), c2, max_delta))
    # Fans that do not start with (1,0),(0,1) were enumerated with WRONG
    # intersection numbers before betti_general.normalize_rays existed.
    # Salt their key so those stale pickles are never reused; standard fans
    # keep their old key (their results were and are correct).
    from betti_general import normalize_rays
    rt = [tuple(r) for r in rays]
    if normalize_rays(rt) != rt:
        raw += "|fanfix1"
    return hashlib.sha1(raw.encode()).hexdigest()[:16]


def cache_path(rays, H, c1, c2, max_delta):
    return os.path.join(CACHE_DIR, _key(rays, H, c1, c2, max_delta) + ".pkl")


def get_loci(rays, H, c1, c2, max_delta, force=False, verbose=True):
    """Returns dict(layers, betti, exp_dim, total, meta).  Cached on disk."""
    os.makedirs(CACHE_DIR, exist_ok=True)
    p = cache_path(rays, H, c1, c2, max_delta)
    if os.path.exists(p) and not force:
        with open(p, "rb") as f:
            d = pickle.load(f)
        if verbose:
            print(f"[loci_cache] hit  {os.path.basename(p)}  "
                  f"(c1={list(c1)} c2={c2} md={max_delta}, {d['total']} loci)")
        return d
    if verbose:
        print(f"[loci_cache] MISS -> computing (c1={list(c1)} c2={c2} "
              f"md={max_delta}) ...", flush=True)
    t0 = time.time()
    layers, betti, exp_dim, total = precompute_all_loci(
        list(rays), list(H), list(c1), c2, max_delta=max_delta)
    d = dict(layers=layers, betti=betti, exp_dim=exp_dim, total=total,
             meta=dict(rays=[tuple(r) for r in rays], H=list(H), c1=list(c1),
                       c2=c2, max_delta=max_delta, seconds=time.time() - t0))
    with open(p, "wb") as f:
        pickle.dump(d, f)
    if verbose:
        print(f"[loci_cache] wrote {os.path.basename(p)}  "
              f"({total} loci, {d['meta']['seconds']:.0f}s)")
    return d


if __name__ == "__main__":
    import argparse
    import re

    ap = argparse.ArgumentParser(description="precompute + cache fixed loci")
    ap.add_argument("--rays", required=True)
    ap.add_argument("--H", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    ap.add_argument("--max-delta", type=int, default=4)
    ap.add_argument("--force", action="store_true")
    argv = sys.argv[1:]
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--H") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}")
            i += 2
        else:
            fx.append(argv[i])
            i += 1
    a = ap.parse_args(fx)
    rays = [(int(x), int(y)) for x, y in re.findall(r"\((-?\d+),\s*(-?\d+)\)", a.rays)]
    H = [int(x) for x in a.H.split(",")]
    c1 = [int(x) for x in a.c1.split(",")]
    d = get_loci(rays, H, c1, a.c2, a.max_delta, force=a.force)
    print(f"exp_dim={d['exp_dim']}  total_loci={d['total']}  betti={d['betti']}")
    print(f"cache file: {cache_path(rays, H, c1, a.c2, a.max_delta)}")
