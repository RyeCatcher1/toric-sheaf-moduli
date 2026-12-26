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

from loci_compute import precompute_all_loci

# Sube este numero cuando cambie el calculo de los Betti a partir de los loci
# (betti_bb, polygon_space): las entradas viejas se reensamblan al leerlas.
# Los loci en si no dependen de ese codigo.
BETTI_VERSION = 2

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


def _load(p, rays, H):
    """Entrada de la cache, o None si esta danada (se recalcula).  Los Betti
    guardados por una version anterior del ensamblaje se rehacen."""
    try:
        with open(p, "rb") as f:
            d = pickle.load(f)
        layers = d["layers"]
    except Exception as exc:                                  # noqa: BLE001
        print(f"[loci_cache] {os.path.basename(p)} ilegible "
              f"({type(exc).__name__}): se recalcula")
        return None
    if d.get("betti_version") != BETTI_VERSION:
        import betti_bb
        from loci_compute import BettiResult
        P = betti_bb.assemble_layers(layers, betti_bb.HD_of(rays, H))[0]
        d["betti"] = BettiResult(betti_bb.betti_dict(P),
                                 getattr(d["betti"], "raw", {}))
        d["betti_version"] = BETTI_VERSION
        _dump(p, d)
    return d


def _dump(p, d):
    # escritura atomica: dos barridos en paralelo comparten la cache
    tmp = f"{p}.{os.getpid()}.tmp"
    with open(tmp, "wb") as f:
        pickle.dump(d, f)
    os.replace(tmp, p)


def get_loci(rays, H, c1, c2, max_delta, force=False, verbose=True,
             progress_cb=None):
    """Returns dict(layers, betti, exp_dim, total, meta).  Cached on disk.

    max_delta: an int, or one cap per ray (what mode "bound" uses)."""
    os.makedirs(CACHE_DIR, exist_ok=True)
    p = cache_path(rays, H, c1, c2, max_delta)
    if os.path.exists(p) and not force:
        d = _load(p, rays, H)
    else:
        d = None
    if d is not None:
        if verbose:
            print(f"[loci_cache] hit  {os.path.basename(p)}  "
                  f"(c1={list(c1)} c2={c2} md={max_delta}, {d['total']} loci)")
        return d
    if verbose:
        print(f"[loci_cache] MISS -> computing (c1={list(c1)} c2={c2} "
              f"md={max_delta}) ...", flush=True)
    t0 = time.time()
    layers, betti, exp_dim, total = precompute_all_loci(
        list(rays), list(H), list(c1), c2, max_delta=max_delta,
        progress_cb=progress_cb)
    d = dict(layers=layers, betti=betti, exp_dim=exp_dim, total=total,
             betti_version=BETTI_VERSION,
             meta=dict(rays=[tuple(r) for r in rays], H=list(H), c1=list(c1),
                       c2=c2, max_delta=max_delta, seconds=time.time() - t0))
    _dump(p, d)
    if verbose:
        print(f"[loci_cache] wrote {os.path.basename(p)}  "
              f"({total} loci, {d['meta']['seconds']:.0f}s)")
    return d


def _palindromic(betti, exp_dim):
    top = 2 * exp_dim
    return all(betti.get(k, 0) == betti.get(top - k, 0) for k in set(betti))


def get_loci_saturated(rays, H, c1, c2, md_start=4, md_max=14, verbose=False,
                       progress_cb=None, force=False):
    """get_loci subiendo max_delta hasta SATURAR.

    (Para un resultado demostrado: get_loci_mode(..., mode="bound").)  Un
    max_delta fijo puede truncar la enumeracion sin avisar (con max_delta = 3, c2 = 2 sobre
    Bl_p F_2 da P_t no palindromicos en las 5 camaras).  Criterio: el mismo
    numero de loci con md y con md + 1 (la enumeracion con md + 1 contiene a la
    de md, asi que eso es igualdad de loci) y P_t palindromico.  Es una
    heuristica, no una prueba: un locus que apareciera recien en md + 2 sin
    ninguno nuevo en md + 1 pasaria desapercibido.

    Devuelve el dict de get_loci(md) con dos claves mas:
      max_delta_used : el md con que se satura (o md_max si no se logra)
      saturated      : True / False
    """
    md = md_start
    cur = get_loci(rays, H, c1, c2, md, verbose=verbose,
                   progress_cb=progress_cb, force=force)
    while md < md_max:
        nxt = get_loci(rays, H, c1, c2, md + 1, verbose=verbose,
                       progress_cb=progress_cb, force=force)
        if (nxt["total"] == cur["total"]
                and _palindromic(cur["betti"], cur["exp_dim"])):
            out = dict(cur)
            out.update(max_delta_used=md, saturated=True)
            return out
        cur, md = nxt, md + 1
    if verbose:
        print(f"[loci_cache] NO SATURA hasta max_delta = {md_max}")
    out = dict(cur)
    out.update(max_delta_used=md, saturated=False)
    return out


def get_loci_mode(rays, H, c1, c2, mode="bound", max_delta=4, md_max=14,
                  verbose=False, progress_cb=None, force=False):
    """get_loci con el criterio de parada `mode`:

      "bound"    : la caja de la cota demostrada (effective_bound.ray_bounds):
                   la enumeracion esta completa.  Ignora max_delta y md_max.
      "converge" : get_loci_saturated desde max_delta hasta md_max.
      "fixed"    : un solo max_delta.

    Al dict de get_loci se le añaden max_delta_used, saturated y
      stop : effective_bound.stop_info(...); se imprime con stop_line(stop).
    Para repetir la misma enumeracion mas adelante: get_loci(..., d["meta"]
    ["max_delta"])."""
    from effective_bound import MAX_RAYS, ray_bounds, stop_info, theoretical_bound
    conv = None
    if mode == "bound":
        box = ray_bounds(rays, H, c1, c2)
        d = dict(get_loci(rays, H, c1, c2, box, verbose=verbose,
                          progress_cb=progress_cb, force=force))
    elif mode == "converge":
        top = max(md_max, max_delta)
        if len(rays) <= MAX_RAYS:               # mas alla de N no hay nada
            top = max(max_delta, min(top, theoretical_bound(rays, H, c1, c2)))
        d = get_loci_saturated(rays, H, c1, c2, max_delta, top, verbose=verbose,
                               progress_cb=progress_cb, force=force)
        conv = d["saturated"]
    elif mode == "fixed":
        d = dict(get_loci(rays, H, c1, c2, max_delta, verbose=verbose,
                          progress_cb=progress_cb, force=force))
    else:
        raise ValueError(f"modo desconocido: {mode!r}")
    st = stop_info(rays, H, c1, c2, d["meta"]["max_delta"], mode, conv,
                   empty=d["total"] == 0)
    d.update(stop=st, max_delta_used=st["max_delta"],
             saturated=bool(conv) or st["proven"])
    return d


if __name__ == "__main__":
    import argparse
    import re

    ap = argparse.ArgumentParser(description="precompute + cache fixed loci")
    ap.add_argument("--rays", required=True)
    ap.add_argument("--H", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    from effective_bound import add_mode_args, resolve_mode, stop_line
    add_mode_args(ap)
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
    from effective_bound import cli_check
    cli_check(rays, H, c1)
    mode, md = resolve_mode(a)
    d = get_loci_mode(rays, H, c1, a.c2, mode, md, a.md_max, verbose=True,
                      force=a.force)
    print(f"exp_dim={d['exp_dim']}  total_loci={d['total']}  betti={d['betti']}")
    print(stop_line(d["stop"]))
    print(f"cache file: {cache_path(rays, H, c1, a.c2, d['meta']['max_delta'])}")
