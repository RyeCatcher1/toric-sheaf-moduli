"""
fixed_loci_report.py  --  full detail of EVERY torus-fixed locus (bundle /
sheaf) of  M(r=2, c1, c2)  on a smooth toric surface, plus the raw pipeline
Betti and the corrected Betti side by side.

Reusable:
  * as a script:
      python fixed_loci_report.py --rays "(1,0),(0,1),..." --H "..." \
             --c1 "..." --c2 1 --max-delta 6 [--json out.json]
  * as a module:
      from fixed_loci_report import report
      report(rays, H, c1, c2, max_delta)

Uses loci_cache so the (slow) enumeration runs once and is shared with
betti_corrected.py.
"""
import json
import os
import sys
from collections import defaultdict
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from loci_cache import get_loci
from betti_general import build_fan_from_rays
from betti_corrected import (_blocks, _fmt, _pal,  # noqa
                             corrected_from_layers, raw_from_layers)


def _ext1_str(ext1):
    if not ext1:
        return "0"
    parts = []
    for (a, b), c in sorted(ext1.items()):
        if c == 0:
            continue
        m = []
        if a:
            m.append(f"t1^{a}" if a != 1 else "t1")
        if b:
            m.append(f"t2^{b}" if b != 1 else "t2")
        mono = "*".join(m) if m else "1"
        parts.append(mono if c == 1 else f"{c}*{mono}")
    return " + ".join(parts)


def report(rays, H, c1, c2, max_delta, json_path=None, verbose=True,
           mode=None, md_max=14):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e = len(rays)
    k = len(fan.pic_basis)

    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y] for x in range(k) for y in range(k))

    HD = [iv(H, D_in_basis[i]) for i in range(e)]

    if mode is None:
        d = get_loci(rays, H, c1, c2, max_delta, verbose=verbose)
    else:
        from loci_cache import get_loci_mode
        d = get_loci_mode(rays, H, c1, c2, mode, max_delta, md_max, verbose)
        max_delta = d["max_delta_used"]
    layers, code_betti, exp_dim, total = (d["layers"], d["betti"],
                                          d["exp_dim"], d["total"])

    lines = []
    lines.append(f"Surface: {e} rays {rays}   Pic rank {k}")
    lines.append(f"  H={H}  c1={c1}  c2={c2}   H.D_i = {HD}")
    lines.append(f"  c1^2 = {iv(c1, c1)}   exp dim M = {exp_dim}   "
                 f"max_delta = {max_delta}   total loci = {total}")
    if "stop" in d:
        from effective_bound import stop_line
        lines.append("  " + stop_line(d["stop"]))
    lines.append("")

    records = []
    for layer in layers:
        dd = layer["d"]
        groups = defaultdict(list)
        for ent in layer["entries"]:
            groups[(tuple(ent["A"]), tuple(ent["deltas"]))].append(ent)

        lines.append("=" * 78)
        lines.append(f"LAYER d={dd}   (VB base c2={layer['c2_base']})   "
                     f"{len(layer['entries'])} loci in {len(groups)} (A,Delta) groups")
        lines.append("=" * 78)

        for (A, Dl), ents in sorted(groups.items()):
            act = [i for i in range(e) if Dl[i] > 0]
            w = [HD[i] * Dl[i] for i in act]
            lines.append(f"\n  A={A}")
            lines.append(f"  Delta={Dl}   active rays (Delta>0) = {act}   "
                         f"n_active = {len(act)}   w_rho=(H.D)Delta = {w}  sum={sum(w)}")
            for j, ent in enumerate(ents):
                ni, nz = ent["n_i"], ent["n_zero"]
                npl, nmi = ent.get("n_plus", "?"), ent.get("n_minus", "?")
                bl = _blocks(ent["pattern"])
                nblk = len([b for b in bl if b]) if bl else None
                contrib = (f"t^{2*ni}" if nz == 0
                           else f"t^{2*ni}*(1+t^2)^{nz}")
                lines.append(
                    f"    [{dd}.{j}] pattern={ent['pattern']}")
                if dd > 0:
                    cfg = ent.get("config", {})
                    lines.append(f"          config: partition={cfg.get('partition')} "
                                 f"positions={cfg.get('positions')} "
                                 f"n_free={cfg.get('n_free')}")
                lines.append(
                    f"          Ext^1 = {_ext1_str(ent['ext1_weights'])}   "
                    f"(dim {sum(v for v in (ent['ext1_weights'] or {}).values() if v > 0)})")
                lines.append(
                    f"          n_i={ni}  n+={npl}  n-={nmi}  n0={nz}   "
                    f"#blocks(finest reachable here)={nblk}   BB contrib: {contrib}")
                records.append(dict(d=dd, A=list(A), Delta=list(Dl),
                                    pattern=ent["pattern"], active=act, w=w,
                                    n_i=ni, n_plus=npl, n_minus=nmi, n_zero=nz,
                                    ext1=_ext1_str(ent["ext1_weights"])))

    raw = raw_from_layers(layers)                    # pipeline assembly
    corr, notes = corrected_from_layers(layers, e, HD)

    lines.append("")
    lines.append("=" * 78)
    lines.append("POSITIVE-DIMENSIONAL COMPONENTS (regrouped):")
    for nt in notes:
        lines.append(nt)
    lines.append("")
    lines.append(f"  pipeline  P_t = {_fmt(raw)}    chi={sum(raw)}   "
                 f"palindromic={_pal(raw)}")
    lines.append(f"  CORRECTED P_t = {_fmt(corr)}    chi={sum(corr)}   "
                 f"palindromic={_pal(corr)}")

    text = "\n".join(lines)
    if verbose:
        print(text)

    if json_path:
        with open(json_path, "w") as f:
            json.dump(dict(meta=d["meta"], exp_dim=exp_dim, HD=HD,
                           pipeline_betti=raw, corrected_betti=corr,
                           loci=records), f, indent=1)
        if verbose:
            print(f"\n[json] {json_path}")
    return raw, corr, records


if __name__ == "__main__":
    import argparse
    import re

    ap = argparse.ArgumentParser()
    ap.add_argument("--rays", required=True)
    ap.add_argument("--H", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    from effective_bound import add_mode_args, resolve_mode
    add_mode_args(ap)
    ap.add_argument("--json")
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
    report(rays, H, c1, a.c2, md, mode=mode, md_max=a.md_max, json_path=a.json)
