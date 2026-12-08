"""
Compute Betti numbers of M(D) — moduli of rank 2, torsion-free sheaves on P².

Usage:
    python betti.py D            Compute and display Betti numbers
    python betti.py D --save     Also save to JSON for the GUI viewer
    python betti.py D --viewer   Compute + launch GUI viewer

Examples:
    python betti.py 23
    python betti.py 27 --save
    python betti.py 11 --viewer
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time, json, argparse
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import KlyachkoFiltration, KlyachkoBundle, fan_P2
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1_fast, classify_weights_fast,
)
from singularity_enum import enumerate_all_d_configs

ACTION = np.array([[1, 0, 0], [0, 1, 0]])
fan = fan_P2()
weights = compute_weights_from_action(fan, ACTION)

# ANSI colors
RED = "\033[91m"
GREEN = "\033[92m"
BOLD = "\033[1m"
RESET = "\033[0m"


def bundle_from_L(a, b, c):
    r = 2
    la, lb, lg = np.array([[1.,0.]]), np.array([[0.,1.]]), np.array([[-1.,-1.]])
    la_d = {-2: np.eye(2)}
    for i in range(-1, a-2+1): la_d[i] = la
    lb_d = {-1: np.eye(2)}
    for i in range(0, b-1+1): lb_d[i] = lb
    lg_d = {-1: np.eye(2)}
    for i in range(0, c-1+1): lg_d[i] = lg
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, la_d),
        1: KlyachkoFiltration(r, lb_d),
        2: KlyachkoFiltration(r, lg_d),
    })


def bundle_M3():
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0., 1.]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 0.]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 1.]])}),
    })


def find_stable_triples(D):
    """Find all stable (a,b,c) for M(D).
    
    Uses: f(a,b,c) = ab + ac + bc - (s²-1)/4 = c₂ = (D+1)/4
    with s = a+b+c odd, and stability 2*max(a,b,c) < s.
    """
    c2 = (D + 1) // 4
    results = []
    # Upper bound: a,b,c can't exceed ~2*c2 reasonably
    max_val = 3 * c2 + 2
    for a in range(1, max_val):
        for b in range(a, max_val):
            for c in range(b, max_val):
                s = a + b + c
                if s % 2 == 0:
                    continue  # need odd sum
                if 2 * c >= s:
                    continue  # stability
                f = a*b + a*c + b*c - (s*s - 1) // 4
                if f != c2:
                    continue
                # Generate all distinct permutations
                from itertools import permutations
                for perm in set(permutations((a, b, c))):
                    results.append(perm)
    return results


def get_vb_data(D):
    """Get vector bundles for M(D)."""
    triples = find_stable_triples(D)
    if not triples:
        # Fallback for D=3 if formula gives nothing
        return [('T_P2(-2)', bundle_M3())]
    return [(f"E{abc}", bundle_from_L(*abc)) for abc in triples]


def compute_locus_ext(bundle, config, padding=6):
    """Compute Ext1 data for a singularity config."""
    base_E = {ci: compute_E_intersection(bundle, ci, padding=padding) for ci in range(3)}
    E_mod = {}
    for ci in range(3):
        em = dict(base_E[ci])
        if ci in config['positions']:
            for pt in config['positions'][ci]:
                em[pt] = em.get(pt, 0) - 1
        E_mod[ci] = em
    m_d = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(3)}
    ext1 = compute_ext1_fast(bundle, weights, m_dicts=m_d)
    if ext1:
        wc = classify_weights_fast(ext1)
        return wc['n_i'], wc['positive'], wc['negative'], wc['zero']
    return 0, 0, 0, 0


def serialize_E(E_int):
    return {f"{i},{j}": v for (i, j), v in E_int.items()}


def compute_moduli(D, save=False, verbose=False):
    """Full M(D) computation."""
    c2 = (D + 1) // 4
    dim_C = D - 3
    max_d = D // 4

    print(f"\n{BOLD}M({D}){RESET}: c₁=-H, c₂={c2}, dim_C={dim_C}, max_d={max_d}")
    print(f"  Action: (t₁,t₂)·[x:y:z] = [t₁x : t₂y : z]")
    print()

    t_total = time.time()
    layers = []
    mismatches = 0

    for d in range(max_d + 1):
        D_base = D - 4 * d
        t0 = time.time()

        vbs = get_vb_data(D_base)
        entries = []
        padding = max(d + 2, 6)

        for vb_idx, (vb_name, bundle) in enumerate(vbs):
            t_vb = time.time()
            base_E = {ci: compute_E_intersection(bundle, ci, padding=padding)
                      for ci in range(3)}

            if d == 0:
                cfg = {'positions': {}, 'n_free': 0, 'partition': (0, 0, 0)}
                n_i, n_plus, n_minus, n_zero = compute_locus_ext(bundle, cfg, padding)
                entry = {
                    'bundle_name': vb_name,
                    'positions': {},
                    'partition': [0, 0, 0],
                    'n_free': 0,
                    'n_i': n_i, 'n_plus': n_plus, 'n_minus': n_minus, 'n_zero': n_zero,
                }
                entries.append(entry)
            else:
                t_enum = time.time()
                configs = enumerate_all_d_configs(bundle, d, verbose=verbose)
                enum_time = time.time() - t_enum

                t_ext = time.time()
                for cfg in configs:
                    n_i, n_plus, n_minus, n_zero = compute_locus_ext(bundle, cfg, padding)
                    if n_zero != cfg['n_free']:
                        mismatches += 1
                    pos_ser = {}
                    for ci, pts in cfg['positions'].items():
                        pos_ser[str(ci)] = [[int(p[0]), int(p[1])] for p in pts]
                    entry = {
                        'bundle_name': vb_name,
                        'positions': pos_ser,
                        'partition': list(cfg['partition']),
                        'n_free': cfg['n_free'],
                        'n_i': n_i, 'n_plus': n_plus, 'n_minus': n_minus, 'n_zero': n_zero,
                    }
                    entries.append(entry)
                ext_time = time.time() - t_ext

                if verbose:
                    vb_elapsed = time.time() - t_vb
                    print(f"    {vb_name}: {len(configs)} cfgs"
                          f" (enum {enum_time:.1f}s + ext1 {ext_time:.1f}s = {vb_elapsed:.1f}s)")

        elapsed = time.time() - t0
        pts = sum(1 for e in entries if e['n_zero'] == 0)
        p1s = len(entries) - pts
        print(f"  d={d} (from M({D_base})): {len(entries)} loci"
              f" [{pts} pts, {p1s} P¹] ({elapsed:.1f}s)")

        layers.append({'d': d, 'D_base': D_base, 'entries': entries})

    # Betti numbers
    total_loci = sum(len(layer['entries']) for layer in layers)
    poincare = {}
    for layer in layers:
        for e in layer['entries']:
            n_i, n0 = e['n_i'], e['n_zero']
            for k in range(n0 + 1):
                deg = 2 * n_i + 2 * k
                poincare[deg] = poincare.get(deg, 0) + comb(n0, k)

    betti = {k: v for k, v in sorted(poincare.items()) if v > 0}
    keys = sorted(betti.keys())
    max_k = keys[-1] if keys else 0
    chi = sum(betti.values())
    is_pal = all(betti.get(k, 0) == betti.get(max_k - k, 0) for k in keys)

    # Display
    elapsed_total = time.time() - t_total
    print(f"\n  {'─'*60}")
    print(f"  {total_loci} fixed loci, {elapsed_total:.1f}s total")

    if mismatches > 0:
        print(f"  {RED}⚠ {mismatches} n₀ mismatches (line-check disagrees with Ext¹){RESET}")
    else:
        print(f"  {GREEN}✓ n₀ check passed (line-check agrees with Ext¹){RESET}")

    print(f"\n  {BOLD}Betti numbers:{RESET}")
    print(f"  {'k':>4} │ {'b_k':>6} │ {'b_{d-k}':>7} │ ok")
    print(f"  {'─'*4}─┼─{'─'*6}─┼─{'─'*7}─┼────")
    for k in keys:
        if k > max_k // 2:
            break
        mirror = betti.get(max_k - k, 0)
        ok = "✓" if betti[k] == mirror else f"{RED}✗{RESET}"
        print(f"  {k:>4} │ {betti[k]:>6} │ {mirror:>7} │ {ok}")

    if is_pal:
        print(f"\n  {GREEN}✓ Palindromic (Poincaré duality){RESET}")
    else:
        print(f"\n  {RED}✗ NOT palindromic!{RESET}")

    terms = []
    for k in keys:
        c = betti[k]
        if k == 0:
            terms.append("1" if c == 1 else str(c))
        elif c == 1:
            terms.append(f"t^{k}")
        else:
            terms.append(f"{c}t^{k}")
    print(f"\n  P_t(M({D})) = {' + '.join(terms)}")
    print(f"  χ(M({D})) = {chi}")

    # Save
    if save:
        data = {
            'D': D, 'dim_C': dim_C, 'max_d': max_d,
            'total_loci': total_loci, 'layers': layers,
        }
        outfile = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"moduli_M{D}.json")
        with open(outfile, 'w') as f:
            json.dump(data, f)
        print(f"\n  Saved to moduli_M{D}.json")

    return betti, chi, is_pal


def main():
    parser = argparse.ArgumentParser(description="Compute Betti numbers of M(D) on P²")
    parser.add_argument('D', type=int, help='Discriminant (odd, D≡3 mod 4)')
    parser.add_argument('--save', action='store_true', help='Save to JSON for viewer')
    parser.add_argument('--verbose', '-v', action='store_true', help='Show per-bundle timing breakdown')
    parser.add_argument('--viewer', action='store_true', help='Launch GUI viewer after')
    args = parser.parse_args()

    D = args.D
    if D % 4 != 3:
        print(f"Error: D must be ≡ 3 mod 4 (got {D})")
        sys.exit(1)

    betti, chi, is_pal = compute_moduli(D, save=(args.save or args.viewer), verbose=args.verbose)

    if args.viewer:
        from moduli_viewer import ModuliViewer, load_from_json
        result = load_from_json(D)
        if result:
            layers, betti, dim_C, total_loci = result
            ModuliViewer(D, layers, betti, dim_C, total_loci)


if __name__ == "__main__":
    main()
