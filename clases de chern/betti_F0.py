"""
betti_F0.py — Compute Betti numbers for moduli on F_0=P1xP1 using BB decomposition.

Uses the GENERAL Ext formula (Prop 1.3.4) with dual basis for each cone.

Setup: F_0, rank 2, c1=E (f3=1,f4=0), H=E+F=D1+D2.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time
from math import comb
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))

import numpy as np
from toric_stability import Fan, KlyachkoFiltration, KlyachkoBundle

sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'calculo_numeros_de_betti'))
from betti_helpers import (
    compute_E_intersection, m_from_E_intersection,
    _poly_mul, _poly_add, _mono_to_poly, _poly_div_by_1_minus_mono,
    poly_bar, classify_weights_fast,
)


def fan_F0():
    rays = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    cones = [(0, 1), (1, 2), (2, 3), (3, 0)]
    pic_basis = ["E", "F"]
    ray_classes = {
        0: [(Fraction(1), 0)],
        1: [(Fraction(1), 1)],
        2: [(Fraction(1), 0)],
        3: [(Fraction(1), 1)],
    }
    def intersect(d1, d2):
        return d1[0]*d2[1] + d1[1]*d2[0]
    return Fan(rays, cones, pic_basis, ray_classes, intersect)


def compute_dual_basis(n1, n2):
    """Dual basis {omega1, omega2} in M=Z^2 for cone spanned by n1, n2.
    Satisfies <omega_i, n_j> = delta_ij.
    """
    mat = np.array([[n1[0], n1[1]], [n2[0], n2[1]]], dtype=float)
    inv = np.linalg.inv(mat)
    # omega_i is the i-th COLUMN of inv (not row!)
    # because: inv @ mat = I means inv[i,:] @ mat[:,j] = delta_ij
    # but we need <omega_i, n_j> = delta_ij where n_j is ROW j of mat
    # i.e., omega_i @ n_j^T = delta_ij, i.e., (mat @ omega_i^T)[j] = delta_ij
    # So mat @ omega_i^T = e_i, meaning omega_i^T = mat^{-1} @ e_i = column i of mat^{-1}
    omega1 = (int(round(inv[0, 0])), int(round(inv[1, 0])))  # column 0
    omega2 = (int(round(inv[0, 1])), int(round(inv[1, 1])))  # column 1
    return omega1, omega2


def compute_ext1_general(bundle, fan):
    """Compute Ext^1(E,E) using the general formula with dual basis.
    
    Simply builds the rational expression and uses sympy cancel().
    """
    from sympy import symbols, expand, cancel
    t1, t2 = symbols('t1 t2')
    
    n_cones = fan.num_cones()
    ext1_expr = 1
    
    for cone_idx in range(n_cones):
        r1_idx, r2_idx = fan.cones[cone_idx]
        n1 = fan.rays[r1_idx]
        n2 = fan.rays[r2_idx]
        omega1, omega2 = compute_dual_basis(n1, n2)

        base_E = compute_E_intersection(bundle, cone_idx, padding=6)
        m_dict = m_from_E_intersection(base_E)

        E_expr = 0
        for (i, j), m in m_dict.items():
            if m == 0:
                continue
            # Negate indices: Klyachko i,j → Kool -i,-j
            e1 = (-i)*omega1[0] + (-j)*omega2[0]
            e2 = (-i)*omega1[1] + (-j)*omega2[1]
            E_expr += m * t1**e1 * t2**e2
        
        E_bar_expr = E_expr.subs({t1: 1/t1, t2: 1/t2})
        denom = (1 - t1**(-omega1[0]) * t2**(-omega1[1])) * \
                (1 - t1**(-omega2[0]) * t2**(-omega2[1]))
        
        ext1_expr -= E_expr * E_bar_expr / denom
    
    # cancel() simplifies the rational expression to a Laurent polynomial
    result_expr = cancel(ext1_expr)
    result_expanded = expand(result_expr)
    
    # Convert to dict {(e1,e2): coeff}
    result = {}
    terms = result_expanded.as_coefficients_dict()
    for monomial, coeff in terms.items():
        powers = monomial.as_powers_dict()
        e1 = int(powers.get(t1, 0))
        e2 = int(powers.get(t2, 0))
        c = int(coeff)
        if c != 0:
            result[(e1, e2)] = c
    
    return result


def compute_ext1_general_with_m(bundle, fan, m_dicts):
    """Compute Ext^1(E,E) with pre-computed (possibly modified) m_dicts."""
    from sympy import symbols, expand, cancel
    t1, t2 = symbols('t1 t2')
    
    n_cones = fan.num_cones()
    ext1_expr = 1
    
    for cone_idx in range(n_cones):
        r1_idx, r2_idx = fan.cones[cone_idx]
        n1 = fan.rays[r1_idx]
        n2 = fan.rays[r2_idx]
        omega1, omega2 = compute_dual_basis(n1, n2)

        m_dict = m_dicts[cone_idx]

        E_expr = 0
        for (i, j), m in m_dict.items():
            if m == 0:
                continue
            # Negate indices: Klyachko i,j → Kool -i,-j
            e1 = (-i)*omega1[0] + (-j)*omega2[0]
            e2 = (-i)*omega1[1] + (-j)*omega2[1]
            E_expr += m * t1**e1 * t2**e2
        
        E_bar_expr = E_expr.subs({t1: 1/t1, t2: 1/t2})
        denom = (1 - t1**(-omega1[0]) * t2**(-omega1[1])) * \
                (1 - t1**(-omega2[0]) * t2**(-omega2[1]))
        
        ext1_expr -= E_expr * E_bar_expr / denom
    
    result_expr = cancel(ext1_expr)
    result_expanded = expand(result_expr)
    
    result = {}
    terms = result_expanded.as_coefficients_dict()
    for monomial, coeff in terms.items():
        powers = monomial.as_powers_dict()
        e1 = int(powers.get(t1, 0))
        e2 = int(powers.get(t2, 0))
        c = int(coeff)
        if c != 0:
            result[(e1, e2)] = c
    
    return result


def build_klyachko_bundle(fan, A_vals, deltas, pattern):
    """Build a KlyachkoBundle from Kool parameters."""
    r = 2
    n_rays = fan.num_rays()
    L = [np.array([[1.0, float(i)]]) for i in range(n_rays)]

    if pattern == "all_distinct":
        lines = [L[i] for i in range(n_rays)]
    elif pattern == "all_equal":
        lines = [L[0]] * n_rays
    else:
        lines = [None] * n_rays
        line_idx = 0
        for g in pattern:
            for ray in g:
                lines[ray] = L[line_idx]
            line_idx += 1
        for i in range(n_rays):
            if lines[i] is None:
                lines[i] = L[line_idx]
                line_idx += 1

    filtrations = {}
    for i in range(n_rays):
        A = A_vals[i]
        d = deltas[i]
        if d == 0:
            levels = {-A: np.eye(r)}
        else:
            # Kool: 0 for λ<A, line for A≤λ<A+d, C² for λ≥A+d
            # Klyachko (j=-λ): C² for j≤-(A+d), line for -(A+d)+1≤j≤-A, 0 for j>-A
            # min_key = -(A+d) → full space for j ≤ min_key
            # max_key = -A → 0 for j > max_key
            # Need line at key -(A+d)+1 (first index where it drops to line)
            kly_full = -(A + d)       # min key: full space
            kly_drop = -(A + d) + 1   # first index with line
            kly_zero = -A             # max key: last index with line, 0 after
            if kly_drop <= kly_zero:
                levels = {kly_full: np.eye(r), kly_drop: lines[i], kly_zero: lines[i]}
            else:
                # d=1 case: kly_drop = kly_zero = -A
                levels = {kly_full: np.eye(r), kly_zero: lines[i]}
        filtrations[i] = KlyachkoFiltration(r, levels)

    return KlyachkoBundle(fan, r, filtrations)


def enumerate_d_configs_general(bundle, d):
    """Enumerate all valid d-singularity configs across all cones (any number of cones)."""
    from singularity_enum import enumerate_same_cone_configs
    from itertools import product as iterproduct
    
    fan = bundle.fan
    n_cones = len(fan.cones)
    
    # Precompute same-cone configs
    same_cone_cache = {}
    for ci in range(n_cones):
        for k in range(d + 1):
            if k == 0:
                same_cone_cache[(ci, 0)] = [((), 0)]
            else:
                same_cone_cache[(ci, k)] = enumerate_same_cone_configs(bundle, ci, k)
    
    # Generate all partitions of d into n_cones non-negative parts
    def partitions(total, parts):
        if parts == 1:
            yield (total,)
            return
        for i in range(total + 1):
            for rest in partitions(total - i, parts - 1):
                yield (i,) + rest
    
    results = []
    for partition in partitions(d, n_cones):
        configs_per_cone = [same_cone_cache[(ci, partition[ci])] for ci in range(n_cones)]
        for combo in iterproduct(*configs_per_cone):
            positions = {}
            total_free = 0
            for ci, (pos, nf) in enumerate(combo):
                if pos:
                    positions[ci] = pos
                total_free += nf
            results.append({
                'positions': positions,
                'n_free': total_free,
                'partition': partition,
            })
    
    return results


def compute_betti_F0(c2_target, c1_E=1, c1_F=0):
    """Compute Betti numbers of M(c2) on F_0 with c1=E, H=E+F.
    
    Includes all layers:
      d=0: vector bundles from M(c2)
      d=1: torsion-free sheaves, double dual in M(c2-1)
      d=2: double dual in M(c2-2)
      ...
    """
    from search_kool_Fa import search_stable_Fa

    fan = fan_F0()
    max_d = c2_target - 1  # c2' = c2 - d >= 1 means d <= c2 - 1

    print(f"M(c2={c2_target}) on F_0, c1={c1_E}E+{c1_F}F, H=E+F")
    print(f"  max singularity depth d = {max_d}")
    sys.stdout.flush()

    all_ni = []  # (n_i, n_zero)

    for d in range(max_d + 1):
        c2_base = c2_target - d
        print(f"\n  d={d}: finding VBs with c2={c2_base}...")
        sys.stdout.flush()

        t_search = time.time()
        results = search_stable_Fa(a=0, target_c1_E=c1_E, target_c1_F=c1_F,
                                   target_c2=c2_base, max_delta=10,
                                   verbose=False, H_coeffs=(1,1))
        print(f"    {len(results)} base VBs (search: {time.time()-t_search:.1f}s)")
        sys.stdout.flush()

        for r in results:
            A_vals = r['A']
            deltas = r['deltas']
            pat_str = r['pattern']
            if pat_str == 'all_distinct':
                pattern = 'all_distinct'
            elif pat_str == 'all_equal':
                pattern = 'all_equal'
            else:
                pattern = eval(pat_str)

            bundle = build_klyachko_bundle(fan, A_vals, deltas, pattern)

            if d == 0:
                # Just the VB itself
                t_ext = time.time()
                ext1 = compute_ext1_general(bundle, fan)
                print(f"      Ext^1 computed in {time.time()-t_ext:.1f}s")
                sys.stdout.flush()
                if ext1:
                    wc = classify_weights_fast(ext1)
                    all_ni.append((wc['n_i'], wc['zero']))
                    print(f"        Ext^1={ext1}, n_i={wc['n_i']}, n0={wc['zero']}")
                    sys.stdout.flush()
                else:
                    all_ni.append((0, 0))
                    print(f"        Ext^1=0")
                    sys.stdout.flush()
            else:
                # Enumerate singularity configs of depth d across 4 cones
                cfgs = enumerate_d_configs_general(bundle, d)
                print(f"      VB A={A_vals} D={deltas}: {len(cfgs)} sing configs")
                sys.stdout.flush()

                for cfg in cfgs:
                    # Modify E-intersection tables
                    base_E = {ci: compute_E_intersection(bundle, ci, padding=max(d+2, 6))
                              for ci in range(4)}
                    E_mod = {}
                    for ci in range(4):
                        em = dict(base_E[ci])
                        if ci in cfg['positions']:
                            for pt in cfg['positions'][ci]:
                                em[pt] = em.get(pt, 0) - 1
                        E_mod[ci] = em

                    # Compute Ext^1 with modified m_dicts
                    m_dicts = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(4)}
                    ext1 = compute_ext1_general_with_m(bundle, fan, m_dicts)
                    if ext1:
                        wc = classify_weights_fast(ext1)
                        all_ni.append((wc['n_i'], wc['zero']))
                        print(f"        ext1={ext1} n_i={wc['n_i']} n0={wc['zero']}")
                    else:
                        all_ni.append((0, 0))
                        print(f"        ext1=0")
                    sys.stdout.flush()

    # Compute Betti
    poincare = {}
    for ni, n0 in all_ni:
        for k in range(n0 + 1):
            deg = 2 * ni + 2 * k
            poincare[deg] = poincare.get(deg, 0) + comb(n0, k)

    betti = {k: v for k, v in sorted(poincare.items()) if v > 0}
    keys = sorted(betti.keys())
    max_k = keys[-1] if keys else 0
    is_pal = all(betti.get(k, 0) == betti.get(max_k - k, 0) for k in keys)
    chi = sum(betti.values())

    print(f"\n{'='*60}")
    print(f"  M(c2={c2_target}) on F_0, c1=E, H=E+F")
    print(f"  Total fixed loci: {len(all_ni)}")
    print(f"  chi = {chi}")
    print(f"  Palindromic: {is_pal}")
    print(f"  Betti: {betti}")
    terms = []
    for k in keys:
        c = betti[k]
        if k == 0:
            terms.append(str(c))
        elif c == 1:
            terms.append(f"t^{k}")
        else:
            terms.append(f"{c}t^{k}")
    print(f"  P_t = {' + '.join(terms)}")
    sys.stdout.flush()

    return betti


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("c2", type=int, nargs="?", default=1)
    parser.add_argument("--c1E", type=int, default=1)
    parser.add_argument("--c1F", type=int, default=0)
    args = parser.parse_args()
    compute_betti_F0(args.c2, c1_E=args.c1E, c1_F=args.c1F)
