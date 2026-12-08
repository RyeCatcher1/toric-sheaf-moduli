"""
search_kool_dP7.py — Search for stable rank-2 bundles on dP7 (blow-up of P2 at 2 pts)
using Kool's notation.

Fan: (1,0),(0,1),(-1,0),(-1,-1),(0,-1) — 5 rays, 5 cones
Relations: D1 = D3+D4, D2 = D4+D5
Pic basis: {D3, D4, D5}
Intersection matrix: [[-1,1,0],[1,-1,1],[0,1,-1]]
H = -K_X = 2D3+3D4+2D5, H^2=7
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, time, json
from fractions import Fraction
from itertools import product as iterproduct

sys.path.insert(0, '.')

# --- Fan data ---

RAYS = [(1,0),(0,1),(-1,0),(-1,-1),(0,-1)]
CONES = [(0,1),(1,2),(2,3),(3,4),(4,0)]
N_RAYS = 5

# D_i in basis {D3,D4,D5}
D_IN_BASIS = [
    (1, 1, 0),  # D1 = D3+D4
    (0, 1, 1),  # D2 = D4+D5
    (1, 0, 0),  # D3
    (0, 1, 0),  # D4
    (0, 0, 1),  # D5
]

# Intersection matrix on {D3,D4,D5}
INT_MATRIX = [[-1, 1, 0], [1, -1, 1], [0, 1, -1]]

def intersect_classes(d1, d2):
    t = 0
    for i in range(3):
        for j in range(3):
            t += d1[i] * d2[j] * INT_MATRIX[i][j]
    return t

# H = -K_X = 2D3+3D4+2D5
H_BASIS = (2, 3, 2)

# H*D_i
H_WEIGHTS = [intersect_classes(H_BASIS, d) for d in D_IN_BASIS]
# Should be [2, 2, 1, 1, 1]


def compute_c1_c2(A_vals, deltas, pattern):
    """Compute c1 (in basis) and c2 for rank 2 on dP7."""
    r = 2

    # ch1 = -sum_i (2*A_i + D_i) * D_i_class
    ch1 = [0, 0, 0]
    for i in range(N_RAYS):
        weight = 2 * A_vals[i] + deltas[i]
        for k in range(3):
            ch1[k] -= weight * D_IN_BASIS[i][k]

    # ch2 = (1/2)(sum A_i*D_i)^2 + (1/2)(sum (A_i+D_i)*D_i)^2 - pi
    sum_A = [0, 0, 0]
    sum_AD = [0, 0, 0]
    for i in range(N_RAYS):
        for k in range(3):
            sum_A[k] += A_vals[i] * D_IN_BASIS[i][k]
            sum_AD[k] += (A_vals[i] + deltas[i]) * D_IN_BASIS[i][k]

    term1 = Fraction(intersect_classes(sum_A, sum_A), 2)
    term2 = Fraction(intersect_classes(sum_AD, sum_AD), 2)

    # Pi correction
    pi_total = 0
    for (r1, r2) in CONES:
        a1, a2 = A_vals[r1], A_vals[r2]
        dd1, dd2 = deltas[r1], deltas[r2]

        def same_line(ray_a, ray_b):
            if pattern == "all_distinct":
                return False
            if pattern == "all_equal":
                return True
            for g in pattern:
                if ray_a in g and ray_b in g:
                    return True
            return False

        lines_eq = same_line(r1, r2)

        l1_range = range(a1 - 1, a1 + dd1 + 1)
        l2_range = range(a2 - 1, a2 + dd2 + 1)

        for j in range(1, 3):
            for l1 in l1_range:
                for l2 in l2_range:
                    # chi_val
                    if dd1 == 0:
                        d_r1 = 0 if l1 < a1 else 2
                    else:
                        d_r1 = 0 if l1 < a1 else (1 if l1 < a1 + dd1 else 2)
                    if dd2 == 0:
                        d_r2 = 0 if l2 < a2 else 2
                    else:
                        d_r2 = 0 if l2 < a2 else (1 if l2 < a2 + dd2 else 2)

                    chi = 0
                    if d_r1 == 0 or d_r2 == 0:
                        chi = 0
                    elif d_r1 == 2 and d_r2 == 2:
                        chi = 2
                    elif d_r1 == 2:
                        chi = d_r2
                    elif d_r2 == 2:
                        chi = d_r1
                    else:
                        chi = 1 if lines_eq else 0

                    if chi >= j:
                        continue
                    row_ok = any(
                        (0 if (l1p < a1) else (2 if (dd1 == 0 or l1p >= a1+dd1) else 1)) >= 1
                        and ((lambda ll1: (
                            (0 if ll1 < a1 else (2 if (dd1==0 or ll1>=a1+dd1) else 1)),
                            d_r2
                        ))(l1p))
                        for l1p in l1_range if l1p >= l1
                    ) if False else False  # placeholder - redo properly

                    # Redo chi_val as function
                    pass

        # Actually let me just use a proper function
        def chi_val(l1, l2, a1=a1, a2=a2, dd1=dd1, dd2=dd2, leq=lines_eq):
            if dd1 == 0:
                dr1 = 0 if l1 < a1 else 2
            else:
                dr1 = 0 if l1 < a1 else (1 if l1 < a1+dd1 else 2)
            if dd2 == 0:
                dr2 = 0 if l2 < a2 else 2
            else:
                dr2 = 0 if l2 < a2 else (1 if l2 < a2+dd2 else 2)
            if dr1 == 0 or dr2 == 0:
                return 0
            if dr1 == 2 and dr2 == 2:
                return 2
            if dr1 == 2:
                return dr2
            if dr2 == 2:
                return dr1
            return 1 if leq else 0

        # Redo the pi count with proper function
        pi_cone = 0
        for j in range(1, 3):
            for l1 in l1_range:
                for l2 in l2_range:
                    if chi_val(l1, l2) >= j:
                        continue
                    row_ok = any(chi_val(l1p, l2) >= j for l1p in l1_range if l1p >= l1)
                    if not row_ok:
                        continue
                    col_ok = any(chi_val(l1, l2p) >= j for l2p in l2_range if l2p >= l2)
                    if col_ok:
                        pi_cone += 1
        pi_total += pi_cone

    ch2 = term1 + term2 - pi_total
    c1_sq = intersect_classes(ch1, ch1)
    c2 = Fraction(c1_sq, 2) - ch2

    return tuple(ch1), int(c2)


def is_stable(deltas, pattern, h_weights=H_WEIGHTS):
    """GIT stability: for each point P, sum_{i:p_i=P} h_i*D_i < (sum h_i*D_i)/2."""
    active = [i for i in range(N_RAYS) if deltas[i] > 0]
    if len(active) <= 1:
        return len(active) == 0  # 0 active = line bundle (trivially stable? no...)
    
    weighted = [h_weights[i] * deltas[i] for i in range(N_RAYS)]
    total = sum(weighted)
    if total == 0:
        return False

    if pattern == "all_distinct":
        return 2 * max(weighted[i] for i in active) < total
    if pattern == "all_equal":
        return 2 * sum(weighted[i] for i in active) < total  # always false

    # General pattern
    for g in pattern:
        active_in_g = [i for i in g if i in active]
        if not active_in_g:
            continue
        gw = sum(weighted[i] for i in active_in_g)
        if 2 * gw >= total:
            return False
    return True


def generate_patterns_5rays():
    """Generate incidence patterns for 5 rays.
    Only patterns relevant for rank 2: set partitions of {0,1,2,3,4}."""
    patterns = []
    patterns.append("all_distinct")

    # One pair (C(5,2)=10 choices)
    for i in range(5):
        for j in range(i+1, 5):
            others = [k for k in range(5) if k != i and k != j]
            patterns.append((frozenset([i,j]), frozenset([others[0]]),
                           frozenset([others[1]]), frozenset([others[2]])))

    # One triple (C(5,3)=10 choices)
    for i in range(5):
        for j in range(i+1, 5):
            for k in range(j+1, 5):
                others = [m for m in range(5) if m not in (i,j,k)]
                patterns.append((frozenset([i,j,k]), frozenset([others[0]]),
                               frozenset([others[1]])))

    # Two pairs (C(5,2)*C(3,2)/2 = 15 choices)
    from itertools import combinations
    pairs_seen = set()
    for pair1 in combinations(range(5), 2):
        remaining = [k for k in range(5) if k not in pair1]
        for pair2 in combinations(remaining, 2):
            single = [k for k in remaining if k not in pair2]
            key = frozenset([frozenset(pair1), frozenset(pair2)])
            if key not in pairs_seen:
                pairs_seen.add(key)
                patterns.append((frozenset(pair1), frozenset(pair2),
                               frozenset(single)))

    patterns.append("all_equal")
    return patterns


def get_effective_patterns_5(active, all_patterns):
    """Deduplicate patterns that are equivalent on active rays."""
    if len(active) == 0:
        return ["all_distinct"]
    if len(active) == 1:
        return ["all_distinct"]

    seen = set()
    result = []
    active_set = set(active)

    for pat in all_patterns:
        if pat == "all_distinct":
            key = frozenset(frozenset([i]) for i in active)
        elif pat == "all_equal":
            key = frozenset([frozenset(active)])
        else:
            groups = []
            for g in pat:
                ag = frozenset(i for i in g if i in active_set)
                if ag:
                    groups.append(ag)
            covered = set()
            for g in groups:
                covered.update(g)
            for i in active:
                if i not in covered:
                    groups.append(frozenset([i]))
            key = frozenset(groups)

        if key not in seen:
            seen.add(key)
            result.append(pat)
    return result


def classify_bundle(deltas, pattern):
    """Classify by: number of active rays + pattern type."""
    active = [i for i in range(N_RAYS) if deltas[i] > 0]
    n_active = len(active)
    active_set = set(active)

    if pattern == "all_distinct":
        return (n_active, "all_dist")
    if pattern == "all_equal":
        return (n_active, "all_equal")

    # Get group sizes among active rays
    groups = []
    covered = set()
    for g in pattern:
        ag = frozenset(i for i in g if i in active_set)
        if ag:
            groups.append(len(ag))
            covered.update(ag)
    for i in active:
        if i not in covered:
            groups.append(1)

    groups.sort(reverse=True)

    # Classify by group structure
    if groups == sorted([n_active], reverse=True):
        return (n_active, "all_equal")

    # 5 active cases
    if n_active == 5:
        if groups == [2, 1, 1, 1]:
            return (5, "1pair")
        elif groups == [3, 1, 1]:
            return (5, "1triple")
        elif groups == [2, 2, 1]:
            return (5, "2pair")
        else:
            return (5, f"other_{groups}")
    # 4 active cases
    elif n_active == 4:
        if groups == [1, 1, 1, 1]:
            return (4, "all_dist")
        elif groups == [2, 1, 1]:
            return (4, "1pair")
        elif groups == [2, 2]:
            return (4, "2pair")
        elif groups == [3, 1]:
            return (4, "1triple")
        else:
            return (4, f"other_{groups}")
    # 3 active
    elif n_active == 3:
        if groups == [1, 1, 1]:
            return (3, "all_dist")
        elif groups == [2, 1]:
            return (3, "1pair")
        else:
            return (3, f"other_{groups}")
    else:
        return (n_active, f"other_{groups}")


def search(target_c1, target_c2=None, max_delta=6, H_coeffs=H_BASIS, verbose=True):
    """Search for stable rank-2 bundles on dP7."""
    # Gauge: A1=A2=0. Determine A3,A4,A5 from c1 constraint.
    # ch1 = -sum_i (2A_i + d_i) * D_i_class = target_c1
    # With A1=A2=0:
    # ch1[k] = -sum_i (2A_i+d_i)*D_IN_BASIS[i][k]
    # = -(d1*D1[k] + d2*D2[k] + (2A3+d3)*D3[k] + (2A4+d4)*D4[k] + (2A5+d5)*D5[k])
    #
    # D1=(1,1,0), D2=(0,1,1), D3=(1,0,0), D4=(0,1,0), D5=(0,0,1)
    # ch1[0] = -(d1*1 + d2*0 + (2A3+d3)*1 + (2A4+d4)*0 + (2A5+d5)*0)
    #        = -(d1 + 2A3 + d3) = target_c1[0]
    #   => A3 = -(target_c1[0] + d1 + d3) / 2
    #
    # ch1[1] = -(d1*1 + d2*1 + 0 + (2A4+d4)*1 + 0)
    #        = -(d1 + d2 + 2A4 + d4) = target_c1[1]
    #   => A4 = -(target_c1[1] + d1 + d2 + d4) / 2
    #
    # ch1[2] = -(d1*0 + d2*1 + 0 + 0 + (2A5+d5)*1)
    #        = -(d2 + 2A5 + d5) = target_c1[2]
    #   => A5 = -(target_c1[2] + d2 + d5) / 2

    tc = target_c1
    patterns = generate_patterns_5rays()
    results = []
    checked = 0
    t0 = time.time()

    if verbose:
        print(f"dP7, rank 2, c1={tc} in basis (D3,D4,D5)")
        print(f"H=-K_X, H*D_i={H_WEIGHTS}")
        print(f"max_delta={max_delta}")
        print()

    for d1 in range(0, max_delta+1):
        found_this = 0
        for d2 in range(0, max_delta+1):
            for d3 in range(0, max_delta+1):
                for d4 in range(0, max_delta+1):
                    for d5 in range(0, max_delta+1):
                        if d1+d2+d3+d4+d5 == 0:
                            continue
                        # A3
                        num3 = -(tc[0] + d1 + d3)
                        if num3 % 2 != 0:
                            continue
                        A3 = num3 // 2
                        # A4
                        num4 = -(tc[1] + d1 + d2 + d4)
                        if num4 % 2 != 0:
                            continue
                        A4 = num4 // 2
                        # A5
                        num5 = -(tc[2] + d2 + d5)
                        if num5 % 2 != 0:
                            continue
                        A5 = num5 // 2

                        deltas = (d1, d2, d3, d4, d5)
                        A_vals = (0, 0, A3, A4, A5)
                        active = [i for i in range(5) if deltas[i] > 0]
                        eff_pats = get_effective_patterns_5(active, patterns)

                        for pat in eff_pats:
                            checked += 1
                            if not is_stable(deltas, pat):
                                continue

                            c1_got, c2 = compute_c1_c2(A_vals, deltas, pat)
                            if list(c1_got) != list(tc):
                                continue
                            if target_c2 is not None and c2 != target_c2:
                                continue

                            n_act, n_dist = classify_bundle(deltas, pat)
                            results.append({
                                'A': A_vals, 'deltas': deltas,
                                'pattern': pat, 'c2': c2,
                                'n_active': n_act, 'n_distinct': n_dist,
                            })
                            found_this += 1

        if verbose:
            elapsed = time.time() - t0
            print(f"  d1={d1}/{max_delta} | {elapsed:.1f}s | checked={checked:,} | "
                  f"found={len(results)} | +{found_this}")

    if verbose:
        elapsed = time.time() - t0
        print(f"\nTotal: {len(results)} bundles in {elapsed:.1f}s")

    return results


if __name__ == "__main__":
    # c1 = D3 = (1,0,0) in basis
    target_c1 = [1, 0, 0]
    max_delta = 4  # start small

    results = search(target_c1, max_delta=max_delta)

    by_c2 = {}
    for r in results:
        by_c2.setdefault(r['c2'], []).append(r)

    print(f"\n{'='*100}")
    print(f"  c2 | total | 5dist | 5,1pair | 5,1trip | 5,2pair | 4dist | 4,1pair | 3dist | other | euler")
    print(f"  ---|-------|-------|---------|---------|---------|-------|---------|-------|-------|------")

    for c2 in sorted(by_c2.keys()):
        if c2 > 10:
            break
        bundles = by_c2[c2]
        cats = {}
        for b in bundles:
            key = classify_bundle(tuple(b['deltas']), b['pattern'])
            cats[key] = cats.get(key, 0) + 1

        n5d = cats.get((5,"all_dist"), 0)
        n5p1 = cats.get((5,"1pair"), 0)
        n5t = cats.get((5,"1triple"), 0)
        n5pp = cats.get((5,"2pair"), 0)
        n4d = cats.get((4,"all_dist"), 0)
        n4p = cats.get((4,"1pair"), 0)
        n3d = cats.get((3,"all_dist"), 0)
        known = n5d + n5p1 + n5t + n5pp + n4d + n4p + n3d
        other = len(bundles) - known
        euler = 2*n5d - n5p1 + n5t + n5pp - n4d + n4p + n3d

        print(f"  {c2:2d} | {len(bundles):5d} | {n5d:5d} | {n5p1:7d} | {n5t:7d} | {n5pp:7d} | "
              f"{n4d:5d} | {n4p:7d} | {n3d:5d} | {other} | {euler}")

    # Compute generating function: [sum euler(c2)*q^c2] / prod(1-q^k)^10
    print(f"\n{'='*100}")
    print("Generating function: [sum e(c2)*q^c2] / prod_{k=1}^inf (1-q^k)^10")
    print(f"{'='*100}")

    # Collect euler chars
    max_c2_limit = 10
    euler_chars = {}
    for c2 in sorted(by_c2.keys()):
        if c2 > max_c2_limit:
            break
        bundles = by_c2[c2]
        cats = {}
        for b in bundles:
            key = classify_bundle(tuple(b['deltas']), b['pattern'])
            cats[key] = cats.get(key, 0) + 1
        n5d = cats.get((5,"all_dist"), 0)
        n5p1 = cats.get((5,"1pair"), 0)
        n5t = cats.get((5,"1triple"), 0)
        n5pp = cats.get((5,"2pair"), 0)
        n4d = cats.get((4,"all_dist"), 0)
        n4p = cats.get((4,"1pair"), 0)
        n3d = cats.get((3,"all_dist"), 0)
        euler_chars[c2] = 2*n5d - n5p1 + n5t + n5pp - n4d + n4p + n3d

    max_c2_ser = max(c2 for c2 in by_c2.keys() if c2 <= max_c2_limit) if by_c2 else max_c2_limit

    # Compute 1/prod(1-q^k)^10 as power series truncated at q^max_c2_ser
    inv_eta = {0: 1}
    for k in range(1, max_c2_ser + 1):
        for _ in range(10):  # exponent = 2 * n_rays = 10
            new_inv = {}
            for exp, coeff in inv_eta.items():
                m = 0
                while exp + m * k <= max_c2_ser:
                    new_exp = exp + m * k
                    new_inv[new_exp] = new_inv.get(new_exp, 0) + coeff
                    m += 1
            inv_eta = new_inv

    # Multiply: [sum e(c2)*q^c2] * [1/prod(1-q^k)^10]
    product = {}
    for c2_val, e_val in euler_chars.items():
        if e_val == 0 or c2_val < 1:
            continue
        for exp, coeff in inv_eta.items():
            new_exp = exp + c2_val
            if new_exp <= max_c2_ser:
                product[new_exp] = product.get(new_exp, 0) + coeff * e_val

    print("\n  q^k coefficient of [sum e(c2)*q^c2] / [prod (1-q^k)^10]:")
    print()
    for k in range(1, max_c2_ser + 1):
        val = product.get(k, 0)
        print(f"    q^{k}: {val}")
