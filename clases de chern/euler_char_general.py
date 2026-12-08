"""
euler_char_general.py — Fast Euler characteristic computation for M(r=2, c1, c2)
on any smooth toric surface.

Uses only arithmetic (Kool's c2 formula + stability check + pattern enumeration).
NO sympy, NO Ext1 computation. This is the fast version.

The Euler characteristic is:
  chi(M) = sum over fixed loci of (-1)^{2*n_i}
         = sum over fixed loci of 1   (since all n_i are integers, (-1)^{2n_i}=1)
         = number of fixed loci (weighted by 2^{n_free} for loci with P^1 factors)

Wait — that's not right. chi = sum_k (-1)^k b_k.
For BB decomposition: chi = sum over loci of (-1)^{2*n_i} * chi(locus)
                          = sum over loci of chi(locus) = sum of 2^{n_free}
since (-1)^{2*n_i} = 1 always (even exponent).

So chi = total number of fixed loci (counting those with n_free>0 as 2^{n_free}).

For the VB layer (d=0): chi = sum over stable VBs of 2^{n_free_from_line_check}.
But computing n_free requires building the bundle and doing line-check on E-tables.

SIMPLER: For VBs only (d=0), if we skip n_free (assume all isolated = n_free=0):
  chi_VB = number of stable VBs with correct c2.

This gives an UPPER BOUND (equals chi when all loci are points).

Usage:
  python euler_char_general.py --rays "(1,0),(0,1),(-1,-1),(0,-1)" --H "8,7" --c1 "1,1" --max-c2 10
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time, re, argparse
from fractions import Fraction
from itertools import product as iterproduct

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays


def search_euler(rays, H_basis, target_c1, max_c2, max_delta=10):
    """Fast search: count stable VBs per c2. Returns dict c2 -> count."""
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e = len(rays); k = len(fan.pic_basis)

    def ivec(d1, d2):
        t = 0
        for a in range(k):
            for b in range(k):
                t += d1[a] * d2[b] * int_matrix[a][b]
        return t

    h_weights = [ivec(H_basis, D_in_basis[i]) for i in range(e)]
    assert all(h > 0 for h in h_weights), f"H not ample: H.D_i = {h_weights}"

    cones = fan.cones

    def sl(r1, r2, pat):
        if pat is None or pat == 'single':
            return False
        for g in pat:
            if r1 in g and r2 in g:
                return True
        return False

    def c2_arith(A_vals, deltas, pat):
        ch1 = [0] * k
        for i in range(e):
            w = 2 * A_vals[i] + deltas[i]
            for j in range(k):
                ch1[j] -= w * D_in_basis[i][j]
        sA = [sum(A_vals[i] * D_in_basis[i][j] for i in range(e)) for j in range(k)]
        sAD = [sum((A_vals[i] + deltas[i]) * D_in_basis[i][j] for i in range(e)) for j in range(k)]
        t1 = Fraction(ivec(sA, sA), 2)
        t2 = Fraction(ivec(sAD, sAD), 2)
        pi = 0
        for ci, (r1, r2) in enumerate(cones):
            a1, a2, dd1, dd2 = A_vals[r1], A_vals[r2], deltas[r1], deltas[r2]
            leq = sl(r1, r2, pat)
            for j in range(1, 3):
                for l1 in range(a1 - 1, a1 + dd1 + 1):
                    for l2 in range(a2 - 1, a2 + dd2 + 1):
                        def dv(l, a, dd):
                            return 0 if l < a else (2 if (dd == 0 or l >= a + dd) else 1)
                        dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)
                        def chi_fn(d1, d2):
                            if d1 == 0 or d2 == 0: return 0
                            if d1 == 2 and d2 == 2: return 2
                            if d1 == 2: return d2
                            if d2 == 2: return d1
                            return 1 if leq else 0
                        cv = chi_fn(dr1, dr2)
                        if cv >= j: continue
                        rok = any(chi_fn(dv(l1p, a1, dd1), dr2) >= j for l1p in range(l1, a1 + dd1 + 1))
                        if not rok: continue
                        cok = any(chi_fn(dr1, dv(l2p, a2, dd2)) >= j for l2p in range(l2, a2 + dd2 + 1))
                        if cok: pi += 1
        c1sq = ivec(ch1, ch1)
        ch2 = t1 + t2 - pi
        return int(Fraction(c1sq, 2) - ch2)

    def gen_pats(active):
        n = len(active)
        if n == 0: return [None]
        if n == 1: return ['single']
        def rgs(length):
            if length == 0: yield []; return
            def h(c, mx):
                if len(c) == length: yield list(c); return
                for v in range(mx + 1):
                    c.append(v); yield from h(c, max(mx, v + 1)); c.pop()
            yield from h([], 0)
        res = []
        for rg in rgs(n):
            gr = {}
            for idx, val in enumerate(rg):
                gr.setdefault(val, []).append(active[idx])
            res.append(tuple(frozenset(g) for g in gr.values()))
        return res

    by_c2 = {}  # c2 -> list of (deltas, A, pat, n_groups)
    t0 = time.time()

    for deltas in iterproduct(*([range(0, max_delta + 1)] * e)):
        if sum(deltas) == 0:
            continue
        A_vals = [0, 0] + [0] * (e - 2)
        valid = True
        for j in range(k):
            num = -(target_c1[j] + deltas[0] * D_in_basis[0][j] + deltas[1] * D_in_basis[1][j] + deltas[j + 2])
            if num % 2 != 0:
                valid = False; break
            A_vals[j + 2] = num // 2
        if not valid:
            continue
        A_vals = tuple(A_vals)
        active = [i for i in range(e) if deltas[i] > 0]
        seen = set()
        for pat in gen_pats(active):
            pkey = frozenset(frozenset(g) for g in pat) if pat not in (None, 'single') else pat
            if pkey in seen: continue
            seen.add(pkey)
            weighted = [h_weights[i] * deltas[i] for i in range(e)]
            total = sum(weighted)
            if total == 0: continue
            stable = True
            if pat is None or pat == 'single':
                stable = len(active) <= 1
            else:
                for g in pat:
                    if 2 * sum(weighted[i] for i in g if deltas[i] > 0) >= total:
                        stable = False; break
            if not stable: continue
            c2 = c2_arith(A_vals, deltas, pat)
            if c2 < 1 or c2 > max_c2: continue
            n_groups = 1 if pat in (None, 'single') else len(pat)
            by_c2.setdefault(c2, []).append({
                'deltas': deltas, 'A': A_vals, 'pattern': pat,
                'n_groups': n_groups, 'n_active': len(active),
            })

    elapsed = time.time() - t0
    return by_c2, elapsed, h_weights


def main():
    parser = argparse.ArgumentParser(description="Fast Euler char for M(r=2) on toric surfaces")
    parser.add_argument("--rays", required=True)
    parser.add_argument("--H", required=True)
    parser.add_argument("--c1", required=True)
    parser.add_argument("--max-c2", type=int, default=10)
    parser.add_argument("--max-delta", type=int, default=10)

    # Handle negative args
    argv = sys.argv[1:]
    fixed = []
    i = 0
    while i < len(argv):
        if argv[i] in ('--c1', '--H') and i + 1 < len(argv):
            fixed.append(f"{argv[i]}={argv[i+1]}")
            i += 2
        else:
            fixed.append(argv[i])
            i += 1
    args = parser.parse_args(fixed)

    rays = [(int(x), int(y)) for x, y in re.findall(r'\((-?\d+),\s*(-?\d+)\)', args.rays)]
    H = [int(x) for x in args.H.split(',')]
    c1 = [int(x) for x in args.c1.split(',')]

    e = len(rays); k = e - 2
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)

    def iv(d1, d2):
        t = 0
        for a in range(k):
            for b in range(k):
                t += d1[a] * d2[b] * int_matrix[a][b]
        return t

    c1sq = iv(c1, c1)
    c1H = iv(c1, H)
    Hsq = iv(H, H)
    h_weights = [iv(H, D_in_basis[i]) for i in range(e)]

    print(f"Surface: {e} rays, Pic rank {k}")
    print(f"  Rays: {rays}")
    print(f"  H = {H}, H² = {Hsq}")
    print(f"  c₁ = {c1}, c₁² = {c1sq}, c₁·H = {c1H}")
    print(f"  H·Dᵢ = {h_weights}")
    print(f"  max_c2 = {args.max_c2}, max_delta = {args.max_delta}")
    print()

    by_c2, elapsed, _ = search_euler(rays, H, c1, args.max_c2, args.max_delta)

    print(f"Search done in {elapsed:.1f}s")
    print()
    print(f"{'c2':>4} | {'total':>6} | {'n_grp=e':>7} | {'n_grp<e':>7} | {'max_Δ':>5} | {'exp_dim':>7} | {'chi(VB)':>7}")
    print(f"{'-'*70}")

    euler_chars = {}
    for c2 in range(1, args.max_c2 + 1):
        bundles = by_c2.get(c2, [])
        if not bundles:
            euler_chars[c2] = 0
            continue
        total = len(bundles)
        # n_groups = e means all rays have distinct lines (max freedom)
        n_max_groups = sum(1 for b in bundles if b['n_groups'] == b['n_active'] and b['n_active'] == e)
        n_other = total - n_max_groups
        max_d = max(max(b['deltas']) for b in bundles)
        exp_dim = 4 * c2 - c1sq - 3

        # Weight for m distinct lines: (-1)^{m+1} * (m-3)!
        # For m <= 2: (m-3)! is undefined, but m=1 or m=2 means few groups.
        # m=1: (-1)^2 * (-2)! — not applicable (single group = all equal)
        # m=2: (-1)^3 * (-1)! — not applicable
        # Convention: for m <= 2, the "factorial" part is 1 (no integration over lines)
        # Actually for m < 3: weight = 1 (isolated fixed point, no moduli of lines)
        # For m >= 3: weight = (-1)^{m+1} * (m-3)!
        import math
        chi_vb = 0
        for b in bundles:
            m = b['n_groups']
            if m <= 2:
                w = 1
            else:
                w = ((-1)**(m + 1)) * math.factorial(m - 3)
            chi_vb += w

        euler_chars[c2] = chi_vb

        print(f"{c2:>4} | {total:>6} | {n_max_groups:>7} | {n_other:>7} | {max_d:>5} | {exp_dim:>7} | {chi_vb:>7}")

    # Generating function
    print()
    print(f"{'='*70}")
    chi_S = 2 + k  # chi(O_S) * r^2 for rational surface with Pic rank k... 
    # Actually for rational surface chi(O_S) = 1, and the eta power is e(S) = chi_top(S) = 2 + k
    e_top = 2 + k  # Euler char of the surface = 2 + Pic rank for rational
    print(f"Topological Euler char of surface: e(S) = {e_top}")
    print(f"Generating function: [sum chi(c2)*q^c2] / prod_{{k=1}}^inf (1-q^k)^{2*e_top}")
    print(f"{'='*70}")

    # Compute inverse eta product
    max_q = args.max_c2
    eta_power = 2 * e_top
    inv_eta = {0: 1}
    for kk in range(1, max_q + 1):
        for _ in range(eta_power):
            new_inv = {}
            for exp, coeff in inv_eta.items():
                m = 0
                while exp + m * kk <= max_q:
                    new_exp = exp + m * kk
                    new_inv[new_exp] = new_inv.get(new_exp, 0) + coeff
                    m += 1
            inv_eta = new_inv

    # Divide: coefficients of chi_series / eta_product
    # Actually: generating_function = sum chi(c2) * q^c2 / prod(1-q^k)^{2e(S)}
    # The "divided" series is: a_n = sum_{c2} chi(c2) * [q^{n-c2} in inv_eta]
    print()
    print(f"  q^n coeff of [sum chi(c2)*q^c2] / [prod (1-q^k)^{eta_power}]:")
    print()
    for n in range(1, max_q + 1):
        coeff = 0
        for c2_val, chi_val in euler_chars.items():
            if chi_val == 0: continue
            remainder = n - c2_val
            if remainder >= 0 and remainder in inv_eta:
                coeff += chi_val * inv_eta[remainder]
        if coeff != 0:
            print(f"    q^{n}: {coeff}")


if __name__ == "__main__":
    main()
