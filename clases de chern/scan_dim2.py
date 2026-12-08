"""
scan_dim2.py — Find moduli M(r=2, c1, c2) with dim=2 and b2 != 1
on various toric surfaces.

Constraint: 4*c2 - c1^2 = 5  =>  c2 = (c1^2 + 5) / 4
So we need c1^2 ≡ 3 (mod 4) or c1^2 ≡ -1 (mod 4) i.e. c1^2 % 4 == 3.
Wait: 4c2 - c1^2 - 3 = 2 => 4c2 = c1^2 + 5 => c1^2 + 5 ≡ 0 (mod 4)
=> c1^2 ≡ 3 (mod 4) i.e. c1^2 mod 4 == 3.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, time
from itertools import product as iterproduct

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from betti_general import compute_betti, build_fan_from_rays

# --- Surfaces ---
SURFACES = {
    "F1": {
        "rays": [(1, 0), (0, 1), (-1, 1), (0, -1)],
        "H": [1, 2],
    },
    "dP7": {
        "rays": [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
        "H": [2, 3, 2],
    },
    "dP6": {
        "rays": [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
        "H": [1, 2, 2, 1],
    },
    "dP5": {
        "rays": [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)],
        "H": [2, 3, 5, 3, 2],
    },
}


def scan():
    results = []
    coeff_range = range(-2, 3)  # -2..2 for c1 coefficients

    for surf_name, surf in SURFACES.items():
        rays = surf["rays"]
        H = surf["H"]
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        k = len(fan.pic_basis)

        def iv(d1, d2):
            t = 0
            for a in range(k):
                for b in range(k):
                    t += d1[a] * d2[b] * int_matrix[a][b]
            return t

        # Check H is ample
        e = len(rays)
        h_weights = [iv(H, D_in_basis[i]) for i in range(e)]
        if not all(h > 0 for h in h_weights):
            print(f"  WARNING: H not ample on {surf_name}, skipping")
            continue

        print(f"\n{'='*60}")
        print(f"Surface: {surf_name} ({e} rays, Pic rank {k})")
        print(f"  H = {H}, H.D_i = {h_weights}")
        print(f"{'='*60}")
        sys.stdout.flush()

        # Enumerate c1 with small coefficients
        seen_c1 = set()
        for c1_tuple in iterproduct(*([coeff_range] * k)):
            c1 = list(c1_tuple)
            c1sq = iv(c1, c1)

            # dim = 2 requires 4*c2 = c1^2 + 5, so c1^2 + 5 must be divisible by 4
            if (c1sq + 5) % 4 != 0:
                continue
            c2 = (c1sq + 5) // 4
            if c2 < 1:
                continue

            # Check c1.H (need it for stability to be interesting)
            c1H = iv(c1, H)

            # Deduplicate by (c1sq, c1H, c2) — different c1 with same invariants
            # Actually keep all, they might give different results
            key = (tuple(c1), c2)
            if key in seen_c1:
                continue
            seen_c1.add(key)

            print(f"\n  Trying c1={c1}, c1^2={c1sq}, c2={c2}, c1.H={c1H}, dim=2")
            sys.stdout.flush()

            # Run Betti computation (suppress output)
            old_stdout = sys.stdout
            sys.stdout = io.StringIO()
            try:
                t0 = time.time()
                betti = compute_betti(rays, H, c1, c2, max_delta=8)
                elapsed = time.time() - t0
            except Exception as ex:
                sys.stdout = old_stdout
                print(f"    ERROR: {ex}")
                continue
            finally:
                sys.stdout = old_stdout

            if not betti:
                print(f"    Empty moduli (no fixed loci), {elapsed:.1f}s")
                continue

            # Extract b2
            b2 = betti.get(2, 0)
            chi = sum(betti.values())
            keys = sorted(betti.keys())
            terms = []
            for kk in keys:
                c = betti[kk]
                if kk == 0:
                    terms.append(str(c))
                elif c == 1:
                    terms.append(f"t^{kk}")
                else:
                    terms.append(f"{c}t^{kk}")
            pt_str = " + ".join(terms)

            max_k = keys[-1] if keys else 0
            is_pal = all(betti.get(kk, 0) == betti.get(max_k - kk, 0) for kk in keys)

            marker = " *** b2!=1 ***" if b2 != 1 else ""
            print(f"    P_t = {pt_str}  (b2={b2}, chi={chi}, pal={is_pal}) [{elapsed:.1f}s]{marker}")
            sys.stdout.flush()

            results.append({
                'surface': surf_name,
                'c1': c1, 'c1sq': c1sq, 'c2': c2,
                'c1H': c1H, 'H': H,
                'betti': betti, 'b2': b2, 'chi': chi,
                'P_t': pt_str, 'palindromic': is_pal,
            })

    # Summary
    print(f"\n\n{'='*70}")
    print(f"RESULTS WITH b2 != 1:")
    print(f"{'='*70}")
    interesting = [r for r in results if r['b2'] != 1]
    if not interesting:
        print("  None found.")
    else:
        print(f"{'Surface':<8} {'c1':<20} {'c1^2':>4} {'c2':>3} {'c1.H':>4} {'b2':>3} {'chi':>4} {'P_t'}")
        print(f"{'-'*80}")
        for r in interesting:
            print(f"{r['surface']:<8} {str(r['c1']):<20} {r['c1sq']:>4} {r['c2']:>3} {r['c1H']:>4} {r['b2']:>3} {r['chi']:>4} {r['P_t']}")

    print(f"\n\nAll results ({len(results)} total):")
    print(f"{'Surface':<8} {'c1':<20} {'c1^2':>4} {'c2':>3} {'c1.H':>4} {'b2':>3} {'chi':>4} {'pal':<5} {'P_t'}")
    for r in results:
        pal = "Y" if r['palindromic'] else "N"
        print(f"{r['surface']:<8} {str(r['c1']):<20} {r['c1sq']:>4} {r['c2']:>3} {r['c1H']:>4} {r['b2']:>3} {r['chi']:>4} {pal:<5} {r['P_t']}")


if __name__ == "__main__":
    scan()
