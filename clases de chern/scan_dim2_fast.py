"""
scan_dim2_fast.py — Find moduli M(r=2, c1, c2) with dim=2 and b2 != 1.

Strategy:
  1. Start with Hirzebruch surfaces F_a (a=0,1,2,3) — Pic rank 2, fast.
  2. Only then move to 5+ ray surfaces.
  3. For each surface, enumerate c1 with small coefficients, find c2 giving dim=2.
  4. Pick H ample with c1·H odd.
  5. Compute Betti numbers and report.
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


def fan_Fa(a):
    """Hirzebruch surface F_a: rays (1,0),(0,1),(-1,a),(0,-1)."""
    return [(1, 0), (0, 1), (-1, a), (0, -1)]


def get_int_data(rays):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    k = len(fan.pic_basis)
    e = len(rays)

    def iv(d1, d2):
        t = 0
        for a in range(k):
            for b in range(k):
                t += d1[a] * d2[b] * int_matrix[a][b]
        return t

    return fan, D_in_basis, int_matrix, k, e, iv


def find_ample_H(rays, D_in_basis, int_matrix, k, e, iv, c1, prefer_odd_c1H=True):
    """Find a small ample H with c1·H odd if possible."""
    coeff_range = range(1, 6)
    best = None
    for coeffs in iterproduct(*([coeff_range] * k)):
        H = list(coeffs)
        # Check ampleness: H·D_i > 0 for all i
        h_weights = [iv(H, D_in_basis[i]) for i in range(e)]
        if not all(h > 0 for h in h_weights):
            continue
        c1H = iv(c1, H)
        if prefer_odd_c1H and c1H % 2 == 0:
            continue
        # Prefer small norm
        if best is None or sum(coeffs) < sum(best):
            best = H
            break  # first found is fine
    if best is None:
        # Fallback: accept even c1·H
        for coeffs in iterproduct(*([coeff_range] * k)):
            H = list(coeffs)
            h_weights = [iv(H, D_in_basis[i]) for i in range(e)]
            if all(h > 0 for h in h_weights):
                return H
    return best


def run_case(rays, H, c1, c2, max_delta=8):
    """Run betti computation, return betti dict or None."""
    old = sys.stdout
    sys.stdout = io.StringIO()
    try:
        betti = compute_betti(rays, H, c1, c2, max_delta)
    except Exception:
        return None
    finally:
        sys.stdout = old
    return betti


def format_pt(betti):
    if not betti:
        return "0"
    keys = sorted(betti.keys())
    terms = []
    for k in keys:
        c = betti[k]
        if k == 0:
            terms.append(str(c))
        elif c == 1:
            terms.append(f"t^{k}")
        else:
            terms.append(f"{c}t^{k}")
    return " + ".join(terms)


def scan():
    coeff_range = range(-3, 4)
    results = []
    count = 0

    # Phase 1: Hirzebruch surfaces F_a, a=0..3
    surfaces_phase1 = [(f"F_{a}", fan_Fa(a)) for a in range(4)]
    # Phase 2: dP7, dP6
    surfaces_phase2 = [
        ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]),
        ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]),
    ]

    all_surfaces = surfaces_phase1 + surfaces_phase2

    print(f"{'Case':<30} {'c1^2':>4} {'c2':>3} {'c1H':>4} {'b2':>3} {'chi':>4} {'time':>5} P_t")
    print("=" * 100)
    sys.stdout.flush()

    for surf_name, rays in all_surfaces:
        fan, D_in_basis, int_matrix, k, e, iv = get_int_data(rays)

        seen = set()
        for c1_tuple in iterproduct(*([coeff_range] * k)):
            c1 = list(c1_tuple)
            if all(x == 0 for x in c1):
                continue

            c1sq = iv(c1, c1)
            # dim=2 requires 4*c2 - c1^2 - 3 = 2, i.e. c2 = (c1^2 + 5)/4
            if (c1sq + 5) % 4 != 0:
                continue
            c2 = (c1sq + 5) // 4
            if c2 < 1 or c2 > 4:
                continue

            # Find ample H with c1·H odd
            H = find_ample_H(rays, D_in_basis, int_matrix, k, e, iv, c1)
            if H is None:
                continue

            c1H = iv(c1, H)

            # Deduplicate by invariants that determine the moduli
            key = (surf_name, tuple(c1), c2, tuple(H))
            if key in seen:
                continue
            seen.add(key)

            t0 = time.time()
            betti = run_case(rays, H, c1, c2)
            elapsed = time.time() - t0

            if not betti:
                continue

            b2 = betti.get(2, 0)
            chi = sum(betti.values())
            pt = format_pt(betti)
            marker = " ***" if b2 != 1 else ""

            print(f"{surf_name + ' c1=' + str(c1):<30} {c1sq:>4} {c2:>3} {c1H:>4} {b2:>3} {chi:>4} {elapsed:>5.1f}s {pt}{marker}")
            sys.stdout.flush()

            results.append({
                'surface': surf_name, 'c1': c1, 'c1sq': c1sq,
                'c2': c2, 'c1H': c1H, 'H': H, 'b2': b2,
                'chi': chi, 'P_t': pt,
            })
            count += 1

    # Summary
    print(f"\n\n{'=' * 100}")
    print(f"RESULTS WITH b2 != 1:")
    print(f"{'=' * 100}")
    interesting = [r for r in results if r['b2'] != 1]
    if not interesting:
        print("  None found.")
    else:
        for r in interesting:
            print(f"  {r['surface']} c1={r['c1']} c1^2={r['c1sq']} c2={r['c2']} H={r['H']} "
                  f"b2={r['b2']} chi={r['chi']} P_t={r['P_t']}")

    print(f"\nTotal cases computed: {count}")


if __name__ == "__main__":
    scan()
