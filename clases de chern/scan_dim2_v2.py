"""
scan_dim2_v2.py — Fast scan for dim=2 moduli with b2 != 1.

Key insight: on Hirzebruch surfaces F_a, c1^2 is always even (F_0,F_2,F_3)
or gives b2=1 (F_1). We need surfaces with (-1)-curves, i.e. del Pezzo.

Go directly to dP7 (5 rays) and dP6 (6 rays).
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


def find_ample_H(D_in_basis, int_matrix, k, e, iv, c1):
    """Find smallest ample H with c1·H odd."""
    for s in range(2, 20):
        for coeffs in iterproduct(*([range(1, s+1)] * k)):
            if sum(coeffs) != s:
                continue
            H = list(coeffs)
            h_weights = [iv(H, D_in_basis[i]) for i in range(e)]
            if not all(h > 0 for h in h_weights):
                continue
            c1H = iv(c1, H)
            if c1H % 2 == 1:
                return H
    # Fallback: any ample
    for s in range(2, 20):
        for coeffs in iterproduct(*([range(1, s+1)] * k)):
            if sum(coeffs) != s:
                continue
            H = list(coeffs)
            h_weights = [iv(H, D_in_basis[i]) for i in range(e)]
            if all(h > 0 for h in h_weights):
                return H
    return None


def run_case(rays, H, c1, c2, max_delta=8):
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
    surfaces = [
        ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]),
        ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]),
    ]

    print(f"{'Case':<35} {'c1^2':>4} {'c2':>3} {'c1H':>4} {'b2':>3} {'chi':>4} {'t':>5} P_t")
    print("=" * 110)
    sys.stdout.flush()

    results = []

    for surf_name, rays in surfaces:
        fan, D_in_basis, int_matrix, k, e, iv = get_int_data(rays)

        # Enumerate c1 with small coefficients
        coeff_range = range(-2, 3)
        candidates = []

        for c1_tuple in iterproduct(*([coeff_range] * k)):
            c1 = list(c1_tuple)
            if all(x == 0 for x in c1):
                continue
            c1sq = iv(c1, c1)
            if (c1sq + 5) % 4 != 0:
                continue
            c2 = (c1sq + 5) // 4
            if c2 < 1 or c2 > 3:
                continue
            candidates.append((c1, c1sq, c2))

        # Sort by c2 (smaller = faster)
        candidates.sort(key=lambda x: (x[2], sum(abs(v) for v in x[0])))

        print(f"\n--- {surf_name}: {len(candidates)} candidates ---")
        sys.stdout.flush()

        for c1, c1sq, c2 in candidates:
            H = find_ample_H(D_in_basis, int_matrix, k, e, iv, c1)
            if H is None:
                continue
            c1H = iv(c1, H)

            t0 = time.time()
            betti = run_case(rays, H, c1, c2)
            elapsed = time.time() - t0

            if not betti:
                continue

            b2 = betti.get(2, 0)
            chi = sum(betti.values())
            pt = format_pt(betti)
            marker = " ***" if b2 != 1 else ""

            label = f"{surf_name} c1={c1} H={H}"
            print(f"{label:<35} {c1sq:>4} {c2:>3} {c1H:>4} {b2:>3} {chi:>4} {elapsed:>5.1f}s {pt}{marker}")
            sys.stdout.flush()

            results.append({
                'surface': surf_name, 'rays': rays, 'c1': c1, 'c1sq': c1sq,
                'c2': c2, 'c1H': c1H, 'H': H, 'b2': b2,
                'chi': chi, 'P_t': pt,
            })

    # Summary
    print(f"\n\n{'=' * 110}")
    interesting = [r for r in results if r['b2'] != 1]
    print(f"RESULTS WITH b2 != 1: ({len(interesting)} found)")
    print(f"{'=' * 110}")
    for r in interesting:
        print(f"  {r['surface']} c1={r['c1']} c1^2={r['c1sq']} c2={r['c2']} "
              f"H={r['H']} b2={r['b2']} chi={r['chi']} P_t = {r['P_t']}")

    print(f"\nTotal: {len(results)} cases computed.")


if __name__ == "__main__":
    scan()
