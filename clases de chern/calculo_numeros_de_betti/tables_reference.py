"""
Reference tables for E^{rho1,rho2}(i,j) and m[rho1,rho2](i,j)
for toric fixed points in moduli spaces M(D) on P².

Generates and prints the tables for:
  - M(3): D=3, c₁=-H, c₂=1 — 1 vector bundle
  - M(7): D=7, c₁=-H, c₂=2 — 3 vector bundles

Run directly to see all tables.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle, fan_P2,
)
from betti_helpers import compute_E_intersection, m_from_E_intersection

RAY_NAMES = {0: "alpha", 1: "beta", 2: "gamma"}


# ─── Bundle definitions ───────────────────────────────────────────────────────

def bundle_M3() -> KlyachkoBundle:
    """T_{P2}(-2): the unique toric VB in M(3)."""
    fan = fan_P2()
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0.0, 1.0]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 0.0]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 1.0]])}),
    })


def bundles_M7() -> list[tuple[str, KlyachkoBundle]]:
    """3 toric VBs in M(7), from exact sequences. (a,b,c)=(1,2,2) permutations."""
    fan = fan_P2()
    r = 2

    # Bundle 1: O(alpha-beta-gamma) + O(beta-alpha-gamma) + O(-alpha-beta)
    # alpha: width 2 (line at 0,1), beta: width 1 (line at 0), gamma: width 1 (line at 0)
    b1 = KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 0.0]]), 1: np.array([[1.0, 0.0]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[0.0, 1.0]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[-1.0, -1.0]])}),
    })

    # Bundle 2: O(alpha-beta-gamma) + O(gamma-alpha-beta) + O(-alpha-gamma)
    # alpha: width 2 (line at 0,1), beta: width 1 (line at 0), gamma: width 2 (line at 0,1)
    b2 = KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 0.0]]), 1: np.array([[1.0, 0.0]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[-1.0, -1.0]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[0.0, 1.0]]), 1: np.array([[0.0, 1.0]])}),
    })

    # Bundle 3: O(beta-alpha-gamma) + O(gamma-alpha-beta) + O(-beta-gamma)
    # alpha: width 1 (line at 0), beta: width 2 (line at 0,1), gamma: width 2 (line at 0,1)
    b3 = KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[-1.0, -1.0]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 0.0]]), 1: np.array([[1.0, 0.0]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[0.0, 1.0]]), 1: np.array([[0.0, 1.0]])}),
    })

    return [
        ("VB1: O(a-b-g)+O(b-a-g)+O(-a-b)", b1),
        ("VB2: O(a-b-g)+O(g-a-b)+O(-a-g)", b2),
        ("VB3: O(b-a-g)+O(g-a-b)+O(-b-g)", b3),
    ]


# ─── Table printing ──────────────────────────────────────────────────────────

def print_tables(name: str, bundle: KlyachkoBundle):
    """Print E-intersection and m tables for all cones of a bundle."""
    fan = bundle.fan
    print(f"\n{'─'*60}")
    print(f"  {name}")
    print(f"{'─'*60}")

    for ci in range(len(fan.cones)):
        r1, r2 = fan.cones[ci]
        E_int = compute_E_intersection(bundle, ci)
        m = m_from_E_intersection(E_int)

        rn1, rn2 = RAY_NAMES[r1], RAY_NAMES[r2]

        # Filter to interesting range (where values are nonzero)
        i_vals = sorted(set(k[0] for k in E_int.keys() if E_int[k] > 0))
        j_vals = sorted(set(k[1] for k in E_int.keys() if E_int[k] > 0))
        # extend by 1 to show the zeros at boundary
        if i_vals:
            i_vals = list(range(min(i_vals), max(i_vals) + 2))
        if j_vals:
            j_vals = list(range(min(j_vals), max(j_vals) + 2))

        print(f"\n  Cone ({rn1},{rn2}):")
        print(f"    E^{{{rn1},{rn2}}}(i,j) = dim(E^{rn1}(i) ∩ E^{rn2}(j)):")
        print("    %4s" % "i\\j", "".join(f"{j:>4}" for j in j_vals))
        for i in i_vals:
            print(f"    {i:>4}", "".join(f"{E_int.get((i,j),0):>4}" for j in j_vals))

        if m:
            mi = sorted(set(k[0] for k in m.keys()))
            mj = sorted(set(k[1] for k in m.keys()))
            print(f"    m[{rn1},{rn2}](i,j):")
            print("    %4s" % "i\\j", "".join(f"{j:>4}" for j in mj))
            for i in mi:
                print(f"    {i:>4}", "".join(f"{m.get((i,j),0):>4}" for j in mj))
    print()


# ─── Main ────────────────────────────────────────────────────────────────────

def main():
    print("=" * 60)
    print("  REFERENCE TABLES: E-intersection and m matrices")
    print("=" * 60)

    # M(3)
    print("\n\n" + "=" * 60)
    print("  M(3): D=3, c1=-H, c2=1  —  1 vector bundle")
    print("=" * 60)
    print_tables("T_{P2}(-2)", bundle_M3())

    # M(7)
    print("\n\n" + "=" * 60)
    print("  M(7): D=7, c1=-H, c2=2  —  3 vector bundles")
    print("=" * 60)
    for name, bundle in bundles_M7():
        print_tables(name, bundle)


if __name__ == "__main__":
    main()
