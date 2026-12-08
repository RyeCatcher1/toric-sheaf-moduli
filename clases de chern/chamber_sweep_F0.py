"""
chamber_sweep_F0.py — Sweep ample H on F₀ with c₁=E, c₂=1 to find stability chambers.

F₀ = P¹×P¹, Pic = Z² with basis {E, F} (= {D3, D4}).
Ample cone: α > 0, β > 0 (i.e., H = αE + βF with α,β > 0).
Stability depends on the ratio α/β (the "slope" of H in the ample cone).

Strategy: enumerate coprime (α, β) with α, β > 0 sorted by α+β,
compute Betti numbers for each, detect chamber walls where P_t changes.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time, json
from math import gcd
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from betti_general import compute_betti

# --- F₀ data ---
RAYS = [(1, 0), (0, 1), (-1, 0), (0, -1)]
# Pic basis: {D3, D4} = {E, F}
# c1 = E = [1, 0]
C1 = [1, 0]
C2 = 1
MAX_DELTA = 10


def sweep_chambers(max_norm=20, output_file="chambers_F0_c1E_c2_1.json"):
    """Sweep coprime (α,β) with α,β>0, sorted by α+β then α/β."""

    # Generate all coprime pairs with 1 <= α,β and α+β <= max_norm
    pairs = []
    for alpha in range(1, max_norm):
        for beta in range(1, max_norm - alpha + 1):
            if gcd(alpha, beta) == 1:
                pairs.append((alpha, beta))

    # Sort by ratio α/β (slope in ample cone) to detect walls cleanly
    pairs.sort(key=lambda p: Fraction(p[0], p[1]))

    print(f"F₀, c₁=E, c₂={C2}")
    print(f"Sweeping {len(pairs)} ample classes H=αE+βF (coprime, α+β ≤ {max_norm})")
    print(f"{'='*70}")
    print(f"{'α':>3} {'β':>3} {'α/β':<8} {'P_t':<40} {'chi':>4} {'time':>5}")
    print(f"{'-'*70}")
    sys.stdout.flush()

    results = []
    prev_betti = None
    chambers = []  # list of (ratio_range, betti)

    for alpha, beta in pairs:
        H = [alpha, beta]
        ratio = Fraction(alpha, beta)

        t0 = time.time()
        # Suppress stdout from compute_betti
        import io
        old_stdout = sys.stdout
        sys.stdout = io.StringIO()
        try:
            betti = compute_betti(RAYS, H, C1, C2, MAX_DELTA)
        except Exception as e:
            sys.stdout = old_stdout
            print(f"{alpha:>3} {beta:>3} {str(ratio):<8} ERROR: {e}")
            sys.stdout.flush()
            continue
        finally:
            sys.stdout = old_stdout
        elapsed = time.time() - t0

        # Format P_t
        keys = sorted(betti.keys())
        if keys:
            terms = []
            for k in keys:
                c = betti[k]
                if k == 0:
                    terms.append(str(c))
                elif c == 1:
                    terms.append(f"t^{k}")
                else:
                    terms.append(f"{c}t^{k}")
            pt_str = " + ".join(terms)
        else:
            pt_str = "0"

        chi = sum(betti.values())
        changed = (betti != prev_betti)
        marker = " <<<" if changed and prev_betti is not None else ""

        print(f"{alpha:>3} {beta:>3} {str(ratio):<8} {pt_str:<40} {chi:>4} {elapsed:>5.1f}s{marker}")
        sys.stdout.flush()

        entry = {
            "alpha": alpha,
            "beta": beta,
            "ratio": str(ratio),
            "ratio_float": float(ratio),
            "betti": {str(k): v for k, v in betti.items()},
            "P_t": pt_str,
            "chi": chi,
            "wall": changed and prev_betti is not None,
        }
        results.append(entry)

        if changed:
            if prev_betti is not None:
                chambers.append({"wall_at_ratio": str(ratio), "betti_after": betti})
            prev_betti = betti

    # Save
    output = {
        "surface": "F0",
        "c1": "E",
        "c2": C2,
        "max_delta": MAX_DELTA,
        "n_polarizations": len(results),
        "chambers_found": len(chambers),
        "results": results,
        "chambers": chambers,
    }

    with open(output_file, 'w') as f:
        json.dump(output, f, indent=2)

    print(f"\n{'='*70}")
    print(f"Done. {len(chambers)} chamber wall(s) detected.")
    print(f"Results saved to {output_file}")

    # Summary
    if chambers:
        print(f"\nChamber walls at ratios α/β =", [c["wall_at_ratio"] for c in chambers])


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-norm", type=int, default=12,
                        help="Max α+β to sweep (default 12)")
    parser.add_argument("--c2", type=int, default=1)
    parser.add_argument("--output", default="chambers_F0_c1E_c2_1.json")
    args = parser.parse_args()
    C2 = args.c2
    sweep_chambers(max_norm=args.max_norm, output_file=args.output)
