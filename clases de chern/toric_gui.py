"""
toric_gui.py — Friendly graphical interface for toric_stability.py

Displays the fan (rays with labels) in a matplotlib window, with bundle info,
intersection numbers, Chern classes, and stability results printed below.

Usage:
    python toric_gui.py              # Interactive menu
    python toric_gui.py --example tp2
    python toric_gui.py --example p1xp1 --bundle "O(1,-3)+O(0,3)" --H 1 1
    python toric_gui.py --history    # List past sessions
    python toric_gui.py --replay 3   # Replay session #3
"""

from __future__ import annotations
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys
import os
import json
import argparse
from datetime import datetime
from fractions import Fraction

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

from toric_stability import (
    Fan,
    KlyachkoBundle,
    KlyachkoFiltration,
    fan_P2,
    fan_P1xP1,
    bundle_tangent_P2,
    bundle_direct_sum_P1xP1,
    compute_chern_class,
    compute_bifiltration,
    compute_mu_total,
    is_stable,
    is_semistable,
    find_destabilizing_subspace,
    subspace_dim,
    bundle_to_dict,
    bundle_from_dict,
)


# ---------------------------------------------------------------------------
# Session history
# ---------------------------------------------------------------------------

HISTORY_FILE = "toric_history.json"


def _load_history() -> list[dict]:
    """Load session history from disk."""
    if not os.path.exists(HISTORY_FILE):
        return []
    with open(HISTORY_FILE, "r") as f:
        return json.load(f)


def _save_history(history: list[dict]):
    """Save session history to disk."""
    with open(HISTORY_FILE, "w") as f:
        json.dump(history, f, indent=2)


def save_session(bundle: KlyachkoBundle, H: list[Fraction], title: str):
    """Save the current session (bundle + H + title) to history."""
    history = _load_history()
    entry = {
        "timestamp": datetime.now().isoformat(timespec="seconds"),
        "title": title,
        "H": [str(h) for h in H],
        "bundle": bundle_to_dict(bundle),
    }
    history.append(entry)
    _save_history(history)
    print(f"  [Session saved as #{len(history)}]")


def list_history():
    """Print all saved sessions."""
    history = _load_history()
    if not history:
        print("No saved sessions yet.")
        return
    print(f"\n{'#':>3}  {'Date':20}  {'Title'}")
    print("─" * 60)
    for i, entry in enumerate(history, 1):
        ts = entry.get("timestamp", "?")
        title = entry.get("title", "untitled")
        print(f"{i:>3}  {ts:20}  {title}")
    print()


def replay_session(index: int):
    """Reload and display a saved session by its 1-based index."""
    history = _load_history()
    if index < 1 or index > len(history):
        print(f"Invalid session #{index}. Use --history to see available sessions.")
        sys.exit(1)
    entry = history[index - 1]
    print(f"Replaying session #{index}: {entry['title']} ({entry['timestamp']})")
    bundle = bundle_from_dict(entry["bundle"])
    H = [Fraction(h) for h in entry["H"]]
    title = entry["title"]
    show_bundle(bundle, H, title=title)


# ---------------------------------------------------------------------------
# Safe input helpers (retry on invalid input instead of crashing)
# ---------------------------------------------------------------------------


def _ask(prompt: str, parser, error_msg: str = "Invalid input. Try again."):
    """Repeatedly ask for input until parser succeeds.

    Parameters
    ----------
    prompt : str
        The prompt shown to the user.
    parser : callable
        A function that takes the raw string and returns the parsed value.
        Should raise ValueError or similar on bad input.
    error_msg : str
        Message shown on failure.

    Returns
    -------
    The parsed value.
    """
    while True:
        raw = input(prompt).strip()
        try:
            return parser(raw)
        except (ValueError, IndexError, KeyError, ZeroDivisionError) as e:
            print(f"  ✗ {error_msg} ({e})")


def _ask_int(prompt: str, *, default: int | None = None, positive: bool = False) -> int:
    """Ask for an integer with optional default and positivity check."""
    while True:
        raw = input(prompt).strip()
        if not raw and default is not None:
            return default
        try:
            val = int(raw)
            if positive and val <= 0:
                print("  ✗ Must be a positive integer. Try again.")
                continue
            return val
        except ValueError:
            print(f"  ✗ '{raw}' is not a valid integer. Try again.")


def _ask_choice(prompt: str, valid: list[str]) -> str:
    """Ask for a choice from a set of valid options."""
    while True:
        raw = input(prompt).strip()
        if raw in valid:
            return raw
        print(f"  ✗ Invalid choice '{raw}'. Options: {', '.join(valid)}")


# ---------------------------------------------------------------------------
# Fan visualization
# ---------------------------------------------------------------------------


def draw_fan(fan: Fan, ax: plt.Axes, title: str = "Fan"):
    """Draw the fan rays in 2D with labels."""
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=14, fontweight="bold")
    ax.axhline(0, color="gray", linewidth=0.3)
    ax.axvline(0, color="gray", linewidth=0.3)

    # Draw cones as shaded regions
    for i, j in fan.cones:
        ri = np.array(fan.rays[i], dtype=float)
        rj = np.array(fan.rays[j], dtype=float)
        # Light fill for the cone
        triangle = plt.Polygon(
            [[0, 0], ri * 1.4, rj * 1.4],
            alpha=0.06, color="steelblue", linewidth=0
        )
        ax.add_patch(triangle)

    # Draw rays
    colors = plt.cm.Set1(np.linspace(0, 1, max(fan.num_rays(), 3)))
    for idx, (rx, ry) in enumerate(fan.rays):
        length = 1.3
        ax.annotate(
            "",
            xy=(rx * length, ry * length),
            xytext=(0, 0),
            arrowprops=dict(
                arrowstyle="-|>",
                color=colors[idx],
                lw=2,
            ),
        )
        # Label
        label_offset = 0.15
        lx = rx * (length + label_offset)
        ly = ry * (length + label_offset)

        # Build ray name from ray_classes
        ray_name = _ray_class_str(fan, idx)
        ax.text(
            lx, ly,
            f"ρ{idx} = ({rx},{ry})\nD{idx} = {ray_name}",
            fontsize=8,
            ha="center", va="center",
            color=colors[idx],
            fontweight="bold",
        )

    # Set limits
    max_coord = max(max(abs(r[0]), abs(r[1])) for r in fan.rays) + 0.8
    ax.set_xlim(-max_coord, max_coord)
    ax.set_ylim(-max_coord, max_coord)
    ax.grid(True, alpha=0.2)


def _ray_class_str(fan: Fan, ray_idx: int) -> str:
    """Format D_ρ as a string in the Picard basis."""
    parts = []
    for coeff, basis_idx in fan.ray_classes[ray_idx]:
        name = fan.pic_basis[basis_idx]
        if coeff == Fraction(1):
            parts.append(name)
        elif coeff == Fraction(-1):
            parts.append(f"-{name}")
        else:
            parts.append(f"{coeff}·{name}")
    return " + ".join(parts) if parts else "0"


# ---------------------------------------------------------------------------
# Info panel
# ---------------------------------------------------------------------------


def format_bundle_info(bundle: KlyachkoBundle, H: list[Fraction]) -> str:
    """Format all bundle information as a text block."""
    lines = []
    fan = bundle.fan

    # --- Fan info ---
    lines.append("═══ FAN ═══")
    lines.append(f"  Surface: {len(fan.pic_basis)}-dim Picard group, "
                 f"{fan.num_rays()} rays, {fan.num_cones()} cones")
    lines.append(f"  Smooth: {fan.is_smooth()}")
    lines.append(f"  Pic basis: {fan.pic_basis}")
    lines.append("")

    # --- Intersection matrix ---
    lines.append("═══ INTERSECTION PAIRING ═══")
    k = len(fan.pic_basis)
    header = "       " + "  ".join(f"{fan.pic_basis[j]:>6}" for j in range(k))
    lines.append(header)
    for i in range(k):
        ei = [Fraction(0)] * k
        ei[i] = Fraction(1)
        row_vals = []
        for j in range(k):
            ej = [Fraction(0)] * k
            ej[j] = Fraction(1)
            val = fan.intersect(ei, ej)
            row_vals.append(f"{val:>6}")
        lines.append(f"  {fan.pic_basis[i]:>4}  " + "  ".join(row_vals))
    lines.append("")

    # --- Bundle info ---
    lines.append("═══ BUNDLE ═══")
    lines.append(f"  Rank: {bundle.rank}")
    lines.append("  Filtrations:")
    for ray_idx in range(fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        if filt.levels:
            keys = sorted(filt.levels.keys())
            dims = [subspace_dim(filt.filtration_at(k), bundle.rank) for k in keys]
            jumps_str = ", ".join(f"i={k}→dim {d}" for k, d in zip(keys, dims))
        else:
            jumps_str = "trivial (always V)"
        lines.append(f"    ρ{ray_idx}: {jumps_str}")
    lines.append("")

    # --- Chern classes ---
    lines.append("═══ CHERN CLASSES ═══")
    chern = compute_chern_class(bundle)
    c1_str = " + ".join(
        f"{chern.deg1[i]}·{fan.pic_basis[i]}"
        for i in range(k) if chern.deg1[i] != 0
    ) or "0"
    lines.append(f"  c₁(E) = {c1_str}")
    lines.append(f"  c₂(E) = {chern.deg2}")
    lines.append("")

    # --- Stability ---
    lines.append("═══ STABILITY ═══")
    H_str = " + ".join(
        f"{H[i]}·{fan.pic_basis[i]}" for i in range(k) if H[i] != 0
    ) or "0"
    lines.append(f"  Polarization H = {H_str}")

    try:
        mu_total = compute_mu_total(bundle, H)
        lines.append(f"  μ(E) = {mu_total} = {float(mu_total):.4f}")

        stable = is_stable(bundle, H)
        semistable = is_semistable(bundle, H)
        lines.append(f"  Stable:     {'YES ✓' if stable else 'NO ✗'}")
        lines.append(f"  Semistable: {'YES ✓' if semistable else 'NO ✗'}")

        if not semistable:
            W = find_destabilizing_subspace(bundle, H)
            if W is not None:
                from toric_stability import compute_mu
                mu_W = compute_mu(bundle, H, W)
                lines.append(f"  Destabilizing subspace (dim {subspace_dim(W, bundle.rank)}):")
                lines.append(f"    basis = {W.tolist()}")
                lines.append(f"    μ(W) = {mu_W} > μ(E) = {mu_total}")
    except ValueError as e:
        lines.append(f"  ERROR: {e}")

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main display
# ---------------------------------------------------------------------------


def show_bundle(bundle: KlyachkoBundle, H: list[Fraction], title: str = ""):
    """Display fan plot and bundle info in a matplotlib window."""
    # Auto-save to history
    save_session(bundle, H, title or "untitled")

    fig = plt.figure(figsize=(10, 8))

    # Top: fan plot
    ax_fan = fig.add_axes([0.05, 0.45, 0.9, 0.50])
    draw_fan(bundle.fan, ax_fan, title=title or "Fan")

    # Bottom: text info
    ax_text = fig.add_axes([0.05, 0.02, 0.9, 0.40])
    ax_text.axis("off")

    info = format_bundle_info(bundle, H)
    ax_text.text(
        0.0, 1.0, info,
        transform=ax_text.transAxes,
        fontsize=8,
        fontfamily="monospace",
        verticalalignment="top",
    )

    plt.show()


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def parse_args():
    parser = argparse.ArgumentParser(
        description="Visualize toric vector bundles and check stability."
    )
    parser.add_argument(
        "--example", choices=["tp2", "p1xp1"],
        help="Use a built-in example surface"
    )
    parser.add_argument(
        "--bundle", type=str, default=None,
        help='Bundle spec, e.g. "tangent" or "O(1,-3)+O(0,3)"'
    )
    parser.add_argument(
        "--H", type=int, nargs="+", default=None,
        help="Ample divisor coefficients (positive integers)"
    )
    parser.add_argument(
        "--history", action="store_true",
        help="List all saved sessions"
    )
    parser.add_argument(
        "--replay", type=int, default=None, metavar="N",
        help="Replay saved session #N"
    )
    return parser.parse_args()


def build_custom_fan() -> Fan:
    """Interactively build a custom fan from user input."""
    import re

    print("\n--- Custom Fan Builder ---")

    # Parse rays
    def _parse_rays(s):
        matches = re.findall(r"\((-?\d+)\s*,\s*(-?\d+)\)", s)
        if not matches:
            raise ValueError("Use format: (1,0), (0,1), (-1,-1)")
        rays = [(int(x), int(y)) for x, y in matches]
        if any(r == (0, 0) for r in rays):
            raise ValueError("Rays cannot be the zero vector (0,0)")
        return rays

    print("Enter rays as comma-separated pairs, e.g.: (1,0), (0,1), (-1,-1)")
    rays = _ask("Rays: ", _parse_rays, "Could not parse rays.")
    n_rays = len(rays)
    print(f"  ✓ Parsed {n_rays} rays: {rays}")

    # Parse cones
    def _parse_cones(s):
        # "complete" shortcut: consecutive pairs + wrap-around
        if s.lower() in ("complete", "c", ""):
            return [(i, (i + 1) % n_rays) for i in range(n_rays)]
        matches = re.findall(r"\((\d+)\s*,\s*(\d+)\)", s)
        if not matches:
            raise ValueError("Use format: (0,1), (1,2), (2,0)  or type 'complete'")
        cones = [(int(i), int(j)) for i, j in matches]
        for i, j in cones:
            if i >= n_rays or j >= n_rays:
                raise ValueError(f"Index out of range: ({i},{j}), only {n_rays} rays")
            if i == j:
                raise ValueError(f"Cone ({i},{j}) has repeated index")
        return cones

    print(f"Enter cones as pairs of ray indices (0-{n_rays-1}), e.g.: (0,1), (1,2), (2,0)")
    print(f"  Or type 'complete' (or just press Enter) for a complete fan: (0,1),(1,2),...,({n_rays-1},0)")
    cones = _ask("Cones: ", _parse_cones, "Could not parse cones.")
    print(f"  ✓ Parsed {len(cones)} cones: {cones}")

    # Picard basis
    def _parse_pic(s):
        if not s:
            raise ValueError("Cannot be empty")
        return [name.strip() for name in s.split(",") if name.strip()]

    print("Enter Picard basis names, comma-separated, e.g.: H  or  H1, H2")
    pic_basis = _ask("Pic basis: ", _parse_pic, "Could not parse basis names.")
    k = len(pic_basis)
    print(f"  ✓ Pic basis ({k} generators): {pic_basis}")

    # Ray classes
    print(f"\nFor each ray, express D_ρ in the Picard basis.")
    print(f"  Format: coefficients comma-separated. E.g. for D0 = 2H1 - H2, enter: 2, -1")
    ray_classes = {}
    for idx in range(n_rays):
        def _parse_coeffs(s, _k=k):
            coeffs = [Fraction(c.strip()) for c in s.split(",")]
            if len(coeffs) > _k:
                raise ValueError(f"Too many coefficients (expected {_k})")
            return coeffs

        coeffs = _ask(
            f"  D{idx} = ? [{', '.join(pic_basis)}]: ",
            _parse_coeffs,
            f"Enter {k} comma-separated numbers."
        )
        if len(coeffs) < k:
            coeffs.extend([Fraction(0)] * (k - len(coeffs)))
        ray_classes[idx] = [(coeffs[i], i) for i in range(k) if coeffs[i] != 0]
        if not ray_classes[idx]:
            ray_classes[idx] = [(Fraction(0), 0)]

    # Intersection matrix
    print(f"\nEnter the {k}×{k} intersection matrix (symmetric).")
    print(f"  Row by row, comma-separated. E.g. for P²: 1")
    print(f"  For P¹×P¹: 0,1 then 1,0")
    intersect_matrix = []
    for i in range(k):
        def _parse_row(s, _k=k):
            row = [Fraction(c.strip()) for c in s.split(",")]
            if len(row) > _k:
                raise ValueError(f"Too many values (expected {_k})")
            return row

        row = _ask(
            f"  Row {i} ({pic_basis[i]} · ...): ",
            _parse_row,
            f"Enter {k} comma-separated numbers."
        )
        if len(row) < k:
            row.extend([Fraction(0)] * (k - len(row)))
        intersect_matrix.append(row)

    def intersect(d1: list[Fraction], d2: list[Fraction]) -> Fraction:
        total = Fraction(0)
        for i in range(k):
            for j in range(k):
                total += d1[i] * d2[j] * intersect_matrix[i][j]
        return total

    fan = Fan(rays, cones, pic_basis, ray_classes, intersect)
    print(f"\n  ✓ Fan created. Smooth: {fan.is_smooth()}")
    if not fan.is_smooth():
        print("  ⚠ WARNING: Fan is not smooth! Stability checks may not be valid.")
    return fan


def build_custom_bundle(fan: Fan) -> tuple[KlyachkoBundle, str]:
    """Interactively build a bundle on a custom fan."""
    rank = _ask_int("\nBundle rank: ", positive=True)
    print(f"\nFor each ray, specify the filtration as jump indices and subspace dims.")
    print(f"  Format: index1:dim1, index2:dim2, ...")
    print(f"  Example for rank 2: '0:2, 1:1' means E^ρ(0)=C², E^ρ(1)=1-dim, E^ρ(2)=0")
    print(f"  Leave blank for trivial filtration (E^ρ(i) = V for all i).")
    print(f"  The subspace at each step uses the first d rows of the identity matrix.")

    filtrations = {}
    for ray_idx in range(fan.num_rays()):
        def _parse_filt(s, _rank=rank):
            if not s:
                return None  # trivial
            levels = {}
            parts = [p.strip() for p in s.split(",")]
            for part in parts:
                if ":" not in part:
                    raise ValueError(f"Expected 'index:dim', got '{part}'")
                idx_str, dim_str = part.split(":", 1)
                i = int(idx_str.strip())
                d = int(dim_str.strip())
                if d < 0:
                    raise ValueError(f"Dimension cannot be negative: {d}")
                if d > _rank:
                    raise ValueError(f"Dimension {d} exceeds rank {_rank}")
                levels[i] = d
            return levels

        parsed = _ask(
            f"  ρ{ray_idx} filtration: ",
            _parse_filt,
            "Format: index:dim, index:dim, ... (or leave blank for trivial)"
        )

        if parsed is None:
            filtrations[ray_idx] = KlyachkoFiltration(rank, {0: np.eye(rank)})
        else:
            levels = {}
            for i, d in parsed.items():
                if d == 0:
                    levels[i] = np.empty((0, rank), dtype=float)
                elif d >= rank:
                    levels[i] = np.eye(rank)
                else:
                    levels[i] = np.eye(rank)[:d]
            filtrations[ray_idx] = KlyachkoFiltration(rank, levels)

    bundle = KlyachkoBundle(fan, rank, filtrations)
    title = f"Custom rank-{rank} bundle ({fan.num_rays()} rays)"
    return bundle, title


def interactive_menu():
    """Simple interactive menu for choosing what to display."""
    print("\n╔══════════════════════════════════════════╗")
    print("║   Toric Bundle Stability Visualizer     ║")
    print("╚══════════════════════════════════════════╝\n")
    print("Choose a surface:")
    print("  1. P²  (projective plane)")
    print("  2. P¹×P¹  (product of projective lines)")
    print("  3. Custom fan  (enter your own rays)")
    print()

    choice = _ask_choice("Surface [1/2/3]: ", ["1", "2", "3"])

    if choice == "1":
        print("\nChoose a bundle on P²:")
        print("  1. Tangent bundle TP²")
        print("  2. Custom line bundle O(a)")
        bundle_choice = _ask_choice("Bundle [1/2]: ", ["1", "2"])

        if bundle_choice == "2":
            a = _ask_int("  Enter a for O(a): ")
            fan = fan_P2()
            filtrations = {
                0: KlyachkoFiltration(1, {a: np.array([[1.0]])}),
                1: KlyachkoFiltration(1, {0: np.array([[1.0]])}),
                2: KlyachkoFiltration(1, {0: np.array([[1.0]])}),
            }
            bundle = KlyachkoBundle(fan, 1, filtrations)
            title = f"Line bundle O({a}) on P²"
        else:
            bundle = bundle_tangent_P2()
            title = "Tangent bundle TP²"

        h = _ask_int("\nAmple H coefficient (positive int, e.g. 1): ", default=1, positive=True)
        H = [Fraction(h)]
        show_bundle(bundle, H, title=title)

    elif choice == "2":
        print("\nChoose a bundle on P¹×P¹:")
        print("  1. O(a1,b1) ⊕ O(a2,b2)")
        print("  2. Custom (enter jump indices)")
        bundle_choice = _ask_choice("Bundle [1/2]: ", ["1", "2"])

        if bundle_choice == "2":
            print("  (Advanced: enter jump indices manually)")
            print("  Not yet implemented, using default O(1,0)⊕O(0,0)")
            bundle = bundle_direct_sum_P1xP1(1, 0, 0, 0)
            title = "O(1,0) ⊕ O(0,0) on P¹×P¹"
        else:
            a1 = _ask_int("  a1: ")
            b1 = _ask_int("  b1: ")
            a2 = _ask_int("  a2: ")
            b2 = _ask_int("  b2: ")
            bundle = bundle_direct_sum_P1xP1(a1, b1, a2, b2)
            title = f"O({a1},{b1}) ⊕ O({a2},{b2}) on P¹×P¹"

        h1 = _ask_int("\nH₁ coefficient (positive int): ", default=1, positive=True)
        h2 = _ask_int("H₂ coefficient (positive int): ", default=1, positive=True)
        H = [Fraction(h1), Fraction(h2)]
        show_bundle(bundle, H, title=title)

    elif choice == "3":
        fan = build_custom_fan()
        bundle, title = build_custom_bundle(fan)

        k = len(fan.pic_basis)
        print(f"\nEnter ample divisor H as {k} coefficients in [{', '.join(fan.pic_basis)}]:")

        def _parse_H(s, _k=k):
            coeffs = [Fraction(c.strip()) for c in s.split(",")]
            if len(coeffs) < 1:
                raise ValueError("Need at least one coefficient")
            return coeffs

        H = _ask("H = ", _parse_H, f"Enter {k} comma-separated numbers.")
        if len(H) < k:
            H.extend([Fraction(0)] * (k - len(H)))
        elif len(H) > k:
            H = H[:k]

        show_bundle(bundle, H, title=title)


def main():
    args = parse_args()

    # History commands
    if args.history:
        list_history()
        return
    if args.replay is not None:
        replay_session(args.replay)
        return

    if args.example is None and args.bundle is None:
        interactive_menu()
        return

    # CLI mode
    if args.example == "tp2":
        if args.bundle and "O(" in args.bundle:
            # Parse O(a1,b1)+O(a2,b2) — not applicable for P²
            print("Direct sum syntax not supported for P². Using tangent bundle.")
        bundle = bundle_tangent_P2()
        title = "Tangent bundle TP²"
        H = [Fraction(args.H[0])] if args.H else [Fraction(1)]

    elif args.example == "p1xp1":
        if args.bundle and "O(" in args.bundle:
            # Parse "O(a1,b1)+O(a2,b2)"
            import re
            matches = re.findall(r"O\((-?\d+),(-?\d+)\)", args.bundle)
            if len(matches) == 2:
                a1, b1 = int(matches[0][0]), int(matches[0][1])
                a2, b2 = int(matches[1][0]), int(matches[1][1])
                bundle = bundle_direct_sum_P1xP1(a1, b1, a2, b2)
                title = f"O({a1},{b1}) ⊕ O({a2},{b2}) on P¹×P¹"
            else:
                print(f"Could not parse bundle: {args.bundle}")
                sys.exit(1)
        else:
            bundle = bundle_direct_sum_P1xP1(1, 0, 0, 0)
            title = "O(1,0) ⊕ O(0,0) on P¹×P¹"

        if args.H and len(args.H) >= 2:
            H = [Fraction(args.H[0]), Fraction(args.H[1])]
        else:
            H = [Fraction(1), Fraction(1)]
    else:
        interactive_menu()
        return

    show_bundle(bundle, H, title=title)


if __name__ == "__main__":
    main()
