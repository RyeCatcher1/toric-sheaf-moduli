"""
toric_app.py — Interactive Tkinter GUI for toric bundle stability.

A single persistent window with input fields on the left, and a fan plot +
computed results on the right. Edit any field, hit "Compute", and only the
output refreshes.

Computation is cached at each stage (fan, bundle, chern, stability) so that
editing only H doesn't rebuild the fan or bundle.

Usage:
    python toric_app.py
"""

from __future__ import annotations
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import re
import tkinter as tk
from tkinter import ttk, messagebox
from fractions import Fraction
from typing import Any

import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

from toric_stability import (
    Fan,
    KlyachkoBundle,
    KlyachkoFiltration,
    compute_chern_class,
    compute_mu_total,
    is_stable,
    is_semistable,
    find_destabilizing_subspace,
    subspace_dim,
    bundle_to_dict,
    compute_divisor_cohomology,
    format_polytope_info,
    compute_polytope_vertices,
    polytope_lattice_points,
    is_ample_from_polytope,
)


# ---------------------------------------------------------------------------
# Computation cache — avoids redundant recomputation
# ---------------------------------------------------------------------------


class ComputeCache:
    """Caches intermediate computation results.

    Each stage depends on the previous. If an earlier stage's input changes,
    all downstream caches are invalidated. If only a later stage's input
    changes, earlier results are reused.

    Stages:
        1. fan_input -> Fan object
        2. bundle_input -> KlyachkoBundle object (depends on fan)
        3. chern (depends on bundle)
        4. stability_input (H) -> stability results (depends on bundle + H)
    """

    def __init__(self):
        self.clear_all()

    def clear_all(self):
        self._fan_key = None
        self._fan: Fan | None = None
        self._bundle_key = None
        self._bundle: KlyachkoBundle | None = None
        self._chern = None
        self._stability_key = None
        self._stability: dict | None = None

    def get_fan(self, key: str, builder):
        """Get or build fan. key = hash of fan input fields."""
        if self._fan_key == key:
            return self._fan
        self._fan = builder()
        self._fan_key = key
        # Invalidate downstream
        self._bundle_key = None
        self._bundle = None
        self._chern = None
        self._stability_key = None
        self._stability = None
        return self._fan

    def get_bundle(self, key: str, builder):
        """Get or build bundle. key = hash of bundle input fields."""
        if self._bundle_key == key:
            return self._bundle
        self._bundle = builder()
        self._bundle_key = key
        # Invalidate downstream
        self._chern = None
        self._stability_key = None
        self._stability = None
        return self._bundle

    def get_chern(self, bundle: KlyachkoBundle):
        """Get or compute Chern class."""
        if self._chern is not None and self._bundle is bundle:
            return self._chern
        self._chern = compute_chern_class(bundle)
        return self._chern

    def get_stability(self, key: str, bundle: KlyachkoBundle, H: list[Fraction]):
        """Get or compute stability results."""
        if self._stability_key == key and self._stability is not None:
            return self._stability
        result = {}
        result["mu_total"] = compute_mu_total(bundle, H)
        result["stable"] = is_stable(bundle, H)
        result["semistable"] = is_semistable(bundle, H)
        if not result["semistable"]:
            W = find_destabilizing_subspace(bundle, H)
            result["destabilizing"] = W
        else:
            result["destabilizing"] = None
        self._stability_key = key
        self._stability = result
        return result


# ---------------------------------------------------------------------------
# Parsing helpers
# ---------------------------------------------------------------------------


def parse_rays(text: str) -> list[tuple[int, int]]:
    """Parse rays from text like '(1,0), (0,1), (-1,-1)'."""
    matches = re.findall(r"\((-?\d+)\s*,\s*(-?\d+)\)", text)
    if not matches:
        raise ValueError("No rays found. Use format: (1,0), (0,1), (-1,-1)")
    rays = [(int(x), int(y)) for x, y in matches]
    if any(r == (0, 0) for r in rays):
        raise ValueError("Rays cannot be the zero vector")
    return rays


def parse_cones(text: str, n_rays: int) -> list[tuple[int, int]]:
    """Parse cones or 'complete' shortcut."""
    t = text.strip().lower()
    if t in ("complete", "c", ""):
        return [(i, (i + 1) % n_rays) for i in range(n_rays)]
    matches = re.findall(r"\((\d+)\s*,\s*(\d+)\)", text)
    if not matches:
        raise ValueError("Use format: (0,1), (1,2)  or 'complete'")
    cones = [(int(i), int(j)) for i, j in matches]
    for i, j in cones:
        if i >= n_rays or j >= n_rays:
            raise ValueError(f"Index ({i},{j}) out of range for {n_rays} rays")
    return cones


def parse_pic_basis(text: str) -> list[str]:
    """Parse Picard basis names like 'H' or 'H1, H2'."""
    names = [s.strip() for s in text.split(",") if s.strip()]
    if not names:
        raise ValueError("Need at least one basis name")
    return names


def parse_ray_classes(text: str, n_rays: int, k: int) -> dict:
    """Parse ray classes. One line per ray: 'coeff1, coeff2, ...'."""
    lines = [l.strip() for l in text.strip().split("\n") if l.strip()]
    if len(lines) != n_rays:
        raise ValueError(f"Need {n_rays} lines (one per ray), got {len(lines)}")
    ray_classes = {}
    for idx, line in enumerate(lines):
        coeffs = [Fraction(c.strip()) for c in line.split(",")]
        if len(coeffs) < k:
            coeffs.extend([Fraction(0)] * (k - len(coeffs)))
        ray_classes[idx] = [(coeffs[i], i) for i in range(k) if coeffs[i] != 0]
        if not ray_classes[idx]:
            ray_classes[idx] = [(Fraction(0), 0)]
    return ray_classes


def parse_intersect_matrix(text: str, k: int) -> list[list[Fraction]]:
    """Parse k×k intersection matrix. One row per line."""
    lines = [l.strip() for l in text.strip().split("\n") if l.strip()]
    if len(lines) != k:
        raise ValueError(f"Need {k} rows, got {len(lines)}")
    matrix = []
    for line in lines:
        row = [Fraction(c.strip()) for c in line.split(",")]
        if len(row) < k:
            row.extend([Fraction(0)] * (k - len(row)))
        matrix.append(row)
    return matrix


def parse_filtrations(text: str, n_rays: int, rank: int) -> dict[int, KlyachkoFiltration]:
    """Parse filtrations. One line per ray: 'idx:dim, idx:dim, ...' or blank.
    
    Now also accepts subspace names (from the palette) instead of plain integers
    for the dimension/subspace specification.
    """
    # This is the legacy version - see parse_filtrations_with_subspaces below
    lines = [l.strip() for l in text.strip().split("\n")]
    while len(lines) < n_rays:
        lines.append("")
    filtrations = {}
    for ray_idx in range(n_rays):
        line = lines[ray_idx].strip() if ray_idx < len(lines) else ""
        if not line:
            filtrations[ray_idx] = KlyachkoFiltration(rank, {0: np.eye(rank)})
            continue
        levels = {}
        parts = [p.strip() for p in line.split(",")]
        for part in parts:
            if ":" not in part:
                raise ValueError(f"Ray {ray_idx}: expected 'index:dim', got '{part}'")
            idx_str, dim_str = part.split(":", 1)
            i = int(idx_str.strip())
            d = int(dim_str.strip())
            if d < 0 or d > rank:
                raise ValueError(f"Ray {ray_idx}: dim {d} out of range [0, {rank}]")
            if d == 0:
                levels[i] = np.empty((0, rank), dtype=float)
            elif d >= rank:
                levels[i] = np.eye(rank)
            else:
                levels[i] = np.eye(rank)[:d]
        filtrations[ray_idx] = KlyachkoFiltration(rank, levels)
    return filtrations


def parse_subspaces(text: str, rank: int) -> dict[str, np.ndarray]:
    """Parse the subspace palette.
    
    Format: one definition per line.
        name = (v1, v2, ..., vn)                   # single generator
        name = (v1,v2,...,vn); (w1,w2,...,wn)       # multiple generators
    
    Each generator is a vector of length `rank`.
    Returns dict mapping name -> numpy row-basis matrix.
    """
    palette = {}
    if not text.strip():
        return palette
    
    for line in text.strip().split("\n"):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if "=" not in line:
            raise ValueError(f"Subspace definition must have '=': '{line}'")
        
        name_part, vec_part = line.split("=", 1)
        name = name_part.strip()
        if not name:
            raise ValueError(f"Empty subspace name in: '{line}'")
        
        # Parse vectors: each vector is (...), separated by semicolons
        vec_part = vec_part.strip()
        vec_strs = [v.strip() for v in vec_part.split(";")]
        
        rows = []
        for vs in vec_strs:
            # Extract numbers from parentheses or bare comma list
            vs = vs.strip().strip("()")
            components = [float(c.strip()) for c in vs.split(",")]
            if len(components) != rank:
                raise ValueError(
                    f"Subspace '{name}': vector has {len(components)} components, "
                    f"expected {rank} (= bundle rank)"
                )
            rows.append(components)
        
        palette[name] = np.array(rows, dtype=float)
    
    return palette


def parse_filtrations_with_subspaces(
    text: str, n_rays: int, rank: int, palette: dict[str, np.ndarray]
) -> dict[int, KlyachkoFiltration]:
    """Parse filtrations using the subspace palette.
    
    Format per line: idx:spec, idx:spec, ...
    Where spec is either:
        - An integer (dimension) → uses first d standard basis vectors
        - A subspace name from the palette → uses that subspace's basis
        - 'rank' or the rank number → full space
        - '0' → zero subspace
    
    Examples:
        0:2, 1:L0          ← full space at 0, named subspace L0 at 1
        0:2, 1:1           ← full space at 0, span{e1} at 1 (legacy)
        0:rank, 1:L2, 2:0  ← explicit full, then L2, then zero
    """
    lines = [l.strip() for l in text.strip().split("\n")]
    while len(lines) < n_rays:
        lines.append("")
    
    filtrations = {}
    for ray_idx in range(n_rays):
        line = lines[ray_idx].strip() if ray_idx < len(lines) else ""
        if not line:
            filtrations[ray_idx] = KlyachkoFiltration(rank, {0: np.eye(rank)})
            continue
        
        levels = {}
        parts = [p.strip() for p in line.split(",")]
        for part in parts:
            if ":" not in part:
                raise ValueError(f"Ray {ray_idx}: expected 'index:spec', got '{part}'")
            idx_str, spec = part.split(":", 1)
            i = int(idx_str.strip())
            spec = spec.strip()
            
            # Try as integer first (legacy format)
            try:
                d = int(spec)
                if d < 0 or d > rank:
                    raise ValueError(f"Ray {ray_idx}: dim {d} out of range [0, {rank}]")
                if d == 0:
                    levels[i] = np.empty((0, rank), dtype=float)
                elif d >= rank:
                    levels[i] = np.eye(rank)
                else:
                    levels[i] = np.eye(rank)[:d]
                continue
            except ValueError as e:
                if "out of range" in str(e):
                    raise
                pass  # Not an integer, try as subspace name
            
            # Try as subspace name
            if spec in palette:
                levels[i] = palette[spec].copy()
            elif spec == "rank":
                levels[i] = np.eye(rank)
            else:
                raise ValueError(
                    f"Ray {ray_idx}: unknown spec '{spec}' — "
                    f"not a number and not in subspace palette. "
                    f"Available: {list(palette.keys())}"
                )
        
        filtrations[ray_idx] = KlyachkoFiltration(rank, levels)
    
    return filtrations


def parse_H(text: str, k: int) -> list[Fraction]:
    """Parse ample divisor coefficients."""
    coeffs = [Fraction(c.strip()) for c in text.strip().split(",") if c.strip()]
    if len(coeffs) < k:
        coeffs.extend([Fraction(0)] * (k - len(coeffs)))
    return coeffs[:k]


# ---------------------------------------------------------------------------
# Output formatting
# ---------------------------------------------------------------------------


def format_results(fan: Fan, bundle: KlyachkoBundle, chern, stability: dict,
                   H: list[Fraction]) -> str:
    """Format computed results as a text block."""
    lines = []
    k = len(fan.pic_basis)

    lines.append("═══ FAN ═══")
    lines.append(f"  {fan.num_rays()} rays, {fan.num_cones()} cones, smooth={fan.is_smooth()}")
    lines.append("")

    # Intersection matrix
    lines.append("═══ INTERSECTION ═══")
    header = "       " + "  ".join(f"{fan.pic_basis[j]:>5}" for j in range(k))
    lines.append(header)
    for i in range(k):
        ei = [Fraction(0)] * k
        ei[i] = Fraction(1)
        row_vals = []
        for j in range(k):
            ej = [Fraction(0)] * k
            ej[j] = Fraction(1)
            row_vals.append(f"{fan.intersect(ei, ej):>5}")
        lines.append(f"  {fan.pic_basis[i]:>4} " + "  ".join(row_vals))
    lines.append("")

    # Bundle — show both conventions
    lines.append("═══ BUNDLE (Klyachko — decreasing) ═══")
    lines.append(f"  Rank: {bundle.rank}")
    for ray_idx in range(fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        if filt.levels:
            keys = sorted(filt.levels.keys())
            dims = [subspace_dim(filt.filtration_at(kk), bundle.rank) for kk in keys]
            s = ", ".join(f"{kk}→{d}" for kk, d in zip(keys, dims))
        else:
            s = "trivial"
        lines.append(f"    ρ{ray_idx}: {s}")
    lines.append("")

    # Kool notation
    try:
        from kool_bundle import klyachko_to_kool, format_kool_notation
        kool_bundle = klyachko_to_kool(bundle)
        lines.append("═══ BUNDLE (Kool — increasing) ═══")
        lines.append(format_kool_notation(kool_bundle))
        lines.append("")
    except Exception:
        pass  # Skip if conversion fails

    # Chern
    lines.append("═══ CHERN CLASSES ═══")
    c1_parts = [f"{chern.deg1[i]}·{fan.pic_basis[i]}" for i in range(k) if chern.deg1[i] != 0]
    lines.append(f"  c₁ = {' + '.join(c1_parts) or '0'}")
    lines.append(f"  c₂ = {chern.deg2}")
    lines.append("")

    # Stability
    lines.append("═══ STABILITY ═══")
    H_str = " + ".join(f"{H[i]}·{fan.pic_basis[i]}" for i in range(k) if H[i] != 0) or "0"
    lines.append(f"  H = {H_str}")
    lines.append(f"  μ(E) = {stability['mu_total']}")
    lines.append(f"  Stable:     {'YES ✓' if stability['stable'] else 'NO ✗'}")
    lines.append(f"  Semistable: {'YES ✓' if stability['semistable'] else 'NO ✗'}")
    if stability["destabilizing"] is not None:
        W = stability["destabilizing"]
        lines.append(f"  Destabilizing (dim {subspace_dim(W, bundle.rank)})")

    return "\n".join(lines)


def format_results_no_stability(fan: Fan, bundle: KlyachkoBundle, chern, note: str) -> str:
    """Format results when stability can't be computed (H blank or invalid)."""
    lines = []
    k = len(fan.pic_basis)

    lines.append("═══ FAN ═══")
    lines.append(f"  {fan.num_rays()} rays, {fan.num_cones()} cones, smooth={fan.is_smooth()}")
    lines.append("")

    # Intersection matrix
    lines.append("═══ INTERSECTION ═══")
    header = "       " + "  ".join(f"{fan.pic_basis[j]:>5}" for j in range(k))
    lines.append(header)
    for i in range(k):
        ei = [Fraction(0)] * k
        ei[i] = Fraction(1)
        row_vals = []
        for j in range(k):
            ej = [Fraction(0)] * k
            ej[j] = Fraction(1)
            row_vals.append(f"{fan.intersect(ei, ej):>5}")
        lines.append(f"  {fan.pic_basis[i]:>4} " + "  ".join(row_vals))
    lines.append("")

    # Bundle — both conventions
    lines.append("═══ BUNDLE (Klyachko — decreasing) ═══")
    lines.append(f"  Rank: {bundle.rank}")
    for ray_idx in range(fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        if filt.levels:
            keys = sorted(filt.levels.keys())
            dims = [subspace_dim(filt.filtration_at(kk), bundle.rank) for kk in keys]
            s = ", ".join(f"{kk}→{d}" for kk, d in zip(keys, dims))
        else:
            s = "trivial"
        lines.append(f"    ρ{ray_idx}: {s}")
    lines.append("")

    # Kool notation
    try:
        from kool_bundle import klyachko_to_kool, format_kool_notation
        kool_bundle = klyachko_to_kool(bundle)
        lines.append("═══ BUNDLE (Kool — increasing) ═══")
        lines.append(format_kool_notation(kool_bundle))
        lines.append("")
    except Exception:
        pass

    # Chern
    lines.append("═══ CHERN CLASSES ═══")
    c1_parts = [f"{chern.deg1[i]}·{fan.pic_basis[i]}" for i in range(k) if chern.deg1[i] != 0]
    lines.append(f"  c₁ = {' + '.join(c1_parts) or '0'}")
    lines.append(f"  c₂ = {chern.deg2}")
    lines.append("")

    # Stability note
    lines.append("═══ STABILITY ═══")
    lines.append(note)

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Fan drawing (on a matplotlib Figure)
# ---------------------------------------------------------------------------


def draw_fan_on_figure(fig: Figure, fan: Fan, title: str = ""):
    """Draw fan rays onto a matplotlib Figure."""
    fig.clear()
    ax = fig.add_subplot(111)
    ax.set_aspect("equal")
    ax.set_title(title or "Fan", fontsize=11, fontweight="bold")
    ax.axhline(0, color="gray", linewidth=0.3)
    ax.axvline(0, color="gray", linewidth=0.3)

    colors = matplotlib.colormaps["Set1"](np.linspace(0, 1, max(fan.num_rays(), 3)))

    # Cones
    for i, j in fan.cones:
        ri = np.array(fan.rays[i], dtype=float)
        rj = np.array(fan.rays[j], dtype=float)
        tri = matplotlib.patches.Polygon(
            [[0, 0], ri * 1.4, rj * 1.4], alpha=0.06, color="steelblue", lw=0
        )
        ax.add_patch(tri)

    # Rays
    for idx, (rx, ry) in enumerate(fan.rays):
        length = 1.3
        ax.annotate("", xy=(rx * length, ry * length), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color=colors[idx], lw=2))
        # Label
        lx = rx * (length + 0.2)
        ly = ry * (length + 0.2)
        parts = []
        for coeff, bi in fan.ray_classes.get(idx, []):
            parts.append(f"{coeff}" if coeff != Fraction(1) else fan.pic_basis[bi])
        cls_str = "+".join(parts) or "0"
        ax.text(lx, ly, f"ρ{idx}({rx},{ry})\nD{idx}={cls_str}",
                fontsize=7, ha="center", va="center", color=colors[idx], fontweight="bold")

    mc = max(max(abs(r[0]), abs(r[1])) for r in fan.rays) + 0.8
    ax.set_xlim(-mc, mc)
    ax.set_ylim(-mc, mc)
    ax.set_xticks(range(int(-mc), int(mc) + 1))
    ax.set_yticks(range(int(-mc), int(mc) + 1))
    ax.grid(True, alpha=0.2)


def draw_polytope_on_figure(fig: Figure, fan: Fan, a_coeffs: list[int]):
    """Draw the polytope P_D onto a matplotlib Figure with lattice points."""
    from math import atan2

    fig.clear()
    ax = fig.add_subplot(111)
    ax.set_aspect("equal")
    ax.set_title("Polytope P_D", fontsize=11, fontweight="bold")
    ax.axhline(0, color="gray", linewidth=0.3)
    ax.axvline(0, color="gray", linewidth=0.3)

    try:
        vertices = compute_polytope_vertices(fan, a_coeffs)
        points = polytope_lattice_points(fan, a_coeffs)
        is_ample, _ = is_ample_from_polytope(fan, a_coeffs)
    except Exception:
        ax.text(0.5, 0.5, "Error computing polytope", transform=ax.transAxes,
                ha="center", va="center", fontsize=12, color="red")
        return

    if not vertices:
        ax.text(0.5, 0.5, "No vertices", transform=ax.transAxes,
                ha="center", va="center", fontsize=12)
        return

    # Sort vertices CCW for drawing
    verts_float = [(float(v[0]), float(v[1])) for v in vertices]
    cx = sum(v[0] for v in verts_float) / len(verts_float)
    cy = sum(v[1] for v in verts_float) / len(verts_float)
    sorted_verts = sorted(verts_float, key=lambda v: atan2(v[1] - cy, v[0] - cx))

    # Remove duplicates
    unique = [sorted_verts[0]]
    for v in sorted_verts[1:]:
        if abs(v[0] - unique[-1][0]) > 1e-10 or abs(v[1] - unique[-1][1]) > 1e-10:
            unique.append(v)
    sorted_verts = unique

    # Draw polygon
    if len(sorted_verts) >= 3:
        poly = matplotlib.patches.Polygon(
            sorted_verts, closed=True,
            facecolor="#d4edda" if is_ample else "#f8d7da",
            edgecolor="#228844" if is_ample else "#aa2222",
            linewidth=2, alpha=0.5
        )
        ax.add_patch(poly)
    elif len(sorted_verts) == 2:
        ax.plot([sorted_verts[0][0], sorted_verts[1][0]],
                [sorted_verts[0][1], sorted_verts[1][1]],
                'b-', lw=2)
    elif len(sorted_verts) == 1:
        ax.plot(sorted_verts[0][0], sorted_verts[0][1], 'bo', markersize=8)

    # Draw vertices
    for idx, (vx, vy) in enumerate(sorted_verts):
        ax.plot(vx, vy, 'ko', markersize=6)
        ax.annotate(f"({vx:.0f},{vy:.0f})", (vx, vy),
                    textcoords="offset points", xytext=(5, 5),
                    fontsize=7, fontweight="bold")

    # Draw lattice points
    for (px, py) in points:
        ax.plot(px, py, 's', color="#4444aa", markersize=4, alpha=0.7)

    # Draw origin
    ax.plot(0, 0, 'r+', markersize=10, markeredgewidth=2)

    # Set limits with padding
    all_x = [float(v[0]) for v in vertices] + [p[0] for p in points]
    all_y = [float(v[1]) for v in vertices] + [p[1] for p in points]
    if all_x and all_y:
        margin = 1.0
        xlo, xhi = min(all_x) - margin, max(all_x) + margin
        ylo, yhi = min(all_y) - margin, max(all_y) + margin
        ax.set_xlim(xlo, xhi)
        ax.set_ylim(ylo, yhi)
        ax.set_xticks(range(int(xlo), int(xhi) + 1))
        ax.set_yticks(range(int(ylo), int(yhi) + 1))

    ax.grid(True, alpha=0.3)
    status = "AMPLE ✓" if is_ample else "NOT AMPLE ✗"
    ax.set_xlabel(f"{len(points)} lattice points | {status}", fontsize=9)


# ---------------------------------------------------------------------------
# Main Tkinter application
# ---------------------------------------------------------------------------


# Default values (TP² tangent bundle)
DEFAULTS = {
    "fan_dim": "2",
    "rays": "(1,0), (0,1), (-1,-1)",
    "cones": "complete",
    "pic_basis": "H",
    "ray_classes": "1\n1\n1",
    "intersect": "1",
    "rank": "2",
    "subspaces": "L0 = (0,1)\nL1 = (1,0)\nL2 = (1,1)",
    "filtrations": "0:2, 1:L0\n0:2, 1:L1\n0:2, 1:L2",
    "H": "1",
}

# Presets for known varieties
PRESETS = {
    "Custom": DEFAULTS,
    "P² (tangent bundle)": {
        "fan_dim": "2",
        "rays": "(1,0), (0,1), (-1,-1)",
        "cones": "complete",
        "pic_basis": "H",
        "ray_classes": "1\n1\n1",
        "intersect": "1",
        "rank": "2",
        "subspaces": "L0 = (0,1)\nL1 = (1,0)\nL2 = (1,1)",
        "filtrations": "0:2, 1:L0\n0:2, 1:L1\n0:2, 1:L2",
        "H": "1",
    },
    "P² (line bundle O(d))": {
        "fan_dim": "2",
        "rays": "(1,0), (0,1), (-1,-1)",
        "cones": "complete",
        "pic_basis": "H",
        "ray_classes": "1\n1\n1",
        "intersect": "1",
        "rank": "1",
        "subspaces": "",
        "filtrations": "1:1\n0:1\n0:1",
        "H": "1",
    },
    "P¹×P¹ (direct sum)": {
        "fan_dim": "2",
        "rays": "(1,0), (0,1), (-1,0), (0,-1)",
        "cones": "complete",
        "pic_basis": "H1, H2",
        "ray_classes": "1, 0\n0, 1\n1, 0\n0, 1",
        "intersect": "0, 1\n1, 0",
        "rank": "2",
        "subspaces": "e1 = (1,0)\ne2 = (0,1)",
        "filtrations": "0:2, 1:e1\n0:2, 1:e2\n0:2\n0:2",
        "H": "1, 1",
    },
    "F₁ (Hirzebruch)": {
        "fan_dim": "2",
        "rays": "(-1,1), (0,1), (1,0), (0,-1)",
        "cones": "complete",
        "pic_basis": "F, C0",
        "ray_classes": "1, 0\n0, 1\n1, 0\n1, 1",
        "intersect": "0, 1\n1, -1",
        "rank": "1",
        "subspaces": "",
        "filtrations": "0:1\n0:1\n0:1\n0:1",
        "H": "2, 1",
    },
}


class ToricApp:
    """Main application window."""

    def __init__(self):
        self.cache = ComputeCache()
        self.root = tk.Tk()
        self.root.title("Toric Bundle Stability")
        self.root.geometry("1100x700")
        self._build_ui()

    def _build_ui(self):
        # Main horizontal paned window
        pane = ttk.PanedWindow(self.root, orient=tk.HORIZONTAL)
        pane.pack(fill=tk.BOTH, expand=True)

        # --- Left: input panel (scrollable) ---
        left_container = ttk.Frame(pane, padding=0)
        pane.add(left_container, weight=1)

        # Canvas + scrollbar for the left panel
        left_canvas = tk.Canvas(left_container, highlightthickness=0)
        left_scrollbar = ttk.Scrollbar(left_container, orient="vertical",
                                       command=left_canvas.yview)
        left_canvas.configure(yscrollcommand=left_scrollbar.set)

        left_scrollbar.pack(side=tk.RIGHT, fill=tk.Y)
        left_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        left = ttk.Frame(left_canvas, padding=5)
        left_window = left_canvas.create_window((0, 0), window=left, anchor="nw")

        def _on_left_configure(event):
            left_canvas.configure(scrollregion=left_canvas.bbox("all"))

        def _on_canvas_configure(event):
            left_canvas.itemconfig(left_window, width=event.width)

        left.bind("<Configure>", _on_left_configure)
        left_canvas.bind("<Configure>", _on_canvas_configure)

        # Mouse wheel scrolling
        def _on_mousewheel(event):
            left_canvas.yview_scroll(int(-1 * (event.delta / 120)), "units")

        left_canvas.bind_all("<MouseWheel>", _on_mousewheel)

        row = 0

        def add_label(text, r):
            ttk.Label(left, text=text, font=("", 9, "bold")).grid(
                row=r, column=0, sticky="nw", padx=2, pady=(6, 0))

        def add_entry(default, r, height=1):
            if height == 1:
                var = tk.StringVar(value=default)
                entry = ttk.Entry(left, textvariable=var, width=35)
                entry.grid(row=r, column=1, sticky="ew", padx=2, pady=2)
                return var
            else:
                text_w = tk.Text(left, width=35, height=height, font=("Consolas", 9))
                text_w.grid(row=r, column=1, sticky="ew", padx=2, pady=2)
                text_w.insert("1.0", default)
                return text_w

        # Preset selector
        add_label("Preset:", row)
        self.preset_var = tk.StringVar(value="P² (tangent bundle)")
        preset_menu = ttk.Combobox(left, textvariable=self.preset_var,
                                   values=list(PRESETS.keys()), state="readonly", width=30)
        preset_menu.grid(row=row, column=1, sticky="ew", padx=2, pady=2)
        preset_menu.bind("<<ComboboxSelected>>", self._on_preset_change)
        row += 1

        # Fan dimension
        add_label("Fan dim:", row)
        self.fan_dim_var = add_entry(DEFAULTS["fan_dim"], row)
        row += 1

        add_label("Rays:", row)
        self.rays_var = add_entry(DEFAULTS["rays"], row)
        row += 1

        add_label("Cones:", row)
        self.cones_var = add_entry(DEFAULTS["cones"], row)
        row += 1

        add_label("Pic basis:", row)
        self.pic_var = add_entry(DEFAULTS["pic_basis"], row)
        row += 1

        add_label("Ray classes:", row)
        self.ray_classes_w = add_entry(DEFAULTS["ray_classes"], row, height=4)
        row += 1

        add_label("Intersect matrix:", row)
        self.intersect_w = add_entry(DEFAULTS["intersect"], row, height=3)
        row += 1

        add_label("Rank:", row)
        self.rank_var = add_entry(DEFAULTS["rank"], row)
        row += 1

        # Subspace palette
        add_label("Subspaces:", row)
        self.subspaces_w = add_entry(DEFAULTS["subspaces"], row, height=4)
        row += 1

        # Convention selector
        add_label("Convention:", row)
        self.convention_var = tk.StringVar(value="Klyachko (decreasing)")
        conv_menu = ttk.Combobox(left, textvariable=self.convention_var,
                                 values=["Klyachko (decreasing)", "Kool (increasing)"],
                                 state="readonly", width=30)
        conv_menu.grid(row=row, column=1, sticky="ew", padx=2, pady=2)
        row += 1

        add_label("Filtrations:", row)
        self.filt_w = add_entry(DEFAULTS["filtrations"], row, height=5)
        row += 1

        add_label("H:", row)
        self.H_var = add_entry(DEFAULTS["H"], row)
        row += 1

        # Compute button
        btn = ttk.Button(left, text="⟹ Compute", command=self._on_compute)
        btn.grid(row=row, column=0, columnspan=2, pady=10)
        row += 1

        # Error display
        self.error_var = tk.StringVar(value="")
        err_label = ttk.Label(left, textvariable=self.error_var, foreground="red",
                              wraplength=300, font=("", 8))
        err_label.grid(row=row, column=0, columnspan=2, sticky="w")
        row += 1

        # --- Calculator section ---
        ttk.Separator(left, orient="horizontal").grid(
            row=row, column=0, columnspan=2, sticky="ew", pady=(10, 5))
        row += 1

        ttk.Label(left, text="─── Calculator ───", font=("", 9, "bold")).grid(
            row=row, column=0, columnspan=2, pady=(0, 5))
        row += 1

        # Mode selector
        add_label("Mode:", row)
        self.calc_mode_var = tk.StringVar(value="Cohomology H^i(X, O(D))")
        modes = ["Cohomology H^i(X, O(D))", "Polytope P_D"]
        mode_menu = ttk.Combobox(left, textvariable=self.calc_mode_var,
                                 values=modes, state="readonly", width=30)
        mode_menu.grid(row=row, column=1, sticky="ew", padx=2, pady=2)
        row += 1

        # Divisor input
        add_label("D (per ray):", row)
        self.divisor_var = add_entry("2, 0, 0", row)
        row += 1

        # Calculate button
        calc_btn = ttk.Button(left, text="⟹ Calculate", command=self._on_calculate)
        calc_btn.grid(row=row, column=0, columnspan=2, pady=5)
        row += 1

        # Calculator result
        self.calc_result_var = tk.StringVar(value="")
        calc_result_label = ttk.Label(left, textvariable=self.calc_result_var,
                                      wraplength=350, font=("Consolas", 9))
        calc_result_label.grid(row=row, column=0, columnspan=2, sticky="w", padx=5)
        row += 1

        # --- Help / Instructions ---
        ttk.Separator(left, orient="horizontal").grid(
            row=row, column=0, columnspan=2, sticky="ew", pady=(15, 5))
        row += 1

        help_text = (
            "─── How to input data ───\n\n"
            "RAYS: Integer vectors in Z², comma-separated.\n"
            "  Example: (1,0), (0,1), (-1,-1)\n"
            "  List them in counterclockwise order around the origin.\n\n"
            "CONES: Pairs of ray indices, or type 'complete'.\n"
            "  'complete' → consecutive pairs (0,1),(1,2),...,(n-1,0)\n"
            "  Only works if rays are in counterclockwise order.\n\n"
            "PIC BASIS: Comma-separated names for Picard generators.\n"
            "  Example: H   or   H1, H2\n\n"
            "RAY CLASSES: One line per ray.\n"
            "  Each line = coefficients of D_ρ in the Picard basis.\n"
            "  Example (P²): each D_ρ = 1·H, so each line is: 1\n"
            "  Example (P¹×P¹): D₀=H1 → '1, 0', D₂=H2 → '0, 1'\n\n"
            "INTERSECT MATRIX: The k×k intersection pairing.\n"
            "  One row per line, comma-separated.\n"
            "  P²: just '1' (since H²=1)\n"
            "  P¹×P¹: '0, 1' then '1, 0' (H1²=H2²=0, H1·H2=1)\n\n"
            "RANK: Positive integer (fibre dimension of bundle).\n\n"
            "FILTRATIONS: One line per ray.\n"
            "  Format: index:dim, index:dim, ...\n"
            "  Each 'index:dim' means E^ρ(index) has dimension dim.\n"
            "  Convention:\n"
            "    • E^ρ(i) = full space (C^rank) for i ≤ first index\n"
            "    • E^ρ(i) = 0 for i > last index\n"
            "    • Between indices, E^ρ stays at the specified dim\n"
            "  The subspace at each step uses the first d standard\n"
            "  basis vectors (e₁,...,e_d). For custom subspaces,\n"
            "  use the Python API.\n\n"
            "  Example (TP², rank 2):\n"
            "    ρ0: '0:2, 1:1' → E(0)=C², E(1)=span{e₁}, E(2)=0\n"
            "    This means: full space at index 0, drops to 1-dim\n"
            "    at index 1, then zero at index 2.\n\n"
            "  Example (line bundle O(a), rank 1):\n"
            "    ρ0: 'a:1' → E(a)=C, E(a+1)=0\n"
            "    (the single line jumps at index a)\n\n"
            "  Leave blank for trivial filtration (E^ρ always = V).\n\n"
            "H: Ample divisor coefficients in Picard basis.\n"
            "  Must satisfy H·D_ρ > 0 for every ray.\n"
            "  Example: 1   or   1, 1\n\n"
            "CALCULATOR — D (per ray):\n"
            "  One integer per ray, comma-separated.\n"
            "  Represents divisor D = Σ aᵢ·Dᵢ by its ray coefficients.\n"
            "  Example (O(2) on P²): 2, 0, 0"
        )
        help_label = ttk.Label(left, text=help_text, font=("Consolas", 8),
                               wraplength=380, justify="left", foreground="#444")
        help_label.grid(row=row, column=0, columnspan=2, sticky="nw", padx=5, pady=5)

        left.columnconfigure(1, weight=1)

        # --- Right: output panel (tabbed) ---
        right = ttk.Frame(pane, padding=5)
        pane.add(right, weight=2)

        # Tabbed notebook: Fan view | Polytope view
        self.notebook = ttk.Notebook(right)
        self.notebook.pack(fill=tk.BOTH, expand=True)

        # --- Tab 1: Fan ---
        fan_tab = ttk.Frame(self.notebook)
        self.notebook.add(fan_tab, text="Fan")

        self.fig = Figure(figsize=(5, 3.5), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=fan_tab)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

        # --- Tab 2: Polytope ---
        poly_tab = ttk.Frame(self.notebook)
        self.notebook.add(poly_tab, text="Polytope P_D")

        self.poly_fig = Figure(figsize=(5, 3.5), dpi=100)
        self.poly_canvas = FigureCanvasTkAgg(self.poly_fig, master=poly_tab)
        self.poly_canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

        # Text results (below tabs)
        self.result_text = tk.Text(right, height=15, font=("Consolas", 9),
                                   state="disabled", wrap="word")
        self.result_text.pack(fill=tk.BOTH, expand=True, pady=(5, 0))

    def _get_text(self, widget) -> str:
        """Get text from either StringVar or Text widget."""
        if isinstance(widget, tk.StringVar):
            return widget.get()
        else:
            return widget.get("1.0", "end").strip()

    def _set_text(self, widget, value: str):
        """Set text on either StringVar or Text widget."""
        if isinstance(widget, tk.StringVar):
            widget.set(value)
        else:
            widget.delete("1.0", "end")
            widget.insert("1.0", value)

    def _on_preset_change(self, event=None):
        """Load a preset into all input fields."""
        name = self.preset_var.get()
        if name not in PRESETS:
            return
        preset = PRESETS[name]
        self._set_text(self.fan_dim_var, preset.get("fan_dim", "2"))
        self._set_text(self.rays_var, preset["rays"])
        self._set_text(self.cones_var, preset["cones"])
        self._set_text(self.pic_var, preset["pic_basis"])
        self._set_text(self.ray_classes_w, preset["ray_classes"])
        self._set_text(self.intersect_w, preset["intersect"])
        self._set_text(self.rank_var, preset["rank"])
        self._set_text(self.subspaces_w, preset.get("subspaces", ""))
        self._set_text(self.filt_w, preset["filtrations"])
        self._set_text(self.H_var, preset["H"])

    def _on_compute(self):
        """Parse inputs, compute, and display results."""
        self.error_var.set("")
        self._last_fan = None  # Track for calculator reuse

        try:
            # Stage 1: Fan
            rays_text = self._get_text(self.rays_var)
            cones_text = self._get_text(self.cones_var)
            pic_text = self._get_text(self.pic_var)
            rc_text = self._get_text(self.ray_classes_w)
            int_text = self._get_text(self.intersect_w)
            fan_key = f"{rays_text}|{cones_text}|{pic_text}|{rc_text}|{int_text}"

            def build_fan():
                rays = parse_rays(rays_text)
                cones = parse_cones(cones_text, len(rays))
                pic_basis = parse_pic_basis(pic_text)
                k = len(pic_basis)
                ray_classes = parse_ray_classes(rc_text, len(rays), k)
                matrix = parse_intersect_matrix(int_text, k)

                def intersect(d1, d2, _m=matrix, _k=k):
                    total = Fraction(0)
                    for i in range(_k):
                        for j in range(_k):
                            total += d1[i] * d2[j] * _m[i][j]
                    return total

                return Fan(rays, cones, pic_basis, ray_classes, intersect)

            fan = self.cache.get_fan(fan_key, build_fan)
            self._last_fan = fan

            # Stage 2: Bundle
            rank_text = self._get_text(self.rank_var)
            filt_text = self._get_text(self.filt_w)
            subspaces_text = self._get_text(self.subspaces_w)
            convention = self.convention_var.get()
            bundle_key = f"{fan_key}|{rank_text}|{subspaces_text}|{filt_text}|{convention}"

            def build_bundle():
                rank = int(rank_text.strip())
                if rank <= 0:
                    raise ValueError("Rank must be positive")
                palette = parse_subspaces(subspaces_text, rank)
                
                convention = self.convention_var.get()
                if convention == "Kool (increasing)":
                    from kool_bundle import parse_kool_filtrations, kool_to_klyachko, KoolBundle as KB
                    kool_filts = parse_kool_filtrations(
                        filt_text, fan.num_rays(), rank, palette
                    )
                    kool_bundle = KB(fan, rank, kool_filts)
                    # Convert to Klyachko for stability computation
                    return kool_to_klyachko(kool_bundle)
                else:
                    filtrations = parse_filtrations_with_subspaces(
                        filt_text, fan.num_rays(), rank, palette
                    )
                    return KlyachkoBundle(fan, rank, filtrations)

            bundle = self.cache.get_bundle(bundle_key, build_bundle)

            # Stage 3: Chern
            chern = self.cache.get_chern(bundle)

            # Stage 4: Stability (optional — skip gracefully if H is blank)
            h_text = self._get_text(self.H_var).strip()
            stability = None
            H = None
            stability_note = ""
            if h_text:
                try:
                    H = parse_H(h_text, len(fan.pic_basis))
                    stability_key = f"{bundle_key}|{h_text}"
                    stability = self.cache.get_stability(stability_key, bundle, H)
                except ValueError as e:
                    stability_note = f"  (Stability skipped: {e})"
                    self.error_var.set(f"⚠ {e}")
            else:
                stability_note = "  (H is blank — stability not computed)"
                self.error_var.set("⚠ H is blank — stability not computed")

            # Draw fan
            draw_fan_on_figure(self.fig, fan)
            self.canvas.draw()

            # Show results
            if stability is not None:
                results = format_results(fan, bundle, chern, stability, H)
            else:
                # Show fan + bundle + chern without stability
                results = format_results_no_stability(fan, bundle, chern, stability_note)

            self.result_text.config(state="normal")
            self.result_text.delete("1.0", "end")
            self.result_text.insert("1.0", results)
            self.result_text.config(state="disabled")

        except Exception as e:
            self.error_var.set(f"✗ {type(e).__name__}: {e}")

    def _on_calculate(self):
        """Run the selected calculator mode using the current fan data."""
        self.calc_result_var.set("")

        mode = self.calc_mode_var.get()

        # Get the fan (must have been built via Compute)
        fan = getattr(self, "_last_fan", None)
        if fan is None:
            self.calc_result_var.set("✗ Hit 'Compute' first to build the fan.")
            return

        # Parse divisor coefficients (shared by both modes)
        try:
            d_text = self._get_text(self.divisor_var)
            a_coeffs = [int(c.strip()) for c in d_text.split(",") if c.strip()]
            if len(a_coeffs) != fan.num_rays():
                self.calc_result_var.set(
                    f"✗ Need {fan.num_rays()} coefficients (one per ray), got {len(a_coeffs)}"
                )
                return
        except Exception as e:
            self.calc_result_var.set(f"✗ {type(e).__name__}: {e}")
            return

        if mode == "Cohomology H^i(X, O(D))":
            try:
                h0, h1, h2 = compute_divisor_cohomology(fan, a_coeffs)

                # Format divisor in Picard basis
                k = len(fan.pic_basis)
                D_class = [Fraction(0)] * k
                for rho in range(fan.num_rays()):
                    for coeff, basis_idx in fan.ray_classes[rho]:
                        D_class[basis_idx] += Fraction(a_coeffs[rho]) * coeff
                D_str = " + ".join(
                    f"{D_class[i]}·{fan.pic_basis[i]}" for i in range(k) if D_class[i] != 0
                ) or "0"

                chi = h0 - h1 + h2

                # Also check ampleness
                is_ample, _ = is_ample_from_polytope(fan, a_coeffs)

                result = (
                    f"D = {D_str}  (ray coeffs: {a_coeffs})\n"
                    f"h⁰(X, O(D)) = {h0}\n"
                    f"h¹(X, O(D)) = {h1}\n"
                    f"h²(X, O(D)) = {h2}\n"
                    f"χ(O(D)) = {chi}\n"
                    f"Ample: {'YES' if is_ample else 'NO'}"
                )
                self.calc_result_var.set(result)

                # Draw polytope on the polytope tab
                draw_polytope_on_figure(self.poly_fig, fan, a_coeffs)
                self.poly_canvas.draw()

            except Exception as e:
                self.calc_result_var.set(f"✗ {type(e).__name__}: {e}")

        elif mode == "Polytope P_D":
            try:
                result = format_polytope_info(fan, a_coeffs)
                self.calc_result_var.set(result)

                # Draw polytope on the polytope tab
                draw_polytope_on_figure(self.poly_fig, fan, a_coeffs)
                self.poly_canvas.draw()

                # Switch to polytope tab
                self.notebook.select(1)

            except Exception as e:
                self.calc_result_var.set(f"✗ {type(e).__name__}: {e}")

        else:
            self.calc_result_var.set(f"✗ Unknown mode: {mode}")

    def run(self):
        self.root.mainloop()


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    app = ToricApp()
    app.run()
