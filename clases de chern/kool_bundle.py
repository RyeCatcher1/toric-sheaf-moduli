"""
kool_bundle.py — Toric vector bundles using Kool's increasing filtration convention.

Standalone module, cross-validates against existing toric_stability.py.
"""

from __future__ import annotations
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

from fractions import Fraction
import numpy as np

from toric_stability import (
    Fan, fan_P2, subspace_basis, subspace_dim, intersect_subspaces,
)


class KoolFiltration:
    """Increasing filtration E_ρ(λ) for a single ray ρ (Kool's convention).

    E_ρ(λ) = 0                      if λ < A
    E_ρ(λ) = p(1) (dim 1)           if A ≤ λ < A + Δ(1)
    E_ρ(λ) = p(2) (dim 2)           if A + Δ(1) ≤ λ < A + Δ(1) + Δ(2)
    ...
    E_ρ(λ) = C^r (full)             if λ ≥ A + Δ(1) + ... + Δ(r-1)
    """

    def __init__(self, rank: int, A: int, deltas: list[int],
                 subspaces: list[np.ndarray]):
        self.rank = rank
        self.A = A
        self.deltas = deltas
        self.subspaces = subspaces
        self._validate()

    def _validate(self):
        r = self.rank
        if r == 1:
            assert len(self.deltas) == 0
            assert len(self.subspaces) == 0
            return
        assert len(self.deltas) == r - 1, (
            f"Expected {r-1} deltas, got {len(self.deltas)}")
        assert all(d >= 1 for d in self.deltas), (
            f"All deltas must be >= 1, got {self.deltas}")
        assert len(self.subspaces) == r - 1, (
            f"Expected {r-1} subspaces, got {len(self.subspaces)}")
        for j, sub in enumerate(self.subspaces):
            expected_dim = j + 1
            actual_dim = subspace_dim(sub, r)
            assert actual_dim == expected_dim, (
                f"Subspace {j} should have dim {expected_dim}, got {actual_dim}")
        # Check inclusion chain
        for j in range(len(self.subspaces) - 1):
            # p(j) ⊆ p(j+1): every row of p(j) should lie in span of p(j+1)
            small = subspace_basis(self.subspaces[j], self.rank)
            big = subspace_basis(self.subspaces[j + 1], self.rank)
            inter = intersect_subspaces(small, big, self.rank)
            assert subspace_dim(inter, self.rank) == subspace_dim(small, self.rank), (
                f"Inclusion fails: p({j}) not in p({j+1})")

    @property
    def top_index(self) -> int:
        """Index where filtration becomes full: A + sum(deltas)."""
        return self.A + sum(self.deltas)

    def filtration_at(self, lam: int) -> np.ndarray:
        """Return basis matrix for E_ρ(λ)."""
        r = self.rank
        if lam < self.A:
            return np.empty((0, r), dtype=float)
        if r == 1:
            return np.eye(1) if lam >= self.A else np.empty((0, 1), dtype=float)
        # Find which step we're on
        cumulative = self.A
        for j in range(len(self.deltas)):
            cumulative += self.deltas[j]
            if lam < cumulative:
                return subspace_basis(self.subspaces[j], r)
        # Beyond all jumps: full space
        return np.eye(r)

    def jump_indices(self) -> list[int]:
        """Return λ values where the filtration increases dimension."""
        result = [self.A]
        cumulative = self.A
        for d in self.deltas:
            cumulative += d
            result.append(cumulative)
        return result


class KoolBundle:
    """Toric vector bundle using Kool's increasing filtrations."""

    def __init__(self, fan: Fan, rank: int,
                 filtrations: dict[int, KoolFiltration]):
        self.fan = fan
        self.rank = rank
        self.filtrations = filtrations
        # Validate
        for i in range(fan.num_rays()):
            assert i in filtrations, f"Missing filtration for ray {i}"
            assert filtrations[i].rank == rank

    def bifiltration_dim(self, cone_index: int, lam1: int, lam2: int) -> int:
        """Compute χ_σ(λ1, λ2) = dim(E_ρ1(λ1) ∩ E_ρ2(λ2))."""
        r = self.rank
        rho1, rho2 = self.fan.cones[cone_index]
        E1 = self.filtrations[rho1].filtration_at(lam1)
        E2 = self.filtrations[rho2].filtration_at(lam2)
        inter = intersect_subspaces(E1, E2, r)
        return subspace_dim(inter, r)

    def chern_character(self) -> tuple[list[Fraction], Fraction]:
        """Compute ch(E) via Kool's formula.

        Returns (ch1_coeffs, ch2) where:
          ch1_coeffs = coefficients of ch1 in pic_basis
          ch2 = degree-2 intersection number
        """
        fan = self.fan
        r = self.rank
        k = len(fan.pic_basis)

        # --- ch1 = -Σ_i (r·A_i + Σ_j (r-j)·Δ_i(j)) · D_i ---
        ch1 = [Fraction(0)] * k
        for ray_idx in range(fan.num_rays()):
            filt = self.filtrations[ray_idx]
            weight = r * filt.A
            for j in range(len(filt.deltas)):
                weight += (r - (j + 1)) * filt.deltas[j]
            for coeff, basis_idx in fan.ray_classes[ray_idx]:
                ch1[basis_idx] -= Fraction(weight) * coeff

        # --- ch2 ---
        # Term 1: (1/2)(Σ_i A_i · D_i)²
        A_div = [Fraction(0)] * k
        for ray_idx in range(fan.num_rays()):
            filt = self.filtrations[ray_idx]
            for coeff, basis_idx in fan.ray_classes[ray_idx]:
                A_div[basis_idx] += Fraction(filt.A) * coeff
        term1 = Fraction(1, 2) * fan.intersect(A_div, A_div)

        # Term 2: (1/2) Σ_{j=1}^{r-1} (Σ_i (A_i + Σ_{k=1}^j Δ_i(k)) · D_i)²
        term2 = Fraction(0)
        for j in range(1, r):
            div_j = [Fraction(0)] * k
            for ray_idx in range(fan.num_rays()):
                filt = self.filtrations[ray_idx]
                idx_j = filt.A + sum(filt.deltas[:j])
                for coeff, basis_idx in fan.ray_classes[ray_idx]:
                    div_j[basis_idx] += Fraction(idx_j) * coeff
            term2 += Fraction(1, 2) * fan.intersect(div_j, div_j)

        # Term 3: π-correction
        pi_total = Fraction(0)
        for cone_idx in range(fan.num_cones()):
            pi_total += self._pi_correction(cone_idx)

        ch2 = term1 + term2 - pi_total
        return ch1, ch2

    def chern_classes(self) -> tuple[list[Fraction], Fraction]:
        """Compute (c1, c2) from ch(E).

        c1 = -ch1 ... wait no.
        Actually: ch = r + ch1 + ch2 where ch1 = c1, ch2 = (1/2)c1² - c2
        So c1 = ch1, c2 = (1/2)c1² - ch2.
        """
        ch1, ch2 = self.chern_character()
        c1 = ch1
        c1_sq = self.fan.intersect(c1, c1)
        c2 = Fraction(1, 2) * c1_sq - ch2
        return c1, c2

    def _pi_correction(self, cone_idx: int) -> Fraction:
        """Compute Σ_j #π(j) for a cone."""
        r = self.rank
        rho1, rho2 = self.fan.cones[cone_idx]
        filt1 = self.filtrations[rho1]
        filt2 = self.filtrations[rho2]

        # Range of λ values to check
        lam1_range = range(filt1.A - 1, filt1.top_index + 1)
        lam2_range = range(filt2.A - 1, filt2.top_index + 1)

        # Build dimension matrix
        chi = {}
        for l1 in lam1_range:
            for l2 in lam2_range:
                chi[(l1, l2)] = self.bifiltration_dim(cone_idx, l1, l2)

        # Count blocked cells for each j
        total = 0
        for j in range(1, r + 1):
            for l1 in lam1_range:
                for l2 in lam2_range:
                    if chi.get((l1, l2), 0) >= j:
                        continue
                    row_ok = any(
                        chi.get((l1p, l2), 0) >= j
                        for l1p in lam1_range if l1p >= l1
                    )
                    if not row_ok:
                        continue
                    col_ok = any(
                        chi.get((l1, l2p), 0) >= j
                        for l2p in lam2_range if l2p >= l2
                    )
                    if col_ok:
                        total += 1

        return Fraction(total)


# --- Conversion ---

def klyachko_to_kool(kly_bundle) -> KoolBundle:
    """Convert KlyachkoBundle (decreasing) to KoolBundle (increasing).

    E_ρ(j) [Kool] = E^ρ(-j) [Klyachko]
    """
    from toric_stability import KlyachkoBundle, KlyachkoFiltration
    fan = kly_bundle.fan
    r = kly_bundle.rank
    kool_filts = {}

    for ray_idx in range(fan.num_rays()):
        kly_filt = kly_bundle.filtrations[ray_idx]
        keys = sorted(kly_filt.levels.keys())

        if not keys:
            # Trivial: always full
            kool_filts[ray_idx] = KoolFiltration(r, 0, [], [])
            continue

        # In Klyachko: E^ρ(i) = full for i ≤ min_key, 0 for i > max_key
        # In Kool (j=-i): E_ρ(j) = 0 for j < -max_key, full for j >= -min_key
        # A = -max_key (first j where filtration is nonzero)
        # top_index = -min_key (first j where filtration is full)

        min_key = keys[0]
        max_key = keys[-1]

        # Collect the intermediate subspaces (increasing dimension)
        # At Kool index j, E_ρ(j) = E^ρ(-j)
        # We need jumps where dimension increases
        # Going from j = -max_key upward to j = -min_key
        subspaces = []
        jump_positions = []  # j values where dim increases

        prev_dim = 0
        for j in range(-max_key, -min_key + 1):
            basis = kly_filt.filtration_at(-j)
            dim = subspace_dim(basis, r)
            if dim > prev_dim and dim < r:
                subspaces.append(subspace_basis(basis, r))
                jump_positions.append(j)
                prev_dim = dim
            elif dim == r:
                break
            elif dim > prev_dim and dim == r:
                break

        # A = first j where dim > 0
        A = -max_key

        # Compute deltas from jump positions
        if not subspaces:
            # Direct jump from 0 to full
            # For rank 1: no intermediate subspaces
            deltas = [] if r == 1 else [(-min_key) - (-max_key)]
            if r > 1 and len(deltas) != r - 1:
                # Need to handle the case properly
                # The filtration jumps from 0 to full in one step
                # This means all Δ's collapse
                deltas = [(-min_key) - (-max_key)]
                # But we need r-1 deltas... this is rank 1 or degenerate
                pass
            kool_filts[ray_idx] = KoolFiltration(r, A, deltas, subspaces)
        else:
            # Build deltas: gaps between consecutive jumps
            all_jumps = [A] + jump_positions[1:] if jump_positions[0] == A else jump_positions
            # Actually: A is where dim goes 0→1, then subsequent jumps
            # Δ(1) = (index of dim 2) - (index of dim 1) = jump_positions[1] - jump_positions[0]
            # ...
            # The top_index = -min_key
            positions = [A] + [jp for jp in jump_positions if jp > A]
            positions.append(-min_key)  # where it becomes full

            deltas = []
            for i in range(len(positions) - 1):
                deltas.append(positions[i + 1] - positions[i])

            # Trim to exactly r-1 deltas
            # If we have fewer subspaces than r-1, some jumps are multi-step
            if len(deltas) != r - 1:
                # Rebuild: we need exactly r-1 jumps
                # For rank 2: one subspace, one delta
                deltas = [(-min_key) - A]
                # subspaces should have r-1 entries
                if len(subspaces) < r - 1:
                    # Fill missing intermediate spaces (shouldn't happen for valid bundles)
                    pass

            kool_filts[ray_idx] = KoolFiltration(r, A, deltas, subspaces)

    return KoolBundle(fan, r, kool_filts)


def kool_to_klyachko(kool_bundle: KoolBundle):
    """Convert KoolBundle (increasing) to KlyachkoBundle (decreasing).

    E^ρ(i) [Klyachko] = E_ρ(-i) [Kool]
    """
    from toric_stability import KlyachkoBundle, KlyachkoFiltration
    fan = kool_bundle.fan
    r = kool_bundle.rank
    kly_filts = {}

    for ray_idx in range(fan.num_rays()):
        kool_filt = kool_bundle.filtrations[ray_idx]
        # Klyachko keys are -j for each Kool jump
        # Kool: 0 for j < A, subspaces[0] for j in [A, A+Δ(1)), ..., full for j >= top
        # Klyachko: E^ρ(i) = E_ρ(-i)
        #   E^ρ(-top+1) = ... might not be full yet
        #   E^ρ(-top) = E_ρ(top) = full... 
        # Actually: E^ρ(i) = full for i <= -top_index (since E_ρ(j)=full for j>=top)
        #           E^ρ(i) = 0 for i > -A (since E_ρ(j)=0 for j<A means E^ρ(-j)=0 for -j<A i.e. i>-A... wait
        # Let me be careful:
        # E^ρ(i) = E_ρ(-i). E_ρ(-i) = 0 if -i < A, i.e., i > -A
        # E_ρ(-i) = full if -i >= top, i.e., i <= -top
        # So: E^ρ(i) = 0 for i > -A, full for i <= -top_index

        if r == 1:
            # Line bundle: jump at -A in Klyachko
            levels = {-kool_filt.A: np.eye(1)}
            kly_filts[ray_idx] = KlyachkoFiltration(r, levels)
            continue

        levels = {}
        # min_key (where E^ρ is still full) = -top_index
        # max_key (last index before 0) = -A
        top = kool_filt.top_index  # = A + sum(deltas)

        # At i = -top_index: E^ρ(-top) = E_ρ(top) = full
        levels[-top] = np.eye(r)

        # Intermediate subspaces (in decreasing order of i)
        # Kool jump at j means E_ρ(j) = subspaces[k] (dim k+1)
        # In Klyachko at i = -j: E^ρ(-j) = subspaces[k]
        cumulative = kool_filt.A
        for j_idx in range(len(kool_filt.deltas) - 1, -1, -1):
            # Kool: E_ρ(λ) = subspaces[j_idx] for A+sum(deltas[:j_idx]) <= λ < A+sum(deltas[:j_idx+1])
            jump_start = kool_filt.A + sum(kool_filt.deltas[:j_idx])
            # In Klyachko, at i = -jump_start: E^ρ = subspaces[j_idx]
            kly_idx = -jump_start
            if kly_idx not in levels:
                levels[kly_idx] = kool_filt.subspaces[j_idx]

        kly_filts[ray_idx] = KlyachkoFiltration(r, levels)

    return KlyachkoBundle(fan, r, kly_filts)


def _format_vector_pretty(v: np.ndarray) -> str:
    """Format a vector with integer/rational coordinates when possible."""
    # Try to find a scalar multiple that makes all entries integers
    # Check if already integer
    rounded = np.round(v, 10)
    # Try scaling by 1/min_nonzero
    nonzero = np.abs(rounded[rounded != 0])
    if len(nonzero) == 0:
        return "(" + ",".join("0" for _ in v) + ")"
    
    min_val = np.min(nonzero)
    scaled = rounded / min_val
    # Check if all entries are close to integers
    if np.allclose(scaled, np.round(scaled), atol=1e-8):
        ints = np.round(scaled).astype(int)
        # Make first nonzero entry positive
        for i in range(len(ints)):
            if ints[i] != 0:
                if ints[i] < 0:
                    ints = -ints
                break
        return "(" + ",".join(str(x) for x in ints) + ")"
    
    # Fallback: show decimals
    return "(" + ",".join(f"{x:.3g}" for x in rounded) + ")"


def format_kool_notation(bundle) -> str:
    """Format a KoolBundle's filtrations in Kool notation for display."""
    lines = []
    for ray_idx in range(bundle.fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        delta_str = ", ".join(str(d) for d in filt.deltas)
        # Format subspaces
        sub_strs = []
        for s in filt.subspaces:
            if s.shape[0] == 1:
                sub_strs.append(_format_vector_pretty(s[0]))
            else:
                vecs = "; ".join(_format_vector_pretty(row) for row in s)
                sub_strs.append(f"[{vecs}]")
        p_str = ", ".join(sub_strs)
        lines.append(f"  ρ{ray_idx}: A={filt.A}, Δ=[{delta_str}], p=[{p_str}]")
    return "\n".join(lines)


def format_klyachko_notation(bundle) -> str:
    """Format a KlyachkoBundle's filtrations in Klyachko notation for display."""
    lines = []
    for ray_idx in range(bundle.fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        if filt.levels:
            keys = sorted(filt.levels.keys())
            parts = []
            for k in keys:
                dim = subspace_dim(filt.filtration_at(k), filt.rank)
                parts.append(f"{k}→dim {dim}")
            lines.append(f"  ρ{ray_idx}: {', '.join(parts)}")
        else:
            lines.append(f"  ρ{ray_idx}: trivial (always full)")
    return "\n".join(lines)


def parse_kool_filtrations(text: str, n_rays: int, rank: int,
                           palette: dict[str, np.ndarray]) -> dict[int, 'KoolFiltration']:
    """Parse Kool-notation filtrations from text.

    Format per line:
        A=-1, Δ=[1], p=[L0]
        A=-1, Δ=[1,2], p=[L1, L1;L2]
    
    Or simplified for rank 2:
        -1, [1], [L0]
    """
    import re as _re
    lines = [l.strip() for l in text.strip().split("\n")]
    while len(lines) < n_rays:
        lines.append("")

    filtrations = {}
    for ray_idx in range(n_rays):
        line = lines[ray_idx].strip()
        if not line:
            # Default: trivial (full at index 0)
            filtrations[ray_idx] = KoolFiltration(rank, 0, [], [])
            continue

        # Parse A
        a_match = _re.search(r'A\s*=\s*(-?\d+)', line)
        if a_match:
            A = int(a_match.group(1))
        else:
            # Try simplified: first number is A
            nums = _re.findall(r'-?\d+', line.split(',')[0])
            if nums:
                A = int(nums[0])
            else:
                raise ValueError(f"Ray {ray_idx}: can't parse A from '{line}'")

        # Parse deltas
        delta_match = _re.search(r'[Δ∆D]?\s*=?\s*\[([^\]]*)\]', line)
        if delta_match:
            delta_str = delta_match.group(1).strip()
            if delta_str:
                deltas = [int(d.strip()) for d in delta_str.split(',')]
            else:
                deltas = []
        else:
            deltas = []

        # Parse subspaces from p=[...]
        p_match = _re.search(r'p\s*=\s*\[([^\]]*)\]', line)
        if not p_match:
            # Try second bracket group
            brackets = _re.findall(r'\[([^\]]*)\]', line)
            if len(brackets) >= 2:
                p_str = brackets[1]
            else:
                p_str = ""
        else:
            p_str = p_match.group(1).strip()

        subspaces = []
        if p_str:
            # Split by comma (but not within parentheses)
            sub_parts = _re.split(r',\s*(?![^(]*\))', p_str)
            for sp in sub_parts:
                sp = sp.strip()
                if sp in palette:
                    subspaces.append(palette[sp])
                elif sp.startswith('(') or any(c.isdigit() or c == '-' for c in sp):
                    # Parse as vector coordinates
                    coords = _re.findall(r'-?[\d.]+', sp)
                    if coords:
                        vec = np.array([[float(c) for c in coords]])
                        subspaces.append(vec)
                else:
                    raise ValueError(
                        f"Ray {ray_idx}: unknown subspace '{sp}'. "
                        f"Available: {list(palette.keys())}")

        if rank == 1:
            filtrations[ray_idx] = KoolFiltration(rank, A, [], [])
        else:
            if len(deltas) != rank - 1:
                raise ValueError(
                    f"Ray {ray_idx}: expected {rank-1} deltas, got {len(deltas)}")
            if len(subspaces) != rank - 1:
                raise ValueError(
                    f"Ray {ray_idx}: expected {rank-1} subspaces, got {len(subspaces)}")
            filtrations[ray_idx] = KoolFiltration(rank, A, deltas, subspaces)

    return filtrations


# --- Test ---

def test_tangent_P2():
    """Test TP² directly in Kool notation."""
    fan = fan_P2()
    r = 2

    # TP² in Kool: A=-1, Δ(1)=1 for all rays
    filt0 = KoolFiltration(r, A=-1, deltas=[1],
                           subspaces=[np.array([[0.0, 1.0]])])
    filt1 = KoolFiltration(r, A=-1, deltas=[1],
                           subspaces=[np.array([[1.0, 0.0]])])
    filt2 = KoolFiltration(r, A=-1, deltas=[1],
                           subspaces=[np.array([[1.0, 1.0]])])

    tp2 = KoolBundle(fan, r, {0: filt0, 1: filt1, 2: filt2})

    ch1, ch2 = tp2.chern_character()
    c1, c2 = tp2.chern_classes()

    print("=== TP² in Kool notation ===")
    print(f"  ch1 = {ch1}")
    print(f"  ch2 = {ch2}")
    print(f"  c1  = {c1}")
    print(f"  c2  = {c2}")
    print(f"  Expected: c1 = [3] (3H), c2 = 3")
    print(f"  Match: c1={'✓' if c1 == [Fraction(3)] else '✗'}, "
          f"c2={'✓' if c2 == Fraction(3) else '✗'}")
    print()

    # Cross-validate against existing code
    from toric_stability import bundle_tangent_P2, compute_chern_class
    tp2_kly = bundle_tangent_P2()
    chern_kly = compute_chern_class(tp2_kly)
    print(f"  Klyachko c1 = {chern_kly.deg1}, c2 = {chern_kly.deg2}")
    print(f"  Kool     c1 = {c1}, c2 = {c2}")
    assert c1 == chern_kly.deg1
    assert c2 == chern_kly.deg2
    print(f"  Cross-validation: ✓")


def test_conversion_tp2():
    """Test Klyachko → Kool conversion for TP²."""
    from toric_stability import bundle_tangent_P2, compute_chern_class
    tp2_kly = bundle_tangent_P2()
    tp2_kool = klyachko_to_kool(tp2_kly)

    ch1, ch2 = tp2_kool.chern_character()
    c1, c2 = tp2_kool.chern_classes()

    print("=== TP² via conversion ===")
    print(f"  c1 = {c1}, c2 = {c2}")

    chern_kly = compute_chern_class(tp2_kly)
    assert c1 == chern_kly.deg1
    assert c2 == chern_kly.deg2
    print(f"  Cross-validation: ✓")


if __name__ == "__main__":
    test_tangent_P2()
    print()
    test_conversion_tp2()
