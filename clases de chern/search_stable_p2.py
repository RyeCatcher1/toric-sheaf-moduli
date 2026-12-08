"""
search_stable_p2.py — Búsqueda de fibrados vectoriales tóricos estables de
rango 2 sobre P² con clases de Chern fijas.

Usa fast_chern para calcular c1, c2 rápidamente, y luego is_stable para
verificar estabilidad solo en los candidatos que pasan el filtro de Chern.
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
import time
from fractions import Fraction

import numpy as np

from toric_stability import (
    fan_P2,
    KlyachkoFiltration,
)


# Rectas representantes (hasta isomorfismo por PGL2)
LINES = {
    0: np.array([[1.0, 0.0]]),
    1: np.array([[0.0, 1.0]]),
    2: np.array([[1.0, 1.0]]),
}


def fast_chern_p2(ray_specs):
    """Calcula c1, c2 para rango 2 en P² usando aritmética pura (sin numpy/SVD).
    
    En P² todos D_ρ = H, así que c1 y c2 son enteros (coeficientes de H y H²).
    """
    fan = fan_P2()

    def filt_dim_at(spec, i):
        if spec[0] == 'D':
            return 2 if i <= spec[1] else 0
        else:
            _, low, high, _ = spec
            if i <= low:
                return 2
            elif i <= high:
                return 1
            else:
                return 0

    def same_line(spec_a, spec_b):
        if spec_a[0] != 'S' or spec_b[0] != 'S':
            return False
        return spec_a[3] == spec_b[3]

    def intersect_dim(spec_a, i, spec_b, j):
        dA = filt_dim_at(spec_a, i)
        dB = filt_dim_at(spec_b, j)
        if dA == 0 or dB == 0:
            return 0
        if dA == 2 and dB == 2:
            return 2
        if dA == 2:
            return dB
        if dB == 2:
            return dA
        # Both 1-dim
        return 1 if same_line(spec_a, spec_b) else 0

    # Chow ring: (1, c1·H, c2·H²) with H²=1
    # Multiply: (1,a1,b1)·(1,a2,b2) = (1, a1+a2, b1+b2+a1·a2)
    # Power: (1+c·H)^m = (1, m·c, m(m-1)/2 · c²)
    total_a = 0
    total_b = 0

    # Cone contributions
    for rho1, rho2 in fan.cones:
        spec1 = ray_specs[rho1]
        spec2 = ray_specs[rho2]

        if spec1[0] == 'D':
            i_range = range(spec1[1], spec1[1] + 2)
        else:
            i_range = range(spec1[1], spec1[2] + 2)
        if spec2[0] == 'D':
            j_range = range(spec2[1], spec2[1] + 2)
        else:
            j_range = range(spec2[1], spec2[2] + 2)

        for i in i_range:
            for j in j_range:
                m = (intersect_dim(spec1, i, spec2, j)
                     - intersect_dim(spec1, i+1, spec2, j)
                     - intersect_dim(spec1, i, spec2, j+1)
                     + intersect_dim(spec1, i+1, spec2, j+1))
                if m == 0:
                    continue
                c = i + j
                total_a += m * c
                total_b += m * (m - 1) * c * c // 2

    # Ray corrections
    for rho in range(3):
        spec = ray_specs[rho]
        if spec[0] == 'D':
            n = spec[1]
            c = n
            total_a += (-2) * c
            total_b += (-2) * (-3) * c * c // 2
        else:
            _, low, high, _ = spec
            for k in [low, high]:
                c = k
                total_a += (-1) * c
                total_b += (-1) * (-2) * c * c // 2

    return total_a, total_b


def build_filtration(spec):
    """Construye KlyachkoFiltration de un spec ('D',n) o ('S',i,ip,lab)."""
    if spec[0] == 'D':
        return KlyachkoFiltration(2, {spec[1]: np.eye(2)})
    else:
        _, i, ip, lab = spec
        L = LINES[lab]
        if i + 1 == ip:
            levels = {i: np.eye(2), ip: L}
        else:
            levels = {i: np.eye(2), i + 1: L, ip: L}
        return KlyachkoFiltration(2, levels)


def fast_stability_p2(ray_specs) -> bool:
    """Check stability for rank 2 on P² using simplified criterion (19).

    On P² with H=hyperplane class, h_ρ=1 for all ρ.
    Stability: for every 1-dim subspace L ⊂ C²:
        Σ_{α,i} dim(L ∩ E^α(i)) < (1/2) Σ_{α,i} dim E^α(i)

    We only need to check:
      - Each line appearing in a filtration
      - A generic line (not equal to any filtration line)
    """
    # Compute RHS: (1/2) Σ_{α,i} dim E^α(i)
    # For each ray: Σ_i dim E^α(i) = sum over all i of dim at i
    # Type D at n: dim=2 for i<=n, 0 for i>n → Σ = ... infinite!
    # 
    # Wait — the sum Σ_i dim E^α(i) is infinite (it's 2 for all i ≤ n).
    # The actual formula uses Σ_i dim F^α(i) where F^α(i) = F ∩ E^α(i).
    # But that's also infinite for i ≤ min_key.
    #
    # The CORRECT interpretation: the sums are over the graded pieces,
    # i.e., Σ_{α,i} i·dim(F∩E^α(i)/F∩E^α(i+1)) — which is what compute_mu does.
    # But for h_ρ=1 on P², it simplifies to just comparing the weighted sums.
    #
    # Actually formula (19) from Klyachko uses Σ_{α,i} dim F^α(i) NOT
    # weighted by i. Let me re-read...
    #
    # (19): (1/dim F) Σ_{α,i} dim F^α(i) < (1/dim E) Σ_{α,i} dim E^α(i)
    # where F^α(i) = F ∩ E^α(i).
    #
    # This is the UNWEIGHTED version — it only works when all h_ρ are equal
    # (which they are on P²). The sum Σ_i dim E^α(i) IS finite because
    # E^α(i) = 0 for i > max_key, so only finitely many terms are nonzero.
    # But E^α(i) = V for i ≤ min_key — those contribute infinitely!
    #
    # No — the sum is from i running over integers where E^α(i) changes.
    # Actually the formula is: Σ_i dim E^α(i) where the sum counts each
    # "step" of the filtration. For a finite filtration with support [a,b]:
    # Σ_{i=a}^{b} dim E^α(i) (since E^α(i)=V for i<a contributes nothing 
    # extra in the comparison — both F and E have full dim below min_key).
    #
    # The cleaner way: use Σ_{α} Σ_i i·gr^α(i) which is finite.
    # For h_ρ=1, μ(F) = (1/dim F) Σ_α Σ_i i·dim(F∩E^α(i)/F∩E^α(i+1))
    # and μ(E) = (1/rank) Σ_α Σ_i i·gr^α(i).
    # Stability: μ(F) < μ(E) for all proper F.

    # For rank 2 on P², dim F = 1, so:
    # μ(L) = Σ_α max{i : L ⊆ E^α(i)} = Σ_α m_α(L)
    # where m_α(L) = max index where L is still in the filtration.
    #
    # μ(E) = (1/2) Σ_α Σ_i i·gr^α(i) = (1/2) Σ_α s_α
    # where s_α = Σ_i i·gr^α(i).
    #
    # Stability: Σ_α m_α(L) < (1/2) Σ_α s_α  for all lines L.

    # Compute μ(E) = (1/2) Σ s_α
    total_s = 0
    for spec in ray_specs:
        if spec[0] == 'D':
            total_s += 2 * spec[1]  # gr(n)=2 → s=2n
        else:
            total_s += spec[1] + spec[2]  # gr at i and i' → s=i+i'
    mu_E_times_2 = total_s  # 2·μ(E) = Σ s_α (will compare 2·μ(L) < total_s)

    # For each candidate line L, compute 2·μ(L) = 2·Σ_α m_α(L)
    # m_α(L) = max index where L ⊆ E^α(i):
    #   If spec is D at n: m_α = n (L ⊆ V for i≤n, L ⊄ 0 for i>n)
    #   If spec is S(i,i',lab):
    #     If L equals the filtration line (same label): m_α = i' (L ⊆ L_α for i≤i')
    #     If L ≠ filtration line: m_α = i (L ⊆ V for i≤low, L ⊄ L_α for i>low)

    def mu_L_times_2(line_label):
        """Compute 2·μ(L) = 2·Σ_α m_α(L) for a line with given label."""
        total = 0
        for spec in ray_specs:
            if spec[0] == 'D':
                total += 2 * spec[1]
            else:
                _, low, high, lab = spec
                if line_label == lab:
                    total += 2 * high
                else:
                    total += 2 * low
        return total

    # Candidate lines: each label appearing in the filtrations + "generic"
    labels_in_filt = set()
    for spec in ray_specs:
        if spec[0] == 'S':
            labels_in_filt.add(spec[3])

    # Check each candidate
    for lab in labels_in_filt:
        if mu_L_times_2(lab) >= mu_E_times_2:
            return False

    # Generic line: has label different from all filtration lines
    # For generic L, m_α = low for all S-type rays, m_α = n for D-type
    generic_mu2 = 0
    for spec in ray_specs:
        if spec[0] == 'D':
            generic_mu2 += 2 * spec[1]
        else:
            generic_mu2 += 2 * spec[1]  # low, since L ≠ L_α

    if generic_mu2 >= mu_E_times_2:
        return False

    return True


def restricted_growth_strings(n):
    """Cadenas de crecimiento restringido de longitud n."""
    if n == 0:
        yield []
        return
    def _helper(cur, mx):
        if len(cur) == n:
            yield list(cur)
            return
        for val in range(mx + 1):
            cur.append(val)
            yield from _helper(cur, max(mx, val + 1))
            cur.pop()
    yield from _helper([], 0)


def enumerate_shapes(rng, max_width=None):
    """Formas de filtración por rayo (sin recta asignada).
    
    If max_width is set, only include S-type shapes with width i'-i <= max_width.
    """
    shapes = []
    for n in rng:
        shapes.append(('D', n))
    for i in rng:
        for ip in rng:
            if i < ip:
                if max_width is not None and (ip - i) > max_width:
                    continue
                shapes.append(('S', i, ip))
    return shapes


def format_spec(rs):
    if rs[0] == 'D':
        return f"D@{rs[1]}"
    else:
        return f"S[{rs[1]},{rs[2]}]L{rs[3]}"


def s_value(shape):
    """Σ_i i·gr(i) for a shape. Used for c1 pruning on P²."""
    if shape[0] == 'D':
        return 2 * shape[1]
    else:
        return shape[1] + shape[2]


def search(target_c1=0, target_c2=3, rng=range(-2, 3), verbose=True):
    """Búsqueda optimizada con pruning de c1 y skip de líneas compartidas."""
    fan = fan_P2()

    # Width bound: for stability with all-distinct lines, widths (a,b,c)
    # satisfy 2·max < a+b+c and give bounded c2. Safe upper bound on width:
    max_width = max(2 * int(abs(target_c2)**0.5) + 4, 6) if target_c2 > 0 else len(rng)
    shapes = enumerate_shapes(rng, max_width=max_width)

    results = []
    checked = 0
    skipped_shared = 0
    chern_match = 0
    t0 = time.time()

    if verbose:
        print(f"Formas por rayo: {len(shapes)} (max_width={max_width})")
        print(f"Rango de índices: [{rng.start}, {rng.stop - 1}]")
        print(f"Objetivo: c1={target_c1}, c2={target_c2}")
        print()

    # On P², c1 from the Chern formula depends on all cone+ray contributions.
    # A necessary (not sufficient) condition from the ray correction part alone:
    # The ray-correction contribution to c1 is -Σ_α s_α.
    # The cone contribution also adds to c1, so we can't prune perfectly.
    # BUT: we can use the full fast_chern_p2 which is cheap.
    # 
    # Optimization 1: For each (sh0, sh1), compute which s2 values are 
    # needed. Since fast_chern_p2 is not simply s0+s1+s2=c1, we can't 
    # prune the inner loop by s-value alone. Instead we just let 
    # fast_chern_p2 do the check (it's fast).
    #
    # Optimization 2: Skip incidence patterns where any two active rays 
    # share a label (those never pass stability on P² rank 2).

    for idx0, sh0 in enumerate(shapes):
        if verbose and idx0 % 10 == 0:
            elapsed = time.time() - t0
            print(f"  progreso: sh0 #{idx0}/{len(shapes)}, "
                  f"revisados={checked}, chern_match={chern_match}, "
                  f"estables={len(results)}, t={elapsed:.1f}s")

        for sh1 in shapes:
            for sh2 in shapes:
                shapes_triple = [sh0, sh1, sh2]

                # Rayos activos (tipo S)
                active = [r for r in range(3) if shapes_triple[r][0] == 'S']

                # Patrones de incidencia
                for rgs in restricted_growth_strings(len(active)):
                    # Optimization 2: skip if any two active rays share label
                    if len(rgs) != len(set(rgs)):
                        skipped_shared += 1
                        continue

                    line_assign = {active[idx]: rgs[idx] for idx in range(len(active))}

                    # Specs completos
                    ray_specs = []
                    for r in range(3):
                        sh = shapes_triple[r]
                        if sh[0] == 'D':
                            ray_specs.append(('D', sh[1]))
                        else:
                            lab = line_assign[r]
                            ray_specs.append(('S', sh[1], sh[2], lab))

                    checked += 1

                    # 1) Clase de Chern (pura aritmética)
                    c1_val, c2_int = fast_chern_p2(ray_specs)

                    if c1_val != target_c1 or c2_int != target_c2:
                        continue

                    chern_match += 1
                    if verbose:
                        desc = " | ".join(format_spec(rs) for rs in ray_specs)
                        print(f"    chern match #{chern_match}: {desc}")

                    # 2) Estabilidad (rápida)
                    stable = fast_stability_p2(ray_specs)

                    if stable:
                        results.append(ray_specs)
                        if verbose:
                            print(f"      → ESTABLE ✓")
                    else:
                        if verbose:
                            print(f"      → no estable")

    elapsed = time.time() - t0
    if verbose:
        print(f"\n--- Resumen ---")
        print(f"Revisados: {checked}")
        print(f"Skipped (shared line): {skipped_shared}")
        print(f"Chern match (c1={target_c1}, c2={target_c2}): {chern_match}")
        print(f"Estables: {len(results)}")
        print(f"Tiempo: {elapsed:.1f}s")

    return results


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--c1", type=int, default=0)
    parser.add_argument("--c2", type=int, default=3)
    parser.add_argument("--range", type=int, default=2)
    args = parser.parse_args()

    rng = range(-args.range, args.range + 1)

    print("=" * 60)
    print(f"P², rango 2, c1={args.c1}·H, c2={args.c2}")
    print(f"Índices en [{-args.range}, {args.range}]")
    print("=" * 60)

    results = search(args.c1, args.c2, rng, verbose=True)

    if results:
        print(f"\n{'='*60}")
        print(f"FIBRADOS ESTABLES ({len(results)}):")
        print(f"{'='*60}")
        for idx, ray_specs in enumerate(results, 1):
            desc = " | ".join(format_spec(rs) for rs in ray_specs)
            print(f"  #{idx}: {desc}")
