"""
count_stable_p1xp1.py — Count isomorphism classes of toric stable rank-2
bundles on P^1 x P^1 with given c1, c2.

Uses the check_destabilizing.py functions from 
"primera iteracion de busqueda fv toricos estables/" WITHOUT modifying them.

Key insight: tensoring by O(m,n) shifts jump indices:
  i_f -> i_f + m,  i'_f -> i'_f + m,  i_{-f} -> i_{-f} + m, i'_{-f} -> i'_{-f} + m
  i_s -> i_s + n,  i'_s -> i'_s + n,  i_{-s} -> i_{-s} + n, i'_{-s} -> i'_{-s} + n

This doesn't change the isomorphism class. To normalize:
  Fix i_f = 0 (absorb the H1-shift)
  Fix i_s = 0 (absorb the H2-shift) ... wait, that over-normalizes.

Actually: tensoring by O(m,n) on P^1xP^1 changes c1 by (2m, 2n) (since D_f ~ D_{-f} ~ H1).
No — for the standard representative, O(m,n) has filtration jumps m on ray 0, 0 on ray 1,
n on ray 2, 0 on ray 3. Tensoring E by O(m,n) shifts ALL ray jumps:
  ray 0 (f):   i_f -> i_f + m,   i'_f -> i'_f + m
  ray 1 (-f):  i_{-f} -> i_{-f} + m,  i'_{-f} -> i'_{-f} + m  ... 

Hmm wait. Tensoring by O(m,n) with divisor m*D_0 + n*D_2 shifts:
  ray 0: jumps += m
  ray 1: jumps += 0  (since D_1 coefficient is 0 in this representative)
  ray 2: jumps += n
  ray 3: jumps += 0

But there are other representatives of O(m,n). The equivalence is:
Two bundles E and E' are isomorphic iff they differ by:
  1. A GL_2 change of basis in the fiber (changes the subspaces)
  2. An automorphism of the toric variety (permuting rays by symmetry)

For the TORIC isomorphism (equivariant), the shift symmetry is:
  E ≅ E ⊗ O(D) only when D is principal (linearly equivalent to 0).
  On P^1xP^1, Pic = Z^2, so there are no nontrivial principal divisors.
  
  BUT: different filtration data can give the same bundle if we act by
  the Weyl group / torus. Actually for equivariant bundles, two filtration
  data give the same equivariant bundle iff they are IDENTICAL (no shifts).
  
  So the infinitely many solutions the script finds are actually DISTINCT
  equivariant bundles! They just differ by the absolute positions of jumps.

  However, as NON-EQUIVARIANT bundles (forgetting the torus action), they
  may become isomorphic. The non-equivariant isomorphism classes are fewer.

  For non-equivariant classification: E ≅ E ⊗ O(m,n) as non-equivariant
  bundles for any (m,n). This shifts c1 by (2m,2n)·H1 + ... actually no,
  it shifts c1 by the class of (m,n). So bundles with the SAME c1 that
  differ by an O(m,n) twist have DIFFERENT c1. So the twist doesn't help.

  The real redundancy for non-equivariant classification on P^1xP^1:
  Two equivariant bundles with the same Chern classes are non-equivariantly
  isomorphic iff they are related by:
    - Permutation of rays that preserves the fan (symmetry group of P^1xP^1)
    - Change of fiber basis (GL_2 acting on subspaces)

  The symmetry group of P^1xP^1 is (Z/2 x Z/2) ⋊ Z/2:
    - Swap f <-> -f (swap rays 0,1)
    - Swap s <-> -s (swap rays 2,3)  
    - Swap f-direction <-> s-direction (swap (0,1) <-> (2,3))

  The GL_2 action on subspaces is captured by the incidence pattern
  (which the restricted growth strings already handle).

  So to count: normalize by the fan symmetries. The simplest normalization:
    - Fix i_f <= i_{-f} (use the f<->-f symmetry)
    - Fix i_s <= i_{-s} (use the s<->-s symmetry)
    - Fix i_f+i'_f <= i_s+i'_s (use the f<->s swap symmetry if applicable)
      Actually this is wrong for c1=(1,0) since it's not symmetric in H1,H2.

  For c1=(c1h1, c1h2) with c1h1 != c1h2, we can only use:
    - f <-> -f symmetry: normalize i_f <= i_{-f} (or equivalently i_f+i'_f <= i_{-f}+i'_{-f})
    - s <-> -s symmetry: normalize i_s <= i_{-s}

  For c1h1 == c1h2, we can also swap the two P^1 factors.

Actually the simplest approach: just enumerate ALL solutions (no range cap needed
because the c1 constraints already fix sums), identify duplicates by the
normalization, and count equivalence classes. The c1 constraint means:
  i_f + i'_f + i_{-f} + i'_{-f} = c1·H1
  i_s + i'_s + i_{-s} + i'_{-s} = c1·H2

These fix two of the 8 variables, leaving 6 free (with ordering constraints).
The search range bounds the free variables, but solutions exist only in a
finite strip determined by widths — exactly what you said.

Let me just run the original script with normalization.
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

# Add the folder to path so we can import from it
sys.path.insert(0, "primera iteracion de busqueda fv toricos estables")
from check_destabilizing import (
    compute_chern,
    has_destabilizing_subbundle,
    generate_subspace_configs,
)


def normalize_bundle(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces):
    """Normalize a bundle under the fan symmetries of P^1xP^1.
    
    Symmetries:
      - Swap f <-> -f: swap (i_f,i_pf) <-> (i_mf,i_pmf)
      - Swap s <-> -s: swap (i_s,i_ps) <-> (i_ms,i_pms)
    
    We normalize so that:
      (i_f, i_pf) <= (i_mf, i_pmf)  lexicographically
      (i_s, i_ps) <= (i_ms, i_pms)  lexicographically
    
    Also normalize subspace labels to canonical form after the swaps.
    
    Returns a canonical tuple that can be used as a dict key.
    """
    # Swap f <-> -f if needed
    f_pair = (i_f, i_pf)
    mf_pair = (i_mf, i_pmf)
    s_pair = (i_s, i_ps)
    ms_pair = (i_ms, i_pms)
    
    # Build mapping from old ray index to new ray index
    ray_map = {0: 0, 1: 1, 2: 2, 3: 3}
    
    if f_pair > mf_pair:
        f_pair, mf_pair = mf_pair, f_pair
        ray_map[0], ray_map[1] = 1, 0
    
    if s_pair > ms_pair:
        s_pair, ms_pair = ms_pair, s_pair
        ray_map[2], ray_map[3] = 3, 2
    
    # Remap subspace labels to canonical form (restricted growth string)
    # First remap which rays are active
    new_subspaces = {}
    for old_ray, label in subspaces.items():
        new_ray = ray_map[old_ray]
        new_subspaces[new_ray] = label
    
    # Canonicalize labels
    label_map = {}
    next_label = 0
    canonical_subs = {}
    for ray in sorted(new_subspaces.keys()):
        old_label = new_subspaces[ray]
        if old_label not in label_map:
            label_map[old_label] = next_label
            next_label += 1
        canonical_subs[ray] = label_map[old_label]
    
    return (f_pair, mf_pair, s_pair, ms_pair, tuple(sorted(canonical_subs.items())))


def search_and_count(a, b, target_c1_h1=1, target_c1_h2=0, target_c2=3, search_range=6):
    """Search for stable bundles and count distinct isomorphism classes."""
    
    R = range(-search_range, search_range + 1)
    
    found_raw = 0
    unique_bundles = set()
    checked = 0
    
    for i_f in R:
      for i_pf in range(i_f, search_range + 1):
        for i_mf in R:
          i_pmf = target_c1_h1 - i_f - i_pf - i_mf
          if i_pmf < i_mf:
            continue
          if i_pmf > search_range or i_pmf < -search_range:
            continue
          for i_s in R:
            for i_ps in range(i_s, search_range + 1):
              for i_ms in R:
                i_pms = target_c1_h2 - i_s - i_ps - i_ms
                if i_pms < i_ms:
                  continue
                if i_pms > search_range or i_pms < -search_range:
                  continue
                
                # Subspace configurations
                active_rays = []
                if i_f < i_pf: active_rays.append(0)
                if i_mf < i_pmf: active_rays.append(1)
                if i_s < i_ps: active_rays.append(2)
                if i_ms < i_pms: active_rays.append(3)
                
                if len(active_rays) == 0:
                    sub_configs = [{}]
                else:
                    sub_configs = list(generate_subspace_configs(active_rays))
                
                for subspaces in sub_configs:
                    checked += 1
                    
                    # Check Chern classes
                    c1h1, c1h2, c2 = compute_chern(
                        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces)
                    
                    if c1h1 != target_c1_h1 or c1h2 != target_c1_h2 or c2 != target_c2:
                        continue
                    
                    # Check stability
                    has_destab, _, _, _ = has_destabilizing_subbundle(
                        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
                        subspaces, a, b, c1h1, c1h2)
                    
                    if not has_destab:
                        found_raw += 1
                        # Normalize and add to set
                        key = normalize_bundle(
                            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces)
                        unique_bundles.add(key)
    
    return found_raw, len(unique_bundles), checked


def main():
    import argparse
    parser = argparse.ArgumentParser(
        description="Count stable rank-2 toric bundles on P^1xP^1.")
    parser.add_argument("a", type=int, help="H = a*l + b*m, coefficient a")
    parser.add_argument("b", type=int, help="H = a*l + b*m, coefficient b")
    parser.add_argument("--c1", type=int, nargs=2, default=[1, 0], metavar=("H1", "H2"))
    parser.add_argument("--c2", type=int, default=3)
    parser.add_argument("--range", type=int, default=6)
    args = parser.parse_args()

    print(f"Counting stable rank-2 toric bundles on P^1xP^1")
    print(f"  H = {args.a}*l + {args.b}*m")
    print(f"  c1 = ({args.c1[0]}, {args.c1[1]}), c2 = {args.c2}")
    print(f"  Search range: [{-args.range}, {args.range}]")
    print()

    found_raw, n_unique, checked = search_and_count(
        args.a, args.b, args.c1[0], args.c1[1], args.c2, args.range)

    print(f"Checked: {checked}")
    print(f"Stable (raw, with duplicates): {found_raw}")
    print(f"Stable (unique up to fan symmetry): {n_unique}")


if __name__ == "__main__":
    main()
