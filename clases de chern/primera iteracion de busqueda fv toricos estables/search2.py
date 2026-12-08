"""
Search for rank-2 toric vector bundles on P^1 x P^1 with:
  - c1 = H1
  - c2 = 3*H1*H2
  - All intermediate 1-dim subspaces = span(e1)
  - Inequality (C): (i'_f - 1)*b + a*(i'_s - 1) < b*1 + a*0

All filtrations have intermediate subspace span(e1), so we can compute
m_sigma(i,j) directly from the jump indices without numpy.

For a cone sigma = <rho1, rho2> with jumps (a, a') and (b, b'):
  E^rho1(i) = V if i<=a, span(e1) if a<i<=a', 0 if i>a'
  E^rho2(j) = V if j<=b, span(e1) if b<j<=b', 0 if j>b'

  (when a=a', there's no intermediate step: V->0 at a+1)

The intersection E^rho1(i) ∩ E^rho2(j) depends on the cases:
  V ∩ V = V (dim 2)
  V ∩ span(e1) = span(e1) (dim 1)
  span(e1) ∩ V = span(e1) (dim 1)
  span(e1) ∩ span(e1) = span(e1) (dim 1)  [same subspace!]
  anything ∩ 0 = 0 ∩ anything = 0

So dim(E^rho1(i) ∩ E^rho2(j)):
  = 2 if both are V
  = 1 if at least one is span(e1) and neither is 0
  = 0 if either is 0
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys

def dim_at(i, low, high):
    """Dimension of E^rho(i) given jump indices low <= high."""
    if i <= low:
        return 2
    elif low < i <= high:
        return 1  # only when low < high
    else:
        return 0

def dim_intersection(i, j, low1, high1, low2, high2):
    """dim(E^rho1(i) ∩ E^rho2(j)) when both intermediate subspaces are span(e1)."""
    d1 = dim_at(i, low1, high1)
    d2 = dim_at(j, low2, high2)
    if d1 == 0 or d2 == 0:
        return 0
    if d1 == 2 and d2 == 2:
        return 2
    # At least one is 1-dim (span(e1)), the other is V or span(e1)
    # Since both intermediate subspaces are span(e1), intersection is span(e1)
    return 1

def compute_m(i, j, low1, high1, low2, high2):
    """Compute m_sigma(i,j) = dim(num) - dim(den)."""
    num = dim_intersection(i, j, low1, high1, low2, high2)
    if num == 0:
        return 0
    d1 = dim_intersection(i + 1, j, low1, high1, low2, high2)
    d2 = dim_intersection(i, j + 1, low1, high1, low2, high2)
    # den = dim(d1 + d2) as subspaces of the fiber
    # Both d1, d2 are subsets of num. They are either 0, span(e1), or V.
    # sum of subspaces:
    if d1 == 0 and d2 == 0:
        den = 0
    elif d1 == 2 or d2 == 2:
        den = 2
    elif d1 == 1 or d2 == 1:
        # both are span(e1) (same subspace), so sum is still span(e1)
        den = 1
    else:
        den = 0
    return max(0, num - den)

def compute_c2(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms):
    """Compute c2 coefficient of H1*H2 from the Klyachko formula.
    
    Cones: (f,s), (f,-s), (-f,s), (-f,-s)
    ray_to_class: f,-f -> H1; s,-s -> H2
    
    c2 = sum over cones of sum_{i,j} m_sigma(i,j) * (i*class_rho1) * (j*class_rho2)
         + degree-2 from ray corrections
         + cross terms from c1 parts
    
    Actually, let's just compute the full product truncated at degree 2.
    Element = (deg0, deg1_H1, deg1_H2, deg2_H1H2) with H1^2=H2^2=0.
    """
    # Product in truncated ring Z[H1,H2]/(H1^2,H2^2)
    # Represented as (1, c1_H1, c1_H2, c2_H1H2)
    # Multiplication: (1+a*H1+b*H2+c*H1H2)*(1+d*H1+e*H2+f*H1H2)
    #   = 1 + (a+d)*H1 + (b+e)*H2 + (c+f+a*e+b*d)*H1H2
    
    # Start with 1
    r0, r1, r2, r12 = 1, 0, 0, 0  # (deg0, coeff H1, coeff H2, coeff H1*H2)
    
    # For each factor (1 + alpha*H1 + beta*H2)^m, in the truncated ring:
    # (1+x)^m = 1 + m*x + m*(m-1)/2*x^2, but x^2 only contributes if x has both H1 and H2 parts
    # Actually for (1 + a*H1 + b*H2)^m:
    #   deg0 = 1
    #   deg1 = m*(a*H1 + b*H2)
    #   deg2 = m*(m-1)/2 * (a*H1+b*H2)^2 = m*(m-1)/2 * 2*a*b*H1H2 = m*(m-1)*a*b*H1H2
    # So the factor is (1, m*a, m*b, m*(m-1)*a*b)
    
    # Multiply result by a factor (1, fa, fb, f12):
    def mult(r0, r1, r2, r12, fa, fb, f12):
        new_r12 = r0*f12 + r12*1 + r1*fb + r2*fa  # cross terms
        new_r1 = r0*fa + r1*1
        new_r2 = r0*fb + r2*1
        # r0 stays 1 (all factors have deg0=1)
        return 1, new_r1, new_r2, new_r12
    
    # Cone factors
    cones_data = [
        (i_f, i_pf, i_s, i_ps),    # cone (f, s)
        (i_f, i_pf, i_ms, i_pms),  # cone (f, -s)
        (i_mf, i_pmf, i_s, i_ps),  # cone (-f, s)
        (i_mf, i_pmf, i_ms, i_pms) # cone (-f, -s)
    ]
    # ray classes: for cone (rho1, rho2), rho1 -> H1, rho2 -> H2
    
    for (low1, high1, low2, high2) in cones_data:
        # iterate over (i,j) in support
        for i in range(low1, high1 + 2):
            for j in range(low2, high2 + 2):
                m = compute_m(i, j, low1, high1, low2, high2)
                if m == 0:
                    continue
                # Factor: (1 + i*H1 + j*H2)^m
                # In truncated ring: (1, m*i, m*j, m*(m-1)*i*j)
                fa = m * i
                fb = m * j
                f12 = m * (m - 1) * i * j
                r0, r1, r2, r12 = mult(r0, r1, r2, r12, fa, fb, f12)
    
    # Ray correction factors: (1 + i*D_rho)^{-gr_dim}
    # For ray f (-> H1): jumps at i_f (gr=1 if i_f<i_pf, gr=2 if i_f==i_pf) and i_pf (gr=1 if i_f<i_pf)
    rays_data = [
        # (jump_index, gr_dim, H1_coeff, H2_coeff)
    ]
    
    # Ray f: jumps
    if i_f == i_pf:
        rays_data.append((i_f, 2, 1, 0))
    else:
        rays_data.append((i_f, 1, 1, 0))
        rays_data.append((i_pf, 1, 1, 0))
    
    # Ray -f:
    if i_mf == i_pmf:
        rays_data.append((i_mf, 2, 1, 0))
    else:
        rays_data.append((i_mf, 1, 1, 0))
        rays_data.append((i_pmf, 1, 1, 0))
    
    # Ray s:
    if i_s == i_ps:
        rays_data.append((i_s, 2, 0, 1))
    else:
        rays_data.append((i_s, 1, 0, 1))
        rays_data.append((i_ps, 1, 0, 1))
    
    # Ray -s:
    if i_ms == i_pms:
        rays_data.append((i_ms, 2, 0, 1))
    else:
        rays_data.append((i_ms, 1, 0, 1))
        rays_data.append((i_pms, 1, 0, 1))
    
    for (idx, gr, h1c, h2c) in rays_data:
        # Factor: (1 + idx*h1c*H1 + idx*h2c*H2)^{-gr}
        n = -gr
        a_coeff = idx * h1c  # coefficient of H1
        b_coeff = idx * h2c  # coefficient of H2
        fa = n * a_coeff
        fb = n * b_coeff
        f12 = n * (n - 1) * a_coeff * b_coeff
        r0, r1, r2, r12 = mult(r0, r1, r2, r12, fa, fb, f12)
    
    return r1, r2, r12  # c1_H1, c1_H2, c2_H1H2


# Search
a, b = 1, 5
R = range(-8, 9)
found = 0
checked = 0
import math

for i_f in R:
  for i_pf in R:
    if i_pf < i_f:
      continue
    # Ineq C: (i_pf-1)*b + a*(i_ps-1) < b  =>  a*i_ps < 2*b + a - b*i_pf
    # => i_ps < (2*b + a - b*i_pf) / a
    bound = (2*b + a - b*i_pf)  # i_ps < bound/a
    max_i_ps = math.ceil(bound / a) - 1  # largest integer strictly less than bound/a
    if bound > 0 and bound % a == 0:
      max_i_ps = bound // a - 1
    else:
      max_i_ps = math.floor((bound - 1) / a) if bound > 0 else -math.ceil((-bound + 1) / a)
    if max_i_ps < -8:
      continue
    for i_mf in R:
      i_pmf = 1 - i_f - i_pf - i_mf
      if i_pmf < i_mf:
        continue
      if not (-8 <= i_pmf <= 8):
        continue
      for i_s in R:
        for i_ps in range(i_s, min(8, max_i_ps) + 1):
          for i_ms in R:
            i_pms = -i_s - i_ps - i_ms
            if i_pms < i_ms:
              continue
            if not (-8 <= i_pms <= 8):
              continue

            checked += 1
            c1h1, c1h2, c2 = compute_c2(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms)

            if c1h1 == 1 and c1h2 == 0 and c2 == 3:
              found += 1
              lhs = (i_pf - 1) * b + a * (i_ps - 1)
              print(f"#{found}: i_f={i_f}, i'_f={i_pf}, i_{{-f}}={i_mf}, i'_{{-f}}={i_pmf}, "
                    f"i_s={i_s}, i'_s={i_ps}, i_{{-s}}={i_ms}, i'_{{-s}}={i_pms}  "
                    f"[C: {lhs} < {b}]")
              if found >= 20:
                  sys.exit(0)

if found == 0:
    print(f"No se encontró solución. ({checked} candidatos revisados)", flush=True)
else:
    print(f"\nTotal: {found} soluciones. ({checked} candidatos revisados)", flush=True)
