"""One concrete non-palindromic case: dump everything."""
import io, sys, os
from contextlib import redirect_stdout
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "calculo_numeros_de_betti"))

from gkm_kx import (fixed_points_from_moduli, bb_poincare, is_palindromic,
                    check_pairwise_independent, default_general_weight)

CASES = [
    ("dP5", [(1,0),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1)], [-3,-3,-2,-3,-1], [2,3,5,3,2]),
    ("dP6", [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)],          [-2,-3,0,-1],      [2,5,5,1]),
]

for maxd in (4, 6, 8):
    print("#" * 72)
    print(f"# max_delta = {maxd}")
    for nm, rays, c1, H in CASES:
        print("=" * 72)
        print(f"{nm}  c1={c1}  H={H}   max_delta={maxd}")
        buf = io.StringIO()
        with redirect_stdout(buf):
            fps, extra = fixed_points_from_moduli(rays, H, c1, 1, max_delta=maxd)
        print(f"  precompute_all_loci  betti      = {extra['betti']}")
        print(f"  expected dim (exp_dim)          = {extra['exp_dim']}")
        print(f"  #fixed points                  = {len(fps)}")
        print(f"  tangent dims (Ext^1) per point = {sorted(fp.dim for fp in fps)}")
        xi = default_general_weight(2)
        poin = bb_poincare(fps, xi)
        print(f"  bb_poincare (my BB, xi={xi})    = {poin}")
        b = {k: v for k, v in extra['betti'].items() if v}
        print(f"  match bb == precompute betti?   = {b == poin}")
        if fps:
            dm = fps[0].dim
            print(f"  is_palindromic(bb, dim={dm})     = {is_palindromic(poin, dm)}")
        ok1, per = check_pairwise_independent(fps)
        print(f"  pairwise l.i.                   = {ok1}")
        for fp in fps:
            print(f"    {fp.name:<7} dim={fp.dim}  weights={fp.weights}  "
                  f"meta(A={fp.meta.get('A')}, D={fp.meta.get('deltas')}, "
                  f"n_i={fp.meta.get('n_i')}, n0={fp.meta.get('n_zero')})")
