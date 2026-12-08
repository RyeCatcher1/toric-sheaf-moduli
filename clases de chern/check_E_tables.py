"""
check_E_tables.py — Verify E-intersection tables for the non-palindromic case.

For each VB in d=0 layer, manually compute E^sigma(i,j) = dim(E^rho1(i) ∩ E^rho2(j))
and compare against what compute_E_intersection returns.

Also verify that dual basis computation is correct for each cone.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import numpy as np
from betti_general import build_fan_from_rays, build_bundle, compute_dual_basis, compute_ext1
from toric_stability import KlyachkoFiltration, KlyachkoBundle
from betti_helpers import compute_E_intersection, m_from_E_intersection, classify_weights_fast

rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
H = [8, 7]
c1 = [1, 1]

fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
e = len(rays); k = len(fan.pic_basis); nc = fan.num_cones()

print(f"Surface: rays={rays}")
print(f"Cones: {fan.cones}")
print()

# Dual basis for each cone
print("Dual bases (omega1, omega2) for each cone:")
for ci in range(nc):
    r1, r2 = fan.cones[ci]
    n1, n2 = rays[r1], rays[r2]
    o1, o2 = compute_dual_basis(n1, n2)
    # Verify: <o1, n1>=1, <o1, n2>=0, <o2, n1>=0, <o2, n2>=1
    check = [
        o1[0]*n1[0] + o1[1]*n1[1],  # should be 1
        o1[0]*n2[0] + o1[1]*n2[1],  # should be 0
        o2[0]*n1[0] + o2[1]*n1[1],  # should be 0
        o2[0]*n2[0] + o2[1]*n2[1],  # should be 1
    ]
    ok = check == [1, 0, 0, 1]
    print(f"  Cone {ci}: rays ({r1},{r2}) = {n1},{n2}")
    print(f"    omega1={o1}, omega2={o2}")
    print(f"    <o1,n1>={check[0]}, <o1,n2>={check[1]}, <o2,n1>={check[2]}, <o2,n2>={check[3]} {'OK' if ok else '*** FAIL ***'}")
print()

# Load one VB from the JSON and verify its E-table manually
with open('debug_nonpal_data.json') as f:
    data = json.load(f)

# Take the first VB (d=0, vb_index=0)
vb0 = data['loci'][0]
print(f"VB 0: A={vb0['A']}, deltas={vb0['deltas']}, pattern={vb0['pattern']}")
print()

# Reconstruct the bundle
from betti_general import search_stable
# Actually just rebuild from saved filtrations
filt_data = vb0['filtrations']
r = 2
filts = {}
for ray_i_str, levels_dict in filt_data.items():
    ray_i = int(ray_i_str)
    levels = {}
    for k_str, mat_list in levels_dict.items():
        levels[int(k_str)] = np.array(mat_list)
    filts[ray_i] = KlyachkoFiltration(r, levels)

bundle = KlyachkoBundle(fan, r, filts)

# Print filtrations
print("Filtrations (Klyachko decreasing):")
for ray_i in range(e):
    filt = bundle.filtrations[ray_i]
    keys = sorted(filt.levels.keys())
    print(f"  Ray {ray_i} ({rays[ray_i]}): ", end="")
    for kk in keys:
        mat = filt.levels[kk]
        dim = np.linalg.matrix_rank(mat, tol=1e-8) if mat.shape[0] > 0 else 0
        print(f"  E^rho({kk})=dim{dim}", end="")
    print()
print()

# Manually compute E-intersection for cone 0
print("Manual E-intersection verification for each cone:")
print()
for ci in range(nc):
    r1, r2 = fan.cones[ci]
    filt1 = bundle.filtrations[r1]
    filt2 = bundle.filtrations[r2]
    
    # Get support ranges
    keys1 = sorted(filt1.levels.keys())
    keys2 = sorted(filt2.levels.keys())
    
    print(f"  Cone {ci}: rays ({r1},{r2}) = {rays[r1]},{rays[r2]}")
    print(f"    Filt ray {r1}: keys={keys1}")
    print(f"    Filt ray {r2}: keys={keys2}")
    
    # Compute E-intersection from code
    E_code = compute_E_intersection(bundle, ci, padding=6)
    
    # Find interesting range
    nonzero = [(i,j) for (i,j), v in E_code.items() if v > 0]
    if not nonzero:
        print(f"    All zero!")
        continue
    
    i_min = min(i for i,j in nonzero)
    i_max = max(i for i,j in nonzero)
    j_min = min(j for i,j in nonzero)
    j_max = max(j for i,j in nonzero)
    
    print(f"    E-table (from code), range i=[{i_min},{i_max}], j=[{j_min},{j_max}]:")
    # Print header
    header = "      j: " + "".join(f"{j:3d}" for j in range(j_min, j_max+1))
    print(header)
    for i in range(i_min, i_max+1):
        row = f"    i={i:2d}: " + "".join(f"{E_code.get((i,j),0):3d}" for j in range(j_min, j_max+1))
        print(row)
    
    # Now manually verify a few cells
    # E^sigma(i,j) = dim(E^rho1(i) ∩ E^rho2(j))
    # E^rho(i) = levels[min_key] (full) for i <= min_key
    #          = levels[k] for the appropriate k
    #          = 0 for i > max_key
    print(f"    Manual spot checks:")
    for i in range(i_min, i_max+1):
        for j in range(j_min, j_max+1):
            E1 = filt1.filtration_at(i)
            E2 = filt2.filtration_at(j)
            # Intersect
            if E1.shape[0] == 0 or E2.shape[0] == 0:
                dim_manual = 0
            elif E1.shape[0] == r:  # full
                dim_manual = E2.shape[0] if E2.shape[0] <= r else r
                dim_manual = np.linalg.matrix_rank(E2, tol=1e-8)
            elif E2.shape[0] == r:  # full
                dim_manual = np.linalg.matrix_rank(E1, tol=1e-8)
            else:
                # Both are lines (rank 1 each in rank 2 bundle)
                # Intersection: check if same line
                from toric_stability import intersect_subspaces, subspace_dim
                inter = intersect_subspaces(E1, E2, r)
                dim_manual = subspace_dim(inter, r)
            
            code_val = E_code.get((i, j), 0)
            if dim_manual != code_val:
                print(f"      *** MISMATCH at ({i},{j}): code={code_val}, manual={dim_manual}")
                print(f"          E^rho{r1}({i}) shape={E1.shape}, E^rho{r2}({j}) shape={E2.shape}")
    
    print(f"    Spot check done (no output = all match)")
    print()

# Also compute and show m_dict for cone 0
print("\nm_dicts (from E-tables):")
for ci in range(nc):
    E_code = compute_E_intersection(bundle, ci, padding=6)
    m = m_from_E_intersection(E_code)
    nonzero_m = {k: v for k, v in m.items() if v != 0}
    print(f"  Cone {ci}: {nonzero_m}")

print()

# Show the Ext1 computation step by step
print("Ext1 computation:")
ext1 = compute_ext1(bundle, fan)
wc = classify_weights_fast(ext1)
print(f"  ext1 = {ext1}")
print(f"  n_i={wc['n_i']}, n+={wc['positive']}, n-={wc['negative']}, n0={wc['zero']}")
print(f"  dim Ext1 = {wc['positive'] + wc['negative'] + wc['zero']}")
print(f"  Expected dim = 8")
