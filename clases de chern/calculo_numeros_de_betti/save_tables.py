"""
Save all computed E-intersection tables, m matrices, Ext1 results, and n_i values
to a JSON file for persistent storage and reuse.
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

import json
import numpy as np
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle, fan_P2, compute_chern_class,
)
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_E_contribution,
    compute_ext1, classify_weights, find_valid_singularities,
    introduce_singularity, find_opposite_ray,
    compute_E_contribution_from_m,
)

RAY_NAMES = {0: "alpha", 1: "beta", 2: "gamma"}
ACTION_MATRIX = np.array([[1, 0, 0], [0, 1, 0]])  # standard action


def bundle_from_L(a, b, c):
    """Same as in betti_D11_P2.py — tensored by O(-2a-b-g)."""
    fan = fan_P2()
    r = 2
    la = np.array([[1.0, 0.0]])
    lb = np.array([[0.0, 1.0]])
    lg = np.array([[-1.0, -1.0]])

    levels_alpha = {-2: np.eye(2)}
    for i in range(-1, a - 2 + 1):
        levels_alpha[i] = la

    levels_beta = {-1: np.eye(2)}
    for i in range(0, b - 1 + 1):
        levels_beta[i] = lb

    levels_gamma = {-1: np.eye(2)}
    for i in range(0, c - 1 + 1):
        levels_gamma[i] = lg

    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, levels_alpha),
        1: KlyachkoFiltration(r, levels_beta),
        2: KlyachkoFiltration(r, levels_gamma),
    })


def serialize_table(d):
    """Convert {(i,j): val} dict to JSON-friendly format."""
    return {f"{i},{j}": v for (i, j), v in d.items()}


def compute_bundle_data(name, abc, weights, fan):
    """Compute all data for a vector bundle."""
    a, b, c = abc
    bundle = bundle_from_L(a, b, c)

    chern = compute_chern_class(bundle)
    c1 = int(chern.deg1[0])
    c2 = int(chern.deg2)
    D = 4 * c2 - c1**2

    cones_data = []
    for ci in range(len(fan.cones)):
        r1, r2 = fan.cones[ci]
        E_int = compute_E_intersection(bundle, ci)
        m = m_from_E_intersection(E_int)
        poly = compute_E_contribution(bundle, ci, weights)

        cones_data.append({
            "cone": [RAY_NAMES[r1], RAY_NAMES[r2]],
            "E_intersection": serialize_table(E_int),
            "m_matrix": serialize_table(m),
            "E_x": serialize_table(poly),
        })

    ext1_expr, t_vars = compute_ext1(bundle, weights)
    ext1_str = str(ext1_expr)

    if ext1_expr != 0:
        wclass = classify_weights(ext1_expr, t_vars)
    else:
        wclass = {"positive": 0, "negative": 0, "zero": 0, "n_i": 0}

    return {
        "name": name,
        "abc": list(abc),
        "c1": c1,
        "c2": c2,
        "D": D,
        "cones": cones_data,
        "ext1": ext1_str,
        "dim_ext1": wclass["positive"] + wclass["negative"] + wclass["zero"],
        "n_positive": wclass["positive"],
        "n_negative": wclass["negative"],
        "n_zero": wclass["zero"],
        "n_i": wclass["n_i"],
    }


def compute_singular_data(base_bundle_name, abc, cone_idx, sing_point, weights, fan):
    """Compute data for a singular sheaf."""
    bundle = bundle_from_L(*abc)
    base_E_ints = {}
    for ci in range(len(fan.cones)):
        base_E_ints[ci] = compute_E_intersection(bundle, ci)

    # Introduce singularity
    E_ints_mod = {}
    for ci in range(len(fan.cones)):
        if ci == cone_idx:
            E_ints_mod[ci] = introduce_singularity(base_E_ints[ci], sing_point)
        else:
            E_ints_mod[ci] = dict(base_E_ints[ci])

    m_dicts = {}
    cones_data = []
    for ci in range(len(fan.cones)):
        m_dicts[ci] = m_from_E_intersection(E_ints_mod[ci])
        r1, r2 = fan.cones[ci]
        poly = compute_E_contribution_from_m(m_dicts[ci], fan, ci, weights)
        cones_data.append({
            "cone": [RAY_NAMES[r1], RAY_NAMES[r2]],
            "E_intersection_modified": serialize_table(E_ints_mod[ci]),
            "m_matrix": serialize_table(m_dicts[ci]),
            "E_x": serialize_table(poly),
        })

    ext1_expr, t_vars = compute_ext1(bundle, weights, m_dicts=m_dicts)
    ext1_str = str(ext1_expr)

    if ext1_expr != 0:
        wclass = classify_weights(ext1_expr, t_vars)
    else:
        wclass = {"positive": 0, "negative": 0, "zero": 0, "n_i": 0}

    r1, r2 = fan.cones[cone_idx]
    return {
        "name": f"{base_bundle_name} sing@({RAY_NAMES[r1]},{RAY_NAMES[r2]}):{sing_point}",
        "base_bundle": base_bundle_name,
        "base_abc": list(abc),
        "cone": [RAY_NAMES[r1], RAY_NAMES[r2]],
        "singularity_point": list(sing_point),
        "cones": cones_data,
        "ext1": ext1_str,
        "dim_ext1": wclass["positive"] + wclass["negative"] + wclass["zero"],
        "n_positive": wclass["positive"],
        "n_negative": wclass["negative"],
        "n_zero": wclass["zero"],
        "n_i": wclass["n_i"],
    }


def main():
    fan = fan_P2()
    weights = compute_weights_from_action(fan, ACTION_MATRIX)

    data = {
        "surface": "P2",
        "c1": -1,
        "action": "standard: (t1,t2)*[x:y:z] = [t1*x:t2*y:z]",
        "rays": {"alpha": [1, 0], "beta": [0, 1], "gamma": [-1, -1]},
        "cones": [["alpha", "beta"], ["beta", "gamma"], ["gamma", "alpha"]],
        "moduli": {},
    }

    # === M(3) ===
    print("Computing M(3)...")
    m3_vb = compute_bundle_data("T_P2(-2)", (1, 1, 1), weights, fan)
    data["moduli"]["M3"] = {
        "D": 3, "c2": 1,
        "vector_bundles": [m3_vb],
        "singular_sheaves_d1": [],
        "betti": {"b0": 1},
        "poincare": "1",
    }

    # === M(7) ===
    print("Computing M(7)...")
    m7_vbs = []
    for abc in [(2, 2, 1), (2, 1, 2), (1, 2, 2)]:
        vb = compute_bundle_data(f"E{abc}", abc, weights, fan)
        m7_vbs.append(vb)
        print(f"  VB {abc}: n_i={vb['n_i']}")

    # Singular sheaves from M(3)
    m7_sings = []
    m3_bundle = bundle_from_L(1, 1, 1)
    m3_E_ints = {ci: compute_E_intersection(m3_bundle, ci) for ci in range(3)}
    for ci in range(3):
        valid = find_valid_singularities(m3_E_ints[ci])
        for pt in valid:
            sd = compute_singular_data("M3_T_P2(-2)", (1, 1, 1), ci, pt, weights, fan)
            m7_sings.append(sd)
            print(f"  Sing M3 cone {ci} @ {pt}: n_i={sd['n_i']}")

    all_n_i_m7 = [v['n_i'] for v in m7_vbs] + [s['n_i'] for s in m7_sings]
    max_n = max(all_n_i_m7)
    betti_m7 = {f"b{2*p}": all_n_i_m7.count(p) for p in range(max_n+1) if all_n_i_m7.count(p) > 0}

    data["moduli"]["M7"] = {
        "D": 7, "c2": 2,
        "vector_bundles": m7_vbs,
        "singular_sheaves_d1": m7_sings,
        "all_n_i": sorted(all_n_i_m7),
        "betti": betti_m7,
    }

    # === M(11) ===
    print("Computing M(11)...")
    m11_vbs = []
    for abc in [(3, 3, 1), (3, 1, 3), (1, 3, 3)]:
        vb = compute_bundle_data(f"E{abc}", abc, weights, fan)
        m11_vbs.append(vb)
        print(f"  VB {abc}: n_i={vb['n_i']}")

    # d=1 singularities from M(7) bundles
    m11_sings_d1 = []
    for abc in [(2, 2, 1), (2, 1, 2), (1, 2, 2)]:
        bundle = bundle_from_L(*abc)
        base_E_ints = {ci: compute_E_intersection(bundle, ci) for ci in range(3)}
        for ci in range(3):
            valid = find_valid_singularities(base_E_ints[ci])
            for pt in valid:
                sd = compute_singular_data(f"M7_E{abc}", abc, ci, pt, weights, fan)
                m11_sings_d1.append(sd)
                print(f"  d=1 sing M7 E{abc} cone {ci} @ {pt}: n_i={sd['n_i']}")

    all_n_i_m11_partial = [v['n_i'] for v in m11_vbs] + [s['n_i'] for s in m11_sings_d1]

    data["moduli"]["M11"] = {
        "D": 11, "c2": 3,
        "vector_bundles": m11_vbs,
        "singular_sheaves_d1": m11_sings_d1,
        "singular_sheaves_d2": [],  # TODO
        "all_n_i_partial": sorted(all_n_i_m11_partial),
        "note": "Missing d=2 singular sheaves from M(3)",
    }

    # Save
    outpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tables_data.json")
    with open(outpath, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)

    print(f"\nSaved to {outpath}")
    print(f"M(3): {len(data['moduli']['M3']['vector_bundles'])} VBs")
    print(f"M(7): {len(m7_vbs)} VBs + {len(m7_sings)} singular = {len(m7_vbs)+len(m7_sings)} total")
    print(f"M(11): {len(m11_vbs)} VBs + {len(m11_sings_d1)} d=1 singular = {len(m11_vbs)+len(m11_sings_d1)} (partial)")


if __name__ == "__main__":
    main()
