"""
Precompute and save M(D) data to JSON for fast GUI loading.
Usage: python precompute_moduli.py 3 7 11 15
"""

import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import KlyachkoFiltration, KlyachkoBundle, fan_P2
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1_fast, classify_weights_fast,
)
from singularity_enum import enumerate_all_d_configs

ACTION = np.array([[1, 0, 0], [0, 1, 0]])
fan = fan_P2()
weights = compute_weights_from_action(fan, ACTION)


def bundle_from_L(a, b, c):
    r = 2
    la, lb, lg = np.array([[1.,0.]]), np.array([[0.,1.]]), np.array([[-1.,-1.]])
    la_d = {-2: np.eye(2)}
    for i in range(-1, a-2+1): la_d[i] = la
    lb_d = {-1: np.eye(2)}
    for i in range(0, b-1+1): lb_d[i] = lb
    lg_d = {-1: np.eye(2)}
    for i in range(0, c-1+1): lg_d[i] = lg
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, la_d),
        1: KlyachkoFiltration(r, lb_d),
        2: KlyachkoFiltration(r, lg_d),
    })


def bundle_M3():
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0., 1.]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 0.]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 1.]])}),
    })


def get_vb_data(D):
    if D == 3:
        return [('T_P2(-2)', bundle_M3())]
    abcs_map = {
        7: [(2,2,1),(2,1,2),(1,2,2)],
        11: [(3,3,1),(3,1,3),(1,3,3)],
        15: [(4,4,1),(4,1,4),(1,4,4),(2,2,3),(2,3,2),(3,2,2)],
        19: [(5,5,1),(5,1,5),(1,5,5)],
        23: [(6,6,1),(6,1,6),(1,6,6),(2,3,4),(2,4,3),(3,2,4),(3,4,2),(4,2,3),(4,3,2)],
    }
    abcs = abcs_map.get(D, [])
    return [(f"E{abc}", bundle_from_L(*abc)) for abc in abcs]


def compute_locus_ext(bundle, config, padding=6):
    base_E = {ci: compute_E_intersection(bundle, ci, padding=padding) for ci in range(3)}
    E_mod = {}
    for ci in range(3):
        em = dict(base_E[ci])
        if ci in config['positions']:
            for pt in config['positions'][ci]:
                em[pt] = em.get(pt, 0) - 1
        E_mod[ci] = em
    m_d = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(3)}
    ext1 = compute_ext1_fast(bundle, weights, m_dicts=m_d)
    if ext1:
        wc = classify_weights_fast(ext1)
        return wc['n_i'], wc['positive'], wc['negative'], wc['zero']
    return 0, 0, 0, 0


def serialize_E(E_int):
    """Convert E-intersection dict to JSON-serializable format."""
    return {f"{i},{j}": v for (i, j), v in E_int.items()}


def precompute_D(D):
    max_d = D // 4
    dim_C = D - 3
    print(f"\nM({D}): c2={(D+1)//4}, dim_C={dim_C}, max_d={max_d}")

    layers = []
    for d in range(max_d + 1):
        D_base = D - 4 * d
        print(f"  d={d} (from M({D_base}))...", end=" ", flush=True)
        t0 = time.time()

        vbs = get_vb_data(D_base)
        entries = []
        padding = max(d + 2, 6)

        for vb_name, bundle in vbs:
            base_E = {ci: compute_E_intersection(bundle, ci, padding=padding)
                      for ci in range(3)}
            base_E_ser = {str(ci): serialize_E(base_E[ci]) for ci in range(3)}

            if d == 0:
                cfg = {'positions': {}, 'n_free': 0, 'partition': (0, 0, 0)}
                n_i, n_plus, n_minus, n_zero = compute_locus_ext(bundle, cfg, padding)
                entries.append({
                    'bundle_name': vb_name,
                    'positions': {},
                    'partition': [0, 0, 0],
                    'n_free': 0,
                    'n_i': n_i,
                    'n_plus': n_plus,
                    'n_minus': n_minus,
                    'n_zero': n_zero,
                    'base_E': base_E_ser,
                })
            else:
                configs = enumerate_all_d_configs(bundle, d)
                for cfg in configs:
                    n_i, n_plus, n_minus, n_zero = compute_locus_ext(bundle, cfg, padding)
                    # Serialize positions
                    pos_ser = {}
                    for ci, pts in cfg['positions'].items():
                        pos_ser[str(ci)] = [[int(p[0]), int(p[1])] for p in pts]
                    entries.append({
                        'bundle_name': vb_name,
                        'positions': pos_ser,
                        'partition': list(cfg['partition']),
                        'n_free': cfg['n_free'],
                        'n_i': n_i,
                        'n_plus': n_plus,
                        'n_minus': n_minus,
                        'n_zero': n_zero,
                        'base_E': base_E_ser,
                    })

        elapsed = time.time() - t0
        print(f"{len(entries)} loci ({elapsed:.1f}s)")
        layers.append({
            'd': d,
            'D_base': D_base,
            'entries': entries,
        })

    return {
        'D': D,
        'dim_C': dim_C,
        'max_d': max_d,
        'layers': layers,
    }


def main():
    if len(sys.argv) < 2:
        print("Usage: python precompute_moduli.py D1 D2 ...")
        return

    D_values = [int(x) for x in sys.argv[1:]]

    for D in D_values:
        t0 = time.time()
        data = precompute_D(D)
        total_loci = sum(len(layer['entries']) for layer in data['layers'])
        data['total_loci'] = total_loci

        outfile = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               f"moduli_M{D}.json")
        with open(outfile, 'w') as f:
            json.dump(data, f)
        print(f"  Saved to {outfile} ({total_loci} loci, {time.time()-t0:.1f}s total)")


if __name__ == "__main__":
    main()
