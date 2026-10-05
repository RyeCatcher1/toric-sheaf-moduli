"""Show results from saved JSON files."""
import json, os, sys
from math import comb

dir_path = os.path.dirname(os.path.abspath(__file__))

for D in [31, 35, 39]:
    path = os.path.join(dir_path, f"moduli_M{D}.json")
    if not os.path.exists(path):
        print(f"M({D}): not computed yet")
        continue

    data = json.load(open(path))
    p = {}
    mis = 0
    for layer in data['layers']:
        for e in layer['entries']:
            if e['n_zero'] != e['n_free']:
                mis += 1
            n0, ni = e['n_zero'], e['n_i']
            for k in range(n0 + 1):
                deg = 2 * ni + 2 * k
                p[deg] = p.get(deg, 0) + comb(n0, k)

    chi = sum(p.values())
    keys = sorted(p.keys())
    max_k = keys[-1]
    pal = all(p.get(k, 0) == p.get(max_k - k, 0) for k in keys)

    print(f"M({D}): chi={chi}, palindromic={pal}, mismatches={mis}, loci={data['total_loci']}")

    terms = []
    for k in keys:
        c = p[k]
        if k == 0:
            terms.append("1" if c == 1 else str(c))
        elif c == 1:
            terms.append(f"t^{k}")
        else:
            terms.append(f"{c}t^{k}")
    print(f"  P_t = {' + '.join(terms)}")
    print()
