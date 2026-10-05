"""show_iso.py — muestra el JSON incremental de isolated_vs_toric.py"""
import json, os
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'plots',
                 'isolated_vs_toric.json')
if not os.path.exists(p):
    print("aun no hay resultados"); raise SystemExit
data = json.load(open(p))
for r in data:
    print("=" * 74)
    print(f"{r['name']}")
    print(f"  si={r['si']}  c1={r['c1']} c2={r['c2']} H={r['H']}")
    print(f"  P_t = {r['P_t']}   chi={r['chi']}")
    print(f"  CLASE = {r['clase']}   ({r['detalle']})")
    print(f"  moduli = {r['ident']}")
    for l in r['loci']:
        print(f"    D={tuple(l['deltas'])}  pat={l['pattern']}")
        print(f"      pesos={l['pesos']}  n_i={l['n_i']}  n_zero={l['n_zero']}")
print("=" * 74)
print(f"{'caso':44s} {'P_t':22s} clase / moduli")
for r in data:
    print(f"{r['name'][:44]:44s} {r['P_t'][:22]:22s} {r['clase']}  [{r['ident']}]")
