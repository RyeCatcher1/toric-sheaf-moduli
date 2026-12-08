"""
show_nfree_vs_n0.py — Compare n_free (from line-check) vs n0 (from Ext1 weights)
for all loci in debug_nonpal_data.json.

If n_free != n0, that's a bug.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import json

with open('debug_nonpal_data.json') as f:
    data = json.load(f)

loci = data['loci']

print(f"Surface: rays={data['surface']['rays']}, H={data['surface']['H']}, "
      f"c1={data['surface']['c1']}, c2={data['surface']['c2']}")
print(f"Total loci: {len(loci)}")
print()
print(f"{'#':<4} {'d':<3} {'VB':<4} {'cfg':<4} {'n_free':<7} {'n0':<4} {'n_i':<4} {'n+':<4} {'n-':<4} {'match':<6} {'A':<20} {'deltas':<20} partition")
print("=" * 120)

mismatches = 0
for i, loc in enumerate(loci):
    d = loc['layer']
    vi = loc['vb_index']
    ci = loc.get('cfg_index', '-')
    n_free = loc.get('n_free', 0)  # d=0 has no singularity, n_free=0
    n0 = loc['n0']
    ni = loc['n_i']
    np_ = loc['n_plus']
    nm = loc['n_minus']
    match = "OK" if n_free == n0 else "*** MISMATCH ***"
    if n_free != n0:
        mismatches += 1
    partition = loc.get('partition', '-')
    
    print(f"{i+1:<4} {d:<3} {vi:<4} {str(ci):<4} {n_free:<7} {n0:<4} {ni:<4} {np_:<4} {nm:<4} {match:<6} {str(loc['A']):<20} {str(loc['deltas']):<20} {partition}")

print()
print(f"Mismatches: {mismatches} / {len(loci)}")
if mismatches > 0:
    print("\nMISMATCHED LOCI DETAIL:")
    print("=" * 120)
    for i, loc in enumerate(loci):
        n_free = loc.get('n_free', 0)
        n0 = loc['n0']
        if n_free != n0:
            print(f"\n--- Locus {i+1} (d={loc['layer']}, VB {loc['vb_index']}, cfg {loc.get('cfg_index','-')}) ---")
            print(f"  n_free={n_free}, n0={n0}")
            print(f"  A={loc['A']}, deltas={loc['deltas']}, pattern={loc['pattern']}")
            print(f"  partition={loc.get('partition','-')}")
            print(f"  positions={loc.get('positions',{})}")
            print(f"  ext1={loc['ext1']}")
            print(f"  n_i={loc['n_i']}, n+={loc['n_plus']}, n-={loc['n_minus']}")
