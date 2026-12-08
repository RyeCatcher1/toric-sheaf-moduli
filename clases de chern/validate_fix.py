"""
validate_fix.py — Validate the check_line_inclusion fix against known results.

1. P² with c1=H, c2=1..4 — should match known Betti and be palindromic.
2. F0 with c1=E, c2=1,2 — known palindromic results from session.
3. The problematic surface with c2=3 — should now be palindromic.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import compute_betti


def run_and_report(name, rays, H, c1, c2, max_delta=10):
    old = sys.stdout; sys.stdout = io.StringIO()
    t0 = time.time()
    try:
        betti = compute_betti(rays, H, c1, c2, max_delta)
    except Exception as e:
        sys.stdout = old
        print(f"  {name}: ERROR {e}")
        return
    sys.stdout = old
    elapsed = time.time() - t0

    if not betti:
        print(f"  {name}: EMPTY [{elapsed:.1f}s]")
        return

    keys = sorted(betti.keys())
    terms = [f"{betti[k]}t^{k}" if k > 0 else str(betti[k]) for k in keys]
    max_k = keys[-1] if keys else 0
    is_pal = all(betti.get(k, 0) == betti.get(max_k - k, 0) for k in keys)
    chi = sum(betti.values())
    pal_str = "PAL" if is_pal else "*** NOT PAL ***"

    print(f"  {name}: P_t = {' + '.join(terms)}  chi={chi} {pal_str} [{elapsed:.1f}s]")
    return betti


print("=" * 80)
print("VALIDATION: P² (rays (1,0),(0,1),(-1,-1)), c1=[1], H=[1]")
print("=" * 80)

rays_P2 = [(1, 0), (0, 1), (-1, -1)]
for c2 in [1, 2, 3]:
    run_and_report(f"P² c2={c2}", rays_P2, [1], [1], c2, max_delta=10)

print()
print("=" * 80)
print("VALIDATION: F0 (rays (1,0),(0,1),(-1,0),(0,-1)), c1=[1,0], H=[1,1]")
print("=" * 80)

rays_F0 = [(1, 0), (0, 1), (-1, 0), (0, -1)]
for c2 in [1, 2]:
    run_and_report(f"F0 c2={c2}", rays_F0, [1, 1], [1, 0], c2, max_delta=10)

print()
print("=" * 80)
print("VALIDATION: Problematic surface (1,0),(0,1),(-1,-1),(0,-1), H=[8,7], c1=[1,1]")
print("=" * 80)

rays_prob = [(1, 0), (0, 1), (-1, -1), (0, -1)]
run_and_report("Problem c2=3", rays_prob, [8, 7], [1, 1], 3, max_delta=12)
