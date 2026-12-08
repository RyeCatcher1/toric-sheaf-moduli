"""
test_problem_surface.py — Re-run the previously non-palindromic case after the
get_line_at_cell subspace-key fix.

Surface: rays (1,0),(0,1),(-1,-1),(0,-1)  [F1 in non-standard coordinates]
H = 8*D3 + 7*D4, c1 = D3 + D4, c2 = 3, expected dim = 8

Before the fix: P_t = 1 + 3t^2 + 10t^4 + 17t^6 + 25t^8 + 19t^10 + 10t^12 + 3t^14 + t^16
                (chi=89, NOT palindromic: b6=17 vs b10=19)
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, time
sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import compute_betti

rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
H = [8, 7]
c1 = [1, 1]
c2 = 3
MAX_DELTA = 12

BEFORE = {0: 1, 2: 3, 4: 10, 6: 17, 8: 25, 10: 19, 12: 10, 14: 3, 16: 1}

print(f"rays={rays}  H={H}  c1={c1}  c2={c2}  max_delta={MAX_DELTA}")
print("Running (expect ~2 min)...")
print()

t0 = time.time()
old = sys.stdout
sys.stdout = io.StringIO()
try:
    betti = compute_betti(rays, H, c1, c2, MAX_DELTA)
finally:
    sys.stdout = old
elapsed = time.time() - t0

keys = sorted(betti)
terms = [f"{betti[k]}t^{k}" if k else str(betti[k]) for k in keys]
mx = keys[-1]
pal = all(betti.get(k, 0) == betti.get(mx - k, 0) for k in keys)
chi = sum(betti.values())

print(f"P_t = {' + '.join(terms)}")
print(f"chi = {chi}")
print(f"palindromic = {pal}")
print(f"time = {elapsed:.1f}s")
print()

print(f"{'deg':>4} {'before':>7} {'after':>7} {'mirror(after)':>14} {'sym?':>5}")
print("-" * 45)
alldeg = sorted(set(list(BEFORE) + keys))
for d in alldeg:
    b = BEFORE.get(d, 0)
    a = betti.get(d, 0)
    m = betti.get(mx - d, 0)
    print(f"{d:>4} {b:>7} {a:>7} {m:>14} {'ok' if a == m else 'NO':>5}")
