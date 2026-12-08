"""
recheck_dP7_c2_1.py — Recompute the dim=2, b2=2 moduli on dP7 after the
get_line_at_cell fix, using the canonical compute_betti path (not the ad-hoc
manual enumeration used earlier).

dP7: rays (1,0),(0,1),(-1,0),(-1,-1),(0,-1)
H = -K_X = [2,3,2], c1 = D4 = [0,1,0], c2 = 1
c1^2 = -1  =>  dim = 4*1 - (-1) - 3 = 2

Earlier result (pre-fix, max_delta=2, manual enumeration):
  P_t = 1 + 2t^2 + t^4, chi = 4, four isolated fixed points.

Also sweeps c1 = D3 and D5 (symmetric rays) as a consistency check,
and runs a couple of max_delta values to confirm the answer is stable.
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

from betti_general import build_fan_from_rays, compute_betti

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
H = [2, 3, 2]

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e = len(RAYS)
k = len(fan.pic_basis)


def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t


print(f"dP7: rays={RAYS}")
print(f"  int_matrix = {int_matrix}")
print(f"  H = {H}  (=-K_X),  H^2 = {iv(H, H)}")
print(f"  H.D_i = {[iv(H, D_in_basis[i]) for i in range(e)]}")
print()


def run(label, c1, c2, max_delta):
    c1sq = iv(c1, c1)
    dim = 4 * c2 - c1sq - 3
    old = sys.stdout
    sys.stdout = io.StringIO()
    t0 = time.time()
    try:
        betti = compute_betti(RAYS, H, c1, c2, max_delta)
    except Exception as ex:
        sys.stdout = old
        print(f"  {label}: ERROR {ex}")
        return None
    finally:
        sys.stdout = old
    el = time.time() - t0

    if not betti:
        print(f"  {label}: EMPTY  (c1^2={c1sq}, dim={dim})  [{el:.1f}s]")
        return betti

    keys = sorted(betti)
    terms = [f"{betti[kk]}t^{kk}" if kk else str(betti[kk]) for kk in keys]
    mx = keys[-1]
    pal = all(betti.get(kk, 0) == betti.get(mx - kk, 0) for kk in keys)
    print(f"  {label}: c1^2={c1sq} dim={dim} | P_t = {' + '.join(terms)} | "
          f"b2={betti.get(2, 0)} chi={sum(betti.values())} "
          f"{'PAL' if pal else '*** NOT PAL ***'} [{el:.1f}s]")
    return betti


print("c1 = D4 = [0,1,0], c2 = 1, several max_delta:")
res = {}
for md in (2, 4, 8):
    res[md] = run(f"max_delta={md}", [0, 1, 0], 1, md)

print()
if res.get(2) is not None and all(res[md] == res[2] for md in res):
    print("  -> stable across max_delta values")
else:
    print("  -> *** results differ by max_delta, investigate ***")
    for md, b in res.items():
        print(f"     max_delta={md}: {b}")

print()
print("Symmetric rays (D3, D5) as consistency check, max_delta=4:")
run("c1 = D3 = [1,0,0]", [1, 0, 0], 1, 4)
run("c1 = D5 = [0,0,1]", [0, 0, 1], 1, 4)

print()
print("Comparison with pre-fix result for c1=D4, c2=1:")
pre = {0: 1, 2: 2, 4: 1}
post = res.get(4)
if post is None:
    print("  (no post-fix result to compare)")
else:
    same = (post == pre)
    print(f"  pre-fix  P_t coefficients: {pre}")
    print(f"  post-fix P_t coefficients: {post}")
    print(f"  identical: {same}")
