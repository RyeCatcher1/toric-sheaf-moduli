"""
compare_F1_rays.py — Compare Betti numbers on two presentations of F1.

Presentation A (non-standard): rays (1,0),(0,1),(-1,-1),(0,-1)
  D3^2=0, D4^2=-1, int_matrix=[[0,1],[1,-1]]
  H=[8,7], c1=[1,1], c2=3

Presentation B (standard F1): rays (1,0),(0,1),(-1,1),(0,-1)
  D3^2=-1, D4^2=0, int_matrix=[[-1,1],[1,0]]
  Need equivalent H and c1.

First: identify the isomorphism. Both have K^2=8, one (-1)-curve.
Then translate H and c1 between the two presentations.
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

from betti_general import build_fan_from_rays, compute_betti

# --- Presentation A ---
rays_A = [(1, 0), (0, 1), (-1, -1), (0, -1)]
fan_A, D_A, int_A = build_fan_from_rays(rays_A)
k_A = len(fan_A.pic_basis)

def iv_A(d1, d2):
    t = 0
    for a in range(k_A):
        for b in range(k_A):
            t += d1[a] * d2[b] * int_A[a][b]
    return t

print("=== Presentation A: rays (1,0),(0,1),(-1,-1),(0,-1) ===")
print(f"  Int matrix: {int_A}")
print(f"  D_in_basis: {D_A}")
for i in range(4):
    print(f"    D{i+1}: class={D_A[i]}, D{i+1}^2={iv_A(D_A[i], D_A[i])}")
H_A = [8, 7]
c1_A = [1, 1]
print(f"  H={H_A}, H^2={iv_A(H_A, H_A)}, c1={c1_A}, c1^2={iv_A(c1_A, c1_A)}, c1.H={iv_A(c1_A, H_A)}")
print(f"  H.D_i = {[iv_A(H_A, D_A[i]) for i in range(4)]}")
print()

# --- Presentation B ---
rays_B = [(1, 0), (0, 1), (-1, 1), (0, -1)]
fan_B, D_B, int_B = build_fan_from_rays(rays_B)
k_B = len(fan_B.pic_basis)

def iv_B(d1, d2):
    t = 0
    for a in range(k_B):
        for b in range(k_B):
            t += d1[a] * d2[b] * int_B[a][b]
    return t

print("=== Presentation B: rays (1,0),(0,1),(-1,1),(0,-1) [standard F1] ===")
print(f"  Int matrix: {int_B}")
print(f"  D_in_basis: {D_B}")
for i in range(4):
    print(f"    D{i+1}: class={D_B[i]}, D{i+1}^2={iv_B(D_B[i], D_B[i])}")

# Find equivalent H and c1 on B.
# On A: Pic basis is {D3, D4} with D3^2=0, D4^2=-1, D3.D4=1.
# On B: Pic basis is {D3, D4} with D3^2=-1, D4^2=0, D3.D4=1.
# 
# The isomorphism swaps the roles: D3_A (fiber, self-int 0) corresponds to D4_B (fiber, self-int 0)
# and D4_A (exceptional, self-int -1) corresponds to D3_B (exceptional, self-int -1).
# So the map in Pic-basis coords is: [a,b]_A -> [b,a]_B.
#
# H_A = [8,7] -> H_B = [7,8]
# c1_A = [1,1] -> c1_B = [1,1]  (symmetric, stays the same)

H_B = [7, 8]
c1_B = [1, 1]
print(f"  H={H_B}, H^2={iv_B(H_B, H_B)}, c1={c1_B}, c1^2={iv_B(c1_B, c1_B)}, c1.H={iv_B(c1_B, H_B)}")
print(f"  H.D_i = {[iv_B(H_B, D_B[i]) for i in range(4)]}")

# Verify invariants match
assert iv_A(H_A, H_A) == iv_B(H_B, H_B), "H^2 mismatch!"
assert iv_A(c1_A, c1_A) == iv_B(c1_B, c1_B), "c1^2 mismatch!"
assert iv_A(c1_A, H_A) == iv_B(c1_B, H_B), "c1.H mismatch!"
print(f"\n  Invariants match: H^2={iv_B(H_B,H_B)}, c1^2={iv_B(c1_B,c1_B)}, c1.H={iv_B(c1_B,H_B)}")
print()

# --- Run Betti on both ---
c2 = 3
max_delta = 12

print(f"Computing Betti for c2={c2}...")
print()

print("--- Presentation A ---")
t0 = time.time()
old = sys.stdout; sys.stdout = io.StringIO()
betti_A = compute_betti(rays_A, H_A, c1_A, c2, max_delta)
sys.stdout = old
elapsed_A = time.time() - t0
keys_A = sorted(betti_A.keys())
terms_A = [f"{betti_A[k]}t^{k}" if k > 0 else str(betti_A[k]) for k in keys_A]
max_k_A = keys_A[-1] if keys_A else 0
pal_A = all(betti_A.get(k, 0) == betti_A.get(max_k_A - k, 0) for k in keys_A)
print(f"  P_t = {' + '.join(terms_A)}")
print(f"  chi={sum(betti_A.values())}, palindromic={pal_A} [{elapsed_A:.1f}s]")
print()

print("--- Presentation B (standard F1) ---")
t0 = time.time()
old = sys.stdout; sys.stdout = io.StringIO()
betti_B = compute_betti(rays_B, H_B, c1_B, c2, max_delta)
sys.stdout = old
elapsed_B = time.time() - t0
keys_B = sorted(betti_B.keys())
terms_B = [f"{betti_B[k]}t^{k}" if k > 0 else str(betti_B[k]) for k in keys_B]
max_k_B = keys_B[-1] if keys_B else 0
pal_B = all(betti_B.get(k, 0) == betti_B.get(max_k_B - k, 0) for k in keys_B)
print(f"  P_t = {' + '.join(terms_B)}")
print(f"  chi={sum(betti_B.values())}, palindromic={pal_B} [{elapsed_B:.1f}s]")
print()

# Compare
if betti_A == betti_B:
    print("RESULT: Both presentations give THE SAME Betti numbers.")
else:
    print("RESULT: DIFFERENT Betti numbers!")
    print(f"  A: {betti_A}")
    print(f"  B: {betti_B}")
    # Show differences
    all_keys = sorted(set(list(betti_A.keys()) + list(betti_B.keys())))
    for k in all_keys:
        a = betti_A.get(k, 0)
        b = betti_B.get(k, 0)
        if a != b:
            print(f"  b_{k}: A={a}, B={b}, diff={a-b}")
