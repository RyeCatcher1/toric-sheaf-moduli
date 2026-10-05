"""Check all solutions for discriminant D=11 (c1=1, c2=3)."""

print("All solutions for D=11 (c1=1, c2=3, a+b+c odd):")
print("  (a, b, c) | a+b+c | 2*max | stable?")
print("-" * 55)
count = 0
stable_count = 0
for a in range(1, 100):
    for b in range(a, 100):
        for c in range(b, 100):
            s = a + b + c
            if s % 2 != 1:
                continue
            f = a*b + a*c + b*c - (s*s - 1) // 4
            if f == 3:
                stable = 2 * max(a, b, c) < s
                count += 1
                if stable:
                    stable_count += 1
                tag = "STABLE" if stable else "no"
                print(f"  ({a},{b},{c}) | s={s} | 2max={2*max(a,b,c)} | {tag}")

print(f"\nTotal solutions: {count}")
print(f"Stable solutions: {stable_count}")
