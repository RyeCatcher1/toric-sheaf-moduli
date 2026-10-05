"""
Generate 100 choices of (c1, c2) with negative discriminant 4*c2 - c1^2 < 0
(where c1=(a,b) means c1^2 = 2*a*b on P^1xP^1), then verify that
check_destabilizing.py finds NO bundles (empty solution set) for each.

This is expected: negative discriminant means no rank-2 bundle exists with
those Chern classes (by Bogomolov inequality for bundles on surfaces).
"""

import subprocess
import sys
import random

def generate_cases(n=100):
    """Generate n pairs (c1, c2) with 4*c2 - 2*c1[0]*c1[1] < 0."""
    cases = []
    # Systematic: pick c1 with large c1^2 = 2*a*b, then c2 small enough
    # Need 4*c2 < 2*a*b, i.e., c2 < a*b/2
    attempts = 0
    while len(cases) < n and attempts < 10000:
        attempts += 1
        a = random.randint(-5, 5)
        b = random.randint(-5, 5)
        ab = a * b
        if ab <= 0:
            # c1^2 = 2*a*b <= 0, so 4*c2 < 2*a*b means c2 < a*b/2 <= 0
            # pick c2 negative enough
            if ab == 0:
                c2 = random.randint(-10, -1)
            else:
                # 2*a*b < 0, need 4*c2 < 2*a*b => c2 < a*b/2
                bound = ab / 2
                c2 = random.randint(int(bound) - 5, int(bound) - 1)
        else:
            # ab > 0, need c2 < ab/2
            bound = ab / 2
            if bound <= 0:
                continue
            c2 = random.randint(0, max(0, int(bound) - 1))
        
        disc = 4 * c2 - 2 * a * b
        if disc < 0:
            case = ((a, b), c2)
            if case not in cases:
                cases.append(case)
    
    return cases


def run_check(c1, c2, a_h=1, b_h=5):
    """Run check_destabilizing.py and return whether any solution was found."""
    cmd = [
        sys.executable, "check_destabilizing.py",
        str(a_h), str(b_h),
        "--range", "3",
        "--c1", str(c1[0]), str(c1[1]),
        "--c2", str(c2),
        "--max-results", "1"
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    output = result.stdout + result.stderr
    return "FOUND" in output, output


def main():
    import time
    import threading

    random.seed(42)
    cases = generate_cases(100)
    
    print(f"Generated {len(cases)} cases with negative discriminant.")
    print("=" * 70)
    
    progress = [0]  # mutable so the thread can read it
    total = len(cases)
    done_event = threading.Event()

    def progress_printer():
        while not done_event.is_set():
            done_event.wait(timeout=5)
            if not done_event.is_set():
                pct = progress[0] / total * 100
                print(f"  ... progress: {progress[0]}/{total} ({pct:.0f}%)", flush=True)

    t = threading.Thread(target=progress_printer, daemon=True)
    t.start()

    failures = []
    for idx, (c1, c2) in enumerate(cases):
        disc = 4 * c2 - 2 * c1[0] * c1[1]
        found, output = run_check(c1, c2)
        progress[0] = idx + 1
        if found:
            print(f"  [{idx+1:3d}/{total}] c1=({c1[0]:2d},{c1[1]:2d}), c2={c2:3d}, "
                  f"disc={disc:4d}  -> FAIL (found solution!)", flush=True)
            failures.append((c1, c2, disc, output))
    
    done_event.set()
    t.join()

    print("=" * 70)
    if failures:
        print(f"\nFAILED: {len(failures)} cases had non-empty solution sets!")
        for (c1, c2, disc, output) in failures:
            print(f"  c1={c1}, c2={c2}, disc={disc}")
            for line in output.strip().split('\n')[:5]:
                print(f"    {line}")
    else:
        print(f"\nAll {total} cases passed: no bundles found (as expected).")


if __name__ == "__main__":
    main()
