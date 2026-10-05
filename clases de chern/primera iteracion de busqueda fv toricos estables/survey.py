"""
Survey script: enumerate many choices of (a, b, c1, c2) and check whether
check_destabilizing.py finds a non-empty solution set (range=3).

Results are stored in survey_results.csv. On each run, the CSV is loaded,
already-computed cases are skipped, new results are appended, and the file
is written back.

CSV columns: a, b, c1_h1, c1_h2, c2, discriminant, has_solution
"""

import subprocess
import sys
import os
import csv
import time
import threading
from itertools import product as iprod

CSV_FILE = "survey_results.csv"
FIELDNAMES = ["a", "b", "c1_h1", "c1_h2", "c2", "discriminant", "has_solution"]


def load_csv():
    """Load existing results from CSV. Returns dict of (a,b,c1_h1,c1_h2,c2) -> row."""
    results = {}
    if not os.path.exists(CSV_FILE):
        return results
    with open(CSV_FILE, "r", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            key = (int(row["a"]), int(row["b"]),
                   int(row["c1_h1"]), int(row["c1_h2"]), int(row["c2"]))
            results[key] = row
    return results


def save_csv(results):
    """Write all results to CSV."""
    with open(CSV_FILE, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        writer.writeheader()
        for key in sorted(results.keys()):
            writer.writerow(results[key])


def run_check(a_h, b_h, c1_h1, c1_h2, c2):
    """Run check_destabilizing.py and return whether any solution was found."""
    cmd = [
        sys.executable, "check_destabilizing.py",
        str(a_h), str(b_h),
        "--range", "3",
        "--c1", str(c1_h1), str(c1_h2),
        "--c2", str(c2),
        "--max-results", "1"
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    output = result.stdout + result.stderr
    return "FOUND" in output


def generate_cases():
    """Generate a large list of (a, b, c1_h1, c1_h2, c2) to check."""
    cases = []
    # a, b in 1..5 (ample divisor coefficients)
    # c1 components in -3..3
    # c2 in -5..10
    for a_h in range(1, 6):
        for b_h in range(1, 6):
            for c1_h1 in range(-3, 4):
                for c1_h2 in range(-3, 4):
                    for c2 in range(-5, 11):
                        cases.append((a_h, b_h, c1_h1, c1_h2, c2))
    return cases


def main():
    results = load_csv()
    print(f"Loaded {len(results)} existing results from {CSV_FILE}")

    all_cases = generate_cases()
    # Filter out already computed
    todo = [c for c in all_cases if c not in results]
    print(f"Total cases: {len(all_cases)}, new to compute: {len(todo)}")

    if not todo:
        print("Nothing to do.")
        return

    progress = [0]
    total = len(todo)
    done_event = threading.Event()

    def progress_printer():
        while not done_event.is_set():
            done_event.wait(timeout=5)
            if not done_event.is_set():
                pct = progress[0] / total * 100
                print(f"  ... progress: {progress[0]}/{total} ({pct:.1f}%)", flush=True)

    t = threading.Thread(target=progress_printer, daemon=True)
    t.start()

    new_count = 0
    try:
        for idx, (a_h, b_h, c1_h1, c1_h2, c2) in enumerate(todo):
            disc = 4 * c2 - 2 * c1_h1 * c1_h2
            has_sol = run_check(a_h, b_h, c1_h1, c1_h2, c2)
            row = {
                "a": a_h, "b": b_h,
                "c1_h1": c1_h1, "c1_h2": c1_h2, "c2": c2,
                "discriminant": disc,
                "has_solution": 1 if has_sol else 0
            }
            results[(a_h, b_h, c1_h1, c1_h2, c2)] = row
            progress[0] = idx + 1
            new_count += 1
    except KeyboardInterrupt:
        print(f"\nInterrupted after {new_count} new results.")
    finally:
        done_event.set()
        t.join()
        save_csv(results)
        print(f"Saved {len(results)} total results to {CSV_FILE}")


if __name__ == "__main__":
    main()
