"""
verify_bb_all.py -- run verify_bb.run() over every case we have validated,
and print one summary table: test verdicts, the census of component shapes,
and whether any component is genuinely NOT a product of P^1's.

    python verify_bb_all.py
"""
import io
import os
import sys
from contextlib import redirect_stdout
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import verify_bb
from verify_bb import _blocks, _fmt, _pal
from polygon_space import polygon_poincare

P2 = [(1, 0), (0, 1), (-1, -1)]
DP7 = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]

CASES = [
    ("P2   c1=-1 c2=2", P2,  [1],       [-1],        2, 3),
    ("P2   c1=-1 c2=3", P2,  [1],       [-1],        3, 3),
    ("dP7  c1=-2,-1,2 c2=-1", DP7, [2, 3, 2], [-2, -1, 2], -1, 3),
    ("dP7  c1=-2,-1,2 c2=0",  DP7, [2, 3, 2], [-2, -1, 2],  0, 3),
    ("dP7  c1=-2,-1,2 c2=1",  DP7, [2, 3, 2], [-2, -1, 2],  1, 3),
]


def main():
    rows = []
    for name, rays, H, c1, c2, md in CASES:
        buf = io.StringIO()
        try:
            with redirect_stdout(buf):
                ok, P = verify_bb.run(rays, H, c1, c2, md, n_lambda=25, verbose=True)
        except Exception as exc:                        # noqa: BLE001
            rows.append((name, f"ERROR {exc}", "", "", ""))
            continue
        txt = buf.getvalue()
        allok = all(g for g, _ in ok.values())
        fails = [k for k, (g, _) in ok.items() if not g]
        census = [l.strip() for l in txt.splitlines() if l.strip().startswith("b=")]
        nonprod = [l.strip() for l in txt.splitlines()
                   if "NOT a product of lines" in l]
        rows.append((name, "PASS" if allok else "FAIL " + ";".join(fails),
                     _fmt(P), _pal(P), census, nonprod))

    print("=" * 78)
    for r in rows:
        if len(r) == 5:
            print(f"{r[0]:<26} {r[1]}")
            continue
        name, verdict, pt, pal, census, nonprod = r
        print(f"\n{name}")
        print(f"   tests      : {verdict}")
        print(f"   P_t        : {pt}")
        print(f"   palindromic: {pal}")
        for c in census:
            print(f"   {c}")
        for c in nonprod:
            print(f"   *** {c}")
    print("=" * 78)


if __name__ == "__main__":
    main()
