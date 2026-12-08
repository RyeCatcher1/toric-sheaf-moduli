"""
count_solutions.py — Cuenta soluciones de:

  ab + ac + bc - (a+b+c)²/4 = c2

donde a, b, c son enteros positivos y a+b+c es par.

Opcionalmente filtra por la condición de estabilidad:
  2·max(a,b,c) < a+b+c

Uso:
  python count_solutions.py
  python count_solutions.py --max-c2 10
"""

from __future__ import annotations
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import argparse


def count_for_c2(target_c2: int, max_val: int = 100, require_stable: bool = False,
                 parity: str = "even"):
    """Cuenta soluciones (a,b,c) con a,b,c > 0, f(a,b,c)=target_c2.
    
    f(a,b,c) = ab + ac + bc - (a+b+c)²/4
    
    parity: "even" → a+b+c par, "odd" → a+b+c impar
    (para impar, (a+b+c)²/4 no es entero, así que f tampoco — usamos
     la fórmula como racional y comparamos con target_c2 como Fraction)
    
    Si require_stable=True, además exige 2·max(a,b,c) < a+b+c.
    
    Retorna (count, solutions_list).
    """
    solutions = []
    target = target_c2
    
    for a in range(1, max_val + 1):
        for b in range(1, max_val + 1):
            for c in range(1, max_val + 1):
                s = a + b + c
                
                if parity == "even" and s % 2 != 0:
                    continue
                if parity == "odd" and s % 2 != 1:
                    continue
                
                # f = ab + ac + bc - s²/4       (s even)
                # f = ab + ac + bc - (s²-1)/4   (s odd)
                if s % 2 == 0:
                    f = a*b + a*c + b*c - s*s // 4
                else:
                    f = a*b + a*c + b*c - (s*s - 1) // 4
                
                if f != target_c2:
                    continue
                
                if require_stable:
                    if 2 * max(a, b, c) >= s:
                        continue
                
                solutions.append((a, b, c))
    
    return len(solutions), solutions


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-c2", type=int, default=10,
                        help="Calcular para c2 = 1, 2, ..., max-c2")
    parser.add_argument("--max-val", type=int, default=50,
                        help="Valor máximo para a, b, c")
    parser.add_argument("--show-solutions", action="store_true",
                        help="Mostrar las soluciones explícitas")
    args = parser.parse_args()

    # --- Tabla 1: a+b+c par ---
    print("\n=== TABLA 1: a+b+c PAR (c1=0) ===\n")
    print(f"{'c2':>4} | {'disc':>5} | {'#sol (todas)':>12} | {'#sol (estable)':>14} | {'soluciones estables'}")
    print("-" * 80)

    for c2 in range(-args.max_c2, args.max_c2 + 1):
        n_all, sols_all = count_for_c2(c2, args.max_val, require_stable=False, parity="even")
        n_stable, sols_stable = count_for_c2(c2, args.max_val, require_stable=True, parity="even")
        disc = 4 * c2
        
        if args.show_solutions and sols_stable:
            sols_str = ", ".join(f"({a},{b},{c})" for a,b,c in sols_stable[:10])
            if len(sols_stable) > 10:
                sols_str += f" ... (+{len(sols_stable)-10} más)"
        else:
            sols_str = ""
        
        print(f"{c2:>4} | {disc:>5} | {n_all:>12} | {n_stable:>14} | {sols_str}")

    # --- Tabla 2: a+b+c impar ---
    print("\n=== TABLA 2: a+b+c IMPAR (c1=1) ===\n")
    print(f"{'c2':>4} | {'disc':>5} | {'#sol (todas)':>12} | {'#sol (estable)':>14} | {'soluciones estables'}")
    print("-" * 80)

    for c2 in range(-args.max_c2, args.max_c2 + 1):
        n_all, sols_all = count_for_c2(c2, args.max_val, require_stable=False, parity="odd")
        n_stable, sols_stable = count_for_c2(c2, args.max_val, require_stable=True, parity="odd")
        disc = 4 * c2 - 1
        
        if args.show_solutions and sols_stable:
            sols_str = ", ".join(f"({a},{b},{c})" for a,b,c in sols_stable[:10])
            if len(sols_stable) > 10:
                sols_str += f" ... (+{len(sols_stable)-10} más)"
        else:
            sols_str = ""
        
        print(f"{c2:>4} | {disc:>5} | {n_all:>12} | {n_stable:>14} | {sols_str}")


if __name__ == "__main__":
    main()
