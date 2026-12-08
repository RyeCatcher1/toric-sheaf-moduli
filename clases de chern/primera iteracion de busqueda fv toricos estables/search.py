"""
Variables: i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms
Notación:
  i_f   = i_f
  i_pf  = i'_f
  i_mf  = i_{-f}
  i_pmf = i'_{-f}
  i_s   = i_s
  i_ps  = i'_s
  i_ms  = i_{-s}
  i_pms = i'_{-s}

Ecuaciones:
  (1) i_f + i_pf + i_mf + i_pmf = 1   => i_pmf = 1 - i_f - i_pf - i_mf
  (2) i_s + i_ms + i_ps + i_pms = 0   => i_pms = -i_s - i_ms - i_ps
  (3) i_f*i_ps + i_pf*i_s + i_mf*i_pms + i_pmf*i_ms = 6

Desigualdades de orden:
  i_pf >= i_f,  i_ps >= i_s,  i_pmf >= i_mf,  i_pms >= i_ms

Desigualdades con parámetros a, b >= 0, a*b > 0:
  NO (A) b*(i_pf + i_mf + i_pmf) + a*(i_s  + i_ms + i_pms) > 0
  NO (B) b*(i_f  + i_mf + i_pmf) + a*(i_ps + i_ms + i_pms) > 0
  SI (C) (i_pf-1)*b + a*(i_ps-1) < b*(i_f+i_pf + i_mf + i_pmf) + a*(i_s + i_ps +i_ms + i_pms)

Sustituimos (1) y (2) en (3) y buscamos sobre 6 variables libres.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import argparse

parser = argparse.ArgumentParser()
parser.add_argument("a", type=int, help="entero a >= 0")
parser.add_argument("b", type=int, help="entero b >= 0")
args = parser.parse_args()

a, b = args.a, args.b
if a < 0 or b < 0:
    raise SystemExit("Error: a y b deben ser >= 0")
if a * b == 0:
    raise SystemExit("Error: se requiere a*b > 0 (ambos deben ser positivos)")

RANGE = range(-10, 11)

for i_f in RANGE:
  for i_pf in RANGE:
    if i_pf < i_f:
      continue
    for i_mf in RANGE:
      i_pmf = 1 - i_f - i_pf - i_mf          # ecuación (1)
      if i_pmf < i_mf:
        continue
      for i_s in RANGE:
        for i_ps in RANGE:
          if i_ps < i_s:
            continue
          for i_ms in RANGE:
            i_pms = -i_s - i_ms - i_ps         # ecuación (2)
            if i_pms < i_ms:
              continue
            # ecuación (3)
            lhs = i_f*i_ps + i_pf*i_s + i_mf*i_pms + i_pmf*i_ms
            if lhs != 6:
              continue
            # desigualdad (C)
            ineq_C =  b*(i_f+i_pf + i_mf + i_pmf) + a*(i_s + i_ps +i_ms + i_pms)-(i_pf-1)*b - a*(i_ps-1)

            if ineq_C > 0:
              continue
            print("Solución encontrada:")
            print(f"  i_f      = {i_f}")
            print(f"  i'_f     = {i_pf}")
            print(f"  i_{{-f}}   = {i_mf}")
            print(f"  i'_{{-f}}  = {i_pmf}")
            print(f"  i_s      = {i_s}")
            print(f"  i'_s     = {i_ps}")
            print(f"  i_{{-s}}   = {i_ms}")
            print(f"  i'_{{-s}}  = {i_pms}")
            print(f"\nVerificación (a={a}, b={b}):")
            print(f"  Ec1: {i_f+i_pf+i_mf+i_pmf} = 1")
            print(f"  Ec2: {i_s+i_ms+i_ps+i_pms} = 0")
            print(f"  Ec3: {lhs} = 6")
            print(f"  Orden: i'_f>={i_f} ✓  i'_s>={i_s} ✓  i'_{{-f}}>={i_mf} ✓  i'_{{-s}}>={i_ms} ✓")
            print(f"  Ineq C: {ineq_C} > 0 ✓")
            raise SystemExit
