"""
compute_ext1_char.py — Compute the character of Ext^1(E,E) for toric
vector bundles on P^2 using Klyachko's formula (40) via sympy.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


from sympy import symbols, expand, cancel

s, t = symbols('s t')


def ext1_char_p2(E_ab, E_bc, E_ca):
    """Compute ch(Ext^1(E,E)) from fibre representations at the 3 fixed points."""
    Ebar_ab = E_ab.subs({s: 1/s, t: 1/t})
    Ebar_bc = E_bc.subs({s: 1/s, t: 1/t})
    Ebar_ca = E_ca.subs({s: 1/s, t: 1/t})

    denom_ab = (1 - 1/(s*t)) * (1 - 1/t)
    denom_bc = (1 - s) * (1 - s*t)
    denom_ca = (1 - t) * (1 - 1/s)

    ch = 1 - E_ab * Ebar_ab / denom_ab \
           - E_bc * Ebar_bc / denom_bc \
           - E_ca * Ebar_ca / denom_ca

    return cancel(ch)


def main():
    print("=== TP^2 (c1=3H, c2=3) ===")
    E_ab = s*t + t
    E_bc = 1/s + 1/(s*t)
    E_ca = 1/t + s
    ch = ext1_char_p2(E_ab, E_bc, E_ca)
    print(f"ch(Ext^1) = {ch}")
    print()

    print("=== Null-correlation bundle (c1=0, c2=3) ===")
    # Bifiltrations: m(-1,1)=1, m(1,-1)=1 at each cone (all lines distinct)
    # E(x_ab) = (w_a/w_c)^{-1}*(w_b/w_c)^1 + (w_a/w_c)^1*(w_b/w_c)^{-1} = 1/s + s
    E_ab_nc = 1/s + s
    # E(x_bc) = (w_b/w_a)^{-1}*(w_c/w_a)^1 + (w_b/w_a)^1*(w_c/w_a)^{-1} = 1/t + t
    E_bc_nc = 1/t + t
    # E(x_ca) = (w_c/w_b)^{-1}*(w_a/w_b)^1 + (w_c/w_b)^1*(w_a/w_b)^{-1} = st + 1/(st)
    E_ca_nc = s*t + 1/(s*t)

    print(f"E(x_ab) = {E_ab_nc}")
    print(f"E(x_bc) = {E_bc_nc}")
    print(f"E(x_ca) = {E_ca_nc}")
    print()

    ch_nc = ext1_char_p2(E_ab_nc, E_bc_nc, E_ca_nc)
    ch_nc_exp = expand(ch_nc)
    print(f"ch(Ext^1) = {ch_nc_exp}")
    print()

    dim_nc = ch_nc_exp.subs({s: 1, t: 1})
    print(f"dim Ext^1 = {dim_nc}")
    print(f"(Expected: 4*3 - 0 - 3 = 9)")


if __name__ == "__main__":
    main()
