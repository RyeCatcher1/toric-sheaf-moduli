"""
polygon_smoothness.py -- las componentes fijas positivo-dimensionales de
M(r=2,c1,c2) son SIEMPRE espacios de poligonos LISOS.  Con demostracion y
verificacion sobre casos reales.

POR QUE IMPORTA.  El espacio de poligonos F_w = (P^1)^n //_w PGL_2 es liso
exactamente cuando los pesos son GENERICOS, o sea cuando NINGUN subconjunto
pesa exactamente W/2.  Si algun I cumple 2 w(I) = W hay semiestables
estrictos, el cociente GIT tiene singularidades, y las formulas de Betti
(Klyachko 2.2.4, Farber-Schutz, conteo de puntos) NO aplican.  Asi que hace
falta saber si eso puede pasar en nuestro problema.

LA DEMOSTRACION.  Los pesos de un bloque son  w_blk = sum_{i en blk} (H.D_i)
Delta_i, luego el peso total sobre todos los rayos activos es

    W  =  sum_i (H.D_i) Delta_i .

De la descripcion de c_1 en terminos de las A_i y las Delta_i,

    c_1 = - sum_i (2 A_i + Delta_i) D_i ,

se obtiene, intersecando con H,

    c_1.H  =  -2 sum_i A_i (D_i.H)  -  sum_i Delta_i (D_i.H) ,

o sea

    W  =  sum_i Delta_i (H.D_i)  =  -c_1.H  -  2 sum_i A_i (H.D_i)
       ==  c_1.H   (mod 2) .

Y c_1.H es IMPAR en todo caso valido: es la condicion de finura que garantiza
que existe la hoja universal (y es la regla de validez que ya usamos para
filtrar casos).  Luego W es IMPAR, luego 2 w(I) = W es imposible para
subconjuntos de pesos ENTEROS, luego los pesos son genericos y F_w es LISO.

    W impar  <=>  c_1.H impar  =>  F_w liso,  SIEMPRE.

No es una suerte: es exactamente la misma paridad que ya pedimos por finura.
El control de abajo lo confirma: si se fuerza c_1.H PAR, aparecen W pares y
con ellos subconjuntos medianos, o sea componentes fijas SINGULARES.

    python polygon_smoothness.py
    python polygon_smoothness.py --max-rays 6 --budget 900 --also-even
"""
import argparse
import collections
import io
import itertools
import json
import os
import sys
import time
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def medians(w):
    """Subconjuntos con 2 w(I) = W: los que estropean la lisura."""
    n, W = len(w), sum(w)
    return [I for k in range(1, n)
            for I in itertools.combinations(range(n), k)
            if 2 * sum(w[i] for i in I) == W]


def polarizations(sd, c1, want_parity, nH, rng):
    """Varias H amples con c1.H de la paridad pedida (0 = par, 1 = impar)."""
    from exact_chambers import _to_integer, strictly_feasible
    D, M, iv, k, e = sd["D"], sd["M"], sd["iv"], sd["k"], sd["e"]
    facets = [[sum(M[j][l] * D[i][l] for l in range(k)) for j in range(k)]
              for i in range(e)]
    x = strictly_feasible(facets)
    if x is None:
        return []
    H0 = _to_integer(x)
    out = []
    for scale in (1, 2, 3, 5, 8, 13, 21):
        for _ in range(60):
            H = [scale * v + rng.randint(-scale, scale) for v in H0]
            if not all(iv(H, D[i]) > 0 for i in range(e)):
                continue
            if iv(c1, H) % 2 != want_parity:
                continue
            if H not in out:
                out.append(H)
            if len(out) >= nH:
                return out
    return out


def components(rays, H, c1, c2, md):
    """Los w_eff de cada componente fija positivo-dimensional."""
    from betti_bb import HD_of, assemble_entries
    from loci_cache import get_loci
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return None
    _P, comps, _iso, _sk = assemble_entries(loci, HD_of(rays, H))
    # comps: (d, npl, nz, nb, tuple(w_eff), how, pattern)
    return [list(c[4]) for c in comps if c[3] >= 4]


def audit_blocks(surfaces_rng, md, budget, nH, seed, dims):
    """LA HIPOTESIS DEL TEOREMA, comprobada: el total W no cambia aunque no se
    usen todos los pesos.

    El poligono no es (P^1)^{#rayos}: es (P^1)^b con b = numero de BLOQUES.
    Se "pierden" pesos de DOS maneras, y ninguna altera el total:

      (1) los rayos INACTIVOS (Delta_i = 0) se descartan.  Su peso es
          (H.D_i)*0 = 0, asi que descartarlos no cambia la suma.
      (2) los rayos activos se AGRUPAN en bloques (los que comparten posicion
          en P^1).  El peso del bloque es la SUMA de los de sus rayos, asi que
          agrupar tampoco cambia la suma.

    Luego  W = sum_bloques w_blk = sum_{activos} (H.D_i)Delta_i
             = sum_{TODOS los i} (H.D_i)Delta_i,

    que es justo la cantidad a la que se aplica W == c1.H (mod 2).  El teorema
    solo necesita el TOTAL, nunca los pesos individuales: por eso sobrevive al
    agrupamiento.

    Se comprueba ademas que ningun bloque tenga peso 0 (lo tendria un bloque de
    rayos inactivos, y estropearia la estabilidad) y que los bloques cubran
    EXACTAMENTE los rayos activos, incluido cuando n_free > 0.
    """
    import random
    from betti_bb import HD_of, n_free_of
    from betti_corrected import _blocks
    from hunt_b5_nfree import surfaces
    from loci_cache import get_loci
    from toric_cert import surface_data
    rng = random.Random(seed)

    print("")
    print("=" * 74)
    print("AUDITORIA: el total W no cambia al descartar inactivos ni al")
    print("agrupar en bloques  (la hipotesis que necesita el teorema)")
    print("=" * 74)

    cases = []
    for nm, rays in surfaces(*surfaces_rng):
        try:
            sd = quiet(surface_data, rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        for c1 in itertools.product((0, 1), repeat=k):
            if not any(c1):
                continue
            q = iv(list(c1), list(c1))
            for dim in dims:
                if (dim + 3 + q) % 4:
                    continue
                cases.append((nm, [tuple(x) for x in rays], list(c1),
                              (dim + 3 + q) // 4, sd))
    rng.shuffle(cases)

    n_pos = n_cover = n_nocover = n_wdiff = n_zero = n_nf = 0
    bad = []
    t0 = time.time()
    for idx, (nm, rays, c1, c2, sd) in enumerate(cases, 1):
        if time.time() - t0 > budget:
            print("  presupuesto agotado tras %d de %d ternas"
                  % (idx - 1, len(cases)))
            break
        for H in polarizations(sd, c1, 1, nH, rng):
            try:
                d = quiet(get_loci, rays, list(H), list(c1), c2, md,
                          verbose=False)
            except Exception:                             # noqa: BLE001
                continue
            HD = HD_of(rays, H)
            for L in d["layers"]:
                for en in L["entries"]:
                    if (en.get("n_zero") or 0) == 0:
                        continue
                    bl = _blocks(en["pattern"])
                    if not bl:
                        continue
                    blocks = [b for b in bl if b]
                    Dl = en["deltas"]
                    active = {i for i in range(len(Dl)) if Dl[i] > 0}
                    inblk = set()
                    for b in blocks:
                        inblk |= set(b)
                    w_blk = [sum(HD[i] * Dl[i] for i in b) for b in blocks]
                    W_blk = sum(w_blk)
                    W_all = sum(HD[i] * Dl[i] for i in range(len(Dl)))
                    n_pos += 1
                    if en.get("n_free", n_free_of(en)):
                        n_nf += 1
                    if inblk == active:
                        n_cover += 1
                    else:
                        n_nocover += 1
                        bad.append(("bloques != activos", nm, sorted(active),
                                    sorted(inblk)))
                    if W_blk != W_all:
                        n_wdiff += 1
                        bad.append(("W difiere", nm, W_blk, W_all))
                    if any(x == 0 for x in w_blk):
                        n_zero += 1
                        bad.append(("bloque de peso 0", nm, w_blk))
        if idx % 40 == 0:
            print("  [%d/%d ternas | %d componentes | %.0f s]"
                  % (idx, len(cases), n_pos, time.time() - t0), flush=True)

    print("")
    print("  componentes positivo-dimensionales: %d  (de ellas %d con "
          "n_free > 0)" % (n_pos, n_nf))
    print("    bloques == rayos activos exactamente : %d" % n_cover)
    print("    bloques != activos                   : %d%s"
          % (n_nocover, "" if not n_nocover else "   <<< ROMPE EL TEOREMA"))
    print("    W(bloques) != W(todos los rayos)     : %d%s"
          % (n_wdiff, "" if not n_wdiff else "   <<< ROMPE EL TEOREMA"))
    print("    algun bloque de peso 0               : %d%s"
          % (n_zero, "" if not n_zero else "   <<< ROMPE LA ESTABILIDAD"))
    for b in bad[:6]:
        print("      %s" % (b,))
    return n_pos, n_nocover + n_wdiff + n_zero


def run(parity, label, surfaces_rng, md, budget, nH, seed, dims):
    import random
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data
    rng = random.Random(seed)

    cases = []
    for nm, rays in surfaces(*surfaces_rng):
        try:
            sd = quiet(surface_data, rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        for c1 in itertools.product((0, 1), repeat=k):
            if not any(c1):
                continue
            q = iv(list(c1), list(c1))
            for dim in dims:
                if (dim + 3 + q) % 4:
                    continue
                cases.append((nm, [tuple(x) for x in rays], list(c1),
                              (dim + 3 + q) // 4, sd))
    rng.shuffle(cases)

    print("")
    print("=" * 74)
    print("%s   (c1.H %s)" % (label, "IMPAR" if parity else "PAR"))
    print("=" * 74)
    print("%d ternas (X,c1,c2) en %d..%d rayos" % (len(cases),
                                                   surfaces_rng[0],
                                                   surfaces_rng[1]))

    rows = []
    n_comp = n_odd = n_even = n_sing = 0
    parity_mismatch = []
    t0 = time.time()
    for idx, (nm, rays, c1, c2, sd) in enumerate(cases, 1):
        if time.time() - t0 > budget:
            print("  presupuesto agotado tras %d de %d ternas"
                  % (idx - 1, len(cases)))
            break
        for H in polarizations(sd, c1, parity, nH, rng):
            c1H = sd["iv"](list(c1), list(H))
            try:
                ws = components(rays, H, c1, c2, md)
            except Exception:                             # noqa: BLE001
                continue
            if not ws:
                continue
            for w in ws:
                W = sum(w)
                med = medians(w)
                n_comp += 1
                if W % 2:
                    n_odd += 1
                else:
                    n_even += 1
                if med:
                    n_sing += 1
                if (W - c1H) % 2:
                    parity_mismatch.append((nm, c1, c2, list(H), w, W, c1H))
                rows.append(dict(surface=nm, c1=c1, c2=c2, H=list(H),
                                 c1H=c1H, w=w, W=W, n=len(w),
                                 medians=len(med), singular=bool(med)))
        if idx % 25 == 0:
            print("  [%d/%d ternas | %d componentes | %.0f s]  W impar=%d  "
                  "W par=%d  SINGULARES=%d"
                  % (idx, len(cases), n_comp, time.time() - t0,
                     n_odd, n_even, n_sing), flush=True)

    print("")
    print("  componentes positivo-dimensionales examinadas: %d" % n_comp)
    print("    W impar (=> genericos => LISO)        : %d" % n_odd)
    print("    W par                                 : %d" % n_even)
    print("    con subconjunto mediano => SINGULAR   : %d" % n_sing)
    print("")
    print("  la identidad  W == c1.H (mod 2):  %s"
          % ("se cumple en las %d" % n_comp if not parity_mismatch
             else "FALLA en %d" % len(parity_mismatch)))
    for r in parity_mismatch[:5]:
        print("     %s c1=%s c2=%s H=%s  w=%s  W=%d  c1.H=%d"
              % (r[0], r[1], r[2], r[3], r[4], r[5], r[6]))
    if n_sing:
        print("")
        print("  ejemplos SINGULARES (pesos no genericos):")
        for r in [x for x in rows if x["singular"]][:6]:
            print("     %-16s c1=%s c2=%s  w=%-26s W=%d  %d medianos"
                  % (r["surface"], r["c1"], r["c2"], r["w"], r["W"],
                     r["medians"]))
    return rows, n_comp, n_sing, len(parity_mismatch)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=4)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--md", type=int, default=4)
    ap.add_argument("--nH", type=int, default=3)
    ap.add_argument("--budget", type=float, default=420.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--dims", default="2,3,4,5")
    ap.add_argument("--also-even", action="store_true", default=True)
    ap.add_argument("--no-even", dest="also_even", action="store_false")
    ap.add_argument("--out", default="polygon_smoothness.json")
    a = ap.parse_args()

    dims = [int(x) for x in a.dims.split(",")]
    rng_rays = (a.min_rays, a.max_rays)

    print("Son LISOS los espacios de poligonos que salen como componentes")
    print("fijas?  F_w es liso <=> pesos genericos <=> ningun 2w(I) = W.")
    print("Con pesos enteros eso esta garantizado si W es IMPAR, y se")
    print("demuestra que W == c1.H (mod 2).")

    n_aud, bad_aud = audit_blocks(rng_rays, a.md, a.budget, a.nH, a.seed,
                                  dims)

    rows1, nc1, ns1, pm1 = run(1, "CASOS VALIDOS: c1.H impar (finura)",
                               rng_rays, a.md, a.budget, a.nH, a.seed, dims)
    out = {"odd": rows1}
    nc2 = ns2 = pm2 = 0
    rows2 = []
    if a.also_even:
        rows2, nc2, ns2, pm2 = run(
            0, "CONTROL: c1.H PAR -- casos NO validos, solo para ver que la "
            "lisura se pierde", rng_rays, a.md, a.budget, a.nH, a.seed, dims)
        out["even"] = rows2
    json.dump(out, io.open(os.path.join(HERE, a.out), "w", encoding="utf-8"),
              indent=1)

    print("")
    print("=" * 74)
    print("CONCLUSION")
    print("=" * 74)
    print("  hipotesis (W no cambia al agrupar): %d componentes, %d fallos"
          % (n_aud, bad_aud))
    print("  c1.H IMPAR (lo que usamos): %d componentes, %d singulares, "
          "%d fallos de paridad" % (nc1, ns1, pm1))
    if a.also_even:
        print("  c1.H PAR    (control)     : %d componentes, %d singulares"
              % (nc2, ns2))
    print("")
    if ns1 == 0 and pm1 == 0 and nc1:
        print("  => en todo caso VALIDO los pesos son genericos y la")
        print("     componente fija es LISA.  Las formulas de Betti aplican.")
        if a.also_even and ns2:
            print("  => y NO es casualidad: forzando c1.H par aparecen %d"
                  % ns2)
            print("     componentes singulares.  La lisura viene de la misma")
            print("     paridad que ya pedimos por finura.")
    else:
        print("  => OJO: hay %d singulares o %d fallos de paridad en casos"
              % (ns1, pm1))
        print("     validos.  Revisar antes de fiarse de los Betti.")
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
