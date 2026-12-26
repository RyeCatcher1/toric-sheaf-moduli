"""
cmr_search.py -- busqueda de (X, H, c1, c2) con racionalidad ABIERTA: donde
Aprodu-Costa-Miro-Roig 2018 solo da racionalidad ESTABLE y el metodo de
Costa-Miro-Roig falla.

CONDICIONES
  (1) c1.H impar y M_{X,H}(2,c1,c2) != vacio, certificado por un fibrado
      equivariante mu_H-estable con c2' <= c2.
  (2) c1.F PAR para la fibra F de TODO ruling de X.
  (3) el metodo de Costa-Miro-Roig falla: para toda (-1)-curva E de X con
      c1.E par, contrayendo E se obtiene Y, y M_{Y,L}(2,c_{1,Y},c_{2,Y}) es
      vacio para toda L amplia, al mismo discriminante Delta.
  (4) Costa-Miro-Roig 1999 Thm 3.12 no aplica: no hay xi = c1 (mod 2) con
      xi^2 = -Delta y xi.K_X = Delta - 2 definiendo una pared no vacia.

ORDEN DE EVALUACION, de lo gratis a lo caro.  Es lo que hace la busqueda
viable en 8 horas.

  (2) PRIMERO, y es GRATIS: es una condicion de reticulo puro.  Los rulings de
      una superficie torica son los pares de rayos ANTIPODALES +-v, con fibra
      F = sum_rho max(<u,v_rho>,0) D_rho para u el generador primitivo de
      v^perp (verificado: F^2 = 0 y -K.F = 2).  Luego (2) dice que c1 esta en
      el NUCLEO de  Pic/2 -> F_2^r,  c1 |-> (c1.F_i), y hay 2^(rho-r) - 1
      clases no nulas.  Basta c1 en {0,1}^rho: torcer da
      M(2,c1,c2) = M(2,c1+2L, c2+L.c1+L^2).

  (1) es CASI GRATIS dado (2).  Verificamos (407/407 casos) que
          #camaras vacias = #rulings con c1.F IMPAR,
      asi que (2) implica que NINGUNA camara es vacia y M != vacio para toda
      H por encima del suelo de Bogomolov.  Aun asi se calcula un testigo
      explicito en una camara, que es lo que (1) pide.

  (3) es lo caro: por cada (-1)-curva par hay que enumerar TODAS las camaras
      de Y y comprobar vacuidad en cada una.  Se deja para el final.

  (4) necesita el enumerador de paredes, que escala ~x10-20 por unidad de rho;
      tambien al final, solo sobre los supervivientes.

ATENCION, EL CASO VACUO.  Si X no tiene NINGUNA (-1)-curva con c1.E par, la
condicion (3) se cumple vacuamente: el metodo no puede ni empezar.  Eso ocurre
en toda superficie MINIMAL (P^2, F_0, F_a con a >= 2), que no tiene ninguna
(-1)-curva.  Se reportan aparte, porque probablemente no es lo que se busca.

LA VACUIDAD EN Y ESTA DEMOSTRADA si Y tiene a lo sumo effective_bound.MAX_RAYS
rayos: se enumera hasta la cota teorica de los Delta_i (effective_bound.py).
Por encima se usa el criterio antiguo, que NO es un certificado, y el fallo es
real:
en un caso de 7 rayos max_delta = 5 y 6 dieron los MISMOS 9 loci -- lo que
cualquier criterio de "ya no cambia" declara saturado -- y max_delta = 7
destapo el decimo.  Asi que la vacuidad se reporta como "vacia hasta
max_delta = N", con N explicito, validada con b_0 = 1 y P_t palindromico: en
ese caso es evidencia fuerte, NO una demostracion.  Cada camara lleva
"demostrado": true/false en el JSON.

    python cmr_search.py --budget 28800            # 8 horas
    python cmr_search.py --max-rays 8 --require-minus-one
    python cmr_search.py --resume                  # continua del checkpoint
"""
import argparse
import collections
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from empty_chambers import rulings                            # noqa: E402

CKPT = os.path.join(HERE, "cmr_search.json")


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def fmt(s):
    s = int(s)
    return "%dh%02dm%02ds" % (s // 3600, (s % 3600) // 60, s % 60)


# ----------------------------------------------------------------- validez
def valid_betti(bet, dim):
    """b_0 = 1, P_t palindromico, y e par solo en dimension IMPAR.

    Por dualidad de Poincare b_{2i} = b_{2n-2i}, asi que e = sum b_{2i} es par
    exactamente cuando n es impar; en dim 2, e = 2 + b_2 puede ser impar
    (P^2 tiene e = 3).
    """
    if not bet:
        return False
    top = max(bet)
    if bet.get(0, 0) != 1 or top // 2 != dim:
        return False
    if any(bet.get(x, 0) != bet.get(top - x, 0) for x in bet):
        return False
    return (sum(bet.values()) % 2 == 0) if dim % 2 else True


def loci_at(rays, H, c1, c2, md):
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return loci, {}
    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    return loci, betti_dict(P_)


# ------------------------------------------------------------- contraccion
def contract_ray(rays, i):
    """Y = X con la (-1)-curva D_i contraida: se borra el rayo i."""
    return [tuple(r) for k, r in enumerate(rays) if k != i]


def divisor_coeffs(sd, c1):
    """a con c1 = sum_rho a_rho [D_rho] en Pic(X).  Cualquier preimagen sirve:
    las relaciones son div(chi^u), que van a 0 en Pic(Y) tambien, asi que la
    imagen directa esta bien definida en clases."""
    D, k, e = sd["D"], sd["k"], sd["e"]
    # D_rho para rho >= 2 es la base de Picard: D[i][j] = delta_{i-2,j}
    a = [0] * e
    for j in range(k):
        a[j + 2] = c1[j]
    chk = [0] * k
    for i in range(e):
        for j in range(k):
            chk[j] += a[i] * D[i][j]
    assert chk == list(c1), (chk, c1)
    return a


def pushforward(sd_X, c1, i, rays_Y):
    """c_{1,Y} = pi_*(c1) en la base de Picard de Y, con el control
    c_{1,Y}^2 = c1^2 + (c1.E)^2  (de c1 = pi^* c_{1,Y} - (c1.E) E, E^2 = -1)."""
    from toric_cert import surface_data
    sd_Y = surface_data(rays_Y)
    a = divisor_coeffs(sd_X, c1)
    aY = [a[k] for k in range(len(a)) if k != i]
    DY, kY, eY = sd_Y["D"], sd_Y["k"], sd_Y["e"]
    assert len(aY) == eY
    c1Y = [0] * kY
    for t in range(eY):
        for j in range(kY):
            c1Y[j] += aY[t] * DY[t][j]
    m = sd_X["iv"](c1, sd_X["D"][i])
    lhs = sd_Y["iv"](c1Y, c1Y)
    rhs = sd_X["iv"](c1, c1) + m * m
    return sd_Y, c1Y, m, (lhs == rhs), lhs


# ------------------------------------------------------------------ etapas
def witness_on_X(rays, c1, c2, md, md_max, budget):
    """(1): un H amplio con c1.H impar y un fibrado estable equivariante."""
    # (1) pide UNA H, no todas las camaras.  Enumerar camaras exige las
    # paredes, que a rho=6 cuestan ~180 s; un punto interior del cono nef por
    # LP es instantaneo (12 desigualdades en dimension rho) y basta.  Solo la
    # etapa (3) necesita TODAS las camaras, y alli rho_Y = rho - 1.
    from exact_chambers import _to_integer, strictly_feasible
    from toric_cert import surface_data
    sd = surface_data(rays)
    D, M, iv, k, e = sd["D"], sd["M"], sd["iv"], sd["k"], sd["e"]
    facets = [[sum(M[j][l] * D[i][l] for l in range(k)) for j in range(k)]
              for i in range(e)]
    x = strictly_feasible(facets)
    if x is None:
        return None, "cono nef vacio?"
    H0 = _to_integer(x)
    amp = lambda Hh: all(iv(Hh, D[i]) > 0 for i in range(e))
    Hs = []
    for sc in (1, 2, 3, 5, 8):
        base = [sc * v for v in H0]
        for j in range(k):
            for dd in (0, 1, -1, 2, -2):
                P = list(base)
                P[j] += dd
                if amp(P) and iv(list(c1), P) % 2 and P not in Hs:
                    Hs.append(P)
        if Hs:
            break
    if not Hs:
        return None, "ninguna H amplia con c1.H impar"
    t0 = time.time()
    for H in Hs:
        cur = md
        while True:
            loci, bet = loci_at(rays, H, c1, c2, cur)
            if loci:
                d = max(bet) // 2 if bet else None
                if d is not None and valid_betti(bet, d):
                    vb = [en for en in loci if en.get("d", 0) == 0] or loci
                    return dict(H=list(H), md=cur, n_loci=len(loci),
                                betti={str(x): y for x, y in bet.items()},
                                dimM=d,
                                witness=dict(A=list(vb[0].get("A") or []),
                                             deltas=list(vb[0].get("deltas")
                                                         or []),
                                             c2=vb[0].get("c2"))), ""
            if cur >= md_max or time.time() - t0 > budget:
                break
            cur += 1
    return None, "sin testigo valido hasta md=%d" % md_max


def empty_on_Y(rays_Y, c1Y, c2Y, md, md_max, budget):
    """(3): vacio en TODAS las camaras de Y, cada una con c_{1,Y}.L impar."""
    from exact_chambers import exact_chambers
    t0 = time.time()
    try:
        _w, ch = quiet(exact_chambers, rays_Y, list(c1Y), c2Y)
    except Exception as ex:                                   # noqa: BLE001
        return dict(ok=False, why="exact_chambers fallo: %s"
                    % type(ex).__name__)
    Ls = [L for _s, L in ch if L is not None]
    if len(Ls) != len(ch):
        return dict(ok=False, n_chambers=len(ch),
                    why="%d camaras sin L con c_{1,Y}.L impar: Borel no "
                        "aplica ahi" % (len(ch) - len(Ls)))
    from effective_bound import MAX_RAYS, ray_bounds
    per = []
    for L in Ls:
        if len(rays_Y) <= MAX_RAYS:
            box = ray_bounds(rays_Y, L, c1Y, c2Y)
            loci, bet = loci_at(rays_Y, L, c1Y, c2Y, box)
            if loci:
                return dict(ok=False, n_chambers=len(Ls),
                            why="NO vacia en L=%s (cota N=%d, %d loci)"
                                % (L, max(box), len(loci)))
            per.append(dict(L=list(L), md_vacio_hasta=max(box), agotado=False,
                            demostrado=True))
            continue
        cur = md
        while True:
            loci, bet = loci_at(rays_Y, L, c1Y, c2Y, cur)
            if loci:
                return dict(ok=False, n_chambers=len(Ls),
                            why="NO vacia en L=%s (md=%d, %d loci)"
                                % (L, cur, len(loci)))
            if cur >= md_max or time.time() - t0 > budget:
                break
            cur += 1
        per.append(dict(L=list(L), md_vacio_hasta=cur,
                        agotado=cur < md_max, demostrado=False))
    return dict(ok=True, n_chambers=len(Ls), chambers=per,
                md_max_usado=max(p["md_vacio_hasta"] for p in per),
                demostrado=all(p["demostrado"] for p in per))


def thm312(rays, c1, c2, budget):
    """(4): hay xi = c1 (2) con xi^2 = -Delta y xi.K_X = Delta - 2 en una
    pared no vacia?  Se reutiliza el enumerador exhaustivo de paredes, que ya
    impone (W1), (W2) y (W3); se filtra por las dos igualdades."""
    from numerical_walls_v2 import enumerate_walls_fast, surface_from_QD
    from toric_cert import surface_data
    sd = surface_data(rays)
    surf = surface_from_QD(sd["rays"], sd["M"], sd["D"])
    disc = 4 * c2 - sd["iv"](c1, c1)
    t0 = time.time()
    try:
        xis = quiet(enumerate_walls_fast, surf, 2, list(c1), c2)
    except Exception as ex:                                   # noqa: BLE001
        return dict(decidido=False, why=type(ex).__name__)
    hits = []
    K = surf.K
    for xi in xis:
        if surf.sq(list(xi)) != -disc:
            continue
        if surf.dot(list(xi), K) != disc - 2:
            continue
        hits.append(list(xi))
    return dict(decidido=True, delta=disc, n_paredes=len(xis),
                aplica=bool(hits), xis=hits[:6],
                seconds=round(time.time() - t0, 1))


# ------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=4)
    ap.add_argument("--max-rays", type=int, default=8)
    ap.add_argument("--delta-max", type=int, default=15)
    ap.add_argument("--md", type=int, default=3)
    ap.add_argument("--md-max", type=int, default=6)
    ap.add_argument("--budget", type=float, default=28800.0, help="8 h")
    ap.add_argument("--per-case", type=float, default=240.0)
    ap.add_argument("--require-minus-one", action="store_true",
                    help="exigir que X TENGA una (-1)-curva par (si no, (3) "
                         "se cumple vacuamente)")
    ap.add_argument("--resume", action="store_true")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                         # noqa: BLE001
        pass
    T0 = time.time()

    from hunt_b5_nfree import surfaces
    from toric_cert import selfints, surface_data

    # ---------------- ETAPA (2): nucleo, gratis ----------------
    print("=" * 76)
    print("ETAPA (2)  c1.F par para todo ruling  -- condicion de reticulo")
    cand = []
    for nm, rays in surfaces(a.min_rays, a.max_rays):
        try:
            sd = surface_data(rays)
            si = selfints(rays)
        except Exception:                                     # noqa: BLE001
            continue
        if si is None:
            continue
        k, iv = sd["k"], sd["iv"]
        rs = rulings(sd)
        rr = [tuple(x) for x in rays]
        m1 = [i for i, s in enumerate(si) if s == -1]
        for c1 in product((0, 1), repeat=k):
            if not any(c1):
                continue                      # c1.H siempre par: sin Borel
            if any(iv(list(c1), r["F"]) % 2 for r in rs):
                continue                      # algun ruling impar: (2) falla
            c1sq = iv(list(c1), list(c1))
            even_m1 = [i for i in m1 if iv(list(c1), sd["D"][i]) % 2 == 0]
            if a.require_minus_one and not even_m1:
                continue
            for dim in range(0, a.delta_max - 2):
                delta = dim + 3
                if (delta + c1sq) % 4:
                    continue
                c2 = (delta + c1sq) // 4
                cand.append(dict(surface=nm, rays=[list(x) for x in rr],
                                 rho=k, selfint=si, c1=list(c1), c1sq=c1sq,
                                 c2=c2, delta=delta, dimM=dim,
                                 n_rulings=len(rs), minus_one=m1,
                                 even_minus_one=even_m1,
                                 vacuo=not even_m1))
    vac = [c for c in cand if c["vacuo"]]
    print("  %d candidatos (X,c1,c2).  De ellos %d con (3) VACUA (X sin "
          "(-1)-curva par: minimal o c1 impar en todas)"
          % (len(cand), len(vac)))
    print("  %d con al menos una (-1)-curva par -> (3) hay que probarla"
          % (len(cand) - len(vac)))
    cand.sort(key=lambda c: (c["vacuo"], c["rho"], c["delta"]))
    print("")

    done = {}
    if a.resume and os.path.exists(CKPT):
        for r in json.load(io.open(CKPT, encoding="utf-8")):
            done[json.dumps([r["rays"], r["c1"], r["c2"]])] = r
        print("  reanudando: %d ya evaluados" % len(done))

    rows, hits = list(done.values()), []
    for n, c in enumerate(cand, 1):
        key = json.dumps([c["rays"], c["c1"], c["c2"]])
        if key in done:
            continue
        el = time.time() - T0
        if el > a.budget:
            print("  presupuesto agotado tras %d de %d" % (n - 1, len(cand)))
            break
        if n % 5 == 0 or n == 1:
            print("  [%d/%d | %s de %s | hits=%d]  %s rho=%d c1=%s c2=%d "
                  "Delta=%d" % (n, len(cand), fmt(el), fmt(a.budget),
                                len(hits), c["surface"], c["rho"], c["c1"],
                                c["c2"], c["delta"]), flush=True)
        rays = [tuple(x) for x in c["rays"]]
        sd = surface_data(rays)
        tcase = time.time()

        # -------- (1) testigo --------
        w, why = witness_on_X(rays, c["c1"], c["c2"], a.md, a.md_max,
                              a.per_case * 0.4)
        c["etapa1"] = w or dict(why=why)
        if not w:
            rows.append(c)
            continue

        # -------- (3) vacuidad en cada Y --------
        c["etapa3"] = []
        ok3 = True
        for i in c["even_minus_one"]:
            if time.time() - tcase > a.per_case:
                c["etapa3"].append(dict(ray=i, ok=False,
                                        why="presupuesto por caso agotado"))
                ok3 = False
                break
            rays_Y = contract_ray(rays, i)
            if len(rays_Y) < 3:
                continue
            try:
                sd_Y, c1Y, m, idok, c1Ysq = pushforward(sd, c["c1"], i,
                                                        rays_Y)
            except Exception as ex:                           # noqa: BLE001
                c["etapa3"].append(dict(ray=i, ok=False,
                                        why="pushforward: %s"
                                            % type(ex).__name__))
                ok3 = False
                continue
            rec = dict(ray=i, rays_Y=[list(x) for x in rays_Y], c1Y=c1Y,
                       c1Y_sq=c1Ysq, c1_dot_E=m,
                       identidad_c1Y2=idok)
            if not idok:
                rec.update(ok=False, why="falla c1Y^2 = c1^2 + (c1.E)^2")
                ok3 = False
                c["etapa3"].append(rec)
                continue
            if (c["delta"] + c1Ysq) % 4:
                rec.update(ok=False,
                           why="Delta=%d no realizable en Y: "
                               "Delta + c1Y^2 no divisible por 4"
                               % c["delta"])
                ok3 = False
                c["etapa3"].append(rec)
                continue
            c2Y = (c["delta"] + c1Ysq) // 4
            rec["c2Y"] = c2Y
            if all(x % 2 == 0 for x in c1Y):
                rec.update(ok=False,
                           why="c_{1,Y} = 0 mod 2: no hay L con c_{1,Y}.L "
                               "impar, Borel no aplica")
                ok3 = False
                c["etapa3"].append(rec)
                continue
            e3 = empty_on_Y(rays_Y, c1Y, c2Y, a.md, a.md_max,
                            a.per_case * 0.5)
            rec.update(e3)
            c["etapa3"].append(rec)
            ok3 &= bool(e3.get("ok"))
        c["cond3"] = ok3 if c["even_minus_one"] else "VACUA"

        # -------- (4) Thm 3.12 --------
        if ok3 or c["cond3"] == "VACUA":
            c["etapa4"] = thm312(rays, c["c1"], c["c2"],
                                 a.per_case * 0.3)
            if c["etapa4"].get("decidido") and not c["etapa4"].get("aplica"):
                c["VEREDICTO"] = "CANDIDATO"
                hits.append(c)
                print("")
                print("  *** CANDIDATO ***  %s rayos=%s" % (c["surface"],
                                                            c["rays"]))
                print("      c1=%s c2=%d Delta=%d dim M=%d  H=%s"
                      % (c["c1"], c["c2"], c["delta"], c["dimM"],
                         w["H"]))
                print("      cond(3) = %s   (-1)-curvas pares = %s"
                      % (c["cond3"], c["even_minus_one"]))
                print("      Thm 3.12 no aplica (%d paredes revisadas)"
                      % c["etapa4"].get("n_paredes", -1), flush=True)
            else:
                c["VEREDICTO"] = ("Thm 3.12 APLICA"
                                  if c["etapa4"].get("aplica")
                                  else "Thm 3.12 indeciso")
        else:
            c["VEREDICTO"] = "cond(3) falla"
        rows.append(c)
        if len(rows) % 10 == 0:
            json.dump(rows, io.open(CKPT, "w", encoding="utf-8"), indent=1)

    json.dump(rows, io.open(CKPT, "w", encoding="utf-8"), indent=1)
    print("")
    print("=" * 76)
    print("evaluados %d en %s" % (len(rows), fmt(time.time() - T0)))
    print("")
    for v, cc in collections.Counter(r.get("VEREDICTO", "sin evaluar")
                                     for r in rows).most_common():
        print("  %-28s %d" % (v, cc))
    H = [r for r in rows if r.get("VEREDICTO") == "CANDIDATO"]
    print("")
    print("CANDIDATOS: %d" % len(H))
    for r in H:
        print("  %-10s rayos=%s" % (r["surface"], r["rays"]))
        print("      c1=%s c2=%d Delta=%d dim=%d  cond(3)=%s"
              % (r["c1"], r["c2"], r["delta"], r["dimM"], r["cond3"]))
        for e in (r.get("etapa3") or []):
            print("      Y (contraer rayo %s): c1Y=%s c2Y=%s  vacia hasta "
                  "md=%s en %s camaras (%s)"
                  % (e.get("ray"), e.get("c1Y"), e.get("c2Y"),
                     e.get("md_max_usado"), e.get("n_chambers"),
                     "demostrado" if e.get("demostrado") else
                     "SIN demostrar"))
    print("")
    print("RECORDATORIO: 'demostrado' = se alcanzo la cota teorica de los")
    print("Delta_i (effective_bound.py); 'SIN demostrar' = solo hasta ese md.")
    print("-> %s" % CKPT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
