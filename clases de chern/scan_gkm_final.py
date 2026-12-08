"""
scan_gkm_final.py -- ¿queda algún grafo GKM indeterminado usando TODO?

Aplica los dos filtros conocidos a cada cámara ambigua:

  (A) TRANSFERENCIA ENTRE CÁMARAS  [gkm_chamber_transfer.py]
      Las aristas que unen dos haces estables en dos cámaras a la vez son el
      MISMO conjunto en ambas.  Si B es ambigua, su grafo verdadero es una de
      sus completions, así que la restricción es una disyunción.

  (B) SIMETRÍA DE LA SUPERFICIE    [explore_unresolved_case.py]
      sigma = (twist por L) o g*  es un automorfismo de M_H(c1,c2) cuando
      g in Aut(abanico) manda H a la misma cámara, g*c1 = c1 mod 2 con
      L := (c1 - g*c1)/2 entero, y el twist preserva c2.  sigma es
      equivariante para el automorfismo de T inducido por g, luego el grafo
      verdadero es invariante bajo la permutación de vértices inducida.

Un caso queda REALMENTE indeterminado si tras (A) e (B) sobreviven dos o más
completions con multiconjuntos de K_M.C distintos: entonces ni siquiera se
sabe si M es Fano.

Detalle de implementación de (B): el twist desplaza A_rho por los coeficientes
de un representante tórico de L (y A está definido módulo el twist por
caracteres, que se absorbe normalizando A_0 = A_1 = 0).  El signo del
desplazamiento depende del convenio de la filtración, así que se prueban los
dos y se exige que UNO funcione para los ocho vértices a la vez; si ninguno
lo hace, esa g se descarta y se cuenta como no utilizable.

    python scan_gkm_final.py --surfaces dP6,dP7 --max-dim 4
    python scan_gkm_final.py --surfaces blowups --min-rays 5 --max-rays 6
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import argparse
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from betti_general import build_fan_from_rays, normalize_rays
from hunt_b5_nfree import surfaces as blowup_surfaces
from exact_chambers import exact_chambers
from search_gkm_fano import SURFACES


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def fan_automorphisms(rays):
    """Matrices de GL_2(Z) que permutan los rayos."""
    out, seen = [], set()
    for a, b, c, d in product(range(-3, 4), repeat=4):
        if a * d - b * c not in (1, -1):
            continue
        perm, ok = [], True
        for (x, y) in rays:
            img = (a * x + b * y, c * x + d * y)
            if img not in rays:
                ok = False
                break
            perm.append(rays.index(img))
        if ok and sorted(perm) == list(range(len(rays))) and tuple(perm) not in seen:
            seen.add(tuple(perm))
            out.append(((a, b, c, d), tuple(perm)))
    return out


def chamber(rays, H, c1, c2, max_delta):
    """Puntos fijos (claves intrínsecas) y las completions."""
    from loci_cache import get_loci
    d = quiet(get_loci, rays, H, c1, c2, max_delta, verbose=False)
    fps, keys = [], []
    for layer in d["layers"]:
        for ent in layer["entries"]:
            wts = []
            for w, mult in (ent.get("ext1_weights") or {}).items():
                if mult > 0:
                    wts.extend([tuple(int(x) for x in w)] * mult)
            fps.append(gkm_kx.FixedPoint(f"d{layer['d']}.{len(fps)}", wts))
            keys.append((layer["d"], tuple(ent["A"]), tuple(ent["deltas"]),
                         str(ent["pattern"])))
    if not fps:
        return None
    if not gkm_kx.check_finitely_many_fixed_points(fps)[0]:
        return None
    if not gkm_kx.check_pairwise_independent(fps)[0]:
        return None
    res = quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    comps = res.get("completions") or []
    if not comps or res.get("too_many_completions"):
        return None
    edge_sets = [{frozenset((keys[i], keys[j]))
                  for (i, j) in (e["pair"] for e in c["edges"])} for c in comps]
    kcs = [tuple(sorted((str(k), v) for k, v in c["KC_multiset"].items()))
           for c in comps]
    return dict(keys=keys, keyset=set(keys), edge_sets=edge_sets, kcs=kcs,
                n_fixed=len(fps), unique=bool(res["unique"]), dim=d["exp_dim"])


def chamber_survivors(A, others):
    alive, used = list(range(len(A["edge_sets"]))), 0
    for B in others:
        shared = A["keyset"] & B["keyset"]
        if len(shared) < 2:
            continue
        bsets = {frozenset(e for e in es if all(x in shared for x in e))
                 for es in B["edge_sets"]}
        if len(bsets) == 1 and not next(iter(bsets)):
            continue
        new = [n for n in alive
               if frozenset(e for e in A["edge_sets"][n]
                            if all(x in shared for x in e)) in bsets]
        if len(new) < len(alive):
            used += 1
        alive = new
        if len(alive) <= 1:
            break
    return alive, used


def symmetry_perms(rays, H, c1, c2, A, chambers, max_delta):
    """Permutaciones de vértices inducidas por las simetrías utilizables."""
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    nrays, k = len(rays), len(fan.pic_basis)
    nrays_ = normalize_rays([tuple(r) for r in rays])

    def iv(x, y):
        return sum(Fraction(x[p]) * y[q] * int_matrix[p][q]
                   for p in range(k) for q in range(k))

    def push(cls, perm):
        out = [0] * k
        for j in range(k):
            src = D_in_basis[perm[j + 2]]
            for t in range(k):
                out[t] += cls[j] * src[t]
        return out

    def norm_A(A_):
        """A está definido módulo A_rho -> A_rho + <m, v_rho>; el abanico
        normalizado empieza con e1, e2, así que se fija A_0 = A_1 = 0."""
        m0, m1 = -A_[0], -A_[1]
        return tuple(A_[i] + m0 * nrays_[i][0] + m1 * nrays_[i][1]
                     for i in range(nrays))

    idx = {(norm_A(key[1]), key[2], key[3]): i for i, key in enumerate(A["keys"])}
    # patrón como conjunto de bloques, para poder permutar los rayos
    import re

    def blocks(pat):
        return [set(int(x) for x in b.replace(" ", "").split(",") if x != "")
                for b in re.findall(r"frozenset\(\{([^}]*)\}\)", pat)]

    def pat_str(bl):
        return "(" + ", ".join("frozenset({" + ", ".join(map(str, sorted(b))) + "})"
                               for b in bl) + ")"

    perms = []
    for g, perm in fan_automorphisms([tuple(r) for r in rays]):
        Hi = push(H, perm)
        if any(iv(Hi, D_in_basis[i]) <= 0 for i in range(nrays)):
            continue                                   # no amplio
        # ¿misma cámara?  <=> mismo conjunto de puntos fijos
        Bc = next((C for C in chambers if C["H"] == Hi), None)
        if Bc is None:
            try:
                Bc = chamber(rays, Hi, c1, c2, max_delta)
            except Exception:                          # noqa: BLE001
                Bc = None
        if Bc is None or Bc["keyset"] != A["keyset"]:
            continue
        c1i = push(c1, perm)
        if any((x - y) % 2 for x, y in zip(c1, c1i)):
            continue
        L = [(x - y) // 2 for x, y in zip(c1, c1i)]
        if c2 + iv(c1i, L) + iv(L, L) != c2:
            continue
        # representante tórico de L: coeficientes en D3..De, cero en D1, D2
        aL = [0, 0] + list(L)
        inv_perm = [perm.index(i) for i in range(nrays)]
        for sign in (1, -1):
            im, ok = [], True
            for key in A["keys"]:
                d_, A_, D_, pat = key
                nA = tuple(A_[inv_perm[i]] + sign * aL[i] for i in range(nrays))
                nD = tuple(D_[inv_perm[i]] for i in range(nrays))
                nb = [set(perm[r] for r in b) for b in blocks(pat)]
                kk = (norm_A(nA), nD, pat_str(sorted(nb, key=lambda b: sorted(b))))
                if kk not in idx:
                    ok = False
                    break
                im.append(idx[kk])
            if ok and sorted(im) == list(range(len(A["keys"]))):
                perms.append((g, tuple(im)))
                break
    return perms


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default="dP6,dP7")
    ap.add_argument("--min-rays", type=int, default=5)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--max-dim", type=int, default=4)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--hbox", type=int, default=4,
                    help="OBSOLETO: las cámaras se enumeran exactamente")
    ap.add_argument("--budget", type=float, default=900)
    ap.add_argument("--out", default="gkm_final.json")
    a = ap.parse_args()

    if a.surfaces == "blowups":
        surfs = blowup_surfaces(a.min_rays, a.max_rays)
    else:
        surfs = [(n, SURFACES[n]) for n in a.surfaces.split(",") if n in SURFACES]
    print(f"{len(surfs)} superficies | cámaras EXACTAS (exact_chambers) | "
          f"dim <= {a.max_dim} | max_delta {a.max_delta}")

    t0, rows, hard = time.time(), [], []
    for sname, rays in surfs:
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        k = len(fan.pic_basis)

        def iv(x, y):
            return sum(x[p] * y[q] * int_matrix[p][q] for p in range(k) for q in range(k))

        for c1 in product((0, 1), repeat=k):
            c1 = list(c1)
            c1sq = iv(c1, c1)
            c2 = -(-c1sq // 4)
            while 4 * c2 - c1sq - 3 <= a.max_dim:
                dim = 4 * c2 - c1sq - 3
                if dim < 1:
                    c2 += 1
                    continue
                if time.time() - t0 > a.budget:
                    print("[presupuesto agotado]")
                    json.dump(rows, open(a.out, "w"), indent=1, default=str)
                    return
                # Cámaras EXACTAS: un representante por cámara no vacía, por
                # simplex racional sobre las paredes numéricas (que solo
                # dependen del discriminante).  Con una caja de H una cámara
                # estrecha se escapa, y es justo donde podría esconderse el
                # caso indeterminado que se está buscando.
                try:
                    _walls, ch = quiet(exact_chambers, rays, c1, c2)
                except Exception:                      # noqa: BLE001
                    ch = []
                chambers = []
                for _sg, Hc in ch:
                    if Hc is None:          # esa cámara no tiene c1.H impar
                        continue
                    try:
                        C = chamber(rays, list(Hc), c1, c2, a.max_delta)
                    except Exception:                  # noqa: BLE001
                        C = None
                    if C:
                        C["H"] = list(Hc)
                        chambers.append(C)
                for A in [C for C in chambers if not C["unique"]]:
                    ch_alive, used = chamber_survivors(
                        A, [B for B in chambers if B is not A])
                    syms = symmetry_perms(rays, A["H"], c1, c2, A, chambers,
                                          a.max_delta)
                    sym_alive = []
                    for n in range(len(A["edge_sets"])):
                        es = A["edge_sets"][n]
                        pairs = {frozenset((A["keys"].index(x) for x in e))
                                 for e in es}
                        good = True
                        for _g, im in syms:
                            moved = {frozenset((im[i], im[j]))
                                     for i, j in (tuple(p) for p in pairs)}
                            if moved != pairs:
                                good = False
                                break
                        if good:
                            sym_alive.append(n)
                    alive = [n for n in ch_alive if n in sym_alive]
                    kcs = {A["kcs"][n] for n in alive}
                    row = dict(surface=sname, rays=[list(r) for r in rays],
                               H=A["H"], c1=c1, c2=c2, dim=dim,
                               n_fixed=A["n_fixed"], completions=len(A["edge_sets"]),
                               after_chambers=len(ch_alive),
                               n_syms=len(syms), after_symmetry=len(sym_alive),
                               survivors=len(alive), distinct_KC=len(kcs),
                               n_chambers=len(chambers))
                    rows.append(row)
                    tag = ("INDETERMINADO" if len(kcs) > 1 else
                           ("resuelto" if len(alive) == 1 else "mismo K.C"))
                    if len(kcs) > 1:
                        hard.append(row)
                    print(f"  {tag:14s} {sname} H={A['H']} c1={c1} c2={c2} dim={dim} "
                          f"#fix={A['n_fixed']} | {len(A['edge_sets'])} compl "
                          f"-> camaras {len(ch_alive)} -> simetrias({len(syms)}) "
                          f"{len(sym_alive)} -> juntas {len(alive)} "
                          f"| K.C distintos {len(kcs)}", flush=True)
                c2 += 1

    json.dump(rows, open(a.out, "w"), indent=1, default=str)
    print(f"\n{'='*78}")
    print(f"  cámaras ambiguas examinadas: {len(rows)}")
    print(f"  INDETERMINADAS tras cámaras + simetrías: {len(hard)}")
    for r in hard[:10]:
        print(f"    {r['surface']} H={r['H']} c1={r['c1']} c2={r['c2']} "
              f"dim={r['dim']} #fix={r['n_fixed']}: {r['completions']} -> "
              f"{r['survivors']} completions, {r['distinct_KC']} K.C distintos")
    print(f"  escrito {a.out}")


if __name__ == "__main__":
    main()
