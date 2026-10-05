"""
run_gkm_pipeline.py -- las dos etapas de la jerarquia GKM, encadenadas.

  etapa 1  scan_gkm_final.py   camaras adyacentes + simetrias del abanico
  etapa 2  scan_lambda_all.py  fibrados lambda(u) = det Rp_*(E tensor u)

Un caso queda REALMENTE indeterminado si sobrevive a las tres cosas con dos o
mas multiconjuntos de K_M.C distintos: entonces ni se sabe si M es Fano.

Las camaras se enumeran EXACTAS (exact_chambers): una caja de H se salta las
camaras estrechas, que es justo donde podria esconderse el caso indeterminado.

    python run_gkm_pipeline.py --min-rays 6 --max-rays 7 --budget 10800
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def run(cmd):
    print(f"\n$ {' '.join(cmd)}\n", flush=True)
    return subprocess.call([sys.executable, "-u"] + cmd, cwd=HERE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default="blowups")
    ap.add_argument("--min-rays", type=int, default=6)
    ap.add_argument("--max-rays", type=int, default=7)
    ap.add_argument("--max-dim", type=int, default=3)
    ap.add_argument("--max-delta", type=int, default=4)
    ap.add_argument("--budget", type=float, default=10800)
    ap.add_argument("--tag", default="7rays")
    a = ap.parse_args()

    f1 = f"gkm_final_{a.tag}.json"
    f2 = f"lambda_{a.tag}.json"

    rc = run(["scan_gkm_final.py", "--surfaces", a.surfaces,
              "--min-rays", str(a.min_rays), "--max-rays", str(a.max_rays),
              "--max-dim", str(a.max_dim), "--max-delta", str(a.max_delta),
              "--budget", str(a.budget), "--out", f1])
    print(f"\n[etapa 1 terminada, rc={rc}]", flush=True)

    p1 = os.path.join(HERE, f1)
    if not os.path.exists(p1):
        print("etapa 1 no dejo salida: paro")
        return 1
    rows = json.load(open(p1))
    hard = [x for x in rows if x.get("distinct_KC", 0) > 1]
    print(f"[etapa 1] {len(rows)} camaras ambiguas examinadas, "
          f"{len(hard)} siguen indeterminadas tras camaras + simetrias",
          flush=True)
    if not hard:
        print("\nNINGUN caso sobrevive a camaras + simetrias: "
              "no hay nada que pasar por lambda.")
        return 0

    rc = run(["scan_lambda_all.py", "--in", f1, "--out", f2,
              "--max-delta", str(a.max_delta)])
    print(f"\n[etapa 2 terminada, rc={rc}]", flush=True)

    p2 = os.path.join(HERE, f2)
    if not os.path.exists(p2):
        print("etapa 2 no dejo salida")
        return 1
    out = json.load(open(p2))
    vivos = [r for r in out if len(r.get("alive") or []) != 1]
    print(f"\n{'=' * 78}")
    print(f"  familias que llegaron a lambda : {len(out)}")
    print(f"  decididas por lambda           : {len(out) - len(vivos)}")
    print(f"  REALMENTE INDETERMINADAS       : {len(vivos)}")
    for r in vivos:
        print(f"     rayos={r['rays']} c1={r['c1']} c2={r['c2']} H={r['H']}")
        print(f"       sobreviven {r['alive']} de {r['n_comp']} completions")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
