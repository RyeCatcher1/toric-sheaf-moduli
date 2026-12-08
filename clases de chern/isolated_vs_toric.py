"""
isolated_vs_toric.py — Test empirico de la pregunta:

  "Si los puntos fijos son aislados, el moduli es garantizadamente torico?"

RESPUESTA TEORICA: NO en general. Puntos fijos aislados + accion de T=(C*)^2
sobre una superficie proyectiva lisa S de dim 2 dan:
   chi(S) = #puntos fijos                       (Bialynicki-Birula)
   S es torica  <=>  T actua con orbita densa y estabilizador trivial
                <=>  T -> Aut(S) es inyectivo Y la orbita general es 2-dim

El punto delicado: la accion podria tener un subgrupo finito actuando
trivialmente (entonces T/mu actua fielmente y sigue siendo un toro, OK), o
bien la orbita general podria ser 1-dimensional aun con puntos fijos aislados
(imposible en dim 2: si dim de la orbita general es 1, la superficie se
fibraria en orbitas 1-dim, y el subtoro de estabilizadores genericos, de
dim 1, actuaria trivialmente en un abierto denso, luego en todo S, luego
FIJARIA todo S -- contradice puntos aislados solo si el subtoro no es
trivial... ). El test computacional: los pesos tangentes en cada punto fijo
generan un subreticulo de M de rango 2 y de indice |det|. Si algun |det| != 1
el punto fijo es un cociente A^2/mu_det (singularidad ciclica), luego S es
torica SINGULAR, no lisa.

CRITERIO PRACTICO implementado:
  (a) rango de pesos = 2 en TODOS los puntos fijos  => orbita densa => torica
      (posiblemente singular)
  (b) |det| = 1 en todos                            => torica LISA
  (c) algun rango < 2                               => NO torica (curvas fijas
                                                      / subtoro trivial)

Este script tabula (a),(b),(c) sobre todos los casos dim=2 encontrados.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, json, io
from math import gcd, atan2
import numpy as np

sys.stdout.reconfigure(line_buffering=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'calculo_numeros_de_betti'))

from toric_cert import surface_data, run_case, weights_of, selfints

OUT = os.path.join(HERE, 'plots')
os.makedirs(OUT, exist_ok=True)

# casos: (nombre, rayos, c1, c2, H)
CASES = [
    ("dP7 c1=[0,0,-1] c2=1  H=-K",
     [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, 0, -1], 1, [2, 3, 2]),
    ("dP7 c1=[1,2,2] c2=2  ch1",
     [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [1, 2, 2], 2, [2, 3, 2]),
    ("dP7 c1=[1,2,2] c2=2  ch2",
     [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [1, 2, 2], 2, [2, 5, 4]),
    ("dP7 c1=[1,2,2] c2=2  ch3",
     [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [1, 2, 2], 2, [2, 7, 6]),
    ("F2-base c1=[-1,0,1] c2=1",
     [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1)], [-1, 0, 1], 1, [1, 3, 6]),
]


def analyze(loci):
    """Clasifica el moduli a partir de los pesos tangentes."""
    if not loci:
        return {'clase': 'VACIO', 'detalle': 'sin puntos fijos'}
    info = []
    ranks, dets = [], []
    for l in loci:
        ws = weights_of(l['ext1_weights'] if 'ext1_weights' in l else None) \
            if isinstance(l, dict) and 'ext1_weights' in l else [tuple(w) for w in l['pesos']]
        nz = [w for w in ws if w != (0, 0)]
        if len(ws) < 2:
            ranks.append(len(nz)); dets.append(None)
            info.append((ws, len(nz), None)); continue
        M = np.array(ws[:2], dtype=float)
        r = int(np.linalg.matrix_rank(np.array(nz, dtype=float))) if nz else 0
        d = int(round(np.linalg.det(M))) if len(ws) == 2 else None
        ranks.append(r); dets.append(d)
        info.append((ws, r, d))

    n_curvas = sum(1 for l in loci if l['n_zero'] > 0)
    if n_curvas:
        return {'clase': 'NO TORICO (curvas fijas)',
                'detalle': f'{n_curvas} loci con n_zero>0', 'info': info}
    if any(r < 2 for r in ranks):
        return {'clase': 'NO TORICO (subtoro trivial)',
                'detalle': f'rangos={ranks}', 'info': info}
    if any(d is None for d in dets):
        return {'clase': 'INDETERMINADO', 'detalle': f'#pesos != 2', 'info': info}
    if all(abs(d) == 1 for d in dets):
        return {'clase': 'TORICO LISO', 'detalle': f'dets={dets}', 'info': info}
    return {'clase': 'TORICO SINGULAR', 'detalle': f'dets={dets} (cocientes ciclicos)',
            'info': info}


print("=" * 78)
print("Puntos fijos aislados => torico?  Test sobre casos dim=2")
print("=" * 78)

results = []
for name, rays, c1, c2, H in CASES:
    sd = surface_data(rays)
    print(f"\n### {name}")
    print(f"    rayos={rays}  si={sd['si']}")
    print(f"    c1={c1} c2={c2} H={H}  c1.H={sd['iv'](c1, H)}  "
          f"c1^2={sd['iv'](c1, c1)}  dim={4*c2 - sd['iv'](c1,c1) - 3}")
    r = run_case(rays, H, c1, c2, md_min=5, md_max=5)
    if r is None:
        print("    ERROR")
        continue
    print(f"    P_t = {r['P_t']}   chi={r['chi']}  #loci={r['n_loci']}  pal={r['pal']}")
    cl = analyze(r['loci'])
    print(f"    CLASE: {cl['clase']}   ({cl['detalle']})")
    print(f"    certificado toric_cert: {r['ident']}")
    if r['cert'].get('ok'):
        print(f"      rayos del abanico = {r['cert']['rays']}  si = {r['cert']['si']}")
    for l in r['loci']:
        print(f"      D={tuple(l['deltas'])} pat={l['pattern'][:52]}")
        print(f"        pesos={l['pesos']} n_i={l['n_i']} n_zero={l['n_zero']}")
    results.append({'name': name, 'rays': [list(x) for x in rays], 'si': sd['si'],
                    'c1': c1, 'c2': c2, 'H': H, 'P_t': r['P_t'], 'chi': r['chi'],
                    'clase': cl['clase'], 'detalle': cl['detalle'],
                    'ident': r['ident'], 'loci': r['loci']})
    tmp = os.path.join(OUT, 'isolated_vs_toric.json.tmp')
    with open(tmp, 'w') as fh:
        json.dump(results, fh, indent=1)
    os.replace(tmp, os.path.join(OUT, 'isolated_vs_toric.json'))

print("\n" + "=" * 78)
print("RESUMEN")
for r in results:
    print(f"  {r['name'][:40]:42s} {r['P_t'][:22]:24s} {r['clase']}  [{r['ident']}]")
print("=" * 78)
