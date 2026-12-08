"""
presets.py -- superficies tóricas predefinidas y parseo de rayos común a todas
las herramientas.

FORMATO DE RAYOS.  El formato canónico es  (1,0),(0,1),(-1,1),(0,-1)  y
`parse_rays` acepta además el antiguo  1,0;0,1;-1,1;0,-1 , así que los scripts
viejos siguen funcionando.

Los rayos van en orden antihorario y el primer cono debe ser suave.
betti_general.normalize_rays los lleva a que empiecen por (1,0),(0,1); no hace
falta escribirlos así.
"""
import re

# nombre -> (rayos, [(c1, c2, H sugerido o None), ...], comentario)
PRESETS = {
    "P2": dict(
        rays="(1,0),(0,1),(-1,-1)",
        c1="1", c2="2", H="1",
        note="P^2.  Pic rank 1: una sola cámara, sin paredes."),
    "F0 = P1xP1": dict(
        rays="(1,0),(0,1),(-1,0),(0,-1)",
        c1="1,1", c2="2", H="1,2",
        note="Hirzebruch F_0.  dim M = 3, el caso P^3."),
    "F1": dict(
        rays="(1,0),(0,1),(-1,1),(0,-1)",
        c1="1,1", c2="2", H="1,2",
        note="Hirzebruch F_1.  dim M = 2, sale P^2."),
    "F2": dict(
        rays="(1,0),(0,1),(-1,2),(0,-1)",
        c1="1,0", c2="1", H="1,1",
        note="Hirzebruch F_2.  Tiene una curva (-2)."),
    "dP7 = Bl_2 P2": dict(
        rays="(1,0),(0,1),(-1,0),(-1,-1),(0,-1)",
        c1="0,1,0", c2="1", H="2,3,2",
        note="5 rayos.  Con c1=[1,1,0], c2=2 da V_7 = Bl_pt P^3 "
             "(rho 2, indice 2, (-K)^3=56)."),
    "dP7 -> V_7": dict(
        rays="(1,0),(0,1),(-1,1),(0,-1),(1,-1)",
        c1="1,1,0", c2="2", H="1,3,1",
        note="V_7 = Bl_pt P^3: rho 2, indice 2, (-K)^3 = 56."),
    "dP6 (hexagono)": dict(
        rays="(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)",
        c1="1,0,0,1", c2="1", H="1,3,3,2",
        note="6 rayos, |Aut(abanico)| = 12.  Este caso da (P^1)^3 "
             "(rho 3, indice 2, (-K)^3 = 48); su grafo GKM es ambiguo y lo "
             "deciden la simetria del hexagono y lambda(u)."),
    "dP6 / ambiguo K.C": dict(
        rays="(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)",
        c1="1,0,1,0", c2="1", H="1,3,4,2",
        note="4 completions GKM, 2 multiconjuntos K.C distintos; lo resuelve "
             "la transferencia entre camaras."),
    "Bl_3 P2 / indeterminado": dict(
        rays="(1,0),(2,1),(1,1),(0,1),(-1,0),(-1,-1)",
        c1="1,0,0,1", c2="1", H="1,3,4,2",
        note="Ni camaras ni simetrias deciden el grafo; solo lambda(u). "
             "rho 3, indice 2, (-K)^3 = 48, NO Fano."),
    "Bl_3 P2 / componente fija P^1": dict(
        rays="(1,0),(2,1),(1,1),(0,1),(-1,-1),(0,-1)",
        c1="1,0,0,0", c2="1", H="1,3,2,1",
        note="El ejemplo trabajado.  dim M = 3 con locus fijo = 6 puntos "
             "aislados + UNA curva (poligono b=4 = Mbar_{0,4} = P^1); los 3 "
             "estratos de borde son las colisiones de rectas que GIT permite. "
             "P_t = 1+3t^2+3t^4+t^6, (-K)^3 = 48, deg(-K|F) = 2.  rho 4 con "
             "cono nef SIMPLICIAL: 4 paredes, 5 camaras."),
    "dP5": dict(
        rays="(1,0),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1)",
        c1="0,0,1,0,0", c2="1", H="2,3,5,3,2",
        note="7 rayos.  Pesado: subir max_delta con cuidado."),
}

DEFAULT_PRESET = "dP7 = Bl_2 P2"


def parse_rays(text):
    """Acepta '(1,0),(0,1),...'  y  '1,0;0,1;...'  -> [(1,0),(0,1),...]."""
    text = (text or "").strip()
    if not text:
        return []
    if "(" in text:
        return [(int(a), int(b))
                for a, b in re.findall(r"\(\s*(-?\d+)\s*,\s*(-?\d+)\s*\)", text)]
    out = []
    for chunk in text.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        xs = [int(v) for v in chunk.split(",")]
        if len(xs) != 2:
            raise ValueError(f"rayo mal formado: {chunk!r}")
        out.append(tuple(xs))
    return out


def format_rays(rays):
    """Formato canónico."""
    return ",".join(f"({a},{b})" for a, b in rays)


def preset_names():
    return list(PRESETS)
