"""
plot_ample_cone.py — Visualiza el cono amplio y las paredes GIT para
    dP7, c1 = [0,0,-1], c2 = 1.

El cono amplio vive en R^3 (coordenadas a,b,c de H = aD3 + bD4 + cD5).
Como es un cono, lo proyectivizamos: cortamos con el plano a+b+c=1 y
dibujamos la seccion (un poligono convexo en 2D).

Ademas superpone las paredes GIT (hiperplanos donde algun patron cambia de
estabilidad) como rectas en la seccion proyectivizada.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import matplotlib
matplotlib.use('Agg')  # backend no interactivo, no abre ventanas

import sys, os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
from itertools import product as iterproduct

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from fractions import Fraction

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [0, 0, -1]
C2 = 1
MAX_DELTA = 5

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)  # k=3


def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))


# --- Funcionales H.D_i como vectores en R^3 ---
# H.D_i = sum_j sum_l H[j] * D_in_basis[i][l] * int_matrix[j][l]
# = sum_j H[j] * (sum_l D_in_basis[i][l] * int_matrix[j][l])
# = dot(H, f_i)  donde f_i[j] = sum_l int_matrix[j][l] * D_in_basis[i][l]
facets = []
for i in range(e):
    f = [sum(int_matrix[j][l] * D_in_basis[i][l] for l in range(k)) for j in range(k)]
    facets.append(f)

print("Cono amplio: H.D_i > 0, con H = (a,b,c) en base {D3,D4,D5}")
for i in range(e):
    print(f"  H.D{i+1} = {facets[i]} . (a,b,c) > 0")
print()

# --- Seccion proyectiva: plano a+b+c = 1 ---
# Usamos coordenadas baricentricas (a,b,c) con a+b+c=1, a,b,c >= 0 no necesario.
# Proyectamos a 2D: x = b + c/2, y = c*sqrt(3)/2  (coordenadas de triangulo)
# Pero como el cono amplio no es un subconjunto del simplice a,b,c>=0, usamos
# coordenadas cartesianas directas en el plano a+b+c=1:
#   parametrizado por (u,v) con u=b, v=c, a=1-u-v.
# La condicion H.D_i > 0 se reescribe sustituyendo a=1-u-v:
#   f_i[0]*(1-u-v) + f_i[1]*u + f_i[2]*v > 0
#   f_i[0] + u*(f_i[1]-f_i[0]) + v*(f_i[2]-f_i[0]) > 0

ineqs = []  # (alpha, beta, gamma) tal que alpha + beta*u + gamma*v > 0
for i in range(e):
    alpha = facets[i][0]
    beta = facets[i][1] - facets[i][0]
    gamma = facets[i][2] - facets[i][0]
    ineqs.append((alpha, beta, gamma, f"H.D{i+1}>0"))

print("En la seccion a+b+c=1, con u=b, v=c, a=1-u-v:")
for alp, bet, gam, lbl in ineqs:
    print(f"  {lbl}: {alp} + {bet}*u + {gam}*v > 0")
print()

# --- Vertices del cono amplio (intersecciones de pares de bordes) ---
from itertools import combinations

vertices = []
for (i, j) in combinations(range(e), 2):
    # Resolver alpha_i + beta_i*u + gamma_i*v = 0  y  alpha_j + ... = 0
    ai, bi, gi, _ = ineqs[i]
    aj, bj, gj, _ = ineqs[j]
    det = bi * gj - bj * gi
    if det == 0:
        continue
    u = (ai * gj - aj * gi) / (-det)
    v = (ai * bj - aj * bi) / (det)
    # Checar que satisface TODAS las otras desigualdades (estrictas)
    ok = True
    for l in range(e):
        al, bl, gl, _ = ineqs[l]
        val = al + bl * u + gl * v
        if val < -1e-10:
            ok = False
            break
    if ok:
        vertices.append((u, v))

# Quitar duplicados
verts_unique = []
for p in vertices:
    if not any(abs(p[0] - q[0]) < 1e-8 and abs(p[1] - q[1]) < 1e-8 for q in verts_unique):
        verts_unique.append(p)
vertices = verts_unique

# Ordenar por angulo respecto al centroide
if vertices:
    cu = sum(p[0] for p in vertices) / len(vertices)
    cv = sum(p[1] for p in vertices) / len(vertices)
    import math
    vertices.sort(key=lambda p: math.atan2(p[1] - cv, p[0] - cu))

print(f"Vertices de la seccion del cono amplio ({len(vertices)}):")
for p in vertices:
    a = 1 - p[0] - p[1]
    print(f"  (u,v) = ({p[0]:.4f}, {p[1]:.4f})  ->  H ~ ({a:.3f}, {p[0]:.3f}, {p[1]:.3f})")
print()

# --- Paredes GIT ---
# Candidatos con c1 correcto y c2=1
cones_f = fan.cones


def gen_pats(active):
    n = len(active)
    if n <= 1:
        return []

    def rgs(length):
        def h(c, mx):
            if len(c) == length:
                yield list(c)
                return
            for v in range(mx + 1):
                c.append(v)
                yield from h(c, max(mx, v + 1))
                c.pop()
        yield from h([], 0)
    res = []
    for rg in rgs(n):
        gr = {}
        for idx, val in enumerate(rg):
            gr.setdefault(val, []).append(active[idx])
        res.append(tuple(frozenset(g) for g in gr.values()))
    return res


def c2_of(A_vals, deltas, pat):
    def sl(r1, r2):
        if pat in (None, 'single'):
            return False
        return any(r1 in g and r2 in g for g in pat)
    sA = [sum(A_vals[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    sAD = [sum((A_vals[i]+deltas[i])*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    t1 = Fraction(iv(sA, sA), 2)
    t2 = Fraction(iv(sAD, sAD), 2)
    pi = 0
    for ci, (r1, r2) in enumerate(cones_f):
        a1, a2, dd1, dd2 = A_vals[r1], A_vals[r2], deltas[r1], deltas[r2]
        leq = sl(r1, r2)
        for j in range(1, 3):
            for l1 in range(a1-1, a1+dd1+1):
                for l2 in range(a2-1, a2+dd2+1):
                    def dv(l, a, dd):
                        return 0 if l < a else (2 if (dd == 0 or l >= a+dd) else 1)
                    dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)
                    def chi(d1, d2):
                        if d1 == 0 or d2 == 0: return 0
                        if d1 == 2 and d2 == 2: return 2
                        if d1 == 2: return d2
                        if d2 == 2: return d1
                        return 1 if leq else 0
                    if chi(dr1, dr2) >= j: continue
                    if not any(chi(dv(x, a1, dd1), dr2) >= j for x in range(l1, a1+dd1+1)):
                        continue
                    if any(chi(dr1, dv(x, a2, dd2)) >= j for x in range(l2, a2+dd2+1)):
                        pi += 1
    ch1 = [0]*k
    for i in range(e):
        w = 2*A_vals[i] + deltas[i]
        for j in range(k):
            ch1[j] -= w*D_in_basis[i][j]
    return int(Fraction(iv(ch1, ch1), 2) - (t1 + t2 - pi))


# Enumerar candidatos y extraer paredes
walls_raw = []  # (V_in_section, label)
seen_walls = set()
n_cands = 0

for deltas in iterproduct(range(0, MAX_DELTA + 1), repeat=e):
    if sum(deltas) == 0:
        continue
    A = [0, 0] + [0] * (e - 2)
    ok = True
    for j in range(k):
        num = -(C1[j] + deltas[0]*D_in_basis[0][j] + deltas[1]*D_in_basis[1][j] + deltas[j+2])
        if num % 2:
            ok = False
            break
        A[j+2] = num // 2
    if not ok:
        continue
    A = tuple(A)
    active = [i for i in range(e) if deltas[i] > 0]
    for pat in gen_pats(active):
        if pat in (None, 'single') or len(pat) < 2:
            continue
        c2v = c2_of(A, deltas, pat)
        if c2v != C2:
            continue
        n_cands += 1
        # Pared para cada grupo g: V_g = sum_i Delta_i*D_i - 2*sum_{i in g} Delta_i*D_i
        tot = [sum(deltas[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
        for g in pat:
            Vg = [tot[j] - 2*sum(deltas[i]*D_in_basis[i][j] for i in g) for j in range(k)]
            if all(x == 0 for x in Vg):
                continue
            # Normalizar: hacer primer coef no nulo positivo
            key = tuple(Vg)
            neg = tuple(-x for x in Vg)
            kk = min(key, neg)
            if kk in seen_walls:
                continue
            seen_walls.add(kk)
            # En la seccion: la pared es f(1-u-v, u, v) = 0
            # f(a,b,c) = sum_j f_j * H_j donde f_j = sum_l int_matrix[j][l]*Vg[l]
            fV = [sum(int_matrix[j][l]*Vg[l] for l in range(k)) for j in range(k)]
            # En (u,v): fV[0]*(1-u-v) + fV[1]*u + fV[2]*v = 0
            # => fV[0] + u*(fV[1]-fV[0]) + v*(fV[2]-fV[0]) = 0
            wall_alpha = fV[0]
            wall_beta = fV[1] - fV[0]
            wall_gamma = fV[2] - fV[0]
            walls_raw.append((wall_alpha, wall_beta, wall_gamma, f"V={list(kk)}"))

print(f"{n_cands} candidatos, {len(walls_raw)} paredes distintas")

# Filtrar: solo las que cruzan el cono amplio (la seccion)
walls_relevant = []
for alp, bet, gam, lbl in walls_raw:
    vals = [alp + bet*p[0] + gam*p[1] for p in vertices]
    if vals and min(vals) < -1e-10 and max(vals) > 1e-10:
        walls_relevant.append((alp, bet, gam, lbl))

print(f"Paredes RELEVANTES (cruzan la seccion): {len(walls_relevant)}")
for w in walls_relevant:
    print(f"  {w[3]}: {w[0]} + {w[1]}*u + {w[2]}*v = 0")
print()

# --- Plot ---
fig, ax = plt.subplots(1, 1, figsize=(10, 9))

# Dibujar el cono amplio (poligono)
if vertices:
    poly = Polygon(vertices, closed=True, facecolor='lightyellow', edgecolor='black', linewidth=2)
    ax.add_patch(poly)

# Etiquetar vertices
for i, p in enumerate(vertices):
    a = 1 - p[0] - p[1]
    ax.annotate(f"({a:.2f},{p[0]:.2f},{p[1]:.2f})",
                xy=p, fontsize=7, ha='center', va='bottom')

# Dibujar bordes del cono amplio (las 5 facetas)
u_range = np.linspace(-0.5, 1.5, 300)
for alp, bet, gam, lbl in ineqs:
    if abs(gam) > 1e-10:
        v_line = -(alp + bet * u_range) / gam
        ax.plot(u_range, v_line, 'k--', alpha=0.3, linewidth=0.5)
    elif abs(bet) > 1e-10:
        u_val = -alp / bet
        ax.axvline(u_val, color='k', linestyle='--', alpha=0.3, linewidth=0.5)

# Dibujar paredes GIT relevantes con leyenda detallada
colors = plt.cm.Set1(np.linspace(0, 1, max(2, len(walls_relevant))))

# Para cada pared, reconstruir la inecuacion de estabilidad legible:
# La pared H.V_g = 0 con V_g = sum_i Delta_i D_i - 2 sum_{i in g} Delta_i D_i
# separa la region estable (donde el grupo g NO desestabiliza) de la inestable.
# La inecuacion de estabilidad es: 2 sum_{i in g} h_i Delta_i < sum_i h_i Delta_i
# que se reescribe como: sum_{i NOT in g} h_i Delta_i > sum_{i in g} h_i Delta_i
# En terminos de las coordenadas (a,b,c): H.V_g > 0 es la region estable.

wall_labels = []
for idx, (alp, bet, gam, raw_lbl) in enumerate(walls_relevant):
    # raw_lbl es "V=[v1,v2,v3]" -> recuperar V
    import ast
    V = ast.literal_eval(raw_lbl.split("V=")[1])
    # Encontrar que candidatos generan esta pared
    # La inecuacion en la seccion es: alp + bet*u + gam*v > 0  (lado estable)
    # En coordenadas originales: f.H > 0 con f = functional(V)
    fV = [sum(int_matrix[j][l]*V[l] for l in range(k)) for j in range(k)]
    # Escribir la inecuacion como combinacion de H.D_i:
    # f.H = sum_j fV[j] H[j].  Pero queremos en terminos de h_i = H.D_i.
    # Dado que la pared viene de V_g = sum_i Delta_i D_i - 2 sum_{i in g} Delta_i D_i,
    # tenemos H.V_g = sum_i Delta_i (H.D_i) - 2 sum_{i in g} Delta_i (H.D_i)
    #              = sum_{i not in g} Delta_i h_i - sum_{i in g} Delta_i h_i
    # Estabilidad: H.V_g > 0  <=>  sum_{i not in g} Delta_i h_i > sum_{i in g} Delta_i h_i
    # Pero no tenemos g explicitamente aca... lo escribimos como desigualdad en (a,b,c):
    lhs_parts = []
    rhs_parts = []
    for j in range(k):
        coef = fV[j]
        var = ['a', 'b', 'c'][j]
        if coef > 0:
            lhs_parts.append(f"{coef}{var}" if coef != 1 else var)
        elif coef < 0:
            rhs_parts.append(f"{-coef}{var}" if coef != -1 else var)
    lhs = " + ".join(lhs_parts) if lhs_parts else "0"
    rhs = " + ".join(rhs_parts) if rhs_parts else "0"
    ineq_str = f"{lhs} > {rhs}"
    # Forma alternativa: en H.D_i
    # fV . H = sum_j fV[j] H_j. Expresar cada H_j en terminos de h_i es complicado,
    # mejor escribimos directamente la ecuacion del plano:
    plane_str = ""
    terms = []
    for j, (var, c) in enumerate(zip(['a','b','c'], fV)):
        if c == 0:
            continue
        if c == 1:
            terms.append(var)
        elif c == -1:
            terms.append(f"-{var}")
        else:
            terms.append(f"{c}{var}")
    plane_str = " + ".join(terms).replace("+ -", "- ")
    
    label = f"Pared {idx+1}: {plane_str} = 0\n(estable si {ineq_str})"
    wall_labels.append(label)
    
    if abs(gam) > 1e-10:
        v_line = -(alp + bet * u_range) / gam
        ax.plot(u_range, v_line, color=colors[idx],
                linewidth=2.5, label=label)
    elif abs(bet) > 1e-10:
        u_val = -alp / bet
        ax.axvline(u_val, color=colors[idx],
                   linewidth=2.5, label=label)

# Marcar puntos notables
nK = [2, 3, 2]
s = sum(nK)
ax.plot(nK[1]/s, nK[2]/s, 'r*', markersize=15, label='-K=[2,3,2] → F₁')
Hb = [895, 1134, 421]
sb = sum(Hb)
ax.plot(Hb[1]/sb, Hb[2]/sb, 'bs', markersize=10, label='[895,1134,421] → P²')

# Limites del plot
if vertices:
    us = [p[0] for p in vertices]
    vs = [p[1] for p in vertices]
    margin = 0.05
    ax.set_xlim(min(us) - margin, max(us) + margin)
    ax.set_ylim(min(vs) - margin, max(vs) + margin)

ax.set_xlabel('u = b/(a+b+c)', fontsize=12)
ax.set_ylabel('v = c/(a+b+c)', fontsize=12)
ax.set_title('Cono amplio (sección a+b+c=1) + paredes GIT\n'
             'dP₇, c₁ = −D₅, c₂ = 1', fontsize=13)
ax.legend(fontsize=9, loc='center left', bbox_to_anchor=(1.02, 0.5),
          borderaxespad=0, framealpha=0.9)
ax.set_aspect('equal', adjustable='box')
ax.grid(True, alpha=0.3)

plt.savefig('ample_cone_dP7.png', dpi=150, bbox_inches='tight')
print("Guardado en ample_cone_dP7.png")

# ===== PLOT 2: version en R^3 (sin proyectivizar) =====
from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import ast

# extremal, facets, walls_relevant, colors, k, int_matrix estan en scope global
# Compute extremal rays in R^3 from vertices (u,v) -> (1-u-v, u, v)
extremal = []
for p in vertices:
    r3 = [1 - p[0] - p[1], p[0], p[1]]
    # Scale to integer-like
    from fractions import Fraction as Fr
    from math import gcd as _gcd
    fs = [Fr(x).limit_denominator(1000) for x in r3]
    lcd = 1
    for f in fs:
        lcd = lcd * f.denominator // _gcd(lcd, f.denominator)
    r3i = [int(f * lcd) for f in fs]
    g = 0
    for c in r3i:
        g = _gcd(g, abs(c))
    if g > 1:
        r3i = [c // g for c in r3i]
    extremal.append(r3i)

print(f"\nGenerando plot 3D con {len(extremal)} rayos extremales: {extremal}")

fig2 = plt.figure(figsize=(10, 9))
ax3 = fig2.add_subplot(111, projection='3d')

# Los rayos extremales del cono (en R^3) — escalarlos para que se vean
scale = 6
for i, r in enumerate(extremal):
    ax3.plot([0, r[0]*scale], [0, r[1]*scale], [0, r[2]*scale],
             'k-', linewidth=2)
    ax3.text(r[0]*scale*1.1, r[1]*scale*1.1, r[2]*scale*1.1,
             f'{r}', fontsize=8)

# Caras del cono (triangulos)
for i in range(len(extremal)):
    for j in range(i+1, len(extremal)):
        tri = [[0, 0, 0],
               [extremal[i][0]*scale, extremal[i][1]*scale, extremal[i][2]*scale],
               [extremal[j][0]*scale, extremal[j][1]*scale, extremal[j][2]*scale]]
        poly3d = Poly3DCollection([tri], alpha=0.06, facecolor='yellow', edgecolor='gray')
        ax3.add_collection3d(poly3d)

# Paredes GIT como planos parciales
for idx, (_, _, _, lbl) in enumerate(walls_relevant):
    try:
        V = ast.literal_eval(lbl.split("V=")[1])
    except:
        continue
    fV = [sum(int_matrix[j][l]*V[l] for l in range(k)) for j in range(k)]
    normal = np.array(fV, dtype=float)
    # Dos vectores tangentes al plano fV.x = 0
    if abs(normal[0]) > 0.1:
        t1 = np.array([-normal[1], normal[0], 0], dtype=float)
    else:
        t1 = np.array([0, -normal[2], normal[1]], dtype=float)
    t1 /= np.linalg.norm(t1)
    t2 = np.cross(normal, t1)
    t2 /= np.linalg.norm(t2)
    # Puntos en el plano dentro del cono
    pts = []
    for s in np.linspace(-scale*1.5, scale*1.5, 50):
        for t in np.linspace(-scale*1.5, scale*1.5, 50):
            p = s*t1 + t*t2
            if all(sum(facets[i][j]*p[j] for j in range(k)) > 0.01 for i in range(e)):
                pts.append(p)
    if pts:
        pts = np.array(pts)
        ax3.scatter(pts[:, 0], pts[:, 1], pts[:, 2], s=2, alpha=0.4,
                    color=colors[idx % len(colors)], label=lbl)

# Marcar puntos H
marked = [([2, 3, 2], 'red', '*', 14, '-K (F₁)'),
          ([895/100, 1134/100, 421/100], 'blue', 's', 10, 'H_P²'),
          ([1, 2, 4], 'green', 'o', 10, 'bary')]
for Ht, c, m, sz, lbl in marked:
    ax3.scatter(*Ht, color=c, marker=m, s=sz**2, zorder=5)
    ax3.text(Ht[0]*1.05, Ht[1]*1.05, Ht[2]*1.05, f'  {lbl}', fontsize=8)

ax3.set_xlabel('a (coef D₃)')
ax3.set_ylabel('b (coef D₄)')
ax3.set_zlabel('c (coef D₅)')
ax3.set_title('Cono amplio en R³ + paredes GIT\ndP₇, c₁=−D₅, c₂=1')
ax3.legend(fontsize=7, loc='upper left')

plt.tight_layout()
plt.savefig('ample_cone_dP7_3D.png', dpi=150)
print("Guardado en ample_cone_dP7_3D.png")
# plt.show()  # no bloquear
