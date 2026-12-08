"""
plot_chambers_detail.py — Plot del cono amplio con cámaras y detalle de bundles.
Lee el JSON generado por chambers_general.py.

Uso: python plot_chambers_detail.py plots/dP7_D3pD5.json
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, json
from math import atan2
from itertools import combinations

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np


def cone_section_vertices(rays, int_matrix):
    """Sección 2D del cono amplio (sum coords=1) para Pic rank 3."""
    e = len(rays)
    k = e - 2
    # D_i en base Pic
    D = []
    D.append([-rays[i][0] for i in range(2, e)])
    D.append([-rays[i][1] for i in range(2, e)])
    for i in range(2, e):
        d = [0]*k; d[i-2] = 1; D.append(d)
    M = int_matrix
    facets = [tuple(sum(M[j][l]*D[i][l] for l in range(k)) for j in range(k))
              for i in range(e)]
    ineqs = [(f[0], f[1]-f[0], f[2]-f[0]) for f in facets]
    verts = []
    for i, j in combinations(range(len(ineqs)), 2):
        ai, bi, gi = ineqs[i]
        aj, bj, gj = ineqs[j]
        det = bi*gj - bj*gi
        if det == 0:
            continue
        u = (ai*gj - aj*gi) / (-det)
        v = (ai*bj - aj*bi) / det
        if all(al + bl*u + gl*v >= -1e-9 for (al, bl, gl) in ineqs):
            if not any(abs(u-p[0])<1e-7 and abs(v-p[1])<1e-7 for p in verts):
                verts.append((u, v))
    if verts:
        cu = sum(p[0] for p in verts)/len(verts)
        cv = sum(p[1] for p in verts)/len(verts)
        verts.sort(key=lambda p: atan2(p[1]-cv, p[0]-cu))
    return verts, facets


def main():
    if len(sys.argv) < 2:
        print("Uso: python plot_chambers_detail.py <json_file>")
        sys.exit(1)

    with open(sys.argv[1]) as f:
        data = json.load(f)

    rays = [tuple(r) for r in data['rays']]
    c1 = data['c1']
    c2 = data['c2']
    k = data['pic_rank']
    int_matrix = data.get('int_matrix')
    relevant = [tuple(w) for w in data['relevant_walls']]
    chambers = data['chambers']

    # Separate non-empty chambers
    nonempty = [ch for ch in chambers if ch['n_loci'] > 0]

    if k == 3:
        # Need int_matrix - recompute if not in JSON
        if int_matrix is None:
            sys.path.insert(0, '.')
            sys.path.insert(0, 'calculo_numeros_de_betti')
            from toric_cert import surface_data
            sd = surface_data(rays)
            int_matrix = sd['M']

        verts, facets = cone_section_vertices(rays, int_matrix)

        # Layout: cone plot on left, bundle tables on right
        n_panels = len(nonempty)
        fig = plt.figure(figsize=(8 + 6*min(n_panels, 2), max(8, 3*n_panels)))
        gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.2])

        # Left: cone plot
        ax = fig.add_subplot(gs[0, 0])
        if verts:
            poly = Polygon(verts, closed=True, facecolor='#fffbe6',
                           edgecolor='black', linewidth=1.5)
            ax.add_patch(poly)

        us = [p[0] for p in verts]
        vs_pts = [p[1] for p in verts]
        ur = np.linspace(min(us)-0.03, max(us)+0.03, 400)

        colors_walls = plt.cm.Set1(np.linspace(0, 0.8, max(len(relevant), 1)))
        for wi, f in enumerate(sorted(relevant)):
            col = colors_walls[wi]
            al = f[0]; bl = f[1]-f[0]; gl = f[2]-f[0]
            if abs(gl) > 1e-12:
                v_line = -(al + bl*ur)/gl
                mask = np.ones_like(ur, dtype=bool)
                for ineq in [(ff[0], ff[1]-ff[0], ff[2]-ff[0]) for ff in facets]:
                    mask &= (ineq[0] + ineq[1]*ur + ineq[2]*v_line >= -0.02)
                ur_m = np.where(mask, ur, np.nan)
                v_m = np.where(mask, v_line, np.nan)
                ax.plot(ur_m, v_m, color=col, lw=1.8, label=f"{list(f)}")
            elif abs(bl) > 1e-12:
                ax.axvline(-al/bl, color=col, lw=1.8, label=f"{list(f)}")

        # Plot chamber representative points
        colors_ch = plt.cm.tab10(np.linspace(0, 1, len(chambers)))
        for ci, ch in enumerate(chambers):
            H = ch['H']
            s = sum(H)
            u_pt, v_pt = H[1]/s, H[2]/s
            if ch['n_loci'] > 0:
                ax.plot(u_pt, v_pt, 'o', ms=9, color=colors_ch[ci], zorder=5)
                ax.annotate(f"C{ci+1}\n{ch['P_t']}", xy=(u_pt, v_pt),
                            fontsize=6, ha='center', va='bottom',
                            xytext=(0, 8), textcoords='offset points',
                            bbox=dict(boxstyle='round,pad=0.2', fc='white', alpha=0.85))
            else:
                ax.plot(u_pt, v_pt, 'x', ms=7, color='gray', zorder=5)
                ax.annotate("∅", xy=(u_pt, v_pt), fontsize=7, ha='center',
                            xytext=(0, 5), textcoords='offset points', color='gray')

        ax.legend(fontsize=6, loc='upper right', title="Paredes", title_fontsize=7)
        ax.set_aspect('equal', adjustable='box')
        ax.set_xlim(min(us)-0.04, max(us)+0.04)
        ax.set_ylim(min(vs_pts)-0.04, max(vs_pts)+0.04)
        ax.set_xlabel("u", fontsize=9)
        ax.set_ylabel("v", fontsize=9)
        ax.set_title(f"Cono amplio — c₁={c1}, c₂={c2}, dim={data['dim_M']}",
                     fontsize=10)
        ax.grid(alpha=0.2)

        # Right: bundle detail tables
        ax2 = fig.add_subplot(gs[0, 1])
        ax2.axis('off')

        text_lines = []
        for ci, ch in enumerate(chambers):
            if ch['n_loci'] == 0:
                continue
            text_lines.append(f"━━━ Cámara C{ci+1}: H={ch['H']}, P_t={ch['P_t']}, χ={ch['chi']} ━━━")
            text_lines.append(f"    H·D_i={ch['H_dot_Di']}, c₁·H={ch['c1_dot_H']}")
            text_lines.append("")
            for bi, b in enumerate(ch['bundles']):
                pesos_str = ", ".join(f"({w[0]},{w[1]})" for w in b['pesos'])
                # Format pattern nicely: "0|1,2|3" instead of frozenset mess
                pat_raw = b['pattern']
                if 'frozenset' in pat_raw:
                    import re
                    groups = re.findall(r'frozenset\(\{([^}]*)\}\)', pat_raw)
                    pat_nice = "|".join(g.replace(' ', '') for g in groups)
                else:
                    pat_nice = pat_raw
                text_lines.append(f"  #{bi+1}: A={b['A']}  Δ={b['deltas']}")
                text_lines.append(f"      pat={pat_nice}")
                text_lines.append(f"      Ext¹: {pesos_str}  n₊={b['n_i']}")
            text_lines.append("")

        full_text = "\n".join(text_lines)
        ax2.text(0.02, 0.98, full_text, transform=ax2.transAxes,
                 fontsize=6.5, fontfamily='monospace',
                 verticalalignment='top', horizontalalignment='left')

    elif k == 2:
        # 1D plot with tables below
        fig, (ax, ax2) = plt.subplots(2, 1, figsize=(12, 3 + 2.5*len(nonempty)),
                                       gridspec_kw={'height_ratios': [1, 3]})
        # Ample cone is alpha>0, beta>0, walls are lines beta/alpha = const
        ratios = []
        for w in relevant:
            # For rank 2: functional is already the wall vector
            # beta/alpha = -w[0]/w[1] ?? Depends on intersection form
            # Just show the H points
            pass

        # Simple: plot H positions on a line
        for ci, ch in enumerate(chambers):
            H = ch['H']
            ratio = H[1]/H[0] if H[0] != 0 else 99
            if ch['n_loci'] > 0:
                ax.plot(ratio, 0, 'o', ms=10)
                ax.annotate(f"C{ci+1}: {ch['P_t']}", xy=(ratio, 0),
                            fontsize=7, xytext=(0, 10), textcoords='offset points',
                            ha='center')
            else:
                ax.plot(ratio, 0, 'x', ms=8, color='gray')
        ax.axhline(0, color='black', lw=0.5)
        ax.set_xlabel("β/α")
        ax.set_title(f"c₁={c1}, c₂={c2}, dim={data['dim_M']}")
        ax.set_yticks([])

        # Table
        ax2.axis('off')
        text_lines = []
        for ci, ch in enumerate(chambers):
            if ch['n_loci'] == 0:
                continue
            text_lines.append(f"━━━ Cámara C{ci+1}: H={ch['H']}, P_t={ch['P_t']}, χ={ch['chi']} ━━━")
            for bi, b in enumerate(ch['bundles']):
                pesos_str = ", ".join(f"({w[0]},{w[1]})" for w in b['pesos'])
                import re
                pat_raw = b['pattern']
                if 'frozenset' in pat_raw:
                    groups = re.findall(r'frozenset\(\{([^}]*)\}\)', pat_raw)
                    pat_nice = "|".join(g.replace(' ', '') for g in groups)
                else:
                    pat_nice = pat_raw
                text_lines.append(f"  #{bi+1}: A={b['A']} Δ={b['deltas']} pat={pat_nice}")
                text_lines.append(f"       Ext¹: {pesos_str}  n₊={b['n_i']}")
            text_lines.append("")
        ax2.text(0.02, 0.98, "\n".join(text_lines), transform=ax2.transAxes,
                 fontsize=7, fontfamily='monospace',
                 verticalalignment='top')
    else:
        # rho >= 4: el panel GEOMETRICO solo existe para rho <= 3, pero el
        # detalle de fibrados -- que es el objeto de esta herramienta -- no
        # depende de rho.  Se dibuja a ancho completo.
        # (Para rho = 4 la imagen de las camaras la hace chambers_general.py
        # delegando en plot_chambers_slice.py.)
        nonempty = [ch for ch in chambers if ch['n_loci'] > 0]
        text_lines = []
        for ci, ch in enumerate(chambers):
            if ch['n_loci'] == 0:
                continue
            head = (f"━━━ Cámara C{ci+1}: H={ch['H']}, P_t={ch['P_t']}, "
                    f"χ={ch['chi']}")
            if ch.get('n_isolated') is not None:
                head += (f", {ch['n_isolated']} pts aislados"
                         f" + {ch.get('n_components', 0)} comp. dim>0")
            text_lines.append(head + " ━━━")
            # que se vea DE UN VISTAZO que estratos forman cada componente
            for cmp_ in (ch.get('components') or []):
                gen = cmp_.get('generic_stratum')
                bnd = cmp_.get('boundary_strata') or []
                frag = f"#{gen+1} (genérico)" if gen is not None else "?"
                if bnd:
                    frag += " + " + ", ".join(f"#{j+1}" for j in bnd) + " (borde)"
                text_lines.append(
                    f"    {cmp_.get('label','?')} = {cmp_.get('how','')}"
                    f"   dim {cmp_.get('dim')}, n₊={cmp_.get('n_plus')},"
                    f" b={cmp_.get('b')}, n_free={cmp_.get('n_free')},"
                    f" w={cmp_.get('w')}")
                text_lines.append(f"         estratos: {frag}")
            import re
            for bi, b in enumerate(ch['bundles']):
                pesos_str = ", ".join(f"({w[0]},{w[1]})" for w in b['pesos'])
                pat_raw = b['pattern']
                if 'frozenset' in pat_raw:
                    groups = re.findall(r'frozenset\(\{([^}]*)\}\)', pat_raw)
                    pat_nice = "|".join(g.replace(' ', '') for g in groups)
                else:
                    pat_nice = pat_raw
                role = b.get('role')
                comp = b.get('comp')
                if role == 'punto':
                    tag = '[punto]   '
                elif role == 'generico':
                    tag = f'[{comp} genér]'
                elif role == 'borde':
                    tag = f'[{comp} borde]' if comp else '[borde  ??]'
                else:
                    tag = ''
                text_lines.append(f"  {tag:<13} #{bi+1}: A={b['A']} "
                                  f"Δ={b['deltas']} pat={pat_nice}")
                extra = ""
                if role in ('generico', 'borde'):
                    extra = (f"  (b-3)+n_free={max(b.get('b', 3)-3, 0)}"
                             f"+{b.get('n_free', 0)}={b.get('rule_lhs')}"
                             f" vs n0={b['n_zero']}")
                text_lines.append(f"       Ext¹: {pesos_str}  n₊={b['n_i']}"
                                  f"{extra}")
            text_lines.append("")
        nlines = max(len(text_lines), 1)
        # ~7pt de fuente a interlineado 1.2 son ~0.117 pulgadas por linea
        fig = plt.figure(figsize=(13, max(3.5, 0.125 * nlines)))
        ax2 = fig.add_subplot(111)
        ax2.axis('off')
        ax2.set_title(f"detalle de fibrados por cámara  (Pic rank {k}: la "
                      f"sección es de dimensión {k-1}, sin panel geométrico)",
                      fontsize=10)
        ax2.text(0.01, 0.99, "\n".join(text_lines), transform=ax2.transAxes,
                 fontsize=7, fontfamily='monospace', verticalalignment='top')

    outfile = sys.argv[1].replace('.json', '_detail.png')
    fig.tight_layout()
    fig.savefig(outfile, dpi=140, bbox_inches='tight')
    print(f"Guardado en {outfile}")


if __name__ == "__main__":
    main()
