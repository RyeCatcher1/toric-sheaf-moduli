"""Search lattice polygons P whose minimal-resolution toric surface S has a
non-Walter polarization: width_u(P) > perimeter(P) for every ruling direction
u (both u and -u rays of S).  Then H = P (nef) perturbed to ample has
H.(K+f) = width_f - perimeter > 0 for all rulings f."""
import sys, math, itertools
from math import gcd

def det(a, b): return a[0]*b[1] - a[1]*b[0]

def resolve_cone(r1, r2):
    """Rays strictly between r1 and r2 (ccw, det>0) in the minimal resolution."""
    out = []
    while det(r1, r2) > 1:
        # w0 with det(r1, w0) = 1
        x, y = r1
        # solve x*w1 - y*w0 = 1  -> extended gcd
        g, s, t = egcd(x, -y)          # x*s + (-y)*t = g = +-1
        w0 = (t * g, s * g)            # det(r1,w0) = x*s*g - y*t*g = g*g = 1
        assert det(r1, w0) == 1
        d = det(r1, r2)
        tt = -(det(w0, r2) // d)        # smallest t with det(w0+t r1, r2) >= 0
        if det((w0[0]+tt*r1[0], w0[1]+tt*r1[1]), r2) < 0: tt += 1
        while det((w0[0]+(tt-1)*r1[0], w0[1]+(tt-1)*r1[1]), r2) >= 0: tt -= 1
        w = (w0[0]+tt*r1[0], w0[1]+tt*r1[1])
        out.append(w); r1 = w
    return out

def egcd(a, b):
    if b == 0: return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x, y = egcd(b, a % b)
    return g, y, x - (a // b) * y

def prim(v):
    g = gcd(abs(v[0]), abs(v[1])); return (v[0]//g, v[1]//g)

def analyse(verts):
    """verts ccw.  Returns (perimeter, rays of min resolution, opposite pairs,
    min over pairs of width - perimeter)."""
    m = len(verts)
    edges = [(verts[(i+1)%m][0]-verts[i][0], verts[(i+1)%m][1]-verts[i][1]) for i in range(m)]
    per = sum(gcd(abs(a), abs(b)) for a, b in edges)
    normals = [prim((-e[1], e[0])) for e in edges]      # inward normals, ccw order
    rays = []
    for i in range(m):
        r1, r2 = normals[i], normals[(i+1)%m]
        rays.append(r1)
        rays.extend(resolve_cone(r1, r2))
    rs = set(rays)
    pairs = [u for u in rays if (-u[0], -u[1]) in rs and u > (-u[0], -u[1])]
    def width(u):
        vals = [u[0]*x + u[1]*y for x, y in verts]; return max(vals) - min(vals)
    slack = min((width(u) - per for u in pairs), default=None)
    return per, rays, pairs, slack

def selfint_from_rays(rays):
    n = len(rays); s = []
    for i in range(n):
        p, c, q = rays[i-1], rays[i], rays[(i+1) % n]
        sx, sy = p[0]+q[0], p[1]+q[1]
        a = sx // c[0] if c[0] else sy // c[1]
        assert (a*c[0], a*c[1]) == (sx, sy)
        s.append(-a)
    return tuple(s)


def convex_hull(pts):
    pts = sorted(set(pts))
    def half(P):
        h = []
        for p in P:
            while len(h) >= 2 and det((h[-1][0]-h[-2][0], h[-1][1]-h[-2][1]), (p[0]-h[-1][0], p[1]-h[-1][1])) <= 0:
                h.pop()
            h.append(p)
        return h
    lo = half(pts); up = half(pts[::-1])
    return lo[:-1] + up[:-1]

if __name__ == "__main__":
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    best = []; seen = 0
    # triangles (0,0),(a,b),(c,d) and quadrilaterals with one more vertex
    for a, b, c, d in itertools.product(range(-R, R+1), repeat=4):
        if det((a, b), (c, d)) <= 0: continue
        V = [(0, 0), (a, b), (c, d)]
        per, rays, pairs, slack = analyse(V)
        seen += 1
        if slack is None: continue
        best.append((slack / per, slack, per, len(rays), V, pairs))
    best.sort(key=lambda t: -t[0])
    print(f"triangles examined {seen}")
    for row in best[:12]:
        print(f"slack/per={row[0]:+.3f} slack={row[1]} per={row[2]} n_rays={row[3]} P={row[4]} pairs={row[5]}")
