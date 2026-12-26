"""
betti_general.py — Betti numbers of M(r=2) on any smooth toric surface.

Usage:
  python betti_general.py --rays "(1,0),(0,1),(-1,0),(0,-1)" --H "1,1" --c1 "1,0" --c2 1
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import sys, os, time, argparse, re
from math import comb
from fractions import Fraction
from itertools import product as iterproduct
sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'calculo_numeros_de_betti'))
import numpy as np
from toric_stability import Fan, KlyachkoFiltration, KlyachkoBundle
from betti_helpers import compute_E_intersection, m_from_E_intersection, classify_weights_fast
from singularity_enum import enumerate_same_cone_configs
from fast_arith import (ext1_from_m, c2_closed, stable_patterns,
                        stable_patterns_rgs, stable_patterns_rgs_bb,
                        cone_structure, rgs_to_pattern, rgs_labels,
                        c2_closed_lab)

def normalize_rays(rays):
    """GL_2(Z) change of coordinates sending rays[0], rays[1] to e1, e2.

    build_fan_from_rays writes D1 and D2 in the Pic basis {D3..De} through the
    linear relations  sum_i <m, v_i> D_i = 0  ASSUMING v_1 = (1,0), v_2 = (0,1).
    For any other first pair (e.g. the blowup generators, which insert a ray
    between rays[0] and rays[1]) those relations silently fail, and every
    intersection number -- hence stability, c2, Ext^1 -- comes out wrong.
    Since the first cone is smooth, rays[0], rays[1] is a Z-basis, and the
    toric surface is unchanged by this change of lattice coordinates.
    Identity on every fan that already starts with (1,0), (0,1)."""
    (a, b), (c, d) = rays[0], rays[1]
    det = a * d - b * c                     # +-1 by smoothness; 1/det == det
    return [(det * (d * x - c * y), det * (-b * x + a * y)) for x, y in rays]


def build_fan_from_rays(rays):
    e = len(rays)
    cones = [(i, (i+1)%e) for i in range(e)]
    for i,j in cones:
        det = rays[i][0]*rays[j][1]-rays[i][1]*rays[j][0]
        assert abs(det)==1, f"Not smooth at cone ({i},{j}): det={det}"
    rays = normalize_rays(rays)
    k = e-2
    pic_basis = [f"D{i+1}" for i in range(2,e)]
    # D_i in Pic basis {D3,...,De}
    D_in_basis = []
    D_in_basis.append([-rays[i][0] for i in range(2,e)])  # D1
    D_in_basis.append([-rays[i][1] for i in range(2,e)])  # D2
    for i in range(2,e):
        d=[0]*k; d[i-2]=1; D_in_basis.append(d)  # D3,...,De
    # Self-intersections
    self_int = []
    for i in range(e):
        p,c,n = rays[(i-1)%e], rays[i], rays[(i+1)%e]
        a = -(p[0]+n[0])/c[0] if c[0]!=0 else -(p[1]+n[1])/c[1]
        self_int.append(int(round(a)))
    # Raw intersection: D_i . D_j (0-indexed)
    def raw_int(i,j):
        if i==j: return self_int[i]
        if (j-i)%e==1 or (i-j)%e==1: return 1  # adjacent
        return 0
    # Intersection matrix on Pic basis: int_matrix[a][b] = D_{a+2} . D_{b+2}
    int_matrix = [[raw_int(a+2, b+2) for b in range(k)] for a in range(k)]
    # Ray classes
    ray_classes={}
    for i in range(e):
        rc=[(Fraction(D_in_basis[i][j]),j) for j in range(k) if D_in_basis[i][j]!=0]
        ray_classes[i] = rc if rc else [(Fraction(0),0)]
    # Intersection function: expand to raw D-coordinates and use raw_int
    def intersect(d1, d2):
        # d1, d2 in Pic basis {D3,...,De} → expand to raw D1,...,De coords
        # raw_coord[i] = coefficient of D_{i+1} in the divisor
        raw1 = [0]*e
        raw2 = [0]*e
        for j in range(k):
            for i in range(e):
                raw1[i] += d1[j] * D_in_basis[i][j] if j < k else 0
                raw2[i] += d2[j] * D_in_basis[i][j] if j < k else 0
        # Wait, this is circular. D_in_basis[i][j] is the j-th Pic-basis coord of D_i.
        # To go from Pic coords back to raw: a Pic vector (c3,...,ce) means c3*D3+...+ce*De.
        # In raw coords: raw[i] = sum_j d[j] * (1 if i==j+2 else 0)... no.
        # Actually Pic basis IS D3,...,De. So d = (c0,...,c_{k-1}) means c0*D3+c1*D4+...
        # In raw coords: raw[j+2] = c_j for j=0..k-1, and raw[0]=raw[1]=0.
        # BUT D1 and D2 are expressed as combinations of D3,...,De via relations!
        # So a Pic-basis vector just directly gives coefficients of D3,...,De.
        # The intersection of sum_j c_j*D_{j+2} with sum_l d_l*D_{l+2} is:
        # sum_{j,l} c_j*d_l * raw_int(j+2, l+2)
        t = Fraction(0)
        for a in range(k):
            for b in range(k):
                t += Fraction(d1[a]) * Fraction(d2[b]) * raw_int(a+2, b+2)
        return t
    return Fan(rays,cones,pic_basis,ray_classes,intersect), D_in_basis, int_matrix

def compute_dual_basis(n1,n2):
    inv=np.linalg.inv(np.array([[n1[0],n1[1]],[n2[0],n2[1]]],dtype=float))
    return (int(round(inv[0,0])),int(round(inv[1,0]))),(int(round(inv[0,1])),int(round(inv[1,1])))

def compute_ext1_reference(bundle,fan):
    """Version original con sympy; oraculo de test_fast_arith.py."""
    from sympy import symbols,expand,cancel
    t1,t2=symbols('t1 t2')
    expr=1
    for ci in range(fan.num_cones()):
        r1,r2=fan.cones[ci]; o1,o2=compute_dual_basis(fan.rays[r1],fan.rays[r2])
        m_dict=m_from_E_intersection(compute_E_intersection(bundle,ci,padding=6))
        E=0
        for(i,j),m in m_dict.items():
            if m==0:continue
            E+=m*t1**(i*o1[0]+j*o2[0])*t2**(i*o1[1]+j*o2[1])
        Eb=E.subs({t1:1/t1,t2:1/t2})
        d=(1-t1**(-o1[0])*t2**(-o1[1]))*(1-t1**(-o2[0])*t2**(-o2[1]))
        expr-=E*Eb/d
    r=expand(cancel(expr)); result={}
    for mono,c in r.as_coefficients_dict().items():
        p=mono.as_powers_dict(); result[(int(p.get(t1,0)),int(p.get(t2,0)))]=int(c)
    return {k:v for k,v in result.items() if v!=0}

def compute_ext1_with_m_reference(fan,m_dicts):
    """Version original con sympy; oraculo de test_fast_arith.py."""
    from sympy import symbols,expand,cancel
    t1,t2=symbols('t1 t2')
    expr=1
    for ci in range(fan.num_cones()):
        r1,r2=fan.cones[ci]; o1,o2=compute_dual_basis(fan.rays[r1],fan.rays[r2])
        E=0
        for(i,j),m in m_dicts[ci].items():
            if m==0:continue
            E+=m*t1**(i*o1[0]+j*o2[0])*t2**(i*o1[1]+j*o2[1])
        Eb=E.subs({t1:1/t1,t2:1/t2})
        d=(1-t1**(-o1[0])*t2**(-o1[1]))*(1-t1**(-o2[0])*t2**(-o2[1]))
        expr-=E*Eb/d
    r=expand(cancel(expr)); result={}
    for mono,c in r.as_coefficients_dict().items():
        p=mono.as_powers_dict(); result[(int(p.get(t1,0)),int(p.get(t2,0)))]=int(c)
    return {k:v for k,v in result.items() if v!=0}

def compute_ext1(bundle,fan):
    """Caracter de Ext^1(E,E) para un fibrado: aritmetica entera exacta
    (fast_arith.ext1_from_m), mismo resultado que compute_ext1_reference."""
    md={ci:m_from_E_intersection(compute_E_intersection(bundle,ci,padding=6))
        for ci in range(fan.num_cones())}
    return ext1_from_m(fan.rays,fan.cones,md)

def compute_ext1_with_m(fan,m_dicts):
    """Caracter de Ext^1 a partir de las m_sigma: aritmetica entera exacta,
    mismo resultado que compute_ext1_with_m_reference."""
    return ext1_from_m(fan.rays,fan.cones,m_dicts)

def build_bundle(fan,A_vals,deltas,lines):
    r=2; filts={}
    for i in range(fan.num_rays()):
        A,d=A_vals[i],deltas[i]
        if d==0: levels={-A:np.eye(r)}
        else:
            kf,kd,kz=-(A+d),-(A+d)+1,-A
            if kd<=kz: levels={kf:np.eye(r),kd:lines[i],kz:lines[i]}
            else: levels={kf:np.eye(r),kz:lines[i]}
        filts[i]=KlyachkoFiltration(r,levels)
    return KlyachkoBundle(fan,r,filts)

def search_stable_reference(fan,D_in_basis,int_matrix,target_c1,H_basis,max_delta=10,
                            c2_keep=None):
    """Version original (bucle sobre cajas y todas las particiones);
    oraculo de test_fast_arith.py."""
    e=fan.num_rays(); k=len(fan.pic_basis)
    def ivec(d1,d2):
        t=0
        for a in range(k):
            for b in range(k): t+=d1[a]*d2[b]*int_matrix[a][b]
        return t
    h_weights=[ivec(H_basis,D_in_basis[i]) for i in range(e)]
    print(f"  H.D_i = {h_weights}"); sys.stdout.flush()
    assert all(h>0 for h in h_weights)
    L=[np.array([[1.0,float(i)]]) for i in range(e)]
    cones=fan.cones

    def sl(r1,r2,pat):
        if pat is None or pat=='single': return False
        for g in pat:
            if r1 in g and r2 in g: return True
        return False

    def c2_arith(A_vals,deltas,pat):
        ch1=[0]*k
        for i in range(e):
            w=2*A_vals[i]+deltas[i]
            for j in range(k): ch1[j]-=w*D_in_basis[i][j]
        sA=[sum(A_vals[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
        sAD=[sum((A_vals[i]+deltas[i])*D_in_basis[i][j] for i in range(e)) for j in range(k)]
        t1=Fraction(ivec(sA,sA),2); t2=Fraction(ivec(sAD,sAD),2)
        pi=0
        for ci,(r1,r2) in enumerate(cones):
            a1,a2,dd1,dd2=A_vals[r1],A_vals[r2],deltas[r1],deltas[r2]
            leq=sl(r1,r2,pat)
            for j in range(1,3):
                for l1 in range(a1-1,a1+dd1+1):
                    for l2 in range(a2-1,a2+dd2+1):
                        def dv(l,a,dd): return 0 if l<a else(2 if(dd==0 or l>=a+dd) else 1)
                        dr1,dr2=dv(l1,a1,dd1),dv(l2,a2,dd2)
                        def chi(d1,d2):
                            if d1==0 or d2==0:return 0
                            if d1==2 and d2==2:return 2
                            if d1==2:return d2
                            if d2==2:return d1
                            return 1 if leq else 0
                        cv=chi(dr1,dr2)
                        if cv>=j:continue
                        rok=any(chi(dv(l1p,a1,dd1),dr2)>=j for l1p in range(l1,a1+dd1+1))
                        if not rok:continue
                        cok=any(chi(dr1,dv(l2p,a2,dd2))>=j for l2p in range(l2,a2+dd2+1))
                        if cok:pi+=1
        ch2=t1+t2-pi; c1sq=ivec(ch1,ch1)
        return ch1,int(Fraction(c1sq,2)-ch2)

    def gen_pats(active):
        n=len(active)
        if n==0:return[None]
        if n==1:return['single']
        def rgs(length):
            if length==0:yield[];return
            def h(c,mx):
                if len(c)==length:yield list(c);return
                for v in range(mx+1):c.append(v);yield from h(c,max(mx,v+1));c.pop()
            yield from h([],0)
        res=[]
        for rg in rgs(n):
            gr={}
            for idx,val in enumerate(rg): gr.setdefault(val,[]).append(active[idx])
            res.append(tuple(frozenset(g) for g in gr.values()))
        return res

    results=[]; t0=time.time()
    for deltas in iterproduct(*([range(0,max_delta+1)]*e)):
        if sum(deltas)==0:continue
        A_vals=[0,0]+[0]*(e-2); valid=True
        for j in range(k):
            num=-(target_c1[j]+deltas[0]*D_in_basis[0][j]+deltas[1]*D_in_basis[1][j]+deltas[j+2])
            if num%2!=0:valid=False;break
            A_vals[j+2]=num//2
        if not valid:continue
        A_vals=tuple(A_vals); active=[i for i in range(e) if deltas[i]>0]
        seen=set()
        for pat in gen_pats(active):
            pkey=frozenset(frozenset(g) for g in pat) if pat not in(None,'single') else pat
            if pkey in seen:continue
            seen.add(pkey)
            weighted=[h_weights[i]*deltas[i] for i in range(e)]; total=sum(weighted)
            if total==0:continue
            stable=True
            if pat is None or pat=='single':
                # Un solo grupo => E se descompone como suma de dos fibrados
                # de linea; el propio criterio 2*sum_{i in g} h_i D_i < total
                # da 2 h_i D_i < h_i D_i, falso. Nunca estable.
                stable=False
            else:
                for g in pat:
                    if 2*sum(weighted[i] for i in g if deltas[i]>0)>=total:stable=False;break
            if not stable:continue
            _,c2=c2_arith(A_vals,deltas,pat)
            if c2_keep is not None and c2 not in c2_keep:continue
            la=[None]*e
            if pat not in(None,'single'):
                li=0
                for g in pat:
                    for r in g:la[r]=L[li]
                    li+=1
            elif pat=='single' and len(active)==1: la[active[0]]=L[0]
            results.append({'A':A_vals,'deltas':deltas,'pattern':pat,'c2':c2,'lines':la})
    print(f"    Found {len(results)} total ({time.time()-t0:.1f}s)"); sys.stdout.flush()
    return results

def delta_vectors_parity(e,k,max_delta,target_c1,D_in_basis):
    """Genera SOLO los vectores de deltas para los que los A_i salen enteros.

    POR QUE EXISTE LA CONDICION.  En el dato de Klyachko de un haz de rango 2,
    el rayo i tiene su filtracion con dos saltos, en A_i y en A_i + Delta_i, y

        c_1(E) = - sum_i (2 A_i + Delta_i) D_i .

    Con la normalizacion de gauge A_0 = A_1 = 0 y tomando D_2..D_{e-1} como
    base de Picard (asi D_i[j] = delta_{i-2,j} para i >= 2), la componente j
    de esa igualdad es

        c_1[j] = -(Delta_0 D_0[j] + Delta_1 D_1[j]) - 2 A_{j+2} - Delta_{j+2}

    luego   2 A_{j+2} = -( c_1[j] + Delta_0 D_0[j] + Delta_1 D_1[j]
                           + Delta_{j+2} ).

    Los saltos A_i son ENTEROS, asi que el parentesis tiene que ser par:

        Delta_{j+2}  ==  c_1[j] + Delta_0 D_0[j] + Delta_1 D_1[j]   (mod 2).

    O sea: elegidos Delta_0 y Delta_1, la PARIDAD de cada Delta_{j+2} queda
    determinada, y de forma independiente para cada j.

    El bucle original recorria (max_delta+1)^e vectores y descartaba los que
    fallaban esta prueba; con 12 rayos y max_delta=4 son 244 140 625 para
    quedarse con ~1.5 millones.  Aqui se generan directamente los validos.

    El ORDEN es el mismo que el del iterproduct original restringido a los
    validos: Delta_0 y Delta_1 siguen siendo las coordenadas exteriores y el
    resto va en orden lexicografico, y restringir cada coordenada a un
    subconjunto preserva el orden lexicografico de las tuplas que sobreviven.
    """
    # max_delta puede ser un tope por rayo (effective_bound.ray_bounds)
    top=(max_delta,)*e if isinstance(max_delta,int) else tuple(max_delta)
    for d0 in range(top[0]+1):
        for d1 in range(top[1]+1):
            cols=[]
            for j in range(k):
                par=(target_c1[j]+d0*D_in_basis[0][j]+d1*D_in_basis[1][j])%2
                cols.append(range(par,top[j+2]+1,2))
            for rest in iterproduct(*cols):
                if d0==0 and d1==0 and not any(rest):
                    continue
                yield (d0,d1)+rest


def search_stable(fan,D_in_basis,int_matrix,target_c1,H_basis,max_delta=10,
                  c2_keep=None):
    """Fibrados de rango 2 mu-estables con c_1 = target_c1 y Delta_i <= max_delta.

    Mismo resultado, en el mismo orden, que search_stable_reference, pero:
      * c_2 por la formula cerrada (fast_arith.c2_closed) en vez del bucle
        sobre las cajas de cada cono;
      * solo se generan las particiones estables (fast_arith.stable_patterns).
    """
    e=fan.num_rays(); k=len(fan.pic_basis)
    def ivec(d1,d2):
        t=0
        for a in range(k):
            for b in range(k): t+=d1[a]*d2[b]*int_matrix[a][b]
        return t
    h_weights=[ivec(H_basis,D_in_basis[i]) for i in range(e)]
    print(f"  H.D_i = {h_weights}"); sys.stdout.flush()
    assert all(h>0 for h in h_weights)
    L=[np.array([[1.0,float(i)]]) for i in range(e)]
    cones=[tuple(c) for c in fan.cones]

    results=[]; t0=time.time()
    if c2_keep is not None and c2_keep:
        # Con el discriminante acotado, cada rayo cumple una desigualdad que
        # solo involucra a sus dos vecinos (effective_bound.gap_bounds): el
        # recorrido por rayos evita casi todos los vectores Delta.
        from effective_bound import gap_bounds, intersection_matrix, stable_data
        from math import gcd
        M=intersection_matrix([tuple(r) for r in fan.rays])
        g=0
        for x in h_weights: g=gcd(g,x)
        hw=[x//g for x in h_weights]
        H2=Fraction(ivec(H_basis,H_basis),g*g)
        c1D=[ivec(target_c1,D_in_basis[i]) for i in range(e)]
        c1sq=ivec(target_c1,target_c1)
        top=(max_delta,)*e if isinstance(max_delta,int) else tuple(max_delta)
        dmax=4*max(c2_keep)-c1sq
        B=gap_bounds(M,hw,H2,dmax,c1D)
        par=lambda d0,d1:[0,0]+[(target_c1[j]+d0*D_in_basis[0][j]+d1*D_in_basis[1][j])%2
                                for j in range(k)]
        data=([] if dmax<0 or min(B)<0 else
              stable_data(M,hw,B,top,c1D,par,max(0,4*min(c2_keep)-c1sq),dmax))
        for deltas,lab,q in data:
            c2=(q+c1sq)//4
            if (q+c1sq)%4 or c2 not in c2_keep:continue
            A_vals=(0,0)+tuple(-(target_c1[j]+deltas[0]*D_in_basis[0][j]
                                 +deltas[1]*D_in_basis[1][j]+deltas[j+2])//2 for j in range(k))
            active=[i for i in range(e) if deltas[i]>0]
            rg=[lab[i] for i in active]
            la=[L[x] if x>=0 else None for x in lab]
            results.append({'A':A_vals,'deltas':deltas,
                            'pattern':rgs_to_pattern(rg,max(rg)+1,active),'c2':c2,'lines':la})
        print(f"    Found {len(results)} total ({time.time()-t0:.1f}s)"); sys.stdout.flush()
        return results
    for deltas in delta_vectors_parity(e,k,max_delta,target_c1,D_in_basis):
        if sum(deltas)==0:continue
        A_vals=[0,0]+[0]*(e-2); valid=True
        for j in range(k):
            num=-(target_c1[j]+deltas[0]*D_in_basis[0][j]+deltas[1]*D_in_basis[1][j]+deltas[j+2])
            if num%2!=0:valid=False;break
            A_vals[j+2]=num//2
        if not valid:continue
        A_vals=tuple(A_vals); active=[i for i in range(e) if deltas[i]>0]
        weighted=[h_weights[i]*deltas[i] for i in range(e)]; total=sum(weighted)
        if c2_keep is None:
            pats=stable_patterns(active,weighted,total)
            if not pats:continue
            sA=[sum(A_vals[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
            sAD=[sum((A_vals[i]+deltas[i])*D_in_basis[i][j] for i in range(e)) for j in range(k)]
            base=ivec(sA,sAD)
            for pat in pats:
                c2=c2_closed(A_vals,deltas,pat,cones,base)
                la=[None]*e
                li=0
                for g in pat:
                    for r in g:la[r]=L[li]
                    li+=1
                results.append({'A':A_vals,'deltas':deltas,'pattern':pat,'c2':c2,'lines':la})
        else:
            # RUTA RAPIDA: se recorre la restricted growth string, se calcula
            # c_2 con etiquetas O(1) y SOLO se materializa la particion (los
            # frozensets y la asignacion de rectas) si el c_2 esta en el
            # conjunto que el llamante va a usar.  Mismo resultado que la
            # rama de arriba, filtrado por c2 in c2_keep.
            if len(active)<3:continue
            sA=[sum(A_vals[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
            sAD=[sum((A_vals[i]+deltas[i])*D_in_basis[i][j] for i in range(e)) for j in range(k)]
            base=ivec(sA,sAD)
            # c_2 = base + pi(pat), con pi = peso del CORTE.  Se poda el arbol
            # con  pi_dec <= pi_final <= pi_dec + W_und  (ver
            # fast_arith.stable_patterns_rgs_bb).  La ventana es la envolvente
            # de los c2 utiles; la pertenencia exacta se sigue comprobando.
            inc,Wtot=cone_structure(active,deltas,cones)
            lo=min(c2_keep)-base; hi=max(c2_keep)-base
            for rg,nb in stable_patterns_rgs_bb(active,weighted,total,inc,Wtot,lo,hi):
                lab=rgs_labels(rg,active,e)
                c2=c2_closed_lab(deltas,lab,cones,base)
                if c2 not in c2_keep:continue
                pat=rgs_to_pattern(rg,nb,active)
                la=[None]*e
                li=0
                for g in pat:
                    for r in g:la[r]=L[li]
                    li+=1
                results.append({'A':A_vals,'deltas':deltas,'pattern':pat,'c2':c2,'lines':la})
    print(f"    Found {len(results)} total ({time.time()-t0:.1f}s)"); sys.stdout.flush()
    return results

def enumerate_d_configs(bundle,d):
    fan=bundle.fan; nc=len(fan.cones)
    cache={}
    for ci in range(nc):
        for kk in range(d+1):
            cache[(ci,kk)]=[((),0)] if kk==0 else enumerate_same_cone_configs(bundle,ci,kk)
    def parts(total,n):
        if n==1:yield(total,);return
        for i in range(total+1):
            for rest in parts(total-i,n-1):yield(i,)+rest
    results=[]
    for par in parts(d,nc):
        for combo in iterproduct(*[cache[(ci,par[ci])] for ci in range(nc)]):
            pos={}; nf=0
            for ci,(p,n) in enumerate(combo):
                if p:pos[ci]=p
                nf+=n
            results.append({'positions':pos,'n_free':nf,'partition':par})
    return results

def fmt_ext1(ext1):
    """Formatea el caracter de Ext^1 como polinomio de Laurent en t1,t2."""
    if not ext1:
        return "0"
    terms=[]
    for (e1,e2),c in sorted(ext1.items()):
        if c==0:continue
        parts=[]
        if e1==1:parts.append("t1")
        elif e1==-1:parts.append("t1^-1")
        elif e1!=0:parts.append(f"t1^{e1}")
        if e2==1:parts.append("t2")
        elif e2==-1:parts.append("t2^-1")
        elif e2!=0:parts.append(f"t2^{e2}")
        mono="*".join(parts) if parts else "1"
        terms.append(mono if c==1 else f"{c}*{mono}")
    return " + ".join(terms)


def _report_locus(idx,d,vb,ext1,wc,cfg=None):
    """Imprime los datos de un punto fijo: Kool, pesos de Ext^1, n_i, n_0."""
    ws=[]
    for w,c in sorted((ext1 or {}).items()):
        if c>0:ws.extend([tuple(w)]*c)
    ni=wc['n_i'];n0=wc['zero']
    print(f"    [locus {idx}] d={d}  A={tuple(vb['A'])}  Delta={tuple(vb['deltas'])}")
    print(f"        pattern = {vb['pattern']}")
    if cfg is not None:
        print(f"        singularidades: partition={cfg['partition']} "
              f"positions={cfg['positions']} n_free={cfg['n_free']}")
    print(f"        Ext^1 = {fmt_ext1(ext1)}")
    print(f"        pesos  = {ws}   (dim Ext^1 = {len(ws)})")
    print(f"        n_i={ni}  n+={wc.get('positive','?')}  n-={wc.get('negative','?')}  n0={n0}")
    tipo="punto aislado" if n0==0 else f"(P^1)^{n0}"
    contrib=f"t^{2*ni}" if n0==0 else f"t^{2*ni}*(1+t^2)^{n0}"
    print(f"        locus: {tipo}   aporta: {contrib}")
    sys.stdout.flush()


def compute_betti(rays,H_basis,target_c1,c2_target,max_delta=10,show_loci=False,
                  mode=None,md_max=14,lang="es"):
    """mode=None: un solo max_delta, sin mas (comportamiento original).
    mode="bound"|"converge"|"fixed": ver effective_bound.py; imprime por que
    se detuvo la busqueda."""
    fan,D_in_basis,int_matrix=build_fan_from_rays(rays)
    e=len(rays);k=len(fan.pic_basis)
    def iv(d1,d2):
        t=0
        for a in range(k):
            for b in range(k):t+=d1[a]*d2[b]*int_matrix[a][b]
        return t
    c1H=iv(target_c1,H_basis);c1sq=iv(target_c1,target_c1);Hsq=iv(H_basis,H_basis)
    exp_dim=4*c2_target-c1sq-3
    print(f"Surface: {e} rays, Pic rank {k}")
    print(f"  c1.H={c1H}, c1^2={c1sq}, H^2={Hsq}, c2={c2_target}, exp dim={exp_dim}")
    sys.stdout.flush()
    # Bogomolov: c2_base >= c1^2/4 for a semistable sheaf to exist, so the
    # torsion (singularity) layers go up to d = c2_target - ceil(c1^2/4),
    # not just c2_target-1 (which silently skipped the c2_base=0 layer, and
    # any further negative c2_base layers, even when they hold stable
    # bundles).
    min_c2_base=-(-c1sq//4)
    max_d=max(0,c2_target-min_c2_base); all_ni=[]; entries=[]
    stop=None
    if mode is not None:
        from loci_cache import get_loci_mode
        data=get_loci_mode(rays,H_basis,target_c1,c2_target,mode,max_delta,md_max)
        stop=data['stop']
        for layer in data['layers']:
            d=layer['d']
            print(f"  d={d}: VBs with c2={layer['c2_base']}: {len(layer['entries'])} loci")
            for en in layer['entries']:
                cfg=en.get('config') or {}
                all_ni.append((en['n_i'],en['n_zero']))
                entries.append({'n_zero':en['n_zero'],'n_plus':en['n_i'],
                                'deltas':en['deltas'],'pattern':en['pattern'],
                                'n_free':cfg.get('n_free',0)})
                if show_loci:
                    wc={'n_i':en['n_i'],'zero':en['n_zero'],
                        'positive':en['n_plus'],'negative':en['n_minus']}
                    _report_locus(len(all_ni),d,en,en['ext1_weights'],wc,cfg if d else None)
    for d in range(max_d+1 if mode is None else 0):
        c2b=c2_target-d
        print(f"\n  d={d}: VBs with c2={c2b}..."); sys.stdout.flush()
        vbs=[v for v in search_stable(fan,D_in_basis,int_matrix,target_c1,H_basis,max_delta) if v['c2']==c2b]
        print(f"    {len(vbs)} VBs for this layer"); sys.stdout.flush()
        for vb in vbs:
            bundle=build_bundle(fan,vb['A'],vb['deltas'],vb['lines'])
            if d==0:
                ext1=compute_ext1(bundle,fan)
                wc=classify_weights_fast(ext1) if ext1 else {'n_i':0,'zero':0}
                all_ni.append((wc['n_i'],wc['zero']))
                entries.append({'n_zero':wc['zero'],'n_plus':wc['n_i'],
                                'deltas':vb['deltas'],'pattern':str(vb['pattern']),
                                'n_free':0})
                if show_loci:
                    _report_locus(len(all_ni),d,vb,ext1,wc)
            else:
                nc=fan.num_cones()
                cfgs=enumerate_d_configs(bundle,d)
                print(f"      {len(cfgs)} sing cfgs"); sys.stdout.flush()
                for cfg in cfgs:
                    bE={ci:compute_E_intersection(bundle,ci,padding=max(d+2,6)) for ci in range(nc)}
                    Em={}
                    for ci in range(nc):
                        em=dict(bE[ci])
                        if ci in cfg['positions']:
                            for pt in cfg['positions'][ci]:em[pt]=em.get(pt,0)-1
                        Em[ci]=em
                    md={ci:m_from_E_intersection(Em[ci]) for ci in range(nc)}
                    ext1=compute_ext1_with_m(fan,md)
                    wc=classify_weights_fast(ext1) if ext1 else {'n_i':0,'zero':0}
                    all_ni.append((wc['n_i'],wc['zero']))
                    entries.append({'n_zero':wc['zero'],'n_plus':wc['n_i'],
                                    'deltas':vb['deltas'],'pattern':str(vb['pattern']),
                                    'n_free':cfg.get('n_free',0)})
                    if show_loci:
                        _report_locus(len(all_ni),d,vb,ext1,wc,cfg)
    # OLD per-stratum rule (every stratum its own component, and that
    # component == (P^1)^{n_0}).  Both halves are wrong; kept for comparison.
    poincare={}
    for ni,n0 in all_ni:
        for kk in range(n0+1):
            deg=2*ni+2*kk; poincare[deg]=poincare.get(deg,0)+comb(n0,kk)
    betti_raw={kk:v for kk,v in sorted(poincare.items()) if v>0}

    # Correct Bialynicki-Birula assembly (see betti_bb.py / verify_bb.py).
    try:
        import betti_bb
        P,_c,_i,_s=betti_bb.assemble_entries(entries,betti_bb.HD_of(rays,H_basis))
        betti=betti_bb.betti_dict(P)
    except Exception as exc:
        print(f"  [warn] BB assembly failed ({exc}); falling back to raw")
        betti=dict(betti_raw)

    def _show(tag,b):
        ks=sorted(b); mk=ks[-1] if ks else 0
        pal=all(b.get(kk,0)==b.get(mk-kk,0) for kk in ks)
        terms=[f"{b[kk]}t^{kk}" if kk>0 else str(b[kk]) for kk in ks]
        print(f"  {tag}P_t = {' + '.join(terms) or '0'}"
              f"   chi={sum(b.values())}  palindromic={pal}")

    print(f"\n{'='*60}")
    print(f"  Loci={len(all_ni)}")
    _show("",betti)
    if betti_raw!=betti:
        _show("(old per-stratum rule, over-counts)  ",betti_raw)
    if stop is not None:
        from effective_bound import stop_line
        print("  "+stop_line(stop,lang))
        if not stop['even']:
            print("  "+betti_bb.check_line(rays,H_basis,target_c1,c2_target,betti,lang))
    print(f"{'='*60}"); sys.stdout.flush()
    return betti

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--rays",required=True)
    parser.add_argument("--H",required=True)
    parser.add_argument("--c1",required=True)
    parser.add_argument("--c2",type=int,required=True)
    from effective_bound import add_mode_args,resolve_mode
    add_mode_args(parser)
    parser.add_argument("--show-loci",action="store_true",
                        help="imprime Ext^1, pesos, n_i y n_0 de cada punto fijo")
    # permitir valores negativos en --c1 y --H  (argparse los toma como flags)
    argv=sys.argv[1:];fixed=[];i=0
    while i<len(argv):
        if argv[i] in ('--c1','--H') and i+1<len(argv):
            fixed.append(f"{argv[i]}={argv[i+1]}");i+=2
        else:
            fixed.append(argv[i]);i+=1
    args=parser.parse_args(fixed)
    rays=[(int(x),int(y)) for x,y in re.findall(r'\((-?\d+),\s*(-?\d+)\)',args.rays)]
    H=[int(x) for x in args.H.split(',')]
    c1=[int(x) for x in args.c1.split(',')]
    from effective_bound import cli_check
    cli_check(rays,H,c1)
    mode,md=resolve_mode(args)
    compute_betti(rays,H,c1,args.c2,md,show_loci=args.show_loci,mode=mode,
                  md_max=args.md_max)
