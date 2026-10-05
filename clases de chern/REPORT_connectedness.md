# ¿Puede M_{S,H}(2,c1,c2) ser disconexo en una superficie tórica?

## Resumen ejecutivo

Buscamos (S tórica lisa, H amplio, c1, c2) con `M_H(2,c1,c2)` disconexo
(= reducible, porque `M` es liso). **No encontramos ninguno.** En el camino:

| resultado | estado |
|---|---|
| `dim M = 0` ⇒ `#M ≤ 1` (el Paso 1 del plan nunca puede dar ejemplo) | **demostrado** (lema de Mukai) |
| en rango 2, `b_0` sólo cambia en *paredes rígidas*, donde nace/muere una componente `≅ P^{dim M}` | **demostrado** (vía Ellingsrud–Göttsche) |
| toda componente de `M_H` es racional | corolario (con ancla vacía) |
| fórmula de Betti por *wall-crossing* = código BB/Kool (`betti_general.py`) | **6/6 polinomios idénticos**, 2 superficies |
| ninguna superficie tórica con `n ≤ 12` rayos tiene región no-Walter (dentro de las cotas B abajo) | computado (LP exacto) |
| la primera región no-Walter aparece en **`n = 13`** | computado, fan explícito abajo |
| en la región no-Walter (`n = 13…16`, 73 superficies, 12.6 M casos): **`b_0 ≤ 1` siempre** | computado — ver §5 |

Conclusión de trabajo: la evidencia apoya la **Conjetura** (§7): para `r = 2`,
`M_{S,H}(2,c1,c2)` es conexo (y por tanto irreducible) cuando no es vacío.

## 1. Paso 1 muere: `dim M = 0` ⇒ a lo sumo un punto

`K·H < 0` ⇒ `Ext^2(E,F) = Hom(F,E⊗K)^* = 0` para `E,F` estables de mismo vector `v`.
`dim M = 1 − χ(v,v)`, así que `dim M = 0` ⇒ `χ(E,F) = 1` ⇒ `Hom(E,F) ≠ 0` ⇒ `E ≅ F`.
(`T_{P^2}(−1)` es el caso particular.)

## 2. Paredes rígidas

`Δ = 4c2 − c1^2`, `dim M = Δ − 3`. Una pared es una clase `η ≡ c1 (mod 2)`,
`−Δ ≤ η^2 < 0`, con estratos `l + m = (Δ + η^2)/4`. Al cruzar hacia `η·H < 0`
se añaden fibrados `P^{A−1}` sobre `Hilb^l × Hilb^m` y se quitan `P^{B−1}`:

    A = l+m−1−(η² − K·η)/2 ,   B = l+m−1−(η² + K·η)/2 .

`h^0(O(±η)) = h^2(O(±η)) = 0` en la pared da `−η² − |K·η| ≥ 2`, luego `B ≥ l+m`.
Un estrato de codimensión `≥ 1` no cambia `π_0` (el complementario de un cerrado propio
de una variedad lisa irreducible es irreducible). Por tanto `b_0` sólo cambia si `B = 0`:

    l = m = 0,   η² = −Δ,   K·η = Δ − 2        (pared rígida)

y ahí nace (o muere) **una** componente `≅ P(H^1(O(η))) = P^{Δ−3}` de extensiones
no escindidas `0 → O(F) → E → O(G) → 0`, `F − G = η`.

**Ancla.** Si `f` es una fibra tórica con `c1·f` impar, `M_H = ∅` para `H` cerca de `f`,
y toda pared tiene `η·f ≡ c1·f` impar (≠ 0). Entonces

    P(M_H) = Σ_{η: η·f > 0 > η·H}  Σ_{l+m} P(Hilb^l) P(Hilb^m) ([A] − [B])
    b_0(M_H) = #{rígidas η: η·f > 0 > η·H} − #{rígidas η: η·f < 0 < η·H}.

Toda componente nace como `P^{dim M}` y después sólo sufre flips ⇒ es **racional**.

En superficies tóricas las clases nef con `f² = 0` son exactamente las fibraciones
tóricas (su polítopo es un segmento), así que las "conic bundles" de P2 del plan son
los pares de rayos opuestos: no hay clases no tóricas que revisar.

**Trampa.** Contar las rígidas con `η·H < 0` *sin* signo relativo al ancla es falso:
en `Bl_4 P^2` da 4 componentes donde Walter fuerza 1.

## 3. Validación

| prueba | resultado |
|---|---|
| enumeración de abanicos: con autointersecciones `≥ −2` salen los 16 polígonos reflexivos | ✓ |
| `P^1×P^1`, `c1=(1,0)`, `c2=1`: `M = P^1` a un lado de la pared `η = a − 2b`, vacío al otro | ✓ |
| `test_rigid_walls.py`, `n ≤ 8`, 1038 casos: palíndromo, coeficientes `≥ 0`, grado `dim M`, independencia del ancla, `P[0]` = conteo rígido, Walter ⇒ `b_0 ≤ 1` | **1038/1038** |
| cruce con BB/Kool (`betti_general.py`), `Bl_2 P^2`, `c1=(1,1,0)`, `c2=2`, 4 cámaras | idénticos: `1,4,8,4,1` · `1,2,2,2,1` · `1,4,7,4,1` · `1,1,1,1,1` |
| cruce con BB/Kool, `P^1×P^1`, `c1=(0,1)`, `c2=2`, 2 cámaras | idénticos: `1,3,7,7,3,1` · `1,1,1,1,1,1` |
| enumeración numba+LLL vs Python puro | mismas paredes, 30–40× más rápido |

Los dos cruces con BB son la reproducción de los `b_0` de Göttsche que pedía el plan:
la fórmula de §2 *es* la de Göttsche (su función theta resume estas mismas sumas).

## 4. La región no-Walter es rara: empieza en `n = 13`

`H·(K+f) = ancho_f(P_H) − perímetro(P_H)` (longitudes reticulares). Walter falla en
`H` sse el ancho en **toda** dirección de fibración supera al perímetro.
`walter_margin.py` calcula `s* = max_{H nef, −K·H=1} min_f H·(K+f)`:

| n | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|
| max `s*` | −2/3 | −2/3 | −2/3 | −3/5 | −1/2 | −1/3 | −1/3 | −2/9 | **0** | **+1/10** |

(cotas: `B ≤ 10` para `n ≤ 9`, `B ≤ 6` para `n ≤ 11`, `B ≤ 5` para `n = 12, 13`;
`B` = −(autointersección mínima)). En `n = 12` el máximo es exactamente 0: sólo
frontera. `walter_polygons.py` busca polígonos directamente y llega a `n = 14…20`.

**Ejemplo explícito, `n = 13`** (autointersecciones `(−3,−2,−3,−1,−2,−3,−2,−2,−1,−3,−2,−2,−1)`):

    rayos = (1,0),(0,1),(−1,2),(−3,5),(−2,3),(−1,1),(−1,0),(−1,−1),(−1,−2),(0,−1),(1,−1),(2,−1),(3,−1)
    fibraciones: pares de rayos (0,6), (1,9), (5,10)
    H·D_i = [1,1,1,14,1,1,1,1,25,1,1,1,23]     (−K·H = 72, H² = 4774)
    H en base D3..D13 = [1,4,17,31,77,124,172,73,48,24,1]
    H·(K+f) = 5, 1, 7  > 0   ⇒ Walter no aplica con ninguna fibración

| Δ | c1 (base D3..D13) | c1² | c2 | c1·H | dim M | P(M_H) (en t²) | b_0 |
|---|---|---|---|---|---|---|---|
| 4 | `[0,0,0,0,0,0,0,1,0,1,1]` | −4 | 0 | 25 | 1 | 1,1 | 1 |
| 5 | `[0,0,0,0,0,0,0,0,1,1,1]` | −1 | 1 | 25 | 2 | 1,10,1 | 1 |
| 6 | `[0,0,0,0,0,0,0,0,1,0,0]` | −2 | 1 | 1 | 3 | 1,10,10,1 | 1 |
| 7 | `[0,0,0,0,0,0,0,1,0,0,0]` | −3 | 1 | 1 | 4 | 1,10,20,10,1 | 1 |
| 8 | `[0,0,0,0,0,0,0,1,0,1,1]` | −4 | 1 | 25 | 5 | 1,12,61,61,12,1 | 1 |
| 9 | `[0,0,0,0,0,0,0,0,1,1,1]` | −1 | 2 | 25 | 6 | 1,12,88,274,88,12,1 | 1 |

## 5. Escaneo de `b_0` en la región no-Walter

`scan_nonwalter.py`: las 73 superficies no-Walter con `n ≤ 16` que salen de
`walter_polygons` (triángulos en caja 9, cuadriláteros en caja 5) más el ejemplo
`n = 13`; 10 polarizaciones por superficie, **todas** con `H·(K+f) > 0` para toda
fibración; `Δ = 4…10`; todas las paridades de `c1` con ancla impar. Para cada caso se
exige que el conteo rígido coincida en todas las anclas. Además, 2 polinomios
completos por `Δ ∈ {4,…,9}` y superficie (sólo `H` genérico), comprobando palíndromo,
coeficientes `≥ 0`, grado `dim M`, independencia del ancla y `P[0]` = conteo rígido.

| n | superficies | s* (min–max) | polarizaciones | casos (H,Δ,c1 mod 2) | b_0 = 0 | b_0 = 1 | b_0 ≥ 2 | polinomios completos (ok/total) |
|---|---|---|---|---|---|---|---|---|
| 13 | 1 | +0.10 – +0.10 | 10 | 30,937 | 0 | 30,937 | 0 | 12/12 |
| 14 | 2 | +0.19 – +0.31 | 20 | 117,809 | 0 | 117,809 | 0 | 24/24 |
| 15 | 22 | +0.12 – +0.67 | 220 | 2,436,968 | 544 | 2,436,424 | 0 | 264/264 |
| 16 | 48 | +0.13 – +0.64 | 480 | 10,007,227 | 26,422 | 9,980,805 | 0 | 576/576 |
| **total** | 73 | | 730 | **12,592,941** | 26,966 | 12,565,975 | **0** | 876/876 |

"Casos" cuenta sólo paridades con al menos una pared rígida entre el ancla y `H`;
0 anomalías (conteos negativos o dependientes del ancla). Tiempo: 2 h 20 min en 15
procesos. `n = 17` (109 superficies) quedó fuera por coste (`2^15` paridades cada una).

Superficie `n = 13` sola (40 polarizaciones): **123 722** casos `(H, Δ, c1 mod 2)`,
todos con `b_0 = 1`, 0 anomalías.

## 6. Paso 4 del plan: ¿cambia `π_0` al cruzar una pared?

Sí, pero sólo `0 ↔ 1` en lo observado: en una pared rígida nace o muere una
componente entera `P^{dim M}` (p.ej. `P^1×P^1`, `c1=(1,0)`, `c2=1`: vacío ↔ `P^1`).
Las muertes también ocurren lejos del ancla: los 26 966 casos con `b_0 = 0` de §5
tienen paredes rígidas cruzadas con saldo nulo (una componente nació y otra murió),
es decir, `M_H = ∅` en cámaras no adyacentes a ninguna fibración.
Las paredes no rígidas nunca cambian `π_0` (§2). La pregunta abierta es exactamente si
dos paredes rígidas de la misma paridad pueden estar "activas" a la vez; en todos los
datos, no.

## 7. Conjetura y lo que falta

**Conjetura.** `S` tórica lisa, `H` amplio, `gcd(2, c1·H) = 1`: `M_{S,H}(2,c1,c2)` es
vacío o irreducible, y es racional.

Lo que haría falta para demostrarla: dadas rígidas `η1 ≢ η2`, `η1 ≡ η2 (mod 2)`, con
`D = (η1−η2)/2`, `Q = −(η1+η2)/2`, se tiene `D² = −2s`, `K·D = 0`, `χ(D) = 1 − s`,
`χ(Q) = s` con `s = (η1·η2 + Δ)/4`; el caso `s ≥ 1` da `Q` efectivo y el caso
`s ≤ 0` da `±D` en el cono positivo. Falta convertir esto en "la componente de `η2`
queda desestabilizada en toda cámara donde vive la de `η1`".

Limitaciones: el escaneo **muestrea** polarizaciones (no recorre todas las cámaras);
las cotas `B` limitan la enumeración de abanicos; rango `r ≥ 3` no está cubierto (el
argumento de codimensión debería pasar a Joyce/Mozgovoy, sin verificar).

## Replicación

```bash
python test_rigid_walls.py --nmax 8 --samples 3 --Dmax 8 --max-parities 6
python walter_margin.py 5 13
python walter_min.py 9 q
python scan_nonwalter.py --R 9 --nmax 16 --samples 10 --Delta 4-10 --full 2 --procs 15 "--extra=-3,-2,-3,-1,-2,-3,-2,-2,-1,-3,-2,-2,-1" --out scan_nonwalter_n16.json
python betti_general.py --rays "(1,0),(0,1),(-1,1),(-1,0),(1,-1)" --H 1,2,1 --c1 1,1,0 --c2 2
```

| archivo | qué hace |
|---|---|
| `rigid_walls.py` | superficies, paredes (Fincke–Pohst numba+LLL), `P(M_H)` por wall-crossing, `b_0` rígido |
| `test_rigid_walls.py` | pruebas de consistencia (§3) |
| `walter_margin.py` | margen de Walter `s*` por LP |
| `walter_polygons.py`, `walter_min.py` | superficies no-Walter vía polígonos reticulares |
| `scan_nonwalter.py` | escaneo paralelo de `b_0` en la región no-Walter |
