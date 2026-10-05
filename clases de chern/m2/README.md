# ToricSheafModuli — versión Macaulay2

Puerto a Macaulay2 del núcleo del proyecto Python sobre

$$M = M_H(2, c_1, c_2)$$

el moduli de haces sin torsión de rango 2, $H$-estables, sobre una superficie
tórica lisa y proyectiva $X$. Con $c_1\cdot H$ **impar** no hay semiestables
estrictos, luego $M$ es liso y proyectivo. El toro $T=(\mathbb{C}^*)^2$ actúa
en $X$ y por tanto en $M$.

**Nada del código Python se ha modificado ni eliminado.** Esto vive en su
propio directorio y lee los datos del lado Python cuando los necesita.

---

## Arranque rápido

Requiere Macaulay2 (probado con **1.22**). En WSL:

```bash
wsl -u root bash -lc 'apt-get update && apt-get install -y macaulay2'
```

Luego, desde este directorio:

```bash
M2 --script demo.m2          # recorrido de las cinco capas
M2 --script run_tests.m2     # TESTs del paquete + contraste con el Python
```

Desde el intérprete:

```macaulay2
needsPackage("ToricSheafModuli", FileName => "ToricSheafModuli.m2")

S = toricSurface {{1,0},{2,1},{1,1},{0,1},{-1,-1},{0,-1}}
modulusData(S, {1,0,0,0}, 1, {1,3,2,1})
exactChambers(S, {1,0,0,0}, 1)
```

---

## Las capas, de más a menos esencial

| Capa | Qué hace | Autónoma |
|---|---|---|
| **1** | superficie tórica: forma de intersección, base de Picard, clase canónica, `dim M`, discriminante, amplitud | sí |
| **2** | paredes numéricas y **cámaras exactas** (simplex racional, sin caja de `H`) | sí |
| **3** | espacios de polígonos, $\overline{M}_{0,n}$, ensamblaje de Białynicki-Birula → $P_t(M)$ | sí, dados los estratos |
| **4** | grafo GKM (aristas, $K_M\cdot C$, Fano, índice, ambigüedad) y Atiyah-Bott para $(-K_M)^{\dim}$ | sí, dados los pesos |
| **5** | grados del normal cuando hay componentes fijas de dimensión positiva ($n_0>0$) | sí, dadas las componentes |
| **6** | interoperabilidad: leer los estratos/pesos que produce el Python | — |

### Capa 1 — la superficie

`toricSurface rayList` comprueba que cada cono maximal es liso y **normaliza
los rayos por GL₂(ℤ)** para que empiecen por `(1,0),(0,1)`. Esto no es
cosmético: la base de Picard se construye con las relaciones
$\sum_i \langle m,v_i\rangle D_i = 0$, que suponen ese primer par. Con
cualquier otro (los generadores de un blowup, por ejemplo) **todos** los
números de intersección salen mal en silencio.

Convención de la base de Picard, idéntica a la del Python: base
$\{D_3,\dots,D_e\}$, con $\rho = e-2$, y

- $D_1 = (-v_2^{(0)},\dots,-v_{e-1}^{(0)})$,
- $D_2 = (-v_2^{(1)},\dots,-v_{e-1}^{(1)})$,
- $D_{i+1} = $ i-ésimo vector de la base.

### Capa 2 — cámaras exactas

Una cámara es una componente conexa del cono amplio menos las paredes
numéricas. `exactChambers` enumera los vectores de signos con cono no vacío y
decide la no-vacuidad con un **simplex de fase I en aritmética exacta sobre
ℚ** (regla de Bland, anti-ciclado). No hay rejilla ni caja de `H`: **una
cámara estrecha se escapa de cualquier caja**, y es justo donde se esconden
los casos interesantes.

Las paredes para $r=2$ son los $\xi$ primitivos con
$\xi \equiv c_1 \pmod 2$, $-\mathrm{disc} \le \xi^2 \le -1$ y $\xi^\perp$
cortando el cono amplio abierto; sólo dependen del discriminante.

### Capa 3 — el ensamblaje BB

$$P_t(M)=\sum_\alpha t^{2n_+(\alpha)}P_t(F_\alpha)$$

sumando sobre **componentes conexas** del locus fijo. La enumeración da
*estratos*, no componentes: varios caen en la misma $F_\alpha$ y sumar sobre
estratos sobrecuenta. Un estrato es el genérico de su componente exactamente
cuando

$$\max(b-3,0)+n_{\text{free}} = n_0.$$

La regla se aplica **a través de todas las capas de torsión $d$ a la vez**:
una componente mezcla varios $d$, y agrupar por capas parte componentes.

### Capa 4 — GKM y localización

Atiyah-Bott para $(-K_M)^{\dim}$ sólo necesita **puntos fijos aislados**, no
la independencia 2 a 2 de los pesos: el volumen y $\rho$ se calculan aunque el
grafo GKM no exista o sea ambiguo. `ambiguityReport` distingue los dos casos
que importan: grafo ambiguo pero con un único multiconjunto de $K_M\cdot C$
(Fano, índice y volumen sí se saben) frente a multiconjuntos distintos (no se
sabe ni si $M$ es Fano).

### Capa 5 — componentes de dimensión positiva

Los pesos no nulos en $F$ **sí** son los caracteres de
$N_F=\bigoplus_\chi N_\chi$. Lo que no está en la tabla son las clases de
Chern de cada $N_\chi$ como fibrado *sobre* $F$, y son las que entran en

$$c_r^T(N_\chi)=\chi^r+c_1(N_\chi)\chi^{r-1}+\cdots$$

Para $\dim F = 1$ falta **un entero por peso distinto**. Se despejan
imponiendo que la suma de localización no dependa de $\xi$ más
$\int c_1c_2 = 24$. De paso sale
$\deg(-K_M|_F)=(2-2g)+\sum_\chi d_\chi$, que **es** el criterio de amplitud
sobre la componente.

El demo lo ilustra en $\mathbb{P}^3$ con la acción de peso $(0,0,1,1)$: el
locus fijo son dos rectas, los pesos normales son $\{1,1\}$ pero el fibrado es
$\mathcal{O}(1)^{\oplus2}$ de grado 2; con los grados correctos sale **64**,
ignorándolos sale **48**.

---

## Verificación

```bash
M2 --script run_tests.m2
```

Dos niveles:

1. **5 bloques `TEST` del paquete** — autónomos, sin datos externos: $\mathbb{P}^2$
   y $\mathbb{P}^1\times\mathbb{P}^1$, el simplex exacto, $\overline{M}_{0,n}$ y
   los polígonos, $\mathbb{P}^2$ como espacio GKM (volumen 9, índice 3), y
   $\mathbb{P}^3$ con pesos $(0,0,1,1)$ (64 y 24).

2. **192 comprobaciones contra el Python** (`runSelfTest`) — no hay ningún
   número escrito a mano: todos vienen de `m2_fixtures.m2`, que genera

   ```bash
   cd ..  &&  python gen_m2_fixtures.py
   ```

   a partir del código Python del proyecto. Si cambia una convención en
   cualquiera de los dos lados, el selftest lo detecta.

Estado actual: **5/5 TESTs y 192/192 comprobaciones, 0 fallos**, con M2 1.22.

---

## Qué NO está portado, y por qué

Esto importa tanto como lo que sí está.

- **La enumeración de los loci fijos de Klyachko-Kool** (`toric_stability.py`
  más la maquinaria de Ext¹: varios miles de líneas). Es la pieza menos
  esencial según el orden pedido y la más fácil de portar mal. En su lugar la
  capa 6 lee los estratos ya enumerados, de modo que las capas 3, 4 y 5 corren
  aquí sobre datos reales y se contrastan.

- **La enumeración rápida de paredes** (Fincke-Pohst sobre la restricción
  definida positiva). Lo que hay es la vía de **referencia**: enumeración en
  una caja que crece hasta que el número de paredes se repite. Es el
  equivalente de `bruteforce_stable`, que en el lado Python es el oráculo de
  corrección de la vía rápida. `exactChambers` devuelve
  `wallsStabilized` — **no creerse un conteo que diga `false`**.

- **La jerarquía que desambigua el grafo GKM**: transferencia entre cámaras
  adyacentes, simetrías del abanico y fibrados
  $\lambda(u)=\det Rp_*(\mathfrak{E}\otimes u)$. Está en
  `gkm_chamber_transfer.py`, `explore_unresolved_case.py` y
  `lambda_bundles.py`. `ambiguityReport` **detecta** la ambigüedad pero no la
  resuelve.

- **Espacios de polígonos con $b\ge6$**: `polygonPoincare` devuelve el valor
  de $\overline{M}_{0,b}$ (cámara de Deligne-Mumford), que es una **cota
  superior** — fuera de esa cámara $F$ es un blow-down con Betti menores. El
  valor exacto pide Hausmann-Knutson, que no está implementado en ninguno de
  los dos lados. La descripción que devuelve la función lo dice.

- **Componentes fijas con $\dim F \ge 2$**: `normalContribution` lanza un error
  explícito. Ahí no se anulan $c_2(N_\chi)$ y superiores y la contribución deja
  de ser afín en unos pocos enteros.

---

## Ficheros

| | |
|---|---|
| `ToricSheafModuli.m2` | el paquete |
| `demo.m2` | recorrido de las cinco capas, ejecutable |
| `run_tests.m2` | `check` + `runSelfTest` |
| `m2_fixtures.m2` | valores de referencia del Python (literales M2) |
| `m2_fixtures.json` | los mismos, en JSON, por si hacen falta fuera de M2 |
| `../gen_m2_fixtures.py` | genera los dos anteriores |

---

## Notas de implementación

Tres cosas que costaron y conviene no volver a pisar:

1. **Símbolos protegidos de M2.** `step`, `basis`, `genus`, `name`, `weights`,
   `base`, `rows` y `res` (abreviatura de `resolution`) no se pueden usar como
   parámetros ni variables. El paquete los evita.

2. **Hay dos `primitive` distintos en el lado Python.** El de las paredes
   (`numerical_walls_v2.primitive`) fuerza la primera entrada no nula a ser
   positiva, porque $f$ y $-f$ son la misma pared y hace falta un
   representante canónico. El de las cámaras (`exact_chambers._primitive`) **no
   toca el signo**, porque forzarlo podría sacar a $H$ del cono amplio. Aquí
   son `primitiveSigned` y `primitiveVector`. Confundirlos da paredes con el
   signo invertido.

3. **Cuerpos `for ... do` multilínea necesitan paréntesis.** Sin ellos el
   cuerpo termina donde la primera línea ya forma una expresión completa, y las
   siguientes quedan huérfanas.
