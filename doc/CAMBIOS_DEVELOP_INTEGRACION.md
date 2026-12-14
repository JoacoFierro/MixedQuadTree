# Cambios en `develop-integracion` respecto a `fix/templates`

*14 de diciembre de 2026*

## Resumen

La rama `develop-integracion` reproduce la parte 2D del método del paper Tusqh y verifica numéricamente su Teorema 4.1. Parte de `origin/fix/templates`, la rama más avanzada del remoto, e integra los arreglos de noviembre de `jaillet/master`. Encima agrega 14 commits propios, del 12 y 13 de diciembre de 2026.

- Está 20 commits por delante de `fix/templates` (14 propios, el merge y 5 de upstream) y 47 por delante de `master`.
- `ctest` pasa.
- Lo que falta respecto al paper es la parte 3D.

Contenido:

1. [Punto de partida](#1-punto-de-partida-fixtemplates)
2. [Integración con upstream](#2-integración-con-upstream)
3. [Features nuevas](#3-features-nuevas)
4. [Bugs corregidos](#4-bugs-corregidos)
5. [Ejemplos de ejecución: antes y ahora](#5-ejemplos-de-ejecución-antes-y-ahora)
6. [Comparaciones realizadas](#6-comparaciones-realizadas)
7. [Verificaciones](#7-verificaciones)
8. [Pendiente y commits](#8-pendiente-y-commits)

## 1. Punto de partida: `fix/templates`

La base es `origin/fix/templates` (último commit `9b2492d`, 2 de septiembre de 2026). Ya incluye todo `feature/paper-faithful-bridge`.

Lo que ya traía:

- **Winding numbers** enteros y binarizados, unidos con las plantillas del mesher.
- **Pipeline TUSQH (§3.1–3.3 del paper):**
    - VF de celdas;
    - VF de subceldas en vértices y aristas (`SubgridSampler`);
    - `preRefineForTusqh`.
- **Unión de archipiélagos (`-J`):** BFS sobre el complejo cúbico y puentes con división 1-a-5 en aristas, incluidos los arreglos para distinto nivel de refinamiento.
- **Pinches en las plantillas:** "Insersion de Pinches" y "Arreglo Pinches Diferente nivel Ref".
- **Infraestructura de `-P`:** `PinchDetector`, `PinchCase` y campos en `MeshPoint`. El detector era un esqueleto y la opción no llegaba al `Mesher`.
- **Bugs documentados en [`BUGS_FOUND.md`](BUGS_FOUND.md)** (issues #1 a #10), por ejemplo q_id vs. índice y puentes con estado Unknown.
- **Herramientas:** métricas TUSQH y snapshots VTK de depuración.

## 2. Integración con upstream

- **Merge de `jaillet/MixedQuadTree` master** (`f22d1cf`) con los arreglos de noviembre: tabla de colores de VTK en [0,1], nombres de parámetros unificados y una función inline movida al `.h`.
- **Pipeline clásico (sin `-T`) reparado** (`bdac174`): `shrinkToBoundary` y `applySurfacePatterns` estaban comentados, así que los nodos ya no se proyectaban sobre la frontera. Por ejemplo, en `a.poly -s 4` el 14% del área quedaba fuera del dominio (ver el [ejemplo 6](#ejemplo-6-pipeline-clásico)). Ahora la salida clásica coincide con la de `jaillet` original y la de TUSQH no cambia.

## 3. Features nuevas

### Núcleo TUSQH

- **Winding number generalizado** (Jacobson et al. 2013, el que usa el paper): da un valor real, es exacto y cuesta O(aristas). Funciona con entradas sucias, es decir, curvas abiertas, superpuestas o con huecos. Las VF de celdas y subceldas ahora usan ese valor real en vez de binarizarlo.
- **`-V t`:** se conservan las celdas con VF ≥ t (§3). Con `-V`, el umbral decide solo, sin los pasos heredados que volvían a decidir las celdas.
- **`-U`:** grilla de fondo uniforme, la grilla fija del paper.
- **`-G n`:** grilla con n celdas en el lado corto de la entrada, con cualquier n y no solo potencias de 2.
- **`-T` sin `-J`:** elimina las celdas exteriores. Antes quedaban en la malla.
- **`-T -U`:** escribe `NOMBRE_vf.txt` con la VF de cada celda.

### Mallas adaptativas

- **`-E`:** refina todas las celdas que cruzan la entrada. Antes solo lo hacía en la primera iteración.
- **`-C` (nuevo):** fusiona de a 4 celdas hermanas que se conservan. No rompe la 1-irregularidad ni cambia la región.

### Topología (`-J -P`)

- **`-P 1/2`, resolución de pinches (§3.4):** la división 1-a-5 separa o conecta según la VF de subcelda del vértice. Los pinches adyacentes se resuelven en grupo, y si hay conflicto se separan.
- **`-P 3` (nuevo):** es la regla de subceldas de la demostración del Teorema 4.1. Dos celdas vecinas se separan si la VF de su arista compartida es < `-F`; dos diagonales se conectan solo si la VF del vértice es ≥ `-F`. Cada celda afectada se divide en 3×3.
- **Nodos colgantes (`equalizeForSubcells`):** antes de aplicar `-P`, divide las celdas grandes hasta igualar tamaños en los vértices donde hay algo que decidir.

### Entradas, scripts y pruebas

| Archivo | Qué hace |
|---|---|
| `data/chesapeake_dirty.poly` | Chesapeake desde el SVG, tal como está dibujado (28 subpaths cerrados + 1 abierto) |
| `data/tusqh_gap0.poly`, `data/tusqh_gap45.poly` | brechas entre dos semiplanos a 0° (L = 0,9ℓ) y a 45° (L = 0,6ℓ) con la grilla `-G 20` |
| `scripts/svg_to_poly.py` | convierte SVG a `.poly` sin unir polígonos |
| `scripts/tusqh_paper_comparison.py` | calcula B0, B1 y pinches por umbral y nivel |
| `scripts/render_fig7.py` | genera figuras con el estilo de la Fig. 7 |
| `scripts/tusqh_persistence.py` | persistencia H0/H1 de la filtración por VF y curvas de Betti |
| `scripts/tusqh_resolution_sweep.py` | barre la resolución y las muestras por celda (`-n`) |
| `scripts/tusqh_adaptive_vs_uniform.py` | compara la malla adaptativa con la uniforme |
| `scripts/tusqh_theorem41.py` | verificación del Teorema 4.1, con modelo exacto y con el mesher |
| `test_winding` (ctest) | pruebas unitarias del winding number |

## 4. Bugs corregidos

| Bug | Efecto | Commit |
|---|---|---|
| `EdgeVisitor::removeEdges` escribía a través de `map::end()` (lo encontró AddressSanitizer) | corrompía la memoria del `Mesher` con `-h` | `5ff3d00` |
| `WritePolyVTK` suponía que toda curva es cerrada | crash con `-v` en entradas abiertas o sucias; además era O(n²) | `81671e3` |
| Los pasos heredados volvían a decidir las celdas tras el umbral | cambiaban la topología en grillas gruesas | `9c81b97` |
| `-E` solo refinaba en la primera iteración | la malla adaptativa no igualaba a la uniforme | `2e98ce1` |
| Betti mal contados en mallas con nodos colgantes | B0 y B1 incorrectos en mallas adaptativas | `2e98ce1` |
| `-P` no llegaba al `Mesher` y el detector era un esqueleto | los pinches nunca se resolvían | `0145cfe` |
| `preRefineForTusqh` exigía ≥ 100 segmentos | malla de una sola celda con `-J` en entradas simples | `0145cfe` |
| Claves de `QuadEdge` sin ordenar al reconstruir `MapEdges` | una arista compartida nunca registraba a su segundo vecino | `5783f5f` |
| La celda ficticia de las aristas medía ℓ × ℓ/2 | se separaban brechas que debían cerrarse (desde 0,3ℓ) | `5783f5f` |
| La celda ficticia de los vértices llegaba a 4ℓ en mallas adaptativas (`MapEdges` conserva aristas de celdas ya refinadas) | se conectaban pinches que debían separarse | `4ebe4bd` |
| La documentación atribuía a Chesapeake el 12,5% de componente única del paper | en el paper ese dato es de The Bronco Buster (3D) | `b7a96e3` |

## 5. Ejemplos de ejecución: antes y ahora

En las figuras, la malla está en azul y las curvas de entrada en verde. "Antes" es `fix/templates` compilado tal cual. B0 es el número de componentes: dos celdas cuentan como conectadas si comparten un segmento de arista, no solo un vértice. "Pinches" son los puntos donde dos componentes se tocan solo por un vértice.

Para compilar y correr desde la raíz del repositorio:

```bash
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
```

Todos los comandos usan `-v` para escribir `NOMBRE.vtk` (la malla) y `NOMBRE.poly.vtk` (la entrada). Las figuras se generan con `pvpython scripts/render_fig7.py SALIDA.png TÍTULO1 MALLA1.vtk TÍTULO2 MALLA2.vtk ...`.

### Ejemplo 1: Chesapeake sucia con umbral de VF

```bash
# antes (fix/templates)
./build/mesher_roi -p data/chesapeake_dirty.poly -T -a 5 -v -u antes
# ahora: grilla uniforme de nivel 5 y umbral t
./build/mesher_roi -p data/chesapeake_dirty.poly -T -U -a 5 -V 0.5 -n 6 -v -u ahora
```

![Chesapeake con umbral](images/develop-integracion/01_chesapeake_umbral.png)

| | Antes | `-V 0.15` | `-V 0.5` | `-V 0.85` |
|---|---|---|---|---|
| Elementos | 422 | 628 | 501 | 340 |
| B0 | 1 | 10 | 11 | 9 |
| Ejecución | aborta (`bad_alloc`) al escribir la entrada en VTK | ok | ok | ok |

Antes, la malla incluía las celdas exteriores y se salía del recuadro de la entrada; además, el programa abortaba al escribir la curva abierta. Ahora queda solo la región con VF ≥ t, sobre la grilla fija del paper, y el umbral controla cuánto se conserva.

### Ejemplo 2: malla adaptativa y fusión de celdas

```bash
# antes
./build/mesher_roi -p data/chesapeake_dirty.poly -T -E -a 6 -v -u antes
# ahora: uniforme, adaptativa, adaptativa + fusión
./build/mesher_roi -p data/chesapeake_dirty.poly -T -U -a 6 -V 0.5 -n 6 -v -u uniforme
./build/mesher_roi -p data/chesapeake_dirty.poly -T -E -a 6 -V 0.5 -n 6 -v -u adaptativa
./build/mesher_roi -p data/chesapeake_dirty.poly -T -E -a 6 -V 0.5 -n 6 -C -v -u fusion
```

![Chesapeake adaptativa](images/develop-integracion/02_chesapeake_adaptativa.png)

| | Antes | Uniforme `-U` | Adaptativa `-E` | Adaptativa `-E -C` |
|---|---|---|---|---|
| Elementos | 1373 | 1973 | 1061 | 644 |
| B0 | 1 | 35 | 35 | 35 |

Las tres mallas nuevas cubren exactamente la misma región y tienen la misma topología. La adaptativa usa el 54% de las celdas de la uniforme, y con `-C` baja al 33%. Antes, `-E` solo refinaba en la primera iteración y la malla no coincidía con la uniforme.

### Ejemplo 3: topología con `-J -P` en Chesapeake

```bash
# umbral solo
./build/mesher_roi -p data/chesapeake_dirty.poly -T -E -a 6 -V 0.15 -n 6 -v -u sinJ
# con resolución de topología
./build/mesher_roi -p data/chesapeake_dirty.poly -T -E -a 6 -V 0.15 -n 6 -J -K 6 -F 0.15 -P 1 -L 1 -v -u P1
./build/mesher_roi -p data/chesapeake_dirty.poly -T -E -a 6 -V 0.15 -n 6 -J -K 6 -F 0.15 -P 3 -L 1 -v -u P3
```

![Chesapeake con -J -P](images/develop-integracion/03_chesapeake_topologia.png)

| | Sin `-J` | `-J -P 1` | `-J -P 3` |
|---|---|---|---|
| Elementos | 1490 | 2448 | 2650 |
| B0 | 18 | 2 | 1 |
| Pinches entre componentes | sí (las 18 se tocan por vértices) | no | no |

Sin `-J`, las 18 componentes quedan pegadas por pinches. Con `-P 1` cada pinch se separa o se conecta según la VF del vértice; con `-P 3` también se separan las aristas con VF baja. En ambos casos la malla queda sin pinches. Antes, `-P` no hacía nada.

### Ejemplo 4: brecha alineada (0°, L = 0,9ℓ)

```bash
# antes
./build/mesher_roi -p data/tusqh_gap0.poly -T -a 5 -n 8 -J -K 8 -F 0.5 -P 1 -L 1 -v -u antes
# ahora, grilla fija de 20 celdas
./build/mesher_roi -p data/tusqh_gap0.poly -T -U -G 20 -a 0 -V 0.5 -n 8 -J -K 8 -F 0.5 -P 1 -L 1 -v -u P1
./build/mesher_roi -p data/tusqh_gap0.poly -T -U -G 20 -a 0 -V 0.5 -n 8 -J -K 8 -F 0.5 -P 3 -L 1 -v -u P3
```

![Brecha a 0 grados](images/develop-integracion/04_brecha_0grados.png)

| | Antes | `-P 0` / `-P 1` | `-P 3` |
|---|---|---|---|
| Elementos | 1 | 396 | 576 |
| B0 | 1 | 1 (brecha cerrada) | 2 (brecha abierta) |

Antes, la grilla quedaba en una sola celda y `-J` no tenía qué resolver. Ahora, con la VF simple, la brecha se reparte entre dos filas de celdas; cada una tiene VF ≈ 0,55 y se conserva, así que la brecha se cierra, como permite la parte 1 del teorema para L ≤ ℓ. Con `-P 3`, la VF de las aristas horizontales es menor que 0,5, así que se separan, y esas celdas se dividen en 3×3 para abrir la brecha. Es la parte 2: con subceldas, una brecha mayor que √2ℓ/2 ≈ 0,71ℓ siempre queda abierta.

### Ejemplo 5: brecha diagonal (45°, L = 0,6ℓ)

```bash
./build/mesher_roi -p data/tusqh_gap45.poly -T -a 5 -n 8 -J -K 8 -F 0.5 -P 1 -L 1 -v -u antes
./build/mesher_roi -p data/tusqh_gap45.poly -T -U -G 20 -a 0 -V 0.5 -n 8 -J -K 8 -F 0.5 -P 0 -L 1 -v -u P0   # y -P 1, -P 3
```

![Brecha a 45 grados](images/develop-integracion/05_brecha_45grados.png)

| | Antes | `-P 0` | `-P 1` | `-P 3` |
|---|---|---|---|---|
| Elementos | 782 | 380 | 456 | 646 |
| B0 | 2 | 2 | 2 | 2 |
| Pinches entre los dos lados | sí | sí | no | no |

Las celdas a ambos lados de la brecha se tocan por las esquinas, a lo largo de toda la diagonal. Antes, y ahora con `-P 0`, la malla queda unida por esos vértices: no es una variedad. `-P 1` corta las esquinas con la división 1-a-5, y `-P 3` con la división 3×3; en ambos casos la brecha queda limpia.

### Ejemplo 6: pipeline clásico

```bash
./build/mesher_roi -p data/a.poly -s 4 -v -u letra_a
```

![Pipeline clásico](images/develop-integracion/06_clasico_a_poly.png)

Antes, los nodos no se proyectaban sobre la frontera y alrededor del 14% del área de la malla quedaba fuera de la letra. Ahora la malla sigue la frontera, igual que la versión original de `jaillet`.

## 6. Comparaciones realizadas

- **Fig. 7 del paper (Chesapeake sucia):** Betti y pinches por umbral y nivel, con barridos de resolución y de muestras por celda.
- **Malla adaptativa vs. uniforme:** 18 casos de Chesapeake, niveles L5 a L7, con la misma grilla raíz y el mismo nivel.
- **`-P 1` vs. `-P 3` en Chesapeake:** B0 de la malla final.

| Comparación | Configuración | Resultado |
|---|---|---|
| Adaptativa vs. uniforme | `-E` | igual a la uniforme en los 18 casos, con 35–80% de las celdas |
| Adaptativa vs. uniforme | `-E -C` | misma región y mismos B0/B1, con 21–44% de las celdas |
| `-P 1` vs. `-P 3` | uniforme, n = 32 | B0 = 4 vs. B0 = 5 |
| `-P 1` vs. `-P 3` | adaptativa `-E -a 6` | B0 = 2 vs. B0 = 1 |

## 7. Verificaciones

### Teorema 4.1

El caso de prueba es una brecha de ancho L entre dos semiplanos, con 61 anchos (L/ℓ de 0,30 a 1,50), 10 ángulos (0–45°) y 10 desplazamientos: 6100 casos. Para cada L/ℓ se registra si el que la brecha quede abierta depende de dónde cae la grilla. Se corre con `scripts/tusqh_theorem41.py`, tanto con el modelo exacto (`--mode exact`) como con el mesher (`--mode mesher --subgrid --pinch-mode 3`).

| Parte | Rango teórico | Resultado |
|---|---|---|
| 1. VF simple | (0,414, 1]·ℓ | ✔ 0,42–1,00 con VF exactas; 0,42–1,06 en el mesher, por el muestreo de 16×16 |
| 2. VF de subceldas | (0,414, 0,707)·ℓ | ✔ 0,42–0,70; el mesher con `-P 3` coincide con el modelo exacto en 6067 de 6100 casos |
| 3. Orientación | (0,414, 0,5)·ℓ | ✘ hay fallas en ese rango, pero ½ℓ no es un límite exacto: hay cambios solo por ángulo hasta ~0,68ℓ |

### Otras verificaciones

- **Sin pinches residuales:** ninguna malla final deja un pinch uniendo dos componentes (0 de 6100).
- **Nodos colgantes:** en brechas a 45° y 20°, adaptativas (`-a 5/6`) y con `-E`, y en Chesapeake, no queda ningún vértice de tamaños mixtos con algo por decidir.
- **Persistencia:** la característica de Euler cuadra con B0 − B1.
- **Regresión:**
    - las entradas cerradas dan mallas idénticas byte a byte después del cambio de winding number;
    - la salida clásica coincide con la de `jaillet` original;
    - el barrido uniforme con `-P 3` sale igual antes y después de agregar la igualación;
    - `ctest` pasa.

## 8. Pendiente y commits

### Pendiente respecto al paper

- **3D:** octree, subceldas en caras, plantillas 3D y el caso de The Bronco Buster.
- **Calidad de elementos:** no se ha medido la de las piezas que generan las divisiones 1-a-5 y 3×3.
- **Decisiones propias, sin plantilla en el paper:** la división 3×3 de `-P 3` y la igualación de tamaños en nodos colgantes.

### Resultados completos

Los CSV, barridos y figuras de cada experimento están en `Resultados/teorema41/`, `Resultados/persistencia/` y `Resultados/adaptativo/`, cada uno con su README. Esa carpeta está en `.gitignore` y no forma parte del repositorio; se comparte aparte. Todo se puede regenerar con los scripts de la tabla de la sección 3.

### Commits propios

| Fecha | Commit | Tema |
|---|---|---|
| 13 dic | `4ebe4bd` | nodos colgantes (igualación local de tamaños) |
| 13 dic | `5783f5f` | `-P 3` y VF de subceldas de aristas |
| 13 dic | `0145cfe` | pinches 2D con `-J` y malla de una celda |
| 13 dic | `b7a96e3` | verificación del Teorema 4.1 |
| 13 dic | `0642d36` | `-C`, fusión de celdas |
| 13 dic | `2e98ce1` | `-E` completo y adaptativa vs. uniforme |
| 13 dic | `a01dc4b` | barrido de muestras por celda |
| 13 dic | `9c81b97` | `-G n`, persistencia y barrido de resolución |
| 12 dic | `7bf325e`, `6ca311c` | Chesapeake sucia y scripts de la Fig. 7 |
| 12 dic | `81671e3` | `WritePolyVTK` con curvas abiertas |
| 12 dic | `5f9b8e2` | winding number generalizado y `-V` |
| 12 dic | `5ff3d00` | corrupción de memoria en `removeEdges` |
| 12 dic | `bdac174` | pipeline clásico reparado |
| 12 dic | `f22d1cf` | merge de `jaillet/master` |
