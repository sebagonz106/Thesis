# GUIDE.md — Incorporar Metropolis y rehacer los experimentos de recocido simulado

Guía de trabajo para el equipo. Cubre, en este orden: (0) decisiones y mapa de trabajo, (1) cambios en el marco teórico, (2) cambios y nuevos programas de código (Julia y Python), (3) experimentos con parámetros y comandos, (4) análisis y figuras, (5) cambios en el diseño experimental (`Design.tex`), (6) esqueleto del capítulo de resultados y bibliografía, (7) calendario y control de calidad.

**Material de apoyo ya probado** en `GUIDE_assets/` (ver el Anexo A): un parche para `SA4NPP_phase_diagram.jl`, un verificador del parche, un benchmark de velocidad, un módulo de análisis en Python y tres programas auxiliares. Todo se ejecutó en un entorno de pruebas con Julia 1.13.4 y Python 3.12; las pruebas se resumen en el Anexo A. Las cifras de costo de esta guía son estimaciones para tu máquina (10 núcleos / 12 hilos, ≈ 2·10⁷ intentos/s por hilo, según `RESULTS_ANALYSIS.md`); mídelas con `benchmark_speed.jl` y con el piloto antes de lanzar nada largo.

---

## 0. Decisiones, notación y mapa de trabajo

### 0.1 Decisiones tomadas

1. **Metropolis se incorpora a la tesis como paso inicial antes del recocido simulado.** El marco teórico presenta primero la búsqueda de Metropolis (temperatura constante); el recocido simulado se define como un *programa de temperatura* aplicado a esa misma cadena.
2. **Dos etapas de experimentación para cada método**: *selección* con presupuesto bajo, y *campaña final* con la configuración seleccionada y presupuesto alto. Ambas etapas parten de cero: **no se usa ningún resultado de los experimentos preliminares** (θ = ¼, θ = 1, ventanas ya probadas) para elegir parámetros. Los resultados preliminares solo sirven como referencia de costos de cómputo (véase 0.4).
3. **Estudio de convergencia con el número de iteraciones.** Para Metropolis se obtiene sin repetir ejecuciones (propiedad de prefijo, ver 0.2); para el recocido con ventana se repite la ejecución para cada presupuesto, porque el calendario depende del presupuesto.
4. **Se extiende el código existente, no se reescribe.** `SA4NPP_phase_diagram.jl` conserva su estructura, funciones, formato de resultados y estilo; el parche es compatible hacia atrás (verificado bit a bit).
5. **Selección sin sesgo.** La selección usa una semilla distinta (`seed=106`) de la campaña final (`seed=16`), de modo que la configuración elegida no se evalúa sobre las mismas instancias que la eligieron.
6. **Los puntos de evaluación se eligen con CKK**, no con los métodos probados: para cada N se toman los valores de b en que CKK tiene probabilidad de éxito ≈ 0,9 / 0,7 / 0,5. Así no se ajustan los puntos al algoritmo en prueba y se evitan puntos saturados (techo) o vacíos.
7. **Reglas de selección preregistradas** (secciones 3.4 y 3.6): se fijan antes de ver los datos y se aplican con los programas de `GUIDE_assets/`.

### 0.2 Glosario y notación

| Símbolo / término | Significado |
|---|---|
| `a_i`, `⟨a⟩`, `b`, `κ = b/N` | elementos de la instancia (enteros en {0,…,2ᵇ−1}), su media y el parámetro de control |
| `E = \|Σ s_i a_i\|` | energía (discrepancia); éxito si `E ≤ 1` (código: mejor energía ≤ 1,1) |
| `θ = T/⟨a⟩` | temperatura adimensional; `T = θ⟨a⟩` por instancia. La campaña original usaba θ = ¼ (`T0 = Σa/(4N)`) |
| `α_eq(θ)` | tasa de aceptación de equilibrio a temperatura θ (primer 20 % de las barridas descartado) |
| Barrida (MCS) | N intentos de inversión de signo. Unidad de "iteraciones" en toda la guía |
| `S` | presupuesto total de barridas; `S = 10^k·N` (el código recibe `n_MCS_limit = 10^k` y multiplica por N) |
| `S_s`, `S_f`, `S_ext` | presupuesto de selección (10⁶·N), final (10⁷·N) y extendido (10⁸·N) |
| Metropolis | `cooling_strategy="constant"`, `theta_hot=θ`: cadena a temperatura constante |
| Ventana `[θ_hot → θ_cold]` | tramo de temperaturas que recorre el recocido durante todo el presupuesto |
| `L` (estabilización) | barridas por temperatura: 1 (`regime="linear"`), N (`"quadratic"`), N² (`"cubic"`), con `A = 1` |
| `K = ⌈S/L⌉` | número de temperaturas visitadas |
| Forma geométrica / logarítmica | `T_k = T0 ρ^k` / `T_k = T0/(1+β ln(1+k))`, con ρ o β derivados de la ventana y de K |
| `P_exist` (techo) | probabilidad de que exista una partición perfecta (CKK exacto, mismas instancias) |
| `η = P_sat/P_exist` | eficiencia normalizada por el techo |
| `P_cond` | `P(éxito \| existe partición perfecta)`, uniendo con CKK por `seed` |
| Costo por éxito | `Σ barridas de todas las réplicas / nº de éxitos` (no sesgado por el tope, a diferencia de la media de barridas solo de los éxitos) |
| Propiedad de prefijo | a temperatura constante, la trayectoria de una réplica no depende del tope: una ejecución con tope menor es el prefijo de otra con tope mayor. Permite reconstruir `P_sat(t)` para todo `t ≤ S` con **una** ejecución. **No** vale para el recocido con ventana |
| Punto | par (N, b). "Puntos informativos": b con `P_exist` ≈ 0,9 / 0,7 / 0,5 |

### 0.3 Mapa de trabajo y dependencias

```
A. Marco teórico (§1) ───────────────────────────────────────────────────────────┐
B. Código (§2): parche + benchmark + drivers + plotters                           │
        │                                                                          │
        ▼                                                                          ▼
C0 verificaciones ─► C1 aceptación ─► C2 CKK de referencia ─► C3 Metropolis (selección θ)
                                                                  │
                          ┌───────────────────────────────────────┘
                          ▼
                    C4 Metropolis final + convergencia ──────────┐
                          │                                       ▼
                          └──► C5 SA (selección ventanas) ─► C6 SA final + convergencia
                                                                  │
C7 complementarios (reales, horizonte extendido) ◄────────────────┤
                                                                  ▼
                                              C8 análisis y figuras ─► Resultados (§6) y Design.tex (§5)
```

Dependencias duras: C3 necesita C1 y C2b; C5 necesita C3 (la meseta define las ventanas); C4 necesita C3 (θ_M); C6 necesita C5 (ventana ganadora); C8 necesita todo. `Design.tex` (§5) se puede redactar en paralelo, dejando marcados los parámetros que fijan C1, C3 y C5.

### 0.4 Qué se reutiliza y qué se descarta

| Elemento | Decisión |
|---|---|
| `Exhaustive_NPP.jl` (CKK, KK) y sus datos | **Se reutiliza** sin cambios (CKK 10–35 con 100 réplicas; KK pequeño y grande). Se añade una corrida de CKK con más réplicas en N ≥ 28 (C2). Opcional: cronometraje por réplica (§2.3) |
| `SA4NPP_phase_diagram.jl` | **Se extiende** con el parche (§2.2); las llamadas antiguas siguen funcionando igual |
| Campañas antiguas de SA (geométrica θ = ¼, logarítmica β = 10⁻⁴, inicio KK) | **Se retiran del cuerpo de la tesis.** Sus datos se conservan como referencia de costos y, si se desea, como apéndice «exploración preliminar» |
| Exploración de presupuesto fijo (`npp_20260908_*`) | Fuera del cuerpo; opcional en un apéndice |
| `T0_calibration/T0_calibration_SA4NPP.jl` | Se usa **solo la etapa `acceptance`** (C1). Las etapas `scan`/`compare` quedan como código heredado: el motor nuevo es `SA4NPP_phase_diagram.jl` |
| `trajectory_SA4NPP.jl`, `plot_trajectory_*.py` | Opcionales. Los puntos de control del parche (`best_E_at_1eKN`) cubren E(t) por décadas |
| `pending_experiments.md`, `HOW_TO_CONTINUE.md`, `RESULTS_ANALYSIS.md` | **Reemplazados por esta guía.** No borrar; añadir una línea de cabecera «reemplazado por GUIDE.md» |

---

## 1. Frente A — Marco teórico (`Background.tex`)

### 1.1 Estructura propuesta

Estado actual de la sección de recocido: `\section{Recocido simulado}` con etiqueta `sec:bg-sa`, el teorema `thm:metropolis` (distribución estacionaria de la cadena de Metropolis), el lema `lem:zero-temp` (límite de temperatura cero), el algoritmo `alg:sa` y el comentario sobre la imposibilidad de superar la búsqueda aleatoria (Mertens, 2001; Johnson et al., 1991).

Nueva estructura (**se conserva `sec:bg-sa`**, así que las referencias de `Design.tex` no se rompen):

```
\section{Búsqueda de Metropolis y recocido simulado}\label{sec:bg-sa}
  \subsection{La cadena de Metropolis en el espacio de signos}\label{sec:bg-metropolis}      % NUEVA (reutiliza thm:metropolis, lem:zero-temp)
  \subsection{Temperatura adimensional y propiedades de equilibrio}\label{sec:bg-theta}       % NUEVA
  \subsection{La aceptación como termómetro}\label{sec:bg-acceptance}                         % NUEVA
  \subsection{Evaluación con presupuesto finito}\label{sec:bg-finite-time}                    % NUEVA
  \subsection{Recocido simulado: la temperatura como programa}\label{sec:bg-sa-schedule}      % REESCRITA (reutiliza alg:sa)
  \subsection{Hipótesis que guían el diseño experimental}\label{sec:bg-hypotheses}            % NUEVA
```

Reglas de estilo: las de las secciones anteriores (formal, sin anglicismos, abreviaturas declaradas en su primera aparición, `\nnorm`, `\me`, `\parencite`/`\textcite`, entornos `theorem`/`lemma`/`definition`, algoritmos con `algorithm2e` como `alg:kk`, `alg:ckk`, `alg:sa`).

### 1.2 Contenido de cada subsección

**1.2.1 `sec:bg-metropolis` — La cadena de Metropolis en el espacio de signos.**
- *Qué se mueve a la sección*: la definición de la energía, el vecindario de inversión de un signo y el teorema `thm:metropolis` (estacionariedad de la distribución de Boltzmann `π_T(s) ∝ e^{-E(s)/T}`) y `lem:zero-temp`.
- *Qué se añade*:
  - Núcleo de transición `P(s → s^{(i)}) = (1/N) min{1, e^{-ΔE_i/T}}`, con `ΔE_i = E(s^{(i)}) − E(s)`, y balance detallado respecto de `π_T`.
  - **Variación de energía**: invertir `s_i` cambia `X` en `−2 s_i a_i`, luego `|ΔE_i| ≤ 2a_i`; como la paridad de `X` se conserva, **toda `ΔE_i` es un entero par**: por debajo de `T ~ 1` la dinámica queda congelada.
  - **Proposición (ergodicidad)**: para `T > 0` la cadena es irreducible y aperiódica (el grafo de inversiones de un signo es conexo y hay aceptación positiva en toda arista); su tiempo de primera visita a cada estado es casi seguramente finito. *Demostración*: conexidad del hipercubo y positividad de `min{1, e^{-Δ/T}}`.
  - **Algoritmo `alg:metropolis`** (nuevo): bucle del algoritmo `alg:sa` con `T` constante y registro de la mejor configuración visitada; criterio de parada: `E ≤ 1` o agotar `S` barridas. Puede mostrarse como `alg:sa` con `T_k ≡ T`.
- *Mensaje clave*: Metropolis a temperatura constante **es** el caso límite `ρ = 1` del recocido; el resto de la sección explica qué añade, o no, variar la temperatura.

**1.2.2 `sec:bg-theta` — Temperatura adimensional y propiedades de equilibrio.**
- Definir `θ = T/⟨a⟩` con `⟨a⟩ = (1/N) Σ a_i ≈ 2^{b−1}`: las energías escalan con `2ᵇ`, luego θ es transferible entre `b` y `N`.
- **Densidad de estados** (apoyo en la literatura): para `E ≪ σ ≈ 2ᵇ√(N/3)` la densidad de estados en `E = |X|` es plana, `g(E) ≈ 2^{N+1}/(√(2π) σ)`. En las unidades de `\textcite{bauke2004}` (`E = |Σ a_i s_i|/√N` con `a_i ∈ (0,1]`) la densidad es `g(E) ≃ √(6/π) e^{−3E²/2}`, y por tanto `g(E) ≈ g(0)` mientras `E` sea pequeño frente a 1. **Rango de validez para esta tesis** (deducción propia a partir de la forma gaussiana, no atribuida al artículo): en esas unidades `E = θ/(2√N)` cuando `T = θ⟨a⟩`; la aproximación plana (y con ella `⟨E⟩ ≈ T`) es buena mientras `θ ≪ √N` y deja de serlo para `θ` grandes (donde cabe esperar `⟨E⟩/⟨a⟩ < θ`). Esto debe aparecer en el texto como límite de la proposición, no como detalle.
- **Proposición (equilibrio a baja energía)**: si `g` es plana en el intervalo relevante, bajo `π_T` la energía sigue una distribución exponencial de media `T`: `⟨E⟩ = T`, es decir `⟨E⟩/⟨a⟩ = θ`; y la probabilidad de que una configuración de equilibrio sea una partición perfecta es `P_T(E ≤ 1) = K/(g(0) T)`, **proporcional a 1/T**, con `K` el número de particiones perfectas. *Demostración*: `Z(T) = Σ_s e^{−E/T} ≈ g(0) ∫_0^∞ e^{−E/T} dE = g(0) T` y `P_T(E ≤ 1) = K/Z`.
- Consecuencia heurística: bajar `T` aumenta la probabilidad *por muestra independiente* de ser partición perfecta, pero aumenta el tiempo de decorrelación. De ahí una meseta de buen desempeño en `θ` y un colapso al congelarse la cadena. **Declarar explícitamente que es un argumento heurístico que los experimentos contrastan**, no un resultado.
- Contexto de la literatura (lo que `\textcite{bauke2004}` sí afirman): (i) los niveles de energía vecinos y las configuraciones energéticamente adyacentes no están correlacionados casi en todo el eje de energía (conjetura de energía aleatoria *local*, corroborada numéricamente; el teorema de Borgs, Chayes y Pittel, `\textcite{borgs2001}`, la prueba para los niveles más bajos); (ii) por tanto "no hay relación entre geometría y energía que un algoritmo de optimización pueda aprovechar"; (iii) un solo giro desde un mínimo local hace olvidar de dónde se viene, lo que, según los autores, encaja con que el NPP se comporte como un *modelo de trampas* bajo dinámica de Metropolis (atribuido por ellos a Junier y Kurchan, arXiv cond-mat/0311158, que **no se ha leído**: citarlo siempre como "según Bauke et al.", o leerlo antes de citarlo directamente). Antes de citar el rango de energías en que vale la descorrelación, revisar la sección correspondiente del artículo.

**1.2.3 `sec:bg-acceptance` — La aceptación como termómetro.**
- Definir `α_eq(θ) = E_{π_θ}[ (1/N) Σ_i min{1, e^{−ΔE_i/T}} ]` (aceptación de equilibrio) y su estimador por promedio temporal tras un periodo de relajación (en la práctica, se descarta el primer 20 % de las barridas).
- `\textcite{johnson1991}` fijan la temperatura inicial para una razón de aceptación inicial `INITPROB = 0,5` (estimada a partir de movimientos ascendentes de soluciones iniciales aleatorias) y declaran el sistema congelado cuando la aceptación cae por debajo de ~1 % sin mejoras. **Adaptación al NPP**: desde un estado aleatorio `|X| ≫ a_i` y la mitad de los movimientos son descendentes por construcción, de modo que esa estimación sobreestima la aceptación; por eso aquí la aceptación se mide **en equilibrio**.
- Definir `θ_hot` (`α_eq = 0,5`) y `θ_cold` (`α_eq = 0,02`; el valor 0,01 como comprobación) y el número de constantes de tiempo de enfriamiento `Λ = ln(θ_hot/θ_cold)`.
- Observación sobre la literatura de Monte Carlo: usar la aceptación como criterio de ajuste de un algoritmo de Metropolis tiene precedente clásico (`\textcite{roberts1997}` obtienen una aceptación asintóticamente óptima de 0,234 para caminatas aleatorias en dimensión alta); **no es aplicable directamente** a este problema (movimientos discretos de un solo signo), y solo se cita como precedente del criterio.

**1.2.4 `sec:bg-finite-time` — Evaluación con presupuesto finito.**
- Clasificar el método como un **algoritmo de Las Vegas** con tiempo de ejecución aleatorio `τ` (barridas hasta la primera partición perfecta). Definir la **distribución del tiempo de ejecución** `RTD(t) = P(τ ≤ t)` y `P_sat(t)` (`\textcite{hoos1998}`; allí se discuten las categorías de algoritmos de Las Vegas y por qué, con tope de tiempo, el criterio de evaluación adecuado es `P(τ ≤ t_max)`).
- **Proposición (convergencia)**: para cada instancia con partición perfecta, `P(τ ≤ t) → 1` cuando `t → ∞` (ergodicidad); luego `P_sat(t) ↑ P_exist` y `κ_c^{Metropolis}(N, t) → κ_c^{CKK}(N)`. **Conclusión conceptual para la tesis**: la diferencia entre los umbrales de Metropolis y de CKK a presupuesto finito es un efecto de *tiempo finito*, no una transición distinta; lo que se mide es cómo se cierra esa brecha con `t` y con `N`.
- Definir las métricas que usan los experimentos: eficiencia `η`, éxito condicional `P_cond`, costo por éxito, **propiedad de prefijo** (y por qué no vale para el recocido con ventana) y presupuesto igualado en tiempo con CKK.

**1.2.5 `sec:bg-sa-schedule` — Recocido simulado: la temperatura como programa.**
- *Reescritura*: el recocido es la misma cadena con `T_k` variable. Se mantiene el algoritmo `alg:sa` (con los parámetros: ventana, forma, estabilización).
- **Ventana** `[θ_hot → θ_cold]`, `T_0 = θ_hot⟨a⟩`, recorrida exactamente durante el presupuesto:
  - geométrica: `T_k = T_0 ρ^k`, `ρ = (θ_cold/θ_hot)^{1/(K−1)}`;
  - logarítmica: `T_k = T_0/(1 + β ln(1+k))`, `β = (θ_hot/θ_cold − 1)/ln K`;
  - `K = ⌈S/L⌉` temperaturas, `L` barridas por temperatura.
- **Estabilización**: `L ∈ {1, N, N²}` barridas por temperatura (regímenes lineal, cuadrático y cúbico, con `A = 1`, siguiendo `\textcite{angelini2026}`): más estabilización significa menos temperaturas dentro de la misma ventana y presupuesto, y más tiempo de equilibrio en cada una.
- **Resultado asintótico** (`\textcite{hajek1988}`): en un espacio finito con vecindad reversible débilmente, el recocido converge en probabilidad a los mínimos globales si y solo si `Σ_k e^{−d*/T_k} = ∞`; para el calendario logarítmico equivale a `T_0/β ≥ d*`. Es una condición asintótica sin consecuencias para presupuestos finitos.
- Mantener el comentario existente sobre el paisaje sin correlación (Mertens, 2001; Johnson et al., 1991): motiva la hipótesis H4.

**1.2.6 `sec:bg-hypotheses` — Hipótesis y vínculo con los experimentos.**

| Id | Hipótesis (se presenta como pregunta contrastable) | Experimento | Evidencia que la decide |
|---|---|---|---|
| H1 | `α_eq(θ)` no depende de `N` ni de `b`; `⟨E⟩/⟨a⟩ ≈ θ` en el intervalo de equilibrio | C1 | tabla `α_eq` por `N` y `θ`; diagnóstico `⟨E⟩/⟨a⟩` |
| H2 | A presupuesto fijo, `P_sat(θ)` presenta una meseta y un colapso a baja temperatura | C3 | curva `η(θ)` y plateau (prueba de signos agrupada con Holm) |
| H3 | `P_sat(t)` crece con `t` hacia `P_exist`; la brecha `κ_c^{CKK} − κ_c^{Met}(t)` se cierra | C4, C4b | familia `κ_c(N,t)`; `P_cond(t)`; Kaplan–Meier |
| H4 | Enfriar dentro de la meseta no empeora, y enfriar hacia la congelación empeora, el desempeño de la cadena constante | C5, C6 | `η` por ventana; pruebas pareadas contra Metropolis `θ_M` |
| H5 | Más estabilización por temperatura (`L = N`, `N²`) compensa la pérdida de temperaturas visitadas | C5 | `η` por estabilización dentro de cada ventana |
| H6 | El costo por éxito crece exponencialmente con `N` a tasas distintas para Metropolis y CKK | C4, C8 | ajuste de `ln(costo)` frente a `N` |

### 1.3 Ejemplo de fragmento LaTeX (para copiar y adaptar)

```latex
\subsection{Temperatura adimensional y propiedades de equilibrio}\label{sec:bg-theta}

Como las energías de una instancia escalan con $2^b$, se trabaja con la temperatura adimensional
\begin{equation}
    \theta = \frac{T}{\langle a \rangle}, \qquad \langle a \rangle = \frac{1}{N}\sum_{i=1}^{N} a_i \simeq 2^{b-1},
    \label{eq:bg-theta}
\end{equation}
de modo que $T = \theta\langle a\rangle$ en cada instancia. Para $E = \nnorm{X}$ pequeño frente a la
desviación típica $\sigma \simeq 2^b\sqrt{N/3}$ de $X$ sobre configuraciones aleatorias, la densidad de
estados es aproximadamente constante, $g(E) \simeq g_0$ \parencite{bauke2004}. Bajo la distribución de
Boltzmann $\pi_T$ la energía es entonces exponencial,
\begin{equation}
    Z(T) \simeq g_0\,T, \qquad \langle E \rangle_{\pi_T} \simeq T, \qquad
    \pi_T(E \leq 1) \simeq \frac{K}{g_0\,T},
    \label{eq:bg-equilibrium}
\end{equation}
con $K$ el número de particiones perfectas: la probabilidad de que una configuración de equilibrio
sea perfecta crece al disminuir $T$, mientras que el tiempo de decorrelación también crece.
```

Adaptar `\nnorm`, `\me` y las etiquetas a las macros del documento. El fragmento del algoritmo se redacta con `algorithm2e` como en `alg:sa` (`\KwData`, `\For`, `\eIf`), añadiendo al algoritmo la lista de parámetros `(θ_hot, θ_cold, L, forma)` y la línea de recalentamiento solo si se usan ciclos (no se usan en esta campaña).

### 1.4 Literatura: ya existente, nueva verificada y candidatas

| Referencia | Estado | Uso |
|---|---|---|
| Metropolis et al. (1953), Kirkpatrick et al. (1983), Johnson et al. (1991, Parte II), Mertens (1998, 2001), Hajek (1988), Angelini et al. (2026), Korf (1998), Ferreira y Fontanari (1998) | Ya en `Bibliography.bib` | Núcleo, aceptación, congelamiento, calendarios, escalado |
| **Bauke, Franz y Mertens (2004)**, *Number partitioning as random energy model*, J. Stat. Mech. P04003 | **Leída completa** (arXiv cond-mat/0402010) | Densidad de estados gaussiana; conjetura de energía aleatoria local; configuraciones adyacentes sin correlación; mención del modelo de trampas bajo Metropolis |
| **Hoos y Stützle (1998)**, *Evaluating Las Vegas Algorithms — Pitfalls and Remedies*, UAI-98 | Leída en gran parte (resumen, definiciones y secciones de evaluación; arXiv 1301.7383) | Distribución de tiempos de ejecución; criterio con tope de tiempo |
| **Roberts, Gelman y Gilks (1997)**, Ann. Appl. Probab. 7(1), 110–120 | Solo resumen y presentación | Precedente del ajuste por aceptación (opcional) |
| Stadler, Hordijk y Fontanari (2003), *Phase transition and landscape statistics of the number partitioning problem*, Phys. Rev. E 67, 056701 | **Candidata, no leída** (la cita Bauke et al.) | Estadística del paisaje; leer antes de citar |
| Junier y Kurchan, *Microscopic realizations of the trap model*, arXiv cond-mat/0311158 (referencia [26] de Bauke et al.) | **Candidata, no leída**; verificar la publicación en revista | Dinámica de trampas bajo Metropolis |
| Mertens (2000), *Random costs in combinatorial optimization*, Phys. Rev. Lett. 84, 1347 (referencia [4] de Bauke et al., ansatz de energía aleatoria) | **Candidata, no leída**; comprobar si ya está en `Bibliography.bib` | Ansatz REM para el NPP |
| Borgs, Chayes, Mertens y Nair (REM local rigurosa, arXiv cond-mat/0501760) | **Candidata, solo resumen visto**; verificar revista y año | Respaldo riguroso de la conjetura local |

**Regla**: no añadir a `Bibliography.bib` ninguna referencia «candidata» sin leerla antes. Las tres verificadas se incorporan con las entradas siguientes (verificar páginas de Hoos y Stützle contra el PDF antes de imprimir):

```bibtex
@article{bauke2004,
  author  = {Bauke, Heiko and Franz, Silvio and Mertens, Stephan},
  title   = {Number partitioning as random energy model},
  journal = {Journal of Statistical Mechanics: Theory and Experiment},
  volume  = {2004},
  number  = {04},
  pages   = {P04003},
  year    = {2004},
  doi     = {10.1088/1742-5468/2004/04/P04003},
}

@inproceedings{hoos1998,
  author    = {Hoos, Holger H. and St{\"u}tzle, Thomas},
  title     = {Evaluating {Las Vegas} Algorithms -- Pitfalls and Remedies},
  booktitle = {Proceedings of the Fourteenth Conference on Uncertainty in Artificial Intelligence (UAI-98)},
  publisher = {Morgan Kaufmann},
  year      = {1998},
  pages     = {238--245},
}

@article{roberts1997,
  author  = {Roberts, G. O. and Gelman, A. and Gilks, W. R.},
  title   = {Weak convergence and optimal scaling of random walk {Metropolis} algorithms},
  journal = {The Annals of Applied Probability},
  volume  = {7},
  number  = {1},
  pages   = {110--120},
  year    = {1997},
}
```

Fichas para `REFERENCES.md` (formato de las existentes: línea esencial, ideas principales, relevancia, advertencias):
- `bauke2004`: *Línea esencial*: los niveles de energía vecinos del NPP, y las configuraciones energéticamente adyacentes, no están correlacionados casi en todo el eje de energía (energía aleatoria *local*). *Ideas*: densidad de estados `g(E) ≃ √(6/π) e^{−3E²/2}` en variables escaladas; el teorema de Borgs–Chayes–Pittel prueba la descorrelación para los niveles más bajos y los autores conjeturan que vale en todo el eje salvo energías altas; un giro desde un mínimo local hace "olvidar" el origen, lo que encajaría con un modelo de trampas bajo Metropolis (atribuido a otro trabajo); no hay relación geometría–energía aprovechable por un algoritmo. *Relevancia*: base para la densidad plana a baja energía, `⟨E⟩≈T` y la hipótesis H4. *Advertencias*: leída la versión de arXiv (preprint); el modelo de trampas se atribuye a un trabajo no leído; el rango de energías de validez de la descorrelación debe contrastarse con el texto antes de citarlo.
- `hoos1998`: *Línea esencial*: propone evaluar los algoritmos de Las Vegas mediante distribuciones de tiempo de ejecución. *Relevancia*: definición de `P_sat(t)` y criterio con tope. *Advertencia*: contrastar paginación y la formulación exacta de las categorías "completo / aproximadamente completo / esencialmente incompleto" con el PDF.
- `roberts1997`: *Línea esencial*: aceptación óptima 0,234 en caminatas aleatorias de dimensión alta. *Advertencia*: no se aplica a movimientos discretos; solo precedente.

### 1.5 Cambios en `Introduction.tex`

- Donde se enumeran los métodos (KK, CKK, recocido simulado), añadir **Metropolis** como búsqueda local básica y declarar que el recocido es su extensión con temperatura variable; mencionar la propiedad de que a presupuesto finito la ubicación del umbral depende del método y del tiempo.
- En el párrafo de objetivos/preguntas, añadir dos preguntas: (i) ¿qué temperatura maximiza el éxito? (ii) ¿converge Metropolis/recocido al umbral de CKK al aumentar las iteraciones?
- En el párrafo que menciona instancias de números reales (precisión infinita), mantenerlo: el experimento existe en la campaña (C7).
- Corregir cualquier frase que atribuya a "recocido simulado" resultados obtenidos con temperatura casi constante.

---

## 2. Frente B — Código

### 2.1 Principios

1. **Se extiende, no se reinicia.** Estructura, nombres, formato de `data/aggregated/params` y esquema de ejecución (`run_phase_diagram_sweep(...)` desde el `main`) se conservan. Los plotters existentes siguen leyendo los CSV nuevos porque las columnas añadidas van **al final**.
2. **Todo cambio es compatible hacia atrás y se verifica**: `check_patch.jl` compara 375 réplicas de llamadas antiguas (geométrico y logarítmico; lineal, cuadrático y cúbico) con la versión original y exige resultados idénticos.
3. **Una configuración = una llamada** a `run_phase_diagram_sweep`; cada llamada produce un juego de archivos con marca temporal. Las configuraciones se distinguen por la columna `scheme` (etiqueta legible, sin comas) y por `theta_hot`, `theta_cold`, `regime`, `cooling_strategy`.
4. **La semilla es la clave de emparejamiento** entre algoritmos y esquemas (`seed + hash((N,b,s)) % 10⁹`). Nunca se cambia el esquema de semillas; para la etapa de selección solo cambia la semilla maestra (`seed=106` en vez de `16`).

### 2.2 Parche a `SA4NPP_phase_diagram.jl`

**Aplicación** (desde la carpeta del archivo; el parche está en `GUIDE_assets/SA4NPP_metropolis_window.patch`):

```bash
cp SA4NPP_phase_diagram.jl SA4NPP_phase_diagram_legacy.jl          # copia del original (o usar git)
patch SA4NPP_phase_diagram.jl GUIDE_assets/SA4NPP_metropolis_window.patch
julia GUIDE_assets/check_patch.jl SA4NPP_phase_diagram_legacy.jl SA4NPP_phase_diagram.jl
```

La última orden debe terminar con `OK: the patched simulator is backward compatible ...` y mostrar `compared = 375, different = 0`. Si falla, **no lanzar ningún experimento**. El parche modifica 16 bloques (16 hunks) y no toca la lógica de `simulated_annealing_fixed_budget`, `aggregate_results` (solo añade campos) ni el cálculo de P_sat.

**Qué añade el parche** (nombres exactos del código):

| Elemento | Dónde | Descripción |
|---|---|---|
| `theta_hot::Union{Float64,Nothing}` | `simulated_annealing_geometric/_logarithmic`, `run_phase_diagram_sweep` | `T0 = theta_hot · mean(numbers)` por instancia. Incompatible con `T0` absoluto. Sin ninguno de los dos, rige la heurística antigua (equivale a `theta_hot = 0.25`) |
| `cooling_strategy = "constant"` | `run_phase_diagram_sweep` | **Metropolis puro**: se ejecuta como geométrico de razón 1. Exige `theta_hot`; prohíbe `theta_cold` |
| `theta_cold::Union{Float64,Nothing}` | ídem (geométrico/logarítmico) | **Ventana** `[theta_hot → theta_cold]`: deriva la razón (geométrico) o β (logarítmico) a partir de `K = ⌈cap/MCS_per_T⌉` etapas, de modo que la última etapa cae exactamente en `theta_cold`. `cooling_factor` se ignora |
| `regime` / `A` | sin cambios | siguen fijando la **estabilización**: `MCS_per_T = A·N^(z−1)` → `"linear"`: 1, `"quadratic"`: N, `"cubic"`: N² (con `A=1.0`) |
| `checkpoint_exponents::Vector{Int}` | ídem | registra la mejor energía tras `10^k·N` barridas (NaN si la ejecución terminó antes sin éxito; si hubo éxito, el valor se completa con la mejor energía final) |
| `resolve_T0`, `window_schedule_parameter`, `checkpoint_sweeps`, `record_checkpoints!`, `scheme_label` | nuevas funciones auxiliares | ver los cuerpos en el parche |
| `SAResult` ampliada | final del `struct` | `theta_hot, theta_cold, cooling_factor_used, elapsed_s, scheme, best_E_checkpoints` |
| `data.csv` | `save_results` | columnas nuevas al final: `theta_hot, theta_cold, cooling_factor_used, elapsed_s, scheme` y `best_E_at_1e{k}N` por cada exponente |
| `aggregated.csv` | `save_results`/`aggregate_results` | columnas nuevas: `scheme, theta_hot, theta_cold, mean_elapsed_s` |
| `params.json` | `run_phase_diagram_sweep` | nuevas claves: `theta_hot, theta_cold, scheme, checkpoint_exponents`; `T0` describe la definición usada |

**Fórmulas implementadas** (para el texto de `Design.tex`):

```julia
# geométrico: T_k = T0 * ρ^k,   ρ = (θ_cold/θ_hot)^(1/(K-1))
# logarítmico: T_k = T0/(1 + β ln(1+k)),   β = (θ_hot/θ_cold - 1)/ln(K)
# K = cld(n_MCS_limit*N, MCS_per_T);   T0 = θ_hot * mean(numbers)
function window_schedule_parameter(cooling_strategy, theta_hot, theta_cold, n_stages)
    cooling_strategy == "geometric"   && return (theta_cold / theta_hot)^(1.0 / (n_stages - 1))
    cooling_strategy == "logarithmic" && return (theta_hot / theta_cold - 1.0) / log(n_stages)
end
```

**Puntos de atención**

1. **Marcas temporales con resolución de 1 s**: dos llamadas que terminen en el mismo segundo **sobrescriben** los archivos. En bucles de llamadas rápidas (screening), insertar `sleep(1.1)` entre llamadas (los drivers de `GUIDE_assets` ya lo hacen). Se detectó en las pruebas: una de las nueve temperaturas de un barrido de prueba desapareció por esta causa.
2. **`cooling_factor` (columna antigua) se escribe con `%.6f`**: usar `cooling_factor_used` (precisión completa) cuando importe el valor exacto.
3. **`n_MCS_limit` es el tope *por elemento***; el tope real es `n_MCS_limit·N` barridas. Mantener esta convención.
4. **Metropolis siempre con `regime="linear"`** (`L = 1`): así la condición de éxito se evalúa tras cada barrida y la propiedad de prefijo es exacta. Con `L = N` o `N²` el éxito se detecta al final de cada etapa y el tiempo de éxito queda redondeado hacia arriba al siguiente múltiplo de `L`.
5. **Con estabilización `L = N²` el último escalón puede sobrepasar el tope** hasta `N²` barridas (≈ 0,1 % del tope de 10⁶·N en N = 35): despreciable, pero declararlo.
6. **Los puntos de control del recocido con ventana** describen la trayectoria de *esa* ejecución con *ese* presupuesto; **no** sustituyen a ejecuciones con presupuesto menor. Solo en Metropolis valen como prefijos.
7. Si algún plotter calcula agregados por (`N`, `regime`, `cooling_strategy`) sin mirar `scheme`, mezclará configuraciones distintas con la misma `regime`. Ver 2.5.

### 2.3 Cronometraje opcional de CKK (`Exhaustive_NPP.jl`)

Para comparar a igual tiempo de pared no hace falta tocar la campaña ya ejecutada: `benchmark_speed.jl` (2.4) mide nodos/s y barridas/s con el mismo hardware. Si se desea el tiempo *por réplica* de CKK en futuras corridas (opcional, **no probado**): en el bucle de réplicas, envolver la llamada a `ckk_search` con `t0 = time_ns()` / `elapsed_s = (time_ns() - t0)/1e9`, añadir el campo `elapsed_s` al resultado de la réplica y a la cabecera y filas de `data.csv`, igual que se hizo en `SA4NPP_phase_diagram.jl`.

### 2.4 Programas Julia nuevos

| Archivo (`GUIDE_assets/`) | Uso | Probado |
|---|---|---|
| `check_patch.jl` | `julia check_patch.jl legacy.jl nuevo.jl`: compatibilidad hacia atrás, extremos de ventana, propiedad de prefijo | sí |
| `benchmark_speed.jl` | `julia benchmark_speed.jl 28,30,32,34,35 3 100000000` (copiar a la carpeta con ambos simuladores): mide nodos/s de CKK y barridas/s de Metropolis y calcula `S_eq(N)`, el presupuesto en barridas con igual tiempo de pared que la mediana de CKK; escribe `Experiments/speed_<marca>.json` | sí |
| `sa_screening_driver.jl` | selección de ventanas (C5): 7 ventanas × 3 estabilizaciones × 2 formas; escribe `Experiments/sa_screening_manifest.csv` | sí (42 configuraciones a escala mínima) |

Los demás *drivers* (Metropolis, campañas finales, convergencia) son llamadas directas a `run_phase_diagram_sweep` en el `main` del archivo, **como se hacía hasta ahora**; se dan completos en la sección 3.

`benchmark_speed.jl`: en el entorno de pruebas (otra máquina, un hilo) dio, para b = N−3, una mediana de CKK de 0,6 ms (N = 20), 0,048 s (N = 28) y 0,35 s (N = 30), con `S_eq` ≈ 57·N, 2,1·10³·N y 1,3·10⁴·N barridas respectivamente. Es decir, **el tiempo de CKK crece muy deprisa con N y el presupuesto igualado en tiempo pasa de ser ínfimo a acercarse al presupuesto final (10⁷·N) cerca de N ≈ 35–37** (extrapolación a partir de tres tamaños). Son cifras de otra máquina: repetirlas en la tuya; lo importante es el cociente.

### 2.5 Python

**Módulo compartido** `npp_common.py` (probado; solo `numpy` y `pandas`): evita duplicar funciones en cada plotter. Copiar a la carpeta de los plotters.

| Función | Para qué |
|---|---|
| `load_runs(ids)` | concatena `data.csv` por marca temporal; añade `source` |
| `wilson_interval(k,n)` | IC de Wilson de una proporción |
| `paired_table(a, b)` / `paired_summary(m)` | unión por `seed`; `n_a_only`, `n_b_only`, Δ, error estándar, IC95 (Wald pareado), p de la prueba de signos exacta |
| `holm_adjust(p)` | corrección de Holm |
| `psat_vs_budget(runs, exponents)` | `P_sat(t)` por décadas a partir de `n_MCS_used` (**solo temperatura constante**) |
| `expected_cost_per_success(runs)` | barridas totales / éxitos |
| `kaplan_meier(t, event)` | curva de supervivencia con censura en el tope |
| `crossing`, `kc_by_size`, `bootstrap_kc` | κ_c por interpolación (misma regla que `plot_k_vs_N.py`) y su IC por bootstrap |
| `conditional_success(runs, ckk)` | `P(éxito \| existe)` por (N, b), uniendo por `seed` y excluyendo `limit_hit` |
| `select_points_from_ckk(agg, targets, sizes)` | puntos con `P_CKK` ≈ 0,9 / 0,7 / 0,5 |

**Programas Python entregados** (en `GUIDE_assets/`, probados con datos generados por el parche):
- `select_points_from_ckk.py <ckk_marca> --sizes 26 30 35` → imprime los `b` a pegar en el `main` de Julia.
- `plot_theta_screening.py --ids <marcas θ…> --ckk <marca CKK seed 7> --budget-exponent 6 --tag M1` → `P_sat` frente a θ con IC de Wilson, techo de CKK, `η(θ)`, meseta, **selección preregistrada de θ_M, θ_lo, θ_hi** (JSON y PNG).
- `plot_sa_windows.py --ckk <marca CKK seed 7> --tag S1` → mapa de calor `η̄` por ventana × estabilización para cada forma, pruebas pareadas contra la mejor, **selección preregistrada** (JSON y PNG).

**Programas Python a escribir** (usar `npp_common.py`; mismo estilo CLI: `--show/-s`, `--no-save`, archivos a `Experiments/`):

1. `plot_convergence_time.py` — convergencia con las iteraciones (Metropolis; H3).
   - Entrada: `--ids` (campaña final de Metropolis), `--ckk` (CKK con seed 16), `--speed` (JSON del benchmark, opcional), `--exponents 1 2 3 4 5 6 7`, `--pcrit 0.5`.
   - Paneles: (a) `P_sat(t)` con banda de Wilson para cada punto (N, b) elegido, línea del techo `P_CKK` y marca vertical en `S_eq(N)`; (b) `κ_c(N,t)` frente a `1/N` para cada década, con `κ_c^{CKK}(N)` y la curva teórica; (c) brecha `Δκ(N,t) = κ_c^{CKK}(N) − κ_c^{Met}(N,t)` frente a `log₁₀ t`; (d) `P_cond(t)` y la curva de Kaplan–Meier de las instancias con partición perfecta; (e) mediana de la mejor energía por década (columnas `best_E_at_1eKN`).
   - Salida: PNG y `convergence_table.csv` (`N, b, exponent, sweeps, P_sat, lo, hi, P_cond`).
   - Validación: `P_sat(t)` no decrece con `t`; `P_sat(10^7)` coincide con el `P_sat` del agregado de la campaña.
2. `plot_tts_scaling.py` — escalado del costo con `N` (H6).
   - Para cada `N`, `b_ref(N)` = el `b` con `P_CKK` más cercana a 0,5 entre los que tienen ≥ 10 éxitos de Metropolis. Costo de Metropolis = `expected_cost_per_success` convertido a segundos con el JSON del benchmark; costo de CKK = nodos totales / nº de instancias con partición perfecta, en segundos.
   - Ajuste de `ln(costo)` frente a `N` (pendiente e IC bootstrap) para ambos; referencia de CKK: exponente 0,85·ln 2 por unidad de N (`\textcite{gent1996}`).
3. `paired_compare.py` — tabla de comparaciones pareadas.
   - `--a <marcas> --b <marcas> --label-a ... --label-b ...`; por punto y agrupado: `n`, `n_a_only`, `n_b_only`, `Δ ± IC`, `p` y `p` con Holm; CSV y tabla en formato Markdown/LaTeX. Para temperatura constante admite `--budget-exponent k` (reconstruye por prefijo).
   - Usos: Metropolis frente a cada esquema de SA, SA geométrico frente a logarítmico, y cada método frente al techo de CKK.

**Cambios en plotters existentes**

| Archivo | Cambio |
|---|---|
| `plot_k_vs_N.py`, función `create_multi_experiment_plot` (líneas ≈ 405–430 donde se construye `label` a partir de `regime`, `cooling_strategy`, `A_prefactor` y KK-init) | si el CSV agregado tiene columna `scheme` no vacía, usar `scheme` como etiqueta y como clave de color; añadir `--only-scheme` para filtrar; en `describe_experiment` añadir `theta_hot`/`theta_cold`. Mantener el comportamiento antiguo cuando no exista la columna |
| `plot_phase_diagram_SA.py` (no revisado en esta guía) | mismo criterio: agrupar por `scheme` si existe; **comprobar** cómo agrupa hoy (por `regime`) para no mezclar θ distintas |
| `plot_search_cost_vs_kappa.py`, `plot_log_steps_vs_log_N.py` | añadir `--cost {mean_MCS_used, cost_per_success}`; el segundo se calcula desde `data.csv` con `expected_cost_per_success` (no sesgado por el tope) |
| `plot_MCS_distribution.py` | funciona sin cambios con Metropolis (`n_MCS_used`); añadir `--only-success` para mostrar la distribución de tiempos de solución sin el apilamiento en el tope |
| `plot_trajectory_Et.py`, `plot_trajectory_loglog_kappac.py` | no se modifican; solo se usan si se decide repetir trayectorias de alta resolución (opcional) |

**Validación de cualquier plotter nuevo**: ejecutarlo sobre la salida de la autocomprobación (`run_phase_diagram_sweep` con N ≈ 16–22 y presupuestos de 10²–10³·N) antes de usarlo con datos reales.

---

## 3. Frente C — Experimentos (protocolo en orden)

**Convenciones comunes.** Todas las llamadas Julia se escriben en el `main` de `SA4NPP_phase_diagram.jl` (o `Exhaustive_NPP.jl`), igual que los ejemplos ya existentes, y se lanzan con `julia -t auto SA4NPP_phase_diagram.jl`. Semillas: **`seed=106` en todas las etapas de selección** (C1–C3, C5) y **`seed=16` en la campaña final** (C4, C6, C7) y en el CKK ya ejecutado. Anotar en un registro (`experiments_log.md`) cada marca temporal con su experimento, comando y fecha.

| Presupuesto | `n_MCS_limit` (por elemento) | Barridas totales | Uso |
|---|---|---|---|
| `S_s` | `1_000_000` | 10⁶·N | selección (C3, C5) |
| `S_f` | `10_000_000` | 10⁷·N | campañas finales (C4, C6, C7) |
| `S_ext` | `100_000_000` | 10⁸·N | horizonte extendido (C4b) |
| décadas de convergencia (SA) | `10_000`, `100_000`, `1_000_000` | 10⁴·N, 10⁵·N, 10⁶·N | C6b (más `S_f` de C6a) |

Costos: se estiman con `coste de una ejecución fallida = n_MCS_limit · N² / (2·10⁷)` segundos y 12 hilos; son cotas superiores (las réplicas con éxito paran antes y, **en los puntos con `P_exist < 1`, las instancias sin partición perfecta agotan siempre el tope**). Medir antes con `benchmark_speed.jl`.

### C0 — Verificaciones y preparación (sin cómputo largo)

1. **Parche y verificación** (sección 2.2): `check_patch.jl` debe dar 0 diferencias.
2. **Una sola versión de Julia para todo.** Registrar `julia --version`. La semilla usa `hash`; si la versión difiere de la que se usó para la campaña de CKK, las instancias pueden diferir. Comprobación obligatoria (≈ 1 minuto):

```julia
# main de SA4NPP_phase_diagram.jl (prueba mínima, seed=16)
run_phase_diagram_sweep([24, 28], nothing, "linear"; b_values=[[21, 22], [25, 26]], A=1.0,
    samples=20, seed=16, cooling_strategy="constant", theta_hot=1.0, n_MCS_limit=1_000, min_T=1e-12)
```
```python
import npp_common as C
ck = C.load_runs(["20261015_110357"])                    # campaña CKK existente (seed 16)
sa = C.load_runs(["<marca de la prueba anterior>"])
m = sa[["N", "b", "seed"]].merge(ck[["N", "b", "seed"]], on=["N", "b", "seed"], how="inner")
print(len(m), "de", len(sa))                              # debe ser igual a len(sa)
```
   Si no coinciden, **repetir CKK con `seed=16` en todos los puntos usados** (C2a se amplía) antes de cualquier unión por semilla.
3. **Benchmark de velocidad** (cuánto cuesta un nodo de CKK y una barrida de Metropolis en tu máquina), copiando `benchmark_speed.jl` a la carpeta con `Exhaustive_NPP.jl` y `SA4NPP_phase_diagram.jl`:
```bash
julia benchmark_speed.jl 26,28,30,32,33 3 200000000
```
   (añadir N = 34, 35 si el tiempo lo permite; tarda de minutos a ~1 h). Guarda `Experiments/speed_<marca>.json` con `S_eq(N)`.
4. **Carpeta y registro**: crear `Experiments/` limpio para la nueva etapa (o prefijo en el registro) para no mezclar con campañas antiguas; los plotters trabajan por marca temporal.

### C1 — Calibración de la aceptación de equilibrio (H1)

- **Objetivo**: construir la curva `α_eq(θ)` y fijar los puntos de referencia de la escala de temperatura (`θ_hot`: 0,5; `θ_cold`: 0,02 y 0,01) que justifican las ventanas del recocido; verificar que θ es transferible (independiente de N y b).
- **Código**: `T0_calibration/T0_calibration_SA4NPP.jl`, etapa `acceptance` (ya probada).
- **Comando**:
```bash
julia -t auto T0_calibration/T0_calibration_SA4NPP.jl acceptance --N=20,25,30,35 --b-offsets=3,2,1 \
      --ninst=40 --sweeps=20000 --seed=106 --theta-grid=1/64,1/32,1/16,1/8,1/4,1/2,1,2,4,8,16
```
- **Salida**: `T0cal_acceptance_<marca>_{data,aggregated}.csv` y `_params.json` con `theta_acc_0.5`, `theta_acc_0.02`, `theta_acc_0.01` por N y sus medianas. Coste: minutos.
- **Qué registrar**: tabla `α_eq(θ)` por `N` (media sobre b e instancias, `std/√ninst` como incertidumbre) y `⟨E⟩/⟨a⟩`; `θ_hot`, `θ_cold(0,02)`, `θ_cold(0,01)`, `Λ = ln(θ_hot/θ_cold)`.
- **Criterios (H1)**: la aceptación a un θ dado coincide entre tamaños dentro de 0,02; `⟨E⟩/⟨a⟩` sigue a θ en el intervalo de equilibrio (la desviación a θ pequeño indica relajación incompleta; a θ grande, el fin de la densidad plana). Si H1 falla, **θ no es una variable universal** y la selección de C3 debe hacerse por N (avisar antes de continuar).

### C2 — Referencia exacta (CKK) con las mismas instancias

El techo `P_exist` se obtiene de CKK **por semilla**; se necesitan dos juegos:

**C2a (seed 16, campaña final).** Ampliar a 200 réplicas en N ≥ 28 (la campaña existente tiene 100). Se repite el barrido completo de esas ventanas (las semillas 1–100 coinciden con las ya calculadas):
```julia
# main de Exhaustive_NPP.jl
N_values = collect(28:35)
b_values = [collect((N - 6):(N - 1)) for N in N_values]
run_phase_diagram_sweep(N_values, nothing; b_values=b_values, samples=200, seed=16,
                        max_nodes=100_000_000_000, algorithm=:ckk)
```
Coste estimado: 3–8 h (medir N = 35 con `samples=20` antes). Para N ≤ 27 se usa la campaña existente (100 réplicas, seed 16).

**C2b (seed 106, puntos de selección).** Primero, elegir los puntos con el CKK existente (no depende de los métodos estocásticos):
```bash
python select_points_from_ckk.py 20261015_110357 --sizes 26 30 35 --targets 0.9 0.7 0.5
```
Imprime `N_values` y `b_values` listos para pegar. Luego:
```julia
# main de Exhaustive_NPP.jl  (b_values = salida de select_points_from_ckk.py)
run_phase_diagram_sweep([26, 30, 35], nothing; b_values=[[b26a, b26b, b26c], [b30a, b30b, b30c], [b35a, b35b, b35c]],
                        samples=100, seed=106, max_nodes=100_000_000_000, algorithm=:ckk)
```
Coste: < 1 h. Anotar los `b` elegidos: son los **puntos informativos** de C3, C4b, C5 y C6b.

### C3 — Metropolis: selección de la temperatura (H2)

- **Objetivo**: explorar θ dentro y fuera de la meseta con presupuesto bajo y seleccionar `θ_M` (temperatura de la campaña final), más los bordes de la meseta que definen las ventanas del recocido.
- **Diseño**: N ∈ {26, 30, 35}; los 3 valores de b de C2b por tamaño (9 puntos); θ ∈ {1/32, 1/16, 1/8, 1/4, 1/2, 1, 2, 4, 8} (9 octavas); `R = 100`; `S_s = 10⁶·N`; `seed = 7`; `regime = "linear"`; puntos de control 10¹…10⁶·N.
- **Llamada** (`main` de `SA4NPP_phase_diagram.jl`):
```julia
N_values = [26, 30, 35]
b_values = [[b26a, b26b, b26c], [b30a, b30b, b30c], [b35a, b35b, b35c]]   # de C2b
for theta in [1/32, 1/16, 1/8, 1/4, 1/2, 1.0, 2.0, 4.0, 8.0]
    run_phase_diagram_sweep(N_values, nothing, "linear"; b_values=b_values, A=1.0, samples=100, seed=106,
        cooling_strategy="constant", theta_hot=theta, n_MCS_limit=1_000_000, min_T=1e-12,
        checkpoint_exponents=[1, 2, 3, 4, 5, 6])
    sleep(1.1)       # evitar colisión de marcas temporales
end
```
- **Coste**: 5–9 h. Producirá 9 juegos de archivos (uno por θ); anotar las 9 marcas.
- **Análisis y selección preregistrada**:
```bash
python plot_theta_screening.py --ids <9 marcas> --ckk <marca CKK seed 7> --budget-exponent 6 --tag M1
```
  Aplica la regla: `η(θ)` = media de `P_sat/P_CKK`; `θ*` = argmax; meseta = valores no significativamente peores que `θ*` (prueba de signos pareada agrupada, Holm, p > 0,05); `θ_M` = valor de la rejilla más cercano (en log) al centro geométrico de la meseta; se guardan `θ_lo`, `θ_hi`, `θ_M` en `theta_screening_M1.json`.
- **Comprobaciones antes de aceptar la selección**:
  1. **Borde de la rejilla**: si la meseta llega a θ = 8 (o a θ = 1/32), ampliar la rejilla (16, 32 / 1/64) y repetir solo esos valores. La regla no es válida con meseta truncada por la rejilla.
  2. `P_sat(θ)` por punto debe mostrar la forma esperada (colapso a θ pequeño); si no la muestra en ningún punto, revisar C1.
  3. **Refinamiento opcional (C3b)**: alrededor de `θ_M`, rejilla de media octava `θ_M·2^{−1}, 2^{−1/2}, 1, 2^{1/2}, 2` con `R = 200` en los dos puntos más difíciles; la selección final se rehace con esas 5 cifras.
  4. Registrar `θ_cl` = mayor valor de la rejilla por debajo de `θ_lo` (borde del colapso) y `θ_top` = primer valor de la rejilla ≥ 4·`θ_hi` (zona caliente exterior; debe existir en la rejilla). Con C1 se obtiene también `θ_f` (aceptación 0,02).
- **Gratis con estos mismos datos**: `P_sat(t)` por décadas (propiedad de prefijo) para cada θ.

### C4 — Metropolis: campaña final y convergencia con las iteraciones (H3, H6)

- **Objetivo**: caracterizar a `θ_M` el umbral `κ_c^{Met}(N)` y su evolución con el número de iteraciones; medir cuánto se cierra la brecha con CKK; obtener costes y la ley de escala.
- **Diseño**: N = 10–35. b = N−4,…,N−1 (N ≤ 27) y N−6,…,N−1 (N ≥ 28). `R = 100` (N ≤ 29), `R = 200` (N ≥ 30). `S_f = 10⁷·N`. `seed = 16`. Puntos de control 10¹…10⁷·N. Coste: 55–130 h (cota); dividir por tamaños y repartir entre máquinas.
- **Llamadas** (reemplazar `THETA_M` por el valor de C3):
```julia
THETA_M = 1.0                                                  # valor seleccionado en C3
# N <= 29 : R = 100
Ns_a = collect(10:29)
b_a  = [N <= 27 ? collect((N - 4):(N - 1)) : collect((N - 6):(N - 1)) for N in Ns_a]
run_phase_diagram_sweep(Ns_a, nothing, "linear"; b_values=b_a, A=1.0, samples=100, seed=16,
    cooling_strategy="constant", theta_hot=THETA_M, n_MCS_limit=10_000_000, min_T=1e-12,
    checkpoint_exponents=[1, 2, 3, 4, 5, 6, 7])
sleep(1.1)
# N >= 30 : R = 200
Ns_b = collect(30:35)
b_b  = [collect((N - 6):(N - 1)) for N in Ns_b]
run_phase_diagram_sweep(Ns_b, nothing, "linear"; b_values=b_b, A=1.0, samples=200, seed=16,
    cooling_strategy="constant", theta_hot=THETA_M, n_MCS_limit=10_000_000, min_T=1e-12,
    checkpoint_exponents=[1, 2, 3, 4, 5, 6, 7])
```
  Para repartir el trabajo, dividir `Ns_a`/`Ns_b` en grupos de tamaños y lanzar cada grupo en una máquina; los plotters aceptan varias marcas.
- **C4b — Horizonte extendido** (una sola vez; verifica si `P_sat(t)` se acerca al techo cuando `t` crece):
```julia
# N = 30; b = los dos valores mas dificiles de C2b (P_CKK ~ 0.7 y 0.5); R = 100
run_phase_diagram_sweep([30], nothing, "linear"; b_values=[[b30b, b30c]], A=1.0, samples=100, seed=16,
    cooling_strategy="constant", theta_hot=THETA_M, n_MCS_limit=100_000_000, min_T=1e-12,
    checkpoint_exponents=[1, 2, 3, 4, 5, 6, 7, 8])
```
  Coste: 8–20 h (las instancias sin partición perfecta agotan siempre el tope; ver 7.3 para ahorrarlas).
- **Análisis**: `plot_convergence_time.py`, `plot_tts_scaling.py`, `paired_compare.py` (sección 2.5), más los plotters existentes con `scheme`.
- **Validaciones**: (i) `P_sat(t = S_f)` reconstruido por prefijo = `P_sat` del agregado; (ii) `P_sat(t)` monótono; (iii) comprobar la unión por semilla con CKK (C0.2); (iv) fracción de réplicas con `n_MCS_used = cap` y sin éxito en puntos con `P_CKK ≈ 1` (indica que el presupuesto aún no alcanza el techo).
- **Criterio de «convergencia»** (preregistrado): se dice que Metropolis converge hacia CKK si, en N = 30 y N = 35, (a) `P_cond(t)` (éxito condicional a que exista partición) crece de forma monótona con `t` al menos hasta `10⁷·N`, y (b) la brecha `Δκ(N,t)` disminuye con `t`; se reporta además hasta dónde llega a `10⁸·N` (C4b). **No se afirma convergencia asintótica**, solo la tendencia observada y la garantía teórica de ergodicidad.

### C5 — Recocido: selección de ventana y estabilización (H4, H5)

- **Objetivo**: para cada forma (geométrica, logarítmica), elegir la ventana de temperatura y la estabilización con mejor desempeño a presupuesto bajo, incluyendo ventanas dentro, a través y fuera de la meseta de C3.
- **Entradas de C1/C3**: `THETA_TOP`, `THETA_HI`, `THETA_M`, `THETA_LO`, `THETA_CL`, `THETA_F`. **Definición de las 7 ventanas** (dependen solo de esos valores, no de resultados previos):

| Ventana | `θ_hot → θ_cold` | Qué cubre |
|---|---|---|
| W1 meseta completa | `θ_hi → θ_lo` | enfriar a lo largo de toda la meseta |
| W2 meseta alta | `θ_hi → θ_M` | mitad caliente de la meseta |
| W3 meseta baja | `θ_M → θ_lo` | mitad fría de la meseta |
| W4 hasta el borde | `θ_hi → θ_cl` | sale de la meseta por el lado frío |
| W5 hasta la congelación | `θ_hi → θ_f` | recocido clásico (atraviesa el colapso) |
| W6 por encima | `θ_top → θ_hi` | **fuera** de la meseta, lado caliente |
| W7 por debajo | `θ_cl → θ_f` | **fuera** de la meseta, lado frío (control negativo) |

  Si la meseta es estrecha (`θ_hi/θ_lo < 2`), ampliar W1–W3 con un paso de rejilla por lado y declararlo. Cada ventana debe cumplir `θ_hot > θ_cold`.
- **Estabilización**: `L ∈ {1, N, N²}` barridas por temperatura (`regime = "linear" / "quadratic" / "cubic"`, `A = 1.0`); con el mismo presupuesto, más estabilización implica menos temperaturas (`K = S/L`).
- **Formas**: `"geometric"` y `"logarithmic"`. Total: 7 × 3 × 2 = **42 configuraciones**.
- **Puntos**: N ∈ {30, 35}; los dos valores de b de C2b con `P_CKK` ≈ 0,7 y 0,5 por tamaño (4 puntos). `R = 100`, `S_s = 10⁶·N`, `seed = 7`, puntos de control 10¹…10⁶·N.
- **Ejecución**: editar las constantes `THETA_*`, `N_VALUES`, `B_VALUES` de `sa_screening_driver.jl` y lanzar:
```bash
julia -t auto sa_screening_driver.jl
```
  Produce 42 juegos de archivos y `Experiments/sa_screening_manifest.csv`. Coste: 12–24 h.
- **Control de referencia**: usar los datos de Metropolis `θ_M` de C3 (mismos puntos, misma semilla `7`, mismo presupuesto `10⁶·N`) para contrastar con las configuraciones de recocido en `paired_compare.py`.
- **Selección preregistrada**:
```bash
python plot_sa_windows.py --ckk <marca CKK seed 7> --tag S1
```
  Por cada forma: `η̄` por configuración; mejor configuración; empatadas = no significativamente peores (Holm, p > 0,05); ganadora = la más barata (menor coste por éxito) entre las empatadas. Salida: `sa_windows_S1.json` y mapa de calor.
- **Interpretación de H4 y H5** (para la discusión): comparar ventanas dentro/fuera de la meseta (W1–W3 frente a W6–W7), el efecto de cruzar el colapso (W4–W5 frente a W1–W3) y el efecto de la estabilización dentro de cada ventana.
- **Refinamiento opcional (C5b)**: desplazar `θ_hot` o `θ_cold` de la ventana ganadora un paso de rejilla en cada sentido (4 ventanas por forma), `R = 200`, mismos puntos; solo si el empate de la selección es amplio.

### C6 — Recocido: campaña final y convergencia

**C6a — Campaña final de cada forma ganadora.** Para cada forma, con su `(θ_hot, θ_cold, estabilización)` de `sa_windows_S1.json`:

| Parámetro | Valor |
|---|---|
| N | 20–35 |
| b | igual que C4 (N−4…N−1 si N ≤ 27; N−6…N−1 si N ≥ 28) |
| R | 100 (N ≤ 29); 200 (N ≥ 30) |
| Presupuesto | `S_f = 10⁷·N` |
| Semilla | 16 |
| Coste | ≈ 50–110 h por forma (cota superior) |

```julia
WIN = Dict("geometric"   => (theta_hot=2.0, theta_cold=0.5, regime="quadratic"),   # <- de sa_windows_S1.json
           "logarithmic" => (theta_hot=2.0, theta_cold=0.5, regime="quadratic"))
for shape in ("geometric", "logarithmic")
    w = WIN[shape]
    Ns_a = collect(20:29)
    b_a  = [N <= 27 ? collect((N - 4):(N - 1)) : collect((N - 6):(N - 1)) for N in Ns_a]
    run_phase_diagram_sweep(Ns_a, nothing, w.regime; b_values=b_a, A=1.0, samples=100, seed=16,
        cooling_strategy=shape, theta_hot=w.theta_hot, theta_cold=w.theta_cold,
        n_MCS_limit=10_000_000, min_T=1e-12, checkpoint_exponents=[1, 2, 3, 4, 5, 6, 7])
    sleep(1.1)
    Ns_b = collect(30:35)
    b_b  = [collect((N - 6):(N - 1)) for N in Ns_b]
    run_phase_diagram_sweep(Ns_b, nothing, w.regime; b_values=b_b, A=1.0, samples=200, seed=16,
        cooling_strategy=shape, theta_hot=w.theta_hot, theta_cold=w.theta_cold,
        n_MCS_limit=10_000_000, min_T=1e-12, checkpoint_exponents=[1, 2, 3, 4, 5, 6, 7])
    sleep(1.1)
end
```
(Si el valor de `regime` ganador es `"linear"`, `"quadratic"` o `"cubic"`, traducir `L1 / LN / LN2` del JSON.)

**C6b — Convergencia con el presupuesto (el calendario depende del presupuesto, por eso se repite la ejecución para cada `S`).**

| Parámetro | Valor |
|---|---|
| N, b | N ∈ {30, 35}; los 3 valores de b de C2b por tamaño (deben estar dentro de las ventanas de C6a) |
| Presupuestos | `n_MCS_limit` ∈ {10 000, 100 000, 1 000 000} (el de `10 000 000` ya está en C6a) |
| R, semilla | 200, 16 |
| Coste | ≈ 2–6 h por forma |

```julia
for shape in ("geometric", "logarithmic"), cap in (10_000, 100_000, 1_000_000)
    w = WIN[shape]
    run_phase_diagram_sweep([30, 35], nothing, w.regime; b_values=[[b30a, b30b, b30c], [b35a, b35b, b35c]],
        A=1.0, samples=200, seed=16, cooling_strategy=shape,
        theta_hot=w.theta_hot, theta_cold=w.theta_cold, n_MCS_limit=cap, min_T=1e-12)
    sleep(1.1)
end
```
- **Análisis**: `P_sat` frente a `log₁₀ S` para cada punto y forma, junto con la curva de Metropolis obtenida por prefijo (misma figura que `plot_convergence_time.py`, panel (a), ampliando el script para aceptar `--sa-runs 4:<marca> 5:<marca> 6:<marca> 7:<marca>`). Los `best_E_at_1eKN` de estas ejecuciones se **ignoran** para la convergencia.
- **Criterio de convergencia del recocido**: el mismo que en C4, con las cuatro décadas de presupuesto.

### C7 — Experimentos complementarios

1. **Precisión infinita (reales emulados con b = 100).** Se mantienen CKK (N = 10–24 con 1000 réplicas y N = 25–28 con 300) y KK (N = 10, 20,…, 250; 1000 réplicas) con los comandos del experimento 1A/1B de `pending_experiments.md`, y se sustituye el recocido por Metropolis a `θ_M`:
```julia
run_phase_diagram_sweep([10, 15, 20, 25, 30], nothing, "linear"; b_values=[[100] for _ in 1:5], A=1.0,
    samples=100, seed=16, cooling_strategy="constant", theta_hot=THETA_M,
    n_MCS_limit=10_000_000, min_T=1e-12, checkpoint_exponents=[1, 2, 3, 4, 5, 6, 7])
```
   Coste ≤ 3 h (todas las ejecuciones fallan). Análisis: `E₁ = best_energy/2¹⁰⁰` y las figuras 1–4 descritas en `pending_experiments.md` (§1, escalado `2ᴺ⟨E₁⟩` frente a `√N`).
2. **Horizonte extendido**: C4b.
3. **Trayectorias de alta resolución**: opcionales, con `trajectory_SA4NPP.jl` sin cambios; las curvas por décadas de la mejor energía (`best_E_at_1eKN`) cubren el análisis de estancamiento.

### Resumen de costes (cotas superiores; tiempo real, 12 hilos)

| Experimento | Cota superior | Típico |
|---|---|---|
| C1 aceptación | minutos | minutos |
| C2a CKK (N ≥ 28, R = 200) | ≈ 8 h | 3–5 h |
| C2b CKK (puntos de selección) | < 1 h | < 1 h |
| C3 Metropolis, selección | ≈ 9 h | 5–7 h |
| C4 Metropolis, campaña | ≈ 130 h | 55–80 h |
| C4b horizonte extendido | ≈ 20 h | 8–12 h |
| C5 recocido, selección | ≈ 24 h | 12–16 h |
| C6a recocido, campañas (2 formas) | ≈ 200 h | 100–140 h |
| C6b convergencia (2 formas) | ≈ 12 h | 4–8 h |
| C7 reales (Metropolis) | ≈ 3 h | 2 h |
| **Total** | **≈ 410 h** | **≈ 190–290 h (8–12 días en una máquina)** |

Reducciones aceptables si hace falta (declararlas en el diseño): C6a solo para N ≥ 26; `R = 100` en todo N; omitir instancias sin partición perfecta (7.3); campaña de Metropolis N = 10–23 con `R = 50`.

---

## 4. Frente D — Análisis, figuras y tablas finales

| Id | Contenido | Programa | Entradas | Conclusión que sostiene |
|---|---|---|---|---|
| T1 | `α_eq(θ)` y `⟨E⟩/⟨a⟩` por N; `θ_hot`, `θ_cold`, `Λ` | salida de `T0_calibration … acceptance` | C1 | H1; justificación de la escala de temperatura |
| F1 | `P_sat(θ)` por punto con IC de Wilson, techo de CKK, `η(θ)`, meseta y `θ_M` | `plot_theta_screening.py` | C3, C2b | H2; selección de `θ_M` |
| F2 | `κ_c(N)` frente a `1/N`: CKK, KK, Metropolis (`S_f`), recocido geométrico y logarítmico, curva teórica | `plot_k_vs_N.py` (con `scheme`) | C4, C6a, KK, CKK | brecha de cada método respecto a CKK |
| F3 | `P_sat(t)` por décadas; marca de `S_eq`; `P_cond(t)`; Kaplan–Meier | `plot_convergence_time.py` | C4 (+C4b), speed | H3 (convergencia con las iteraciones) |
| F4 | `κ_c(N,t)` por décadas y brecha `Δκ(N,t)` | `plot_convergence_time.py` | C4 | H3 |
| F5 | costo por éxito (en segundos) frente a `N`, ajuste exponencial; CKK, Metropolis y recocido | `plot_tts_scaling.py` | C4, C6a, speed | H6 |
| F6 | mapa de calor `η̄` por ventana × estabilización (dos formas) | `plot_sa_windows.py` | C5 | H4, H5; selección de ventana |
| F7 | `P_sat` frente a `log₁₀ S` en N = 30, 35: Metropolis (prefijo) y recocido (corridas separadas) | `plot_convergence_time.py --sa-runs` | C4, C6b | H3, H4 |
| F8 | energía mejor mediana por década (`best_E_at_1eKN`) | `plot_convergence_time.py` | C4, C6a | dinámica de estancamiento |
| F9 | histogramas de tiempo de solución (instancias resueltas) en puntos antes/en/después de `κ_c` | `plot_MCS_distribution.py --only-success` | C4 | forma de la distribución de tiempos |
| F10 | `2ᴺ⟨E₁⟩` frente a `√N` con la recta `√(2π/3)·√N`; ECDF de `ε₁`; `ln⟨E_KK⟩` frente a `(ln N)²` | `plot_E_opt_scaling.py` (ver `pending_experiments.md`, §1) | C7 | caso de precisión infinita |
| T2 | tabla pareada (Δ, IC95, p, p Holm) Metropolis frente a cada esquema de recocido y frente a θ = ¼ (si se mantiene como control histórico) | `paired_compare.py` | C4, C6a, C3, C5 | H4 |
| T3 | κ_c con IC bootstrap (mediana, 2,5–97,5 %) por método | `npp_common.bootstrap_kc` (o `bootstrap_kc.py`) | C4, C6a, CKK, KK | incertidumbre del umbral |
| T4 | tiempo igualado: `P_sat` a `S_eq(N)` de cada método frente al 100 % de CKK | `plot_convergence_time.py` + speed | C4, C6a, speed | discusión de coste |

**Análisis de la meseta N-dependiente (opcional, H2 refinada).** Con C3 solo hay tres tamaños; no se espera detectar el desplazamiento del borde frío con N. Presentarlo como observación, no como resultado.

**Reglas de presentación**: toda comparación entre esquemas va pareada (misma semilla); toda `P_sat` con IC de Wilson; todo costo como *costo por éxito* (no la media de los éxitos); toda mención a "convergencia" con la formulación preregistrada de C4.

---

## 5. Frente E — Diseño experimental (`Design.tex`): qué añadir, modificar y eliminar

**Estado de partida.** `Design.tex` (versión actual) tiene esta estructura (números de línea del archivo entregado):

```
l.1   \chapter{Diseño experimental}                         l.3   párrafo introductorio
l.5   \section{Instancias y parámetro de control}           l.7–18 (4 párrafos)
l.20  \section{Algoritmos y parámetros}
l.22    \subsection{Heurística y algoritmo completo de Karmarkar--Karp}    l.24, 26
l.28    \subsection{Recocido simulado}                                      l.30–45 (6 párrafos, eq:design-T0)
l.47  \section{Magnitudes observadas y estimación del umbral}               l.49–60 (eq:design-kc-interp)
l.62  \section{Campaña principal}                                           l.64–90 (tab:design-campaign)
l.92  \section{Experimentos complementarios}                                l.94 reales, l.96 calendario, l.98 trayectorias
l.100 \section{Reproducibilidad y limitaciones}                             l.102, 104
```

### 5.0 Principios de redacción (valen para todas las secciones)

1. **Estado final, sin cronología.** El capítulo describe un diseño completo: *se seleccionan* parámetros con presupuesto bajo y *se mide* con la configuración seleccionada. Prohibido: «en una exploración previa», «se cambió», «en conversaciones», referencias a experimentos preliminares como justificación de parámetros. Las justificaciones son *reglas* (preregistradas) y *argumentos físicos* (Background, secciones `sec:bg-theta`–`sec:bg-hypotheses`).
2. **Parámetros por determinar** (`θ_M`, `θ_lo`, `θ_hi`, ventana ganadora, `S_eq`): escribir el texto con marcadores `\textbf{[θ_M]}` y rellenarlos al terminar C1, C3 y C5. No inventar valores.
3. **Abreviaturas**: KK y CKK ya se declaran en la introducción del capítulo; **no** introducir otras (usar «recocido simulado», «barridas»; «Metropolis» sin abreviar). Nombres de columnas/archivos en `\texttt{}`.
4. **Referencias cruzadas**: tras reorganizar, actualizar `\ref{sec:design-complementary}` (hoy citado en la sección de recocido), eliminar `\eqref{eq:design-T0}` y apuntar a `\eqref{eq:design-theta}`; añadir `\ref{sec:bg-theta}`, `\ref{sec:bg-acceptance}`, `\ref{sec:bg-finite-time}`, `\ref{sec:bg-sa-schedule}`, `\ref{alg:metropolis}`.
5. Mantener el estilo ya existente: párrafos continuos, tablas con `tabular` y `\hline`, ecuaciones numeradas solo si se citan.

### 5.1 Mapa de cambios

| Sección / líneas | Acción | Resumen del cambio |
|---|---|---|
| Introducción (l.3) | **Modificar** | Cuatro métodos (KK, CKK, Metropolis, recocido); protocolo de dos etapas; qué responde cada bloque |
| §1 Instancias (l.7–18) | **Modificar (poco)** | Mantener ensemble, aritmética y semilla; añadir semilla de selección, emparejamiento y puntos informativos (CKK); reescribir el párrafo de la malla de `b` (l.18) |
| §2.1 KK/CKK (l.24–26) | **Mantener** | Sin cambios |
| §2.2 Recocido (l.28–45) | **Reemplazar** por **§2.2 Búsqueda de Metropolis** (nueva) y **§2.3 Recocido simulado** (reescrita) | Se elimina `T0 = media/4`, la «temperatura prácticamente constante», el inicio con KK y el presupuesto fijo |
| **§3 Calibración y selección** | **Añadir** (sección nueva) | Aceptación de equilibrio; selección de `θ_M`; selección de ventana y estabilización; reglas preregistradas |
| §4 Magnitudes (l.49–60) | **Modificar (mucho)** | Costo por éxito, techo y eficiencia, `P_sat(t)`, `κ_c(N,t)`, tiempo igualado, pruebas pareadas; eliminar trayectorias de meseta |
| §5 Campaña (l.62–90) | **Reescribir** | Nueva tabla de campaña y protocolo en dos etapas; eliminar l.86 y l.88 |
| §6 Complementarios (l.94–98) | **Modificar** | Mantener «precisión infinita» (con Metropolis); eliminar l.96 y l.98; añadir «horizonte extendido» |
| §7 Reproducibilidad (l.102–104) | **Modificar** | Una versión de Julia; versión del parche; limitaciones nuevas |

### 5.2 Introducción del capítulo (l.3)

**Debe decir**: (i) se estudia la manifestación de la transición de fase del NPP en el desempeño de **cuatro métodos**: la heurística KK, su versión completa CKK, la búsqueda de Metropolis y el recocido simulado (extensión de la anterior con temperatura variable); (ii) las dos últimas se evalúan con un protocolo de **dos etapas** (selección de parámetros con presupuesto bajo; campaña final con la configuración seleccionada y presupuesto alto) y con estudio de convergencia con el número de iteraciones; (iii) orden de las secciones (instancias; algoritmos; calibración y selección; magnitudes; campaña; complementarios; reproducibilidad); (iv) los resultados están en `chapter:results`.
**Eliminar**: la frase que enumera «la campaña principal» como única campaña de recocido.

### 5.3 §1 Instancias y parámetro de control (l.5–18)

- **l.7 (ensemble {0,…,2ᵇ−1}) y l.9 (aritmética)**: mantener tal cual.
- **l.11 (semilla, eq. `eq:design-seed`)**: mantener; **añadir** (a) la **semilla de selección** (`7`) frente a la **semilla final** (`16`) y su razón (que la configuración elegida no se evalúe sobre las instancias que la eligieron), (b) que la semilla identifica unívocamente cada réplica y es la **clave de unión** entre algoritmos y esquemas (emparejamiento y techo de CKK), (c) que todos los resultados se obtienen con una única versión de Julia porque `hash` no está garantizado entre versiones.
- **Ecuación `eq:design-seed` (l.12–16, dentro del párrafo de l.11)**: generalizar la semilla maestra: sustituir el `16` por `\sigma_0` y declarar `\sigma_0 = 7` en las etapas de selección y `\sigma_0 = 16` en las campañas finales (y en las campañas de CKK y KK ya ejecutadas).
- **l.18 (malla de b)**: **reescribir**: `κ = b/N` se recorre con `b` entero; las ventanas de `b` de las campañas finales son `N−4…N−1` (N ≤ 27) y `N−6…N−1` (N ≥ 28), que encuadran el cruce `P_sat = 1/2` de los métodos estocásticos por debajo del de CKK; los **puntos de selección** se eligen **únicamente con CKK** (los valores de b con probabilidad de partición perfecta ≈ 0,9, 0,7 y 0,5 en cada tamaño), para que no se ajusten al método evaluado y no sean ni puntos saturados ni vacíos. Eliminar la frase «los intervalos se eligieron para encuadrar…» en tiempo pasado.

### 5.4 §2 Algoritmos y parámetros

**§2.1 KK y CKK (l.24, 26)**: mantener.

**§2.2 Búsqueda de Metropolis (NUEVA; sustituye al primer párrafo de l.30).**
- **Debe decir**: espacio de estados `{±1}^N`; energía `E = |X|`; vecindario de inversión de un signo elegido de forma uniforme; aceptación `min{1, e^{−ΔE/T}}`; registro de la mejor energía visitada; **temperatura adimensional** `T = θ⟨a⟩` por instancia (ecuación nueva `eq:design-theta`, remite a `sec:bg-theta`); una barrida = N intentos; el éxito se comprueba al final de cada barrida (`E ≤ 1,1`); estado inicial aleatorio uniforme; `regime = "linear"` (una barrida por etapa); tope `n_MCS_limit·N` barridas; unidad de «iteración» = barrida.
- **Propiedad de prefijo**: a temperatura constante una ejecución con tope menor es prefijo de otra con tope mayor; por eso una única ejecución por punto (con puntos de control en `10^k·N` barridas) da `P_sat(t)` para todo `t ≤ S`.
- **Parámetros**: `θ_M = \textbf{[valor]}` (se fija en §3.2) y presupuestos `S_s`, `S_f`, `S_ext`.
- **Referencias**: `\ref{alg:metropolis}`, `\ref{sec:bg-metropolis}`, `\ref{sec:bg-theta}`.

**§2.3 Recocido simulado (REESCRITA; sustituye l.30–45).**
- **Debe decir**: es la misma cadena con temperatura variable; **ventana** `[θ_hot → θ_cold]` recorrida exactamente durante el presupuesto; **formas**: geométrica `T_k = T_0 ρ^k` con `ρ = (θ_cold/θ_hot)^{1/(K−1)}` (`eq:design-schedule-geo`) y logarítmica `T_k = T_0/(1+β ln(1+k))` con `β = (θ_hot/θ_cold − 1)/ln K` (`eq:design-schedule-log`), donde `K = ⌈S/L⌉`; **estabilización** `L ∈ {1, N, N²}` barridas por temperatura (regímenes lineal, cuadrático y cúbico, `A = 1`) y su efecto sobre `K`; el calendario depende del presupuesto `S` (por eso la convergencia con las iteraciones se mide con ejecuciones independientes por presupuesto); estado inicial aleatorio; sin ciclos ni inicio informado.
- **Referencias**: `\ref{sec:bg-sa-schedule}`, `\ref{alg:sa}`; mencionar a `\textcite{hajek1988}` (condición asintótica, sin consecuencias a presupuesto finito) y `\textcite{angelini2026}` (una barrida por temperatura).
- **Eliminar íntegramente**: eq. `eq:design-T0` y el párrafo «La temperatura inicial se toma proporcional a la media…» (l.32–37); el párrafo «La campaña principal emplea un enfriamiento por etapas…» (l.39); el párrafo «Los parámetros de la campaña principal, α = 1 − 10⁻¹⁶ y β = 10⁻⁴…» incluida toda mención a «temperatura prácticamente constante» (l.41); el párrafo del **inicio KK** (l.43); el párrafo del **presupuesto fijo** de Angelini (l.45) (si se quiere conservar, pasa a un apéndice de «exploración preliminar», no al cuerpo).

### 5.5 §3 Calibración de la temperatura y selección de configuraciones (NUEVA, `\label{sec:design-calibration}`)

Se inserta entre «Algoritmos y parámetros» y «Magnitudes observadas». Tres subsecciones y una tabla de reglas.

**§3.1 Aceptación de equilibrio.**
- **Debe decir**: definición operativa de `α_eq(θ)` (media temporal tras descartar el primer 20 % de las barridas, promediada sobre instancias), por qué en equilibrio y no desde estados aleatorios (Background `sec:bg-acceptance`; `\textcite{johnson1991}`); diseño: `N ∈ {20, 25, 30, 35}`, `b = N−3, N−2, N−1`, 40 instancias por punto, 20 000 barridas, rejilla `θ ∈ {1/64,…,16}` (11 valores), semilla 7; productos: `θ_hot` (`α_eq = 0,5`), `θ_cold` (`α_eq = 0,02` y comprobación 0,01), `Λ = ln(θ_hot/θ_cold)`; **comprobación de transferibilidad** (la aceptación coincide entre tamaños dentro de 0,02) y **diagnóstico de equilibrio** `⟨E⟩/⟨a⟩ ≈ θ`.
- **Resultados que se citarán (capítulo de resultados)**: tabla T1.

**§3.2 Selección de la temperatura de Metropolis.**
- **Debe decir**: puntos (N ∈ {26, 30, 35} × 3 valores de b con `P_CKK` ≈ 0,9/0,7/0,5); rejilla de nueve octavas `θ ∈ {1/32,…,8}`; `R = 100`; presupuesto `S_s = 10⁶·N`; `seed = 7`; **regla de selección preregistrada** en cuatro pasos: (1) `η(θ)` = media de `P_sat/P_CKK`; (2) `θ*` = argmax; (3) meseta = valores no significativamente peores que `θ*` según la prueba de signos pareada agrupada con corrección de Holm (p ajustado > 0,05), restringida al tramo contiguo; (4) `θ_M` = valor de la rejilla más próximo, en escala logarítmica, al centro geométrico de la meseta; `θ_lo`, `θ_hi` = extremos de la meseta. **Regla de borde**: si la meseta alcanza un extremo de la rejilla, se amplía la rejilla antes de aceptar la selección. **Refinamiento opcional** de media octava.
- **Se registran además** `θ_cl` (primer valor de la rejilla por debajo de la meseta) y `θ_top` (zona caliente exterior), que definen las ventanas del recocido.

**§3.3 Selección de la ventana y de la estabilización del recocido.**
- **Debe decir**: las **siete ventanas** de la tabla `tab:design-windows` (definidas por `θ_hi`, `θ_M`, `θ_lo`, `θ_cl`, `θ_top`, `θ_f`: meseta completa, mitad alta, mitad baja, hasta el borde del colapso, hasta la congelación, por encima y por debajo de la meseta), las tres estabilizaciones y las dos formas (42 configuraciones); puntos (N ∈ {30, 35}; b con `P_CKK` ≈ 0,7 y 0,5), `R = 100`, `S_s = 10⁶·N`, `seed = 7`; regla de selección por forma: (1) `η̄` por configuración; (2) mejor; (3) empatadas = no significativamente peores (Holm); (4) ganadora = la de menor costo por éxito entre las empatadas.
- **Tabla `tab:design-windows`** (siete filas: nombre, `θ_hot → θ_cold`, qué cubre; se rellenan con los valores numéricos de C1/C3).

```latex
\begin{table}[htbp]
\centering
\caption{Ventanas de temperatura exploradas en la selección del recocido simulado.}
\label{tab:design-windows}
\small
\begin{tabular}{p{3.6cm}p{3.4cm}p{6.2cm}}
\hline
Ventana & $\theta_{\mathrm{hot}} \to \theta_{\mathrm{cold}}$ & Región cubierta \\
\hline
W1 & $\theta_{\mathrm{hi}} \to \theta_{\mathrm{lo}}$ & meseta completa \\
W2 & $\theta_{\mathrm{hi}} \to \theta_M$ & mitad caliente de la meseta \\
W3 & $\theta_M \to \theta_{\mathrm{lo}}$ & mitad fría de la meseta \\
W4 & $\theta_{\mathrm{hi}} \to \theta_{\mathrm{cl}}$ & hasta el borde del colapso \\
W5 & $\theta_{\mathrm{hi}} \to \theta_f$ & hasta la congelación (recocido clásico) \\
W6 & $\theta_{\mathrm{top}} \to \theta_{\mathrm{hi}}$ & fuera de la meseta, lado caliente \\
W7 & $\theta_{\mathrm{cl}} \to \theta_f$ & fuera de la meseta, lado frío \\
\hline
\end{tabular}
\end{table}
```

**§3.4 Independencia de las etapas (párrafo final de la sección).** Declarar que la selección y la campaña final usan semillas distintas y que los parámetros seleccionados no se modifican después de ver la campaña final; que las reglas se fijaron antes de observar los datos.

### 5.6 §4 Magnitudes observadas y estimación del umbral (l.47–60)

| Líneas | Acción | Contenido |
|---|---|---|
| l.49 (`P_sat`, `U_f`, costo) | **Modificar** | Mantener definiciones de `P_sat` (por método) y `U_f`; **reemplazar** la definición de costo por *costo por éxito* (`Σ barridas de todas las réplicas / nº de éxitos`; para CKK, `Σ nodos / nº de instancias con partición perfecta`) y explicar el sesgo de la media de barridas solo de los éxitos; mantener el tratamiento de las ejecuciones interrumpidas por tope |
| (añadir tras l.49) | **Añadir** | **Techo y eficiencia**: `P_exist` (CKK exacto, unión por semilla, excluyendo `limit_hit`), `η = P_sat/P_exist` y `P_cond = P(éxito \| existe)`; efecto techo |
| (añadir) | **Añadir** | **`P_sat(t)` y puntos de control**: `P_sat(t)` a `t = 10^k·N`; propiedad de prefijo (válida solo para temperatura constante); `κ_c(N,t)` y brecha `Δκ(N,t) = κ_c^{CKK}(N) − κ_c^{Met}(N,t)`; curva de Kaplan–Meier con censura en el tope |
| l.51–57, primera parte (definición de `κ_c`, eq. `eq:design-kc-interp`, «no se extrapola», justificación de `p_c = 1/2`) | **Mantener** | Interpolación lineal, `p_c = 1/2`, sin extrapolación |
| l.51–57, frases finales (incertidumbre por remuestreo y escalado de tamaño finito con la variable de Borgs y cruces de Angelini) | **Modificar** | Mantener la frase del escalado si el capítulo de resultados la usa (si no, eliminarla). Precisar el **bootstrap**: remuestreo de réplicas dentro de cada `b`, 1000 réplicas, percentiles 2,5–97,5 % |
| (añadir tras el párrafo l.51–57) | **Añadir** | **Contrastes pareados**: nº de pares discordantes, prueba de signos exacta, Δ con IC de Wald pareado, corrección de Holm, prueba agrupada por punto |
| l.58 (costo frente a N) | **Modificar** | Ajuste de `ln(costo por éxito)` frente a `N` para Metropolis y CKK, en segundos (con la velocidad medida); referencia `0,85 ln 2` por unidad de N de `\textcite{gent1996}`; **tiempo igualado**: `S_eq(N,b)` = mediana del tiempo de CKK / tiempo por barrida. Eliminar la interpolación del «costo medio en `κ_c`» y la frase «para el recocido simulado no se asume ninguna ley» |
| l.60 (trayectorias y κ_c por meseta) | **Eliminar** | Sustituir por una frase sobre los puntos de control (`best_E_at_1eKN`) y por la mediana de la mejor energía por década |

### 5.7 §5 Campaña experimental (l.62–90; renombrar «Campaña principal» → «Campaña experimental»)

- **l.64 (introducción de la sección)**: reescribir: dos etapas (selección y campaña final); presupuestos `S_s`, `S_f`, `S_ext`; semillas; ventanas de b; repartición de cómputo entre máquinas (las campañas se dividen por tamaños; los plotters aceptan varias marcas).
- **l.66–84 (tabla `tab:design-campaign`)**: **sustituir** por la tabla nueva. Filas (una por experimento):

| Id | Algoritmo | N | b | R | Parámetros | Semilla |
|---|---|---|---|---|---|---|
| C1 | aceptación de equilibrio | 20, 25, 30, 35 | N−3…N−1 | 40 inst. | 20 000 barridas; `θ ∈ {1/64,…,16}` | 7 |
| C2a | CKK | 28–35 | N−6…N−1 | 200 | `max_nodes = 10¹¹` | 16 |
| C2b | CKK (selección) | 26, 30, 35 | 3 valores `P_CKK ≈ 0,9/0,7/0,5` | 100 | `max_nodes = 10¹¹` | 7 |
| — | CKK (campaña existente) | 10–35 | ⌊N/2⌋…N+3 | 100 | `max_nodes = 10¹¹` | 16 |
| — | KK pequeño / grande | 10–35 / 50–250 | según campaña | 1000 | — | 16 |
| C3 | Metropolis (selección) | 26, 30, 35 | los de C2b | 100 | `θ ∈ {1/32,…,8}`, `S_s` | 7 |
| C5 | recocido (selección) | 30, 35 | 2 valores por tamaño | 100 | 7 ventanas × 3 L × 2 formas, `S_s` | 7 |
| C4 | Metropolis (final) | 10–35 | N−4…N−1 / N−6…N−1 | 100/200 | `θ_M`, `S_f`, puntos de control | 16 |
| C4b | Metropolis (horizonte extendido) | 30 | 2 valores | 100 | `θ_M`, `S_ext` | 16 |
| C6a | recocido (final), 2 formas | 20–35 | como C4 | 100/200 | ventana y L ganadoras, `S_f` | 16 |
| C6b | recocido (convergencia), 2 formas | 30, 35 | 3 valores | 200 | `S = 10⁴, 10⁵, 10⁶·N` | 16 |
| C7 | Metropolis (precisión infinita) | 10, 15, 20, 25, 30 | 100 | 100 | `θ_M`, `S_f` | 16 |

- **l.86 (párrafo de `T_min`, `T0` heurístico)**: **eliminar**.
- **l.88 (trayectorias en dos familias)**: **eliminar**; si se usan trayectorias de alta resolución, describirlas en una frase dentro de §6.
- **l.90 (archivos de salida y programas de análisis)**: **modificar**: añadir las columnas nuevas (`theta_hot`, `theta_cold`, `cooling_factor_used`, `elapsed_s`, `scheme`, `best_E_at_1e{k}N`), el manifiesto de selección, el JSON de velocidad; sustituir la lista de programas de análisis por la de la sección 4 de esta guía (plotters existentes con `scheme` + `plot_theta_screening.py`, `plot_sa_windows.py`, `plot_convergence_time.py`, `plot_tts_scaling.py`, `paired_compare.py`).

### 5.8 §6 Experimentos complementarios (l.92–98)

- **l.94 «Instancias de precisión infinita»**: **mantener** y modificar solo la parte del recocido: «con **Metropolis a `θ_M`** (N = 10, 15, 20, 25, 30, `R = 100`, `S_f`)» en lugar de «con el recocido geométrico de la campaña principal».
- **l.96 «Sensibilidad al calendario de enfriamiento»**: **eliminar** (la selección de §3.3 y la convergencia de C6b la sustituyen).
- **l.98 «Trayectorias en la configuración final»**: **eliminar** (sustituido por los puntos de control).
- **Añadir** `\paragraph{Horizonte extendido.}`: N = 30, dos valores de b, `S_ext = 10⁸·N`, `R = 100`; finalidad: comprobar si `P_sat(t)` se aproxima al techo cuando `t` crece más allá de `S_f`.

### 5.9 §7 Reproducibilidad y limitaciones (l.100–104)

- **l.102**: mantener los marcadores (`Julia`, hardware, Python y bibliotecas); **añadir**: una única versión de Julia para todas las etapas; commit/versión del parche de `SA4NPP_phase_diagram.jl` y de `npp_common.py`; los archivos `params.json` conservan la configuración completa.
- **l.104 (limitaciones)**: **reescribir**; mantener las limitaciones vigentes (N ≤ 35; malla de b gruesa; tope de nodos; censura) y **añadir**:
  1. Selección con presupuesto bajo: el orden de las configuraciones puede cambiar con el presupuesto final.
  2. Rejilla de θ en octavas; meseta definida con una potencia estadística finita (puede ser más ancha que la real).
  3. Selección con tres tamaños (Metropolis) y dos (recocido).
  4. Efecto techo en tamaños pequeños; por eso se informa `η` y `P_cond`.
  5. La propiedad de prefijo solo vale para Metropolis; la convergencia del recocido se mide con presupuestos discretos (cuatro décadas).
  6. Solo dos formas de enfriamiento y tres estabilizaciones; ciclos y recalentamientos no se estudian.
  7. La aproximación de densidad plana (`⟨E⟩ ≈ T`) solo vale para `θ ≪ √N`.
  8. No se estudia el inicio informado con KK.
- **Eliminar** la frase de limitación sobre «un único calendario lento con un solo valor de `T_0` y de `A`».

### 5.10 Lista de comprobación final de `Design.tex`

- [ ] No queda ninguna mención a `T0 = media/4`, a `α = 1−10⁻¹⁶`, a `β = 10⁻⁴`, al inicio con KK, al presupuesto fijo ni a «temperatura prácticamente constante».
- [ ] Todas las referencias `\ref/\eqref/\textcite` resuelven (`sec:design-calibration`, `tab:design-windows`, `eq:design-theta`, `eq:design-schedule-geo`, `eq:design-schedule-log`, `alg:metropolis`, `sec:bg-*`, `bauke2004`, `hoos1998`).
- [ ] Cada parámetro de la tabla de campaña coincide con el `params.json` del experimento (comprobar uno por uno).
- [ ] Los valores `\textbf{[…]}` pendientes están rellenos o listados en un `TODO` visible.
- [ ] Ninguna frase hace referencia a la historia del trabajo ni a decisiones previas.

---

## 6. Frente F — Capítulo de resultados y documentación

### 6.1 Esqueleto del capítulo de resultados

| Sección | Contenido y figuras | Hipótesis | Texto que debe cerrar la sección |
|---|---|---|---|
| 6.1 Escala de temperatura | T1: `α_eq(θ)`, `⟨E⟩/⟨a⟩`, `θ_hot`, `θ_cold`, `Λ`; transferibilidad entre tamaños | H1 | «La aceptación de equilibrio es / no es función de θ únicamente; la escala de temperatura queda fijada por …» |
| 6.2 Metropolis: temperatura | F1; `θ_M`, meseta `[θ_lo, θ_hi]`; evidencia de colapso a baja temperatura | H2 | «A presupuesto `10⁶·N` el éxito presenta una meseta en `[…]`; se adopta `θ_M = …`» |
| 6.3 Metropolis frente a CKK | F2 (Metropolis), F3, F4, T3; convergencia con las iteraciones (C4, C4b); `P_cond(t)`; brecha `Δκ(N,t)` | H3 | Redacción prudente de la convergencia (ver abajo) |
| 6.4 Coste y escalado | F5, F9, T4: costo por éxito en segundos, ajuste exponencial, tiempo igualado con CKK | H6 | «El costo por éxito de Metropolis crece con tasa … frente a … de CKK; a igual tiempo de pared …» |
| 6.5 Recocido simulado | F6 (ventanas × estabilización, dos formas), selección; F7 (convergencia con `S`); campañas finales | H4, H5 | «Las ventanas dentro de la meseta [mejoran / no mejoran] …; cruzar el colapso [empeora / no empeora] …» |
| 6.6 Comparación | F2 completa (CKK, KK, Metropolis, recocido geométrico y logarítmico, teoría), T2 pareada | todas | tabla resumen con `κ_c^{exp}(N)` e IC |
| 6.7 Precisión infinita | F10 | — | `c/√(2π/3)`, prueba KS, KK, Metropolis |
| 6.8 Discusión | qué se puede afirmar y qué no | — | ver 6.3 |

### 6.2 Cómo escribir las conclusiones según el resultado (ramas preregistradas)

| Resultado de C5/C6 | Texto de la tesis |
|---|---|
| Alguna ventana dentro de la meseta supera a Metropolis `θ_M` con p < 0,01 (agrupado, Holm) en ≥ 2 puntos | «Enfriar dentro de la meseta mejora la búsqueda constante; el recocido con ventana `[…]` y estabilización `L = …` es el método de recocido de referencia» |
| Ninguna ventana supera a Metropolis; las que cruzan el colapso (W4, W5) son peores | «A estos presupuestos enfriar no aporta; atravesar la zona de congelación reduce el éxito. Metropolis a `θ_M` es el método estocástico de referencia» |
| Ninguna diferencia significativa entre Metropolis y las ventanas de la meseta | «No se observa ventaja del enfriamiento dentro de la meseta; consistente con un paisaje sin correlación» (citar `\textcite{bauke2004}`) y no más |
| La estabilización (L = N, N²) mejora sistemáticamente la ventana | «Con igual presupuesto, más tiempo de equilibrio por temperatura compensa visitar menos temperaturas» |
| `η` de Metropolis ya ≈ 1 en todos los puntos (efecto techo) | «A este presupuesto Metropolis alcanza el techo; la comparación relevante pasa a ser de costo (T4) y de convergencia» |

**Convergencia con las iteraciones (C4, C6b): redacción segura.** Informar: (i) la garantía teórica de ergodicidad (`sec:bg-finite-time`); (ii) la tendencia observada de `P_cond(t)` y de la brecha `Δκ(N,t)` en el rango `10¹…10⁷·N` (y hasta `10⁸·N` en C4b); (iii) la pendiente de cierre de la brecha por década. **No** escribir «converge a CKK» sin condicional: escribir «la brecha se reduce en … por década en N = 30 y …». Si a `S_f` la brecha sigue abierta, decirlo.

**Redacciones a evitar**: «el recocido es peor que Metropolis» sin precisar ventana, forma y estabilización; «θ = x es óptimo» sin la meseta; cualquier comparación de costo con medias de éxitos; cualquier afirmación de proporción de éxito sin IC; cualquier comparación entre experimentos de semillas distintas como si fueran pareadas.

### 6.3 Documentación y bibliografía a actualizar

| Archivo | Acción |
|---|---|
| `Background.tex` | §1 de esta guía |
| `Introduction.tex` | §1.5 |
| `Design.tex` | §5 |
| `Bibliography.bib` | añadir `bauke2004`, `hoos1998`, `roberts1997` (§1.4); mantener `hajek1988`, `bezanson2017` |
| `REFERENCES.md` | fichas de las tres referencias nuevas (§1.4); registrar las «candidatas» en la sección de no disponibles |
| `pending_experiments.md`, `HOW_TO_CONTINUE.md`, `RESULTS_ANALYSIS.md` | cabecera «reemplazado por `GUIDE.md`»; conservar como historial |
| `T0_calibration/README.md` | añadir nota: «la etapa `acceptance` se usa en `GUIDE.md` (C1); `scan` y `compare` son código heredado (el motor es `SA4NPP_phase_diagram.jl`)» |
| `experiments_log.md` (nuevo) | tabla marca temporal → experimento → comando → fecha → versión de Julia |

**Resultados preliminares pendientes (θ = 0,5 frente a θ = 1; enfriamiento logarítmico en ventanas desde θ = 2).** No se usan para elegir parámetros. Si ya están disponibles al terminar C3/C5, pueden emplearse **únicamente como contraste de coherencia** (¿la selección preregistrada coincide con lo que ya se vio?), declarándolo así en el cuaderno de experimentos y nunca en el texto de la tesis como justificación.

---

## 7. Calendario, control de calidad y riesgos

### 7.1 Calendario sugerido (una máquina de 12 hilos; reducir con más máquinas)

| Semana | Trabajo de código/escritura | Cómputo |
|---|---|---|
| 1 | Aplicar parche + `check_patch.jl`; benchmark; comprobación de semillas (C0); copiar `npp_common.py` y plotters entregados; empezar `Background.tex` | C0, C1, C2b |
| 2 | Escribir `plot_convergence_time.py`, `plot_tts_scaling.py`, `paired_compare.py`; modificar `plot_k_vs_N.py`; avanzar `Background.tex`, `Design.tex` (§§1–3) | C2a, C3 (≈ 1 día) |
| 3 | Selección de `θ_M` y bordes de la meseta; preparar C4; `Design.tex` (§§4–5) | C4 (comienza; repartir por tamaños) |
| 4–6 | Redacción de resultados 6.1–6.4 con datos de C4; `Design.tex` completo | C4 (continúa), C4b, C5 (≈ 1 día) |
| 6–7 | Selección de ventana; preparar C6 | C6a, C6b |
| 8 | Análisis final (F1–F10, T1–T4); resultados 6.5–6.8; revisión cruzada de las tres secciones | C7 |

Los bloques C4 y C6a se pueden lanzar a la vez en máquinas distintas una vez fijadas `θ_M` y la ventana; C4 no depende de C5.

### 7.2 Lista de control por experimento (antes de analizar)

- [ ] `params.json`: `scheme`, `theta_hot`, `theta_cold`, `regime`, `cooling_strategy`, `n_MCS_limit`, `samples`, `seed`, `checkpoint_exponents` coinciden con la tabla de campaña.
- [ ] Número de filas de `data.csv` = `R × nº de puntos`; número de juegos de archivos = número de llamadas (si es menor: **colisión de marcas temporales**).
- [ ] Semilla correcta (7 en selección; 16 en final).
- [ ] Para Metropolis: `regime = linear` y `P_sat(t=S)` por prefijo = `P_sat` del agregado.
- [ ] CKK: `limit_hit` = 0 (o su fracción documentada) en los puntos usados como techo.
- [ ] Unión por semilla con CKK: todas las semillas de las corridas estocásticas están en CKK para el mismo (N, b).
- [ ] Ningún plotter mezcla configuraciones con la misma `regime` y distinto `scheme`.
- [ ] Registrar en `experiments_log.md` marca, comando, fecha y versión de Julia.

### 7.3 Riesgos y contingencias

| Riesgo | Detección | Contingencia |
|---|---|---|
| Las semillas de CKK no coinciden con las nuevas (distinta versión de Julia) | C0.2 | Repetir CKK con `seed=16` en todos los puntos usados (C2a ampliado) o rehacer todo con una única versión |
| H1 falla (la aceptación depende de N) | C1 | Calibrar θ por N; avisar antes de continuar: cambia C3 y C5 |
| La meseta llega al borde de la rejilla | C3 | Ampliar la rejilla (16, 32 / 1/64) antes de fijar `θ_M` |
| No aparece colapso a baja temperatura | C3 | Revisar el presupuesto de selección; ampliar la rejilla hacia abajo |
| Efecto techo (Metropolis ya ≈ techo) | `η ≈ 1` en C3/C4 | Elegir puntos con `P_CKK` más baja y tamaños mayores; el análisis pasa a ser de costo |
| Cómputo excesivo | proyecciones del benchmark | Reducciones: C6a solo N ≥ 26; `R = 100`; Metropolis N = 10–23 con `R = 50`; ver abajo el ahorro de instancias sin solución |
| Colisión de marcas temporales | menos archivos que llamadas | `sleep(1.1)` entre llamadas (ya incluido en los drivers) |
| Plotters que agrupan por `regime` mezclan esquemas | figuras con puntos duplicados | Aplicar el cambio de `scheme` (sección 2.5) antes de graficar |
| `n_limit_hit` de CKK no nulo en N = 35 | `aggregated.csv` | Declarar el techo como cota inferior en esos puntos o ampliar `max_nodes` |

**Ahorro opcional (no implementado): omitir instancias sin partición perfecta.** En puntos con `P_exist < 1`, las instancias sin partición perfecta agotan siempre el tope, y pueden ser la mitad del coste. Como CKK ya sabe cuáles son (por `seed`), un argumento opcional `skip_seeds` en `run_phase_diagram_sweep` podría saltarlas; entonces el denominador de `P_sat` cambia y el análisis solo informaría `P_cond`. Es un cambio pequeño pero modifica la interpretación de `P_sat` y obliga a documentarlo en el diseño; usarlo solo si el cómputo lo exige.

---

## Anexo A — Material de apoyo (`GUIDE_assets/`) y pruebas realizadas

| Archivo | Para qué | Dónde copiarlo |
|---|---|---|
| `SA4NPP_metropolis_window.patch` | parche de `SA4NPP_phase_diagram.jl` (§2.2) | se aplica con `patch` sobre el archivo |
| `check_patch.jl` | verificador del parche | carpeta de los simuladores |
| `benchmark_speed.jl` | velocidad de CKK y Metropolis; `S_eq` | carpeta de los simuladores |
| `sa_screening_driver.jl` | selección de ventanas (C5) | carpeta de los simuladores |
| `npp_common.py` | funciones estadísticas compartidas | carpeta de los plotters |
| `select_points_from_ckk.py` | puntos informativos desde CKK | carpeta de los plotters |
| `plot_theta_screening.py` | selección de `θ_M` (C3) | carpeta de los plotters |
| `plot_sa_windows.py` | selección de ventanas (C5) | carpeta de los plotters |

**Pruebas realizadas** (entorno de pruebas; Julia 1.13.4, Python 3.12; N pequeños y presupuestos mínimos):

| Prueba | Resultado |
|---|---|
| Parche reproduce el archivo modificado; `patch` sobre una copia limpia | idéntico (`cmp`) |
| Compatibilidad hacia atrás (geométrico/logarítmico × lineal/cuadrático/cúbico; 375 réplicas) | 0 diferencias |
| Metropolis `constant` frente al motor de `T0_calibration` (`const:θ`) y ventana geométrica `L=1` frente a `anneal:θh:θc:1` (300 réplicas) | 0 diferencias |
| Extremos de ventana (6 combinaciones forma × estabilización) | última temperatura = `θ_cold`; barridas usadas = etapas × `L` |
| Propiedad de prefijo del Metropolis | 0 violaciones |
| Barrido completo con CSV: columnas nuevas, agregados, llamada antigua intacta | correcto |
| `npp_common.py`: IC de Wilson, prueba de signos (reproduce los casos de `HOW_TO_CONTINUE.md`: Δ = 0,105, IC [0,039; 0,171], p = 0,0031), Holm, prefijo, Kaplan–Meier, éxito condicional por semilla, cruce, bootstrap, selección de puntos | funciona sobre datos reales de pruebas |
| `plot_theta_screening.py`, `plot_sa_windows.py`, `select_points_from_ckk.py` | ejecutan de extremo a extremo y generan PNG y JSON |
| `sa_screening_driver.jl` (42 configuraciones) | 42 juegos de archivos y manifiesto correcto |
| `benchmark_speed.jl` | ejecuta y escribe el JSON |

**Límites de las pruebas.** Se usaron N de 14 a 30 y presupuestos de 10²–10³·N: validan la lógica, **no** el desempeño científico. En el entorno de pruebas el paquete `JSON` se sustituyó por un sustituto mínimo; en tu entorno se usa el real (el parche no lo modifica). Las figuras se generaron pero **no se inspeccionó su aspecto**. Los tiempos del entorno de pruebas no son los de tu máquina. Los programas a escribir de la sección 2.5 (`plot_convergence_time.py`, `plot_tts_scaling.py`, `paired_compare.py`, y el cambio de `plot_k_vs_N.py`), así como `plot_E_opt_scaling.py` y `bootstrap_kc.py` (aunque `npp_common.bootstrap_kc` ya existe), **no** se han implementado: sus especificaciones se apoyan en funciones de `npp_common.py` ya probadas.

## Anexo B — Hoja de comandos (en orden)

```bash
# --- C0: preparación y verificación -------------------------------------------------------------
cp SA4NPP_phase_diagram.jl SA4NPP_phase_diagram_legacy.jl
patch SA4NPP_phase_diagram.jl GUIDE_assets/SA4NPP_metropolis_window.patch
julia GUIDE_assets/check_patch.jl SA4NPP_phase_diagram_legacy.jl SA4NPP_phase_diagram.jl
julia benchmark_speed.jl 26,28,30,32,33 3 200000000

# --- C1: aceptación -----------------------------------------------------------------------------
julia -t auto T0_calibration/T0_calibration_SA4NPP.jl acceptance --N=20,25,30,35 --b-offsets=3,2,1 \
      --ninst=40 --sweeps=20000 --seed=106 --theta-grid=1/64,1/32,1/16,1/8,1/4,1/2,1,2,4,8,16

# --- C2: puntos y CKK de referencia ---------------------------------------------------------------
python select_points_from_ckk.py 20261015_110357 --sizes 26 30 35 --targets 0.9 0.7 0.5
julia -t auto Exhaustive_NPP.jl            # main con las llamadas C2a y C2b de la sección 3

# --- C3: Metropolis, selección de theta ------------------------------------------------------------
julia -t auto SA4NPP_phase_diagram.jl      # main con el bucle de theta de la sección 3
python plot_theta_screening.py --ids <9 marcas> --ckk <marca CKK seed 7> --budget-exponent 6 --tag M1

# --- C4: Metropolis final y convergencia ------------------------------------------------------------
julia -t auto SA4NPP_phase_diagram.jl      # main con las llamadas C4 y C4b
python plot_convergence_time.py --ids <marcas C4> --ckk <marcas CKK seed 16> --speed Experiments/speed_<marca>.json

# --- C5: recocido, selección de ventana ----------------------------------------------------------------
julia -t auto sa_screening_driver.jl
python plot_sa_windows.py --ckk <marca CKK seed 7> --tag S1

# --- C6: recocido final y convergencia ---------------------------------------------------------------------
julia -t auto SA4NPP_phase_diagram.jl      # main con las llamadas C6a y C6b

# --- C7: precisión infinita -----------------------------------------------------------------------------------
julia -t auto Exhaustive_NPP.jl            # CKK y KK reales (pending_experiments.md, §1A/1B)
julia -t auto SA4NPP_phase_diagram.jl      # Metropolis sobre reales (sección 3, C7)

# --- C8: análisis final -----------------------------------------------------------------------------------------
python plot_k_vs_N.py ...                  # con `scheme`
python plot_tts_scaling.py ...
python paired_compare.py --a <marcas> --b <marcas> ...
```
