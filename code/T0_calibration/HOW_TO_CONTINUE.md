# HOW_TO_CONTINUE.md — Cómo continuar tras la calibración de T0

Base: `RESULTS_ANALYSIS.md` (etapas `acceptance`, `scan`, `compare` y comparación extendida en N = 35). Estado: faltan los resultados de θ = 0,5 frente a θ = 1 y del enfriamiento logarítmico en ventanas desde θ = 2 hasta 0,2, 0,1 y 0,02; las decisiones que dependen de ellos se marcan como **[pendiente]**.

---

## 1. Resumen ejecutivo

1. **Los resultados respaldan tu idea de fondo, con una corrección de alcance.** La campaña principal ya era, en la práctica, un muestreo de Metropolis a temperatura constante (θ = ¼). Subir a θ = 1 mejora el éxito con el mismo presupuesto en 4 de 4 puntos de N = 35 (pooled p ≈ 7·10⁻⁷). Lo que *no* está demostrado es que «el SA funcione peor que Metropolis» en general: el único SA probado enfría hasta θ = 0,036 y gasta el 55 % de su presupuesto por debajo de θ = ¼, donde el escaneo ya mostraba que P_sat se hunde. Eso es evidencia contra *enfriar hasta la congelación*, no contra enfriar.
2. **Recomendación (Opción C, sección 4):** la tesis presenta **dos métodos de búsqueda local estocástica** sobre una misma familia paramétrica: **Metropolis a temperatura constante** (método principal, θ_M ≈ 1) y **recocido con enfriamiento real dentro de la meseta** (método de contraste, ventana a fijar con los experimentos pendientes). La campaña original se conserva como el control «Metropolis θ = ¼».
3. **Presupuesto: ambas cosas, sin ejecutar dos veces.** A temperatura constante la trayectoria de una réplica no depende del tope (la ejecución con tope menor es un prefijo de la de tope mayor). Se ejecuta una sola vez con el tope grande (10⁷·N) y se reconstruye P_sat(t) para cualquier t menor con los mismos datos. Eso entrega gratis la curva «éxito frente a tiempo», el tope igualado al costo de CKK y el umbral dependiente del tiempo κ_c(N, t). El enfriamiento sí necesita corridas separadas por presupuesto (dos valores).
4. **Hay errores en `RESULTS_ANALYSIS.md` que conviene corregir antes de escribir nada** (sección 2): el cruce P_sat = ½ **no** se desplaza ≈ 1/N sino ≈ 0,33/N, por lo que la segunda rama del criterio preregistrado **no** se cumple; la primera se cumple exactamente en el límite (2 de 4 puntos); y los techos de CKK se calcularon con 100 instancias frente a 200 réplicas de recocido.
5. **Cambios en la tesis:** una subsección corta en el marco teórico (Metropolis como caso límite, con el argumento de ⟨E⟩ ≈ T), reescritura de la parte de recocido del diseño y un subapartado de calibración (secciones 6 y 7).

---

## 2. Qué establecen los resultados y qué no

### 2.1 Lo bien establecido

| Hallazgo | Evidencia |
|---|---|
| La aceptación de equilibrio en función de θ no depende de N (±0,01 para N = 20, 25, 30); θ es una variable universal | `acceptance` |
| ⟨E⟩/⟨a⟩ ≈ θ para θ ∈ [¼, 1] (0,249; 0,494; 0,956): la densidad de estados es plana a baja energía y la cadena equilibra | `acceptance` |
| θ = 1/16 está congelado (P_sat = 0 en las seis combinaciones); θ = 1/8 ya es mucho peor; la meseta va de θ ≈ 0,5 a 2 | `scan` |
| θ = 1 supera a θ = ¼ a igual presupuesto en los cuatro puntos de N = 35 | `compare` extendido |
| El enfriamiento único (θ: 1,24 → 0,036) no supera a θ = ¼ ni a θ = 1; con 10 ciclos tampoco | `compare` |

### 2.2 Cifras recalculadas (pares discordantes de `RESULTS_ANALYSIS.md`)

| b | κ | Δ = P(θ=1) − P(θ=¼) | IC 95 % (Wald, pareado) | p (signos) |
|---|---|---|---|---|
| 30 | 0,857 | 0,065 | [0,021; 0,109] | 0,0072 |
| 31 | 0,886 | 0,105 | [0,046; 0,164] | 0,0011 |
| 32 | 0,914 | 0,105 | [0,039; 0,171] | 0,0031 |
| 33 | 0,943 | 0,020 | [−0,037; 0,077] | 0,61 |
| **agrupado** | | | n_scheme_only = 100, n_ref_only = 41 | **7·10⁻⁷** (9·10⁻⁸ sin b = 33) |

La heterogeneidad de b = 33 respecto a los demás es moderada (z ≈ 2,2) y esperable: cerca del precipicio P_sat es pequeña y la diferencia absoluta se comprime.

### 2.3 Correcciones necesarias en `RESULTS_ANALYSIS.md`

1. **El desplazamiento del cruce P_sat = ½ está mal calculado.** Se extrapoló a «b ≈ 33,5» aunque P_sat(θ = 1, b = 33) = 0,345 < 0,5. Con la interpolación lineal entre los puntos que realmente encuadran el valor 0,5:
   - θ = ¼: cruce en b = 32,125 → κ = 0,918;
   - θ = 1: cruce en b = 32,456 → κ = 0,927;
   - Δκ = 0,0095 = **0,33/N**, no 1/N. La segunda rama del criterio preregistrado **no** se cumple (ni «≈ 1/N» ni «con holgura»).
2. **La primera rama se cumple exactamente en el límite:** 2 de 4 puntos tienen Δ ≥ 0,10 (ambos con Δ = 0,105, con cotas inferiores del IC en 0,04–0,05). Los dos puntos extra (b = 32, 33) se añadieron después de ver que con b = 30, 31 el resultado estaba justo en la frontera. Hay que declararlo así. La conclusión *cualitativa* es robusta (prueba agrupada); la *cuantitativa* («≥ 0,10») es frágil. Para la tesis, quedarse con: «mejora significativa y consistente en signo, de 0,02 a 0,10 según la cercanía a κ_c».
3. **Techo de CKK: instancias distintas.** CKK se ejecutó con 100 réplicas y el recocido con 200; «las mismas semillas» solo vale para las primeras 100. Con 100 instancias el error estándar del techo es 0,03–0,05, del mismo orden que los márgenes que se discuten (0,025–0,030). Solución: restringir la comparación con el techo a `sample ≤ 100`, o ejecutar CKK con 200 réplicas en N = 35, b = 30–33 (barato frente al recocido).
4. **La tabla de techo «Poisson / Mertens» (§1.4) contradice a CKK exacto** (N = 35, b = 33: 0,732 frente a 0,45). Se descarta; solo vale el techo exacto.
5. **Verificación pendiente de que las semillas coinciden entre versiones de Julia.** Estas corridas usaron Julia 1.12.6; la campaña de CKK usó otra (por definir). `hash` no está garantizado entre versiones. Comprobación barata: comparar la columna `seed` de `data.csv` de CKK con la de `T0cal_*_data.csv` para las mismas ternas `(N, b, sample)`. Si difieren, el techo «por instancia» deja de ser válido; solo podría conservarse como comparación de probabilidades marginales, suponiendo instancias estadísticamente equivalentes.
6. **El costo en éxitos está sesgado.** «Media de barridas en corridas exitosas» compara poblaciones distintas: un esquema que resuelve más instancias incluye las más difíciles, por lo que su media condicional sube. Usar el costo esperado por éxito (barridas totales de todas las réplicas / número de éxitos) o la media restringida con censura. Con esa métrica la ventaja de θ = 1 probablemente sea mayor que la reportada.
7. **Estructura del documento:** hay dos secciones «1» y «8» con contenidos solapados (resultados con N = 35, b = 30, 31 y luego ampliados). Conviene fusionarlas para evitar contradicciones (por ejemplo, la segunda «recomendación final» aún dice «mejora marginal»).

### 2.4 Lo que no se puede afirmar todavía

- «El SA funciona peor que Metropolis»: solo se ha probado un esquema (geométrico, un ciclo o diez, θ_hot = 1,24, θ_cold = 0,0355). Pendiente: ventanas dentro de la meseta y el logarítmico.
- «θ = 1 es óptimo»: sólo N = 35 a presupuesto completo (y N = 30, 35 a un décimo en `scan`). θ = 0,5 está sin probar al presupuesto completo.
- Generalidad en N: la transferabilidad de θ está probada en la aceptación, no en P_sat a presupuesto completo.
- Cualquier afirmación sobre el costo relativo con CKK: no se ha medido tiempo por réplica ni por nodo.

---

## 3. Interpretación coherente con los datos (para el texto de la tesis)

1. **Qué mide el recocido en este problema.** Con una cadena ergódica a temperatura constante, P_sat(t) crece con el tiempo y tiende, para t → ∞, a la probabilidad de que exista una partición perfecta, es decir, al resultado de CKK. Por tanto κ_c^{Metropolis}(N, t) converge a κ_c^{CKK}(N): la distancia entre ambos es un efecto de **tiempo finito**, no una transición distinta. Lo que debe estudiarse es cómo evoluciona esa distancia con t y con N (la ley de escala t* ~ 2^{aN}).
2. **Meseta y precipicio.** A baja energía la densidad de estados es plana, de modo que E ~ Exp(T) y la probabilidad de que una configuración equilibrada tenga E ≤ 1 crece como 1/T. Pero el tiempo de decorrelación crece al bajar T. El producto da una meseta ancha (θ ≈ 0,5–2) y un colapso para θ ≲ 1/8. Es una explicación heurística que los datos de `scan` sostienen cualitativamente; se puede contrastar con la dependencia del costo esperado por éxito frente a θ (sección 5.1, análisis A6).
3. **Por qué enfriar hasta la congelación no ayuda.** El paisaje es de tipo energía aleatoria (Mertens, 1998, 2001): sin correlación entre vecinos a baja energía, no hay «embudo» que un enfriamiento lento pueda aprovechar. El único beneficio posible del enfriamiento es desplazar la temperatura hacia el borde frío de la meseta *sin cruzarlo*. El esquema probado cruza el borde en el 45 % de su presupuesto (θ < ¼ desde el 45 %; θ < 1/8 desde el 65 %), y a mitad de presupuesto está en θ = 0,21, casi idéntico a la campaña original.
4. **Lo que explica la campaña original.** α = 1 − 2⁻⁵³ es isoterma (variación < 10⁻⁷). La campaña era, de hecho, Metropolis con θ = ¼, en el borde frío de la meseta: cerca de un precipicio y por debajo del óptimo.

---

## 4. Opciones evaluadas

| Opción | Descripción | Costo | Ganancia científica | Riesgo | Veredicto |
|---|---|---|---|---|---|
| **A. Solo documentar** | Mantener la campaña (θ = ¼); anexar la calibración como estudio independiente | Mínimo | Baja: el resultado principal de SA queda subóptimo y rotulado «recocido» sin serlo | Un revisor pregunta por qué no θ = 1; el nombre «recocido» es inexacto | No recomendada |
| **B. Sustituir SA por Metropolis** | Re-ejecutar la campaña con θ = 1 sin enfriamiento; el recocido real queda en un apéndice | Medio (≈ 60–110 h) | Media: resultado principal honesto y mejor; pierde el estudio de enfriamiento en el cuerpo | Se afirma «Metropolis > SA» con un solo esquema de SA | Aceptable como plan mínimo |
| **C. Dos métodos sobre una familia paramétrica (recomendada)** | Metropolis θ_M como método principal; SA con ventana dentro de la meseta como método de contraste; análisis de presupuesto con datos de prefijo | Medio-alto (≈ 105–200 h en total, la mitad corresponde al recocido de contraste) | Alta: describe la transición como función del tiempo y de la temperatura, y contrasta enfriar con no enfriar con evidencia | Depende de los resultados pendientes para la ventana del SA | **Recomendada** |
| **D. Máxima** | C + escalas completas de tiempo de solución, CKK hasta N = 40, trayectorias en ambas configuraciones, N adicionales | Alto (≥ 300 h) | Marginal sobre C para el objetivo de la tesis | Dispersa el capítulo | Solo los elementos baratos de D (sección 5) |

**Por qué C.** Los datos separan dos cuestiones que la campaña original mezclaba: el *nivel* de temperatura (importa; efecto grande y consistente) y el *enfriamiento* (hasta ahora no aporta). Para describir bien el problema hace falta ambas, y la tesis puede presentarlas como una familia con extremos definidos (Metropolis: θ_inicial = θ_final; SA: θ_inicial > θ_final) en lugar de un algoritmo con un parámetro mal ajustado.

---

## 5. Plan recomendado

### 5.1 Ahora, sin cómputo adicional (o casi)

| Id | Tarea | Entrada | Salida |
|---|---|---|---|
| A1 | Comprobar semillas CKK ↔ T0cal (columna `seed`) y, en su defecto, regenerar instancias y comparar | `data.csv` de ambos | OK / diferencias; decide la validez del techo por instancia |
| A2 | Techo de CKK con las mismas 100 instancias (o ejecutar CKK con 200 réplicas en N = 35, b = 30–33) | `data.csv` de CKK; `T0cal_compare_*_data.csv` | Márgenes y «tasa de éxito condicional a que exista partición» |
| A3 | Reescribir `RESULTS_ANALYSIS.md` con las correcciones de 2.3 (cruces, criterio, techo, costo) | este documento | Documento corregido |
| A4 | **Curvas P_sat(t) por prefijo** para θ = ¼ y θ = 1 (N = 35, b = 30–33) y para la rejilla θ de `scan` (N = 30, 35): fracción de réplicas con `success` y `n_MCS_used ≤ t`, para t = 10⁴·N, 10⁵·N, 10⁶·N, 10⁷·N. Solo válido para esquemas constantes (`ref`, `const:*`) | `T0cal_*_data.csv` | Familia κ_c(N, t) y figura «éxito frente a tiempo» |
| A5 | **Benchmark de velocidad** de CKK (nodos/s) y de Metropolis (barridas/s) por N (28–35) en la misma máquina; convertir ambos costos a segundos | `pilot` y un cronometraje de `ckk_search` | Tope igualado en tiempo a CKK: S_eq(N) = t_CKK(N, κ_c) · (barridas/s) |
| A6 | Costo esperado por éxito (barridas totales / éxitos) frente a θ; ajuste de ln(costo) frente a 1/θ en la meseta y su borde (prueba de activación) | `scan`, `compare` | Soporte cuantitativo de la explicación meseta–precipicio |
| A7 | Prueba agrupada y estratificada (por punto) de pares discordantes, y IC de Δ pareado, para todo contraste | `data.csv` | Tablas para el capítulo (en vez del umbral Δ ≥ 0,10) |
| A8 | Medición de tiempo por réplica en futuras corridas (`time_ns()` alrededor de la búsqueda) en `T0_calibration_SA4NPP.jl` y en `Exhaustive_NPP.jl` | código | Comparaciones a igual tiempo reales |

A4 responde a tu pregunta sobre el máximo de pasos: **mantener 10⁷·N como tope de ejecución, y mostrar además el tope igualado a CKK como un corte de análisis** (no una corrida distinta).

### 5.2 Decisiones que esperan los experimentos pendientes

| Pregunta | Regla de decisión (fijada de antemano) |
|---|---|
| θ_M: ¿1 o 0,5? | Si el contraste pareado de θ = 0,5 frente a θ = 1 no es significativo (p ≥ 0,05) en N = 35 (b = 31, 32), **θ_M = 1** (centro geométrico de la meseta 0,5–2; aceptación de equilibrio 0,44; coincide con el θ_hot de Johnson ≈ 1,24). Si θ = 0,5 supera a θ = 1 (p < 0,01) y el efecto se repite en N = 30, adoptar θ_M = 0,5 y declarar la dependencia con κ si se observa. |
| ¿Algún enfriamiento supera a Metropolis? | **[pendiente]** Para cada ventana [θ_ini, θ_fin] (θ_ini = 2; θ_fin = 0,2; 0,1; 0,02) comparar con `const:θ_M` en los mismos puntos. Si alguna ventana con θ_fin ≥ 0,25 supera a la constante con p < 0,01 en ≥ 2 puntos, el SA de contraste usa esa ventana. Si no, el SA queda como control negativo con su mejor ventana, y la conclusión de la tesis es que el enfriamiento no aporta. |
| ¿Mantener el logarítmico? | Solo si es la forma ganadora entre las ventanas probadas; si no, se omite (el de β = 10⁻⁴ de la campaña era isotermo y se descarta junto con ella). |

### 5.3 Campañas nuevas (tras las decisiones de 5.2)

**E1. Campaña de Metropolis (método principal).**

| Parámetro | Valor |
|---|---|
| Código | `T0_calibration_SA4NPP.jl` (motor `const:<θ_M>`); propongo añadir una etapa `campaign` con ventanas de `b` por N y salida compatible con los graficadores actuales |
| N | 10–35 (paso 1) |
| b | N−4,…,N−1 (N ≤ 27); N−6,…,N−1 (N ≥ 28) |
| Esquema | constante, θ = θ_M |
| Réplicas | 100 (N ≤ 29); 200 (N ≥ 30) |
| Tope | 10⁷·N barridas |
| Semilla | 16 |
| Costo | ≈ 60–110 h en tu máquina (cota superior: 2,6 h por punto, esquema y 200 réplicas en N = 35, escalado por (N/35)²; los b fáciles terminan antes) |

La campaña original (θ = ¼) se reutiliza como control, sin repetirla. Con esto se obtiene κ_c^{Metropolis}(N), κ_c(N, t) por prefijo y la ley de escala del costo.

**E2. Recocido de contraste (solo N ≥ 30).** Parámetros según 5.2; puntos N = 30–35 con b como en E1; 200 réplicas; dos presupuestos S ∈ {10⁶·N, 10⁷·N} (el esquema depende de S, no se puede reconstruir por prefijo). Costo ≈ 45–90 h.

**E3. Pruebas pequeñas de una sola celda (≈ 2,6 h cada una).**
- Inicio KK frente a aleatorio con Metropolis θ_M (N = 35, b = 31, 200 réplicas). Hipótesis nula: a θ = 1 la cadena olvida el estado inicial en unas decenas de barridas frente a presupuestos de 10⁸, así que **no hay que repetir la campaña de inicio KK**.
- θ_M frente a θ = ¼ en N = 28 y N = 32 (para verificar que el efecto no es exclusivo de N = 35).

**E4. Trayectorias.** Repetirlas con `const:θ_M` en N = 30, 35 (b = N−4,…,N): el análisis E(t) de la configuración final (ya definido en `pending_experiments.md`, §3) pasa a ser el de Metropolis.

**E5. Reales (precisión infinita).** Mantener los experimentos 1A–1C de `pending_experiments.md`, con el recocido de 1C sustituido por Metropolis a θ_M. Los barridos de α y β del §2 de `pending_experiments.md` **se reemplazan** por las ventanas de θ ya en marcha (más informativos).

**E6. Opcionales.** CKK para N = 36–40 solo si el ajuste de κ_∞ queda poco restringido; ampliar CKK a 200 réplicas en N = 35 (A2).

### 5.4 Qué analizar con E1 (resultados que dan valor a la tesis)

1. κ_c^{Metropolis}(N) con IC por bootstrap, frente a κ_c^{CKK}(N) y κ_c(N) teórico: brecha Δκ(N).
2. Familia κ_c(N, t) para t ∈ {10⁴, 10⁵, 10⁶, 10⁷}·N: ¿la brecha se cierra con t? ¿cómo?
3. Tiempo hasta la solución en κ de referencia (donde la probabilidad de partición perfecta es ½): su crecimiento exponencial en N (tasa de Metropolis) frente a la tasa de CKK (≈ 0,85, Gent y Walsh), ambos medidos como costo esperado por éxito.
4. Tasa de éxito condicional a que exista partición, P(éxito | ∃ partición perfecta), por (N, κ): es la medida de eficiencia más limpia y elimina el techo.
5. Comparación pareada con la campaña original por punto y agrupada.

---

## 6. Cambios en la tesis

| Documento | Cambio |
|---|---|
| `Background.tex` | Añadir una subsección corta, «Muestreo de Metropolis a temperatura constante», como caso límite del recocido: densidad de estados plana, E ~ Exp(T), ⟨E⟩ ≈ T, tiempo finito y convergencia a la existencia. Citar Johnson et al. (1991) por INITPROB y el criterio de congelación (equilibrio, no estados aleatorios) y Mertens (1998, 2001). No se necesitan referencias nuevas. |
| `Design.tex` | (i) Presentar Metropolis como método principal, definido por θ = T/⟨a⟩ y la aceptación de equilibrio; (ii) retirar la «temperatura prácticamente constante» como salvedad del recocido: ya no es una salvedad sino el método; (iii) el recocido se define con θ_ini > θ_fin dentro de la meseta; (iv) subsección de calibración (aceptación, escaneo, transferibilidad en N); (v) actualizar la tabla de campaña, las filas de recocido, los marcadores de tope y el análisis por prefijo; (vi) declarar el criterio preregistrado y su resultado exacto. |
| `pending_experiments.md` | Sustituir §2 (barridos de α, β) por E2; actualizar §1C y §3 con θ_M; añadir E1 y E3. |
| `REFERENCES.md` | Nota sobre el origen empírico de θ = ¼ (control) y sobre el criterio de aceptación de Johnson (medido en equilibrio). |
| Resultados (futuro) | Tres bloques: calibración de θ; Metropolis frente a CKK (κ_c(N, t) y escalas de tiempo); recocido real como contraste. |

**Redacción segura para la afirmación principal:** «A igual presupuesto, el muestreo de Metropolis en la meseta de temperatura resuelve significativamente más instancias que la configuración inicial de la campaña (θ = ¼), y que un enfriamiento geométrico hasta la temperatura de congelación; [el enfriamiento dentro de la meseta aporta / no aporta una mejora adicional (pendiente)]». Evitar «el SA funciona peor que Metropolis» sin esa precisión.

---

## 7. Presupuesto de pasos de Monte Carlo: análisis de opciones

| Opción | Efecto | Veredicto |
|---|---|---|
| Mantener 10⁷·N | Mayor P_sat; más cerca del límite de CKK; costo dominado por las réplicas fallidas | **Sí, como tope de ejecución** |
| Reducir al costo de CKK | Comparación de costo «justa» entre algoritmos; pierde información en la región difícil | Como **corte de análisis** (A4/A5), no como corrida |
| Ambos | Se ejecuta una vez con el tope grande y se reconstruye P_sat(t) a cualquier tiempo menor (válido porque la trayectoria a temperatura constante no depende del tope) | **Recomendada** |
| Tope por N distinto | Ahorro de cómputo en N pequeño | Innecesario: en N pequeño las corridas con éxito son baratas; las fallidas son pocas |

**Cómo igualar costos con CKK.** Los costos están en unidades distintas (nodos frente a intentos de movimiento; un nodo es O(N) por el copiado del vector, un intento es O(1)). La comparación honesta es **a igual tiempo de pared** en la misma máquina: medir nodos/s de CKK y barridas/s de Metropolis (A5), tomar el tiempo mediano de CKK en cada (N, b), y convertirlo a barridas. Como alternativa independiente de la implementación, informar también los dos conteos sin convertir. Por último, registrar el tiempo por réplica en las corridas nuevas (A8).

---

## 8. Riesgos y límites

- **Un solo tamaño (N = 35)** a presupuesto completo. E3 amplía a N = 28 y 32; E1 lo resuelve de forma sistemática.
- **El efecto se comprime cerca del precipicio** (b = 33: Δ = 0,02). Para detectarlo harían falta unas 700 réplicas; no vale la pena, basta declararlo.
- **La campaña completa es cara** (≈ 60–110 h solo E1). Si hay que recortar, empezar por N ≥ 30 y dejar N < 28 con 100 réplicas.
- **Las conclusiones sobre SA dependen de la ventana de enfriamiento**, que aún no se conoce. No redactar el capítulo del recocido antes de tenerla.
- **Reproducibilidad entre versiones de Julia** (1.12.6 aquí, otras en la campaña original): comprobar A1 antes de hacer cualquier comparación por instancia.

---

## 9. Qué necesito de ti para continuar

1. Resultados de θ = 0,5 frente a θ = 1 y del enfriamiento logarítmico en las ventanas θ = 2 → {0,2; 0,1; 0,02}, con sus `*_data.csv`, `*_aggregated.csv` y `*_params.json`.
2. `data.csv` de CKK (N = 35, b = 30–33) y la versión de Julia con la que se ejecutó, para A1 y A2.
3. Tiempo por nodo de CKK y por barrida de Metropolis (A5), o autorización para añadir el cronometraje (A8).
4. Tu decisión sobre la Opción C y autorización para: (a) añadir la etapa `campaign` y el cronometraje a `T0_calibration_SA4NPP.jl`, (b) corregir `RESULTS_ANALYSIS.md`, (c) reescribir `Design.tex`, `pending_experiments.md` y la subsección de `Background.tex` una vez fijadas θ_M y la ventana del SA.
