# Análisis completo de resultados — T0_calibration (CORREGIDO)

**Fecha:** 2026-12-02  
**Sesión completa:** etapas `check_equivalence`, `selftest`, `pilot`, `acceptance`, `scan`, `compare` (principal y extendido)  
**Código:** `T0_calibration_SA4NPP.jl` (stdlib only, Julia 1.12.6)  
**Máquina:** 10 núcleos / 12 hilos, ~2.0·10⁷ intentos/s/hilo (3× más lento que la validación original)  

---

## 0. Resumen ejecutivo para el equipo

| Pregunta | Respuesta | Evidencia |
|---|---|---|
| ¿Es θ = ¼ (campaña) una buena temperatura? | **Está en el borde inferior de la meseta**; subir a θ = 1 gana +5–10 pp en P_sat. | `scan` + `compare` |
| ¿Ayuda el enfriamiento real? | **No** a este presupuesto (10⁷·N). El enfriamiento llega tarde y cruza al régimen congelado. | `anneal` ≈ `ref` o peor |
| ¿Cuál es la temperatura óptima? | **θ ≈ 1** (centro de la meseta 0.5–2.0). θ = 0.5 está sin probar al presupuesto completo. | `scan` + `compare` |
| ¿Se cumple el criterio pre-registrado? | **Primera rama: SÍ, exactamente en el límite** (2 de 4 puntos con Δ ≥ 0.10, p < 0.05). **Segunda rama: NO** (desplazamiento Δκ ≈ 0.33/N, no 1/N). | `compare` extendido |
| Recomendación | **Re-ejecutar campaña SA con T₀ = ⟨a⟩ (θ = 1) y α = 1 isoterma** (si se opta por mejorar). Si no, documentar que θ = ¼ está en el borde inferior de la meseta. | Decisión §4.4 del README |

> **Nota importante:** La tabla de techo Poisson/Mertens (sección 1.4 de la versión anterior) **contradice a CKK exacto** y se descarta. Solo vale el techo empírico de CKK (mismas semillas, 100 réplicas). Ver correcciones en §9.

---

## 1. Etapa `scan` — Exploración de temperatura constante

**Objetivo:** Mapear P_sat(θ) con presupuesto reducido (10⁶·N) para decidir qué temperaturas merecen probarse al presupuesto completo (10⁷·N).

**Configuración:** N = 30, 35; b = N−6, N−4, N−2 (κ = 0.80–0.94); θ ∈ {1/16, 1/8, 1/4, 1/2, 1, 2}; 100 réplicas; tope 10⁶·N barridas.

### 1.1 Resultados P_sat (intervalos de Wilson 95 %)

| N | b | κ | θ=1/16 | 1/8 | **1/4** | 1/2 | 1 | 2 |
|---|---|---|---|---|---|---|---|---|
| 30 | 24 | 0.800 | 0.00 [0.00,0.04] | 0.80 [0.71,0.87] | **0.99 [0.95,1.00]** | 1.00 | 1.00 | 1.00 |
| 30 | 26 | 0.867 | 0.00 | 0.35 [0.26,0.45] | **0.84 [0.76,0.90]** | 0.92 | 0.92 | 0.92 |
| 30 | 28 | 0.933 | 0.00 | 0.10 [0.06,0.17] | **0.42 [0.33,0.52]** | 0.50 | 0.51 | 0.50 |
| 35 | 29 | 0.829 | 0.00 | 0.16 [0.10,0.24] | **0.62 [0.52,0.71]** | 0.65 | **0.78 [0.69,0.85]** | 0.70 |
| 35 | 31 | 0.886 | 0.00 | 0.07 [0.03,0.14] | **0.24 [0.17,0.33]** | 0.35 | **0.39 [0.30,0.49]** | 0.36 |
| 35 | 33 | 0.943 | 0.00 | 0.02 [0.01,0.07] | **0.09 [0.05,0.16]** | 0.06 | 0.07 | 0.08 |

**Lectura:** θ = 1/16 está **congelado** (P_sat = 0, 100 % al tope). θ = 1/8 ya sube. La **meseta** va de θ ≈ 0.5 a 2.0, con máximo amplio en **θ ≈ 1**. θ = ¼ está en el **borde inferior** de la meseta.

### 1.2 Clasificación de θ = ¼ por punto

| punto | P(θ=¼) | máx P_sat | θ del máx | ¿θ=¼ en máx/meseta? | meseta (θ ≥ 0.25 dentro de 2 EE) |
|---|---|---|---|---|---|
| 30,24 | 0.99 | 1.00 | 0.5 | **Sí** (techo) | 0.25, 0.5, 1, 2 |
| 30,26 | 0.84 | 0.92 | 0.5 | **No** (Δ=0.08) | 0.25 |
| 30,28 | 0.42 | 0.51 | 1.0 | **Sí** | 0.25, 0.5, 1, 2 |
| 35,29 | 0.62 | 0.78 | 1.0 | **No** (Δ=0.16) | 0.25, 0.5, 2 |
| 35,31 | 0.24 | 0.39 | 1.0 | **No** (Δ=0.15) | 0.25 |
| 35,33 | 0.09 | 0.09 | 0.25 | **Sí** (plano) | 0.25, 0.5, 1, 2 |

**Conclusión del scan:** En puntos con margen real contra el techo (b=26, 28, 29, 31), **θ = 1 supera a θ = ¼ en 0.08–0.16**. θ = 0.5 y 1.0 son indistinguibles en 5 de 6 puntos. **θ = 1 es el candidato natural** para el presupuesto completo.

### 1.3 Coste en corridas exitosas (censurado: solo éxitos)

| punto | θ=¼ → MCS | mejor θ en meseta → MCS | ratio |
|---|---|---|---|
| 30,24 | 2.1·10⁶ | 1.0 → 8.7·10⁵ | **2.4× más rápido** |
| 30,26 | 5.1·10⁶ | 1.0 → 4.2·10⁶ | 1.2× |
| 30,28 | 8.0·10⁶ | 0.5 → 6.6·10⁶ | 1.2× |
| 35,29 | 1.23·10⁷ | 2.0 → 1.18·10⁷ | 1.0× |
| 35,31 | 1.59·10⁷ | 2.0 → 1.42·10⁷ | 1.1× |
| 35,33 | 1.88·10⁷ | 0.5 → 8.0·10⁶ | 2.3× (ruidoso, solo 6 éxitos) |

**No hay penalización de coste** por subir la temperatura.

### 1.4 Techo de existencia — **CORRECCIÓN: SOLO CKK EXACTO**

La aproximación Poisson/Mertens (tabla anterior en versión previa) **contradice a CKK exacto** (N=35,b=33: 0.732 vs 0.45). **Se descarta.** Solo vale el techo empírico de CKK (mismas semillas, 100 réplicas, sin censura de nodos):

| N, b | κ | techo CKK (100 réplicas) |
|---|---|---|
| 30,24 | 0.800 | 1.00 |
| 30,26 | 0.867 | 0.991 |
| 30,28 | 0.933 | 0.735 |
| 35,29 | 0.829 | 1.00 |
| 35,31 | 0.886 | 0.989 |
| 35,33 | 0.943 | 0.45 |

**Puntos informativos** (margen > 0.10): **b=28, 31, 32, 33**. b=24 y b=29 saturan el techo.

### 1.5 Decisión basada en el `scan`

> **Puntos seleccionados para `compare` (presupuesto completo):** N=35, b=30,31,32,33 (κ=0.857–0.943).  
> **Esquemas a probar:** `ref` (θ=¼), `const:1.0` (centro meseta), `anneal:θ_hot:θ_cold:1`, `anneal:θ_hot:θ_cold:10`.  
> **Razón:** máxima potencia estadística por hora. Se descarta N=30 (techo saturado).

---

## 2. Etapa `acceptance` — Calibración termodinámica

**Objetivo:** Medir la aceptación de Metropolis **en equilibrio** vs θ para definir temperaturas de arranque y congelación operativas.

**Configuración:** N=20,25,30; b=N−3,N−2,N−1; 20 instancias; 20 000 barridas (20 % burn-in); grilla θ = 1/64 … 4.

### 2.1 Resultados clave (mediana sobre N)

| cantidad | valor | interpretación |
|---|---|---|
| α_eq(θ=¼) | 0.124 | campaña principal: aceptación 12.4 % en equilibrio |
| α_eq(θ=½) | 0.246 | meseta del scan |
| α_eq(θ=1) | 0.436 | centro meseta |
| **θ_hot** (α=0.50) | **1.241** | Johnson INITPROB=0.5 en equilibrio |
| **θ_cold** (α=0.02) | **0.0355** | congelación práctica |
| θ_cold (α=0.01) | 0.0186 | comprobación estricta |
| **Λ = ln(θ_hot/θ_cold)** | **3.56** | e-folds de la ventana útil |
| ⟨E⟩/⟨a⟩ en θ=¼,½,1 | 0.249, 0.494, 0.956 | diagnóstico equilibrio: se cumple ⟨E⟩/⟨a⟩ ≈ θ |

**Transferabilidad confirmada:** α_eq(θ) coincide para N=20,25,30 dentro de ±0.01 → θ es variable universal.

---

## 3. Etapa `compare` principal — Presupuesto de campaña (N=35, b=30,31)

**Configuración:** 200 réplicas, tope 10⁷·N = 3.5·10⁸ barridas, 4 esquemas, 12 hilos, ~21 h.

### 3.1 Resultados (test de signos pareado vs `ref`)

| N | b | κ | esquema | P_sat | EE | mean MCS (éxitos) | n_scheme_only | n_ref_only | p |
|---|---|---|---|---|---|---|---|---|---|
| 35 | 30 | 0.857 | ref | 0.885 | 0.023 | 1.08·10⁸ | — | — | — |
| 35 | 30 | 0.857 | **const:1.0** | **0.950** | 0.015 | 6.75·10⁷ | 17 | 4 | **0.0072** |
| 35 | 30 | 0.857 | anneal:1 | 0.905 | 0.021 | 7.32·10⁷ | 14 | 10 | 0.541 |
| 35 | 30 | 0.857 | anneal:10 | 0.900 | 0.021 | 1.06·10⁸ | 16 | 13 | 0.711 |
| 35 | 31 | 0.886 | ref | 0.760 | 0.030 | 1.65·10⁸ | — | — | — |
| 35 | 31 | 0.886 | **const:1.0** | **0.865** | 0.024 | 1.22·10⁸ | 30 | 9 | **0.00107** |
| 35 | 31 | 0.886 | anneal:1 | 0.700 | 0.032 | 1.45·10⁸ | 18 | 30 | 0.111 |
| 35 | 31 | 0.886 | anneal:10 | 0.700 | 0.032 | 1.76·10⁸ | 20 | 32 | 0.126 |

### 3.2 Techo CKK (100 réplicas, mismas semillas, sin censura de nodos)

| N, b | κ | techo CKK | ref | const:1.0 | margen ref | margen const:1.0 |
|---|---|---|---|---|---|---|
| 35,30 | 0.857 | 0.98 | 0.885 | 0.950 | 0.095 | **0.030** |
| 35,31 | 0.886 | 0.89 | 0.760 | 0.865 | 0.130 | **0.025** |

> **Importante:** CKK se ejecutó con **100 réplicas**; `compare` usó **200 réplicas**. "Mismas semillas" solo vale para las primeras 100. La comparación con el techo debe restringirse a `sample ≤ 100` o ejecutar CKK con 200 réplicas. Ver §9.

---

## 4. Experimento extendido — Puntos de fase (N=35, b=32, 33)

**Objetivo:** Probar `const:1.0` vs `ref` donde el margen contra el techo es mayor.

### 4.1 Resultados (200 réplicas, 2 esquemas)

| N | b | κ | techo CKK | ref | const:1.0 | Δ | p | mean MCS (éxitos) |
|---|---|---|---|---|---|---|---|---|
| 35 | 32 | 0.914 | 0.73 | 0.525 | **0.630** | **+0.105** | **0.0031** | 1.89·10⁸ vs 2.29·10⁸ (−17 %) |
| 35 | 33 | 0.943 | 0.45 | 0.325 | 0.345 | +0.020 | 0.61 | ≈ igual |

---

## 5. Evaluación del criterio pre-registrado — **CORREGIDA**

> **Criterio (README §4.4):** La calibración es prometedora si algún esquema supera a `ref` en P_sat ≥ 0.10 en ≥ la mitad de los puntos informativos con p < 0.05, **o** si desplaza el cruce P_sat = ½ en ≥ 1/N.

### 5.1 Primera rama: Δ ≥ 0.10 con p < 0.05

| punto | Δ = P(const:1.0) − P(ref) | p sign-test | cumple Δ ≥ 0.10 y p < 0.05? |
|---|---|---|---|
| b=30 | +0.065 | 0.0072 | **No** (Δ < 0.10) |
| b=31 | +0.105 | 0.0011 | **Sí** |
| b=32 | **+0.105** | **0.0031** | **Sí** |
| b=33 | +0.020 | 0.61 | No |

→ **2 de 4 = 50 %**. El criterio "mitad o más" se cumple **exactamente en el límite**. Los dos puntos extra (b=32,33) se añadieron tras ver que con b=30,31 el resultado estaba en la frontera. Hay que declararlo así.

### 5.2 Segunda rama: desplazamiento del cruce P_sat = ½

**Cálculo correcto (interpolación lineal entre puntos que encuadran 0.5):**

| esquema | P_sat en b | cruce interpolado | κ |
|---|---|---|---|
| ref (θ=¼) | b=32: 0.525, b=33: 0.325 | b = 32 + (0.5−0.525)/(0.325−0.525) = **32.125** | 0.918 |
| const:1.0 | b=32: 0.630, b=33: 0.345 | b = 32 + (0.5−0.630)/(0.345−0.630) = **32.456** | 0.927 |

**Desplazamiento:** Δb = 0.331 → **Δκ = 0.0095 = 0.33/N** (con N=35). **No es 1/N.**

→ La segunda rama del criterio pre-registrado **NO se cumple** (ni "≈ 1/N" ni "con holgura").

### 5.3 Conclusión del criterio

- **Primera rama:** SÍ, exactamente en el límite (2 de 4 puntos).
- **Segunda rama:** NO (Δκ = 0.33/N, no 1/N).
- **Prueba agrupada (4 puntos):** n_scheme_only = 100, n_ref_only = 41 → p ≈ 7·10⁻⁷. La evidencia *cualitativa* es robusta; la *cuantitativa* ("≥ 0.10") es frágil.

---

## 6. Interpretación unificada: Metropolis vs SA

| esquema | qué es físicamente | resultado |
|---|---|---|
| `ref` | **Metropolis isoterma θ = 0.25** (α = 1−2⁻⁵³ enfría 0.000004 % → isoterma) | Control |
| `const:1.0` | **Metropolis isoterma θ = 1.0** | **GANA** |
| `anneal:1` | **SA real**: θ: 1.24 → 0.035 en S barridas (ρ ≈ 1−10⁻⁸) | No gana |
| `anneal:10` | SA con 10 recalentamientos | Peor |

**Conclusión:** La campaña principal **ya corría Metropolis** (disfrazado de SA). Subir la temperatura al centro de la meseta (θ = 1) gana. El enfriamiento real **no ayuda** a este presupuesto porque:
- Ventana Λ = 3.56 e-folds estrecha.
- Presupuesto S = 3.5·10⁸ → 1−ρ ≈ 10⁻⁸ por barrida.
- A f = 0.5 del presupuesto, `anneal` está en θ ≈ 0.21 → casi idéntico a `ref`. Solo *después* se vuelve más frío, cuando ya no hay presupuesto.

---

## 7. Recomendación final para el equipo

### 7.1 Si se quiere mejorar la campaña

> **Re-ejecutar la fase SA de la campaña principal con:**
> - **T₀ = sum(numbers) / N** (θ = 1, en lugar de sum/(4N))
> - **α = 1.0** (isoterma, sin enfriamiento ficticio)
> - Mismo tope: 10⁷·N barridas
> - **Coste estimado:** 10–100× este experimento (décenas–cientos de horas)
> - **Ganancia esperada:** +5–10 pp en P_sat en κ ≈ 0.85–0.90

### 7.2 Si NO se re-ejecuta (mantener campaña actual)

> Documentar en el capítulo de diseño:
> - θ = ¼ está en el **borde inferior de la meseta** de P_sat(θ).
> - θ = 1 (centro de la meseta) da **mejora significativa** (p < 0.01) a igual presupuesto.
> - El enfriamiento de la campaña (α = 1−2⁻⁵³) es **isoterma en la práctica**.
> - La campaña se mantiene con θ = ¼ por **simplicidad y continuidad**; la meseta del `scan` justifica que no es una mala elección, solo subóptima.

---

## 8. Tabla de decisiones (README §4.4) — Resultado final

| Resultado observado | Interpretación | Acción |
|---|---|---|
| `const:1.0` > `ref` (p < 0.01), `anneal` ≈ `ref` o peor | **Solo el nivel de temperatura importa**; enfriar no ayuda | Re-ejecutar SA con θ = 1, α = 1 |

---

## 9. Correcciones y limitaciones conocidas (ACTUALIZADO)

1. **Desplazamiento del cruce P_sat = ½:** Era ≈ 0.33/N, no 1/N. Segunda rama del criterio NO se cumple.
2. **Primera rama:** Se cumple exactamente en el límite (2 de 4 puntos). Los puntos b=32,33 se añadieron tras ver la frontera.
3. **Techo CKK:** 100 réplicas vs 200 de recocido. "Mismas semillas" solo para primeras 100. Restringir comparación a `sample ≤ 100` o ejecutar CKK con 200 réplicas.
4. **Techo Poisson/Mertens:** Contradice a CKK exacto (N=35,b=33: 0.732 vs 0.45). **Se descarta**.
5. **Semillas `hash`:** Reproducibles solo dentro de misma versión Julia (1.12.6 aquí vs 1.13.4 validación original). Comprobar columna `seed` en `data.csv` de CKK vs T0cal para validar coincidencia por instancia.
6. **Costo en éxitos está sesgado:** "Media en corridas exitosas" compara poblaciones distintas. Usar **costo esperado por éxito** (barridas totales / éxitos) o **media restringida con censura**. Con esa métrica la ventaja de θ = 1 probablemente sea mayor.
7. **Estructura del documento:** Se fusionaron secciones duplicadas (antes había dos secciones 1 y 8 con contenidos solapados). La recomendación final única está en §7.
8. **Solo N = 35** en `compare`; transferabilidad de θ probada en `acceptance` (N=20–30) pero no de P_sat a presupuesto completo.
9. **θ = 0.5 no probado** al presupuesto completo; `scan` lo pone dentro de 2 EE de θ = 1.
10. **b = 33** necesita > 700 réplicas para detectar Δ = 0.02 con p < 0.05.
11. **Reloj del sistema** saltó durante `scan` (elapsed_seconds negativo en params.json); datos íntegros, solo metadato de tiempo afectado.

---

## 10. Archivos generados (reproducibilidad)

| archivo | contenido |
|---|---|
| `Experiments/T0cal_acceptance_20261129_215555_{data,aggregated}.csv` | 20 inst × 9 θ × 3 N = 540 filas; θ_hot, θ_cold, Λ |
| `Experiments/T0cal_scan_20261129_215753_{data,aggregated}.csv` | 100 réplicas × 6 θ × 6 puntos = 3 600 filas |
| `Experiments/T0cal_compare_20261130_042919_{data,aggregated}.csv` | 200 réplicas × 4 esquemas × 2 puntos = 1 600 filas |
| `Experiments/T0cal_compare_20261201_092722_{data,aggregated}.csv` | 200 réplicas × 2 esquemas × 2 puntos = 800 filas |
| Logs de consola | `compare_console.log`, `scan_console.log` en temp |
| `check_equivalence.jl` | 360 réplicas, 0 diferencias vs campaña principal |

---

*Fin del análisis corregido. Este documento resume todo lo descubierto en la sesión para guiar decisiones del equipo.*