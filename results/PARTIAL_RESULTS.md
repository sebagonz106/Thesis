# Resultados parciales — NPP, Metropolis y recocido simulado

**Fecha:** 17 de diciembre de 2026  
**Estado:** Calibración de temperatura y selección de puntos completados. Campaña final en ejecución.  
**Entorno:** Julia 1.12.6 | Semillas: selección = 106, campaña final = 16

## 1. Calibración de la escala de temperatura

| Experimento | Valor |
|---|---|
| θ_hot (aceptación 0,50) | 1,2365 |
| θ_cold (aceptación 0,02) | 0,0364 |
| θ_cold (aceptación 0,01) | 0,0178 |
| Λ = ln(θ_hot / θ_cold) | 3,52 pliegues de enfriamiento |

La aceptación en un θ dado coincide entre tamaños (diferencia máxima < 0,01), por lo que θ es una variable universal transferible entre N y b. No es necesario calibrar θ por separado para cada tamaño de instancia.

## 2. Puntos informativos seleccionados con CKK

| N | b | κ = b/N | P_CKK |
|---|---|---|---|
| 26 | 22 | 0,846 | 0,93 |
| 26 | 23 | 0,885 | 0,69 |
| 26 | 24 | 0,923 | 0,49 |
| 30 | 26 | 0,867 | 0,93 |
| 30 | 27 | 0,900 | 0,75 |
| 30 | 28 | 0,933 | 0,51 |
| 35 | 31 | 0,886 | 0,89 |
| 35 | 32 | 0,914 | 0,73 |
| 35 | 33 | 0,943 | 0,45 |

Estos nueve puntos (N, b) sirven de referencia para comparar Metropolis y recocido simulado sin ajustar los puntos al algoritmo bajo prueba.

## 3. Selección de la temperatura de Metropolis

| θ | η(θ) = P_sat / P_CKK (medio) |
|---|---|
| 1/32 | 0,000 |
| 1/16 | 0,001 |
| 1/8 | 0,305 |
| 1/4 | 0,683 |
| 1/2 | 0,729 |
| 1 | 0,734 |
| 2 | 0,744 |
| 4 | 0,719 |
| 8 | 0,715 |
| 10 | 0,688 |
| 12 | 0,713 |
| 14 | 0,683 |
| 16 | 0,695 |

El éxito presenta una meseta en θ alto (θ ≥ 0,5) y un colapso a θ bajo (θ ≤ 1/16 → P_sat = 0). La temperatura óptima es θ_M = 2 (máximo de η). No se detectó colapso en el rango probado, por lo que θ_hi ≥ 16 y la meseta no se cierra.

## 4. Refinamiento alrededor de θ_M = 2

| θ | P_sat en (30, 28) | P_sat en (35, 33) |
|---|---|---|
| 1 | 0,535 | 0,070 |
| 1,414 | 0,540 | 0,075 |
| 2 | 0,540 | 0,085 |
| 2,828 | 0,520 | 0,075 |
| 4 | 0,535 | 0,070 |

No hay desplazamiento de θ_M. El valor θ = 2 se mantiene como la mejor estimación de la temperatura óptima.

## 5. Próximos pasos

- Campaña final de Metropolis: ejecutarse con θ_M = 2, presupuesto 10⁷·N, N = 10–35, semilla 16.
- Selección de ventana de recocido: una vez conocida θ_M, comparar ventanas de enfriamiento dentro y fuera de la meseta con presupuesto bajo.
