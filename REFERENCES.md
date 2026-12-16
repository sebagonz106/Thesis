# REFERENCES.md — Bibliografía de la tesis sobre el Number Partitioning Problem (NPP)

Documento de consulta para trabajo futuro: sustituye la necesidad de reenviar los artículos completos. Cada ficha recoge la idea esencial, las ideas principales y el desarrollo (planteamiento, resultados, discusión), con indicaciones de dónde buscar cada dato en el original.

**Convenciones.** `[clave]` es la clave de `Bibliography.bib`. «§» = sección, «Fig.» = figura, «Ec.» = ecuación, «Teo.» = teorema. NPP = *Number Partitioning Problem*; KK = heurística de Karmarkar–Karp (diferenciación); CKK = *Complete Karmarkar–Karp* (Korf); SA = recocido simulado; N (o n) = cantidad de números; b (o m) = bits por número; κ = parámetro de control de la transición. «Leído» indica qué parte del artículo se revisó; lo no leído no se resume.

---

## 0. Índice y estado

| Clave | Referencia | Estado de lectura |
|---|---|---|
| `gent1996` | Gent & Walsh (1996). *Phase transitions and annealed theories: Number partitioning as a case study.* ECAI-96, pp. 170–174 (informe técnico IRST 9601-06, ene. 1996) | Completo |
| `gent1998` | Gent & Walsh (1998). *Analysis of heuristics for number partitioning.* Computational Intelligence 14(3), 430–451 | Completo (secciones 1–15; figuras solo por su pie) |
| `mertens1998` | Mertens (1998). *Phase transition in the number partitioning problem.* Phys. Rev. Lett. 81(20), 4281–4284 (PDF: arXiv cond-mat/9807077v3) | Completo |
| `mertens2001` | Mertens (2001). *A physicist's approach to number partitioning.* Theor. Comput. Sci. 265(1–2), 79–108 (PDF: arXiv cond-mat/0009230v2) | Completo |
| `mertens2006` | Mertens (2006). *The easiest hard problem: Number partitioning.* En Percus, Istrate, Moore (eds.), *Computational Complexity and Statistical Physics*, OUP, pp. 125–139 (PDF: arXiv cond-mat/0310317, oct. 2003) | Completo |
| `borgs2001` | Borgs, Chayes & Pittel (2001). *Phase transition and finite-size scaling for the integer partitioning problem.* Random Struct. Algorithms 19(3–4), 247–288 (PDF: informe técnico MSR-TR-2000-68, ago. 2001) | Resumen, introducción y enunciados de Teo. A–E; demostraciones no leídas |
| `ferreira1998` | Ferreira & Fontanari (1998). *Probabilistic analysis of the number partitioning problem.* J. Phys. A 31, 3417–3428 (PDF: arXiv adap-org/9801002) | Completo salvo figuras |
| `korf1998` | Korf (1998). *A complete anytime algorithm for number partitioning.* Artificial Intelligence 106, 181–203 | §1–§8 completos; §9–§10 (cierre) no leídos |
| `johnson1991` | Johnson, Aragon, McGeoch & Schevon (1991). *Optimization by simulated annealing: An experimental evaluation; Part II, Graph coloring and number partitioning.* Oper. Res. 39(3), 378–406 | §1 y §3 (NPP) y §4 completos; la parte de coloración de grafos solo de forma panorámica |
| `kirkpatrick1983` | Kirkpatrick, Gelatt & Vecchi (1983). *Optimization by simulated annealing.* Science 220(4598), 671–680 | Lectura parcial: introducción, analogía física, esquema de enfriamiento, resumen y conclusiones; aplicaciones (partición de circuitos, colocación, cableado, TSP) de forma panorámica |
| `angelini2026` | Angelini, Avila-González, D'Amico, Machado, Mulet & Ricci-Tersenghi (2026). *Algorithmic thresholds in combinatorial optimization depend on the time scaling.* Phys. Rev. X 16, 011045 | Completo salvo apéndices C (FMS) en detalle |
| `merkle1978` | Merkle & Hellman (1978). *Hiding information and signatures in trapdoor knapsacks.* IEEE Trans. Inf. Theory IT-24(5), 525–530 | Completo |
| `garey1979` | Garey & Johnson (1979). *Computers and Intractability.* W. H. Freeman | **No disponible** (solo lo que otros artículos dicen de él) |
| `johnson1989` | Johnson et al. (1989). *Optimization by simulated annealing… Part I, Graph partitioning.* Oper. Res. 37(6), 865–892 | **No disponible** (solo lo que dice la Parte II) |
| `newman1999` | Newman & Barkema (1999). *Monte Carlo Methods in Statistical Physics.* OUP | **No disponible** |
| `karmarkar1982` | Karmarkar & Karp (1982). *The differencing method of set partitioning.* Informe UCB/CSD 82/113 | **No disponible** (descrito por Korf, Gent–Walsh, Mertens, Johnson) |
| `hajek1988` | Hajek (1988). *Cooling schedules for optimal annealing.* Math. Oper. Res. 13(2), 311–329 (DOI 10.1287/moor.13.2.311) | Completo (texto íntegro, copia no oficial con extracción de OCR defectuosa en las fórmulas; contrastado con el resumen del editor y con Bertsimas & Tsitsiklis, 1992) |
| `bezanson2017` | Bezanson, Edelman, Karpinski & Shah (2017). *Julia: A fresh approach to numerical computing.* SIAM Rev. 59(1), 65–98 (PDF: arXiv 1411.1607v4) | Parcial: resumen, índice, y secciones introductorias; datos bibliográficos contrastados en arXiv y DSpace@MIT. Se usa solo para citar el lenguaje |
| `bauke2004` | Bauke, Franz & Mertens (2004). *Number partitioning as random energy model.* J. Stat. Mech. P04003 (PDF: arXiv cond-mat/0402010) | Completo (versión de arXiv, preprint) |
| `hoos1998` | Hoos & Stützle (1998). *Evaluating Las Vegas Algorithms — Pitfalls and Remedies.* UAI-98, pp. 238–245 (PDF: arXiv 1301.7383) | En gran parte (resumen, definiciones y secciones de evaluación) |
| `roberts1997` | Roberts, Gelman & Gilks (1997). *Weak convergence and optimal scaling of random walk Metropolis algorithms.* Ann. Appl. Probab. 7(1), 110–120 | Solo resumen y presentación |
| `junier2004` | Junier & Kurchan (2004). *Microscopic realizations of the trap model.* J. Phys. A 37(13), 3945–3965 (PDF: arXiv cond-mat/0311158v1; revista J. Phys. A 37, 3945–3965, 2004) | Completo (arXiv v1); versión de revista contrastada vía DOI |

Fuentes **retiradas** de la bibliografía por no disponerse del artículo y no ser imprescindibles: Fu (1989), Cheeseman et al. (1991), Kirkpatrick & Selman (1994), Monasson et al. (1999). Sus datos y lo que otros artículos dicen de ellas están en §6.

---

## 1. Mapa temático (dónde buscar cada cosa)

| Tema | Mirar en |
|---|---|
| Definición del NPP, discrepancia, partición perfecta (E = 0 si la suma es par, 1 si es impar) | `borgs2001` §2; `mertens2001` §1; `gent1998` §2 |
| NP-completitud débil, programación dinámica, pseudopolinomialidad | `gent1998` §2 y §4; `mertens2001` §2; `mertens1998` (p. 3) |
| Parámetro κ y su valor crítico | `gent1996` §3–4; `mertens1998` Ec. 14–15; `mertens2001` Ec. 32–36; `mertens2006` Ec. 9–12; `borgs2001` Teo. A–B |
| Ventana de escalado y transición de primer orden | `borgs2001` (Cor., Obs. iii) |
| Distribución del óptimo y de los k mejores (modelo de costes aleatorios) | `mertens2001` §4; `mertens2006` §V; `borgs2001` Teo. D–E |
| Escalado de tamaño finito de la probabilidad de partición perfecta | `gent1996` §4; `gent1998` §7 |
| Coste del algoritmo completo (nodos) y la transición | `gent1996` §5; `gent1998` §8; `korf1998` §4–5; `mertens2001` §2 (Fig. 2); `mertens2006` §II y §III |
| Dónde están las instancias más difíciles | `korf1998` §5; `gent1998` §8; `mertens2006` §III (N_c = B/κ_c) |
| Calidad de las heurísticas (voraz, KK, KK2) frente a κ | `gent1998` §11–13; `mertens2006` §IV; `gent1996` §9 |
| Descripción de KK y de CKK (árbol, poda) | `korf1998` §2.6, §3; `mertens2001` §2; `mertens2006` §II; `gent1998` §3–4 |
| Recocido simulado aplicado al NPP | `johnson1991` §3; `ferreira1998` (§1, §3); `mertens2001` §4.3 |
| Fundamentos del SA y del esquema de enfriamiento | `kirkpatrick1983`; `johnson1991` §1 (algoritmo genérico, Fig. 1) |
| Umbrales algorítmicos dependientes del tiempo y método de cruces | `angelini2026` §III–VI, Apéndices A–B |
| Aplicaciones del NPP y vínculo con mochila/criptografía | `mertens2006` §I; `gent1996` §1; `merkle1978`; `korf1998` §1 |
| Variantes (balanceado, restringido, q-vías) | `mertens2001` §3.3–3.4; `gent1996` §7; `korf1998` §7 |
| Calendario logarítmico de enfriamiento y condición de convergencia | `hajek1988` (Teorema 1 y Observación 1) |
| Lenguaje de programación de los simuladores | `bezanson2017` |
| Densidad de estados, energía aleatoria local, modelo de trampas | `bauke2004` |
| Distribución de tiempos de ejecución de algoritmos de Las Vegas | `hoos1998` |
| Aceptación como criterio de ajuste de Metropolis | `roberts1997` |

---

## 2. Notación y parámetros: comparación entre fuentes

| Fuente | Números | Parámetro de control | Valor crítico |
|---|---|---|---|
| Gent–Walsh | enteros uniformes en (0, l] | κ = log₂(l)/n (de κ = 1 − log₂⟨Sol⟩/n con ⟨Sol⟩ = 2ⁿ/l) | 0,96 ± 0,02 (ajuste, n ≤ 30); ν = 1 ± 0,3 |
| Mertens 1998 | positivos con paso Δa (enteros: Δa = 1) | κ = ln[(3/Δa²)(1/N)Σaⱼ²]/(N·2 ln 2); κ̃ = log₂A/N, y κ = κ̃ + O(1/(NA)) | κ_c(N) = 1 − ln(πN/6)/(N·2 ln 2) = 1 − log₂(πN/6)/(2N) → 1 |
| Mertens 2001 | b bits | κ = b/N + O(2⁻ᵇ)/N (Ec. 35) | igual; condición de existencia: b < N − ½ log₂(πN/6) (Ec. 36) |
| Mertens 2001 (balanceado) | b bits | misma idea | κ_c = 1 − log₂(πN/√12)/N; b < N − log₂(πN/√12) (Ec. 57–59) |
| Mertens 2006 | 2^{κN} | κ = bits/N | κ_c = 1 − log₂N/(2N) − (1/2N)log₂(π/6) (Ec. 11) |
| Borgs et al. | enteros uniformes en {1,…,M}, M = 2^m | κ = m/n | κ = 1 (Teo. A); centro de la ventana κ_n = 1 − log₂n/(2n) + λ_n/n |
| Ferreira–Fontanari, Johnson II, Mertens (caso continuo) | reales uniformes en [0,1] | no hay κ (precisión infinita, κ → ∞) | siempre en la fase difícil |

Observaciones: (i) «b/N» es una aproximación de κ para enteros de b bits; (ii) el 0,96 de Gent–Walsh se atribuye a las correcciones de tamaño finito de orden log N / N (Mertens 1998, 2001, 2006); (iii) «solución única» en la fase difícil significa única salvo la simetría global de signos σ → −σ (Mertens 1998 habla de «2 soluciones»; Borgs, Teo. C iii).

---

## 3. Resultados cuantitativos clave (consulta rápida)

| Resultado | Valor | Fuente |
|---|---|---|
| Nº esperado de particiones perfectas (teoría annealed) | ⟨N⟩ = 2ⁿ/l | `gent1996` §2 |
| Entropía a T = 0 | S = N(κ_c − κ) ln 2, es decir log₂Ω(0) = N(κ_c − κ) | `mertens1998` Ec. 13; `mertens2006` Ec. 10 |
| Discrepancia media del óptimo, κ > κ_c (enteros) | ⟨E₀⟩ = √(2πΣaⱼ²)·2⁻ᴺ | `mertens1998` Ec. 19 |
| Ídem, reales uniformes en [0,1) | E₀ = √(2πN/3)·2⁻ᴺ = 1,447·√N·2⁻ᴺ | `mertens1998` Ec. 20; `mertens2001` Ec. 41 |
| Cota annealed de Ferreira–Fontanari (sin restricción) | ≈ 0,266·√N·2⁻ᴺ (peor ajuste); ajuste numérico propio 1,12·√N·2⁻ᴺ (N ≤ 24) | `ferreira1998` Ec. 29; `mertens1998` |
| Discrepancia óptima, caso balanceado, κ > κ_c | ⟨E₁⟩ = π√(⟨a²⟩−⟨a⟩²)·N·2⁻ᴺ | `mertens2001` Ec. 60 |
| Distribución del óptimo escalado (fase difícil) | ε₁ = M·P(0)·E₁ ~ Exp(1); ε_k ~ Gamma(k,1); r = σ/media = 1 (no autopromediante) | `mertens2001` Ec. 77–80; `borgs2001` Teo. D, E |
| Probabilidad de partición perfecta en la ventana | 1 − ½·r(λ)(r(λ)+1), r(λ) = exp(−√(3/2π)·2^{−λ}) | `borgs2001` Teo. B |
| Entropía por variable | s(κ) = máx{0, 1 − κ}; derivada discontinua en κ = 1 (primer orden) | `borgs2001` Cor. |
| Ancho de la ventana de escalado | Θ(1/n) (frente a n^{−1/3} en grafos aleatorios y 2-SAT) | `borgs2001` Obs. iii |
| KK perfecta si κ < κ_kk(N) | depende de N y parece → 0; con Yakir α ≈ 0,72, KK da N^{−α log N} | `mertens2006` §IV |
| KK es óptimo para n ≤ 4 | demostrado | `gent1998` Teo. 1; `mertens2001` |
| Reescalado de la calidad heurística | κ_c ≈ 0,40 (KK); ≈ 0,15 (voraz y KK2); ν = 1 | `gent1998` §11 |
| Coste máximo medio (nodos) | ≈ 2^{0,85n} (CKK) frente a ≈ 2^{0,90n} (voraz con retroceso) y 2ⁿ (exhaustivo) | `gent1996` §5; `gent1998` §8 |
| Instancias más difíciles | donde P(partición perfecta) ≈ ½; N_c = B/κ_c (B = 20 → N_c = 21,8) | `korf1998` §5; `mertens2006` Ec. 12 |
| CKK en modo anytime | > 7 órdenes de magnitud de mejora sobre KK en < 1 h (50 enteros de 48 bits) | `korf1998` §6 |
| Mínimos locales con vecindad de 1 intercambio | ⟨M⟩ ≈ 2,764·2ᴺ/N^{3/2}; energía típica ≈ 2/N | `ferreira1998` §3 |
| Segunda transición (NPP restringido) | m_c = √2 − 1 ≈ 0,414 (por encima, la solución es ordenar: O(N ln N)) | `mertens2001` §3.4; `ferreira1998` |
| Umbrales de SA en K-SAT (K = 3) | α_SA: N² → 4,025–4,045; N³ → 4,110(4); límite grande → 4,11(1); α_d = 3,86; α_s = 4,267 | `angelini2026` Tabla I |

---

## 4. Fichas por referencia

### 4.1 Núcleo del NPP: transición de fase

#### `gent1996` — Gent & Walsh (1996), *Phase transitions and annealed theories*

**Línea esencial.** Primer trabajo que refuta la conjetura de Fu y localiza la transición del NPP: una «teoría annealed» define el parámetro de restricción κ = log₂(l)/n, y experimentos con reescalado de tamaño finito muestran la transición en κ ≈ 1 (ajuste 0,96).

**Ideas principales.**
- La teoría annealed (independencia entre posiciones de bit) da ⟨N⟩ = 2ⁿ/l y, con κ = 1 − log₂⟨N⟩/n, κ = log₂(l)/n; la transición se predice en ⟨N⟩ ≈ 1, es decir κ ≈ 1.
- La transición aparece en la versión de decisión y en la de optimización, en el tamaño de la partición óptima y en la calidad de las soluciones heurísticas.
- El reescalado de tamaño finito permite comparar algoritmos y heurísticas de forma cuantitativa.

**Desarrollo.**
- *Planteamiento (§1–3).* Bolsa de n enteros positivos extraídos uniformemente de (0, l]; Δ = diferencia de sumas; perfecta si Δ ≤ 1. Se cita a Fu («no se encuentra transición de fase de ningún tipo»). Se extiende κ a SAT y CSP. Predicción de Korf (comunicación personal): la transición ocurre cuando la mediana de la diferencia óptima es 1, es decir √n·l/2ⁿ = 1, coherente asintóticamente con κ = 1.
- *Transición (§4).* 1000 problemas por punto, n de 6 a 30, log₂(l) de 0 a 2n. La probabilidad de partición perfecta cae en κ ≈ 1 y se agudiza con n. Ajuste: Prob = f(((κ − κ_c)/κ_c)·n^{1/ν}); κ_c = 0,96 ± 0,02 (punto fijo de mínima dispersión), ν = 1 ± 0,3; γ = (κ − 0,96)/0,96·n. Reescalados análogos existen para SAT, CSP y TSP.
- *Coste (§5).* Nodos medios de CKK frente a γ: pico en la transición, fase soluble fácil, fase insoluble uniformemente difícil. Costes medios máximos ≈ 2^{0,85N} (CKK) y ≈ 2^{0,90N} (voraz con retroceso), frente a 2ᴺ; confirma cuantitativamente la afirmación de Korf. Korf afirma que CKK reparte bolsas arbitrariamente grandes con hasta 12 dígitos decimales.
- *Extensiones (§6–8).* Particiones imperfectas (d > 1): ⟨N⟩ = 2ⁿ/(l − d), κ = log₂(l/d)/n, transición idéntica; n = 24, log₂d ∈ {1,…,5,10}; CKK como procedimiento de decisión. Multivía: κ = (m − 1)·log_m(l)/n (3 vías, n 6–24); un pico secundario en n = 18 se debe a una instancia que requirió 94 896 nodos (la mediana fue 17). Tamaño de la partición óptima: ⟨Δ_opt⟩ = ½ para κ ≪ 1 y ≈ máx(½, c·l/2ⁿ) por encima (ajuste de pendiente e intercepto en la Fig. 8).
- *Heurísticas (§9).* Reescalado con κ_c = 0,40 para KK: para κ < 0,40 KK casi siempre da la partición perfecta; entre 0,40 y 1 empeora al crecer n pese a existir particiones perfectas que CKK/voraz con retroceso hallan con poca búsqueda. La razón de rendimiento ⟨Δ_KK⟩/⟨Δ_opt⟩ crece aproximadamente de forma exponencial en n. La voraz reescala en κ_c ≈ 0,15.

**Relevancia.** Receta experimental base (muestras, rangos, reescalado) y primer antecedente de que *cada algoritmo/heurística tiene su propio punto crítico*.

**Advertencias.** κ_c = 0,96 es un ajuste con n ≤ 30; Mertens lo explica por correcciones de tamaño finito. Es la versión corta; la ampliación es `gent1998`.

---

#### `gent1998` — Gent & Walsh (1998), *Analysis of heuristics for number partitioning*

**Línea esencial.** Versión extensa de `gent1996`: usa la restricción κ para *analizar y comparar* heurísticas y algoritmos del NPP, y demuestra analíticamente por qué KK domina a la voraz («KK + GREEDY = KK», «CKK + GREEDY = CKK»).

**Ideas principales.**
- κ = 1 − log₂⟨Sol⟩/N; la transición se predice en κ ≈ 1 (precisión ≈ 4 %); para el NPP κ = log₂(l)/n.
- Reescalar con un κ_c distinto por heurística mide su calidad: 0,40 (KK), ≈ 0,15 (voraz, KK2).
- Tanto KK como la voraz *minimizan κ* en cada decisión, pero KK lo reduce más.

**Desarrollo.**
- *§2–4.* NP-completo en sentido no fuerte (DP pseudopolinómica, O(n·s) en tiempo y espacio, con entrada de tamaño O(n log s)). Heurísticas: voraz; KK (algoritmo A de Karmarkar–Karp: diferenciar los dos mayores); KK2 (algoritmo B: diferenciar por pares y repetir); KK3 (diferenciar los dos más próximos). Teo. 1: KK es óptimo con n ≤ 4 (demostración en el texto); el contraejemplo de Korf {8,7,6,5,4} (KK da 2; existe partición perfecta con 8 y 7 juntos). Algoritmos: DP con vector de bits; búsqueda voraz con retroceso de Korf (1995); CKK (se compromete con la solución KK cuando quedan 4 números; poda: mayor ≥ suma del resto; fin al hallar partición perfecta). Ruml et al. (1994): la *codificación* importa más que el motor de búsqueda (SA, escalada, genético).
- *§5–7.* Definición de κ y teoría annealed; ⟨Sol⟩ = 2ⁿ/l; κc = 0,96 ± 0,02, ν = 1 ± 0,3 (igual que `gent1996`). A modo de comparación: 3-SAT tiene ⟨Sol⟩ ≈ 2^{0,18N} en la transición, con κ prácticamente constante.
- *§8 (coste).* Tres vistas de la transición: (a) n fijo, l variable (pico en la transición, fase insoluble uniformemente difícil porque hay que probar optimalidad); (b) l fijo, n variable (patrón fácil–difícil–fácil, Korf Fig. 5); (c) tamaño de entrada n·log₂l fijo (62², 12², 18², 24²): también fácil–difícil–fácil. Coste máximo medio ≈ 2^{0,85n} (CKK), 2^{0,90n} (voraz).
- *§9–10.* Particiones imperfectas (κ = log₂(l/d)/n). Tamaño óptimo: ⟨Δ_opt⟩ = ½ en la fase soluble; argumento de paseo aleatorio y principio del palomar da ⟨Δ_opt⟩ ∝ l√n/2ⁿ, de donde log₂⟨Δ_opt⟩ ≈ γ (pendiente +1).
- *§11.* Calidad de KK: κ_c = 0,40; (i) κ < 0,15 todas las heurísticas dan la perfecta; (ii) 0,15 < κ < 0,40 la voraz y KK2 (no KK) empeoran con n; (iii) 0,40 < κ < 1 todas empeoran aunque haya particiones perfectas halladas por CKK con poca búsqueda. Fig. 13: en el peor caso KK queda un factor ≈ 2^{0,5n} sobre el óptimo, KK2 y voraz ≈ 2^{0,7n}; orden de calidad KK > KK2 > voraz > «cautelosa».
- *§12–13.* KK minimiza κ al diferenciar los dos mayores; KK3 (el más próximo) rinde mucho peor. Teo. 2: la heurística adaptativa (elige voraz o KK según cuál reduzca más κ) produce la misma diferencia que KK sobre S ∪ {Δ_t}. Teo. 3: su árbol de búsqueda es equivalente al de CKK.
- *§14.* Resultados de Karmarkar et al. (1986): mediana del óptimo Θ(√n/2ⁿ) (Θ(n/2ⁿ) en el caso equilibrado), válidos para densidades acotadas, no para distribuciones con átomos (enteros). Multivía y trabajos relacionados (Hogg, Pemberton–Zhang).

**Relevancia.** Soporte teórico y metodológico de «cada algoritmo, su propio κ_c»; para el capítulo de diseño experimental (reescalado, γ, métricas).

---

#### `mertens1998` — Mertens (1998), *Phase transition in the number partitioning problem* (PRL)

**Línea esencial.** Análisis de mecánica estadística que *demuestra* (a nivel físico) la transición fácil–difícil del NPP, la vincula con la pseudopolinomialidad y da en forma cerrada el valor crítico para N finito, κ_c(N) = 1 − log₂(πN/6)/(2N), y la energía del estado base.

**Ideas principales.**
- E = |Σ aⱼsⱼ| ⇒ H = E² = Σ sᵢaᵢaⱼsⱼ: vidrio de espín de alcance infinito con acoplamientos antiferromagnéticos tipo Mattis, J_ij = −aᵢaⱼ.
- Con valores múltiplos enteros de Δa hay infinitos puntos de silla, y Ferreira–Fontanari los omitieron.
- κ < κ_c: entropía extensiva a T = 0 ⇒ número exponencial de particiones perfectas; κ > κ_c: solución única, difícil, con E₀ = √(2πΣaⱼ²)·2⁻ᴺ.

**Desarrollo.**
- *Planteamiento.* Función de partición Z = 2ᴺ∫dy/π e^{NG(y)}; puntos de silla y_k = arctan(πTk/Δa); Z = 2ᴺ√(2Δa²/(πΣaⱼ²))·coth(Δa/T) (Ec. 9). Entropía S = N(κ_c − κ)ln2 + S̃ (Ec. 13); κ_c(N) (Ec. 14); κ (Ec. 15) con κ = κ̃ + O(1/(NA)) para la distribución de Gent–Walsh.
- *κ > κ_c.* Se introduce una «temperatura cero efectiva» T₀ = √(2πΣaⱼ²)·2⁻ᴺ (Ec. 18) que fija la entropía mínima ln 2; E₀ = T₀ (Ec. 19), consistente con el resultado riguroso de Karmarkar et al. (mediana O(√N 2⁻ᴺ)). Caso continuo U[0,1): E₀ = 1,447·√N·2⁻ᴺ (Ec. 20), «convincente» frente a simulaciones (Fig. 1, 10⁴ muestras por punto); el prefactor de Ferreira–Fontanari (0,2662) ajusta peor.
- *Simulaciones.* Para N y κ fijos, fracción de instancias con ≥ 1 partición perfecta: 1 para κ pequeño y 0 para κ grande, transición abrupta; puntos de transición para 10 ≤ N ≤ 28 coinciden con κ_c(N) (Fig. 2). El 0,96 de Gent–Walsh se debería a N ≤ 30.
- *Complejidad.* Para κ < κ_c un algoritmo halla pronto una de las muchas perfectas; para κ > κ_c el mínimo único exige tiempo exponencial. En la práctica (precisión fija, N variable), con alta precisión y N pequeño se está en la fase difícil; al aumentar N el tiempo crece exponencialmente y luego *decrece* (CKK), con máximo en la frontera: las instancias más difíciles están en el umbral. Con bits fijos y N creciente, κ decrece: «fácil» vale también para el peor caso. Contraste: el TSP sigue siendo NP-duro con distancias en {1, 2}.
- *Interpretación de κ_c.* Se pueden fijar a cero como máximo N·κ_c(N) bits de la discrepancia (cada bit consume la mitad de las particiones disponibles); si κ < κ_c sobran 2^{N(κ_c−κ)} particiones.

**Relevancia.** Referencia primaria de κ_c(N) (valor teórico con el que contrastar los experimentos de la tesis) y de la interpretación fácil/difícil. Es el artículo base citado como «Mertens 1998» en la introducción.

**Advertencias.** Los argumentos son de física (no rigurosos); la rigurosidad llega con `borgs2001`.

---

#### `mertens2001` — Mertens (2001), *A physicist's approach to number partitioning* (TCS)

**Línea esencial.** Artículo-síntesis y base conceptual de la tesis: expone con herramientas elementales de mecánica estadística la fase fácil/difícil, el óptimo y los casi óptimos, y explica por qué las heurísticas no superan sensiblemente a la búsqueda aleatoria en la fase difícil.

**Ideas principales.**
- Transición en κ_c(N) = 1 − log₂(πN/6)/(2N) (no restringido) y κ_c = 1 − log₂(πN/√12)/N (balanceado).
- En la fase difícil el NPP equivale (aproximadamente) a localizar el mínimo de una lista no ordenada de O(2ᴺ) números aleatorios (*random cost problem*).
- Consecuencia: «ninguna heurística es mejor que la búsqueda aleatoria»; la convergencia de CKK es O(1/M^α) con α < 1; el SA es aún peor.

**Desarrollo.**
- *§2 (hechos).* NPP es pseudopolinomial: con enteros ≤ A el espacio efectivo es O(N·A); NP-dureza exige números de tamaño exponencial en N. Karmarkar et al.: mediana del óptimo O(√N 2⁻ᴺ) (balanceado O(N 2⁻ᴺ)); Lueker: igual para la media; anchura relativa r → 1 (el óptimo no es autopromediante). Heurísticas: diferenciación; PDM (diferenciación por pares); KK (O(N log N), esperado O(N^{−a log N}) frente a O(√N 2⁻ᴺ) del óptimo). CKK (Korf): árbol binario de 2^{N−1} hojas; rama izquierda = diferencia, derecha = suma; dos reglas de poda (mayor ≥ suma del resto; hallar perfecta); variante BLDM para el caso balanceado. Fig. 2 (enteros de 25 bits, 100 instancias por punto): tres regímenes: exponencial para N < 30; decrece para N > 30 con mínimo en N ≈ 130; luego crece ∝ N (el primer descenso, de coste N, ya es perfecto). Para b bits aleatorios el tiempo es exponencial en N cuando N ≲ b y polinomial cuando N ≫ b; los problemas con N ∼ b son los más difíciles.
- *§3 (transición).* Formalismo canónico, delta de Dirac, método de Laplace; para enteros de b bits, κ = b/N + O(2⁻ᵇ)/N (Ec. 35); existencia de perfectas ⇔ b < N − ½log₂(πN/6) (Ec. 36). Balanceado: b < N − log₂(πN/√12); para b = 25 resulta N > 29,75, en acuerdo con la Fig. 2. Óptimo medio: no restringido √(2π⟨a²⟩)√N 2⁻ᴺ (Ec. 40); balanceado π√(⟨a²⟩−⟨a⟩²)N 2⁻ᴺ (Ec. 60). Fig. 3–5. NPP *restringido* con diferencia de cardinalidad m: segunda transición en m_c = √2 − 1 ≈ 0,414 (por encima, el problema está sobrerrestringido y la solución es ordenar, O(N ln N)).
- *§4 (costes aleatorios).* Densidad de costes p(E) (Ec. 71, 74); M = 2^{N−1} costes independientes; mínimo escalado ε₁ ~ e^{−ε} (Ec. 78) y k-ésimo ρ_k = ε^{k−1}e^{−ε}/(k−1)! (Ec. 79); r = 1 (Ec. 80); concordancia con simulaciones (Fig. 7–8, 10⁴ y 10⁵ muestras, N = 16–28). Apéndice: la densidad conjunta p(E,E′) factoriza para el caso balanceado y el no restringido (con E, E′ = o(N)), no para el restringido con |m| > 0. §4.3: la búsqueda aleatoria da O(1/M); CKK converge más lento; SA aún peor (Johnson II); las particiones de coste similar no se parecen (solapamiento nulo); la codificación importa más que la técnica (Ruml et al.) pero ninguna supera a CKK; en la búsqueda de discrepancia limitada (Korf) el óptimo tiene discrepancia gaussiana con media ∝ N (≈ 3N/10), de modo que no es mejor que aleatoria.

**Relevancia.** Explica *por qué esperar* el comportamiento observado en la fase difícil y da κ_c(N) (Ec. 32) y cotas finitas con las que comparar. La Fig. 2 es el prototipo del experimento «nodos de CKK frente a N» de la tesis.

---

#### `mertens2006` — Mertens, *The easiest hard problem: Number partitioning*

**Línea esencial.** Revisión breve con una derivación muy simple de la transición (paseo aleatorio) y un análisis de las implicaciones algorítmicas de las fases fácil y difícil, incluyendo el umbral propio de KK.

**Ideas principales.**
- log₂Ω(0) = N(κ_c − κ), κ_c = 1 − log₂N/(2N) − (1/2N)log₂(π/6) (Ec. 10–11), con la misma coincidencia con la teoría rigurosa de Borgs et al.
- Para un número fijo de bits B, la transición se traduce en N_c = B/κ_c, que coincide con la posición de las instancias más difíciles (B = 20 → N_c ≈ 21,8).
- KK genera particiones perfectas solo si κ < κ_kk(N), umbral que depende de N y parece tender a 0 (de N^{−α log N} ≤ 2^{−κN} se obtiene κ_kk ∝ (log N)²/N; deducción propia, pues la fórmula del PDF extraído tiene símbolos perdidos); en la fase difícil los algoritmos completos voraz y de diferenciación son equivalentes a la búsqueda aleatoria.

**Desarrollo.**
- *§I.* Aplicaciones: planificación en multiprocesadores, minimización del tamaño y retardo de VLSI, criptografía de clave pública (cita a Merkle–Hellman), reparto de equipos (Hayes). Es uno de los seis problemas básicos de Garey–Johnson y el único que trata con números; base de pruebas de NP-completitud de bin packing, planificación, programación cuadrática, mochila. Historia: Fu (concluyó, erróneamente, que no hay transición) → Gent y Walsh (numéricamente, κ ≈ 0,96) → Mertens (κ_c = 1 − log₂N/(2N) + O(1/N)) → Borgs, Chayes, Pittel (rigurosamente). Combinación «dureza algorítmica + tratabilidad analítica» = «el problema difícil más fácil» (Hayes).
- *§II.* Voraz: O(N⁻¹) para reales; KK: O(N^{−α log N}) con α = 0,72 (Yakir); reglas de poda de la diferenciación completa (con < 5 números tomar la rama izquierda; mayor ≥ suma del resto ⇒ no ramificar; perfecta ⇒ fin). KK óptimo con N ≤ 4. Fig. 2 (enteros de 20 bits, 10⁴ instancias): el número de nodos crece hasta N ≈ 23 y luego decrece; para N > 80 solo se visitan N nodos (el primer descenso ya es perfecto).
- *§III.* Derivación con paseo aleatorio: Ω(D) = 2ᴺ·2p(D), con p gaussiana de varianza N⟨a²⟩; localiza κ_c; Fig. 3–4: la curvatura de κ_c(N) por correcciones log N / N explica el 0,96. Fig. 5: el coste de la voraz completa cambia de dependencia exactamente en N_c.
- *§IV (fase fácil).* No es homogénea: el número de perfectas crece al disminuir κ. Hipótesis y simulación (N = 100–500): KK da una perfecta si N^{−α log N} ≤ 2^{−κN}; κ_kk(N) calculado donde P(KK perfecta) = ½ (Fig. 6–7); también la voraz acabaría dando perfectas (para B = 20 con N > 839 000).
- *§V (fase difícil).* Modelo de costes aleatorios, ρ₁ y ρ_k (Fig. 8–9); la factorización de p(E,E′) vale para E, E′ menores que O(N); las diferencias de calidad entre voraz y KK se deben a que ambas explotan las correlaciones entre configuraciones de gran discrepancia para evitar las peores particiones, y KK lo hace mejor. Reordenar las hojas por «giros a la derecha» (Korf) no ayuda: la posición del óptimo es aleatoria. «Cuando el NPP es difícil, es muy difícil».
- *§VI.* Problemas abiertos: justificar rigurosamente el modelo de costes aleatorios y encontrar un algoritmo polinomial mejor que la diferenciación (hay un hueco entre O(N^{−α log N}) y O(√N 2⁻ᴺ)). Generalizaciones: q > 2 subconjuntos (planificación en multiprocesadores) y NPP restringido por cardinalidad (diagrama de fases en 2D).

**Relevancia.** Justifica la inclusión de un *umbral propio de KK* (κ_kk) distinto de κ_c, y el diseño de experimentos con B fijo y N variable (N_c = B/κ_c).

**Advertencias.** El PDF es la versión arXiv (oct. 2003) del capítulo publicado en 2006; los datos del libro (editores, páginas) provienen de la cita bibliográfica estándar y no del PDF.

---

#### `borgs2001` — Borgs, Chayes & Pittel (2001), *Phase transition and finite-size scaling for the integer partitioning problem*

**Línea esencial.** Demostración rigurosa de la transición del NPP en κ = m/n = 1, con su ventana de escalado de tamaño finito (ancho Θ(1/n), centro 1 − log₂n/(2n)) y las distribuciones límite del número de particiones perfectas y de la discrepancia mínima.

**Ideas principales.**
- Teo. A: P(∃ perfecta) → 1 si κ < 1 y → 0 si κ > 1 (κ_n → κ ∈ [0, ∞]).
- Teo. B–C: con m = κ_n·n, κ_n = 1 − log₂n/(2n) + λ_n/n, P(∃ perfecta) → 1, 1 − ½r(λ)(r(λ)+1) o 0 según λ_n → −∞, λ, +∞.
- La transición es de primer orden (entropía con derivada discontinua en κ = 1; ventana de ancho 1/n) y, por encima de la ventana, el óptimo es único salvo σ → −σ.

**Desarrollo.**
- *Planteamiento.* n enteros uniformes en {1,…,M}, M = 2^m; d_n = discrepancia mínima; Z_n y Z̃_n = nº de particiones perfectas y óptimas (valores pares porque σ y −σ coinciden); eventos E_n/O_n (suma par/impar); c_M = E(X²/M²) = 1/3 + 1/(2M) + 1/(6M²). Método: representación integral (tipo inversión de Fourier, Freiman) y estimaciones de primer y segundo momento.
- *Resultados.* Teo. C (i) para λ_n → −∞: Z_n/… → constante (ley de grandes números; CLT gaussiano si λ_n + log₂n → −∞ —Teo. 4.1—), entropía S_n = log₂Z̃_n ≈ |λ_n| − ½log₂(πc_M/2) (par) o − ½log₂(πc_M/8) (impar); (ii) en la ventana S_n está acotada, Poisson condicionada a ≥ 1; (iii) λ_n → ∞ ⇒ P(S_n = 1) → 1. Corolario: s(κ) = máx{0, 1 − κ}. Teo. D: (i) d_n → 0 (par) o 1 (impar); (ii) en la ventana d_n es geométrica modificada (P(d_n ≥ ℓ) → r^{ℓ−1}(1+r)/2); (iii) por encima, d_n/2^{λ_n} es exponencial y (d_{n,1},…,d_{n,ℓ})·2^{−(λ_n+1)} → (W₁, W₁+W₂, …) con W_i i.i.d. exponenciales de parámetro (6/π)^{1/2}. Teo. E: lo mismo para reales uniformes en [0,1]: (2^{n−1}/√n)(d̃_{n,1},…) → mismo límite. Esto justifica rigurosamente el modelo de energía aleatoria de Mertens (REM) para los k menores valores de la discrepancia.
- *Contexto citado.* Karmarkar–Karp: algoritmo lineal con discrepancia n^{−c log n}; Yakir probó la conjetura de KK (n^{−Θ(log n)}); Karmarkar et al. (1986): óptimo O(√n 2⁻ⁿ); Lueker: cotas exponenciales; Fu; Gent–Walsh (κ = m/n, ≈ 0,96); Ferreira–Fontanari; Mertens. Los resultados continuos corresponden a κ → ∞.
- *Discusión.* Los autores subrayan que es, hasta donde saben, el primer análisis riguroso de escalado de tamaño finito en un problema NP-completo; la ventana es mucho más estrecha que en grafos aleatorios o 2-SAT (n^{−1/3}) y su centro está desplazado más que su propio ancho.

**Relevancia.** Referencia rigurosa para κ_c = 1, para la ventana de escalado y para la distribución del óptimo; sustento de las colas y escalas con las que se pueden ajustar las curvas empíricas.

**Advertencias.** El PDF es el informe técnico MSR-TR-2000-68 (agosto de 2001). Los datos de revista (RSA 19(3–4):247–288) no están en el PDF.

---

#### `ferreira1998` — Ferreira & Fontanari (1998), *Probabilistic analysis of the number partitioning problem*

**Línea esencial.** Mapea el NPP (reales uniformes en [0,1]) al estado base de un Ising antiferromagnético aleatorio de alcance infinito y usa la aproximación annealed para cotas del óptimo medio y para contar mínimos locales; explica por qué el SA con movimientos de un espín fracasa.

**Ideas principales.**
- E(s) = |Σ aⱼsⱼ|, H = ½ΣΣ aᵢaⱼsᵢsⱼ (Ec. 4). Cota annealed por la desigualdad de Jensen: F^a ≤ F ≤ Ē.
- Caso par (m = 0): Ē₀^a = (πN/(4e√3))·2⁻ᴺ ≈ 0,167·N·2⁻ᴺ, pero el ajuste numérico es 0,80·N·2⁻ᴺ (≈ 5× mayor); sin restricción: Ē_u^a ≈ 0,266·√N·2⁻ᴺ y ajuste 1,12·√N·2⁻ᴺ (N ≤ 24, enumeración exhaustiva).
- El óptimo no es autopromediante (σ/Ē → 1).

**Desarrollo.**
- *Restringido por m.* Para m ≥ √2 − 1 ≈ 0,414 el óptimo es extensivo: Ē_m = N[(1+m)²/4 − ½] (se calcula con autopromediado, Apéndice). La cota annealed deja de ser útil en 0,414 < m < 0,560. El estado par (m = 0) no es el de menor energía; hay una transición abrupta hacia m ≈ 0,25 (N = 24).
- *Mínimos locales (vecindad de 1 intercambio, §3).* ⟨M⟩ ≈ 2,764·2ᴺ/N^{3/2} (numérico 2,81 ± 0,02, N de 100 a 3000); energía típica E_t ≈ 2/N (1,76/N). Frente al modelo SK (e^{0,199N} estados metaestables, estado base ≈ −0,833N), el NPP tiene muchos más mínimos locales y mucho más profundos, lo que «puede explicar el fallo de la búsqueda local».
- *Contexto.* El interés del problema radica en el fallo del SA frente a heurísticas deterministas (KK, esperado 1/N^{α log N}), pues los movimientos de un espín cambian la energía ≈ 1/N mientras el óptimo es O(√N 2⁻ᴺ). Ruml et al. mostraron que otras *representaciones* permiten al SA superar a KK. Compara con Fu (que asumió E₀ extensivo y se perdió la fase de baja temperatura) y con Karmarkar et al. (cotas de primer y segundo momento).

**Relevancia.** Argumento teórico del fracaso del SA «ingenuo» en el NPP; justifica analizar *cómo* se define la vecindad del SA en la tesis.

**Advertencias.** Mertens (1998) señala que este trabajo omitió infinitos puntos de silla y que su prefactor ajusta peor que el exacto.

---

#### `bauke2004` — Bauke, Franz & Mertens (2004), *Number partitioning as random energy model*

**Línea esencial.** Los niveles de energía vecinos del NPP, y las configuraciones energéticamente adyacentes, no están correlacionados en casi todo el eje de energía (modelo de energía aleatoria *local*).

**Ideas principales.**
- Densidad de estados g(E) ≃ √(6/π) e^{−3E²/2} en variables escaladas (E = |Σ aᵢsᵢ|/√N, aᵢ ∈ (0,1]).
- El teorema de Borgs–Chayes–Pittel prueba la descorrelación para los niveles más bajos; los autores conjeturan que vale en todo el eje salvo energías altas.
- Un giro desde un mínimo local hace «olvidar» el origen, lo que encajaría con un modelo de trampas bajo Metropolis (atribuido a otro trabajo); no hay relación geometría–energía aprovechable por un algoritmo.

**Relevancia.** Base de la densidad plana a baja energía, de ⟨E⟩ ≈ T y de la hipótesis H4.

**Advertencias.** Leída la versión de arXiv (preprint); el modelo de trampas se atribuye a un trabajo no leído; el rango de energías de validez de la descorrelación debe contrastarse con el texto antes de citarlo.

#### `junier2004` — Junier & Kurchan (2004), *Microscopic realizations of the trap model*

**Línea esencial.** Las optimizaciones de Monte Carlo sobre el Number Partitioning Problem y aproximaciones diofánticas son realizaciones microscópicas de la dinámica del «modelo de trampas» (Trap Model); la dinámica de un solo giro con aceptación Metropolis conduce naturalmente a un comportamiento de trampa activado.

**Ideas principales.**
- El NPP bajo dinámica de Metropolis (single spin-flip) es una realización microscópica del Trap Model de Bouchaud.
- La dinámica de un solo giro lleva a un comportamiento de trampa activada, con divergencia del tiempo medio de atrapamiento y envejecimiento (relación fluctuación-disipación válida incluso en el régimen de envejecimiento).
- Publicado en J. Phys. A: Math. Gen. 37(13), 3945–3965 (2004), DOI `10.1088/0305-4470/37/13/003` (arXiv cond-mat/0311158).

**Desarrollo.**
- *Planteamiento.* n spins con energía de coste; dinámica de un solo giro con tasas de transición tipo Metropolis que verifican balance detallado; el sistema tiende a quedar atrapado en estados de baja energía con tiempos de escape largos.
- *Análisis dinámico.* Por debajo de Tc un sistema de N = 30 spins no puede equilibrarse en tiempo razonable; la distribución de tiempos de atrapamiento es tipo Lévy (cola pesada); existe un «nivel de horizonte» por debajo del cual el sistema debe reemergir para seguir evolucionando.
- *Contexto citado.* Bauke et al. 2004 lo citan como ref. [26] para el comportamiento de modelo de trampas del NPP bajo Metropolis.

**Relevancia.** Sustenta la atribución del modelo de trampas bajo Metropolis para el NPP, invocada en `bauke2004` y usada en el capítulo de antecedentes de la tesis.

**Advertencias.** Leído el arXiv cond-mat/0311158v1 (texto completo); la versión de revista confirmada (J. Phys. A 37, 3945–3965, 2004) vía DOI y metadatos INIS. No es el origen de la frase «un solo giro hace olvidar el origen» —esa observación es de Bauke et al. 2004 (Fig. 3)—; Junier y Kurchan proveen el marco del modelo de trampas, no la frase concreta del giro.

---

### 4.2 Algoritmos

#### `korf1998` — Korf (1998), *A complete anytime algorithm for number partitioning*

**Línea esencial.** Extiende la heurística KK a un algoritmo completo, CKK, que primero devuelve la solución KK y luego mejora hasta encontrar y probar el óptimo; supera a todo lo conocido en instancias grandes y resuelve en la práctica instancias de tamaño arbitrario con hasta 12 dígitos decimales.

**Ideas principales.**
- CKK: árbol binario; izquierda = sustituir los dos mayores por su diferencia, derecha = por su suma; primera hoja = solución KK. Poda: mayor ≥ suma del resto; fin al hallar partición perfecta; con 4 números restantes KK ya es óptimo.
- Las instancias grandes son más fáciles por la abundancia de perfectas; las más difíciles están donde P(perfecta) ≈ ½.
- Nuevo espacio de búsqueda: construir subsoluciones y combinarlas de todas las formas posibles (no una solución elemento a elemento ni modificar una completa).

**Desarrollo.**
- *§2 (antecedentes).* Fuerza bruta O(2ⁿ) (n ≲ 40); Horowitz–Sahni O(n2^{n/2}) en tiempo (O(2^{n/2}) con listas ordenadas) y espacio O(2^{n/2}) (n ≈ 50); Schroeppel–Shamir tiempo O(2^{n/2}), espacio O(2^{n/4}) (n ≈ 100); DP con vector de bits (≈ 8 dígitos); voraz O(n log n) con diferencia O(1/n) para reales en [0,1]; KK O(n log n), diferencia O(1/n^{α log n}) (Yakir confirmó la conjetura de Karmarkar–Karp); algoritmo voraz completo (CGA) con poda y búsqueda de discrepancia limitada (LDS).
- *§3–4 (CKK y resultados).* Enteros uniformes en [0, 10¹⁰], 100 instancias por punto, nodos generados (≈ 150 millones/min en una SUN UltraSPARC 1). Sin perfecta (n < 30) la razón CGA/CKK crece linealmente con n (CKK asintóticamente mejor); 40 enteros de 48 bits: CGA 56 min, CKK 22 min (×2,5). Con perfecta (n ≥ 40) la caída de CKK es drástica; en n = 300 los nodos ≈ n. Explicación: con m fijo hay 2ⁿ subconjuntos y < n·m sumas, luego abundan las perfectas.
- *§5 (dónde están las difíciles).* Transición de complejidad: n = 35–36 para 10 dígitos (38 % y 63 % con perfecta; máximo de la mediana en n = 36, de la media en 38); 9 dígitos n = 32 (54 %); 8 dígitos n = 29 (64 %). Predicción: se resuelve √n·m/2ⁿ = 1 (constante c ≈ 1) para el tamaño más difícil.
- *§6 (aproximadas).* Con anytime, 50 enteros de 48 bits: > 7 órdenes de magnitud de mejora sobre KK en < 1 h; 4 órdenes en < 1 s.
- *§7 (multivía).* CKK generaliza combinando subparticiones de todas las formas (ramificación 2, 3 o 6 en 3 vías); enteros hasta 100 000; CKK ≈ 33 % más lento por nodo pero asintóticamente mejor.
- *§8 (estocásticos).* Johnson et al.: SA no competitivo ni con KK; Ruml et al. ganan 3,5 órdenes de magnitud frente a los 7 de CKK; Jones–Beltramo (genético) fallan en la única instancia probada.

**Relevancia.** Fuente primaria de CKK y de la métrica de nodos generados; criterio práctico para ubicar las instancias más difíciles.

**Advertencias.** No se revisaron las secciones finales (§9–10, conclusiones).

---

#### `johnson1991` — Johnson, Aragon, McGeoch & Schevon (1991), *Simulated annealing… Part II*

**Línea esencial.** Evaluación experimental sistemática del SA sobre coloración de grafos y partición de números; para el NPP concluye que el SA no es competitivo frente al algoritmo de diferenciación y que, a igual tiempo, ni supera a múltiples ejecuciones de optimización local desde inicios aleatorios.

**Ideas principales.**
- La «vecindad natural» del NPP (mover 1 o 2 elementos) es «montañosa»: el menor movimiento posible es ≈ 1/nᵏ mientras el óptimo es O(√n/2ⁿ), de modo que cualquier solución razonable es un óptimo local enterrado en un valle profundo.
- El SA debe además competir con la diferenciación de KK, que es O(n log n) y valor esperado ≈ 1/n^{log n}.
- Reformular el objetivo como log(diferencia) no ayudó (experimentos limitados).

**Desarrollo.**
- *§1 (algoritmo genérico).* Fig. 1: temperatura inicial para una razón de cambios/intentos ≈ INITPROB; bucle con SIZEFACTOR·N intentos por temperatura y CUTOFF·N cambios; T ← TEMPFACTOR·T; contador de congelación FREEZE_LIM; parámetros INITPROB, SIZEFACTOR, CUTOFF, TEMPFACTOR, FREEZE_LIM, MINPERCENT (ver Parte I).
- *§3 (NPP).* Reales en [0,1], 36 decimales (aritmética multiprecisión). Soluciones: cualquier partición (sin restricción de cardinalidad); vecindades SW_k (intercambio de ≤ k elementos); SW₁ tamaño n, SW₂ (n²+n)/2; SW_k con k > 2 inviable. Implementación: partición inicial por monedas; vecinos en orden de una permutación aleatoria; INITPROB = 0,5, TEMPFACTOR = 0,9, CUTOFF = SIZEFACTOR; temperatura inicial adaptativa (movimiento cuesta arriba medio de 10 soluciones iniciales; aceptación 0,5). Terminación modificada: razón de aceptación < 1 % y valor sin cambio durante las 10 últimas temperaturas (el criterio de «campeón» falla porque el último campeón puede ser azaroso).
- *Resultados.* Instancia de 200 elementos y SW₁: 10 pruebas por SIZEFACTOR = 2¹…2¹¹; los valores *finales* quedan cerca del menor movimiento esperado (promedio de log₁₀(diferencia) = −2,27 frente a −2,30 de log₁₀(1/200) y −1,80 de la optimización local), sin mejorar con el tiempo; los *mejores* sí mejoran y se acercan a KK, pero requieren > 10 000 veces el tiempo de KK (1,1 s), lo que equivale a > 100 000 ejecuciones de optimización local (Fig. 10–11), que hacen igual o mejor. Con SW₂ (SIZEFACTOR 0,25–8 frente a 150–4800 ejecuciones de OL de 6,5 s): algunos puntos bajan de KK, mayormente de OL; log₁₀ medio final −4,76 (SA) frente a −4,60 (OL) y −4,53 de log₁₀(1/200²). Instancia de 500 elementos (SW₁, SIZEFACTOR 1–512): finales −3,57 (SA), −3,04 (OL), −2,7 (1/500); OL supera claramente a SA; el cociente mejor-SA/KK pasa de ≈ 40 (n = 200) a ≈ 10 000 (n = 500), y para OL de ≈ 40 a ≈ 150. SW₂ no mejora en 30 h (una OL de SW₂ tarda 40 s frente a 0,25 s de SW₁). KK llega a log₁₀ < −13 con n = 1000 (6,5 s), −16 con n = 2000 (13,6 s) y −24 con n = 10 000 (75,8 s).
- *§4 (conclusión).* Resultado «decididamente negativo» para el NPP; el SA no es una panacea (coherente con la Parte I); Parte III tratará el TSP. Lecciones de procedimiento: la prueba de terminación debería depender solo de la aceptación de movimientos cuesta arriba; las temperaturas iniciales a menudo se fijaron *ad hoc*; la relación tiempo–calidad puede extenderse más allá de los límites habituales.
- *Coloración de grafos (resto del artículo).* Tres variantes de SA (penalización, cadenas de Kempe, K fijo) frente a RLF, DSATUR y XRLF; SA domina con mucho tiempo en grafos aleatorios grandes, no en geométricos; tablas I–VIII. Solo de interés metodológico.

**Relevancia.** Antecedente directo del tercer algoritmo de la tesis (SA) sobre el NPP, con parámetros y protocolo reutilizables.

---

#### `kirkpatrick1983` — Kirkpatrick, Gelatt & Vecchi (1983), *Optimization by simulated annealing*

**Línea esencial.** Establece la analogía entre mecánica estadística y optimización combinatoria: el algoritmo de Metropolis, con una «temperatura» efectiva y un programa de enfriamiento, permite escapar de óptimos locales; se aplica a partición, colocación y cableado de circuitos y al TSP.

**Ideas principales.**
- Cuatro ingredientes: descripción concisa de la configuración, generador de movimientos aleatorios, función objetivo, programa de enfriamiento (temperaturas y tiempo en cada una).
- Metropolis: movimiento aceptado si ΔE ≤ 0; si ΔE > 0, con probabilidad exp(−ΔE/k_BT). La temperatura es un parámetro de control con unidades del coste.
- La congelación (máximo del calor específico) y el enfriamiento lento determinan la calidad; el esfuerzo escala como N o una pequeña potencia de N.

**Desarrollo.**
- *Marco.* El análisis de peor caso pierde relevancia al crecer el problema; domina el rendimiento medio (dominio de la mecánica estadística). Mejora iterativa = enfriamiento instantáneo (T = 0), que deja el sistema metaestable. Conexión con vidrios de espín y «frustración» (restricciones en conflicto).
- *Aplicaciones.* Partición de circuitos en dos chips (T₀ = 10, enfriamiento geométrico con razón 0,9; 10 aceptaciones por circuito por temperatura o 100 × circuitos intentos; fin tras tres temperaturas sin aceptaciones; enfriamiento rápido ≈ 700 pines frente a 353/321 pines con SA). Colocación de 98 chips en 100 posiciones (250 000 intercambios, ≈ −10 % de longitud de cable; dos máximos del calor específico). TSP: hasta 6000 ciudades con razón de enfriamiento ≤ 0,95; voraz con peor caso ∝ ln N.
- *Conclusiones.* Esquemas de enfriamiento cuyo esfuerzo escala con N o con una pequeña potencia de N dan buenos resultados; la temperatura separa clases de reorganizaciones (grandes cambios a alta T, pequeños a baja T): una forma adaptativa de «divide y vencerás».

**Relevancia.** Fuente del SA y de la terminología (Metropolis, programa de enfriamiento); su afirmación sobre la escala del esfuerzo conecta con `angelini2026`.

**Advertencias.** Lectura parcial (extracción con columnas mezcladas).

---

#### `hajek1988` — Hajek (1988), *Cooling schedules for optimal annealing*

**Línea esencial.** Da una condición necesaria y suficiente sobre el calendario de temperaturas para que el recocido simulado converja en probabilidad al conjunto de mínimos globales de una función definida en un espacio finito.

**Ideas principales.**
- Marco: función V en un conjunto finito, vecindades N(x), matriz de propuestas R, aceptación tipo Metropolis exp(−[V(y)−V(x)]⁺/T_k) con T_k estrictamente positiva, no creciente y con límite cero. Hipótesis: irreducibilidad y *reversibilidad débil* (WR): «y es alcanzable a altura E desde x si y solo si x lo es desde y».
- Profundidad de un mínimo local: menor E > 0 tal que, desde el mínimo x, se alcanza un estado de menor valor pasando por estados de valor ≤ V(x) + E. Se denota d* la mayor profundidad entre los mínimos locales que no son globales.
- Teorema 1: P[X_k ∈ conjunto de mínimos globales] → 1 si y solo si Σ_k exp(−d*/T_k) = ∞ (el Teorema 2 da la versión en tiempo continuo con la integral). En particular, para T_k = c / log(k+1) la condición es c ≥ d*.
- Observación 1: Geman & Geman (1984) exigían una constante c «sustancialmente mayor» que d*; Hwang y otros obtuvieron condiciones análogas para difusiones.

**Relevancia.** Respalda el calendario logarítmico T_0 / (1 + β ln(1+k)) del recocido de la tesis, cuya forma asintótica es (T_0/β)/ln k: la condición pasa a ser T_0/β ≥ d*, con d* dependiente de la instancia. Es un resultado asintótico, no un resultado sobre presupuestos finitos.

**Advertencias.** La copia consultada no es la del editor y su OCR corrompe varias fórmulas (p. ej., las ecuaciones (1.5)–(1.7) y el enunciado exacto del Teorema 1 b); la condición Σ exp(−d*/T_k) = ∞ se reconstruyó del enunciado del Teorema 2 (c), del resumen y de la Observación 1 (c ≥ d*), y coincide con la descripción de Bertsimas & Tsitsiklis (*Probability and Algorithms*, 1992, cap. 2). Convendría contrastar la fórmula con la versión del editor antes de transcribirla literalmente.

---

#### `angelini2026` — Angelini et al. (2026), *Algorithmic thresholds in combinatorial optimization depend on the time scaling*

**Línea esencial.** Los umbrales algorítmicos del SA en K-SAT aleatorio no son únicos: dependen del escalado del tiempo con el tamaño (lineal, cuadrático, cúbico…). Con tiempos superlineales aparecen cruces limpios y se puede estimar el umbral; el óptimo es el régimen cúbico y los umbrales no mejoran más allá.

**Ideas principales.**
- Con t ∼ Nᶻ (z ≥ 2) las curvas de P_SAT y de la energía final U_f cruzan en un mismo α_SA; con tiempo lineal (número fijo de MCS) no hay cruce y la estimación exige extrapolaciones ruidosas.
- Resultados (K = 3): α_SA(N²) ≈ 4,025–4,045 (A ∈ [0,25, 8]), α_SA(N³) = 4,110(4), α_SA^∞ = 4,11(1); para K = 4: 9,15–9,4 (N²), 9,665(15) (N³), 9,650(15) (N⁴), 9,60(2) (∞); K = 5: 19,44(3). Umbrales termodinámicos K = 3: α_d = 3,86, α_c = 3,86, α_s = 4,267. Exponentes críticos: z(3) = 3,4(3), z(4) = 3,7(2), z(5) = 3,9(1).
- Interpretación: la fase «fácil» se subdivide en regiones accesibles solo con tiempo de orden superior; el umbral último separa lo polinomial de lo superpolinomial; conjetura de barreras entrópicas.

**Desarrollo.**
- *Método 1 (tamaño finito).* SA con calendario lineal T₀ → 0, ΔT = T₀/n, un MCS por temperatura (n MCS en total); T₀ = 0,2 (SAT) o 1,0 (coloración); 10⁴ ejecuciones por punto; tamaños N = 1024–32 768 (K = 3, cuadrático) y 8192–262 144 (K = 4, cúbico). Cuando hay correcciones, α_cross(N, 2N) = α_SA − c·N^{−ω}, con ω elegida por χ²; se exige t(N_min) ≥ 1024 MCS (Apéndice B).
- *Método 2 (límite de tamaño grande).* N = 10⁵; u_f(n) decae como ley de potencias en el α crítico: u_f ∼ n^{−b}, y entonces t ∼ N^{1+1/b} (b(3) = 0,42, b(4) = 0,37, b(5) = 0,35); por encima de α_SA^∞ el exponente efectivo b → 0 y el tiempo es superpolinomial.
- *Contexto teórico.* Transiciones dinámica (α_d), de condensación (α_c) y de congelación; propiedad de salto de solapamiento (OGP) y algoritmos «estables» (incluidos los MC con número fijo de pasos); contraejemplos a la OGP; Monte Carlo de tiempo creciente no están probados estables.
- *Apéndices.* A: MC a temperatura cero (ZTMC) en tiempo casi lineal, τ_s ∼ (ln N)^δ (α_G − α)^{−ε}, α_G ≈ 4,04 (K = 3) y 8,83 (K = 4). B: robustez de la extrapolación. C: *Focused Metropolis Search* (η = 0,37 para K = 3 y 0,293 para K = 4): umbrales lineales 4,205(5) y 9,615(5); con t = 16N² ≈ 4,22 y ≈ 9,7. Se verifica también en q-coloración (q = 5).
- *Discusión.* El método es general (planted clique, redes neuronales, inferencia); los datos y códigos están en GitHub (`d4v1d-cub/tScalingAlgThresholds`).

**Relevancia.** Plantilla metodológica para evaluar el SA sobre el NPP *a distintos presupuestos de tiempo* (P(perfecta) frente a κ con t = A·Nᶻ y busca de cruces).

**Advertencias.** Resultados para K-SAT y q-coloración, no para el NPP; extrapolar con cautela.

---

#### `hoos1998` — Hoos & Stützle (1998), *Evaluating Las Vegas Algorithms — Pitfalls and Remedies*

**Línea esencial.** Propone evaluar los algoritmos de Las Vegas mediante distribuciones de tiempo de ejecución.

**Relevancia.** Definición de P_sat(t) y criterio con tope de tiempo.

**Advertencias.** Contrastar paginación y la formulación exacta de las categorías «completo / aproximadamente completo / esencialmente incompleto» con el PDF.

---

#### `roberts1997` — Roberts, Gelman & Gilks (1997), *Weak convergence and optimal scaling of random walk Metropolis algorithms*

**Línea esencial.** Aceptación óptima 0,234 en caminatas aleatorias de dimensión alta.

**Relevancia.** Precedente del ajuste del algoritmo por la tasa de aceptación.

**Advertencias.** No se aplica a movimientos discretos; solo precedente.

---

### 4.3 Aplicaciones

#### `merkle1978` — Merkle & Hellman (1978), *Hiding information and signatures in trapdoor knapsacks*

**Línea esencial.** Construye criptosistemas de clave pública y firmas basados en mochilas con puerta trampa: un problema de suma de subconjuntos difícil para el espía pero fácil para quien conoce la información secreta.

**Ideas principales.**
- Mochila: dados a₁,…,a_n y S, hallar x binario con S = a·x (suma de subconjuntos, NP-completo); mejor algoritmo publicado: tiempo y memoria O(2^{n/2}) (Horowitz–Sahni); Schroeppel: tiempo O(2^{n/2}), espacio O(2^{n/4}).
- Puerta trampa: partir de una mochila supercreciente (aᵢ > Σ_{j<i}aⱼ) y transformarla con aᵢ = w·a′ᵢ mod m (m > Σa′ᵢ, gcd(w, m) = 1); variante multiplicativa (logaritmos en GF(m)); transformaciones iteradas.
- Firmas: se buscan imágenes inversas de y_k = F_k(m); requiere densidad de soluciones suficiente.

**Desarrollo.** Ejemplo n = 5 (m = 8443, w = 2550); recomendaciones para n = 100 (a′ᵢ en rangos crecientes, m ≈ 2²⁰¹–2²⁰²) y expansión de datos (≈ 2,09:1); versión multiplicativa (m ≈ 10 000 bits con 100 primos de 100 bits; o primeros n primos, m ≈ 730 bits); iteración (20 etapas añaden ≤ 140 bits); compresión de archivo público con función hash unidireccional de 100 bits; reducción de n con xᵢ ∈ {0,…,31}; para n = 1 o n = 2 el sistema es débil. Se afirma que elegir los aᵢ independientemente y uniformes entre 1 y 2ⁿ da, con probabilidad que tiende a 1, un problema difícil. Los autores advierten que *no han probado la seguridad* de los sistemas.

**Relevancia.** Respalda la mención de aplicaciones criptográficas del NPP/subset-sum. Observación (inferencia nuestra, no del artículo): elegir n números de n bits equivale a κ = 1, la zona crítica del NPP.

**Advertencias.** Trata la mochila (suma de subconjuntos), no el NPP; el vínculo es la reducción entre ambos (Korf §1 muestra la reducción de suma de subconjuntos a partición).

---

## 5. Referencias NO disponibles (lo que se sabe por otros artículos)

- **`garey1979` — Garey & Johnson (1979).** PARTITION está entre los «seis problemas básicos NP-completos» y es el único que trata con números (Gent–Walsh 1996/98; Mertens 1998/2006). Es NP-completo solo en sentido débil: la DP resuelve la optimización (y la decisión) en tiempo y espacio O(n·s) con entrada O(n log s) (Gent–Walsh 1998 §2). Se cita para NP-completitud y pseudopolinomialidad.
- **`johnson1989` — Johnson et al. (1989), Parte I.** SA aplicado a la partición de grafos; presenta el algoritmo genérico y la discusión de parámetros (INITPROB, SIZEFACTOR, CUTOFF, TEMPFACTOR, FREEZE_LIM, MINPERCENT) y el método de «ejecución de prueba» para la temperatura inicial; resultado mixto frente a Kernighan–Lin (Johnson II §1).
- **`newman1999` — Newman & Barkema.** Texto de referencia de métodos Monte Carlo en física estadística; su contenido concreto no se ha revisado.
- **`karmarkar1982` — Karmarkar & Karp (1982), informe UCB/CSD 82/113.** Introduce el método de diferenciación: algoritmo A (diferenciar los dos mayores, «KK»), algoritmo B (por pares, «KK2»); una variante da discrepancia O(1/n^{c log n}) con probabilidad → 1 (para una clase amplia de distribuciones en [0,1]); la voraz no puede esperar menos de O(1/n) (Gent–Walsh 1998 §3; Korf; Mertens). Yakir demostró la conjetura de que KK alcanza n^{−Θ(log n)} (Borgs et al.; Korf).


### Referencias secundarias citadas en los artículos (no leídas; no incluidas en la bibliografía)

| Obra | Dato citado (según qué artículo) | Para qué se menciona |
|---|---|---|
| Fu (1989), *The use and abuse of statistical mechanics in computational complexity*, en Stein (ed.), *Lectures in the Sciences of Complexity*, vol. 1, pp. 815–826, Addison-Wesley | Mertens 2001/2006, Gent–Walsh | Concluyó, erróneamente, que el NPP no tiene transición de fase |
| Cheeseman, Kanefsky & Taylor (1991), IJCAI-91, pp. 331–337 | Mertens 1998, Gent–Walsh 1998 (el TR de 1996 indica pp. 163–169) | Las instancias difíciles aparecen en la transición de fase |
| Karmarkar, Karp, Lueker & Odlyzko (1986), J. Appl. Prob. 23, 626–645 | Todos | Mediana del óptimo Θ(√n/2ⁿ) (balanceado Θ(n/2ⁿ)) para reales en [0,1] |
| Lueker (1998), Random Struct. Algorithms 12, 51–62 | Mertens 2001, Borgs | Misma escala para la media del óptimo |
| Korf (1995), IJCAI-14, pp. 266–272 | Mertens 1998, Gent–Walsh | Primer algoritmo voraz completo y CKK (versión previa) |
| Ruml, Ngo, Marks & Shieber (1996), JOTA 89(2), 251–291 | Mertens 2001, Korf, Gent–Walsh | Codificaciones que permiten a algoritmos estocásticos mejorar sobre KK |
| Kirkpatrick & Selman (1994), Science 264, 1297–1301 | Gent–Walsh, F–F | Transición de fase y reescalado en SAT |
| Monasson et al. (1999), Nature 400, 133–137 | Mertens 2001/2006 | Complejidad a partir de transiciones de fase |
| Mertens (1999), *A complete anytime algorithm for balanced number partitioning*, arXiv cs/9903011 | Mertens 2001 | Variante BLDM para particiones balanceadas |
| Mertens (2000), *Random costs in combinatorial optimization*, PRL 84(7), 1347–1350 | Mertens 2001, Borgs | Aproximación de costes aleatorios |
| Horowitz & Sahni (1974); Schroeppel & Shamir (1981) | Korf; Merkle–Hellman | Algoritmos exactos con O(2^{n/2}) en tiempo |
| Harvey & Ginsberg (1995), *Limited discrepancy search* | Korf; Mertens 2001 | Orden de búsqueda por número de «giros a la derecha» |

---

## 6. Discrepancias detectadas entre fuentes

1. **Cheeseman et al. (1991):** pp. 331–337 (Mertens, Gent–Walsh 1998) frente a 163–169 (informe técnico de Gent–Walsh 1996).
2. **Informe de Karmarkar–Karp:** «UCB/CSD 82/113» (Johnson II, año 1982) frente a «81/113» (Mertens 2001; Ferreira–Fontanari).
3. **Johnson II:** número 3 (PDF: «Vol. 39, No. 3, May–June 1991») frente a «39(2)» (lista de Mertens 2001).
4. **Garey–Johnson:** año 1979 (San Francisco) frente a «1997, New York» en las listas de Mertens (errata).
5. **Prefactores del óptimo continuo sin restricción:** 0,266 (cota annealed de F–F), 1,12 (ajuste de F–F con N ≤ 24), 1,447 (exacto, Mertens). Distinguir cota, ajuste y valor exacto.
6. **κ_c:** 0,96 (Gent–Walsh) frente a 1 (asintótico) frente a κ_c(N) (finito). Contrastar siempre con κ_c(N), no con 1.
7. **Dureza de la fase insoluble:** Gent–Walsh dicen que, con n fijo y l variable, el coste «permanece uniformemente alto»; Mertens señala el máximo en la frontera cuando se fijan los bits y se varía N. Son vistas distintas del mismo fenómeno (§8 de Gent–Walsh recoge ambas).

---

## 7. Notas para el diseño experimental (extraídas de los artículos)

- **Muestras y rangos usados antes.** Gent–Walsh: 1000 instancias por (n, l), n = 6–30, log₂l = 0–2n. Mertens: enumeración exhaustiva para N ≤ 28, 10⁴ muestras; CKK/BLDM con 100 instancias por punto (enteros de 25 bits); κ_kk medido donde P(KK perfecta) = ½, N = 100–500. Korf: 100 instancias por punto, contar nodos generados (≈ tiempo). Johnson II: 10 ejecuciones por valor de SIZEFACTOR, n = 100/200/500, comparación a igual tiempo con múltiples ejecuciones de optimización local.
- **Métricas disponibles.** P(partición perfecta existe) y P(algoritmo la encuentra); log₁₀ de la discrepancia media; razón ⟨Δ_alg⟩/⟨Δ_opt⟩ (aproximación de campo medio, Gent–Walsh); nodos generados por CKK; mejora anytime = razón KK/mejor encontrada en función de los nodos (Korf Fig. 6).
- **Reescalado.** γ = (κ − κ_c)/κ_c·n^{1/ν} (ν = 1) con κ_c propio de cada método (0,96 existencia; 0,40 KK; 0,15 voraz) o la ventana de Borgs et al. (λ = N(κ − 1) + ½log₂N).
- **Valor teórico de comparación.** κ_c(N) = 1 − log₂(πN/6)/(2N) (no restringido). Para b fijo: N_c = b/κ_c (Mertens 2006).
- **SA.** Parámetros de Johnson II (INITPROB = 0,5, TEMPFACTOR = 0,9, SIZEFACTOR variable, terminación por aceptación < 1 % y valor estable en 10 temperaturas) o calendario lineal de Angelini (T₀ → 0, ΔT = T₀/n, un MCS por temperatura, t = A·Nᶻ, z = 1, 2, 3) con detección de cruces entre tamaños.
- **Temperatura inicial usada en la tesis.** T₀ = Σaᵢ/(4N) (media/4) es una elección empírica del autor; no coincide con la de Johnson II (probabilidad inicial de aceptación 0,5) ni con la de Angelini (T₀ = 0,2 en SAT). No se ha localizado su fuente.
- **Preguntas abiertas que se desprenden de los artículos (inferencia):** (a) ¿coincide la transición observada de CKK con κ_c(N), o con la de «máximo de nodos» (N_c = b/κ_c)? (b) ¿cómo depende el umbral de KK, κ_kk(N), de N? (c) ¿el SA con z = 1, 2, 3 muestra umbrales distintos como en K-SAT, o su fracaso (Johnson) lo impide?

---

## 8. Pendientes

- Verificar con el artículo original los datos de revista de Borgs et al. (RSA 19(3–4):247–288), Mertens 2001 (TCS 265(1–2):79–108) y Mertens 2006 (OUP, pp. 125–139): los PDF recibidos son informes técnicos o versiones arXiv.
- Obtener, si se necesitan para el marco teórico: Karmarkar & Karp (1982), Korf (1995), Karmarkar et al. (1986), Yakir (1996), Garey & Johnson (1979) y Newman & Barkema (1999).
- Si se decide recuperar Fu (1989), Cheeseman et al. (1991), Kirkpatrick & Selman (1994) o Monasson et al. (1999), se necesitan los PDF para citarlos con contenido.
