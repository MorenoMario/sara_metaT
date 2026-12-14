# Resumen de avances: metatranscriptómica *G. chilensis* × *A. humile*

*Actualizado: 2026-12-14.* El detalle de cada paso está en [ANALYSIS_LOG.md](ANALYSIS_LOG.md) y el texto de métodos en [METHODS.md](METHODS.md).

## 1. Estado general

| Bloque | Estado |
|---|---|
| Datos: descarga, regeneración de FASTQ y validación | ✅ Completo |
| Control de calidad y recorte (fastp) | ✅ |
| Separación de rRNA y cuantificación dual (Salmon) | ✅ |
| Integridad del ARN (TIN) | ✅ |
| Anotación funcional (eggNOG, Pfam, dbCAN) | ✅ |
| Expresión diferencial del hospedero (DESeq2) | ✅ |
| Carga y expresión del epífito | ✅ |
| Conjuntos de genes (fgsea: curados, GO, KEGG) | ✅ |
| Microbiota del holobionte (Kraken2/Bracken + R25) | ✅ |
| Integración con H₂O₂ / fenólicos (R24) | ⏸ Falta `data/chemistry.csv` |

## 2. Datos y validación

- **Diseño:** 35 muestras: 3 fases (gametofito femenino F, masculino M y tetrasporofito T) × fenotipo (Sensible/Resistente) × tratamiento (Control/Infectado), con 3 réplicas por grupo. El grupo M‑S control tiene n = 2.
- **Secuenciación:** NextSeq 2000, 2 × 151 pb, librería con hebra (ISR); 660,3 M pares en total.
- **FASTQ:** se regeneraron desde el BAM del servicio y se compararon lectura por lectura con los FASTQ originales (`UsandizagaMTS.zip`, MD5 verificado). Los 70 archivos son **idénticos**.
- **Mapeo al epífito entregado por el servicio:** en 33 de 35 muestras coincide con nuestros datos. Los BAM del epífito de Usand87 y Usand103 vienen mezclados con otra muestra. No afecta nuestro análisis, porque cuantificamos desde los FASTQ.

## 3. Calidad de las lecturas

- **fastp:**
  - Q30 pasa de una mediana de 90,4 % a 97,1 %.
  - El adaptador TruSeq aparece en 15–59 % de las lecturas, lo que indica insertos cortos.
  - Se conserva una mediana del 88 % de las lecturas (64–93 %). Ninguna lectura se descartó por baja calidad; las descartadas fueron por ser cortas tras quitar el adaptador.
  - Las muestras más afectadas son machos (Usand106 y Usand72).
- **rRNA residual:** 9,8–55,4 % (mediana 18,8 %).
- **Asignación de Salmon** (índice con 8.042 CDS de Gchi y 44.623 ORFs de Ahum, con el genoma de Gchi como señuelo):

  | Origen | Rango por muestra |
  |---|---|
  | Hospedero | 5,6–21,3 % del mRNA (0,7–2,7 M de pares) |
  | Epífito | 0,3–1,6 % |
  | Sin asignar | 64–90 % |

- **Qué son las lecturas sin asignar:** Kraken2 contra core_nt, en un piloto de 3 muestras, dio:
  - ~50 % sin clasificar.
  - **Bacterias** 15–39 %, dominadas por ***Cobetia***, más *Alteromonas*, *Marinomonas* y roseobacterias.
  - **Hospedero ausente de la referencia** (*Agarophyton*, probablemente organelos) 7–30 %.
  - Cianobacterias 0 %.

  Por eso el paso 09 usará core_nt y no la base Standard.

## 4. Integridad del ARN: RQN vs TIN

- **Las infectadas de F y T tienen RQN bajo** (3–4) frente a 5–7 en los controles.
- **El TIN, medido directamente sobre las lecturas del hospedero, no está más bajo en las infectadas** (85–95 vs 82–93 en controles).
- **Interpretación probable:** el RQN bajo refleja ARN ribosomal del epífito y de bacterias en el perfil del FragmentAnalyzer, no degradación del mRNA del hospedero. Es una hipótesis.
- **Análisis de sensibilidad:** se repitió la DE con el TIN como covariable (ver §5).

## 5. Expresión diferencial del hospedero (7.567 genes analizados)

**Familia A: efecto de la infección (I vs C).** La tabla da el número de genes con FDR < 0,05.

| Fase | Resistente | Sensible |
|---|---|---|
| F | 1.777 (127 ↑, 466 ↓) | 1.254 (45 ↑, 310 ↓) |
| M | 567 (25 ↑, 96 ↓) | 243 (27 ↑, 42 ↓) |
| T | 830 (62 ↑, 200 ↓) | 1.653 (111 ↑, 387 ↓) |

↑/↓ = además |log2FC contraído| > 1.

- **La infección reprime más de lo que induce** en todos los grupos.
- **Los machos responden mucho menos.** En el PCA, los machos infectados se agrupan con los controles.
- **Robustez frente al TIN:**
  - Robustos: T (r = 0,96–0,97), F‑S y M‑S (r = 0,93).
  - Poco robustos: **F‑R** (1.777 → 749 genes, r = 0,59) y **M‑R** (567 → 39, r = 0,73). Hay que reportarlos con cautela.

**Familia B: S vs R.** La diferencia constitutiva (en controles) es mayor en M (633 genes) y F (337) que en T (34). En los infectados: F 20, M 125, T 131.

**Familia C: ¿responden distinto S y R a la infección?** Casi no: F tiene 1 gen, M 22 y T 0. El LRT de la interacción triple da solo 4 genes.

**LRT de cualquier efecto del tratamiento:** 3.424 genes (45 %).

**PCA:** el PC1 separa infectados de controles (salvo los machos). El PC2 separa S de R en todas las fases. Como S/R coincide con el origen geográfico (Niebla/Corral vs Caleta Lenga), ese eje es fenotipo y población a la vez.

## 6. Rutas y conjuntos de genes (fgsea)

**Conjuntos curados ligados a las hipótesis del manuscrito (Holm dentro de cada familia):**

| Conjunto | Resultado principal |
|---|---|
| **Eliminación de ROS** (SOD, CAT, peroxidasas, Prx, Trx, Grx, GST) | **Reprimida por la infección en 5 de 6 grupos** (NES −1,7 a −2,1). Más alta en S que en R en T control. En T, la represión es más fuerte en S (interacción). |
| Chaperonas (HSP20/70/90) | Inducidas en T‑R (+2,0) y reprimidas en M‑S (−1,9). S < R en F. Interacción en T. |
| Receptores inmunes (NB‑ARC/LRR/quinasas) | S > R en F control. Interacción en F. |
| Biosíntesis de fenólicos | Reprimida en M‑R (solo 4 genes). |
| Producción de ROS (NADPH oxidasa), oxilipinas, halogenación (vHPO) | Sin cambios significativos. |

**GO/KEGG:** la infección reprime de forma consistente:

- ribosoma y traducción;
- cloroplasto y fotosíntesis;
- metabolismo del carbono;
- biosíntesis de metabolitos secundarios.

Es una firma de reducción del crecimiento y la fotosíntesis en el hospedero infectado.

## 7. El epífito

- **Marcador de carga:** 4.469 genes de *A. humile* ausentes en los controles. En los 17 controles dan 0 lecturas (1 lectura en Usand69), así que el marcador es limpio.
- **Carga en los inoculados:** 0,14–5,5 %.

  | Fase | Sensible | Resistente |
  |---|---|---|
  | F | 0,7–5,5 % | 1,2–2,6 % |
  | T | 0,14–4,1 % | 1,3–2,8 % |
  | M | 1,1–1,7 % | 0,32–0,49 % |

- **Odds ratio S/R:** F 1,67, M 3,22, T 1,17. La tendencia es S > R en todas las fases, pero **no es significativa** (p = 0,14–0,75; fase p = 0,08).
- **Expresión del epífito sobre S vs R:** prácticamente sin diferencias (2 genes en M).

## 7b. Microbiota del holobionte

- **Fracción principal:** se usan las bacterias **activas** (mRNA no asignado, core_nt).
  - La fracción rRNA (SILVA) está dominada por *Klebsiella* (~30–35 %) y *Endomicrobium*, géneros poco plausibles en un alga marina y ausentes entre los activos. Probablemente sea contaminación de reactivos o error de asignación.
  - Solo se analizan Bacteria/Archaea, sin organelos.
- **Controles:** dominados por ***Cobetia*** (46 %) y *Alteromonas* (18 %).
- **Infectados:** pierden *Cobetia* y ganan *Colwellia*, *Stenotrophomonas* y sobre todo Flavobacteriaceae (*Kordia*, *Maribacter*, *Flagellimonas*, *Allomuricauda*, etc.).
  - La diversidad (Shannon) **sube** con la infección (1,85 → 2,60; p = 0,0001), porque se pierde la dominancia de *Cobetia*.
- **PERMANOVA (Aitchison):**
  - El tratamiento explica **20 %** de la variación (p = 0,0001), seguido de la fase (11 %).
  - También son significativas fase × tratamiento (8,5 %) y fenotipo × tratamiento (3,4 %, p = 0,03).
  - La dispersión no difiere entre grupos, así que es un cambio real de composición.
- **ANCOM-BC2 (I vs C, mRNA):**
  - En R: 6 géneros suben y 41 bajan. En S: 11 suben y 35 bajan.
  - *Cobetia* baja ~20 veces (log-FC −4,4) en ambos fenotipos.
  - *Kordia* sube con fuerza en S (log-FC +6,4).
- **Lectura:** la infección por *A. humile* reorganiza la comunidad bacteriana activa. Desplaza a una gammaproteobacteria dominante (*Cobetia*) y favorece a Flavobacteriaceae degradadoras de polisacáridos, que podrían aprovechar la pared del alga dañada. La respuesta es algo más marcada en los sensibles.

## 8. Lectura integrada (preliminar)

1. **Hay una respuesta fuerte a la infección, compartida por S y R.** Incluye represión del crecimiento, la fotosíntesis y la maquinaria antioxidante. No hay respuestas claramente distintas entre S y R (familia C casi vacía).
2. **La diferencia S/R es sobre todo constitutiva** (familia B en controles), sobre todo en gametofitos. Está confundida con el origen geográfico.
3. **La represión de la eliminación de ROS** encaja con la hipótesis de acumulación de H₂O₂ en los infectados. La comparación directa espera los datos de química (R24).
4. **Los machos son atípicos:** tienen RQN alto, insertos más cortos, poca respuesta transcripcional y la carga de epífito más baja en M‑R. Conviene confirmar si fueron un lote de extracción distinto.

## 9. Pendiente

- **Eliminar el entorno temporal** `metaT_micro` al cerrar el análisis.
- **Revisar el origen de *Klebsiella*/*Endomicrobium* en la fracción rRNA** (contaminante de kit vs. asignación errónea).
- **Datos que necesitamos del equipo:**
  - tipo de librería (poli‑A o depleción de rRNA) y kit;
  - tiempo de incubación;
  - lote de extracción de los machos 103–108;
  - sexo de la referencia M9;
  - `data/chemistry.csv` con H₂O₂ y fenólicos por muestra;
  - números de acceso SRA y URL de GitHub.
- **Opcional:** agregar los genomas de organelos de *A. chilense* al índice de Salmon.
- **Limpieza:** `UsandizagaMTS.zip` (100 GB) y BAMs de chequeo.
