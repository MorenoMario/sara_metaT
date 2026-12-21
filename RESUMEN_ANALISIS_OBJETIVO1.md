# Análisis del objetivo 1 — respuesta del hospedero a la infección

Transcriptómica dual *Gracilaria chilensis* × *Acrochaetium humile*.
Repositorio: [MorenoMario/sara_metaT](https://github.com/MorenoMario/sara_metaT)

Estado al 21 de diciembre de 2026. Este documento recoge lo que está verificado,
lo que está provisional y lo que está bloqueado. Los números marcados como
*provisionales* dependen de una decisión metodológica todavía abierta (ver
[Pendientes](#pendientes)).

---

## 1. Objetivo y lógica del análisis

El objetivo 1 del manuscrito caracteriza la respuesta del hospedero en
**indicadores de estrés oxidativo**: H₂O₂, fenoles solubles totales y
peroxidación lipídica.

La lógica que sigue el análisis es encadenada:

1. El cambio debe verse en el **tratamiento** (infectado vs control).
2. Debe verse además en el **fenotipo** (sensible vs resistente).
3. De ahí surgió un tercer nivel no anticipado: la respuesta **depende de la fase**
   del ciclo de vida, con gametofito femenino y tetrasporofito agrupados y
   gametofito masculino aparte.

Y se aborda en dos niveles: expresión diferencial **global**, y expresión
diferencial **dirigida** a los genes y rutas de los tres indicadores.

```mermaid
flowchart TD
  D["<b>Diseño</b><br/>3 fases × 2 fenotipos × 2 tratamientos<br/>35 librerías · 7.567 genes"]
  D --> M["<b>DESeq2</b> · modelo de medias de celda<br/>~ 0 + grupo · 12 grupos<br/>factores de normalización de tximport"]

  M --> A["<b>Familia A</b><br/>Infectado vs control<br/>dentro de fase x fenotipo"]
  M --> B["<b>Familia B</b><br/>Sensible vs resistente<br/>dentro de fase × tratamiento"]
  M --> C["<b>Familia C</b><br/>(I−C)ₛ − (I−C)ᵣ<br/>por fase"]

  A --> A1["Hay efecto del tratamiento<br/>R² 0,203 · 3.424 genes<br/>57–71 % de los DEG bajan"]
  B --> B1["S y R difieren, pero igual en<br/>infectados y en controles<br/><b>diferencia constitutiva</b>"]
  C --> C1["No hay respuesta diferencial<br/>R² 0,013 · 1 / 22 / 0 genes"]

  A1 --> L["<b>LRT fase × tratamiento</b>"]
  L --> L1["Hembra y tetrasporofito juntas,<br/>macho aparte<br/>ρ F–T 0,64 vs 0,12–0,28"]
  L1 --> L2["Macho: parte compartida concordante,<br/>parte propia <b>invertida solo en sensibles</b>"]

  A1 --> G["<b>Análisis dirigido</b><br/>a los tres indicadores"]
  G --> G1["H₂O₂<br/>→ estrés oxidativo"]
  G --> G2["Fenoles solubles<br/>→ vía del shikimato"]
  G --> G3["Peroxidación lipídica<br/>→ LOX y fosfolipasas"]

  G1 --> Q["Integración con la química"]
  G2 --> Q
  G3 --> Q
  B1 --> Q
  C1 --> Q
  Q --> QB["BLOQUEADO<br/>falta data/chemistry.csv"]

  classDef bloq fill:#fde8e8,stroke:#c0392b,color:#7b241c;
  classDef dato fill:#eaf2f8,stroke:#2874a6;
  class QB bloq;
  class D,M dato;
```

El punto clave de la estructura: **los tres grupos de genes no son una
clasificación nuestra, son los tres indicadores que el propio manuscrito mide.**
Cada indicador químico tiene debajo su capa mecanística.

---

## 2. Resultados verificados

### 2.1 Análisis multivariado

Transformación de Hellinger, distancias de Bray–Curtis, PCoA; PERMANOVA con
9.999 permutaciones y ANOSIM.

| Alcance | Factor | R² | p |
|---|---|---|---|
| Global | Tratamiento | 0,203 | 0,0001 |
| Global | Fenotipo × tratamiento | 0,013 | 0,57 |
| Hembra | Tratamiento | 0,448 | 0,0004 |
| Macho | Tratamiento | 0,255 | 0,0003 |
| Tetrasporofito | Tratamiento | 0,401 | 0,0010 |

La interacción fenotipo × tratamiento no es significativa en ninguna fase.

> **Advertencia de interpretación.** Entre las infectadas, sensibles y
> resistentes difieren (R² 0,082, p 0,0003), y entre los controles quedan al
> borde (R² 0,101, p 0,067). Como la interacción no es significativa, esa
> diferencia es **constitutiva**: existía antes de infectar y persiste. No es
> una respuesta diferencial. Reportada sin esta aclaración se lee como apoyo
> parcial a la expectativa de que S y R respondan distinto.

### 2.2 Expresión diferencial por fase y fenotipo

Contrastes publicados en el repositorio, FDR < 0,05.

| Fase | Fenotipo | DEG | Bajan | Suben | % que bajan |
|---|---|---:|---:|---:|---:|
| Hembra | Sensible | 1.254 | 892 | 362 | 71,1 % |
| Hembra | Resistente | 1.777 | 1.103 | 674 | 62,1 % |
| Macho | Sensible | 243 | 153 | 90 | 63,0 % |
| Macho | Resistente | 567 | 399 | 168 | 70,4 % |
| Tetrasporofito | Sensible | 1.653 | 983 | 670 | 59,5 % |
| Tetrasporofito | Resistente | 830 | 479 | 351 | 57,7 % |

**La represión es la tónica de toda la respuesta**, no de fases concretas: entre
el 57,7 % y el 71,1 % de los genes diferenciales bajan, en los seis contrastes
sin excepción.

### 2.3 Estructura por fases

Hembra y tetrasporofito comparten respuesta; macho queda aparte.

| | F vs T | F vs M | M vs T |
|---|---:|---:|---:|
| Spearman del log2FC, sensibles | **0,641** | 0,172 | 0,118 |
| Spearman del log2FC, resistentes | **0,514** | 0,262 | 0,282 |
| Jaccard de DEG, sensibles | **0,333** | 0,042 | 0,041 |
| Jaccard de DEG, resistentes | **0,215** | 0,106 | 0,096 |

### 2.4 Qué le pasa al gametofito masculino

Macho responde **menos** (243 y 567 DEG) y en parte **distinto**. Separando ambas
cosas por concordancia de dirección:

| Genes significativos en macho… | n | Misma dirección |
|---|---:|---:|
| …y en hembra, sensibles | 61 | 65,6 % (p = 0,020) |
| …y en tetrasporofito, sensibles | 75 | 74,7 % (p = 2·10⁻⁵) |
| …y en hembra, resistentes | 225 | 86,2 % (p = 5·10⁻³⁰) |
| …y en tetrasporofito, resistentes | 122 | 91,0 % (p = 6·10⁻²²) |
| …pero **no** en hembra, sensibles | 182 | **39,0 %** (p = 0,004) |
| …pero **no** en tetrasporofito, sensibles | 168 | **35,1 %** (p = 1·10⁻⁴) |
| …pero **no** en hembra, resistentes | 342 | 69,0 % (p = 2·10⁻¹²) |
| …pero **no** en tetrasporofito, resistentes | 445 | 68,3 % (p = 8·10⁻¹⁵) |

Lectura: la **parte compartida** de la respuesta de macho coincide en dirección
con las otras fases, en los dos fenotipos. Lo que distingue a macho es su
**parte propia**, que en resistentes sigue apuntando en la misma dirección y en
sensibles apunta en la contraria. El ruido daría 50 %; los valores de 35–39 %
están significativamente por debajo.

Es una interacción fase × fenotipo en la *forma* de la respuesta, que las
pruebas de interacción gen a gen no detectan porque miden magnitud por gen, no
concordancia de dirección entre fases.

> En verificación por un auditor independiente al cerrar este documento.

### 2.5 Potencia de la prueba de interacción fenotipo × tratamiento

| Fase | Genes probados | SE mediano | Mínimo detectable (log2) | En veces | Interacción observada (mediana) |
|---|---:|---:|---:|---:|---:|
| Hembra | 7.561 | 0,47 | 0,92 | 1,9× | 0,33 |
| Macho | 7.561 | 0,51 | 1,00 | 2,0× | 0,36 |
| Tetrasporofito | 3.604 | 0,48 | 0,94 | 1,9× | 0,34 |

El efecto principal de la infección tiene SE mediano de 0,24–0,25 y magnitud
mediana de 0,82–0,87. Es decir: **el mínimo efecto de interacción detectable es
del tamaño de la respuesta completa a la infección.** El diseño descarta
diferencias cualitativas entre fenotipos, no diferencias cuantitativas
moderadas.

### 2.6 Los tres grupos de mecanismos

Curados sobre los dominios Pfam presentes en los 7.567 genes analizados.

| Grupo | Núcleo | Extensión | Aparte |
|---|---:|---:|---:|
| 1. Estrés oxidativo | 54 | 26 (tiorredoxinas) | 8 (tipo ferric reductase) |
| 2. Respuesta lipídica | 12 | 18 | — |
| 3. Defensas fenólicas | 9 | 1 | — |

**Hallazgos de la curación, todos comprobados contra la anotación:**

- El genoma **no tiene PAL/HAL (PF00221), ni sintasa (PF00195, PF02797) ni
  isomerasa de chalcona (PF02431)**. La vía fenilpropanoide clásica no está
  anotada, así que el transcriptoma no puede mostrar biosíntesis de fenoles por
  esa ruta. Lo que sí está completo es el núcleo del shikimato.
- La ruta KEGG `map00940` (fenilpropanoides) **no sirve**: de sus 13 genes,
  cinco son Argonaute, por asignación múltiple de KO.
- El conjunto de halogenación **se retiró**: los 5 genes de PF01569 son
  fosfatasas de ácido fosfatídico (PPAPDC1B, PPAPDC2), no haloperoxidasas de
  vanadio. No hay anotación de vHPO en este genoma.
- Los 8 genes con la tríada FAD + ferric reductase + NAD **no son NADPH
  oxidasas**: ninguno tiene dominio EF-hand, que es lo que distingue a las Rboh
  de plantas. Se reportan como grupo propio, sin ese nombre.
- Exclusiones manuales: `Gchil4001` (glutamil-tRNA reductasa, dominio NAD(P)
  compartido con la shikimato deshidrogenasa) y el dominio PLAT `PF01477`, cuyo
  único gen es una kinesina.

### 2.7 Caracterización funcional

Sobre-representación hipergeométrica contra el fondo de los 7.567 genes, con
Benjamini–Hochberg dentro de cada librería. **Reproducida al bit por auditoría
independiente.**

Señal principal en los genes core subexpresados: ribosoma y traducción
(constituyente estructural del ribosoma, 23 de 97 genes, 6,7×,
FDR 5,9·10⁻¹¹; KEGG Ribosome, 24 genes, 5,0×, FDR 7,1·10⁻¹⁰) y plastidio
(38 genes, 2,4×, FDR 7,5·10⁻⁶). En los core sobreexpresados no hay nada robusto.

> **Tres advertencias para quien cite estos números.**
> 1. El número de términos por categoría **no es comparable entre categorías**:
>    el filtro de ≥2 genes se aplica antes del BH, así que el tamaño de la
>    familia de pruebas depende del tamaño de la categoría.
> 2. Los términos GO vienen con todos sus ancestros y **no se colapsaron**: 223
>    de los 240 términos de una categoría son GO anidados entre sí.
> 3. La cobertura de anotación es del 33–44 % según la librería, y 107 de los
>    496 términos significativos se sostienen en ≤ 3 genes.

### 2.8 Epífito

Carga definida como lecturas de genes específicos del epífito sobre la suma de
lecturas asignadas a las dos algas.

| Fase | OR sensible / resistente | IC 95 % | p |
|---|---:|---|---:|
| Hembra | 1,67 | 0,68 – 4,10 | 0,26 |
| Macho | 3,22 | 0,67 – 15,42 | 0,14 |
| Tetrasporofito | 1,17 | 0,43 – 3,17 | 0,75 |

La tendencia es sensible > resistente en las tres fases, pero no alcanza
significancia en ninguna. En inoculados la carga va de 0,14 % a 5,49 %; en los
17 controles el máximo es 3,8·10⁻⁷.

### 2.9 Referencias usadas

| | *G. chilensis* | *A. humile* |
|---|---|---|
| Tipo | Genoma M9, Augustus con hints, descontaminado | Transcriptoma *de novo* |
| Origen | — | Trinity + ORFs de TransDecoder |
| Contigs / genes | 138 contigs, 8.042 CDS | 38.302 genes, 33.798 componentes |
| Secuencias | 8.042 | 44.623 ORFs |
| N50 | — | 927 pb |
| Completitud | — | 25,2 % de ORFs completos, 38,3 % internos |
| Anotación funcional | 5.690 genes | 20.618 (46,2 %) |

No hay BUSCO del transcriptoma del epífito, ni registro de su procedencia: el
archivo llegó ya ensamblado y no hay README ni accession en el proyecto.

---

## 3. Metodologías

- **Cuantificación.** Salmon 1.10.3 en modo de alineamiento selectivo contra un
  índice dual (8.042 CDS del hospedero + 44.623 ORFs del epífito) con el genoma
  del hospedero como **señuelo**, para que las lecturas de loci no anotados no
  se fuercen sobre un transcrito. El señuelo se lleva una mediana del 10,1 %
  (rango 4,0–16,2 %) de las lecturas no ribosomales: son loci nucleares del
  hospedero fuera de la anotación. Resumen a nivel de gen con tximport 1.38.2.
- **Modelo.** DESeq2 con medias de celda, `~ 0 + grupo`, los 12 grupos de
  fase × fenotipo × tratamiento, **con los factores de normalización de
  tximport**. Sin ellos los log2FC se desvían del resultado publicado; es un
  paso imprescindible, no un detalle.
- **Contrastes planificados.** Tres familias, con corrección de Holm dentro de
  cada una: A (infectado vs control por fase × fenotipo, 6), B (S vs R por
  fase × tratamiento, 6), C (interacción por fase, 3).
- **Restricción por fase.** LRT de interacción fase × tratamiento. Un gen
  significativo en una sola fase **no** se considera específico de esa fase si
  no tiene además interacción significativa.
- **Multivariado.** Hellinger → Bray–Curtis → PCoA; PERMANOVA (`adonis2`,
  términos secuenciales, 9.999 permutaciones), `betadisper`, ANOSIM.
- **Enriquecimiento.** Prueba hipergeométrica contra los 7.567 genes analizados,
  BH dentro de cada librería (GO, KEGG, Pfam, COG). Se excluyen las anotaciones
  transferidas por ortología desde rutas de sistemas y enfermedades humanas
  (`map04xxx`, `map05xxx`) y los nombres GO con vocabulario animal.
- **Carga del epífito.** GLM cuasibinomial con fase × fenotipo; comparación
  S vs R dentro de cada fase por medias marginales estimadas (emmeans 2.0.5).
- **Microbiota.** Kraken2 2.1.3 contra SILVA 138.1 para la fracción ribosomal y
  contra core_nt para el mRNA no asignado; Bracken 2.9; PERMANOVA sobre
  distancias de Aitchison; ANCOM-BC2 2.14.0.
- **Anotación.** eggNOG-mapper 2.1.15 / eggNOG 5.0.2, InterProScan 5.78-109.0 /
  Pfam 38.2, dbCAN 5.2.9.

### Decisiones metodológicas que deben quedar en el manuscrito

1. Los contrastes por fase promedian sensibles y resistentes, justificado por la
   ausencia de interacción fenotipo × tratamiento.
2. El filtro de interacción se aplica a **todas** las categorías, no solo a las
   restringidas por fase.
3. **No se usa el TIN en las figuras.** El TIN es mayor en infectadas que en
   controles, al revés que el RQN, así que ajustar por él elimina señal
   biológica y produce una cota inferior pesimista.
4. **Fenotipo y procedencia están confundidos**: las resistentes de hembra y
   macho vienen de Caleta Lenga y las sensibles de Niebla y Corral. Las
   diferencias constitutivas entre S y R no se pueden atribuir a
   susceptibilidad.

---

## 4. Pendientes

### Decisión abierta

- **El modelo para recalcular la clasificación** de genes core y restringidos
  por fase. El análisis agrupado por fase de la sesión anterior no se reproduce
  desde las matrices del repositorio con ninguno de cuatro métodos plausibles:
  los totales caen cerca, pero la asignación gen por gen difiere en 390 a 480
  genes por fase. Mientras no se fije un método, esos números van provisionales.

### Bloqueado por fuera del análisis

- `data/chemistry.csv`, para la integración con los indicadores medidos.
- **La química de peroxidación lipídica**, que el objetivo promete y no tiene ni
  Métodos ni Resultados. O se mide y se reporta, o sale del objetivo.
- **Los genes y rutas microbianos**, que el objetivo promete: lo que existe es
  taxonomía (composición de la comunidad), no genes. El co-ensamblaje con
  MEGAHIT que los daría sigue pendiente.

### Del análisis

- Rehacer el agrupamiento por fases del epífito.
- Resolver la inconsistencia de filtrado independiente en tetrasporofito: la
  tabla publicada da 7.561 genes con p ajustado y 0 significativos, y un
  reajuste da 3.604 y 1.
- **Fijar el nombre del epífito.** El manuscrito dice *Acrochaetium* sp. y la
  referencia con la que se cuantificó es un transcriptoma de *A. humile*. Usar
  *A. humile* en todo el texto sobreafirma la identificación si el inóculo se
  identificó solo a género. Hay que establecer cómo se identificó el material
  inoculado antes de fijar el nombre.
- Validación por RT-qPCR de 5 a 8 genes de eliminación de ROS.
