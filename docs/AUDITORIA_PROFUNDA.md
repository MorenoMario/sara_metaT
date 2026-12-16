# Auditoría profunda del proyecto — 15 de diciembre de 2026

Revisión completa de los 25 scripts del pipeline, de los datos muestra a muestra y de todas las tablas
exportadas, buscando errores antes de empezar a interpretar los resultados.

Scripts de verificación escritos para esta auditoría (solo leen, no modifican nada):

| Script | Qué comprueba |
|---|---|
| [`scripts/checks/audit_readflow.py`](../scripts/checks/audit_readflow.py) | Cuadratura de lecturas fastp → RiboDetector → Salmon, muestra a muestra |
| [`scripts/checks/audit_deseq2.R`](../scripts/checks/audit_deseq2.R) | Modelo, normalización, dispersión, atípicos, reproducibilidad de contrastes, tablas exportadas, pareamiento |
| [`scripts/checks/audit_labels.R`](../scripts/checks/audit_labels.R) | Correlación de cada muestra con el centroide de cada grupo (posibles etiquetas cambiadas) |
| [`scripts/checks/audit_kraken.py`](../scripts/checks/audit_kraken.py) | Composición por dominio y géneros sospechosos en las dos fracciones |

**Veredicto corto:** no encontré ningún error de cálculo. Los 15 contrastes se reproducen desde el objeto
guardado con un error de 4·10⁻¹⁴, y las tablas exportadas coinciden exactamente con los resultados
originales. Lo que sí hay son **cuatro problemas de diseño e interpretación** que condicionan cómo se deben
leer los resultados, y que conviene resolver antes de escribir conclusiones.

---

## A. Hallazgos que cambian la interpretación

### A1. La carga del epífito en los controles es cero por construcción, no por observación

`20_import_counts.R` define un gen como "específico del epífito" si tiene **menos de 0,5 CPM en todos los
controles** y al menos 1 CPM de media en los infectados. Luego `22_epiphyte.R` mide la carga sumando
exactamente esos 4.469 genes.

El resultado "los controles tienen 0 lecturas de epífito" es entonces una consecuencia aritmética del
filtro, no una comprobación independiente. Los datos sin filtrar dicen otra cosa:

| | Lecturas asignadas a *A. humile* | % de la librería |
|---|---|---|
| Controles (todos los genes Ahum) | 44.769 – 143.411 | 0,33 – 1,15 % |
| Controles (solo genes "específicos") | 0 – 1 | 0,00 % |

**Consecuencia.** No se puede escribir que los controles estaban libres de epífito: hay entre 45 mil y 143
mil lecturas que caen en el transcriptoma de *A. humile* en cada control. Pueden ser genes conservados entre
dos algas rojas (mapeo cruzado), contaminación del transcriptoma de referencia de *A. humile* con secuencias
del hospedero, o epífito realmente presente a bajo nivel. El propio script asume lo primero y por eso
construye el filtro, lo cual es razonable; pero el filtro no puede usarse después como evidencia.

**Lo que sí es válido:** la comparación Sensible vs Resistente se hace solo entre muestras infectadas, así que
no la afecta la circularidad. Los odds ratio (F 1,67; M 3,22; T 1,17; todos no significativos, Holm p = 0,26
– 0,75) se mantienen.

**Qué hacer.** Separar las dos afirmaciones en el texto: (1) los genes elegidos como marcadores del epífito
no se detectan en controles, por definición; (2) la carga relativa del epífito entre infectados S y R no
difiere. Para sustentar (1) de verdad haría falta un control positivo independiente: contar lecturas sobre
genes de *A. humile* sin ortólogo detectable en *G. chilensis* (por ejemplo, por BLAST recíproco contra el
proteoma del hospedero) en vez de definirlos por su ausencia en los controles.

### A2. El ajuste por TIN está eliminando señal biológica real, no solo ruido técnico

El análisis de sensibilidad se diseñó para responder a una preocupación legítima: las infectadas tienen RQN
bajo (3,0–4,3) y los controles alto (4,7–7,4). Pero el TIN, que mide integridad sobre los transcritos
realmente mapeados, va **en dirección contraria**:

| Medida | Control | Infectado | Wilcoxon |
|---|---|---|---|
| TIN (mediano por muestra) | 88,2 ± 3,2 | **91,3 ± 2,2** | p = 0,0024 |
| RQN (ARN total) | 6,4 | 5,6 | p = 0,19 |

Es decir, el ARN de los transcritos mapeados está **mejor** conservado en las infectadas, y la diferencia es
estadísticamente significativa. Al meter el TIN como covariable se está ajustando por una variable
correlacionada con el tratamiento, lo que necesariamente absorbe parte del efecto que se quiere medir. Eso
explica el colapso de A_M_R_IvsC de 567 a 39 genes y la correlación de log2FC de solo 0,59 en A_F_R.

**Consecuencia.** La columna `DEG_TIN` **no** es "los genes que sobreviven al control por degradación". Es
un límite inferior muy conservador, y en los dos contrastes donde más baja (A_F_R y A_M_R) el ajuste está
quitando efecto real.

**Qué hacer.** Reportar el análisis como lo que es: una cota inferior bajo un supuesto deliberadamente
pesimista. En Métodos conviene decir que el TIN no indica mayor degradación en las infectadas, y que por eso
el modelo principal no lo incluye. El criterio del área (los propios autores de RSeQC, y las guías de GTEx)
es incluir el TIN como covariable solo cuando está correlacionado con la *calidad* y no con el *grupo*
experimental; aquí no se cumple.

### A3. Hay indicios de que el diseño es pareado por cepa y se está analizando como no pareado

Los metadatos del servicio dicen: *"3 biological replicates per group; each replicate is a different
G. chilensis strain (isolate)"*. Si la réplica 1 del control y la réplica 1 del infectado son **el mismo
aislado** partido en dos, el diseño es de bloques y el modelo `~ 0 + group` lo ignora.

Probé esto con los residuos del vst tras quitar la media de cada grupo. Si hay pareamiento, los residuos de
la misma cepa deben correlacionar:

| | Correlación media de residuos C–I |
|---|---|
| Misma réplica (n = 17) | **+0,149** |
| Distinta réplica (n = 34) | −0,071 |

Wilcoxon p = 0,00089. Por celda, el efecto está concentrado en las resistentes (F_R +0,288; T_R +0,290;
M_R +0,197) y es nulo o negativo en las sensibles (F_S +0,046; T_S +0,082; M_S −0,092).

**Consecuencia.** La evidencia apunta a pareamiento, pero no es concluyente: el patrón debería aparecer en
las seis celdas y solo aparece en tres. Puede que el apareamiento exista solo en las cepas de Caleta Lenga,
o que la numeración de réplicas no corresponda al mismo talo en todas las celdas.

**Qué hacer — esto hay que preguntárselo a Sara antes de seguir.** La pregunta concreta es: *¿la réplica 1
del control y la réplica 1 del infectado, dentro de una misma fase y fenotipo, provienen del mismo aislado o
de aislados distintos?* Si la respuesta es "el mismo", el modelo correcto es `~ strain + group` (o
`~ phase*phenotype*treatment + strain`), lo que subiría bastante la potencia, sobre todo en la familia C, que
es la que casi no dio genes. Si la respuesta es "distintos", el modelo actual es el correcto y no hay nada
que cambiar.

### A4. Fenotipo y procedencia de la cepa están completamente confundidos

Todas las resistentes vienen de Caleta Lenga; todas las sensibles de Niebla o Corral. No hay una sola cepa
resistente de Niebla ni sensible de Caleta Lenga.

**Consecuencia.** Es matemáticamente imposible separar "resistente vs sensible" de "Caleta Lenga vs
Niebla/Corral". Toda la familia B (337, 20, 633, 125, 34 y 131 genes) y toda la familia C son igual de
compatibles con una diferencia entre poblaciones geográficas que con una diferencia en resistencia. El PCA lo
confirma: el PC2 (12,4 % de la varianza) está explicado en un 73 % por el fenotipo, que es también la
procedencia.

Esto ya está anotado en `docs/METHODS.md` como limitación, y es correcto que así sea. Lo subo a esta
categoría porque afecta a la mitad de los contrastes y debe aparecer en el abstract y en la discusión, no
solo en las limitaciones.

---

## B. Problemas metodológicos que conviene corregir

### B1. Tres de los ocho conjuntos de genes curados son demasiado pequeños o demasiado inespecíficos

| Conjunto | Genes | Problema |
|---|---|---|
| `Phenolic_biosyn` | **4** | Un GSEA con 4 genes no es interpretable. Da NES = −1,63, p = 0,0043 en A_M_R |
| `Halogenation` | **5** | PF01569 (PAP2) es una superfamilia de fosfatasas; las haloperoxidasas de vanadio son una fracción. El propio script dice "revisar manualmente" |
| `ROS_production` | **8** | En el límite |
| `Immune_recept` | 147 | Mezcla NB-ARC y LRR con **PF00069, todas las proteínas quinasas**. El conjunto deja de significar "receptores inmunes" |
| `ROS_scavenging` | 63 | Bien construido: SOD, catalasa, peroxidasas, tiorredoxinas, glutarredoxinas, GST. Es el que sostiene el resultado principal |
| `Oxylipin_lipid` | 13 | Aceptable; relevante porque es la vía del paper de 2011 del grupo |
| `Stress_chaperones` | 22 | Correcto |

`fgsea` se corre con `minSize = 3`. La convención del área es 10–15 como mínimo; por debajo de eso el NES no
es estable. **Phenolic_biosyn y Halogenation no deberían reportarse**, o deben re-curarse: los fenoles por
las vías del shikimato y de las PKS III completas (no 4 dominios sueltos), y la halogenación por búsqueda
dirigida de haloperoxidasas de vanadio validadas por alineamiento, no por un dominio PAP2.

`Immune_recept` debería partirse: quitar PF00069 y quedarse con NB-ARC y LRR, o declarar el conjunto como
"quinasas y receptores" y no interpretarlo como inmunidad.

### B2. La corrección múltiple de fgsea solo cubre los contrastes, no los conjuntos

`res[library == "curated", p_holm := p.adjust(pval, "holm"), by = .(family, pathway)]` corrige cada conjunto
a lo largo de los 6 contrastes de su familia. Dentro de un contraste no hay corrección por haber probado 7
conjuntos. Es una decisión defendible, porque replica el criterio de la química del manuscrito, pero hay que
decirlo explícitamente en Métodos: *"Holm across contrasts within each family, for each gene set
separately"*. Tal como está escrito ahora se puede leer como si fuera una corrección global.

El resultado principal resiste igualmente: ROS_scavenging en A_T_S tiene p_holm = 1,6·10⁻⁵, que sobrevive
incluso multiplicando por 7.

### B3. Pseudorreplicación parcial en el modelo de carga del epífito

`22_epiphyte.R` ajusta `glm(cbind(epi_reads, host_reads) ~ phase * phenotype, family = quasibinomial)`. Cada
**lectura** entra como un ensayo de Bernoulli, o sea unos 1,5 millones de observaciones por muestra cuando la
unidad real de replicación son 3 talos. La familia cuasibinomial corrige esto en buena medida al inflar la
varianza con el parámetro de dispersión, así que el enfoque es aceptable.

Lo que sí es un defecto concreto: `emmeans` devuelve `df = Inf` y `z.ratio`, es decir, usa la aproximación
asintótica en lugar de la distribución t con los 12 grados de libertad residuales del modelo. Eso hace los
valores p algo más pequeños de lo que corresponde. Como los tres contrastes salen no significativos de todas
formas, la conclusión no cambia, pero hay que arreglarlo si se reporta: `emmeans(..., mode = "satterthwaite")`
o pasar `df = df.residual(m)`.

Una alternativa más limpia y más habitual en el área: regresión beta sobre la proporción, o directamente un
Wilcoxon sobre las 3+3 proporciones por fase. Con n = 3 por celda, cualquiera de las tres da el mismo
resultado, que es "no hay diferencia detectable".

### B4. PERMANOVA y ANOVA del microbioma usan sumas de cuadrados secuenciales en un diseño desbalanceado

`adonis2(..., by = "terms")` y `anova(lm(shannon ~ phase * phenotype * treatment))` usan SS de Tipo I, que
dependen del **orden** de los términos en la fórmula. Con el diseño desbalanceado (M_S_C tiene n = 2) los R²
cambian si se reordena. El R² = 0,203 del tratamiento está calculado después de descontar fase y fenotipo.

No es un error, pero hay que declararlo. Si se quiere la versión independiente del orden, `by = "margin"`
da el equivalente a Tipo III. Recomiendo correr las dos y reportar la marginal, que es lo que pide la mayoría
de los revisores.

`betadisper` se corrió con los 12 grupos (n = 2–3 cada uno). Con ese tamaño la prueba casi no tiene potencia,
así que p = 0,36 no es evidencia de homogeneidad. Para respaldar la afirmación sobre el tratamiento hay que
correr `betadisper` agrupando **por tratamiento** (n = 17 vs 18), que sí tiene potencia.

### B5. El tamaño de la librería bacteriana varía 35 veces y está correlacionado con el tratamiento

En la matriz de géneros de la fracción mRNA, el total de lecturas bacterianas por muestra va de 184.896
(Usand106, infectado) a 6.568.813 (Usand68, control). Los controles tienen sistemáticamente mucho más:
*Cobetia* pasa de 27,4 % en Usand68 a 0,01–0,09 % en los infectados.

La transformación CLR y la distancia de Aitchison manejan bien la composicionalidad relativa, pero no la
**profundidad de detección**: un género raro que se ve en una muestra con 6,5 M de lecturas puede ser
indetectable en una con 185 K. Con la profundidad confundida con el tratamiento, parte del R² = 0,203 puede
ser un artefacto de detección y no un cambio de comunidad.

**Qué hacer.** Repetir el PERMANOVA (a) con el filtro de prevalencia más estricto, exigiendo presencia en al
menos la mitad de las muestras de cada grupo, y (b) sobre datos submuestreados a la profundidad mínima, como
control. Si el efecto del tratamiento se mantiene en las tres versiones, es sólido. Vale la pena hacerlo
porque es el resultado más llamativo del microbioma.

---

## C. Puntos menores y de documentación

- **C1. Las lecturas de organelos de la fracción rRNA se descartan en silencio.** En `Usand57` el informe de
  Kraken2 tiene 274.958 lecturas de cloroplasto (4,4 %) y 358.053 de mitocondria (5,7 %). SILVA no tiene
  géneros bajo esos nodos, así que Bracken no las propaga al nivel de género y desaparecen antes de llegar al
  filtro de `25_microbiome.R`. El filtro de organelos es por tanto un no-operativo en esta fracción: funciona,
  pero no por la razón que dice el comentario. Además, el archivo `rrna_domain_reads.tsv` no tiene columna
  `organelle`, lo que sugiere falsamente que no había lecturas organelares. Conviene añadir esos conteos.
- **C2. *Klebsiella* (0,1–3,9 %) y *Endomicrobium* (0,3–4,7 %) en la fracción rRNA.** Ya está marcado como
  probable contaminación en METHODS. Agrego un dato que lo refuerza: en la fracción mRNA, clasificada contra
  core_nt, *Klebsiella* es **0,00 % en las 35 muestras**. Un género real presente en la comunidad aparecería en
  las dos fracciones. Es contaminación del reactivo o mala clasificación de la base SILVA, y debe excluirse
  explícitamente, no solo mencionarse.
- **C3. `up` + `down` no suma `any_fdr05` en `DEG_summary`.** `up`/`down` exigen además |log2FC contraído| > 1.
  Está bien calculado y ya está explicado en las guías nuevas, pero el nombre de las columnas induce a error en
  la tabla original. Sugiero renombrarlas `up_fc2` / `down_fc2`.
- **C4. Solo el 71 % de los genes probados tiene descripción funcional** (5.407 de 7.567) y el 81 % tiene KO.
  Es normal para un alga roja, pero conviene decirlo: hasta un 29 % de los genes diferenciales puede quedar sin
  interpretación posible.
- **C5. Profundidad efectiva baja para el hospedero.** Salmon asigna solo 5,6–21,3 % de las lecturas no-rRNA a
  genes del hospedero, lo que deja 0,68–2,65 M de lecturas por muestra (mediana 1,48 M). Es poco para
  expresión diferencial, donde lo habitual son 10–20 M. La causa es el índice de solo CDS, sin UTR, sin intrones
  y sin ARN no codificante: el 43–50 % de las lecturas queda sin clasificar incluso en Kraken2 contra core_nt.
  No invalida nada, y de hecho el experimento detectó miles de genes, pero explica por qué la familia C sale casi
  vacía y debe mencionarse al discutir los resultados negativos.
- **C6. El cruce de BAM del servicio falla en Usand87 y Usand103**, ya documentado: el servicio mezcló las dos
  muestras al generar los BAM del epífito. No afecta a este análisis, que parte de los FASTQ originales, pero
  **los conteos de epífito que entregó el servicio para esas dos muestras no deben usarse**.
- **C7. Pasos pendientes.** `R24` (integración con la química) está escrito pero no se puede correr: falta
  `data/chemistry.csv`. El paso 10 (coensamblaje microbiano) no se ha corrido.

---

## D. Lo que verifiqué y está correcto

Esto es tan importante como lo anterior, porque acota dónde *no* hay que buscar.

**Integridad de los datos de partida.** Las 35 muestras pasan las 8 pruebas de validación. La más fuerte es la
comparación directa con los FASTQ originales del servicio (`UsandizagaMTS.zip`, MD5 verificado): para cada
muestra y cada lectura, el número de registros y la huella del conjunto {nombre, secuencia, calidad} coinciden
exactamente. Los FASTQ regenerados contienen las mismas lecturas que entregó el servicio.

**Cuadratura del flujo de lecturas.** Para las 35 muestras se cumple, sin una sola excepción:
no-rRNA + rRNA = lecturas tras fastp, y lecturas procesadas por Salmon = no-rRNA. No hay entradas duplicadas en
`rrna_counts.tsv` ni muestras perdidas.

**Orientación de la librería.** Las 35 muestras dan `ISR` con `compatible_fragment_ratio` = 1,000 y sesgo de
hebra de 0,003. Es una librería *stranded* reverse consistente, correctamente detectada por `-l A`.

**Metadatos.** `colData` del objeto DESeq2 coincide gen a gen con `config/samples.tsv` y con el manifiesto del
servicio: 0 discrepancias en los 35 grupos. Los tamaños de grupo son los esperados (11 grupos de 3 y M_S_C
con 2).

**El modelo DESeq2.** Diseño `~ 0 + group` con medias por celda, que es la forma correcta de obtener contrastes
arbitrarios. Verifiqué los vectores de contraste de las tres familias: los de la familia C implementan
correctamente (I−C)_S − (I−C)_R. Ajuste paramétrico de la dispersión, mediana 0,062, 0 genes sin convergencia.
Filtro `≥10 lecturas en ≥3 muestras`, apropiado para el grupo más pequeño.

**Reproducibilidad.** Recalculé A_F_R_IvsC desde `dds_group.rds`: diferencia máxima de log2FC 4,3·10⁻¹⁴ y de
padj 6,7·10⁻¹⁶, mismos 1.777 genes.

**Las tablas exportadas son fieles.** Los 15 contrastes de `results/tables/02_DESeq2_host/` coinciden con los
originales de `results/21_DE_host/` en log2FC, padj y log2FC contraído, con tolerancia 10⁻⁹: **0 discrepancias
de 15**. La hoja A1 del Excel legible nuevo también coincide, con los mismos 1.777 genes marcados "SÍ".

**La contracción de ashr es correcta.** En los 15 contrastes, 0 genes tienen |log2FC contraído| > |log2FC
original|. La contracción siempre acerca a cero, como debe.

**No hay un desplazamiento global de expresión que falsee el GSEA.** Esta era mi principal sospecha, porque
entre el 58 % y el 71 % de los genes diferenciales bajan con la infección: un conjunto de genes redox podría
salir "reprimido" solo por arrastre. No ocurre. En los 15 contrastes, la proporción de genes con estadístico de
Wald negativo es 44,9–54,8 % y la mediana del estadístico es −0,20 a +0,14. La normalización por mediana de
razones funcionó y la asimetría está solo entre los significativos. **El resultado de ROS_scavenging es real,
no un artefacto de normalización.**

**Valores atípicos.** Solo 6 de 7.567 genes tienen alguna distancia de Cook por encima del percentil 99 de la F,
repartidos entre 5 muestras distintas. No hay ninguna muestra que domine. El filtrado independiente usa un
umbral de baseMean de 5,8, razonable.

**Etiquetas de muestra.** Ninguna muestra se parece más al grupo opuesto en tratamiento o fenotipo de una forma
que sugiera un cambio de tubo. 27 de 35 tienen como vecino más próximo una muestra de su propio grupo. Las
discrepancias que hay son todas entre fases (tetrasporofito y gametofito masculino se confunden entre sí:
Usand60, 61, 69, 71, 72, 73, 74), lo cual es esperable porque M y T son transcriptómicamente parecidos y el PC2
separa fenotipo, no fase. Las muestras con menor correlación con su propio grupo son Usand72 (0,674), Usand74
(0,755) y Usand87 (0,766); vale la pena mirarlas pero ninguna justifica excluirla.

**La estructura del PCA tiene sentido biológico.** PC1 (28,1 %) responde al tratamiento (R² = 0,47) y a la fase
(0,29); PC2 (12,4 %) al fenotipo (0,73); PC3 (11,7 %) a la fase (0,57). El efecto del tratamiento es el eje
dominante, que es justamente lo que el experimento buscaba.

---

## E. Comparación con el estándar del área

### Lo que está al nivel de lo mejor que se publica

**El índice competitivo dual de Salmon es la decisión técnica más acertada del proyecto.** El protocolo
original del servicio mapeó en secuencia (primero al hospedero, luego al epífito con las lecturas no
concordantes), y eso deja que genes conservados entre dos algas rojas caigan en el epífito. Con el enfoque
competitivo cada lectura va al mejor alineamiento. Esto coincide con lo que recomienda la revisión
metodológica más reciente sobre dual RNA-seq en interacciones planta-parásito
([Refining dual RNA-seq mapping, bioRxiv 2024](https://www.biorxiv.org/content/10.1101/2024.07.28.605052.full.pdf)),
que compara justamente los enfoques secuencial y combinado y concluye a favor del combinado.

**El genoma del hospedero como señuelo (decoy)** es la práctica recomendada por los autores de Salmon desde
2020 y evita falsos positivos por lecturas genómicas e intrónicas. Está bien implementado: 4–16 % de las
lecturas se capturan como señuelo.

**Separar rRNA antes de cuantificar** con RiboDetector, usando después la fracción ribosomal para la taxonomía
y la no ribosomal para la expresión, es elegante y correcto. Evita el problema de que el genoma enmascarado no
contiene rDNA.

**Usar core_nt en vez de la base Standard** para la fracción mRNA está bien razonado: Standard no tiene genomas
de algas, así que las lecturas del hospedero ausentes de la referencia se clasificaban como cianobacterias. El
cambio es la decisión correcta y está documentada.

**ANCOM-BC2 y la distancia de Aitchison** son el estándar actual para abundancia diferencial en datos
composicionales, por encima de los métodos basados en rarefacción.

### Donde el proyecto se queda corto respecto al estándar

1. **No se incluyeron los genomas de organelos en el índice de Salmon.** En algas rojas el plastidio aporta una
   fracción grande del ARN. Está documentado como desviación consciente, pero es la causa probable de que el
   43–50 % de las lecturas quede sin clasificar. Sigue siendo la mejora más rentable que queda pendiente.
2. **Un índice de solo CDS, sin UTR ni ARN no codificante**, limita la profundidad efectiva (punto C5). Lo
   habitual hoy es cuantificar sobre el transcriptoma completo anotado, o alinear al genoma con STAR y contar
   con featureCounts como comprobación cruzada.
3. **Falta una validación independiente.** Ningún gen se ha confirmado por RT-qPCR. Para un manuscrito con
   conclusiones sobre la vía ROS, validar 5–8 genes de `ROS_scavenging` es prácticamente obligatorio.
4. **No hay números de acceso.** Los datos deben depositarse en SRA/ENA antes de enviar.
5. **El tamaño muestral es el mínimo viable.** n = 3 por celda (y n = 2 en una) es lo habitual en el área pero
   deja la familia C sin potencia; conviene presentar los resultados negativos de C como "sin potencia para
   detectar" y no como "no hay interacción".

### El paper del grupo

Encontré el trabajo previo que probablemente mencionas:

**Usandizaga, S. et al. (2023). "Contrasting response of *Gracilaria chilensis* (Gracilariales, Rhodophyta)
life cycle stages to epiphyte infection". *Journal of Applied Phycology*. DOI 10.1007/s10811-023-02998-x.**
Copia en el sitio del núcleo MASH: <https://mileniomash.cl/wp-content/uploads/2023/06/Usandizaga-et-al-2023-Contrating-response-of-Gracilaria-life-cycle-stages-to-epiphyte-infection.pdf>

**No pude leer su contenido.** El PDF se descarga pero este servidor no tiene `poppler`/`pdftotext` para
extraer el texto, y la página de Springer exige autenticación. De los resultados de búsqueda solo pude
confirmar que compara las fases del ciclo de vida frente a la infección por *Acrochaetium* y que encuentra que
las hembras tienen un porcentaje de germinación de esporas significativamente menor que las otras fases.

Esto importa para la auditoría por una razón concreta: **el diseño estadístico del manuscrito nuevo se declara
idéntico al de la química de ese trabajo** (familias de contrastes, Holm), así que necesito ver su sección de
estadística para confirmar que de verdad coinciden, y sobre todo para resolver la pregunta A3 sobre si las
cepas se parten entre control e infectado. Si me pasas el PDF a una carpeta del proyecto, o pegas las secciones
de Métodos y Estadística, lo comparo línea por línea.

El marco conceptual viene además de dos trabajos anteriores del mismo grupo, que son los que justifican los
conjuntos de genes curados:
- [Up-regulation of lipoxygenase, phospholipase and oxylipin production in the induced chemical defense of *G. chilensis* against epiphytes (2011)](https://www.researchgate.net/publication/51217165_Up-Regulation_of_Lipoxygenase_Phospholipase_and_Oxylipin-Production_in_the_Induced_Chemical_Defense_of_the_Red_Alga_Gracilaria_chilensis_against_Epiphytes)
- [Phospholipases and galactolipases trigger oxylipin-mediated wound-activated defence in *G. chilensis* against epiphytes](https://www.researchgate.net/publication/7293607_Phospholipases_and_Galactolipases_Trigger_Oxylipin-Mediated_Wound-Activated_Defence_in_the_Red_Alga_Gracilaria_chilensis_against_Epiphytes)

Conviene notar que el conjunto `Oxylipin_lipid`, que es el que conecta directamente con esas dos publicaciones,
tiene 13 genes y **solo sale significativo en A_T_R (NES = +1,64, p = 0,022) y no sobrevive a Holm
(p = 0,134)**. Es decir, la vía de oxilipinas que el grupo describió a nivel enzimático no se refleja en una
inducción transcripcional detectable. Eso es un resultado en sí mismo y merece discusión explícita, porque es
contraintuitivo respecto a los antecedentes del propio grupo. Dos explicaciones posibles: la regulación es
postraduccional, o el tiempo de muestreo fue posterior al pico de inducción. Para distinguirlas hace falta el
dato que todavía falta: **cuánto duró la coincubación antes de tomar las muestras**.

---

## F. Qué recomiendo hacer, en orden

1. **Preguntar a Sara si control e infectado comparten aislado** (A3). Condiciona el modelo estadístico y es
   la única pregunta que puede cambiar los números de todos los contrastes.
2. **Pedir el tiempo de incubación y el protocolo de librería** (poli-A o depleción ribosomal). Sin lo segundo,
   la fracción mRNA del microbioma no es interpretable; sin lo primero, no se puede discutir la ausencia de
   inducción de oxilipinas.
3. **Reescribir las dos afirmaciones de A1 y A2** antes de que entren en un borrador.
4. **Re-curar `Phenolic_biosyn`, `Halogenation` e `Immune_recept`**, o retirarlos del reporte (B1).
5. **Repetir el PERMANOVA del microbioma** con `by = "margin"`, filtro de prevalencia estricto y submuestreo de
   control (B4, B5).
6. **Conseguir `data/chemistry.csv`** para correr R24, que es lo que une el transcriptoma con el fenotipo
   oxidativo y el eje central del manuscrito.
7. **Planificar la validación por RT-qPCR** de 5–8 genes de `ROS_scavenging`.
8. **Depositar los datos** y obtener los números de acceso.

---

*Auditoría ejecutada el 15 de diciembre de 2026 sobre el estado del proyecto en esa fecha. Todos los trabajos
de verificación se corrieron en Slurm, nodo n001. Ningún script de análisis fue modificado.*
