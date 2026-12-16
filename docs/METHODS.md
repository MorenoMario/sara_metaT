# Methods — metatranscriptome section (draft)

> Draft for the manuscript, written from the scripts and the values actually obtained. Items in **[brackets]** still need information from the authors or results that are still running. Section numbering follows the MS (§2.6). Keep this file in sync with `docs/ANALYSIS_LOG.md`.
>
> Pending inputs: library preparation (poly(A) selection or rRNA depletion), RNA extraction kit and incubation time, extraction batch of male samples 103–108, sex of the M9 reference, accession numbers. Pending results: integration with physiological variables (R24).

---

### 2.6 Metatranscriptome sequencing and analysis

#### 2.6.1 RNA sequencing

Total RNA was extracted from 35 thalli, comprising three biological replicates per combination of life-cycle phase (female gametophyte, male gametophyte, tetrasporophyte), phenotype (sensitive, resistant) and treatment (control, inoculated with *A. humile*), except for sensitive male controls (n = 2). RNA integrity was assessed on a Fragment Analyzer (RNA Quality Number, RQN). The third sensitive male control (sample 63) was not sequenced because its RNA was degraded (RQN 1.4; 25S/18S ratio 0). Loading failed for two samples (72 and 73), which therefore lack an RQN value. Libraries were prepared with **[kit; poly(A) selection / rRNA depletion]** and sequenced at the Integrated Microbiome Resource (IMR, Dalhousie University) on an Illumina NextSeq 2000 (2 × 151 bp, single flow cell). Sequencing yielded 660,330,220 read pairs in total (**[mean ± SD]** per library).

#### 2.6.2 Read processing

Raw reads were trimmed with fastp v1.3.3 (Chen et al., 2018). Trimming removed paired-end adapters (auto-detected; the TruSeq adapter was present in 15.5–58.9% of reads, median 31.5%) and poly-G tails. Reads were also trimmed from the 3′ end with a sliding window of mean Phred quality 20, and reads shorter than 50 nt after trimming were discarded. Read quality before and after trimming was summarised with FastQC v0.12.1 and MultiQC v1.33 (Ewels et al., 2016). Trimming retained 63.7–92.8% of read pairs (median 88.0%). The proportion of bases with Phred ≥ 30 increased from a median of 90.4% to 97.1%, and no reads were discarded for low quality or excess of ambiguous bases. Ribosomal reads were then separated from non-ribosomal reads with RiboDetector v0.3.1 (Deng et al., 2022). Ribosomal reads accounted for 9.8–55.4% of trimmed read pairs (median 18.8%).

For transparency, the sequencing provider's preliminary screen was also inspected. In that screen, untrimmed reads were aligned end-to-end with Bowtie2 v2.2.3 (Langmead & Salzberg, 2012) to the host genome, and the read pairs that did not align concordantly were then aligned to the epiphyte transcriptome. For 33 of 35 samples, the reads entering the epiphyte alignment matched exactly the reads that were not concordantly aligned to the host. For two samples (87 and 103), the epiphyte alignments combined mate files from different libraries. Counts from that screen were therefore not used, and all quantities reported here derive from the pipeline described below.

#### 2.6.3 Competitive quantification of host and epiphyte transcripts

Non-ribosomal reads were quantified with Salmon v1.10.3 (Patro et al., 2017) in selective-alignment mode against a combined index (k = 31). The index contained the 8,042 coding sequences predicted for the *G. chilensis* M9 genome **[reference]** and the 44,623 open reading frames of the *A. humile* transcriptome **[reference]**. The *G. chilensis* genome assembly (138 contigs) was included as a decoy (Srivastava et al., 2020), so that reads originating from unannotated host loci were not forced onto host or epiphyte transcripts. **[Organellar genomes were not included / were included as separate targets — update after the diagnostic in ANALYSIS_LOG.md.]** Because host and epiphyte targets were indexed together, each read was assigned competitively to the organism whose sequence it matched best. Library type was inferred automatically (inward, stranded, read 1 antisense). Quantification used sequence- and GC-bias correction and 30 Gibbs samples. Of the non-ribosomal read pairs, 5.9–22.4% were assigned to transcripts. **[Report the fraction assigned to the decoy and the fraction unassigned, and their taxonomic composition.]** Transcript abundances were summarised to gene level with tximport v1.38.2 (Soneson et al., 2015) and split by organism.

*Acrochaetium humile* reads were also detected at low levels in uninoculated controls, consistent with cross-mapping between conserved red-algal genes. To separate true epiphyte signal from this background, an *A. humile* gene was classified as epiphyte-specific when its maximum abundance across all control libraries was below 0.5 counts per million (CPM) and its mean abundance across inoculated libraries was at least 1 CPM. CPM was computed relative to the total number of reads assigned to host and epiphyte.

#### 2.6.4 RNA integrity

RQN was lower in inoculated than in control samples of female gametophytes and tetrasporophytes (3.0–4.3 vs 4.7–7.4). RNA degradation could therefore be confounded with treatment. Transcript integrity was quantified directly from the sequencing data as the transcript integrity number (TIN; Wang et al., 2016), computed with RSeQC v5.0.4 on host-aligned reads over the *G. chilensis* gene models. Gene models were converted to BED12 format with AGAT. The median TIN per sample (range 82–95) was used as a covariate in a sensitivity analysis (§2.6.5). TIN also provided an integrity measure for the two samples without RQN.

#### 2.6.5 Differential expression of the host

Host gene counts were analysed with DESeq2 v1.50.2 (Love et al., 2014) in R v4.5.3. Genes with at least 10 reads in at least three samples were retained. To mirror the statistical framework applied to the oxidative indicators, counts were modelled with a cell-means design (∼ 0 + group) in which each of the 12 phase × phenotype × treatment combinations was a separate group. Planned comparisons were then extracted as linear contrasts and organised into three families:

- **Family A, effect of inoculation:** inoculated vs control within each phase × phenotype combination (six contrasts).
- **Family B, effect of phenotype:** sensitive vs resistant within each phase × treatment combination (six contrasts).
- **Family C, phenotype-dependent response:** the difference between the inoculation responses of sensitive and resistant strains within each phase (three contrasts).

For each contrast, genes were considered differentially expressed at a Benjamini–Hochberg false discovery rate below 0.05, and log₂ fold changes were shrunk with the adaptive shrinkage estimator ashr (Stephens, 2017). Two global likelihood-ratio tests complemented the contrasts. The first identified genes with any treatment effect by comparing the full model with a reduced model containing only phase, phenotype and their interaction. The second, analogous to the three-way ANOVA term used for the oxidative indicators, tested the phase × phenotype × treatment interaction against a model containing all two-way interactions. To assess the influence of RNA integrity, all contrasts were re-estimated with the standardised median TIN as an additional covariate, and the overlap between differentially expressed gene sets with and without the covariate was reported.

#### 2.6.6 Functional annotation and gene-set analysis

Two protein sets were annotated: the 8,042 predicted proteins of the *G. chilensis* gene models, and the 44,623 TransDecoder open reading frames of the *A. humile* transcriptome, translated with seqkit v2.14.0. Three tools were used:

- **eggNOG-mapper v2.1.15** (Cantalapiedra et al., 2021) against the **eggNOG v5.0.2** database (Huerta-Cepas et al., 2019).
  - Search: DIAMOND v2.0.15 in more-sensitive mode (Buchfink et al., 2021), with the taxonomic scope restricted to Eukaryota.
  - Output: functional descriptions, COG categories, EC numbers, Gene Ontology (GO) terms, and KEGG orthologues and pathways.
- **InterProScan v5.78-109.0** (Jones et al., 2014), run with the **Pfam v38.2** member database only (Mistry et al., 2021).
- **run_dbcan v5.2.9** (Zheng et al., 2023) for carbohydrate-active enzymes.
  - It combined three methods: HMMER searches against the dbCAN HMM and dbCAN-sub databases, and a DIAMOND search against CAZy (Drula et al., 2022). All three databases were those distributed with dbCAN 5.2.9.
  - A CAZyme family was assigned only when at least two of the three methods agreed.

GO term names were retrieved from GO.db v3.22.0 (Gene Ontology release of 2025-07-22). KEGG pathway names were retrieved from the KEGG REST API with KEGGREST v1.50.0 (accessed 2026-12-14). Pathway membership itself came from the KEGG data bundled with eggNOG v5.0.2.

Annotation coverage was as follows:

| Annotation | *G. chilensis* (of 8,042) | *A. humile* (of 44,623) |
|---|---|---|
| eggNOG orthologue | 4,749 | 18,947 |
| Pfam domain | 5,348 | 19,511 |
| GO term | 3,148 | 12,468 |
| KEGG orthologue | 3,665 | 14,395 |
| KEGG pathway | 2,611 | 10,556 |
| CAZyme (≥ 2 methods) | 171 | 328 |

Gene sets relevant to the oxidative response were curated from Pfam domains, covering:

- ROS production: NADPH oxidase domains.
- ROS scavenging: superoxide dismutases, catalase, peroxidases, peroxiredoxins, thioredoxins, glutaredoxins and glutathione S-transferases.
- Oxylipin and lipid metabolism: lipoxygenase, PLAT, patatin-like phospholipase, phospholipases C and D.
- Phenolic biosynthesis: DAHP synthase, shikimate kinase, phenylalanine/histidine ammonia-lyase, type III polyketide synthases and O-methyltransferases.
- Halogenation: PAP2 domain, which includes vanadium-dependent haloperoxidases.
- Putative immune receptors: NB-ARC, leucine-rich repeats and protein kinases.
- Molecular chaperones: HSP20, HSP70 and HSP90.
- Alternative oxidase.

Sets with fewer than three member genes were not tested. **[Pfam accessions per set: Table S_, generated from `results/23_genesets/curated_sets_members.tsv`.]**

Gene Ontology terms (10–500 genes) and KEGG pathways (5–500 genes) transferred by eggNOG-mapper provided an unbiased complement. Enrichment was tested with fgsea v1.36.2 (multilevel algorithm; Korotkevich et al., 2021) using the DESeq2 Wald statistic of each contrast as the ranking metric, with sets of 3 to 500 genes. For the curated sets, p-values were adjusted with Holm's method within each contrast family (six contrasts for families A and B, three for family C), following the correction applied to the physiological variables.

#### 2.6.7 Epiphyte load and epiphyte gene expression

Epiphyte load in inoculated thalli was defined as the proportion of non-ribosomal reads assigned to epiphyte-specific *A. humile* genes. It was modelled with a quasi-binomial generalised linear model including phase, phenotype and their interaction. Sensitive and resistant strains were compared within each phase with estimated marginal means (emmeans v2.0.5), using Holm-adjusted p-values. Expression of epiphyte-specific genes across host phase × phenotype combinations was analysed with DESeq2 as described in §2.6.5.

#### 2.6.8 Associated microbiota

Ribosomal reads were classified with Kraken2 v2.1.3 (Wood et al., 2019; confidence threshold 0.1) against a database built from the SILVA SSU Ref NR99 release 138.1 (Quast et al., 2013). Genus-level abundances were re-estimated with Bracken v2.9 (Lu et al., 2017). Non-ribosomal reads that Salmon did not assign to any host or epiphyte target were classified against the Kraken2 core_nt database (NCBI core nucleotide, September 2024 release; confidence threshold 0.1), with genus-level re-estimation by Bracken. core_nt was preferred over the Kraken2 standard database because it contains algal nuclear and organellar sequences: in a pilot of 200,000 unassigned read pairs from each of three control samples, 7–30% of classified reads were assigned to *Agarophyton chilense* (the current name of *G. chilensis*) and none to Cyanobacteria, indicating that host transcripts absent from the reference (largely organellar) are correctly recognised rather than misassigned to bacteria. Community analyses were restricted to genera within Bacteria and Archaea, excluding chloroplast and mitochondrial lineages (identified from the full taxonomic path of each genus in the Kraken2 report); this removed host, epiphyte, organellar, human and other eukaryotic assignments. Genera detected in fewer than three samples were discarded. Alpha diversity was summarised with the Shannon index. Community composition was compared using Aitchison distances, i.e. Euclidean distances between centred log-ratio-transformed counts with a pseudocount of 0.5 (Aitchison, 1986). Differences were tested by permutational multivariate analysis of variance (PERMANOVA; Anderson, 2001) with phase, phenotype, treatment and their interactions (adonis2, sequential terms, 9,999 permutations; vegan v2.7-5). Homogeneity of multivariate dispersion among groups was checked with betadisper. Genera differing in abundance between inoculated and control thalli were identified within each phenotype with ANCOM-BC2 v2.14.0 (Lin & Peddada, 2024; run with the microbiome v1.32.0 and phyloseq v1.54.2 packages), adjusting for phase, with a prevalence cut-off of 10% and Benjamini–Hochberg correction.

#### 2.6.9 Computation and code availability

All analyses were run on a Slurm-managed computing cluster. Scripts, software versions and a dated record of every analysis step are available at **[GitHub URL]** (README.md, docs/ANALYSIS_LOG.md). Raw reads have been deposited in **[SRA/ENA, BioProject ____]**.

---

#### Design limitations to state in the Discussion

These are not part of Methods, but reviewers will look for them:

1. **Phenotype is confounded with geographic origin.** All resistant strains come from Caleta Lenga and all sensitive strains from Niebla/Corral, so S vs R effects cannot be separated from population effects.
2. **RQN differs systematically with treatment** in female gametophytes and tetrasporophytes. This is addressed with the TIN sensitivity analysis.
3. **Male libraries (samples 103–108) may form a separate extraction or library batch.** They show higher adapter content (shorter inserts) despite high RQN.
4. **Organellar genomes are absent from the host reference.** Host organellar reads remain in the unassigned fraction; they are recognised as *Agarophyton* by core_nt and removed before microbiota analyses.
5. **Replication is small:** n = 3 per group, n = 2 for sensitive male controls.
6. **Low RQN of inoculated samples does not translate into lower TIN** (TIN 85–95 vs 82–93 in controls), suggesting that the FragmentAnalyzer profile is affected by epiphyte/bacterial rRNA rather than host mRNA degradation. Contrasts F‑R and M‑R are nonetheless sensitive to TIN adjustment and should be reported with this caveat.
7. **The rRNA-based community profile is dominated by implausible genera** (*Klebsiella*, ~30–35% of bacterial SSU reads; *Endomicrobium*) that are absent from the active (mRNA) fraction, suggesting reagent contamination or misassignment; the mRNA-based profile is therefore treated as primary.

---

#### References to add

Aitchison 1986; Anderson 2001 (*Austral Ecol* 26:32); Benjamini & Hochberg 1995 (*JRSS B* 57:289); Buchfink et al. 2021 (*Nat Methods* 18:366); Cantalapiedra et al. 2021 (*Mol Biol Evol* 38:5825); Chen et al. 2018 (*Bioinformatics* 34:i884); Deng et al. 2022 (*Nucleic Acids Res* 50:e60); Drula et al. 2022 (*Nucleic Acids Res* 50:D571); Ewels et al. 2016 (*Bioinformatics* 32:3047); Holm 1979 (*Scand J Stat* 6:65); Huerta-Cepas et al. 2019 (*Nucleic Acids Res* 47:D309); Jones et al. 2014 (*Bioinformatics* 30:1236); Korotkevich et al. 2021 (*bioRxiv* 060012); Langmead & Salzberg 2012 (*Nat Methods* 9:357); Lin & Peddada 2024 (*Nat Methods* 21:83); Love et al. 2014 (*Genome Biol* 15:550); Lu et al. 2017 (*PeerJ Comput Sci* 3:e104); Mistry et al. 2021 (*Nucleic Acids Res* 49:D412); Patro et al. 2017 (*Nat Methods* 14:417); Quast et al. 2013 (*Nucleic Acids Res* 41:D590); Soneson et al. 2015 (*F1000Research* 4:1521); Srivastava et al. 2020 (*Genome Biol* 21:239); Stephens 2017 (*Biostatistics* 18:275); Wang et al. 2016 (*BMC Bioinformatics* 17:58); Wood et al. 2019 (*Genome Biol* 20:257); Zheng et al. 2023 (*Nucleic Acids Res* 51:W115). **Verify all citation details before submission.**
