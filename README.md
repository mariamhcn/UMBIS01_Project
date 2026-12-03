# UMBIS01 - Single-nucleus transcriptomics of schizophrenia and bipolar disorder

**Shared and distinct molecular alterations in the human dorsolateral prefrontal cortex: from cellular composition to gene expression, pathways, intercellular communication and transcriptomic ageing.**

## 1. Scientific question

Schizophrenia (SCZ) and bipolar disorder (BD) share genetic and molecular features, but whether their transcriptional alterations involve the same cellular populations and biological mechanisms remains unresolved. The PsychAD atlas provides a cell-resolved framework for investigating this question in the human brain [1–3].

**Do SCZ and BD share cell-type-specific molecular alterations in the human prefrontal cortex, and could these alterations be associated with changes in neuronal–glial communication and ageing-related transcriptional profiles?**

Three hypotheses guide the project:

| Hypothesis | Biological question | Analysis |
|---|---|---|
| H1 | Do distinct gene-expression signatures converge on shared biological functions ? | Q2–Q3 |
| H2 | Do SCZ and BD show shared and distinct alterations in inferred intercellular signaling ? | Q4 |
| H3 | Do disease-associated transcriptional profiles resemble ageing, and is their rate of age-associated change increased ? | Q5 |

Q1 establishes the cellular composition context without restricting subsequent analyses to populations with significant proportion changes.

## 2. Dataset and preprocessing

- **Source :** [PsychAD — CZ CELLxGENE collection](https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f).
- **Cohort :** Human Brain Collection Core (HBCC), human dorsolateral prefrontal cortex (DLPFC), post-mortem single-nucleus RNA sequencing (snRNA-seq).
- **Selection :** adults aged at least 20 years, with the diagnostic and clinical eligibility criteria documented in the preprocessing notebook.

| Diagnosis | Donors |
|---|---:|
| Control | 121 |
| SCZ | 49 |
| BD | 54 |
| **Total** | **224** |

The selected cohort contains **1 123 085 nuclei** and **27 annotated cell subclasses**. The original atlas annotations were retained; an independent clustering and marker-based annotation check yielded 29 clusters, an adjusted Rand index of 0.70 and 92% nucleus-level label agreement. The source data were already quality-filtered by the atlas authors.

Preprocessing generates full-cohort counts and two complementary expression representations:

| Representation | Dimensions and role |
|---|---|
| Full nucleus counts per donor and subclass | All selected nuclei, donor-level composition (Q1) |
| Pseudobulk raw counts | 34 176 genes x 6 048 possible donor–subclass profiles (4 116 with at least 20 nuclei before Q2 subclass eligibility filtering). Donor-level expression and ageing analyses (Q2, Q5) |
| Normalized Seurat object | 44,588 nuclei, at most 200 per donor. Visualization, annotation checks and communication inference (Q4) |

Age, sex and genetic ancestry are considered in donor-level models. Genetic ancestry is strongly imbalanced across diagnoses, adjustment reduces but cannot eliminate this potential confounding.

## 3. Analysis workflow

The notebooks contain the scientific rationale, executable R code, visualizations, interpretation and references. Download rendered HTML reports and open them locally in a browser if GitHub displays their source instead of the rendered page.

| Step | Notebook source | Methods |
|---|---|---|
| Preprocessing | [01_preprocessing.qmd](02_CODE/01_preprocessing.qmd) | HDF5 input, QC, Seurat, PCA/UMAP, clustering, pseudobulk aggregation |
| Q1 — Composition | [02_Q1_composition.qmd](02_CODE/02_Q1_composition.qmd) | Donor-level proportions, propeller/limma, sensitivity analyses |
| Q2 — Differential expression | [03_Q2_differential_expression.qmd](02_CODE/03_Q2_differential_expression.qmd) | DESeq2, named genes, cross-disorder concordance and direct contrast |
| Q3 — Functional enrichment | [04_Q3_pathway_enrichment.qmd](02_CODE/04_Q3_pathway_enrichment.qmd) | ORA, GSEA, GO Biological Process, Hallmark, Reactome, SynGO, leading-edge overlap |
| Q4 — Cell–cell communication | [05_Q4_cell_communication.qmd](02_CODE/05_Q4_cell_communication.qmd) | CellChat, NeuronChat, balanced donor-aware nucleus sampling, NeuronChat subsampling sensitivity |
| Q5 — Transcriptomic ageing | [06_Q5_transcriptomic_aging.qmd](02_CODE/06_Q5_transcriptomic_aging.qmd) | Ageing signatures, donor-level offset and slope models, age–disease gene concordance |

```mermaid
flowchart TD
    P[PsychAD HBCC preprocessing] --> C[Donor-level nucleus counts]
    P --> B[Raw pseudobulk counts]
    P --> S[Normalized sampled Seurat object]
    C --> Q1[Q1 : composition]
    B --> Q2[Q2 : differential expression]
    Q2 --> Q3[Q3 : functional enrichment]
    S --> Q4[Q4 : communication inference]
    Q4 --> QS[NeuronChat: subsampling sensitivity]
    B --> Q5[Q5 : transcriptomic ageing]
    Q2 --> Q5
    Q1 --> I[Integrated biological interpretation]
    Q3 --> I
    Q4 --> I
    QS --> I
    Q5 --> I
```

## 4. Main findings

### Q1 - Cell-type composition

Donor-level proportion tests with adjustment for age, sex and ancestry revealed few detectable composition differences [4-6].

- Microglia had a lower relative proportion in SCZ (FDR = 0.020) and BD (FDR = 0.037), with stronger sensitivity-analysis support in SCZ.
- Oligodendrocytes had a lower relative proportion in BD (FDR = 0.037), but this result was sensitive to ancestry and dissection-related considerations.
- No significant direct SCZ–BD composition difference was detected. The predicted increase in deep-layer excitatory neuron proportions was not reproduced in HBCC.

These are relative abundance differences, not evidence of absolute cell loss.

### Q2 - Cell-type-specific differential expression

DESeq2 was fitted independently in each eligible subclass using raw donor-level pseudobulk counts, adjusting for age, sex and genetic ancestry [4,7–9]. After filtering, **4 042 profiles across 23 subclasses** were retained. Three diagnostic contrasts per subclass produced **69 comparisons and 2 218 101 gene-level records**. Significance was defined as FDR < 0.05 within each subclass and contrast.

| Contrast | Significant gene–subclass events | Higher expression | Lower expression |
|---|---:|---:|---:|
| SCZ vs Control | 10,458 | 5,578 | 4,880 |
| BD vs Control | 5,468 | 4,429 | 1,039 |
| SCZ vs BD | 464 | 207 | 257 |

These totals count gene–subclass events, not unique genes across all populations.

- `EN_L2_3_IT` excitatory neurons showed the most DEGs in SCZ (2 455); astrocytes showed the most in BD (1 103, including 893 with higher expression).
- Concordant shared DEGs were particularly represented in `EN_L2_3_IT` (192), astrocytes (183), pericytes (144) and microglia (74). Microglia exhibited the highest cross-disorder genome-wide effect-size correlation (Spearman ρ = 0.535).
- Molecular examples include **PELI2, SLC26A11, BCYRN1 and PRDX6** among the highlighted expression changes, **ARID5A** illustrates concordant disease-associated expression, while **MYL10** and **IGF2BP1** illustrate direct diagnostic differences in `EN_L2_3_IT` [10-12]. That subclass also had the most direct SCZ-BD DEGs (164).

Gene-level convergence is partial and heterogeneous. A gene significant in only one case–control comparison is not necessarily different between diseases; the direct contrast is needed to support that claim.

### Q3 - Functional convergence and synaptic divergence

ORA on significant genes and GSEA on the full signed Wald-statistic rankings were applied to GO, Hallmark, Reactome and SynGO collections [13-20]. The following findings are documented in the Q3 notebook's interpretation and conclusion :

- Shared inflammatory and stress-associated programs include interferon responses, IL6/STAT3 and TNFA signaling, hypoxia and mTORC1 signaling, particularly in astrocytes, microglia, OPCs and pericytes.
- Hallmark pathway profiles correlate more strongly between diseases in these glial and vascular subclasses (ρ = 0.67-0.83) than in neurons (ρ = 0.04-0.51). Pathway concordance exceeds gene-level concordance in 18 of 23 subclasses.
- The median Jaccard overlap of significant genes is approximately 0.05, compared with approximately 0.4 for leading-edge genes driving shared pathways (chance benchmark ≈ 0.2). The notebook reports greater-than-expected overlap in 20 of 23 subclasses, overlapping gene sets limit the independence of this exploratory test.
- SynGO reveals heterogeneous synaptic signatures : upward shifts in upper-layer excitatory neurons and interneurons in SCZ, downward shifts in deep-layer neurons in SCZ and in several layer 3–5 neuronal and interneuron populations in BD. Several differences are supported by the direct disease comparison.
- Approximately 60% of the functions identified by ORA are also identified by GSEA, providing complementary evidence from thresholded and ranked-gene approaches.

**H1 is partially supported :** functional convergence is strongest in glial and vascular populations, while neuronal and synaptic programs are more heterogeneous.

### Q4 - Inferred cell–cell communication

CellChat and NeuronChat were applied to the same primary balanced sample of **5 100 nuclei**: 100 nuclei per diagnosis and eligible subclass, across **17 subclasses** retained from 27 using a minimum of 100 nuclei and 20 donors per diagnosis. Sampling is donor-aware (seed 28), and each framework uses 100 permutations [21–23]. The following table describes the primary subsample.

| Network measure | Control | SCZ | BD |
|---|---:|---:|---:|
| CellChat ligand–receptor links | 25 104 | 24 025 | 22 152 |
| CellChat active directed pairs | 289 | 289 | 289 |
| CellChat detected pathways | 94 | 92 | 90 |
| NeuronChat active directed pairs | 220 | 222 | 219 |
| NeuronChat total inferred weight | 228.211 | 189.491 | 174.767 |
| GABA-associated active pairs | 75 | 45 | 30 |
| GABA-associated weight | 8.761 | 4.061 | 2.209 |
| Glutamate-associated active pairs | 90 | 90 | 90 |
| Glutamate-associated weight | 36.456 | 30.705 | 28.312 |

**CellChat:** all subclass-level directed pairs remain connected, including within-subclass interactions, despite a reduced repertoire of predicted molecular links. OPCs are involved in eight of the ten largest neuronal–glial weight differences. NRXN, ADGRL, PTPR and NRG are among the prioritized signaling mechanisms. Reduced inferred **LRFN5–PTPRD**, **NRXN1–CLSTN2** and **NRG1–ERBB4** communication contrasts with selected increases such as **NRXN3–CLSTN2** and **FLRT2–UNC5C**, indicating molecular heterogeneity. The known roles of neurexins and PTPRD in cellular recognition and synaptic organization provide biological context [26,27].

**NeuronChat (primary subsample):** total inferred neural communication weight decreases by 17.0% in SCZ and 23.4% in BD relative to controls. GABA-associated weight decreases by 53.6% and 74.8%, respectively, while glutamate-associated weight decreases by 15.8% and 22.3%. GABA-associated networks also have fewer active pairs, whereas the number of glutamate-associated pairs is unchanged.

**Sensitivity to nucleus subsampling:** NeuronChat was repeated for three donor-aware subsamples (sampling seeds 28, 123 and 2026; fixed inference seed 28), retaining the same subclasses, nucleus counts and inference settings. Relative changes are calculated against the corresponding control network within each subsample.

| Signal | Diagnosis | Seed 28 (%) | Seed 123 (%) | Seed 2026 (%) | Median (%) | Reductions |
|---|---|---:|---:|---:|---:|---:|
| GABA | SCZ | −53.65 | −49.28 | −53.89 | −53.65 | 3/3 |
| GABA | BD | −74.79 | −46.20 | −41.97 | −46.20 | 3/3 |
| Glutamate | SCZ | −15.78 | +5.54 | +24.12 | +5.54 | 1/3 |
| Glutamate | BD | −22.30 | +11.85 | −3.25 | −3.25 | 2/3 |

Reduced inferred GABAergic communication is consistent in direction across the three subsamples in both disorders, with less variation in SCZ. The magnitude of the reduction and its ranking between diagnoses are not consistently reproduced; glutamatergic changes vary in both direction and magnitude. GABA-associated reductions therefore represent the most sampling-stable neurotransmitter-associated finding. Published studies of inhibitory-neuron transcripts provide biological context [24,25], without validating the inferred network changes.

The generated sensitivity figure (`Q4_F06_NeuronChat_sensitivity.png`) shows one point per subsample and a horizontal reference line at zero change. These are descriptive repetitions, not independent biological replicates.

**H2 receives exploratory support:** OPC-associated interactions and adhesion-related signaling are candidate mechanisms identified by CellChat, while reduced inferred GABAergic communication is directionally consistent across the three NeuronChat subsamples. Glutamatergic changes and the relative magnitude of GABAergic reductions between diagnoses are sampling-sensitive. CellChat robustness was not assessed. The two tools use the same underlying expression data; pooled-network differences are descriptive, not donor-level tests of disease effects or independent functional validation.

### Q5 - Ageing-like transcriptional profiles

Published ageing signatures were evaluated in donor-level pseudobulk profiles; only signatures associated with age in controls were used to construct subclass-specific composite scores. Age-adjusted diagnostic offsets and age-by-diagnosis interactions were examined separately, with gene-level concordance providing a complementary analysis [28–39].

- Age-associated composite scores were constructed for 13 of 23 subclasses. Several neuronal and glial populations show older-looking expression profiles in both disorders.
- Examples of apparent age-equivalent offsets (Fieller 95% confidence intervals, rounded):

| Subclass | SCZ | BD |
|---|---:|---:|
| EN_L2_3_IT | +14 years [9, 21] | +13 [7, 19] |
| EN_L3_5_IT_2 | +7 [2, 13] | +10 [5, 16] |
| OPC | +21 [10, 36] | +22 [12, 36] |

These estimates express a score shift relative to the control age association; they are not biological ages or individual predictions. Some other subclass estimates are too imprecise to interpret in years.

- No significant direct SCZ–BD difference in the composite score offset was found. No case–control age-by-diagnosis interaction was significant; an isolated direct SCZ–BD slope difference in `IN_PVALB_CHC` was not interpreted as evidence of faster ageing relative to controls.
- Age–disease gene-level correlations were positive in 45 of 46 subclass–disease comparisons, with permutation-based significance after adjustment in 10 subclasses for BD and 6 for SCZ. The notebook reports more overlap of significant age- and disease-associated genes than expected in 34 of 46 comparisons, with gene dependence limiting the interpretation of the enrichment test.

**H3 is partially supported :** several cell subclasses exhibit an ageing-like expression offset, but the analysis does not establish a faster rate of biological ageing. Cross-sectional data and limited representation of older donors constrain inference.

## 5. Integrated conclusion

The HBCC data support partially shared transcriptional alterations in SCZ and BD rather than a single common disease signature. Functional convergence is strongest in glial and vascular populations, whereas neuronal and synaptic programs show greater heterogeneity. OPC-associated signaling and adhesion-related molecular interactions emerge as exploratory candidates. Reduced inferred GABAergic communication is consistent across the three tested nucleus subsamples, whereas glutamatergic changes are sampling-sensitive. Several cell populations also exhibit ageing-like transcriptomic shifts.

The results distinguish cellular abundance, differential expression, pathway enrichment, predicted signaling and ageing-related expression. Their convergence generates biological hypotheses but does not demonstrate a causal relationship between these levels of analysis.

## 6. Repository organization

```text
UMBIS01_Project/
├── 01_DATA/
│   ├── raw/                     # Original HBCC data (local, large)
│   ├── processed/               # Derived inputs, including pseudobulk and Seurat
│   ├── genesets/                # Enrichment and ageing signature inputs
│   ├── markers/                 # Reference marker lists
│   └── README.md
├── 02_CODE/
│   ├── scripts/                 # Shared R functions and plotting utilities
│   ├── 01_preprocessing.qmd
│   ├── 02_Q1_composition.qmd
│   ├── 03_Q2_differential_expression.qmd
│   ├── 04_Q3_pathway_enrichment.qmd
│   ├── 05_Q4_cell_communication.qmd
│   └── 06_Q5_transcriptomic_aging.qmd
├── 03_RESULTS/                  # Derived tables and intermediate analysis objects
├── 04_FIGURES/                  # Exported figures organized by analysis
├── 05_DOCS/                     # Report and presentation materials
├── PsychAD_Project.Rproj
├── renv.lock
├── .gitignore
└── README.md
```

This describes the intended analysis layout, including local/generated directories. Large files and generated directories need not all be tracked in Git. The six QMD files listed above are the reference workflow; archived versions are not additional analysis steps.

## 7. Reproducing the analyses

### Environment and data

Install R, Quarto and the system libraries required by R packages. The repository's [renv.lock](renv.lock) records R 4.6.0 and Bioconductor 3.23, including GitHub revisions for CellChat and NeuronChat. Package versions are also recorded in notebook session outputs.

```bash
git clone https://github.com/mariamhcn/UMBIS01_Project.git
cd UMBIS01_Project
```

Open `PsychAD_Project.Rproj` in RStudio, or start R at the repository root. Restore the existing package environment rather than creating a new lockfile :

```r
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::restore()
renv::status()
```

Download the HBCC `.h5ad` input from the [CELLxGENE collection](https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f) and place it at `01_DATA/raw/HBCC_Cohort.h5ad` (the preprocessing notebook also includes a download step). Keep the original data unchanged. Ensure the gene-set and marker inputs are available; see [data directory documentation](01_DATA/README.md).

Large raw and processed data, the full DE export and communication-network RDS files may be absent from GitHub. They must be generated locally or obtained through an authorized data-sharing mechanism. Do not publish donor-level sensitive information. Adequate disk space, memory and computing time are required; `renv` does not install Quarto or supply data or system libraries.

### Full workflow

Run in the following order from `02_CODE/`, since several notebooks use paths relative to that directory. Use a fresh project copy or regenerate dependent intermediates whenever input data or parameters change; preprocessing reuses existing generated objects and Q3/Q5 include cached computations.

```bash
cd 02_CODE
quarto render 01_preprocessing.qmd --to html
quarto render 02_Q1_composition.qmd --to html
quarto render 03_Q2_differential_expression.qmd --to html -P recompute_de:true
quarto render 04_Q3_pathway_enrichment.qmd --to html
quarto render 05_Q4_cell_communication.qmd --to html -P recompute_cellchat:true -P recompute_neuronchat:true -P recompute_sensitivity:true
quarto render 06_Q5_transcriptomic_aging.qmd --to html
```

Key generated inputs and dependencies:

| File (relative to project root) | Producer → consumer |
|---|---|
| `01_DATA/processed/donor_classification.rds` | Preprocessing → Q1 |
| `01_DATA/processed/nuclei_donor_x_subclass.csv` | Preprocessing → Q1 |
| `01_DATA/processed/pseudobulk_HBCC_224donors.rds` | Preprocessing → Q2, Q5 |
| `01_DATA/processed/seurat_object_HBCC_224donors.rds` | Preprocessing → Q4 |
| `01_DATA/processed/de_results_all.csv` | Q2 → Q3, Q5 |
| `03_RESULTS/Q4_cell_communication/CellChat_{Control,SCZ,BD}.rds` | Q4, CellChat inference → downstream Q4 analyses |
| `03_RESULTS/Q4_cell_communication/NeuronChat_{Control,SCZ,BD}.rds` | Q4, NeuronChat inference → downstream Q4 analyses |
| `03_RESULTS/Q4_cell_communication/Q4_NeuronChat_subsampling.rds` | Q4, nine NeuronChat sensitivity inferences → sensitivity table and figure |
| `03_RESULTS/Q4_cell_communication/Q4_NeuronChat_subsampling.csv` | Q4, exported relative sensitivity results |
| `04_FIGURES/Q4_cell_communication/Q4_F06_NeuronChat_sensitivity.png` | Q4, sensitivity figure |

Q2 retains the full gene-level statistics (including non-significant results) for downstream ranking and comparison. Its full mode validates a new calculation against the canonical export when that export already exists; intentional changes to the analysis require explicit regeneration of dependent results.

### Faster rendering of existing analyses

Only use these commands if the saved results were produced with the same inputs, sampling, parameters and compatible package versions:

```bash
quarto render 03_Q2_differential_expression.qmd --to html -P recompute_de:false
quarto render 05_Q4_cell_communication.qmd --to html -P recompute_cellchat:false -P recompute_neuronchat:false -P recompute_sensitivity:false
```

The fast modes regenerate downstream tables and figures rather than refitting every model. Q2 requires the canonical DE export; Q4 requires the three saved CellChat networks, the three saved NeuronChat networks and the sensitivity RDS file. Q4 still loads the Seurat input and prepares the primary expression matrices, even in fast mode. Network and sensitivity validation checks do not establish complete inference provenance. If the input, sampling, inference settings or relevant package versions change, regenerate the corresponding results. The three Q4 recomputation parameters can be set independently; for example, to calculate only the sensitivity analysis using compatible primary networks:

```bash
quarto render 05_Q4_cell_communication.qmd --to html -P recompute_cellchat:false -P recompute_neuronchat:false -P recompute_sensitivity:true
```

The sensitivity analysis runs nine NeuronChat inferences sequentially (three diagnoses × three seeds), with temporary sparse expression inputs and memory released between inferences. It does not repeat CellChat.

## 8. Limitations and interpretation

- **Observational cohort:** post-mortem, cross-sectional measurements cannot establish causal disease mechanisms. Genetic ancestry, treatment history and other clinical/technical covariates may confound diagnostic associations.
- **Statistical replication:** donor-level analyses avoid treating individual nuclei as independent biological replicates. Unequal donor representation, sparse subclasses, shared controls and within-analysis multiple-testing scopes limit comparisons across analyses.
- **Functional enrichment:** overlapping gene sets and correlated genes reduce the independence of enrichment and overlap tests. Enriched pathways are not direct measurements of pathway activity.
- **Communication inference:** balanced subsampling limits overrepresentation but does not remove donor heterogeneity. CellChat/NeuronChat weights are model-specific predictions, not measurements of functional connectivity. Three NeuronChat subsamples support the direction of GABAergic reductions but reveal glutamatergic and diagnosis-ranking sensitivity; CellChat sampling robustness remains untested. Donor-level validation and experimental measurements are needed.
- **Ageing:** age-equivalent expression offsets do not establish accelerated ageing; a non-significant slope difference is not proof of equal ageing rates. Limited older-donor representation and possible confounders constrain statistical power.

## 9. Individual contributions

| Contributor | Primary analysis responsibilities |
|---|---|
| Myriam S. | Donor selection, preprocessing and Q1 composition |
| Mariam H. | Q2 differential expression and Q4 communication |
| Ann-Solène A. | Q3 functional enrichment and Q5 transcriptomic ageing |

The analyses were discussed and reviewed collaboratively. See the accompanying report for the detailed breakdown of contributions to coding, interpretation, figures, writing and presentation.

## 10. References and resources

Selected project references, consolidated from the notebooks and organized by topic. The numbered references in individual notebooks remain local to each notebook. Publication details below follow the cited notebook sources; the original publications provide the authoritative bibliographic records.

### Dataset, preprocessing and statistical analysis

1. Fullard J. F. et al. (2025). Population-scale cross-disorder atlas of the human prefrontal cortex at single-cell resolution. *Scientific Data*, 12, 954. https://doi.org/10.1038/s41597-025-04687-5
2. Lee D. et al. (2026). Single-cell atlas of transcriptomic vulnerability across brain disorders. *Nature*, 657, 988–1002. https://doi.org/10.1038/s41586-025-09573-z
3. Hao Y. et al. (2024). Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology*, 42, 293–304.
4. Squair J. W. et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*, 12, 5692. https://doi.org/10.1038/s41467-021-25960-2
5. Phipson B. et al. (2022). propeller: testing for differences in cell type proportions in single cell data. *Bioinformatics*, 38, 4720–4726.
6. Ritchie M. E. et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*, 43, e47.
7. Love M. I., Huber W. & Anders S. (2014). Moderated estimation of fold change and dispersion for RNA-Seq data with DESeq2. *Genome Biology*, 15, 550. https://doi.org/10.1186/s13059-014-0550-8
8. Benjamini Y. & Hochberg Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B*, 57, 289–300.
9. Ruzicka W. B. et al. (2024). Single-cell multi-cohort dissection of the schizophrenia transcriptome. *Science*, 384, eadg5136. https://doi.org/10.1126/science.adg5136
10. Gandal M. J. et al. (2018). Shared molecular neuropathology across major psychiatric disorders parallels polygenic overlap. *Science*, 359, 693–697. https://doi.org/10.1126/science.aad6469
11. Nyati K. K. et al. (2017). TLR4-induced NF-κB and MAPK signaling regulate the IL-6 mRNA stabilizing protein Arid5a. *Nucleic Acids Research*, 45, 2687–2703. https://doi.org/10.1093/nar/gkx064
12. Gene annotation resources: NCBI Gene ([PELI2](https://www.ncbi.nlm.nih.gov/gene/57161), [SLC26A11](https://www.ncbi.nlm.nih.gov/gene/284129), [BCYRN1](https://www.ncbi.nlm.nih.gov/gene/618), [PRDX6](https://www.ncbi.nlm.nih.gov/gene/9588), [IGF2BP1](https://www.ncbi.nlm.nih.gov/gene/10642)); Human Protein Atlas ([MYL10](https://www.proteinatlas.org/ENSG00000106436-MYL10/summary/gene)).

### Functional enrichment and disease biology

13. Harvard Chan Bioinformatics Core. [Functional analysis of pseudobulk DE](https://hbctraining.github.io/Pseudobulk-for-scRNAseq-Quarto/lessons/10_functional_analysis_pseudobulk.html).
14. Wu T. et al. (2021). clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation*, 2, 100141.
15. Subramanian A. et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS*, 102, 15545–15550.
16. Zhou Y. et al. (2019). Metascape provides a biologist-oriented resource for the analysis of systems-level datasets. *Nature Communications*, 10, 1523.
17. Liberzon A. et al. (2015). The Molecular Signatures Database hallmark gene set collection. *Cell Systems*, 1, 417–425.
18. Koopmans F. et al. (2019). SynGO: an evidence-based, expert-curated knowledge base for the synapse. *Neuron*, 103, 217–234.
19. Trubetskoy V. et al. (2022). Mapping genomic loci implicates genes and synaptic biology in schizophrenia. *Nature*, 604, 502–508.
20. Mullins N. et al. (2021). Genome-wide association study of more than 40,000 bipolar disorder cases provides new insights into the underlying biology. *Nature Genetics*, 53, 817–829.

### Cell–cell communication

21. Jin S. et al. (2021). Inference and analysis of cell-cell communication using CellChat. *Nature Communications*, 12, 1088. https://doi.org/10.1038/s41467-021-21246-9
22. Jin S., Plikus M. V. & Nie Q. (2025). CellChat for systematic analysis of cell–cell communication from single-cell transcriptomics. *Nature Protocols*, 20, 180–219. https://doi.org/10.1038/s41596-024-01045-4
23. Zhao W. et al. (2023). Inferring neuron-neuron communications from single-cell transcriptomics through NeuronChat. *Nature Communications*, 14, 1128. https://doi.org/10.1038/s41467-023-36800-w
24. Okuda T. et al. (2024). Alterations in inhibitory neuron subtype-selective transcripts in the prefrontal cortex: comparisons across schizophrenia and mood disorders. *Psychological Medicine*, 54, 3896–3905. https://doi.org/10.1017/S0033291724002344
25. Kiss D. et al. (2026). Cortical GABAergic neuron dysregulation in schizophrenia is age dependent. *Biological Psychiatry: Global Open Science*, 6, 100606. https://doi.org/10.1016/j.bpsgos.2025.100606
26. Chofflet N. et al. (2025). Alpha-neurexins in health and disease. *Frontiers in Molecular Neuroscience*, 18, 1716782. https://doi.org/10.3389/fnmol.2025.1716782
27. Kim S. et al. (2025). Synaptic and non-synaptic functions of PTPRD: a receptor tyrosine phosphatase at the crossroads of neural circuitry and metabolism. *Journal of Neurochemistry*, 169, e70292. https://doi.org/10.1111/jnc.70292

### Ageing and gene signature analysis

28. López-Otín C. et al. (2023). Hallmarks of aging: an expanding universe. *Cell*, 186, 243–278.
29. Mattson M. P. & Arumugam T. V. (2018). Hallmarks of brain aging: adaptive and pathological modification by metabolic states. *Cell Metabolism*, 27, 1176–1199.
30. Kaufmann T. et al. (2019). Common brain disorders are associated with heritable patterns of apparent aging of the brain. *Nature Neuroscience*, 22, 1617–1623.
31. McKinney B. C. et al. (2017). DNA methylation evidence against the accelerated aging hypothesis of schizophrenia. *npj Schizophrenia*, 3, 13.
32. Fröhlich A. S. et al. (2024). Single-nucleus transcriptomic profiling of human orbitofrontal cortex reveals convergent effects of aging and psychiatric disease. *Nature Neuroscience*, 27, 2021–2032.
33. Ling E. et al. (2024). A concerted neuron–astrocyte program declines in ageing and schizophrenia. *Nature*, 627, 604–611.
34. Yang H. et al. (2026). Lifespan single-cell transcriptomic atlas of the human prefrontal cortex. *Nature*, 657, 1003–1015. https://doi.org/10.1038/s41586-026-10271-7
35. Saul D. et al. (2022). A new gene set identifies senescent cells and predicts senescence-associated pathways across tissues. *Nature Communications*, 13, 4827.
36. Galatro T. F. et al. (2017). Transcriptomic analysis of purified human cortical microglia reveals age-associated changes. *Nature Neuroscience*, 20, 1162–1171.
37. The Gene Ontology Consortium (2023). The Gene Ontology knowledgebase in 2023. *Genetics*, 224, iyad031.
38. Ciernik L. et al. (2026). Robust and efficient annotation of cell states through gene signature scoring. *Genome Research*, 36, 630–644. https://doi.org/10.1101/gr.280926.125
39. Fieller E. C. (1954). Some problems in interval estimation. *Journal of the Royal Statistical Society B*, 16, 175–185.

### Additional preprocessing references

40. Ma S. et al. (2022). Molecular and cellular evolution of the primate dorsolateral prefrontal cortex. *Science*, 377, eabo7257.
41. Blondel V. D. et al. (2008). Fast unfolding of communities in large networks. *Journal of Statistical Mechanics*, P10008.
42. Hubert L. & Arabie P. (1985). Comparing partitions. *Journal of Classification*, 2, 193–218.

Software documentation: [DESeq2](https://bioconductor.org/packages/release/bioc/html/DESeq2.html), [CellChat](https://github.com/jinworks/CellChat), [NeuronChat](https://github.com/Wei-BioMath/NeuronChat), [Quarto](https://quarto.org/), [renv](https://rstudio.github.io/renv/).

