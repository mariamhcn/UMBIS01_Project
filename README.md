# UMBIS01 - Single-nucleus transcriptomics of schizophrenia and bipolar disorder

**Shared and distinct molecular alterations in the human dorsolateral prefrontal cortex: from cellular composition to gene expression, pathways, intercellular communication and transcriptomic ageing.**


## 1. Scientific background and hypotheses

Schizophrenia (SCZ) and bipolar disorder (BD) share genetic and molecular features, yet the extent to which these disorders affect the same cellular populations and biological mechanisms remains incompletely understood [1-4].

Single-nucleus transcriptomics provides an opportunity to investigate these alterations at cell-subclass resolution, particularly in the human dorsolateral prefrontal cortex (DLPFC).

### Study objective

This study aims to characterise shared and distinct cell-type specific molecular alterations in SCZ and BD and investigate their relationship with functional pathways, neuronal-glial communication and ageing-related transcriptional profiles.

### Research hypotheses

| Hypothesis | Biological rationale | Associated notebooks |
|---|---|---|
| **H1 - Functional convergence** | SCZ and BD affect shared biological functions, despite partly distinct differentially expressed genes. | Differential expression and functional enrichment |
| **H2 - Altered intercellular communication** | Alterations in ligand, receptor and neurotransmission-associated gene expression may reshape inferred neuronal–glial signalling in both disorders. | Cell–cell communication |
| **H3 - Transcriptomic ageing** | Disease-associated transcriptional alterations may reflect ageing-like profiles in specific neuronal and glial populations, potentially involving accelerated age-associated changes. | Transcriptomic ageing |

Cellular composition is first investigated to establish the biological context of subsequent molecular analyses, without restricting them to populations exhibiting significant abundance differences.


## 2. Dataset and preprocessing

- **Source :** [PsychAD — CZ CELLxGENE collection](https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f). [5,6]
- **Cohort :** Human Brain Collection Core (HBCC), human dorsolateral prefrontal cortex (DLPFC), post-mortem single-nucleus RNA sequencing (snRNA-seq).
- **Selection :** adults aged at least 20 years, with the diagnostic and clinical eligibility criteria documented in the preprocessing notebook.

| Diagnosis | Donors |
|---|---:|
| Control | 121 |
| SCZ | 49 |
| BD | 54 |
| **Total** | **224** |

The selected cohort contains **1 123 085 nuclei** and **27 annotated cell subclasses**. The original atlas annotations were retained; an independent clustering and marker-based annotation check yielded 29 clusters, an adjusted Rand index of 0.70 and 92% nucleus-level label agreement. The source data were already quality-filtered by the atlas authors. [7-10]

Preprocessing generates full-cohort counts and two complementary expression representations:

| Representation | Dimensions and role |
|---|---|
| Full nucleus counts per donor and subclass | All selected nuclei, donor-level composition |
| Pseudobulk raw counts | 34 176 genes x 6 048 possible donor–subclass profiles (4 116 with at least 20 nuclei before subclass eligibility filtering). Donor-level expression and ageing analyses |
| Normalized Seurat object | 44,588 nuclei, at most 200 per donor. Visualization, annotation checks and communication inference |

Age, sex and genetic ancestry are considered in donor-level models. Genetic ancestry is strongly imbalanced across diagnoses, adjustment reduces but cannot eliminate this potential confounding.

## 3. Analytical strategy

The analytical workflow integrates complementary approaches, from cellular composition to gene expression, functional enrichment, intercellular communication and transcriptomic ageing.

Each notebook provides the methodological rationale, reproducible R code, results, figures, biological interpretation and references.

| Notebook | Analytical approach | Scientific objective |
|---|---|---|
| [01 - Preprocessing](02_CODE/01_preprocessing.qmd) | Seurat, clustering, annotation assessment and pseudobulk aggregation | Establish a common analytical dataset |
| [02 - Cellular composition](02_CODE/02_Q1_composition.qmd) | Propeller, limma and sensitivity analyses | Characterise relative cellular abundance |
| [03 - Differential expression](02_CODE/03_Q2_differential_expression.qmd) | Donor-level pseudobulk DESeq2 | Identify shared and distinct transcriptional alterations (H1) |
| [04 - Functional enrichment](02_CODE/04_Q3_pathway_enrichment.qmd) | ORA, GSEA, SynGO and leading-edge analysis | Investigate functional convergence and divergence (H1) |
| [05 - Cell–cell communication](02_CODE/05_Q4_cell_communication.qmd) | CellChat, NeuronChat and subsampling sensitivity | Investigate predicted signalling alterations (H2) |
| [06 - Transcriptomic ageing](02_CODE/06_Q5_transcriptomic_aging.qmd) | Ageing signatures, linear models and gene-level concordance | Distinguish ageing-like profiles from accelerated age-associated changes (H3) |

Rendered HTML notebooks can be downloaded and opened locally for easier navigation.

```mermaid
flowchart TD
    P[PsychAD HBCC preprocessing] --> C[Cellular composition]
    P --> PB[Donor-level pseudobulk counts]
    P --> S[Normalised Seurat object]

    PB --> DE[Differential expression]
    DE --> FE[Functional enrichment]
    FE --> H1[H1 - Functional convergence]

    S --> CC[CellChat and NeuronChat]
    CC --> RS[Subsampling sensitivity]
    CC --> H2[H2 - Altered intercellular communication]
    RS --> H2

    PB --> AG[Transcriptomic ageing]
    DE --> AG
    AG --> H3[H3 - Ageing-like transcriptional profiles]

    C --> I[Integrated biological interpretation]
    H1 --> I
    H2 --> I
    H3 --> I
```

## 4. Results

### Cellular composition establishes the context of molecular alterations

Donor-level proportion tests with adjustment for age, sex and ancestry revealed few detectable composition differences [11-12].

- Microglia had a lower relative proportion in SCZ (FDR = 0.020) and BD (FDR = 0.037), with stronger sensitivity-analysis support in SCZ.
- Oligodendrocytes had a lower relative proportion in BD (FDR = 0.037), but this result was sensitive to ancestry and dissection-related considerations.
- No significant direct SCZ–BD composition difference was detected. The predicted increase in deep-layer excitatory neuron proportions was not reproduced in HBCC.

These are relative abundance differences, not evidence of absolute cell loss.

### H1 - Shared biological functions despite heterogeneous transcriptional alterations
#### Partial gene-level convergence between SCZ and BD
*Notebook 02 - Cellular composition*

DESeq2 was fitted independently in each eligible subclass using raw donor-level pseudobulk counts, adjusting for age, sex and genetic ancestry [13-15]. After filtering, **4 042 profiles across 23 subclasses** were retained. Three diagnostic contrasts per subclass produced **69 comparisons and 2 218 101 gene-level records**. Significance was defined as FDR < 0.05 within each subclass and contrast.

| Contrast | Significant gene–subclass events | Higher expression | Lower expression |
|---|---:|---:|---:|
| SCZ vs Control | 10,458 | 5,578 | 4,880 |
| BD vs Control | 5,468 | 4,429 | 1,039 |
| SCZ vs BD | 464 | 207 | 257 |

These totals count gene–subclass events, not unique genes across all populations.

- `EN_L2_3_IT` excitatory neurons showed the most DEGs in SCZ (2 455); astrocytes showed the most in BD (1 103, including 893 with higher expression).
- Concordant shared DEGs were particularly represented in `EN_L2_3_IT` (192), astrocytes (183), pericytes (144) and microglia (74). Microglia exhibited the highest cross-disorder genome-wide effect-size correlation (Spearman ρ = 0.535).
- Shared upregulation of **BCYRN1** and **PELI2**, alongside downregulation of **EMBP1**, illustrates transcriptional convergence within EN_L2_3_IT neurons. Conversely, **MYL10** and **IGF2BP1** highlight direct diagnostic differences [16–17]. That subclass also had the most direct SCZ-BD DEGs (164).

Gene-level convergence is partial and heterogeneous. A gene significant in only one case–control comparison is not necessarily different between diseases; the direct contrast is needed to support that claim.

#### Functional convergence in glial cells and synaptic divergence in neurons
*Notebook 03 - Differential expression*

ORA on significant genes and GSEA on the full signed Wald-statistic rankings were applied to GO, Hallmark, Reactome and SynGO collections [18-24]. The following findings are documented in the Q3 notebook's interpretation and conclusion :

- Shared inflammatory and stress-associated programs include interferon responses, IL6/STAT3 and TNFA signaling, hypoxia and mTORC1 signaling, particularly in astrocytes, microglia, OPCs and pericytes.
- Hallmark pathway profiles correlate more strongly between diseases in these glial and vascular subclasses (ρ = 0.67-0.83) than in neurons (ρ = 0.04-0.51). Pathway concordance exceeds gene-level concordance in 18 of 23 subclasses.
- The median Jaccard overlap of significant genes is approximately 0.05, compared with approximately 0.4 for leading-edge genes driving shared pathways (chance benchmark ≈ 0.2). The notebook reports greater-than-expected overlap in 20 of 23 subclasses, overlapping gene sets limit the independence of this exploratory test.
- SynGO reveals heterogeneous synaptic signatures : upward shifts in upper-layer excitatory neurons and interneurons in SCZ, downward shifts in deep-layer neurons in SCZ and in several layer 3–5 neuronal and interneuron populations in BD. Several differences are supported by the direct disease comparison.
- Approximately 60% of the functions identified by ORA are also identified by GSEA, providing complementary evidence from thresholded and ranked-gene approaches.

**H1 is partially supported :** functional convergence is strongest in glial and vascular populations, while neuronal and synaptic programs are more heterogeneous.

### H2 - Altered neuronal–glial and neurotransmitter-associated communication

*Notebook 05 - Cell–cell communication*

CellChat and NeuronChat were applied to the same primary balanced sample of **5 100 nuclei**: 100 nuclei per diagnosis and eligible subclass, across **17 subclasses** retained from 27 using a minimum of 100 nuclei and 20 donors per diagnosis. Sampling is donor-aware (seed 28), and each framework uses 100 permutations [25–27]. The following table describes the primary subsample.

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

**CellChat:** all subclass-level directed pairs remain connected, including within-subclass interactions, despite a reduced repertoire of predicted molecular links. OPCs are involved in eight of the ten largest neuronal–glial weight differences. NRXN, ADGRL, PTPR and NRG are among the prioritized signaling mechanisms. Reduced inferred **LRFN5–PTPRD**, **NRXN1–CLSTN2** and **NRG1–ERBB4** communication contrasts with selected increases such as **NRXN3–CLSTN2** and **FLRT2–UNC5C**, indicating molecular heterogeneity. The known roles of neurexins and PTPRD in cellular recognition and synaptic organization provide biological context [28,29].

**NeuronChat (primary subsample):** total inferred neural communication weight decreases by 17.0% in SCZ and 23.4% in BD relative to controls. GABA-associated weight decreases by 53.6% and 74.8%, respectively, while glutamate-associated weight decreases by 15.8% and 22.3%. GABA-associated networks also have fewer active pairs, whereas the number of glutamate-associated pairs is unchanged.

**Sensitivity to nucleus subsampling:** NeuronChat was repeated for three donor-aware subsamples (sampling seeds 28, 123 and 2026; fixed inference seed 28), retaining the same subclasses, nucleus counts and inference settings. Relative changes are calculated against the corresponding control network within each subsample.

| Signal | Diagnosis | Seed 28 (%) | Seed 123 (%) | Seed 2026 (%) | Median (%) | Reductions |
|---|---|---:|---:|---:|---:|---:|
| GABA | SCZ | −53.65 | −49.28 | −53.89 | −53.65 | 3/3 |
| GABA | BD | −74.79 | −46.20 | −41.97 | −46.20 | 3/3 |
| Glutamate | SCZ | −15.78 | +5.54 | +24.12 | +5.54 | 1/3 |
| Glutamate | BD | −22.30 | +11.85 | −3.25 | −3.25 | 2/3 |

Reduced inferred GABAergic communication is consistent in direction across the three subsamples in both disorders, with less variation in SCZ. The magnitude of the reduction and its ranking between diagnoses are not consistently reproduced; glutamatergic changes vary in both direction and magnitude. GABA-associated reductions therefore represent the most sampling-stable neurotransmitter-associated finding. Published studies of inhibitory-neuron transcripts provide biological context [30,31], without validating the inferred network changes.

The generated sensitivity figure (`Q4_F06_NeuronChat_sensitivity.png`) shows one point per subsample and a horizontal reference line at zero change. These are descriptive repetitions, not independent biological replicates.

**H2 receives exploratory support:** OPC-associated interactions and adhesion-related signaling are candidate mechanisms identified by CellChat, while reduced inferred GABAergic communication is directionally consistent across the three NeuronChat subsamples. Glutamatergic changes and the relative magnitude of GABAergic reductions between diagnoses are sampling-sensitive. CellChat robustness was not assessed. The two tools use the same underlying expression data; pooled-network differences are descriptive, not donor-level tests of disease effects or independent functional validation.

### H3 - Shared ageing-like transcriptional profiles without evidence of accelerated ageing
*Notebook 06 - Transcriptomic ageing*

Published ageing signatures were evaluated in donor-level pseudobulk profiles; only signatures associated with age in controls were used to construct subclass-specific composite scores. Age-adjusted diagnostic offsets and age-by-diagnosis interactions were examined separately, with gene-level concordance providing a complementary analysis [32-41].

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

Our findings reveal partially shared molecular alterations in schizophrenia and bipolar disorder, with distinct patterns of convergence across cellular and molecular scales.

| Hypothesis | Main findings | Interpretation |
|---|---|---|
| **H1 - Functional convergence** | Partial gene-level overlap, strong pathway concordance in glial and vascular populations, and heterogeneous neuronal synaptic signatures. | Partially supported |
| **H2 - Altered intercellular communication** | OPC-associated interactions, alterations in adhesion-related signalling and consistent reductions in inferred GABAergic communication across three nucleus subsamples. | Exploratory support |
| **H3 - Transcriptomic ageing** | Shared ageing-like transcriptional offsets in several neuronal and glial populations, without significant evidence of increased age-associated slopes relative to controls. | Partially supported |

Together, these results suggest that SCZ and BD share molecular alterations particularly involving glial functional programmes, neuronal-glial signalling and ageing-associated transcriptional profiles, while retaining distinct neuronal and synaptic signatures.

These findings provide candidate mechanisms for further investigation rather than evidence of causal relationships. Independent cohort
replication, donor-level communication analyses and experimental validation are required to establish their biological and functional relevance.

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
| `01_DATA/processed/donor_classification.rds` | Preprocessing → Notebook Q1 |
| `01_DATA/processed/nuclei_donor_x_subclass.csv` | Preprocessing → Notebook Q1 |
| `01_DATA/processed/pseudobulk_HBCC_224donors.rds` | Preprocessing → Notebook Q2, Q5 |
| `01_DATA/processed/seurat_object_HBCC_224donors.rds` | Preprocessing → Notebook Q4 |
| `01_DATA/processed/de_results_all.csv` | Notebook Q2 → Notebook Q3, Q5 |
| `03_RESULTS/Q4_cell_communication/CellChat_{Control,SCZ,BD}.rds` | Notebook Q4, CellChat inference → downstream analyses |
| `03_RESULTS/Q4_cell_communication/NeuronChat_{Control,SCZ,BD}.rds` | Notebook Q4, NeuronChat inference → downstream analyses |
| `03_RESULTS/Q4_cell_communication/Q4_NeuronChat_subsampling.rds` | Notebook Q4, nine NeuronChat sensitivity inferences → sensitivity table and figure |
| `03_RESULTS/Q4_cell_communication/Q4_NeuronChat_subsampling.csv` | Notebook Q4, exported relative sensitivity results |
| `04_FIGURES/Q4_cell_communication/Q4_F06_NeuronChat_sensitivity.png` | Notebook Q4, sensitivity figure |

Notebook 02 retains the full gene-level statistics (including non-significant results) for downstream ranking and comparison. Its full mode validates a new calculation against the canonical export when that export already exists; intentional changes to the analysis require explicit regeneration of dependent results.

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
| Myriam S. | Donor selection, preprocessing, annotation assessment and cellular composition |
| Mariam H. | Pseudobulk differential expression, cell–cell communication inference and GitHub repository organisation |
| Ann-Solène A. | Functional enrichment, gene-set curation and transcriptomic ageing |

Detailed individual contributions to analysis design, implementation, biological interpretation, figures, report writing and oral presentation are documented in the accompanying report.

## 10. References and resources

References are numbered in order of first appearance and formatted
according to the MLA Handbook (9th edition), adapted to a numerical
citation system.

### Scientific background

1. Gandal, Michael J., et al. "Shared Molecular Neuropathology across Major Psychiatric Disorders Parallels Polygenic Overlap." *Science*, vol. 359, no. 6376, 2018, pp. 693–697. https://doi.org/10.1126/science.aad6469.

2. Ruzicka, W. Brad, et al. "Single-Cell Multi-Cohort Dissection of the Schizophrenia Transcriptome." *Science*, vol. 384, no. 6698, 2024, article eadg5136. https://doi.org/10.1126/science.adg5136.

3. Trubetskoy, Vassily, et al. "Mapping Genomic Loci Implicates Genes and Synaptic Biology in Schizophrenia." *Nature*, vol. 604, 2022, pp. 502–508. https://doi.org/10.1038/s41586-022-04434-5.

4. Mullins, Niamh, et al. "Genome-Wide Association Study of More than 40,000 Bipolar Disorder Cases Provides New Insights into the Underlying Biology." *Nature Genetics*, vol. 53, 2021, pp. 817–829. https://doi.org/10.1038/s41588-021-00857-4.

### Dataset and preprocessing

5. Fullard, John F., et al. "Population-Scale Cross-Disorder Atlas of the Human Prefrontal Cortex at Single-Cell Resolution." *Scientific Data*, vol. 12, 2025, article 954. https://doi.org/10.1038/s41597-025-04687-5.

6. Lee, D., et al. "Single-Cell Atlas of Transcriptomic Vulnerability across Brain Disorders." *Nature*, vol. 657, 2026, pp. 988–1002. https://doi.org/10.1038/s41586-025-09573-z.

7. Hao, Yuhan, et al. "Dictionary Learning for Integrative, Multimodal and Scalable Single-Cell Analysis." *Nature Biotechnology*, vol. 42, 2024, pp. 293–304. https://doi.org/10.1038/s41587-023-01767-y.

8. Ma, Shaojie, et al. "Molecular and Cellular Evolution of the Primate Dorsolateral Prefrontal Cortex." *Science*, vol. 377, no. 6608, 2022, article eabo7257. https://doi.org/10.1126/science.abo7257.

9. Blondel, Vincent D., et al. "Fast Unfolding of Communities in Large Networks." *Journal of Statistical Mechanics: Theory and Experiment*, vol. 2008, no. 10, 2008, article P10008. https://doi.org/10.1088/1742-5468/2008/10/P10008.

10. Hubert, Lawrence, and Phipps Arabie. "Comparing Partitions." *Journal of Classification*, vol. 2, 1985, pp. 193–218. https://doi.org/10.1007/BF01908075.

### Cellular composition

11. Phipson, Belinda, et al. "Propeller: Testing for Differences in Cell Type Proportions in Single Cell Data." *Bioinformatics*, vol. 38, no. 20, 2022, pp. 4720–4726. https://doi.org/10.1093/bioinformatics/btac582.

12. Ritchie, Matthew E., et al. "Limma Powers Differential Expression Analyses for RNA-Sequencing and Microarray Studies." *Nucleic Acids Research*, vol. 43, no. 7, 2015, article e47. https://doi.org/10.1093/nar/gkv007.

### Differential expression

13. Squair, Jordan W., et al. "Confronting False Discoveries in Single-Cell Differential Expression." *Nature Communications*, vol. 12, 2021, article 5692. https://doi.org/10.1038/s41467-021-25960-2.

14. Love, Michael I., et al. "Moderated Estimation of Fold Change and Dispersion for RNA-Seq Data with DESeq2." *Genome Biology*, vol. 15, 2014, article 550. https://doi.org/10.1186/s13059-014-0550-8.

15. Benjamini, Yoav, and Yosef Hochberg. "Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing." *Journal of the Royal Statistical Society: Series B (Methodological)*, vol. 57, no. 1, 1995, pp. 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x.

16. National Center for Biotechnology Information. *NCBI Gene*. National Library of Medicine, https://www.ncbi.nlm.nih.gov/gene/.
    - "PELI2: Pellino E3 Ubiquitin Protein Ligase Family Member 2 (Homo sapiens)." *NCBI Gene*, https://www.ncbi.nlm.nih.gov/gene/57161.
    - "SLC26A11: Solute Carrier Family 26 Member 11 (Homo sapiens)." *NCBI Gene*, https://www.ncbi.nlm.nih.gov/gene/284129.
    - "BCYRN1: Brain Cytoplasmic RNA 1 (Homo sapiens)." *NCBI Gene*, https://www.ncbi.nlm.nih.gov/gene/618.
    - "PRDX6: Peroxiredoxin 6 (Homo sapiens)." *NCBI Gene*, https://www.ncbi.nlm.nih.gov/gene/9588.
    - "IGF2BP1: Insulin-Like Growth Factor 2 MRNA Binding Protein 1 (Homo sapiens)." *NCBI Gene*, https://www.ncbi.nlm.nih.gov/gene/10642.

17. "MYL10." *The Human Protein Atlas*, https://www.proteinatlas.org/ENSG00000106436-MYL10/summary/gene.

### Functional enrichment

18. Harvard Chan Bioinformatics Core. "Functional Analysis of Pseudobulk DE." *Pseudobulk Differential Expression Analysis for Single-Cell RNA-Seq*, https://hbctraining.github.io/Pseudobulk-for-scRNAseq-Quarto/lessons/10_functional_analysis_pseudobulk.html.

19. Wu, Tianzhi, et al. "clusterProfiler 4.0: A Universal Enrichment Tool for Interpreting Omics Data." *The Innovation*, vol. 2, no. 3, 2021, article 100141. https://doi.org/10.1016/j.xinn.2021.100141.

20. Subramanian, Aravind, et al. "Gene Set Enrichment Analysis: A Knowledge-Based Approach for Interpreting Genome-Wide Expression Profiles." *Proceedings of the National Academy of Sciences*, vol. 102, no. 43, 2005, pp. 15545–15550. https://doi.org/10.1073/pnas.0506580102.

21. Zhou, Yingyao, et al. "Metascape Provides a Biologist-Oriented Resource for the Analysis of Systems-Level Datasets." *Nature Communications*, vol. 10, 2019, article 1523. https://doi.org/10.1038/s41467-019-09234-6.

22. Liberzon, Arthur, et al. "The Molecular Signatures Database Hallmark Gene Set Collection." *Cell Systems*, vol. 1, no. 6, 2015, pp. 417–425. https://doi.org/10.1016/j.cels.2015.12.004.

23. The Gene Ontology Consortium. "The Gene Ontology Knowledgebase in 2023." *Genetics*, vol. 224, no. 1, 2023, article iyad031. https://doi.org/10.1093/genetics/iyad031.

24. Koopmans, Frank, et al. "SynGO: An Evidence-Based, Expert-Curated Knowledge Base for the Synapse." *Neuron*, vol. 103, no. 2, 2019, pp. 217–234.e4. https://doi.org/10.1016/j.neuron.2019.05.002.

### Cell–cell communication

25. Jin, Shicheng, et al. "Inference and Analysis of Cell-Cell Communication Using CellChat." *Nature Communications*, vol. 12, 2021, article 1088. https://doi.org/10.1038/s41467-021-21246-9.

26. Jin, Shicheng, et al. "CellChat for Systematic Analysis of Cell–Cell Communication from Single-Cell Transcriptomics." *Nature Protocols*, vol. 20, 2025, pp. 180–219. https://doi.org/10.1038/s41596-024-01045-4.

27. Zhao, Wenliang, et al. "Inferring Neuron-Neuron Communications from Single-Cell Transcriptomics through NeuronChat." *Nature Communications*, vol. 14, 2023, article 1128. https://doi.org/10.1038/s41467-023-36800-w.

28. Chofflet, N., et al. "Alpha-Neurexins in Health and Disease." *Frontiers in Molecular Neuroscience*, vol. 18, 2025, article 1716782. https://doi.org/10.3389/fnmol.2025.1716782.

29. Kim, S., et al. "Synaptic and Non-Synaptic Functions of PTPRD: A Receptor Tyrosine Phosphatase at the Crossroads of Neural Circuitry and Metabolism." *Journal of Neurochemistry*, vol. 169, 2025, article e70292. https://doi.org/10.1111/jnc.70292.

30. Okuda, Takeshi, et al. "Alterations in Inhibitory Neuron Subtype-Selective Transcripts in the Prefrontal Cortex: Comparisons across Schizophrenia and Mood Disorders." *Psychological Medicine*, vol. 54, 2024, pp. 3896–3905. https://doi.org/10.1017/S0033291724002344.

31. Kiss, D., et al. "Cortical GABAergic Neuron Dysregulation in Schizophrenia Is Age Dependent." *Biological Psychiatry: Global Open Science*, vol. 6, 2026, article 100606. https://doi.org/10.1016/j.bpsgos.2025.100606.

### Transcriptomic ageing and gene signature analysis

32. López-Otín, Carlos, et al. "Hallmarks of Aging: An Expanding Universe." *Cell*, vol. 186, no. 2, 2023, pp. 243–278. https://doi.org/10.1016/j.cell.2022.11.001.

33. Mattson, Mark P., and Thiruma V. Arumugam. "Hallmarks of Brain Aging: Adaptive and Pathological Modification by Metabolic States." *Cell Metabolism*, vol. 27, no. 6, 2018, pp. 1176–1199. https://doi.org/10.1016/j.cmet.2018.05.011.

34. Kaufmann, Tobias, et al. "Common Brain Disorders Are Associated with Heritable Patterns of Apparent Aging of the Brain." *Nature Neuroscience*, vol. 22, 2019, pp. 1617–1623. https://doi.org/10.1038/s41593-019-0471-7.

35. McKinney, Breno C., et al. "DNA Methylation Evidence against the Accelerated Aging Hypothesis of Schizophrenia." *npj Schizophrenia*, vol. 3, 2017, article 13. https://doi.org/10.1038/s41537-017-0026-4.

36. Fröhlich, Anna S., et al. "Single-Nucleus Transcriptomic Profiling of Human Orbitofrontal Cortex Reveals Convergent Effects of Aging and Psychiatric Disease." *Nature Neuroscience*, vol. 27, 2024, pp. 2021–2032. https://doi.org/10.1038/s41593-024-01742-z.

37. Ling, Emi, et al. "A Concerted Neuron–Astrocyte Program Declines in Ageing and Schizophrenia." *Nature*, vol. 627, 2024, pp. 604–611. https://doi.org/10.1038/s41586-024-07109-5.

38. Yang, H., et al. "Lifespan Single-Cell Transcriptomic Atlas of the Human Prefrontal Cortex." *Nature*, vol. 657, 2026, pp. 1003–1015. https://doi.org/10.1038/s41586-026-10271-7.

39. Saul, Dominik, et al. "A New Gene Set Identifies Senescent Cells and Predicts Senescence-Associated Pathways across Tissues." *Nature Communications*, vol. 13, 2022, article 4827. https://doi.org/10.1038/s41467-022-32552-1.

40. Galatro, Thais F., et al. "Transcriptomic Analysis of Purified Human Cortical Microglia Reveals Age-Associated Changes." *Nature Neuroscience*, vol. 20, 2017, pp. 1162–1171. https://doi.org/10.1038/nn.4597.

41. Ciernik, Laure, et al. "Robust and Efficient Annotation of Cell States through Gene Signature Scoring." *Genome Research*, vol. 36, 2026, pp. 630–644. https://doi.org/10.1101/gr.280926.125.

42. Fieller, Edgar C. "Some Problems in Interval Estimation." *Journal of the Royal Statistical Society: Series B (Methodological)*, vol. 16, no. 2, 1954, pp. 175–185. https://doi.org/10.1111/j.2517-6161.1954.tb00159.x.

### Software documentation and online resources

- "Seurat." *Satija Lab*, https://satijalab.org/seurat/.
- "speckle." *Bioconductor*, https://bioconductor.org/packages/release/bioc/html/speckle.html.
- "limma." *Bioconductor*, https://bioconductor.org/packages/release/bioc/html/limma.html.
- "DESeq2." *Bioconductor*, https://bioconductor.org/packages/release/bioc/html/DESeq2.html.
- "clusterProfiler." *Bioconductor*, https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html.
- "CellChat." *GitHub*, https://github.com/jinworks/CellChat.
- "NeuronChat." *GitHub*, https://github.com/Wei-BioMath/NeuronChat.
- "SynGO." *SynGO*, https://www.syngoportal.org/.
- "Molecular Signatures Database (MSigDB)." *Gene Set Enrichment Analysis*, https://www.gsea-msigdb.org/gsea/msigdb/.
- "Reactome." *Reactome Pathway Database*, https://reactome.org/.
- "Gene Ontology." *Gene Ontology Consortium*, https://geneontology.org/.
- "PsychAD." *CZ CELLxGENE Discover*, https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f.
