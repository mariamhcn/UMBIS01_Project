# Marker genes

## Why this folder

We wanted to give each of our clusters a cell-type name. To do this, we used known marker genes: genes that are expressed mainly in one cell type. This is done in `02_CODE/01_preprocessing.qmd`, Steps 10 and 11.

## Where the marker genes come from

We wanted to recover the same cell types as the PsychAD authors (Lee et al.), so we needed their marker genes. However, the authors did not publish the list of genes they used to annotate their clusters. We therefore looked for marker genes in their article, step by step:

1. **Neurons:** Figure 2d of Lee et al. shows two marker genes per neuronal subclass, in the same single-nucleus RNA-seq data as ours. We used them. They are written in the notebook code.
2. **Other cell types:** Figure 2d shows no marker for non-neuronal cells. The only other list from the authors is Supplementary Table 10. It was designed for another technique (spatial transcriptomics), so we used it only where Figure 2d gives nothing. It is the file in this folder.

We also added classic markers from Ma et al. 2022, *Science* 377, eabo7257 (e.g. PVALB, SST, VIP, AQP4, P2RY12), for all cell types. They are written in the notebook code.

No source gives markers for adaptive immune cells, so no cluster was named after them.

## The file in this folder

**`PsychAD_SupplementaryTable10.csv`** (Lee et al., Supplementary Table 10, not modified)

The 100 genes chosen by the authors for their spatial transcriptomics experiment (Xenium). One row is one gene.

| Column | Meaning |
|--------|---------|
| `tier` | Tier assigned by the authors (1, 2 or 3) |
| `class` | Broad cell class (EN, IN, Astro, Oligo, OPC, Immune, Mural, Endo) |
| `subclass` | Cell subclass marked by the gene (e.g. `Astro`, `PC`) |
| `subtype` | Finer subtype marked by the gene; empty when the gene marks the whole subclass |
| `marker` | Gene symbol |
| `Ensembl_ID` | Ensembl gene identifier |

We kept only the 18 markers of whole non-neuronal subclasses (`tier` = 1, empty `subtype`, class other than EN and IN):

| Subclass | Markers |
|----------|---------|
| Astro | ETNPPL |
| Oligo | FOLH1, MBP |
| OPC | FERMT1 |
| Micro | APBB1IP, C3 |
| PVM | MS4A4A, MRC1 |
| Endo | CD34, CLDN5 |
| PC | ATP1A2, CYSLTR2, SLC19A1 |
| SMC | FHL5, CASQ2, TRABD2B |
| VLMC | BMP5, BICC1 |

The other rows mark finer subtypes, or neurons (for which Figure 2d was used).
