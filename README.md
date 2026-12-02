# ADEX Paper

## Pipeline Steps
This repository provides example differential analysis followed by data visualization using ADEX. The workflow is written and executed using [SnakeMake](https://snakemake.readthedocs.io/en/stable/).

The pipeline is responsible for the following steps:
1. Downloading and formatting of counts matrix and metadata per study.
2. Differential analysis using 3 DE programs: DESeq2, limma, and edgeR.
    a. For each differential results, individual tests were given additional covariate columns followed by data aggregation.
3. Automatic git clone of the ADEX codebase.

Visualization configuration of each analysis was done manually to account for different experimental schemes.

### Hallmark enrichment

Each bulk RNA-Seq differential result is analyzed with GSEApy preranked GSEA
using the human `MSigDB_Hallmark_2020` library. Genes are ranked by log2 fold
change (`log2FoldChange` for DESeq2; `logFC` for limma and edgeR), without a
significance cutoff. Ensembl IDs (including versioned IDs) and Entrez IDs are
converted to symbols using human records from the gene-alias parquet supplied
as the GSEA rule's second input. Unmapped or ambiguous identifiers are dropped
with a warning; existing symbols are retained. Duplicate symbols retain the
largest absolute fold change, and non-finite ranks are excluded.

GSEA uses 1,000 permutations, seed 42, and gene-set sizes of 15-500 overlapping
genes. Results are saved as `gsea/gsea-results.tsv.gz` within each contrast's
results directory. The Hallmark library is downloaded from Enrichr by GSEApy
and requires network access on the first run.

## Reproduce the Results

Before running the following section, please install [uv](https://docs.astral.sh/uv/getting-started/installation/).

```bash
# project setup
git clone git@github.com:aifimmunology/adex-paper.git
cd adex-paper

# deactivate conda envs to avoid path confusions.
# keep re-running to remove any activated conda envs as shown in your terminal prefix.
deactivate conda

# dry run
uv run snakemake --cores 1 -np

# real run using variable number of cores and limit the instance of a high-memory job to 1
uv run snakemake --cores 8 --use-conda --resources combine_scatac_lock=1
```

The analysis of bulk RNA-Seq datasets using airway and Sound Life Whole-Blood perturbation projects typically take less than 10 minutes, but expect 1-2 hours for the scATAC portion of the pipeline due to data volume.

HiSE deployment directories under `results/hise/` are tracked as Snakemake
directory outputs. Snakemake removes a deployment directory before rerunning
its rule, so save any local changes in that directory elsewhere first.

## About the Datasets

The following datasets were used in this analysis:

| Project Name                                | Description                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | Links                                                                                                                                             |
|---------------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------------------------------------------------------------------------------------------------------------------------------------------|
| airway                                      | Four cell lines of airway smooth muscles were treated with 1 uM dexamethasone for 18 hours to reduce inflammation followed by bulk RNA-Seq.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | PubMed entry 24926665                                                                                                                             |
| Sound Life whole-blood ex-vivo perturbation | As part of the Sound Life longitudinal study of immune health and aging, whole blood was collected at three visits into TruCulture tubes under control and stimulation conditions. The perturbations were *Staphylococcus aureus* enterotoxin B (SEB; 0.4 μg/mL), lipopolysaccharide (LPS; 1 ng/mL), and polyinosinic:polycytidylic acid (poly I:C; 20 μg/mL). Bulk RNA was reverse-transcribed to cDNA and profiled with SMART-seq v4. The stimulated dataset contains 254 samples, including samples from 47 older-adult and 45 young-adult participants; the corresponding unstimulated whole-blood dataset contains 836 samples. | Smithmyer et al.,  *Science Translational Medicine*  (2025), [ doi:10.1126/scitranslmed.adt4605 ]( https://doi.org/10.1126/scitranslmed.adt4605 ) |
| T-cell RVD                                  | In this study, we characterize the effect of bortezomib, lenalidomide, and dexamethasone on T cells, with the help of high-quality datasets generated using the trimodal single-cell genomics method TEA-seq, which captures mRNA transcripts, cell surface epitopes, and chromatin accessibility. We describe alterations to T cell receptor signaling pathways, metabolism, and cell signaling that have important implications for T cell function, survival, and localization.                                                                                                                                                   | [GSE236422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236422)                                                                         |
| rheumatoid arthritis                        | Plasma proteomics from the ALTRA cohort, which studies systemic inflammation in individuals at risk of rheumatoid arthritis (RA). Plasma was collected from healthy controls, anti-citrullinated protein antibody (ACPA)-positive at-risk individuals, and early RA patients across multiple visits, and profiled with the Olink Explore 1536 platform to measure the relative abundance of plasma proteins.                                                                                                                                                                                                                       | He et al., *Science Translational Medicine* (2025), [doi:10.1126/scitranslmed.adt7214](https://doi.org/10.1126/scitranslmed.adt7214); [Olink data](https://apps.allenimmunology.org/aifi/insights/ra-progression/downloads/olink/) |

## Table of Contents

| Modality     | Design Formula                             | DE Program             | Dataset                               | Link |
|--------------|--------------------------------------------|------------------------|---------------------------------------|------|
| Bulk RNA-Seq | ~dex + celltype                            | DESeq2                 | airway                                | Link |
| Bulk RNA-Seq | ~dex + celltype                            | limma                  | airway                                | Link |
| Bulk RNA-Seq | ~dex + celltype                            | edgeR                  | airway                                | Link |
| Bulk RNA-Seq | ~geo.stimulation + sample.VisitName        | DESeq2                 | Sound Life Whole-Blood Perturbation   | Link |
| Bulk RNA-Seq | ~geo.stimulation + sample.VisitName        | limma                  | Sound Life Whole-Blood Perturbation   | Link |
| Bulk RNA-Seq | ~geo.stimulation + sample.VisitName        | edgeR                  | Sound Life Whole-Blood Perturbation   | Link |
| scATAC       | ~treatment + celltype                      | snapatac2              | T-Cell RVD                            | Link |
| scATAC       | ~treatment + celltype                      | ArchR                  | T-Cell RVD                            | Link |
| Olink        | ~diseaseGroup + age + sex + BMI            | Olink linear model     | Rheumatoid Arthritis                  | Link |

## Expected outputs

The rules adex_rna and adex_olink generate one folder per project (1 dataset + 1 DE method). Once these folders are established,
navigate to each folder and run `adex-app` to start the application (make sure adex is installed in the local environment).

```
results/adex
├── deseq2-airway
│   ├── all-differential-results.csv.gz
│   ├── assets
│   └── template.json
├── deseq2-sound-life-wb-rna-seq
│   ├── all-differential-results.csv.gz
│   ├── assets
│   └── template.json
├── edgeR-airway
│   ├── all-differential-results.csv.gz
│   ├── assets
│   └── template.json
├── edgeR-sound-life-wb-rna-seq
│   ├── all-differential-results.csv.gz
│   ├── assets
│   └── template.json
├── limma-airway
│   ├── all-differential-results.csv.gz
│   ├── assets
│   └── template.json
├── limma-sound-life-wb-rna-seq
│   ├── all-differential-results.csv.gz
│   ├── assets
│   └── template.json
└── olink_lm-altra_olink
    ├── all-olink-differential-results.csv.gz
    ├── assets
    └── template.json
```


## Workflow

![](rulegraph.svg)