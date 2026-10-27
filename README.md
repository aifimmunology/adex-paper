# ADEX Paper

## Pipeline Steps
This repository provides example differential analysis followed by data visualization using ADEX. The workflow is written and executed using [SnakeMake](https://snakemake.readthedocs.io/en/stable/).

The pipeline is responsible for the following steps:
1. Downloading and formatting of counts matrix and metadata per study.
2. Differential analysis using 3 DE programs: DESeq2, limma, and edgeR.
    a. For each differential results, individual tests were given additional covariate columns followed by data aggregation.
3. Automatic git clone of the ADEX codebase.

Visualization configuration of each analysis was done manually to account for different experimental schemes.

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
uv run snakemake --cores 16 --use-conda --resources combine_scatac_lock=1
```

The analysis of bulk RNA-Seq datasets using airway and Sound Life Whole-Blood perturbation projects typically take less than 10 minutes, but expect 1-2 hours for the scATAC portion of the pipeline due to data volume.

## About the Datasets

The following datasets were used in this analysis:

| Project Name                                | Description                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | Links                                                                                                                                             |
|---------------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------------------------------------------------------------------------------------------------------------------------------------------|
| airway                                      | Four cell lines of airway smooth muscles were treated with 1 uM dexamethasone for 18 hours to reduce inflammation followed by bulk RNA-Seq.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | PubMed entry 24926665                                                                                                                             |
| Sound Life whole-blood ex-vivo perturbation | As part of the Sound Life longitudinal study of immune health and aging, whole blood was collected at three visits into TruCulture tubes under control and stimulation conditions. The perturbations were *Staphylococcus aureus* enterotoxin B (SEB; 0.4 μg/mL), lipopolysaccharide (LPS; 1 ng/mL), and polyinosinic:polycytidylic acid (poly I:C; 20 μg/mL). Bulk RNA was reverse-transcribed to cDNA and profiled with SMART-seq v4. The stimulated dataset contains 254 samples, including samples from 47 older-adult and 45 young-adult participants; the corresponding unstimulated whole-blood dataset contains 836 samples. | Smithmyer et al.,  *Science Translational Medicine*  (2025), [ doi:10.1126/scitranslmed.adt4605 ]( https://doi.org/10.1126/scitranslmed.adt4605 ) |
| T-cell RVD                                  |                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      | [GSE236422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236422)                                                                         |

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

## Workflow

![](rulegraph.svg)