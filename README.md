# ADEX Paper

This repository provides example differential analysis followed by data visualization using ADEX. The workflow is written and executed using [SnakeMake](https://snakemake.readthedocs.io/en/stable/).

The following datasets were used in this analysis:
> **airway**: four cell lines of airway smooth muscles were treated with 1 uM dexamethasone for 18 hours to reduce inflammation followed by bulk RNA-Seq. Additional detail can be found in PubMed entry 24926665.

> **Sound Life whole-blood ex-vivo perturbation**: As part of the Sound Life longitudinal study of immune health and aging, whole blood was collected at three visits into TruCulture tubes under control and stimulation conditions. The perturbations were *Staphylococcus aureus* enterotoxin B (SEB; 0.4 μg/mL), lipopolysaccharide (LPS; 1 ng/mL), and polyinosinic:polycytidylic acid (poly I:C; 20 μg/mL). Bulk RNA was reverse-transcribed to cDNA and profiled with SMART-seq v4. The stimulated dataset contains 254 samples, including samples from 47 older-adult and 45 young-adult participants; the corresponding unstimulated whole-blood dataset contains 836 samples.See the [study data and methods](https://apps.allenimmunology.org/aifi/insights/dynamics-imm-health-age/downloads/bulk-rna/) and Smithmyer et al., *Science Translational Medicine* (2025), [doi:10.1126/scitranslmed.adt4605](https://doi.org/10.1126/scitranslmed.adt4605) for additional insights.

The pipeline is responsible for the following steps:
1. Downloading and formatting of counts matrix and metadata per study.
2. Differential analysis using 3 DE programs: DESeq2, limma, and edgeR.
    a. For each differential results, individual tests were given additional covariate columns followed by data aggregation.
3. Automatic git clone of the ADEX codebase.

Visualization configuration of each analysis was done manually to account for different experimental schemes.

# Table of Contents

| Modality     | Design                                     | DE Program             | Dataset                               | Link |
|--------------|--------------------------------------------|------------------------|---------------------------------------|------|
| Bulk RNA-Seq | ~dex + celltype                            | DESeq2                 | airway                                | Link |
| Bulk RNA-Seq | ~dex + celltype                            | limma                  | airway                                | Link |
| Bulk RNA-Seq | ~dex + celltype                            | edgeR                  | airway                                | Link |
| Bulk RNA-Seq | ~dex + celltype                            | DESeq2 + limma + edgeR | airway                                | Link |
| Bulk RNA-Seq | ~geo.stimulation + sample.VisitName        | DESeq2                 | Sound Life Whole-Blood Perturbation   | Link |
| Bulk RNA-Seq | ~geo.stimulation + sample.VisitName        | limma                  | Sound Life Whole-Blood Perturbation   | Link |
| Bulk RNA-Seq | ~geo.stimulation + sample.VisitName        | edgeR                  | Sound Life Whole-Blood Perturbation   | Link |
| Bulk RNA-Seq | ~geo.stimulation + sample.VisitName        | DESeq2 + limma + edgeR | Sound Life Whole-Blood Perturbation   | Link |

# Workflow

![](rulegraph.svg)