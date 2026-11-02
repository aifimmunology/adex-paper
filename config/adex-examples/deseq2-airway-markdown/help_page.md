# Airway Bulk RNA-Seq
<p style="font-size: 1.2em; color: gray; margin-top: -0.8rem;">Dexamethasone response in human airway smooth muscle cells</p>

---

**The question**: How does dexamethasone, an anti-inflammatory glucocorticoid, change gene expression in human airway smooth muscle cells?

**What was done**: Primary airway smooth muscle cell lines from four donors were treated with 1 μM dexamethasone for 18 hours. Each donor also had an untreated control, giving eight RNA-Seq samples in a paired design. The dataset is from [Himes et al. (2014; GEO: GSE52778)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4057123/).

**In this app**: Explore differential gene expression between dexamethasone-treated and untreated samples, accounting for donor cell line.

---

# Methods

This experiment's [counts matrix](https://raw.githubusercontent.com/BRITE-REU/programming-workshops/refs/heads/master/source/workshops/02_R/files/airway_metadata.csv) and [metadata](https://raw.githubusercontent.com/BRITE-REU/programming-workshops/refs/heads/master/source/workshops/02_R/files/airway_scaledcounts.csv) were downloaded programmatically. Samples were subset to the relevant samples followed by differential expression analysis via DESeq2 using the design formulas:

```csv
Design,Contrast,Group1,Group2
~dex + celltype,dex,treated,control
~dex + celltype,celltype,N61311,N052611
~dex + celltype,celltype,N61311,N080611
~dex + celltype,celltype,N61311,N061011
~dex + celltype,celltype,N052611,N080611
~dex + celltype,celltype,N052611,N061011
~dex + celltype,celltype,N080611,N061011
```

Where each row is one analyses. The CSV output for each analyses were labeled with the Contrast, Group1, and Group2 covariates followed by concatenation to one large CSV file per study and method. Application configuration was specified via `config/template.json`, followed by `pixi run python preprocess.py` and then `pixi run python app.py`.

---

# Contributions

Please see the following paper for full recognition of the teams involved:

> Himes BE, Jiang X, Wagner P, Hu R, Wang Q, Klanderman B, Whitaker RM, Duan Q, Lasky-Su J, Nikolos C, Jester W, Johnson M, Panettieri RA Jr, Tantisira KG, Weiss ST, Lu Q. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. PLoS One. 2014 Jun 13;9(6):e99625. doi: 10.1371/journal.pone.0099625. PMID: 24926665; PMCID: PMC4057123.

---

**About this message**: The contents of this message can be defined by editing the file `assets/markdown/startup_modal.md`.