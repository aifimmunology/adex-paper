# Chromatin accessibility of T-cells treated with RVD

---

**The question:** patients newly diagnosed with multiple myeloma are often treated with a three-drug combination therapy of lenalidomide (Revlimid), bortezomib (Velcade), and dexamethasone (also known as RVD). Collectively, these drugs boost the immune system to attack cancer cells, reduce proliferation of myeloma cells, and decrease inflammation. In this project, we asked the question: how do individual RVD drugs affect the epigenetic landscapes of standard human T-cell subtypes?

**What was done:** human T-cells were treated _in vitro_ with individual RVD drugs for 0h, 24h, and 72h. Cellular mRNA transcripts, cell surface epitopes, and chromatin accessibility profiles were profiled using the trimodal single-cell genomics method [TEA-Seq](https://elifesciences.org/articles/63632). After sequencing, reads were aligned to hg38 genome, clustered, and pseudo-bulked by cell type. Differential results were calculated between drug treatment and control using snapatac2.

**In this app:** this dashboard focuses on the differential chromatin accessibility results in T-cells treated with a RVD drug or DMSO control for 24h.

---

# Methods

scATAC fragment files from 24hr-treated cells ([GSE236422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236422)) and [associated metadata](https://github.com/aifimmunology/repro-vrd-tea-seq/raw/refs/heads/development/tables/output/Supp-Table-02_cell_metadata_2023-10-30.csv.gz) were downloaded, and then grouped by treatment and cell type. Within each cell type, peaks were called using `snap.tl.macs3(groupby='treatment')`, merged by `snap.tl.merge_peaks`, and differential analysis was facilitated by `snap.tl.diff_test(..., min_log_fc=0.25 min_pct=0.10)` using peaks found in either drug or control-treated conditions. Peaks with adjusted pvalue < 0.01 were kept, and covariate columns were appended to differential results CSV files before aggregation with ADEX for visualization shown below:

```
snapatac2_columns,...,Contrast,Group1,Group2
peak1,...,treatment,lenalidomide,dmso
peak2,...,treatment,bortezomib,dmso
peak3,...,treatment,dexamethasone,dmso
...
```

Where each row is one peak. ADEX configuration was manually specified via config/template.json, followed by `pixi run python preprocess.py` and then `pixi run python app.py`.

---

**About this page:** The contents of this page can be defined by editing the file `assets/markdown/help_page.md`.

**About this app:** This is an example application that combines results from two separate analyses into one visualization.