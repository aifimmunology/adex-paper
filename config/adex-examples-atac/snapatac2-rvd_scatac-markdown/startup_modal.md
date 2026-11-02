# Chromatin accessibility of T-cells treated with RVD

---

**The question:** patients newly diagnosed with multiple myeloma are often treated with a three-drug combination therapy of lenalidomide (Revlimid), bortezomib (Velcade), and dexamethasone (also known as RVD). Collectively, these drugs boost the immune system to attack cancer cells, reduce proliferation of myeloma cells, and decrease inflammation. In this project, we asked the question: how do individual RVD drugs affect the epigenetic landscapes of standard human T-cell subtypes?

**What was done:** human T-cells were treated _in vitro_ with individual RVD drugs for 0h, 24h, and 72h. Cellular mRNA transcripts, cell surface epitopes, and chromatin accessibility profiles were profiled using the trimodal single-cell genomics method [TEA-Seq](https://elifesciences.org/articles/63632). After sequencing, reads were aligned to hg38 genome, clustered, and pseudo-bulked by cell type. Differential results were calculated between drug treatment and control using snapatac2.

**In this app:** this dashboard focuses on the differential chromatin accessibility results in T-cells treated with a VRD drug or DMSO control for 24h.

---

**About this page:** The contents of this page can be defined by editing the file `assets/markdown/help_page.md`.

**About this app:** This is an example application that combines results from two separate analyses into one visualization.