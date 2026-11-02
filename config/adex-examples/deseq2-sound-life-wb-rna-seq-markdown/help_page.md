# Sound Life Longitudinal Data
<p style="font-size: 1.2em; color: gray; margin-top: -0.8rem;">Ex-vivo whole-blood treatment with LPS, PolyIC, and SEB for 24 hours</p>

---

**The question**: The study asks how much healthy people's immune systems differ from one another. That matters because healthy people respond differently to immune diseases and to vaccines, and knowing the normal range helps scientists see what goes wrong in autoimmune disease.

**What was done**: The project enrolled 100 adults with no known chronic diseases in two age groups, 25–35 and 55–65. Each person came in for 10 study visits over two years. In addition to using mass cytometry and Olink plasma proteomics to profile immune cells, the team stimulated whole blood samples with LPS, PolyIC, and SEB followed by RNA-Seq to investigate cellular response.

**In this app**: This dashboard shows the results of two analyses in the RNA-Seq experiment:
* Differential results of whole-blood perturbation with LPS, PolyIC, and SEB versus Null (no) treatment.
* Differential results of gene expression between Day7 and Day0 time points.

---

# Methods

This experiment's count matrix and metadata can be found in the file `sound-life_whole-blood_ex-vivo-stim.h5ad` file via this [link](https://apps.allenimmunology.org/aifi/insights/dynamics-imm-health-age/downloads/bulk-rna/). The counts matrix and metadata sheet were subset to relevant samples followed by differential expression analysis (DESeq2) using the design formulas:

```csv
Design,Contrast,Group1,Group2
~geo.stimulation + sample.visitName,geo.stimulation,LPS,Null
~geo.stimulation + sample.visitName,geo.stimulation,SEB,Null
~geo.stimulation + sample.visitName,geo.stimulation,PolyIC,Null
~geo.stimulation + sample.visitName,geo.stimulation,LPS,SEB
~geo.stimulation + sample.visitName,geo.stimulation,LPS,PolyIC
~geo.stimulation + sample.visitName,geo.stimulation,SEB,PolyIC
~geo.stimulation + sample.visitName,sample.visitName,Flu.Year.1.Day.7,Flu.Year.1.Day.0
```

Where each row is one analysis. The CSV output for each analyses were labeled with the Contrast, Group1, and Group2 covariates followed by concatenation to one large CSV file per study and method. Application configuration was specified via `config/template.json`, followed by `pixi run python preprocess.py` and then `pixi run python app.py`.

---

# Contributions

Please see the following paper for full recognition of the teams involved:

> Megan E. Smithmyer et al., Longitudinally stable T cell function and innate immune activation distinguish healthy adult immunotypes.Sci. Transl. Med.17,eadt4605(2025).DOI:[10.1126/scitranslmed.adt4605](https://doi.org/10.1126/scitranslmed.adt4605)

---

**About this message**: The contents of this message can be defined by editing the file `assets/markdown/startup_modal.md`.