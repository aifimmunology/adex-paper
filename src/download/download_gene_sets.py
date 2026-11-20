import gseapy as gp

GENE_SET = "MSigDB_Hallmark_2020"

gene_sets = gp.get_library(name=GENE_SET, organism="Human")

with open(snakemake.output[0], "w") as f:
    for term, genes in gene_sets.items():
        f.write("\t".join([term, ""] + genes) + "\n")
