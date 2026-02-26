deg = read.csv("microglia_deg.csv")
deg$abs = abs(deg$avg_log2FC)
deg1 = deg[deg$abs > 0.5, ]
deg1$padj = p.adjust(deg1$p_val, "BH")
deg2 = deg1[deg1$padj < 0.05, ]

library("colorspace")
library("stringi")
library("DOSE")
library("clusterProfiler")
library("org.Hs.eg.db")
library("enrichplot")
library(AnnotationDbi)  # 加载 AnnotationDbi
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)
upgene = deg2$gene
gene_entrez = bitr(upgene, fromType = "SYMBOL",
                   toType = "ENTREZID",
                   OrgDb = "org.Mm.eg.db")#get entrezid
kegg_enrich = enrichKEGG(gene = gene_entrez$ENTREZID , organism = 'mmu', keyType = "ncbi-geneid",
                         pAdjustMethod = "BH",
                         pvalueCutoff = 0.05, qvalueCutoff = 0.2)
result1 = kegg_enrich@result

for (i in 1:nrow(result1)){
  geneid0 = result1[i, "geneID"]
  geneid1 = strsplit(geneid0, split = "/")
  geneid1 = as.numeric(geneid1[[1]])
  geneid2 = gene_entrez[gene_entrez$ENTREZID %in% geneid1, ]$SYMBOL
  result1[i, "genename"] = paste0(geneid2, collapse = ";")
}
write.csv(deg2, "microglia_deg1.csv")
write.csv(result1, "microglia_kegg.csv")