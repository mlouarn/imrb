source('/home/marine-louarn/imrb/packages.R')
source('/home/marine-louarn/imrb/functions.R')

setwd('/home/marine-louarn/Documents/PDAC/')

ref_mreg <- readRDS('20211018_MigrDC_Verse_Reference_Prep.rds')
ref_DC <- readRDS('Reference_mDC_Verse.rds')
PDAC_DC <- readRDS('humanPDAC_integrated_total_DC.rds')

anchors <- FindTransferAnchors(
  reference = ref_DC,
  query = PDAC_DC,
  normalization.method = "LogNormalize",
  dims = 1:50,
  reference.reduction = 'pca'
)

PDAC_DC <- MapQuery(
  anchorset = anchors,
  query = PDAC_DC,
  reference = ref_DC,
  refdata = list(
    CellType = "CellType.MirgDC.1.DC1.2.DC2.3.MacoMono.4",
    DC.Phenograph.Clusters = "DC.Phenograph.Clusters"
  ), reduction.model = "umap"
)

p3 <- DimPlot(PDAC_DC, reduction = "umap", group.by = "predicted.DC.Phenograph.Clusters", label = TRUE, label.size = 3, repel = TRUE,cols=DiscretePalette(28,palette='polychrome'))+ NoLegend() 
p4 <- DimPlot(PDAC_DC, reduction = "umap", group.by = "RNA_snn_res.0.6", label = TRUE, label.size = 3, repel = TRUE,cols=DiscretePalette(28,palette='polychrome'))+ NoLegend() 
p1 <- DimPlot(ref_DC, reduction = "umap", group.by = "DC.Phenograph.Clusters", label = TRUE, label.size = 3,
              repel = TRUE,cols=DiscretePalette(28,palette='polychrome')) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(PDAC_DC, reduction = "ref.umap", group.by = "predicted.DC.Phenograph.Clusters", label = TRUE,
        label.size = 3, repel = TRUE,cols=DiscretePalette(28,palette='polychrome')) + NoLegend() + ggtitle("Query transferred labels")
p1 + p2 + p3 +p4

df = as.data.frame(PDAC_DC$predicted.DC.Phenograph.Clusters)
tmp = as.data.frame(PDAC_DC$RNA_snn_res.0.6)
df$Cluster = tmp[[1]]
colnames(df) <- c("DC_Phenograph","Cluster_06")

ggplot(data=df, aes(x = Cluster_06, fill = DC_Phenograph)) +
  geom_bar(position = "fill",stat="count") +
  scale_y_continuous(labels = scales::percent)  +
  geom_text(aes(label=signif(..count.. / tapply(..count.., ..x.., sum)[as.character(..x..)]*100, digits=2)),    stat="count",
                position=position_fill(vjust=0.5))




PDAC_mreg_inf <- subset(PDAC_DC, subset = predicted.CellType %in% c(1))

anchors <- FindTransferAnchors(
  reference = ref_mreg,
  query = PDAC_mreg_inf,
  normalization.method = "LogNormalize",
  dims = 1:50,
  reference.reduction = 'pca'
)

PDAC_mreg_inf <- MapQuery(
  anchorset = anchors,
  query = PDAC_mreg_inf,
  reference = ref_mreg,
  refdata = list(
    Subset = "Subset"
  ),
)

#DimPlot(PDAC_mreg_inf, reduction = "umap", group.by = "predicted.Subset", label = TRUE, label.size = 3, repel = TRUE)
p3 <- DimPlot(PDAC_mreg_inf, reduction = "umap", group.by = "predicted.Subset", label = TRUE, label.size = 3, repel = TRUE,cols=DiscretePalette(28,palette='polychrome'))+ NoLegend() 
p4 <- DimPlot(PDAC_mreg_inf, reduction = "umap", group.by = "RNA_snn_res.0.6", label = TRUE, label.size = 3, repel = TRUE,cols=DiscretePalette(28,palette='polychrome'))+ NoLegend() 
p1 <- DimPlot(ref_mreg, reduction = "umap", group.by = "Subset", label = TRUE, label.size = 3,
              repel = TRUE,cols=DiscretePalette(28,palette='polychrome')) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(PDAC_mreg_inf, reduction = "ref.umap", group.by = "predicted.Subset", label = TRUE,
              label.size = 3, repel = TRUE,cols=DiscretePalette(28,palette='polychrome')) + NoLegend() + ggtitle("Query transferred labels")
p1 + p2 + p3 +p4

counts_matrix_full <- as.data.frame(PDAC_mreg_inf[["RNA"]]$data) 

umap = t(PDAC_mreg_inf[["umap"]]@cell.embeddings)
dataset=PDAC_mreg_inf$dataset
patient=PDAC_mreg_inf$patient
cluster06 = PDAC_mreg_inf$RNA_snn_res.0.6
tissu=PDAC_mreg_inf$tissus_paper
mrg.subset =PDAC_mreg_inf$predicted.Subset
source('for_seqgeq.R')

total = rbind(counts_matrix_full,umap,dataset,patient,tissu,cluster06,mrg.subset)
rownames(total)[rownames(total) == "44271"] <- "Dataset"
rownames(total)[rownames(total) == "44272"] <- "Patient"
rownames(total)[rownames(total) == "44273"] <- "Tissue"
rownames(total)[rownames(total) == "44274"] <- "Cluster.res0.6"
rownames(total)[rownames(total) == "44275"] <- "Subset_mregDC"
write.table(SG_Header, file = "humanPDAC_infered_mreg.txt",sep="\t")
suppressWarnings(write.table(total, file = "humanPDAC_infered_mreg.txt",sep="\t",append=T))
