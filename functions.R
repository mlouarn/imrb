library(Seurat)
library(tibble)
library(dplyr)
library(stringr)
library(readr)
library(Rphenograph)

library(patchwork) # install.packages('patchwork')
library(UCell) # BiocManager::install("UCell")
library(scCustomize) # install.packages("scCustomize")
library(ggpointdensity) # install.packages("ggpointdensity") #devtools::install_github("LKremer/ggpointdensity")

#list of signature genes
# signatures_mouse = read.csv("~/Documents/Alexandre_mouse/Done/signature.v1.csv")
# signatures_mouse = signatures_mouse[signatures_mouse$Keep_for_initial_screening=='y',]
# signatures_mouse_b = read.csv("~/Documents/Alexandre_mouse/signature_boissonnas.v1.csv")
# genes_signature = unique(c(signatures_mouse$Signature_gene_mouse.style_symbol,signatures_mouse_b$Signature_genes))

add_signatures_ortho <- function(obj_seurat, signature_file, level_signature){
  for(tissue in as.list(unique(signature_file[level_signature]))[[1]]){
    genes = signature_file[signature_file[level_signature]==tissue,]$gene
    ortho = findOrthologsHsMm(from_filters = "hgnc_symbol",
                              from_values = genes ,
                              to_attributes = "external_gene_name")
    genes_mouse = ortho$external_gene_name
    print(tissue)
    obj_seurat <- AddModuleScore_UCell(obj_seurat,
                                       assay= 'RNA',
                                      features = list(genes_mouse),
                                      name = tissue)
    obj_seurat[[as.character(tissue)]] <- obj_seurat[[paste0('signature_1',tissue,'_human',)]]
  }
  gc()
  return(obj_seurat)
}

add_signatures_mouse <- function(obj_seurat, signature_file, level_signature){
  for(tissue in as.list(unique(signature_file[level_signature]))[[1]]){
    if (tissue!=""){
      genes_mouse = signature_file[signature_file[level_signature]==tissue,]$Signature_gene_mouse.style_symbol
      print(tissue)
      obj_seurat <- AddModuleScore_UCell(obj_seurat,
                                         assay= 'RNA',
                                         features = list(genes_mouse),
                                         name = tissue)
      obj_seurat[[as.character(tissue)]] <- obj_seurat[[paste0('signature_1',tissue)]]
    }
  }
  gc()
  return(obj_seurat)
}
add_signatures_human <- function(obj_seurat, signature_file, level_signature){
  for(tissue in as.list(unique(signature_file[level_signature]))[[1]]){
    if (tissue!=""){
      human_mouse = signature_file[signature_file[level_signature]==tissue,]$Vizgen_Gene
      print(tissue)
      obj_seurat <- AddModuleScore_UCell(obj_seurat,
                                         assay= 'RNA',
                                         features = list(human_mouse),
                                         name = tissue)
      obj_seurat[[as.character(tissue)]] <- obj_seurat[[paste0('signature_1',tissue)]]
    }
  }
  gc()
  return(obj_seurat)
}


seurat_analyse <- function(obj_seurat){
  obj_seurat[["percent.mt"]] <- PercentageFeatureSet(obj_seurat, pattern = "^mt-")
  obj_seurat <- subset(obj_seurat, subset = nFeature_RNA > 200& percent.mt <= 20)
  obj_seurat <- NormalizeData(obj_seurat, normalization.method = "LogNormalize", scale.factor = 10000)
  obj_seurat <- FindVariableFeatures(obj_seurat, selection.method = "vst", nfeatures = 2000)
  all.genes <- rownames(obj_seurat)
  obj_seurat <- ScaleData(obj_seurat, features = all.genes)
  
  obj_seurat <- RunPCA(obj_seurat, features = VariableFeatures(object = obj_seurat))
  
  obj_seurat <- FindNeighbors(obj_seurat, dims = 1:10)
  obj_seurat <- FindClusters(obj_seurat, resolution = 1)
  obj_seurat <- RunUMAP(obj_seurat, dims = 1:10)
  return(obj_seurat)
}
seurat_integration<- function(list_seurat){
  int.anchors <- FindIntegrationAnchors(object.list = list_seurat, dims = 1:10)
  to_integrate <- Reduce(intersect, lapply(int.anchors@object.list, rownames))
  int.combined <- IntegrateData(anchorset = int.anchors,features.to.integrate=to_integrate, dims = 1:10)
  DefaultAssay(int.combined) <- "RNA"
  int.combined <- JoinLayers(int.combined, assay = "RNA")
  DefaultAssay(int.combined) <- "integrated"
  
  int.combined <- ScaleData(int.combined, verbose = FALSE)
  int.combined <- RunPCA(int.combined, npcs = 50, verbose = FALSE)
  int.combined <- RunUMAP(int.combined, reduction = "pca", dims = 1:10)
  int.combined <- FindNeighbors(int.combined, reduction = "pca", dims = 1:10)
  int.combined <- FindClusters(int.combined, resolution = 1)
  return(int.combined)
}

seurat_integration_sct<- function(merged_seurat){
  merged_seurat <- SCTransform(merged_seurat, vars.to.regress = "percent.mt", verbose = FALSE)
}

find_best_resolution<- function(seurat_obj,level_signature){
  max=0
  best=0
  for(i in seq(0.2,1,0.1)){
    seurat_obj <- FindClusters(seurat_obj, resolution = i)
    states = unique(signatures_mouse[level_signature])[[1]]
    states = states[states != ""]
    clusters = table(seurat_obj[[paste0('integrated_snn_res.',toString(i))]])
    df <- data.frame(matrix(ncol = length(states), nrow = length(clusters)))
    colnames(df)=states
    rownames(df)=as.character(c(0:(length(clusters)-1)))
    print(i)
    for(tissue in as.list(states)){
      a <- DotPlot(object = seurat_obj, features = tissue, group.by = paste0('integrated_snn_res.',toString(i)))
      average = a$data$avg.exp.scaled
      df[tissue]= average
    }
    tmp =sum(sapply(df, function(x) sum(x > 2))> 0 ) +#check number of subset with at least 1 cluster expr >2
      sum(sapply(as.data.frame(t(df)), function(x) sum(x > 2))==1)#check number of cluster with 1 subset
    if (tmp>max){
      max=tmp
      best = paste0('integrated_snn_res.',toString(i))
    }
  }
  return(best)
}


seqgeq_file <- function(seurat_obj, list_genes, file_out){
  SG_Header <- read.table("~/Documents/Header_SeqGeq.txt",sep="\t",header=F,row.names=1,check.names = F)
  SG_Header <- unname(SG_Header)
  
  counts_matrix <- as.data.frame(seurat_obj[["RNA"]]$data) %>%
    filter(row.names(.) %in% list_genes)
  umap = t(seurat_obj[["umap"]]@cell.embeddings)
  total = rbind(counts_matrix,umap)
  
  write.table(SG_Header, file = file_out,sep="\t")
  suppressWarnings(write.table(total, file = file_out,sep="\t",append=T))
}

visu_fgsea <- function(objMarkers,DB){
  top_gobp=c()
  gobp=data.frame(matrix(ncol = 1, nrow = 0))
  colnames(gobp)<- c('pathway')
  gobp_NES=data.frame(matrix(ncol = 1, nrow = 0))
  colnames(gobp_NES)<- c('pathway')
  for (clust in unique(objMarkers$cluster)){
    tmp = objMarkers[objMarkers$cluster==clust,]
    tmp$p_val_adj[tmp$p_val == 0] <- min(tmp$p_val_adj[tmp$p_val_adj > 0], na.rm = TRUE)
    rankings <- sign(tmp$avg_log2FC)*(-log10(tmp$p_val_adj)) 
    names(rankings) <- tmp$gene
    
    fgseaRes_gobp <- fgsea(DB, rankings, minSize=15, maxSize=500, nproc=1) %>% as.data.frame()
    rownames(fgseaRes_gobp) <- fgseaRes_gobp$pathway
    gobp_clust = fgseaRes_gobp %>% as.data.frame() %>% dplyr::select('pathway',"padj")
    colnames(gobp_clust)<- c('pathway',clust)
    gobp = merge(gobp, gobp_clust,by.x='pathway', all = TRUE)
    gobp_clust = fgseaRes_gobp %>% as.data.frame() %>% dplyr::select('pathway',"NES")
    colnames(gobp_clust)<- c('pathway',clust)
    gobp_NES = merge(gobp_NES, gobp_clust,by.x='pathway', all = TRUE)
    
    fgseaRes_gobp = fgseaRes_gobp[fgseaRes_gobp$padj<=0.05,]
    top5_gobp = fgseaRes_gobp[order(fgseaRes_gobp$padj), ] %>% slice_head(n = 5)
    top_gobp = c(top_gobp, top5_gobp$pathway)
  }
  top_gobp=unique(top_gobp)
  gobp_plot = gobp[gobp$pathway %in% top_gobp,]
  gobp_plot_NES = gobp_NES[gobp_NES$pathway %in% top_gobp,]
  newList <- list("top" = top_gobp, "padj" = gobp_plot,"NES" = gobp_plot_NES)
  return(newList)
}


FindPhenograph = function(object, k=30, cluster.name='pheno_clusters', reduction='pca'){
  #' Works like FindClusters
  mtx = object@reductions[[reduction]]@cell.embeddings
  pheno_out = Rphenograph(mtx, k=k)
  pheno_clusters = factor(membership(pheno_out[[2]]))
  names(pheno_clusters) = rownames(mtx)
  object@meta.data[cluster.name] = pheno_clusters
  return(object)
}

export_to_sg = function(seu, output_sg_file, genes_to_export, reductions, metadata_columns){
  #' Export a Seurat object to SeqGeq
  #'
  #' From a seurat object export the data matrix and selected reductions and metadata to a SeqGeq file 
  #' If there is an ADT layer will also export the ADT data matrix
  #' @param seu the seurat object
  #' @param output_sg_file the path of the output seqgeq .txt file
  #' @param genes_to_export vector of genes to export
  #' @param reductions vector of reductions like c("umap")
  #' @param metadata_columns vector of metadata like c("orig.ident"), the metadata needs to be numeric-transformable because SeqGeq can only read numeric values
  #' 

  ## keep only the keys to meta.data and reductions that are in the seurat object
  reductions = reductions[which(reductions %in% names(seu@reductions))]
  metadata_columns = metadata_columns[which(metadata_columns %in% colnames(seu@meta.data))]

  
  message("reading to dense matrix")
  counts_matrix = as.data.frame(Matrix::t(seu[["RNA"]]$data[rownames(seu) %in% genes_to_export,])) ## Matrix::t can deal with sparse
  # has_ADT = "ADT" %in% names(seu@assays)
  # if (has_ADT) {
  #  ADT_matrix = as.data.frame(Matrix::t(seu[["ADT"]]$data))
  #  counts_matrix = rownames_to_column(counts_matrix,"barcode")%>%
  #    left_join(rownames_to_column(ADT_matrix, "barcode"), by = "barcode")%>%
  #    column_to_rownames("barcode")
  # }
  message("reading reductions")
  df_reductions = seu@reductions[reductions]%>%
    lapply(.,function(reduc){return(as.data.frame(reduc@cell.embeddings))})%>%
    bind_cols()
  message("reading metadata")
  df_metadata = seu@meta.data[metadata_columns]
  
  message("concatenating")
  df = bind_cols(list(df_reductions, df_metadata, counts_matrix))%>%
    t()%>%as.data.frame() 
  # we only transpose now because it is faster (avoids the need to convert the types of metadata) 
  
  
  message("writing")
  SG_HEADER = c("", "Expression", "ParamsInRows", "Ic", "Iv", "")%>%
    data.frame(.,row.names = c("[Metadata]", "$DataType", "$Organization", "$ParamTypes", "$EventTypes", "[Data]"))%>%
    unname()
  write.table(SG_HEADER, file = output_sg_file, sep="\t")
  write.table(df, file = output_sg_file, sep="\t", append=T)
}


seurat_reintegration <- function(seu, name_cca = "cca", name_umap = "umap", npcs=50, ndim=50){
  #' uses seurat v5 integration
  seu[['RNA']] <- split(seu[['RNA']], f = seu$orig.ident)
  
  seu <- NormalizeData(seu)
  seu <- FindVariableFeatures(seu)
  seu <- ScaleData(seu)
  seu <- RunPCA(seu, npcs=npcs)
  seu <- IntegrateLayers(object = seu, method = CCAIntegration, 
                         orig.reduction = "pca", new.reduction = name_cca,
                         k.weight=30, verbose = FALSE)
  seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
  seu <- FindNeighbors(seu, reduction = name_cca,
                       dims = 1:ndim)
  seu <- RunUMAP(seu, dims = 1:ndim, 
                 reduction = name_cca, 
                 min.dist = 0.05, reduction.name = name_umap)
  return(seu)
}


extract_cellids_from_SG = function(SG_file){
  # SG_df = read.csv(SG_file, skip = 5, header = T) -> adds X to the start of every column name
  SG_df = read_csv(SG_file, skip = 5)
  cellids = colnames(SG_df)[2:length(colnames(SG_df))]
  return(cellids)
}

fix_cellids = function(cellids, seu){
  if (length(intersect(colnames(seu), cellids))==0){
    # SG replaces - with . we have to change it back if the original had -
    cellids = str_replace_all(cellids, "\\.", "-")
  }
  return(cellids)
}

#' subset a seurat object with the cells in a csv SeqGeq file
#' @param seu seurat object
#' @param SG_file the path to the csv SeqGeq file
subset_seurat_from_SG = function(seu, SG_file){
  cellids = extract_cellids_from_SG(SG_file)
  cellids = fix_cellids(cellids, seu)
  return(subset(seu, cells = cellids))
}




DensityPlot = function(seu, reduction = "umap"){
  dimreduc = seu@reductions[[reduction]]@cell.embeddings
  x_label = colnames(dimreduc)[1]
  y_label = colnames(dimreduc)[2]
  p = ggplot(mapping = aes(x = dimreduc[,1], y = dimreduc[,2]))+
    geom_pointdensity()+
    paletteer::scale_color_paletteer_c("ggthemes::Red-Green-Gold Diverging", direction = -1)+
    theme_classic()+
    theme(plot.title = element_text(face="bold"))+
    labs(x = x_label, y = y_label, title = "Density")
  return(p)
}

#' for the layout function, to plot multiple feature plots with a better paletteer coloring
.FeaturePlot_color = function(features, seu, reduction){
  p = FeaturePlot(seu, features = features, order = T, reduction = reduction)+
    paletteer::scale_color_paletteer_c("ggthemes::Red-Green-Gold Diverging", direction = -1)
  return(p)
}
#' for the layout function, to plot multiple feature density plots with a better paletteer coloring
.DensityFeaturePlot_color = function(features, seu, reduction){
  p = Plot_Density_Custom(seu, features, reduction = reduction)+
    paletteer::scale_color_paletteer_c("ggthemes::Red-Green-Gold Diverging", direction = -1)
  return(p)
}

#' make FeaturePlots for each signature
#' and DimPlot for each metadata specified, 
#' and a cell density plot
#' all with good colors
#' returns a ggplot object that can be saved with ggsave
#' @param signatures_to_plot a vector of the signatures (obtained with Ucell) or the genes to plot
#' @param metadata_to_plot a vector of all the metadatas to plot (like orig.ident, or seurat_clusters)
plot_full_layout = function(seu, reduction="umap", 
                           signatures_to_plot=rownames(seu)[1:4], 
                           metadata_to_plot="orig.ident"){
  ggps_signature = lapply(signatures_to_plot, .FeaturePlot_color, seu)
  ggp_density = DensityPlot(seu, reduction = reduction)
  ggps_metadata = lapply(metadata_to_plot, function(metadata, seu){
    if (nrow(unique(seu@meta.data[metadata]))>22){
      return(DimPlot(seu, group.by = metadata))
      }
    else {
      return(DimPlot(seu, group.by = metadata)+
                       paletteer::scale_color_paletteer_d("Polychrome::kelly"))
    }
  }, seu)
  final_ggp = wrap_plots(Reduce(c, list(ggps_signature, ggp_density, ggps_metadata)))
  return(final_ggp)
}

#' make density FeaturePlots (scCustomize::Plot_Density_Custom) for each signature
#' and DimPlot for each metadata specified, 
#' and a cell density plot
#' all with good colors
#' returns a ggplot object that can be saved with ggsave
#' @param signatures_to_plot a vector of the signatures (obtained with Ucell) or the genes to plot
#' @param metadata_to_plot a vector of all the metadatas to plot (like orig.ident, or seurat_clusters)
plot_full_layout_density = function(seu, reduction="umap", 
                            signatures_to_plot=rownames(seu)[1:4], 
                            metadata_to_plot="orig.ident"){
  ggps_signature = lapply(signatures_to_plot, .DensityFeaturePlot_color, seu=seu, reduction=umap_name)
  ggp_density = DensityPlot(seu)
  ggps_metadata = lapply(metadata_to_plot, function(metadata, seu){
    if (nrow(unique(seu@meta.data[metadata]))>22){
      return(DimPlot(seu, group.by = metadata))
    }
    else {
      return(DimPlot(seu, group.by = metadata)+
               paletteer::scale_color_paletteer_d("Polychrome::kelly"))
    }
  }, seu)
  final_ggp = wrap_plots(Reduce(c, list(ggps_signature, ggp_density, ggps_metadata)))
  return(final_ggp) 
}

#' @param signatures_to_plot a vector of the signatures (obtained with Ucell) or the genes to plot
plot_signatures = function(seu = seu, reduction="umap", 
                            signatures_to_plot=rownames(seu)[1:4]){
  ggps_signature = lapply(signatures_to_plot, .FeaturePlot_color, seu=seu, reduction=reduction)
  return(wrap_plots(ggps_signature))
}


#' @param metadata_to_plot a vector of all the metadatas to plot (like orig.ident, or seurat_clusters)
plot_metadata = function(seu = seu, reduction="umap", 
                           metadata_to_plot=c("orig.ident"), ncol=4){
  # ggps_signature = purrr::map(.x=metadata_to_plot,
  #                             .f=~DimPlot(seu,
  #                                      reduction=reduction,
  #                                      group.by=.x))
  ggps_signature = purrr::map(.x=metadata_to_plot,
                              .f=\(x) DimPlot(seu,
                                           reduction = reduction,
                                           group.by = x))
  return(wrap_plots(ggps_signature, ncol=ncol))
}

#' extract the signatures from a vector of csv files 
#' csv files with a single column (no title) with just a list of genes
#' with the name of the signature as the filename
#' like the signatures for SeqGeq
#' outputs a named list containing the signatures
#' can be used directly with UCell:
#' seu = AddModuleScore_UCell(seu, features = list_signatures, name=NULL)
csv2signature = function(csv_signature_files){
  signature_names = str_extract(basename(csv_signature_files), ".*(?=\\.csv)")
  signature_names = paste0("signature_", signature_names)
  signature_df = lapply(csv_signature_files, read.csv, header=F)
  list_signatures = lapply(signature_df, unlist, use.names=F)
  names(list_signatures) = signature_names
  return(list_signatures)
}

prep_DEG = function(DEG){
  logFC = DEG$avg_log2FC
  names(logFC) = rownames(DEG)
  logFC = sort(logFC, decreasing = T)
  return(logFC)
}

#'choose a prefix such as "data/94_patient_695-7001N5_" for 
#'"data/94_patient_695-7001N5_matrix.mtx" "94_patient_695-7001N5_features.tsv" "94_patient_695-7001N5_barcodes.tsv"
#'it will find the three files from the prefix and return a seurat object
#'
#'matrix_filepath = list.files("data", pattern = "matrix.mtx", full.names = T)
#'prefixes = str_extract(matrix_filepath, ".*(?=matrix.mtx)")
#'sample_ids = paste0("patient_", str_extract(prefixes, "[0-9]+(?=_patient)"))
#'list_seu = mapply(import10X, prefix = prefixes, project_id = sample_ids)
import10X = function(prefix, project_id="SeuratProject"){
  possible_files = list.files(dirname(prefix), pattern = basename(prefix), full.names = T)
  mtx_file = str_subset(possible_files, "matrix")
  barcode_file = str_subset(possible_files, "barcodes|cellids")
  feature_file = str_subset(possible_files, "features|genes")
  feature_types = read.table(feature_file, sep = "\t")$V3
  
  message(paste("importing", feature_file, barcode_file, mtx_file)) # to stderror
  mtx = ReadMtx(mtx = mtx_file, cells = barcode_file, features = feature_file, unique.features = F) # not unique, so we can remove the prot names (which might have the same gene name)
  counts = mtx[which(feature_types=="Gene Expression"),]
  adt = mtx[which(feature_types!="Gene Expression"),] # could be "Antibody Capture" or "Custom" 
  seurat_obj = CreateSeuratObject(counts = counts, project = project_id, assay = "RNA")
  if (nrow(adt)!=0){
    seurat_obj[["ADT"]] = CreateAssay5Object(adt)
  }
  return(seurat_obj)
}

seurat_filter = function(seu){
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")
  seu <- subset(seu, subset = nFeature_RNA > 200 & percent.mt <= 20)
  return(seu)
}