####Here R 


###Here PYTHON
adata = sc.read_h5ad("TEST.h5ad")
adata.obsp["connectivities"] = adata.obsp["connectivities"].tocsr()
adata.obsp["distances"] = adata.obsp["distances"].tocsr()
adata.uns["neighbors"] = {"connectivities_key": "connectivities",
    "distances_key": "distances",
    "params": {
        "n_neighbors": 20,  # match your Seurat FindNeighbors k.param
        "method": "umap",
        "random_state": 0,
        "metric": 'cosine'
    },
}
adata.uns["umap"]={"params": {"a": 1.5769434602912036, "b": 0.8950608779947933}}

stdev = pd.read_csv("seurat_pca_stdev.csv").iloc[:, 0].to_numpy()
variances = stdev**2
adata.uns["pca"] = {"params": {"zero_center": True, "use_highly_variable": False, "mask_var": None},
    "variance": variances,
    "variance_ratio": variances / np.sum(variances),
}
adata.varm["PCs"] = adata.varm["pca"]
