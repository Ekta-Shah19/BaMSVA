import numpy as np
import pandas as pd
import scanpy as sc
import scipy as sci
from scipy.sparse import csr_matrix
import os
import SEACells
import time
import sys


## Function to learn SEACells
def learn_seacells(ad, n_SEACells=10):
    build_kernel_on = "X_pca"
    n_waypoint_eigs = min(5, round(0.05 * ad.n_obs))
    nn = round(0.05 * ad.n_obs)
    print(f"Number of SEACells: {n_SEACells}")

    model = SEACells.core.SEACells(
        ad,
        build_kernel_on=build_kernel_on,
        n_SEACells=n_SEACells,
        n_neighbors=nn,
        n_waypoint_eigs=n_waypoint_eigs,
        convergence_epsilon=1e-5,
    )
    model.construct_kernel_matrix()
    # M = model.kernel_matrix

    model.initialize_archetypes()
    model.fit(min_iter=10, max_iter=200)

    print(f"Ran for {len(model.RSS_iters)} iterations")
    for _ in range(5):
        model.step()
    print(f"Ran for {len(model.RSS_iters)} iterations")

    SEACell_ad = SEACells.core.summarize_by_SEACell(
        ad, SEACells_label="SEACell", summarize_layer="counts"
    )

    if SEACell_ad.n_obs < n_SEACells:
        nzero_index = model.A_.sum(axis=1).round() > 0
        modelA = model.A_[nzero_index, :]
    else:
        modelA = model.A_

    return (SEACell_ad, modelA)


## Writing SEACell Expression Profiles and Cell Types to file
def seacell_file_write(ad, SEACell_ad, modelA, path, indx=0):
    genes = ad.var.index

    SEACell_mat = pd.DataFrame(SEACell_ad.X.todense()).T
    SEACell_mat.index = genes
    SEACell_mat.columns = SEACell_ad.obs.index
    print(SEACell_mat.shape)

    map = ad.obs[["celltype", "SEACell"]].value_counts().reset_index(name="count")
    ctype_ccell = map.drop_duplicates(subset=["SEACell"], keep="first")
    print(ctype_ccell.shape)

    X = pd.DataFrame(modelA.T)
    print(X.shape)

    X.index = ad.obs_names
    X.columns = SEACell_ad.obs_names

    opdir = os.path.join(path, "BalancedSampling")
    if not os.path.exists(opdir):
        os.makedirs(opdir)

    seacell_expr = "%s/BalancedSampling/CType%d_ExprFile.txt" % (path, indx)
    seacell_ctype_map = "%s/BalancedSampling/CType%d_Map.csv" % (path, indx)
    model_A = "%s/BalancedSampling/CType%d_Model_A.txt" % (path, indx)

    SEACell_mat.to_csv(seacell_expr, header=True, index=True, sep="\t")
    ctype_ccell.to_csv(seacell_ctype_map, sep=",", index=False)
    X.to_csv(model_A, header=True, index=True, sep="\t")

    return 0


def split_and_merge(ad, n_seacells):
    # Using leiden clustering for partitioning the
    # data into subgroups.
    if ad.n_obs > 10000:
        sc.tl.leiden(ad, resolution=5, flavor="igraph", n_iterations=2, directed=False)
    elif ad.n_obs > 5000:
        sc.tl.leiden(ad, resolution=1, flavor="igraph", n_iterations=2, directed=False)
    else:
        sc.tl.leiden(
            ad, resolution=0.5, flavor="igraph", n_iterations=2, directed=False
        )
    (clusters, count) = np.unique(ad.obs["leiden"], return_counts=True)
    scell = np.array([np.ceil((x / ad.n_obs) * n_seacells) for x in count.ravel()])

    print(f"Cluster: {clusters}")
    print(f"Count: {count}")
    print(f"#SEAcell: {scell}")
    print(f"No. of clusters to be merged: {(scell < 10).sum()}")

    # If the number of SEACells being generated for each cluster
    # is below a certain threshold then a merging phase is initiated
    # We look for clusters that may generate the smallest and 2nd
    # smallest number of clusters and merge them. Repeat this merging
    # step till all such clusters are merged into another.
    while (scell < 10).sum() > 0:
        indx = np.argpartition(count, 0)[0]
        indx1 = np.argpartition(count, 1)[1]
        index = ad.obs["leiden"] == clusters[indx]

        ad.obs.loc[index, "leiden"] = clusters[indx1]
        (clusters, count) = np.unique(ad.obs["leiden"], return_counts=True)
        scell = np.array([round((x / ad.n_obs) * n_seacells) for x in count.ravel()])
        print(f"Cluster: {clusters}")
        print(f"Count: {count}")
        print(f"#SEAcell: {scell}")
        print(f"No. of clusters to be merged: {(scell < 10).sum()}")
    print(f"Tl. no. of cells: {count.sum()}")

    adata = {}
    SEACell_ad = {}
    model = {}
    for clust in clusters:
        adata[clust] = ad[ad.obs["leiden"] == clust]
        del adata[clust].uns
        del adata[clust].obsm
        del adata[clust].varm
        del adata[clust].obsp
        print(adata[clust])

        subset_n_seacells = round((adata[clust].n_obs / ad.n_obs) * n_seacells)
        print(f"#Cells: {adata[clust].n_obs} #SEACells: {subset_n_seacells}")

        # Check if subset of data has zero row or columns
        cnz = adata[clust].X.sum(axis=0) > 0
        rnz = adata[clust].X.sum(axis=1) > 0
        if np.sum(cnz) < len(cnz):
            print("Zero columns encountered", flush=True)
            adata[clust] = adata[clust][:, cnz]

        if np.sum(rnz) < len(rnz):
            print("Zero rows encountered", flush=True)
            adata[clust] = adata[clust][rnz, :]

        sc.tl.pca(adata[clust], n_comps=50, mask_var="hvgs")
        (SEACell_ad[clust], model[clust]) = learn_seacells(
            adata[clust], subset_n_seacells
        )
        print(SEACell_ad[clust])

    # Renaming SEACell ids in the original data anndata object
    counter = 0
    for i in range(0, len(clusters)):
        if i == 0:
            counter = SEACell_ad[clusters[i]].n_obs
        else:
            index = adata[clusters[i]].obs["SEACell"].values
            index1 = np.array([x.split("-") for x in index.ravel()])
            index2 = (np.array(index1[:, 1], dtype=int) + counter).astype(str)
            scell = list(["SEACell-" + item for item in index2])
            adata[clusters[i]].obs["SEACell"] = scell
            counter = counter + SEACell_ad[clusters[i]].n_obs

    # Merging original anndata objects
    all_adata = list(adata.values())
    merged_all_adata = sc.AnnData.concatenate(*all_adata)
    cellids = merged_all_adata.obs_names
    cellids1 = list(np.array([x[: x.rfind("-")] for x in cellids.ravel()]))
    merged_all_adata.obs_names = cellids1
    print(merged_all_adata)

    # Merging SEACell_ad object and renaming SEACell ids
    all_SEACells_ad = list(SEACell_ad.values())
    merged_SEACell_ad = sc.AnnData.concatenate(*all_SEACells_ad)
    print(merged_SEACell_ad)
    index = merged_SEACell_ad.obs_names
    index1 = np.array([x.split("-") for x in index.ravel()])
    index2 = np.array(index1[:, 1], dtype=int)
    (groups, count) = np.unique(merged_SEACell_ad.obs["batch"], return_counts=True)
    counter = 0
    for i in range(0, len(groups)):
        match_indx = index1[:, 2] == groups[i]
        if i == 0:
            continue
        else:
            counter += count[i - 1]
            index2[match_indx] = index2[match_indx] + counter
    index2 = index2.astype(str)
    scell = list(["SEACell-" + item for item in index2])
    merged_SEACell_ad.obs_names = scell
    print(merged_SEACell_ad)

    shapes = np.array([model[clust].shape for clust in clusters])
    print(shapes)
    all_model = np.zeros(np.sum(shapes, axis=0), dtype=model[clusters[0]].dtype)
    print(all_model.shape)

    r, c = 0, 0
    for i, (rr, cc) in enumerate(shapes):
        all_model[r : r + rr, c : c + cc] = model[clusters[i]]
        r += rr
        c += cc

    return (merged_all_adata, merged_SEACell_ad, all_model)


##Balanced Sampling Strategy for Generating SEACells
def balanced_seacells_sampling(ad, n_seacells, indx, path):
    # Removing zero rows
    if sci.sparse.issparse(ad.X):
        count_df = ad.X.todense()
    else:
        count_df = ad.X
    nzero_index = count_df.sum(axis=0) > 0
    # subset1 = ad[nzero_index.index[nzero_index]]

    ad = ad[:, nzero_index]
    print("Full Data")
    print(f"Dimension after removal of zero rows: {ad.shape}")
    print(ad)
    if ad.shape[0] < 2000:
        print("Subset size within range")
        (SEACell_ad, model) = learn_seacells(ad, n_SEACells=n_seacells)
        print(SEACell_ad)
        seacell_file_write(ad, SEACell_ad, model, path, indx)
    else:
        print("Subset size exceeds range")
        print("Applying Split and merge strategy")
        (ad, SEACell_ad, model) = split_and_merge(ad, n_seacells)
        print(SEACell_ad)
        print(ad)
        seacell_file_write(ad, SEACell_ad, model, path, indx)
    return 0


## Main function for learning SEACells
def run_seacells(path, n_hvg, n_seacells, indx):
    fname = "%s/Subset.h5ad" % (path)
    adata = sc.read_h5ad(fname)

    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.tl.pca(adata, n_comps=min((adata.n_obs - 1), 50), mask_var="hvgs")
    sc.pp.neighbors(adata, n_pcs=30, use_rep="X_pca")

    print("Using Balanced Sampling Strategy for learning SEACells")
    balanced_seacells_sampling(adata, n_seacells, indx, path)

    return 0
