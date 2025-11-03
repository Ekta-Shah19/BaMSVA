import scanpy as sc
import pandas as pd
import numpy as np

import matplotlib.pyplot as plt
import warnings
import os
import urllib.request

def plotpy(fname, opdir, imgdim1, imgdim2):
	ad = sc.read_h5ad(fname)
	
	if 'logcounts' in list(ad.layers):
		sc.pp.pca(ad, layer = 'logcounts', n_comps=50)
	else:
		sc.pp.pca(ad, n_comps=50)
	sc.pp.neighbors(ad, n_pcs =30, use_rep = "X_pca")
	sc.tl.umap(ad)
	
	fname = "%s/HVG_UMAP.txt" % opdir
	umap = ad.obsm['X_umap']
	np.savetxt(fname, umap, fmt='%.8f', delimiter='\t')
	
	ndim = ad.obs.shape[1]
	p=0
	for k in range(ndim):
		if ((ad.obs.columns[k] != "cellid") and (ad.obs.columns[k] != "cell_type") and (ad.obs.columns[k] != "nUMI") and (ad.obs.columns[k] != "nGene") and (ad.obs.columns[k] != "size_factors") and (ad.obs.columns[k] != "percent.mito")):
		    p = p + 1
	
	i=0
	j=0
	nrow = int(np.ceil(p * 0.5))
	print(nrow)
	if nrow > 1:
		fig, axs = plt.subplots(nrow, 2, figsize=(imgdim1,imgdim2),constrained_layout=True)
		for k in range(ndim):
			if((ad.obs.columns[k] != "cellid") and (ad.obs.columns[k] != "cell_type") & (ad.obs.columns[k] != "nGene") & (ad.obs.columns[k] != "nUMI") & (ad.obs.columns[k] != "size_factors") & (ad.obs.columns[k] != "percent.mito")):
				sc.pl.umap(ad, color=ad.obs.columns[k], title=ad.obs.columns[k], ax=axs[i,j], show=False)
				j=j+1
				if (j==2):
					j=0
					i=i+1
	else:
		fig, axs = plt.subplots(1, 2, figsize=(imgdim1,imgdim2),constrained_layout=True)
		for k in range(ndim):
			if((ad.obs.columns[k] != "cellid") and (ad.obs.columns[k] != "cell_type") & (ad.obs.columns[k] != "nGene") & (ad.obs.columns[k] != "nUMI") & (ad.obs.columns[k] != "size_factors") & (ad.obs.columns[k] != "percent.mito")):
				sc.pl.umap(ad, color=ad.obs.columns[k], title=ad.obs.columns[k], ax=axs[j], show=False)
				j=j+1
				
	fname = "%s/UMAP.jpeg" % opdir
	plt.savefig(fname)
	
	return
