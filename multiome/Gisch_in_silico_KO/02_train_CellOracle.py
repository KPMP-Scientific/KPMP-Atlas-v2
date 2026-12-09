# =============================================================================
# Project: Human Kidney Atlas v2
# Consortia: HuBMAP and Kidney Precision Medicine Project (KPMP)
#
# Workflow: scMEGA–CellOracle Regulatory Network and Perturbation Analysis
#
# Original author and developer: Debora L Gisch, PhD
#
# Affiliation: Indiana University School of Medicine
#              Department of Medicine
#              Division of Clinical Pharmacology
#
# ORCID: https://orcid.org/0000-0001-9087-4585
#
# Contact:
#   dgisch@iu.edu
#   debora.gisch@gmail.com
#
# Research group: Michael T. Eadon Laboratory
#
#
# Associated preprint:
#   Cellular and Spatial Drivers of Unresolved Injury and Functional Decline in the Human Kidney
#   bioRxiv DOI: https://doi.org/10.1101/2025.09.26.678707 
# =============================================================================

# Script: 02_train_CellOracle.py
#
# Purpose:
#   Infer cell-type-specific gene regulatory networks and train
#   predictive models for in silico perturbation analysis.
#
# Input:
#   - AnnData object (.h5ad)
#   - Base gene regulatory network (.csv)
#
# Output:
#   - Processed AnnData object
#   - Raw and filtered regulatory networks
#   - Network topology scores
#   - Trained CellOracle objects
#
# Computational environment:
#   Python 3.10.11
#   CellOracle 0.18.0

# Train CellOracle from scMEGA inputs.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
import celloracle as co

# %% Parameters
name = "aPT-S1-2"
grn = "aPT-S1-2"
base_dir = os.environ.get("CELLO_DATA_DIR", "/data1/Gisch_Docs/atlas_v2")
outputdata = os.environ.get("CELLO_OUTPUT_DIR", f"{base_dir}/RNA_{name}_GRN_{grn}")
res = f"RNA_{name}_GRN_{grn}_"
inputdatah5ad = f"{base_dir}/atlasv2h5ad/"
inputdataGRN = f"{base_dir}/GRN/"
if os.path.exists(outputdata) and os.listdir(outputdata):
    raise FileExistsError(f"Output directory is not empty: {outputdata}. Set CELLO_OUTPUT_DIR to a new directory.")
os.makedirs(f"{outputdata}/Fig", exist_ok=True)
print(co.__version__)
plt.rcParams.update({"figure.figsize": [5, 5], "font.size": 10, "savefig.dpi": 600})

# %% Load inputs
df=pd.read_csv(f"{inputdataGRN}{grn}_scMEGA_base_GRN_dataframe.csv")
df.to_parquet(f"{outputdata}/{res}base_GRN_dataframe.parquet")
parquet_file = f"{outputdata}/{res}base_GRN_dataframe.parquet"
df = pd.read_parquet(parquet_file)
adata = sc.read_h5ad(f"{inputdatah5ad}scMEGA_{name}_Trajectory_GRN.h5ad")
adata.obs.columns = adata.obs.columns.str.replace(r"[.]", "_", regex=True)
adata.obs.columns = adata.obs.columns.str.replace(r"[-]", "_", regex=True)
adata.obs['v2_subclass_l3'] = adata.obs['v2_subclass_l3'].str.replace(r'[/\- ]', '_', regex=True)

# %% Original embeddings
fig, ax = plt.subplots(figsize=(5, 5))
sc.pl.embedding(
    adata,
    basis='X_umap',
    color='v2_subclass_l3',
    title='dm reduction Plot by Cell Type',
    ax=ax,
    show=False
)
fig.savefig(f"{outputdata}/{res}umap_reduction_before.png", format='png', bbox_inches='tight')
plt.close("all")
fig, ax = plt.subplots(figsize=(5, 5))
sc.pl.embedding(
    adata,
    basis='X_dm',
    color='v2_subclass_l3',
    title='dm reduction Plot by Cell Type',
    ax=ax,
    show=False
)
fig.savefig(f"{outputdata}/{res}dm_reduction_before.png", format='png', bbox_inches='tight')
plt.close("all")
adata.obsm['X_scmegadiff'] = adata.obsm['X_dm']
del adata.obsm['X_dm']

# %% Downsampling
if adata.n_obs > 25000:
    print(f"Starting downsampling. Original number of cells: {adata.n_obs}")

    total_cells = 25000

    cluster_counts = adata.obs['v2_subclass_l3'].value_counts()
    cluster_proportions = cluster_counts / cluster_counts.sum()

    target_counts = (cluster_proportions * total_cells).astype(int)

    while target_counts.sum() != total_cells:
        diff = total_cells - target_counts.sum()
        target_counts.iloc[np.argmax(cluster_proportions)] += diff

    sampled_indices = []
    for cluster, n_cells in target_counts.items():
        cluster_indices = adata.obs[adata.obs['v2_subclass_l3'] == cluster].index
        sampled_indices.extend(np.random.choice(cluster_indices, size=n_cells, replace=False))

    adata_downsampled = adata[sampled_indices, :]

    all_cells = set(adata.obs.index)
    sampled_cells = set(sampled_indices)
    removed_cells = all_cells - sampled_cells

    removed_cells_df = pd.DataFrame(list(removed_cells), columns=['removed_cell_id'])
    removed_cells_df.to_csv(f"{outputdata}/removed_cells.csv", index=False)

    adata_downsampled.write(f"{outputdata}/adata_downsampled.h5ad")

    print("Removed cells saved to 'removed_cells.csv'.")
    print("Downsampled AnnData saved as 'adata_downsampled.h5ad'.")

    adata = adata_downsampled
    del adata_downsampled

else:
    print(f"No downsampling required. Number of cells ({adata.n_obs}) is less than or equal to 25,000.")

# %% Embeddings after downsampling
fig, ax = plt.subplots(figsize=(5, 5))
sc.pl.embedding(
    adata,
    basis='X_umap',
    color='v2_subclass_l3',
    title='dm reduction Plot by Cell Type',
    ax=ax,
    show=False
)
fig.savefig(f"{outputdata}/{res}umap_reduction_after.png", format='png', bbox_inches='tight')
plt.close("all")
fig, ax = plt.subplots(figsize=(5, 5))
sc.pl.embedding(
    adata,
    basis='X_scmegadiff',
    color='v2_subclass_l3',
    title='dm reduction Plot by Cell Type',
    ax=ax,
    show=False
)
fig.savefig(f"{outputdata}/{res}dm_reduction_after.png", format='png', bbox_inches='tight')
plt.close("all")

# %% Neighbors and PAGA
sc.pp.neighbors(adata, n_neighbors=4, n_pcs=30)
sc.pp.neighbors(adata, n_neighbors=4, use_rep='X_scmegadiff')
sc.tl.paga(adata, groups='v2_subclass_l3')
fig, ax = plt.subplots(figsize=[10, 6])
sc.pl.paga(adata, ax=ax, show=False,edge_width_scale=5,node_size_power=1,color='v2_subclass_l3',node_size_scale=10)
fig.savefig(f"{outputdata}/{res}pagagraph_v2_subclass_l3.pdf", format='pdf')
fig.savefig(f"{outputdata}/{res}pagagraph_v2_subclass_l3.png", format='png')
plt.close("all")
sc.tl.draw_graph(adata, init_pos='paga', random_state=123)
colors = ['v2_subclass_l3', 'v2_clusters']
fig, axes = plt.subplots(1, 2, figsize=[16, 8])
axes = axes.flatten()
for ax, color in zip(axes, colors):
    sc.pl.draw_graph(adata, color=color, size=100, legend_loc='on data', ax=ax, show=False, legend_fontsize=30 )
    ax.set_title(color, fontsize=20)
for ax in axes[len(colors):]:
    fig.delaxes(ax)
plt.tight_layout()
fig.savefig(f"{outputdata}/{res}FA2_v1.pdf", format='pdf')
fig.savefig(f"{outputdata}/{res}FA2_v1.png", format='png')
plt.close("all")

# %% Save prepared AnnData
adata.write_h5ad(f"{outputdata}/{res}step_0.h5ad")
base_GRN= pd.read_parquet(f"{outputdata}/{res}base_GRN_dataframe.parquet")

# %% Oracle construction
oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=adata,
                                   cluster_column_name="v2_subclass_l3",
                                   embedding_name='X_umap')
oracle.import_TF_data(TF_info_matrix=base_GRN)
oracle.to_hdf5(f"{outputdata}/{res}step_1.celloracle.oracle")

# %% PCA and KNN imputation
oracle.perform_PCA()
fig, ax = plt.subplots(figsize=[5, 5])
plt.plot(np.cumsum(oracle.pca.explained_variance_ratio_)[:100])
n_comps = np.where(np.diff(np.diff(np.cumsum(oracle.pca.explained_variance_ratio_))>0.002))[0][0]
n_comps = max(min(n_comps, 50), 30)
plt.axvline(n_comps, c="k")
plt.close("all")
print("Number of components", n_comps)
n_cell = oracle.adata.shape[0]
print(f"cell number is :{n_cell}")
k = int(.1*n_cell)
print(f"Auto-selected k is :{k}")
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True, b_sight=k*8,
                      b_maxl=k*4, n_jobs=10)
oracle.to_hdf5(f"{outputdata}/{res}step_2.celloracle.oracle")

# %% GRN inference and filtering
links = oracle.get_links(cluster_name_for_GRN_unit="v2_subclass_l3", alpha=5,
                         verbose_level=10,n_jobs=20)
print("step-11")
links.to_hdf5(file_path=f"{outputdata}/{res}nofilter_links.celloracle.links")
for cluster in links.cluster:
    links.links_dict[cluster].to_csv(f"{outputdata}/{res}raw_GRN_for_{cluster}.csv")
links.filter_links(p=0.01, weight="coef_abs", threshold_number=2000)
print("step-12")
plt.rcParams["figure.figsize"] = [11, 2.5]
links.plot_degree_distributions(plot_model=True,
                                              save=f"{outputdata}/Fig/",
                                              )
links.get_network_score()
links.to_hdf5(file_path=f"{outputdata}/{res}filtered_links.celloracle.links")

# %% Fit predictive models
links.filter_links()
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=10,
                              use_cluster_specific_TFdict=True)
oracle.to_hdf5(f"{outputdata}/{res}step_3.celloracle.oracle")

# %% Network outputs
fig, ax = plt.subplots(figsize=[5,5])
sc.pl.embedding(adata=oracle.adata,size=50, basis=oracle.embedding_name, ax=ax, cmap="plasma",
                color=['Trajectory'])
fig.savefig(f"{outputdata}/{res}UMAP_trajectory.pdf", format='pdf')
fig.savefig(f"{outputdata}/{res}UMAP_trajectory.png", format='png')
df=pd.DataFrame(links.merged_score)
print(df.head())
df.to_csv(f"{outputdata}/links.merged_score.csv", index=False)
plt.rcParams["figure.figsize"] = [4, 4]
for ctype in links.cluster:
    links.plot_scores_as_rank(cluster= ctype, n_gene=20, save=f"{outputdata}/ranked_score")
plt.close("all")
dataframes = []
for ctype in links.cluster:
    filtered_links_df = links.filtered_links[ctype]
    filtered_links_df['cluster'] = ctype
    dataframes.append(filtered_links_df)
combined_df = pd.concat(dataframes, axis=0, ignore_index=True)
combined_df.to_csv(f"{outputdata}/combined_filtered_links.csv", index=False)
print(combined_df.head())

