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
# Associated preprint:
#   Cellular and Spatial Drivers of Unresolved Injury and Functional Decline in the Human Kidney
#   bioRxiv DOI: https://doi.org/10.1101/2025.09.26.678707 
# =============================================================================
# Script: 03_simulate_perturbation.py
#
# Purpose:
#   Simulate transcription factor knockout and evaluate predicted
#   transcriptional changes and cellular differentiation dynamics.
#
# Input:
#   - Trained CellOracle object
#   - Filtered regulatory network
#
# Output:
#   - Perturbed CellOracle object
#   - Simulated cell identity shifts
#   - Developmental gradient
#   - Perturbation scores and visualizations
#
# Computational environment:
#   Python 3.10.11
#   CellOracle 0.18.0

# Perturb a trained CellOracle model

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import celloracle as co
from celloracle.applications import Gradient_calculator, Oracle_development_module

# %% Parameters
name = "aPT-S1-2"
grn = "aPT-S1-2"
koID = "SOX4"
koTF = ["SOX4"]
base_dir = os.environ.get("CELLO_DATA_DIR", "/data1/Gisch_Docs/atlas_v2")
outputdata = os.environ.get("CELLO_OUTPUT_DIR", f"{base_dir}/RNA_{name}_GRN_{grn}")
res = f"RNA_{name}_GRN_{grn}_"
outputdataKO = f"{outputdata}/{koID}/"
if os.path.exists(outputdataKO) and os.listdir(outputdataKO):
    raise FileExistsError(f"Output directory is not empty: {outputdataKO}. Back up the previous results.")
os.makedirs(outputdataKO, exist_ok=True)
print(co.__version__)
plt.rcParams.update({"figure.figsize": [5, 5], "font.size": 10, "savefig.dpi": 300})

# %% Load trained objects
oracle = co.load_hdf5(f"{outputdata}/{res}step_3.celloracle.oracle")
links=co.load_hdf5(file_path=f"{outputdata}/{res}filtered_links.celloracle.links")

# %% Simulate knockout
oracle.simulate_shift(perturb_condition={koTF[0]: 0.0},
                      n_propagation=3)

oracle.estimate_transition_prob(n_neighbors=200, knn_random=True, sampled_fraction=1)

oracle.calculate_embedding_shift(sigma_corr = 0.05)

# %% Cell-level shifts
fig, ax = plt.subplots(1, 2,  figsize=[15, 7])
scale = 5
oracle.plot_quiver(scale=scale, ax=ax[0])
ax[0].set_title(f"Perturbation simulation results: {koID} KO")
oracle.plot_quiver_random(scale=scale, ax=ax[1])
ax[1].set_title(f"Randomized Perturbation simulation")
plt.savefig(f"{outputdataKO}/{koID}_Quiver.pdf")
plt.savefig(f"{outputdataKO}/{koID}_Quiver.png")
plt.close("all")

# %% Vector grid
n_grid = 40
oracle.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)
oracle.suggest_mass_thresholds(n_suggestion=12)
plt.savefig(f"{outputdataKO}/{koID}_{n_grid}_n_grid.pdf")
plt.savefig(f"{outputdataKO}/{koID}_{n_grid}_n_grid.png")
plt.close("all")

min_mass = 15
oracle.calculate_mass_filter(min_mass=min_mass, plot=True)

fig, ax = plt.subplots(1, 2,  figsize=[13, 6])
scale_simulation = 3.5
oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax[0])
ax[0].set_title(f"Simulated cell identity shift vector: {koID} KO")
oracle.plot_simulation_flow_random_on_grid(scale=scale_simulation, ax=ax[1])
ax[1].set_title(f"Randomized simulation vector")
plt.savefig(f"{outputdataKO}/{koID}_SimCellIdentityShift.pdf")
plt.savefig(f"{outputdataKO}/{koID}_SimCellIdentityShift.png")
plt.close("all")

fig, ax = plt.subplots(figsize=[6, 6])
my_s=6
oracle.plot_cluster_whole(ax=ax, s=my_s)
oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax, show_background=False)
plt.savefig(f"{outputdataKO}/{koID}_PlotVectorcolors.pdf")
plt.savefig(f"{outputdataKO}/{koID}_PlotVectorcolors.png")
plt.close("all")

# %% Developmental gradient
gradient = Gradient_calculator(oracle_object=oracle, pseudotime_key="Trajectory")

gradient.calculate_p_mass(smooth=.8, n_grid=n_grid, n_neighbors=200)
gradient.calculate_mass_filter(min_mass=min_mass, plot=False)

gradient.transfer_data_into_grid(args={"method": "polynomial", "n_poly":3}, plot=True)
plt.savefig(f"{outputdataKO}/{koID}_Pseudotime_PGrid.pdf")
plt.savefig(f"{outputdataKO}/{koID}_Pseudotime_PGrid.png")
plt.close("all")

plt.rcParams.update({'font.size': 15})
gradient.calculate_gradient()
scale_dev = 35
gradient.visualize_results(scale=scale_dev, s=my_s)
plt.savefig(f"{outputdataKO}/{koID}_Pseudotime_DevelopmentFlow.pdf")
plt.savefig(f"{outputdataKO}/{koID}_Pseudotime_DevelopmentFlow.png")
plt.close("all")

fig, ax = plt.subplots(1, 2,  figsize=[13, 6])
ax[0].set_title(f"Simulated DevelopmentFlow: \n Before \n scale {scale_dev}")
gradient.plot_dev_flow_on_grid(scale=scale_dev, ax=ax[0])
ax[1].set_title(f"After {koID} KO \n scale {scale_simulation}")
oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax[1])
plt.savefig(f"{outputdataKO}/{koID}_DevelopmentFlow_Before_After.pdf")
plt.savefig(f"{outputdataKO}/{koID}_DevelopmentFlow_Before_After.png")
plt.close("all")

# %% Perturbation scores
dev = Oracle_development_module()
dev.load_differentiation_reference_data(gradient_object=gradient)
dev.load_perturb_simulation_data(oracle_object=oracle)
dev.calculate_inner_product()
dev.calculate_digitized_ip(n_bins=10)

plt.rcParams.update({'font.size': 10})
vm = .4
grid = 40
fig, ax = plt.subplots(1, 2, figsize=[12, 6])
dev.plot_inner_product_on_grid(vm=vm, s=grid, ax=ax[0])
ax[0].set_title(f"PS")
dev.plot_inner_product_random_on_grid(vm=vm, s=grid, ax=ax[1])
ax[1].set_title(f"PS calculated with Randomized simulation vector")
plt.savefig(f"{outputdataKO}/{koID}_PS_calculated_with_Randomized.pdf")
plt.savefig(f"{outputdataKO}/{koID}_PS_calculated_with_Randomized.png")
plt.close("all")

# %% Final layouts
plt.rcParams['figure.figsize'] = (15,30)
plt.rcParams.update({'font.size': 15})
dev.visualize_development_module_layout_0(s=my_s,
                                          scale_for_simulation=scale_simulation,
                                          s_grid=n_grid,
                                          scale_for_pseudotime=scale_dev,
                                          vm=vm)
plt.savefig(f"{outputdataKO}/{koID}_layout_0_FinalResult.pdf")
plt.savefig(f"{outputdataKO}/{koID}_layout_0_FinalResult.png")
plt.close("all")

plt.rcParams['figure.figsize'] = (15,30)
plt.rcParams.update({'font.size': 15})
dev.visualize_development_module_layout_1(s=my_s,
                                          scale_for_simulation=scale_simulation,
                                          s_grid=grid,
                                          scale_for_pseudotime=scale_dev,
                                          vm=vm)
plt.savefig(f"{outputdataKO}/{koID}_layout_1_FinalResult.pdf")
plt.savefig(f"{outputdataKO}/{koID}_layout_1_FinalResult.png")
plt.close("all")

plt.rcParams['figure.figsize'] = (30,30)
plt.rcParams.update({'font.size': 15})
dev.visualize_development_module_layout_2(s=5,
                                          scale_for_simulation=scale_simulation,
                                          s_grid=grid,
                                          scale_for_pseudotime=scale_dev,
                                          vm=vm)
plt.savefig(f"{outputdataKO}/{koID}_layout_2_FinalResult.pdf")
plt.savefig(f"{outputdataKO}/{koID}_layout_2_FinalResult.png")
plt.close("all")

# %% Save perturbed Oracle
oracle.to_hdf5(f"{outputdataKO}{res}KO_{koID}_step_1.celloracle.oracle")

