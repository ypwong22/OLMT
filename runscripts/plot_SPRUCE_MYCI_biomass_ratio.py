import sys, os
sys.path.append('..')
import numpy as np
import pickle
import model_ELM
import matplotlib.pyplot as plt
import matplotlib.lines as mlines


#case_prefix = '20260913'
#case_suffix = 'CNPforVerity'
case_prefix = '20260919'
case_suffix = 'allocation'
mode = 'MYCI' # 'RD' or 'MYCI'
case_base = f'{case_prefix}_US-SPR_ICB20TRCNP{mode}CTCBC_{case_suffix}'
case_treatments = [f'{case_prefix}_US-SPR_ICB20TRCNP{mode}CTCBC_{trt}_{case_suffix}' for trt in \
    ['TAMB','T0.00','T2.25','T4.50','T6.75','T9.00','T0.00eCO2','T2.25eCO2', \
     'T4.50eCO2','T6.75eCO2','T9.00eCO2']]

# Load the case containing the parameter samples. The treatment cases are read below.
myfile = open(os.path.join(os.environ['HOME'], 'models', 'OLMT', 'pklfiles', case_base+'.pkl'), 'rb')
mycase = pickle.load(myfile)
myfile.close()

UQ_output = mycase.OLMTdir+'/UQ_output/'+mycase.casename
os.makedirs(UQ_output, exist_ok=True)

pft_order = [2, 3, 11]
pft_names = ['Spruce', 'Tamarack', 'Shrub']
pft_fractions = [0.36, 0.14, 0.25]
component_names = ['Amb', 'Elev']
component_treatments = [np.arange(0, 6), np.arange(6, 11)]
component_markers = ['o', '^']
component_linestyles = ['-', '--']
percentile_labels = [5, 25, 50, 75, 95]
percentile_colors = plt.cm.jet(np.linspace(0.05, 0.95, len(percentile_labels)))
target_params = ['stem_leaf', 'froot_leaf']

# Store every year, treatment, and ensemble member as an individual point.
leafc = None
agbiomass = None

for treatment_index, case in enumerate(case_treatments):
    with open(os.path.join(os.environ['HOME'], 'models', 'OLMT', 'pklfiles', case+'.pkl'), 'rb') as f:
        temp = pickle.load(f)

    if treatment_index == 0:
        nyears = temp.output['LEAFC_pft2'].shape[0]
        leafc = np.full([len(pft_order), len(case_treatments), nyears, mycase.samples.shape[1]], np.nan)
        agbiomass = np.full([len(pft_order), len(case_treatments), nyears, mycase.samples.shape[1]], np.nan)

    for pft_index, pft in enumerate(pft_order):
        leafc[pft_index, treatment_index, :, :] = temp.output[f'LEAFC_pft{pft}'] * pft_fractions[pft_index] / 0.48
        agbiomass[pft_index, treatment_index, :, :] = temp.output[f'TOTVEGC_ABG_pft{pft}'] * pft_fractions[pft_index] / 0.48
    del temp

for target_param in target_params:
    fig, axes = plt.subplots(len(pft_order), 1, figsize=(12, 13), constrained_layout=True)

    for pft_index, (pft, pft_name) in enumerate(zip(pft_order, pft_names)):
        parameter_index = [p for p in range(mycase.nparms_ensemble)
                           if mycase.ensemble_parms[p].lower() == target_param.lower()
                           and mycase.ensemble_pfts[p] == pft][0]
        parameter_values = np.asarray(mycase.samples[parameter_index, :], dtype=float)
        percentiles = np.percentile(parameter_values, percentile_labels)
        sample_indices = [np.nanargmin(np.abs(parameter_values-percentile)) for percentile in percentiles]
        ax = axes[pft_index]

        for percentile_index, sample_index in enumerate(sample_indices):
            for component, treatment_indices in enumerate(component_treatments):
                x = agbiomass[pft_index, treatment_indices, :, sample_index].ravel()
                y = leafc[pft_index, treatment_indices, :, sample_index].ravel()
                valid = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
                x = x[valid]
                y = y[valid]
                ax.scatter(x, y, s=14, color=percentile_colors[percentile_index], marker=component_markers[component], alpha=0.35, edgecolors='none')

                if len(x) >= 2 and len(np.unique(x)) >= 2:
                    log_x = np.log10(x)
                    log_y = np.log10(y)
                    slope, intercept = np.polyfit(log_x, log_y, 1)
                    x_line = np.logspace(log_x.min(), log_x.max(), 100)
                    y_line = 10**intercept * x_line**slope
                    ax.plot(x_line, y_line, color=percentile_colors[percentile_index], linestyle=component_linestyles[component], linewidth=2)
                    equation = f'P{percentile_labels[percentile_index]} {component_names[component]}: log10(LEAFC) = {slope:.2f} log10(AGBiomass) {intercept:+.2f}'
                else:
                    equation = f'P{percentile_labels[percentile_index]} {component_names[component]}: insufficient positive values'

                equation_index = component*len(percentile_labels) + percentile_index
                ax.text(0.03, 0.97-equation_index*0.055, equation, color=percentile_colors[percentile_index], \
                        transform=ax.transAxes, ha='left', va='top', fontsize=7, \
                        bbox=dict(facecolor='white', edgecolor='none', alpha=0.75, pad=1.5))

        ax.set_xscale('log')
        ax.set_yscale('log')
        percentile_title = ', '.join([f'P{percentile_labels[i]} = {parameter_values[sample_indices[i]]:.3f}' for i in range(len(percentile_labels))])
        ax.set_title(f'{target_param}: {percentile_title}', fontsize=10)
        ax.set_xlabel(f'AGBiomass_pft{pft} (gDM m$^{{-2}}$)')
        ax.set_ylabel(f'{pft_name}\nLEAFC_pft{pft} (gDM m$^{{-2}}$)')
        ax.grid(linestyle=':', alpha=0.4)

    legend_handles = [mlines.Line2D([], [], color=percentile_colors[percentile_index], marker='o', linestyle='-', markersize=6, linewidth=2, \
                                   label=f'P{percentile_labels[percentile_index]}') for percentile_index in range(len(percentile_labels))]
    legend_handles += [mlines.Line2D([], [], color='black', marker=component_markers[component], linestyle=component_linestyles[component], \
                                    markersize=6, linewidth=2, label=component_names[component]) for component in range(len(component_names))]
    fig.legend(handles=legend_handles, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=len(legend_handles), frameon=False)
    fig.suptitle(f'Log-log Leaf Dry Matter-Aboveground Biomass Relationship by {target_param}', fontsize=14)
    fig.savefig(os.path.join(UQ_output, f'LEAFC_AGBiomass_{target_param}.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)
