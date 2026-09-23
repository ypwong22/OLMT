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

# Load the case containing the parameter samples, model output, and observations
myfile = open(os.path.join(os.environ['HOME'], 'models', 'OLMT', 'pklfiles', case_base+'.pkl'), 'rb')
mycase = pickle.load(myfile)
myfile.close()

UQ_output = mycase.OLMTdir+'/UQ_output/'+mycase.casename
os.makedirs(UQ_output, exist_ok=True)

pft_order = [2, 3, 11, 12, 0]
omitted_parameter_pft_pairs = {('livewdcp', 12), ('deadwdcp', 12)}
component_names = ['Amb', 'Elev']
linestyles = ['-', '--', '-.', ':']
nbins = 15
min_bin_count = 5

# The variables retain the order in which they were added to mycase.output.
myvars = list(mycase.obs.keys())

for pft in pft_order:
    parameter_indices = [p for p in range(mycase.nparms_ensemble) if mycase.ensemble_pfts[p] == pft and \
                         (mycase.ensemble_parms[p].lower(), int(mycase.ensemble_pfts[p])) not in omitted_parameter_pft_pairs]

    if not parameter_indices:
        continue

    ncols = min(4, len(myvars))
    nrows = int(np.ceil(len(myvars) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.2*ncols, 3.7*nrows), constrained_layout=True)
    axes = np.atleast_1d(axes).ravel()
    colors = plt.cm.tab20(np.linspace(0.0, 1.0, max(len(parameter_indices), 2)))
    ncomponents = min(mycase.output[vv].shape[0] for vv in myvars)

    for panel_index, vv in enumerate(myvars):
        ax = axes[panel_index]

        for style_index, parameter_index in enumerate(parameter_indices):
            x = np.asarray(mycase.samples[parameter_index, :], dtype=float)
            pmin = float(mycase.ensemble_pmin[parameter_index])
            pmax = float(mycase.ensemble_pmax[parameter_index])
            edges = np.linspace(pmin, pmax, nbins+1)
            bin_index = np.digitize(x, edges[1:-1])

            for component in range(mycase.output[vv].shape[0]):
                y = np.asarray(mycase.output[vv][component, :], dtype=float)
                valid = np.isfinite(x) & np.isfinite(y) & (y > -9999)
                counts = np.bincount(bin_index[valid], minlength=nbins)
                x_sum = np.bincount(bin_index[valid], weights=x[valid], minlength=nbins)
                y_sum = np.bincount(bin_index[valid], weights=y[valid], minlength=nbins)
                populated = counts >= min_bin_count
                x_plot = (x_sum[populated] / counts[populated] - pmin) / (pmax-pmin)
                y_plot = y_sum[populated] / counts[populated]

                ax.plot(x_plot, y_plot, color=colors[style_index], linestyle=linestyles[component % len(linestyles)], linewidth=1.8)

        for component in range(min(len(mycase.obs[vv]), mycase.output[vv].shape[0])):
            if np.isfinite(mycase.obs[vv][component]):
                ax.axhline(mycase.obs[vv][component], color='black', linestyle=linestyles[component % len(linestyles)], linewidth=1.5, alpha=0.75)

        ax.set_xlim(0.0, 1.0)
        ax.set_title(vv, fontsize=10)
        ax.set_xlabel('Normalized parameter value (minimum to maximum)')
        ax.set_ylabel('Output')
        ax.grid(linestyle=':', alpha=0.4)

    for ax in axes[len(myvars):]:
        ax.set_axis_off()

    legend_handles = [mlines.Line2D([], [], color=colors[n], linewidth=2, label=f'{mycase.ensemble_parms[p]}{mycase.ensemble_pfts[p]}') \
                      for n, p in enumerate(parameter_indices)]
    for component in range(ncomponents):
        name = component_names[component] if component < len(component_names) else f'Component {component+1}'
        legend_handles.append(mlines.Line2D([], [], color='black', linestyle=linestyles[component % len(linestyles)], linewidth=1.5, \
                                           label=f'{name}; black horizontal line = observed'))

    fig.legend(handles=legend_handles, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=min(6, len(legend_handles)), fontsize=9, frameon=False)
    fig.suptitle(f'Empirical Partial Dependence for PFT {pft}', fontsize=14)
    fig.savefig(os.path.join(UQ_output, f'partial_dependence_pft{pft}.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)
