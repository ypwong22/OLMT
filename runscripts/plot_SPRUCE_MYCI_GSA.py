import sys,os, time
sys.path.append('..')
import numpy as np
import subprocess
import pickle
import model_ELM
from optparse import OptionParser
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches


parser = OptionParser()

#case_prefix = '20260913'
#case_suffix = 'CNPforVerity'
case_prefix = '20260919'
case_suffix = 'allocation'
mode = 'MYCI' # 'RD' or 'MYCI'
case_base = f'{case_prefix}_US-SPR_ICB20TRCNP{mode}CTCBC_{case_suffix}'
case_treatments = [f'{case_prefix}_US-SPR_ICB20TRCNP{mode}CTCBC_{trt}_{case_suffix}' for trt in \
    ['TAMB','T0.00','T2.25','T4.50','T6.75','T9.00','T0.00eCO2','T2.25eCO2', \
     'T4.50eCO2','T6.75eCO2','T9.00eCO2']]
plot_treatments = ['plot07', 'plot06', 'plot20', 'plot13', 'plot08', 'plot17', 'plot19', 
                   'plot11', 'plot04', 'plot16', 'plot10']
case_plots = []

postproc_startyear = 2015
postproc_endyear   = 2023
postproc_freq      = 'annual'   #Can be daily, monthly, annual
postproc_sim       = False # True - postprocess each treatment run to obtain the necessary outputs
                           # False - directly read the postprocessed model output from each treatment run

# Load the 20th century case's config. The treatment cases will be used to
# re-populate the output
myfile=open(os.path.join(os.environ['HOME'],'models','OLMT','pklfiles', case_base+'.pkl'),'rb')
mycase=pickle.load(myfile)


UQ_output=mycase.OLMTdir+'/UQ_output/'+mycase.casename
os.makedirs(UQ_output, exist_ok=True)

if case_suffix == 'allocation':
    pft_order = [2, 3, 11]
else:
    pft_order = [2,3,11,12,0]

if case_suffix == 'CNPforVerity':
    omitted_parameter_pft_pairs = {('livewdcp', 12), ('deadwdcp', 12)}
else:
    omitted_parameter_pft_pairs = {}

component_names = ['Amb', 'Elev']  # Replace these with the actual names if available.
hatches = ['/', '\\', '|', '-', '+', 'x', 'o', 'O', '.', '*']

os.makedirs(UQ_output, exist_ok=True)

# Use the dictionary order unless myvars already specifies the desired variable order.
myvars = list(mycase.sens_main.keys())

for sensitivity_name, sensitivity_data in [('main', mycase.sens_main), ('tot', mycase.sens_tot)]:
    if len(pft_order) > 4:
        fig, axes = plt.subplots(3, 2, figsize=(24, 18), sharey=True, constrained_layout=True)
    else:
        fig, axes = plt.subplots(3, 1, figsize=(18, 18), sharey=True, constrained_layout=True)

    axes = axes.ravel()

    for panel_index, pft in enumerate(pft_order):
        ax = axes[panel_index]
        #parameter_indices = [
        #    p for p in range(mycase.nparms_ensemble) if mycase.ensemble_pfts[p] == pft
        #]
        parameter_indices = [
            p for p in range(mycase.nparms_ensemble)
            if mycase.ensemble_pfts[p] == pft
            and (mycase.ensemble_parms[p].lower(), int(mycase.ensemble_pfts[p]))
            not in omitted_parameter_pft_pairs
        ]
        if not parameter_indices:
            ax.set_title(f'PFT {pft}: no parameters')
            ax.set_axis_off()
            continue

        ncomponents = min(sensitivity_data[v].shape[1] for v in myvars)
        x_pos = np.arange(len(myvars) * ncomponents)
        bottom = np.zeros(len(x_pos))
        legend_handles = []

        # Give each parameter within this PFT a consistent color and hatch.
        colors = plt.cm.tab20(np.linspace(0.0, 1.0, max(len(parameter_indices), 2)))

        for style_index, parameter_index in enumerate(parameter_indices):
            values = np.concatenate([
                sensitivity_data[v][parameter_index, :ncomponents] for v in myvars
            ])

            color = colors[style_index]
            hatch = hatches[style_index % len(hatches)]
            parameter_label = (
                f'{mycase.ensemble_parms[parameter_index]}'
                f'{mycase.ensemble_pfts[parameter_index]}'
            )

            ax.bar(
                x_pos,
                values,
                bottom=bottom,
                width=0.82,
                color=color,
                hatch=hatch,
                edgecolor='black',
                linewidth=0.4,
            )
            bottom += values

            legend_handles.append(
                mpatches.Patch(
                    facecolor=color,
                    hatch=hatch,
                    edgecolor='black',
                    label=parameter_label,
                )
            )

        tick_labels = []
        for variable in myvars:
            for component in range(ncomponents):
                if component == 0:
                    temp = f'{variable} {component_names[component]}'
                else:
                    temp = f'{component_names[component] if component < len(component_names) else component + 1}'
                tick_labels.append(temp)

        # Add a small gap visually between adjacent model variables.
        for variable_index in range(1, len(myvars)):
            boundary = variable_index * ncomponents - 0.5
            ax.axvline(boundary, color='0.75', linewidth=0.6, zorder=0)

        ax.set_xticks(x_pos)
        ax.set_xticklabels(tick_labels, rotation=55, ha='right')
        ax.set_title(f'PFT {pft}')
        ax.set_ylabel('Sensitivity Index')
        ax.grid(axis='y', linestyle=':', alpha=0.4)
        ax.set_axisbelow(True)
        ax.legend(
            handles=legend_handles,
            title='Parameters',
            loc='upper right',
            fontsize=8,
            title_fontsize=8,
            framealpha=0.9,
            ncol=2 if len(legend_handles) > 7 else 1,
        )

    if len(pft_order) > 4:
        # The sixth position in the 3-by-2 layout is unused.
        axes[-1].set_axis_off()

    sensitivity_title = 'Main' if sensitivity_name == 'main' else 'Total'
    fig.suptitle(f'{sensitivity_title} Sensitivity Indices by PFT', fontsize=14)
    output_file = os.path.join(UQ_output, f'sens_{sensitivity_name}_by_pft.png')
    fig.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close(fig)