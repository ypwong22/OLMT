import sys
sys.path.append('..')
import model_ELM
from OLMTutils import get_machine_info, get_site_info, get_point_list
import os
import time
import numpy as np


# Native pathfinder SLURM parameter ensemble for ELM-SPRUCE-MYCI (+LSTM phenology).
#
# This is NOT a port of run_SPRUCE_pf.py's restart-skip design. Parameters in
# parm_file_SPRUCE (flnr, froot_leaf, stem_leaf, decomp_depth_efolding, q10_hr,
# mino2lim, ...) affect spinup equilibrium, so each ensemble member must spin
# up from scratch under its own sampled parameters rather than reuse a shared
# restart. This mirrors the full AD->final->transient->treatment chain of the
# home reference ~/models/OLMT/runscripts/run_SPRUCE_MYCI_ensemble.py (which
# always does a full per-member spinup, unlike run_SPRUCE.py's cheap mode),
# but rewired onto this project's own model/data paths and conventions
# (spruce_data/elm_data layout, nu_com='MYCI', pheno_config/LSTM switch),
# since the reference script's paths (inputdata+'/atm/datm7/CLM1PT_data/...')
# belong to a different model instance (~/models/ELM_SPRUCE) and it has no
# LSTM phenology logic at all.
#
# Cost warning: AD(207)+final(407)+transient(165)+treatments(9) years, times
# nsamples ensemble members. This is far more expensive than run_SPRUCE_pf.py.
machine  = 'pathfinder'
queue    = 'parallel'   #config_batch.xml only defines a 'parallel' queue for pathfinder (strict=true)
project  = ''           #PROJECT_REQUIRED=FALSE for pathfinder
hostname = ''

#Project root on this cluster. Docker mounted this whole tree to /code, so
#any former '/code/...' path below is just this prefix instead.
PROJECT_ROOT = '/projects/hpcl-cli185/proj-shared/ywo/Xingyi_Huang'

#set rootdir and inputdata below if you want to override defaults
rootdir = PROJECT_ROOT + '/elm_olmt'
caseroot= rootdir+'/e3sm_cases'
runroot = rootdir+'/e3sm_run'
inputdata = PROJECT_ROOT + '/elm_data'   #native equivalent of docker's /inputdata mount
#TODO:  add option to clone repository
modelroot = PROJECT_ROOT + '/ELM_SPRUCE-yw-elm_nutrients'  # ELM-MYCI source
#modelroot = os.environ['HOME']+'/models/E3SM'

#Set the full path of the bld directory to use a pre-built executable. Set exeroot='' to build.
# 20260922 ..._lstm_presc_obs/bld was emptied (no e3sm.exe) during the failed 20260925 C5 run.
# Rebuild on first case; subsequent plots reuse that EXEROOT (see bottom of this script).
exeroot = ''

#----------------------Required inputs---------------------------------------------

runtype = 'site'               #site,latlon_list,latlon_bbox
mettype = 'site'               #Site or reanalysis product to use (site, gswp3, crujra)
case_suffix = ''                   # Identifier for cases (leave blank if none)

# === Edit these together =========================================================
# Spinup weather is always atm_forcing/1x1pt_US-SPR/all_hourly.nc (the plot 07 record).
# active_plot is not used for that file. Leave it at 'plot06' while do_spinup=True.
# Transient: do_spinup=False, active_plot='all' (one case per enclosure) or one plot name.
# Phenology (change pheno_config, then re-run):
#   C1  ELM default (Meng). No LSTM.
#   C2  LSTM leaf-out and senescence dates. Meng green-up and senescence lengths.
#   C3  LSTM dates and durations.
# spinup_test=True runs AD 36 → final 9 (OLMT rounds to the 9-year met cycle).
# AD years 1-25 are carbon-only (nyears_ad_carbon_only=25), so MYCI uptake
# only starts in AD year 26. Set False for AD 207 → final 407 → historical 165.
do_spinup = False
spinup_test = False
active_plot = 'all'             # unused for spinup weather; 'all' for the full transient
pheno_config = 'C3'             # 'C1' default | 'C2' LSTM dates | 'C3' full LSTM
# Namelist integer matches the name: C1=1, C2=2, C3=3.
_PHENO = {
    'C1': {'lstm': False, 'fixed_duration': False, 'case': 1},
    'C2': {'lstm': True,  'fixed_duration': True,  'case': 2},
    'C3': {'lstm': True,  'fixed_duration': False, 'case': 3},
}
if pheno_config not in _PHENO:
    raise SystemExit(f"pheno_config must be one of {sorted(_PHENO)}, got {pheno_config!r}")
use_lstm_pheno = _PHENO[pheno_config]['lstm']
lstm_fixed_duration = _PHENO[pheno_config]['fixed_duration']
lstm_pheno_case = _PHENO[pheno_config]['case']
lstm_prescribe_pheno = False
# Namelist has no obs_zwt_forcing. Leave False so that name is not written.
# With humhol on, SoilHydrologyMod still hardcodes obs_zwt_forcing=.true.
obs_zwt_forcing = False
nyears_ad      = 36 if spinup_test else 207
nyears_final   = 9 if spinup_test else 407

# Initial-condition restart for non-ensemble treatment or transient runs.
# Ignored for paired ensemble treatments and when do_spinup=True.
# Pick a key from INIT_RESTARTS below, or use ic_key='custom' + ic_custom_path.
# Keys:
#   myci_20261014       – default-phenology ELM-MYCI spinup (2015-01-01)
#   myci_c3_20261014    – C3 spinup (2015-01-01). Transient cases are named _c3.
#   meng_20261005_long  – peatland Meng spinup (do not use for MYCI transients)
#   custom              – use ic_custom_path (native path under PROJECT_ROOT/...)
ic_key = 'myci_c3_20261014'  # Matches the default pheno_config='C3'.
ic_custom_path = ''             # e.g. PROJECT_ROOT+'/elm_olmt/e3sm_run/.../xxx.elm.r.2015-01-01-00000.nc'
# For do_spinup=False, active_plot='all': paired treatment ensembles start
# from the matching member of these completed historical 20TR ensembles.
treatment_source_cases = {
    'C1': '20261127_US-SPR_ICB20TRCNPMYCICTCBC_spinup_myci',
    'C2': '20261127_US-SPR_ICB20TRCNPMYCICTCBC_spinup_myci_c2',
    'C3': '20261127_US-SPR_ICB20TRCNPMYCICTCBC_spinup_myci_c3',
}
treatment_ensemble_file = rootdir + '/parm_samples/mcsamples_20261127_4000.txt'
# Set to a list such as ['T0.00_plot06'] to submit just one treatment for a test.
# None submits all ten treatments.
treatment_subset = None
restart_settle_seconds = 300  # Avoid reading a restart still being written.
# =================================================================================

# Catalog of 2015-01-01 restarts. These were created under the docker mount
# (/code/...); the whole project tree was carried over to this cluster at the
# same relative layout, so they resolve directly under PROJECT_ROOT now.
INIT_RESTARTS = {
    'myci_20261014': (
        PROJECT_ROOT + '/elm_olmt/e3sm_run/'
        '20261014_US-SPR_ICB20TRCNPMYCICTCBC_spinup_myci/run/'
        '20261014_US-SPR_ICB20TRCNPMYCICTCBC_spinup_myci.elm.r.2015-01-01-00000.nc'
    ),
    'myci_c3_20261014': (
        PROJECT_ROOT + '/elm_olmt/e3sm_run/'
        '20261014_US-SPR_ICB20TRCNPMYCICTCBC_spinup_myci_c3/run/'
        '20261014_US-SPR_ICB20TRCNPMYCICTCBC_spinup_myci_c3.elm.r.2015-01-01-00000.nc'
    ),
    'meng_20261005_long': (
        PROJECT_ROOT + '/elm_olmt/e3sm_run/'
        '20261005_US-SPR_ICB20TRCNPRDCTCBC_spinup_meng/run/'
        '20261005_US-SPR_ICB20TRCNPRDCTCBC_spinup_meng.elm.r.2015-01-01-00000.nc'
    ),
    'shared_20260211': (
        PROJECT_ROOT + '/spruce_data/site_data/'
        '20260211_US-SPR_ICB20TRCNPRDCTCBC.elm.r.2015-01-01-00000.nc'
    ),
    'spinup_20260525': (
        PROJECT_ROOT + '/spruce_data/site_data/'
        '20260525_US-SPR_ICB20TRCNPRDCTCBC_spinup.elm.r.2015-01-01-00000.nc'
    ),
}

# Base plot is used as the baseline configuration for the first run
if active_plot == 'all':
    base_plot = 'plot06'  # Control plot is the baseline for all treatments
else:
    base_plot = active_plot

# Active Forcing Folder & Warming/CO2 Treatment Matrix (plot07 / TAMB omitted):
# plot06 : Temp Control (Pri)   |  CO2 Ambient
# plot20 : Temp +2.25°C         |  CO2 Ambient
# plot13 : Temp +4.5°C          |  CO2 Ambient
# plot08 : Temp +6.75°C         |  CO2 Ambient
# plot17 : Temp +9.0°C          |  CO2 Ambient
# plot19 : Temp Control (Bkp)   |  CO2 Elevated (+500 ppm)
# plot11 : Temp +2.25°C         |  CO2 Elevated (+500 ppm)
# plot04 : Temp +4.5°C          |  CO2 Elevated (+500 ppm)
# plot16 : Temp +6.75°C         |  CO2 Elevated (+500 ppm)
# plot10 : Temp +9.0°C          |  CO2 Elevated (+500 ppm)

# C2 and C3 both load elm_data/lstm_params/current/.
# C2 keeps Meng green-up and senescence lengths. C1 does not call the LSTM.

if (runtype == 'site'):
    sites = ['US-SPR']               #Site name, list of site names, or 'all' for all sites in site group
    sitegroup = 'AmeriFlux'       #Sites defined in <inputdata>/lnd/clm2/PTCLM/<sitegroup>_sitedata.txt
    numproc = 1
else:
    region_name = 'gradient'   #Set the name of the region/point list to be simulated
    numproc = 5            #Number of processors, must be <= the number of active gridcells
    if (runtype == 'latlon_list'):
        point_list_file = '/home/ac.ricciuto/models/elm-olmt/test_list.txt'   #file with a list of lat lons
#If neither point_list or site is defined, it will use the bounds below.
lat_bounds = [-90,90]
lon_bounds = [-180,180]
res = 'hcru_hcru'          #Resolution of global files to extract from

use_cpl_bypass = True      #Coupler bypass for meteorology
nutrients      = 'CNP'     #none or SP (SP mode), C (carbon only), CN (carbon/nitrogen), or CNP (carbon/nitrogen/phosphorus)
nutrient_comp  = 'MYCI'    #Relative demand (RD), mycorrhizal (MYCI), or ECA
soil_decomp    = 'CTC'     #Convergent trophic cascade (CTC) or Century (CNT) model
#FATES options
use_fates      = False     #Use FATES compsets
fates_pft      = 0          #Extract this PFT index from fates parameter file and only run one (set -1 for all)
                            #Note:  Custom parameter file can be specified instead through case_options (see below)
pft_duplicates = 1          #Construct a file with n pfts, all using the same parameters as fates_pft

# Dynamically set transient years and suffixes based on spinup toggle.
if (do_spinup):
    run_startyear  =  1850
    nyears_trans   = 0 if spinup_test else 165   # Historical: 1850 → 2015-01-01
    # C3 keeps its own spinup directory so it does not replace a C1 or C2 spinup.
    if pheno_config == 'C3':
        case_suffix = case_suffix + ('_spinup_myci_c3_test' if spinup_test else '_spinup_myci_c3')
    elif pheno_config == "C2": 
        case_suffix = case_suffix + ('_spinup_myci_c3_test' if spinup_test else '_spinup_myci_c2')
    else:
        case_suffix = case_suffix + ('_spinup_myci_test' if spinup_test else '_spinup_myci')
else:
    run_startyear  =  2015
    nyears_trans   = 9     # Transient: 2015 → ~2023 from spinup restart
    if active_plot != 'all':
        case_suffix = case_suffix + '_' + active_plot
    case_suffix = case_suffix + '_' + pheno_config.lower()

if use_lstm_pheno and lstm_prescribe_pheno:
    # PhenoCam-obs prescribe (not LOYO). Distinct from prior __lstm_presc runs.
    case_suffix = case_suffix + '_presc_obs'

if obs_zwt_forcing:
    # Keep free-run cases; new runs land under *..._obszwt
    case_suffix = case_suffix + '_obszwt'

print(f"\n[RUN] do_spinup={do_spinup}  start={run_startyear}  "
      f"nyears_ad={nyears_ad}  nyears_final={nyears_final}  "
      f"nyears_trans={nyears_trans}  active_plot={active_plot}  "
      f"pheno_config={pheno_config}  lstm_pheno_case={lstm_pheno_case}  obs_zwt_forcing={obs_zwt_forcing}  "
      f"case_suffix={case_suffix!r}\n")
if do_spinup:
    print(f"[SPINUP NAME] outputs under *{case_suffix}\n")

#---------------------Optional inputs via namelist variables------------------------
#Define a dictionary to handle namelist options.
#note:  set  'surffile', 'domainfile', 'pftdynfile', 'metdir' instead of the standard namelist variables for those files.
#note:  Also set options here that use CPPDEFS (e.g. marsh, humhol)
#case_options['option'] = value or [value1, value2, value3] if applying different options to different compsets
case_options={}
case_options['humhol'] = True
case_options['use_lstm_pheno'] = '.true.' if use_lstm_pheno else '.false.'
case_options['lstm_fixed_duration'] = '.true.' if lstm_fixed_duration else '.false.'
# Keep as int: OLMT quotes str values into the namelist, and build-namelist
# rejects '1' for an integer-typed variable.
case_options['lstm_pheno_case'] = int(lstm_pheno_case)
if obs_zwt_forcing:
    case_options['obs_zwt_forcing'] = '.true.'
    print("\n[OBS ZWT] obs_zwt_forcing=.true.  "
          "(lateral fluxes track met ZWT; hollow reference + humhol_ht)\n")
# TAMB_plot07 prebuilt exe lacks lstm_prescribe_*; today's 20260923 AD exe has them.
# Prescribe CSV: emit both keys. Transient online C3/C2: emit plot id only → year-preload.
# Spinup LSTM: omit plot id (default 0) → live met, soft-pad.
# The first day of each spinup segment has no previous autumn in that live stream.
# lstm.pyx fills it from plot 07, autumn 2020, which is the met year before the
# year every segment opens on (2021). Later years use the autumn just simulated.
_plot_digits = ''.join(ch for ch in str(base_plot) if ch.isdigit())
if use_lstm_pheno and lstm_prescribe_pheno:
    case_options['lstm_prescribe_pheno'] = '.true.'
    case_options['lstm_prescribe_plot'] = int(_plot_digits) if _plot_digits else 6
elif use_lstm_pheno and not do_spinup:
    case_options['lstm_prescribe_plot'] = int(_plot_digits) if _plot_digits else 6
# Plot id from active_plot like 'plot06' / 'T0.00_plot06' handled below after plot resolved
_PHENO_LABELS = {
    'C1': 'C1: ELM default phenology (Meng)',
    'C2': 'C2: LSTM leaf-out and senescence dates, Meng green-up and senescence lengths',
    'C3': 'C3: full LSTM dates and durations',
}
_pheno_msg = _PHENO_LABELS[pheno_config]
if use_lstm_pheno and lstm_prescribe_pheno:
    _pheno_msg = _pheno_msg + ' + PRESCRIBED PhenoCam OBS dates (CSV ceiling)'
elif use_lstm_pheno and do_spinup:
    _pheno_msg = (_pheno_msg + ' + live met (spinup; plot id 0). '
                  'First spring of each segment uses plot 07 autumn 2020.')
elif use_lstm_pheno:
    _pheno_msg = _pheno_msg + ' + year-preload soft-decode (lstm_input/plotXX)'
print(f"\n[PHENO] {_pheno_msg}\n")
if do_spinup:
    print(f"[SPINUP PLAN] AD={nyears_ad} yr → final={nyears_final} yr → "
          f"historical={nyears_trans} yr.  nu_com=MYCI via compset "
          f"ICB1850CNPMYCICTCBC.\n")
# Determine if the active plot has elevated CO2 (+500 ppm)
eco2_plots = ['plot19', 'plot11', 'plot04', 'plot16', 'plot10']
if active_plot in eco2_plots:
    case_options['add_co2'] = '500'
    case_options['startdate_add_co2'] = '20160301'
    print(f"\n[ELEVATED CO2 ACTIVE] Setting add_co2 = 500 and startdate_add_co2 = 20160301 for {active_plot}\n")
else:
    case_options['add_co2'] = '0'

# Dynamically set forcing based on whether we run the spinup
if (do_spinup):
    case_options['metdir'] = PROJECT_ROOT + '/spruce_data/atm_forcing'
    case_options['hist_nhtfrq'] = '0,0'    # Force monthly output for spinup
    case_options['hist_mfilt'] = '12,12'   # 12 months per file
    print("\n[SPINUP ACTIVE] Weather is atm_forcing/1x1pt_US-SPR (plot 07 record). "
          "active_plot is not used.\n")
else:
    case_options['metdir'] = PROJECT_ROOT + f'/spruce_data/atm_forcing/{base_plot}'
    print(f"\n[SKIP SPINUP ACTIVE] Using {base_plot.upper()}-specific meteorological forcing data\n")


case_options['pftdynfile'] = ''
# SPRUCE MYCI parameter file (includes the root and fungal uptake parameters
# AllocationMod requires). nu_com='MYCI' also selects
# lnd/clm2/paramdata/CNP_parameters_c180529.nc from elm_data.
case_options['paramfile'] = PROJECT_ROOT + '/spruce_data/site_data/clm_params_SPRUCE_20260909_US-SPR_ICB20TRCNPMYCICTCBC_MYCI_full_g03302.nc'
# ADD THESE TWO LINES TO BYPASS GLOBAL EXTRACTION:
case_options['surffile'] = PROJECT_ROOT + '/spruce_data/site_data/surfdata.nc'
case_options['domainfile'] = PROJECT_ROOT + '/spruce_data/site_data/domain.nc'
case_options['use_nofire'] = '.true.'
case_options['do_transient_pfts'] = '.false.'

#isotopes
#case_options['use_c13'] = '.true.'
#case_options['use_c14'] = '.true.'
#case_options('use_c14_bombspike'] = '.true.'
#case_options['atm_c14_filename'] = inputdata+'/atm/datm7/CO2/atm_delta_C14_data_1850-2007_monthly_25082011.nc'

#--------------------ensemble options------------------------------------------------

parm_list      = 'parm_file_SPRUCE'    #Set parameter list (leave blank for no ensemble). Use run_SPRUCE_ensemble_pf.py for the UQ ensemble.
nsamples       =  4000    #number of samples to run
np_ensemble    =  480     #number of ensemble numbers to run in parallel (MUST be <= nsamples)
ensemble_file  = ''     #File containing samples (if blank, OLMT will generate one)
ensemble = bool(parm_list) # check whether this is an ensemble case or an ordinary site case
# No observations are supplied to setup_ensemble below. Its empty defaults
# keep the ensemble run and postprocessing independent of MCMC calibration.

# Paired treatment ensembles use matching historical members. A treatment run
# with parm_list='' uses the single restart selected by ic_key instead.
if not do_spinup and active_plot == 'all' and ensemble:
    ref_restart = None
elif ic_key == 'custom':
    if not ic_custom_path:
        raise ValueError(
            "ic_key='custom' requires ic_custom_path to be set to a restart .nc path"
        )
    ref_restart = ic_custom_path
elif ic_key in INIT_RESTARTS:
    ref_restart = INIT_RESTARTS[ic_key]
else:
    known = sorted(list(INIT_RESTARTS.keys()) + ['custom'])
    raise ValueError(
        f"Unknown ic_key={ic_key!r}. Choose one of {known}, "
        f"or ic_key='custom' with ic_custom_path set."
    )
if ref_restart is not None:
    print(f"\n[IC] ic_key={ic_key!r}\n     path={ref_restart}\n"
          f"     (used only when do_spinup=False)\n")

# postproc_vars  = [] #['GPP','ER','NPP','NEE','TLAI','FSH','EFLX_LH_TOT']  #Variables to automatically post-process
# postproc_startyear = 2000
# postproc_endyear   = 2007
# postproc_freq      = 'monthly'   #Can be daily, monthly, annual

postproc_vars  = ['GPP_pft','NPP_pft','AGNPP_pft','AR_pft','TOTVEGC_pft','TOTVEGC_ABG_pft','FROOTC_ALLOC_pft','QVEGE_pft','HR','NEE','H2OSOI','TSOI']
postproc_pfts  = [2, 3, 11, 12]  # PFT indices represented in parm_file_SPRUCE
postproc_startyear = run_startyear  # Matches your simulation start year dynamically
postproc_endyear   = run_startyear + nyears_trans - 1  # Matches your simulation end year dynamically
postproc_freq      = 'daily'   # Set frequency to daily


#----------------------Define treatment cases ----------------------------------------
#
#Treatment cases will use the same compset as the last case, and will inherit case_options unless overwritten
#Specify additional options for treatments as a list (one for each desired treatment)
nyears_treatment   = 9                               #number of years to run treatment simulation (assumed all same)
if (do_spinup):
    startyear_treatment = run_startyear + nyears_trans   #Starting year (assuming to start from end of transient
else:
    startyear_treatment = run_startyear
treatment_options={}
#Treatment cases
if active_plot == 'all' and not do_spinup:
    # Skip plot07 (TAMB): no PhenoCam / not in offline training plots
    treatments_base=['T0.00','T2.25','T4.50','T6.75','T9.00','T0.00eCO2','T2.25eCO2', \
                     'T4.50eCO2','T6.75eCO2','T9.00eCO2']
    plots=[6,20,13,8,17,19,11,4,16,10]  # Plot numbers corresponding to each treatment
    treatments=[f'{t}_plot{p:02d}' for t, p in zip(treatments_base, plots)]
    if treatment_subset is not None:
        unknown = set(treatment_subset) - set(treatments)
        if unknown:
            raise SystemExit(f'Unknown treatment suffixes: {sorted(unknown)}')
        chosen = [(t, p) for t, p in zip(treatments, plots) if t in treatment_subset]
        if not chosen:
            raise SystemExit('treatment_subset must select at least one treatment.')
        treatments = [t for t, _ in chosen]
        plots = [p for _, p in chosen]
else:
    treatments=[]
    plots=[]

#Add Treatment cases
treatment_options['suffix'] = treatments
treatment_options['metdir'] = []
treatment_options['pftdynfile']  = []
treatment_options['hist_fincl2'] = []
treatment_options['hist_dov2xy'] = []
treatment_options['hist_mfilt'] = []
treatment_options['hist_nhtfrq'] = []
treatment_options['hist_type1d_pertape'] = []
treatment_options['startdate_add_co2'] = []
treatment_options['add_co2'] = []
# Keep the treatment's requested grid variables as well as every unsuffixed
# analysis variable on h1. PFT analysis variables are added to h2 by set_histvars.
treatment_grid_vars = ['NPP','GPP','TOTVEGC','TOTVEGC_ABG','FROOTC','TLAI',
                       'QVEGT','QVEGE','LEAFC','AGNPP','BGNPP','CPOOL',
                       'PLANT_NDEMAND','PLANT_PDEMAND']
treatment_grid_vars.extend(v for v in postproc_vars if '_pft' not in v)
treatment_fincl2 = ','.join("'" + v + "'" for v in dict.fromkeys(treatment_grid_vars))
# Plot id for CSV prescribe or transient year-preload (not for spinup soft-pad)
if use_lstm_pheno and (lstm_prescribe_pheno or not do_spinup):
    treatment_options['lstm_prescribe_plot'] = []
for p in range(0,len(plots)):
    plotstr = str(100+plots[p])[1:]
    treatment_options['hist_fincl2'].append(treatment_fincl2)
    treatment_options['hist_dov2xy'].append('.true.,.true.,.false.')
    treatment_options['hist_mfilt'].append('1,365,365')
    treatment_options['hist_nhtfrq'].append('-8760,-24,-24')
    treatment_options['metdir'].append(PROJECT_ROOT + '/spruce_data/atm_forcing/plot'+plotstr)  #Each case has its own met data directory
    #Each case uses static PFT distributions (pftdynfile disabled)
    treatment_options['pftdynfile'].append('')
    treatment_options['hist_type1d_pertape'].append("'GRID','GRID','PFTS'")
    treatment_options['startdate_add_co2'].append("20160301")
    if use_lstm_pheno and (lstm_prescribe_pheno or not do_spinup):
        treatment_options['lstm_prescribe_plot'].append(int(plots[p]))
    if ('eCO2' in treatments[p]):
        treatment_options['add_co2'].append('500')
    else:
        treatment_options['add_co2'].append('0')


#---------------End of user input -----------------------------------------------------

print('\n')
if (runtype == 'site'):
  #Check to see if all reqested sites exist
  if not isinstance(sites,list):
        sites=[sites]

  if (sites[0] != ''):
    siteinfo = get_site_info(inputdata, sitegroup=sitegroup)
    if sites[0] == 'all':
        sites = list(siteinfo.keys())
        print('Running all sites in '+sitegroup+' site group:')
        print(sites)
    else:
        for s in sites:
            if not (s in siteinfo.keys()):
                print(s+' not in '+sitegroup+' site group. Exiting.')
                print('Available sites: ',siteinfo.keys())
                sys.exit(1)
        print('Running site(s): ', sites)
  point_list  = []
  region_name = ''
else:
    sites=['']
    if (runtype == 'latlon_list'):
        point_list = get_point_list(point_list_file)
        print('Running ', len(point_list), 'grid cells')
        print('Points in '+point_list_file)
        if (numproc > len(point_list)):
            numproc = len(point_list)
            print('Warning:  number of proceessors greater than number '\
                    ,'of grid cells. Setting numproc = ',numproc)
    else:
        point_list = []
        print('Running with lat/lon bounding box')
        print('Lat: ', lat_bounds)
        print('Lon: ', lon_bounds)

#Construct the list of compsets and suppring information
compset_type="I"
if (use_cpl_bypass):
    compset_type='ICB'
#Construct the list of compsets and supporting information
twophase=False
compset_base=nutrients+nutrient_comp+soil_decomp+'BC'
if (use_fates):
    compset_base='ELMFATES'
compset_type="I"
if (use_cpl_bypass):
    compset_type='ICB'
elif ((mettype != 'site' or 'PR-LUQ' in sites) and nyears_trans != 0):
    twophase=True       #if using DATM and reanalysis, split into 2 cases

#TODO - move construction of compset lists to a function (in OLMTinfo)
compsets=[]
suffix=[]
startyear=[]
nyears=[]
if (not use_fates and (nutrients == 'none' or nutrients =='SP')):
  compsets.append(compset_type+'ELMBC')
  suffix.append('')
  startyear.append(run_startyear)
  nyears.append(nyears_final)
  depends=[-1]
else:
  if (not do_spinup):
    # 1. Skip spinup cases (AD and Final) and only append Transient case
    # When active_plot == 'all', the T0.00 treatment already covers Plot 06,
    # so we skip the redundant baseline transient case to avoid a duplicate run.
    if active_plot != 'all':
      compsets.append(compset_type+'20TR'+compset_base)  # Transient
      suffix.append('')
      startyear.append(run_startyear)
      nyears.append(nyears_trans)
    depends = [-1] # The initial restart comes from an existing case or file.

    if active_plot == 'all' and ensemble:
        treatment_source_case = treatment_source_cases[pheno_config]
        source_root = os.path.join(runroot, 'UQ', 'ensembles', treatment_source_case)
        source_year = run_startyear  # Treatments begin at the 2015-01-01 restart.
        restart_name = f'{treatment_source_case}.elm.r.{source_year:04d}-01-01-00000.nc'
        def source_restart_settled(n):
            path = os.path.join(source_root, f'g{n:05d}', restart_name)
            try:
                stat = os.stat(path)
            except FileNotFoundError:
                return False
            return stat.st_size > 0 and time.time() - stat.st_mtime >= restart_settle_seconds

        missing_members = [n for n in range(1, nsamples + 1)
                           if not source_restart_settled(n)]
        if len(missing_members) == nsamples:
            raise SystemExit(f'{treatment_source_case}: no historical ensemble restarts are available.')
        if missing_members:
            print(f'{treatment_source_case}: {len(missing_members)} of {nsamples} '
                  'historical ensemble restarts are missing or less than 5 minutes old. '
                  f'First missing members: {missing_members[:10]}')
            if not sys.stdin.isatty():
                raise SystemExit('Run this setup interactively to confirm a partial treatment ensemble.')
            answer = input('Create treatment cases and run members with available restarts? [y/N] ')
            if answer.strip().lower() not in ('y', 'yes'):
                raise SystemExit('Treatment case creation cancelled.')
        missing_set = set(missing_members)
        first_available = next(n for n in range(1, nsamples + 1) if n not in missing_set)
        ref_restart = os.path.join(source_root, f'g{first_available:05d}', restart_name)
        ensemble_file = treatment_ensemble_file
        if not os.path.isfile(ensemble_file):
            raise FileNotFoundError(f'Treatment parameter samples are missing: {ensemble_file}')

    # Treatment mode uses the historical ensemble; other modes use ic_key.
    if (not os.path.exists(ref_restart)):
        raise FileNotFoundError(f"Reference restart not found: {ref_restart}")
    if active_plot == 'all' and ensemble:
        print(f"\n[TREATMENT SOURCE] {treatment_source_case}\n"
              f"                   Template restart: {ref_restart}\n")
    else:
        print(f"\n[SKIP SPINUP] ic_key={ic_key!r}\n"
              f"             Using restart: {ref_restart}\n")


  else:
    # 3. Standard AD, Final, and Transient loop
    if (nyears_ad > 0):
      compsets.append(compset_type+'1850'+compset_base)  # ad_spinup
      suffix.append('ad_spinup')
      startyear.append(1)
      nyears.append(nyears_ad)
    if (nyears_final > 0):
      compsets.append(compset_type+'1850'+compset_base)  # Final spinup
      suffix.append('')
      startyear.append(1)
      nyears.append(nyears_final)
    if (nyears_trans != 0):
      compsets.append(compset_type+'20TR'+compset_base)  # Transient
      suffix.append('')
      startyear.append(run_startyear)
      nyears.append(nyears_trans)
    depends = np.cumsum(np.ones([len(compsets)],int))-2


if (twophase):                            #add the phase 2 compset and case info
    compsets.append(compset_type+'20TR'+compset_base)  #Transient phase 2
    nyears.append(nyears[-1])
    suffix.append('phase2')
    depends = np.append(depends, depends[-1]+1)
    startyear.append(run_startyear)
istreatment=np.zeros([len(compsets)],int)
ncases_pretreatment = len(compsets)

#Add treatment cases
if ('suffix' in treatment_options.keys()):
  for t in range(0,len(treatment_options['suffix'])):
    nyears.append(nyears_treatment)
    istreatment = np.append(istreatment, 1)
    if (do_spinup):
        depends = np.append(depends, ncases_pretreatment-1)
    else:
        depends = np.append(depends, -1)
    compsets.append(compsets[-1] if compsets else compset_type+'20TR'+compset_base)
    suffix.append(treatment_options['suffix'][t])
    startyear.append(startyear_treatment)

print('Machine: '+machine)
print('Run root directory:  '+runroot)
print('Case root directory: '+caseroot)
print('Input data directory: '+inputdata)
print('Model root directory: '+modelroot+'\n')

_required = [
    modelroot + '/cime/scripts/create_newcase',
    case_options['paramfile'],
    case_options['surffile'],
    case_options['domainfile'],
    case_options['metdir'] + '/1x1pt_US-SPR/all_hourly.nc',
    inputdata + '/lnd/clm2/paramdata/CNP_parameters_c180529.nc',
]
_missing = [p for p in _required if not os.path.exists(p)]
if _missing:
    raise SystemExit(
        'Missing files for the MYCI spinup:\n' + '\n'.join('  ' + p for p in _missing)
    )
_aero = (inputdata + '/atm/cam/chem/trop_mozart_aero/aero/'
         'aerosoldep_rcp4.5_monthly_1849-2104_1.9x2.5_c100402.nc')
if not os.path.isfile(_aero):
    print('Aerosol deposition file is absent. The run continues with zero '
          'black-carbon, organic-carbon, and dust deposition, as the peatland spinup did.')

print('\nELM simulation info:')
multisite_scripts=[]
for c in range(0,len(compsets)):
    print('Compset '+str(c+1)+': '+compsets[c])
    print('   Simulation starting year: '+str(startyear[c]))
    if (nyears[c] > 0):
        print('   Simulation length:        '+str(nyears[c]))
    multisite_scripts.append('')
    if (istreatment[c]):
        print('   Treatment:                '+ \
                treatment_options['suffix'][c-ncases_pretreatment])
    print('\n')
if (ensemble):
    print('Ensemble size:  '+str(nsamples))
    print('Parameter list: '+parm_list+'\n')

nsites = len(sites)
jobnum = np.zeros(len(compsets),int)  #list of submitted job ids

for site in sites:
  cases={}
  ncases = len(compsets)  #how many cases we are running
  scriptdir=os.getcwd()

  for c in range(0,ncases):
    mysuffix = '_'.join(filter(None,[suffix[c],case_suffix])).lstrip('_')

    cases[c] = model_ELM.ELMcase(caseid='',compset=compsets[c], site=site, \
        caseroot=caseroot,runroot=runroot,inputdata=inputdata,modelroot=modelroot, \
        machine=machine, exeroot=exeroot, suffix=mysuffix, queue = queue, \
        res=res, nyears=nyears[c],startyear=startyear[c], region_name=region_name, \
        lat_bounds=lat_bounds, lon_bounds=lon_bounds, np=numproc, point_list=point_list, \
        project=project)

    #Create the case
    cases[c].create_case()
    cases[c].case_options={}
    if (site != ''):
        cases[c].siteinfo = siteinfo[site]

    #Get the namelist options for this case
    for key in case_options.keys():
        if isinstance(case_options[key], list):
            cases[c].case_options[key] = case_options[key][c]
        else:
            cases[c].case_options[key] = case_options[key]
    if '20TR' in compsets[c] and not istreatment[c]:
        # Historical 20TR needs only the daily h0 tape used for restart checks.
        cases[c].case_options['hist_nhtfrq'] = '-24'
        cases[c].case_options['hist_mfilt'] = '365'
    #Add the treatment options (must be list format)
    if (istreatment[c]):
        for key in treatment_options.keys():
            cases[c].case_options[key] = treatment_options[key][c-ncases_pretreatment]
    #Other options
    cases[c].nutrients = nutrients
    cases[c].nutrient_comp = nutrient_comp
    cases[c].soil_decomp = soil_decomp
    cases[c].fates_pft=fates_pft
    cases[c].pft_duplicates = pft_duplicates
    #Set the custom parameter files
    if ('fates_paramfile' in case_options):
      cases[c].fates_paramfile = case_options['fates_paramfile']
    if ('paramfile' in case_options):
      cases[c].paramfile = case_options['paramfile']

    #Get forcing information
    print('Getting forcing information')
    if ('phase2' in suffix[c]):
      #Set the starting year from the last case
      cases[c].startyear = cases[c-1].startyear+cases[c-1].run_n
    if ('metdir' in cases[c].case_options.keys()):
        metdir = cases[c].case_options['metdir']
        cases[c].get_forcing(mettype=mettype, metdir=metdir)
    else:
        cases[c].get_forcing(mettype=mettype)

    # Record IC / forcing / diffs vs free-run (obs_zwt experiments)
    if obs_zwt_forcing:
        _notes_src = os.path.join(caseroot, 'CASE_NOTES_lstm_fixdur_obszwt.txt')
        _casedir = os.path.join(caseroot, cases[c].casename)
        if os.path.isfile(_notes_src) and os.path.isdir(_casedir):
            from datetime import datetime as _dt
            _notes_dst = os.path.join(_casedir, 'CASE_NOTES.txt')
            os.system(f'cp "{_notes_src}" "{_notes_dst}"')
            _met = cases[c].case_options.get('metdir', '')
            with open(_notes_dst, 'a') as _nf:
                _nf.write('\n')
                _nf.write('THIS CASE (filled at setup)\n')
                _nf.write('--------------------------\n')
                _nf.write(f'casename:        {cases[c].casename}\n')
                _nf.write(f'casedir:         {_casedir}\n')
                _nf.write(f'rundir:          {os.path.join(runroot, cases[c].casename, "run")}\n')
                _nf.write(f'ic_key:          {ic_key}\n')
                _nf.write(f'finidat:         {ref_restart}\n')
                _nf.write(f'metdir:          {_met}\n')
                _nf.write(f'obs_zwt_forcing: .true.\n')
                _nf.write(f'lstm_pheno_case: {lstm_pheno_case}\n')
                _nf.write(f'created:         {_dt.now().isoformat(timespec="seconds")}\n')

    #Set the initial data file (if depends on previous case)
    cases[c].dependcase=''

    if (depends[c] >= 0):
      #Set the iniial data file from the last year of the prev case
      finidat_year = cases[depends[c]].run_n+1
      if ('20TR' in cases[depends[c]].compset or 'trans' in cases[depends[c]].compset):
          finidat_year = run_startyear+cases[depends[c]].run_n

      cases[c].set_finidat_file(finidat_case=cases[depends[c]].casename, \
              finidat_year=finidat_year)
      cases[c].dependcase = cases[depends[c]].casename
    elif not do_spinup:
      # Set RUN_REFDATE and the namelist for either restart source.
      cases[c].set_finidat_file(finidat=ref_restart)
      if istreatment[c] and active_plot == 'all' and ensemble:
        # ensemble_copy() rewrites this template path to the same gNNNNN member.
        cases[c].dependcase = treatment_source_case
        # Missing members can be picked up by a later, explicit resume submission.
        cases[c].allow_missing_source_restarts = True

    # Only treatment cases are analyzed; spinup and historical 20TR provide restarts.
    if istreatment[c]:
      cases[c].postproc_vars = list(postproc_vars)
      cases[c].postproc_pfts = list(postproc_pfts)
      cases[c].postproc_startyear = startyear[c]
      cases[c].postproc_endyear = startyear[c] + nyears[c] - 1
      cases[c].postproc_freq = postproc_freq
    else:
      cases[c].postproc_vars=[]

    #Set up the case (surface, domain and pftdata)
    print('Setting up case for site: '+site)
    cases[c].setup_case()
    if (c == 0):
      #Get the surface and domain data
      cases[c].setup_domain_surfdata(makesurfdat=True,makedomain=True)
    if (ensemble):
        if (site == sites[0] and c == 0):
            #Get the ensemble file from the first site and case
            cases[c].setup_ensemble(parm_list=parm_list,np_ensemble=np_ensemble,nsamples=nsamples, \
                    ensemble_file=ensemble_file)
            ensemble_file = cases[c].ensemble_file
        else:
            #Use the ensemble file for subsequent cases and sites
            cases[c].setup_ensemble(parm_list=parm_list,np_ensemble=np_ensemble,nsamples=nsamples, \
                ensemble_file=ensemble_file)
    if ('20TR' in compsets[c] and not use_fates):
      #Get the dynamic PFT data
      cases[c].mask_grid = cases[0].mask_grid          #Get the mask from the first case
      cases[c].setup_domain_surfdata(makepftdyn=True)

    #Build the case
    print('Building case')
    cases[c].build_case()

    #Submit the case
    print('Submitting case')
    jobnum_depend=-1
    if (depends[c] >= 0):
        jobnum_depend = jobnum[depends[c]]
    #Set exeroot for all subsequent cases/sites so we don't have to rebuild
    if (depends[c] < 0 and site == sites[0]):
        exeroot = cases[c].exeroot
    if (ensemble):
        multisite_scripts[c] = cases[c].create_multisite_script([site], scriptdir)
        jobnum[c] = cases[c].submit_case(depend=jobnum_depend, \
            ensemble=ensemble,multisite_script=multisite_scripts[c])
    else:
        if (site == sites[0]):
            #Always use the multi-site script even for one site
            multisite_scripts[c] = cases[c].create_multisite_script(sites, scriptdir)
        if (site == sites[nsites-1]):
            jobnum[c] = cases[c].submit_case(depend=jobnum_depend, \
                ensemble=ensemble,multisite_script=multisite_scripts[c])
    #Return to script directory
    os.chdir(scriptdir)


#archive this script (based on name of first case)
archive_fname='./archive/'+cases[0].casename.replace('_ad_spinup','')
archive_fname=archive_fname.replace('1850','').replace('20TR','')+'_'+machine
if (nsites > 1):
    archive_fname = archive_fname.replace(site,'multisite')
os.system('mkdir -p archive')
if (ensemble):
    archive_fname = archive_fname+'_ensemble'
os.system('cp '+__file__+' '+archive_fname+'.py')

