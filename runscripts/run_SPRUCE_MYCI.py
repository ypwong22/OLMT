import sys
sys.path.append('..')
import model_ELM
from OLMTutils import get_machine_info, get_site_info
import os
import numpy as np


#Get default directories, automatically detect machine if machine_name=''
#machine, rootdir, inputdata = get_machine_info(machine_name='')
machine = 'pathfinder'
rootdir = '/scratch/hpcl-cli185/ywo/ELM_SPRUCE'
inputdata = '/projects/hpcl-cli185/proj-shared/ywo/E3SM/inputdata'


#set rootdir and inputdata below if you want to override defaults
caseroot= rootdir+'/e3sm_cases'
runroot = rootdir+'/e3sm_run'
#TODO:  add option to clone repository
mode = 'MYCI'
if mode == 'default':
  modelroot = os.environ['HOME']+'/models/ELM_Peatlands_rb2024'  #Default model directory
elif mode == 'MYCI':
  modelroot = os.environ['HOME']+'/models/ELM_SPRUCE'  #Modified model directory
  # os.system('cd ~/models/ELM_SPRUCE; git checkout yw/elm_nutrients; cd ~/models/OLMT/runscripts')
else:
  raise Exception(f'Unrecognized mode {mode}')
#param = 'default' # default or optim
param = 'optim'

#We are going to use a pre-built executable. Set exeroot='' to build
#exeroot = '/gpfs/wolf2/cades/cli185/proj-shared/ywo/E3SM/output/20260226_US-SPR_ICB1850CNRDCTCBC_ad_spinup_default_optim/bld'
exeroot = ''
#----------------------Required inputs---------------------------------------------
sites = 'US-SPR'           #Site or list of sites (6-character FLUXNET ID) or 'all for all sites in group
sitegroup = 'AmeriFlux'    #Sites defined in <inputdata>/lnd/clm2/PTCLM/<sitegroup>_sitedata.txt
mettype = 'site'           #Site or reanalysis product
case_suffix = f'{mode}_{param}' # '_met2021'         #Identifier for cases (leave blank if none)

use_cpl_bypass = True     #Coupler bypass for meteorology
use_SP         = False     #Use Satellite phenolgy mode (doesn't yet work with FATES-SP)
use_fates      = False     #Use FATES compsets
fates_nutrient = True      #Use FATES nutrient (parteh_mode = 2)

nyears_ad      =  200 #0 # 200      #number of years for ad spinup
nyears_final   =  400 #0 # 400      #number of years for final spinup OR for SP run
nyears_trans   =  165 #0 # 165      #number of years for transient run 
                           #  If -1, the final year will be the last year of forcing data.
run_startyear  = 1850 # 2015 # 1850      #Starting year for transient run OR for SP run


#---------------------Optional inputs via namelist variables------------------------
#Define a dictionary to handle namelist options.
#note:  set  'surffile', 'domainfile', 'pftdynfile', 'metdir' instead of the standard namelist variables for those files.
#note:  Also set options here that use CPPDEFS (e.g. marsh, humhol)
#case_options['option'] = value or [value1, value2, value3] if applying different options to different compsets
case_options={}
case_options['humhol'] = True
case_options['metdir'] = inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/' # version_2021'
case_options['surffile'] = inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/surfdata_spruce.nc'
case_options['pftdynfile'] = inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/pftdyn/surfdata.pftdyn_plot07.nc'
case_options['stream_fldfilename_ndep'] = inputdata+'/lnd/clm2/ndepdata/fndep_clm_rcp4.5_simyr1849-2106_1.9x2.5_c100428.nc'
case_options['use_nofire'] = '.true.'
if mode == 'default':
  case_options['nu_com'] = 'RD'
  if param == 'default':
    case_options['paramfile'] = inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/clm_params_SPRUCE_20260723_US-SPR_ICB20TRCNPRDCTCBC_default_full.nc'
  elif param == 'optim':
    ##case_options['paramfile'] = inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/clm_params_SPRUCE_UQ_20231118_g03067.nc_npcompet'
    case_options['paramfile'] = inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/clm_params_SPRUCE_20260723_US-SPR_ICB20TRCNPRDCTCBC_default_full.nc_g01887'
  else:
    raise Exception (f'Unrecognized param option {param}')

elif mode == 'MYCI':
  case_options['nu_com'] = 'MYCI'

  if param == 'default':
    case_options['paramfile'] = inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/clm_params_SPRUCE_20260723_US-SPR_ICB20TRCNPRDCTCBC_default_full.nc_g01887_npcompet'
  elif param == 'optim':
    case_options['paramfile'] = inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/clm_params_SPRUCE_20260909_US-SPR_ICB20TRCNPMYCICTCBC_MYCI_full.nc_g03302'
  else:
    raise Exception (f'Unrecognized param option {param}')

else:
  raise Exception(f'Unrecognized mode = {mode}')


#--------------------ensemble options------------------------------------------------
parm_list    = '' #Set parameter list (leave blank for no ensemble)
ensemble_file  = ''     #File containing samples (if blank, OLMT will generate one)
nsamples       =  4000    #number of samples to run
np_ensemble    =  384    #number of ensemble numbers to run in parallel (MUST be <= nsamples)

postproc_col  = ['TBOT', 'TSOI', 'H2OSFC', 'H2OSOI', 'GPP', 'NEE', 'NEP', 'NPP', 'MR', 'AR', 'HR', 'AGNPP', 'FROOTC_ALLOC',
                 'TOTLITC', 'TOTSOMC', 'FPG', 'SMINN_vr','SOLUTIONP_vr', 'SMIN_NH4_vr', 'SMIN_NO3_vr',
                 'LITR1C_vr','LITR2C_vr','LITR3C_vr', 'LITR1N_vr','LITR2N_vr','LITR3N_vr',
                 'LITR1P_vr','LITR2P_vr','LITR3P_vr', 'ZWT', 'FPI', 'FPG_P', 'FPI_P',
                 'ACTUAL_IMMOB','ACTUAL_IMMOB_P']
postproc_pft = ['AGNPP','TLAI','FROOTC_ALLOC','GPP','NPP','MR','AR','GR','XR','TOTVEGC','TOTVEGC_ABG',
                'LEAFC','FROOTC','LIVECROOTC','DEADCROOTC','LIVESTEMC','DEADSTEMC',
                'AVAILC','CPOOL','NPOOL','PPOOL','XSMRPOOL','RETRANSN_TO_NPOOL','RETRANSP_TO_PPOOL',
                'PLANT_NDEMAND','PLANT_PDEMAND','SMINN_TO_NPOOL','SMINP_TO_PPOOL']
if mode == 'modified' or mode == 'MYCI':
   postproc_pft += ['FPG_PATCH', 'FPG_P_PATCH',
                    'PLANT_NDEMAND_POT','PLANT_PDEMAND_POT','FROOT_NDEMAND_POT',
                    'FROOT_PDEMAND_POT','FUNGI_NDEMAND_POT','FUNGI_PDEMAND_POT',
                    'FUNGI_LITR1_NDEMAND','FUNGI_LITR2_NDEMAND','FUNGI_LITR3_NDEMAND',
                    'FUNGI_LITR1_PDEMAND','FUNGI_LITR2_PDEMAND','FUNGI_LITR3_PDEMAND',
                    'FUNGI_SOM_TO_NPOOL', 'FUNGI_SOM_TO_PPOOL',
                    'PLANT_NALLOC','PLANT_PALLOC',
                    'FUNGI_INHIB_PATCH','ZWT_FROOT_PATCH','FFR_SRA_PATCH',
                    'FFR_N_PATCH','FFR_P_PATCH','FFR_TSOI_PATCH','FFR_SWC_PATCH',
                    'FFR_FPG_PATCH','FFR_FPG_P_PATCH','FFN_N_PATCH','FFN_P_PATCH',
                    'FFN_NSC_PATCH','CPOOL_TO_FUNGI']
postproc_vars = postproc_col + [var+'_pft' for var in postproc_pft]
postproc_startyear = 2015
postproc_endyear   = 2023
postproc_freq      = 'annual'   #Can be daily, monthly, annual


#----------------------Define treatment cases ----------------------------------------
#
#Treatment cases will use the same compset as the last case, and will inherit case_options unless overwritten
#Specify additional options for treatments as a list (one for each desired treatment)
nyears_treatment   = 9                               #number of years to run treatment simulation (assumed all same)
startyear_treatment = run_startyear + nyears_trans   #Starting year (assuming to start from end of transient
treatment_options={}
#Treatment cases
treatments=['TAMB','T0.00','T2.25','T4.50','T6.75','T9.00','T0.00eCO2','T2.25eCO2', \
            'T4.50eCO2','T6.75eCO2','T9.00eCO2']
plots=[7,6,20,13,8,17,19,11,4,16,10]  #Plot numbers corresponding to each treatment
#Add Treatment cases
treatment_options['suffix'] = treatments
treatment_options['metdir'] = []
treatment_options['pftdynfile']=[]
treatment_options['startdate_add_co2'] = []
treatment_options['add_co2'] = []
for p in range(0,len(plots)):
    plotstr = str(100+plots[p])[1:]
    treatment_options['metdir'].append(case_options['metdir']+'/plot'+plotstr)  #Each case has its own met data directory
    #Each case has its own dynamic PFT file
    treatment_options['pftdynfile'].append(inputdata+'/atm/datm7/CLM1PT_data/SPRUCE_data/pftdyn/surfdata.pftdyn_plot'+plotstr+'.nc')
    treatment_options['startdate_add_co2'].append('20160301')
    if ('eCO2' in treatments[p]):
       treatment_options['add_co2'].append(500)
    else:
       treatment_options['add_co2'].append(0)

treatment_finidat = []
if (nyears_ad + nyears_final + nyears_trans) == 0:
  # Only use if no transient case
  for p in range(0,len(plots)):
    finidat_case = "20260226_US-SPR_ICB20TRCNP" + case_options["nu_com"] + "CTCBC_" + case_suffix
    treatment_finidat.append(runroot + f'{finidat_case}/run/{finidat_case}.elm.r.2015-01-01-00000.nc')

#Ensure treatment points to restart file
if (nyears_ad + nyears_final + nyears_trans) == 0 and len(treatment_finidat) == 0:
   raise Exception('Need to provide a treatment case restart file if running alone.')


#---------------End of user input -----------------------------------------------------


#Check to see if all reqested sites exist
siteinfo = get_site_info(inputdata, sitegroup=sitegroup)
if not isinstance(sites,list):
    sites=[sites]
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

#Construct the list of compsets and suppring information
compset_type="I"
if (use_cpl_bypass):
    compset_type='ICB'
#Construct the list of compsets and supporting information
twophase=False
compset_base=f'CNP{case_options["nu_com"]}CTCBC'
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
if (use_SP):
  compsets.append(compset_type+'ELMBC')
  suffix.append('')
  startyear.append(run_startyear)
  nyears.append(nyears_final)
  depends=[-1]
else:
  if (nyears_ad > 0):
    compsets.append(compset_type+'1850'+compset_base.replace('CNP','CN'))  #ad_spinup
    suffix.append('ad_spinup')
    startyear.append(1)
    nyears.append(nyears_ad)
  if (nyears_final > 0):
    compsets.append(compset_type+'1850'+compset_base)  #Final spinup
    suffix.append('')
    startyear.append(1)
    nyears.append(nyears_final)
  if (nyears_trans != 0):
    compsets.append(compset_type+'20TR'+compset_base)  #Transient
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

ensemble=False
if (parm_list != ''):
    ensemble=True

#Add treatment cases
if ('suffix' in treatment_options.keys()):
  for t in range(0,len(treatment_options['suffix'])):
    nyears.append(nyears_treatment)
    istreatment = np.append(istreatment, 1)
    depends = np.append(depends, ncases_pretreatment-1)
    if len(compsets) == 0:
      compsets.append(compset_type+'20TR'+compset_base)
    else:
      compsets.append(compsets[-1])
    suffix.append(treatment_options['suffix'][t])
    startyear.append(startyear_treatment)

print('Machine: '+machine)
print('Run root directory:  '+runroot)
print('Case root directory: '+caseroot)
print('Input data directory: '+inputdata)
print('Model root directory: '+modelroot+'\n')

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
  ncases=len(compsets)  #how many cases we are running
  scriptdir=os.getcwd()

  for c in range(0,ncases):
    mysuffix = '_'.join(filter(None,[suffix[c],case_suffix]))

    cases[c] = model_ELM.ELMcase(caseid='',compset=compsets[c], site=site, \
        caseroot=caseroot,runroot=runroot,inputdata=inputdata,modelroot=modelroot, \
        machine=machine, exeroot=exeroot, suffix=mysuffix, \
        res='hcru_hcru', nyears=nyears[c],startyear=startyear[c])

    #Create the case
    cases[c].create_case()
    cases[c].case_options={}
    cases[c].siteinfo = siteinfo[site]
    #Get the namelist options for this case
    for key in case_options.keys():
        if isinstance(case_options[key], list):
            cases[c].case_options[key] = case_options[key][c]
        else:
            cases[c].case_options[key] = case_options[key]
    #Add the treatment options (must be list format)
    if (istreatment[c]):
        for key in treatment_options.keys():
            if isinstance(treatment_options[key], list):
              cases[c].case_options[key] = treatment_options[key][c-ncases_pretreatment]
            else:
              cases[c].case_options[key] = treatment_options[key]
    #Other options
    cases[c].fates_nutrient=fates_nutrient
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

    #Set the initial data file (if depends on previous case)
    cases[c].dependcase=''
    if (depends[c] >= 0):
      #Set the iniial data file from the last year of the prev case
      finidat_year = cases[depends[c]].run_n+1
      if ('20TR' in cases[depends[c]].compset or 'trans' in cases[depends[c]].compset):
          finidat_year = 1850+cases[depends[c]].run_n
      cases[c].set_finidat_file(finidat_case=cases[depends[c]].casename, \
              finidat_year=finidat_year)
      cases[c].dependcase = cases[depends[c]].casename
    elif (istreatment[c] and len(treatment_finidat) > 0):
      cases[c].set_finidat_file(finidat=treatment_finidat[c-ncases_pretreatment])


    #Set postprocessing variables for ensemble
    if ((c == ncases-1 or istreatment[c])): # and ensemble
      cases[c].postproc_vars = postproc_vars
      cases[c].postproc_startyear = postproc_startyear
      cases[c].postproc_endyear = postproc_endyear
      cases[c].postproc_freq = postproc_freq
    else:
      cases[c].postproc_vars=[]

    #Set up the case (surface, domain and pftdata)
    print('Setting up case for site: '+site)
    cases[c].setup_case()
    if (c == 0):
      #Get the surface and domain data 
      cases[c].setup_domain_surfdata(makesurfdat=True,makedomain=True)
      if (ensemble and site == sites[0]):
        cases[c].setup_ensemble(parm_list=parm_list,np_ensemble=np_ensemble,nsamples=nsamples)
        ensemble_file = cases[c].ensemble_file
    elif (ensemble):
      #Set up ensemble file using the file generated in the first site and case
      cases[c].setup_ensemble(parm_list=parm_list,np_ensemble=np_ensemble,ensemble_file=ensemble_file)
    if (c == 2 and not use_fates):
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
    if (site == sites[0]):
        #Always use the multi-site script even for one site
        multisite_scripts[c] = cases[c].create_multisite_script(sites, scriptdir)
    if (site == sites[nsites-1] or ensemble):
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


