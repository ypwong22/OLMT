#!/usr/bin/env python
import sys,os, time
import numpy as np
import subprocess
import pickle
import model_ELM
from optparse import OptionParser

#Python code used to manage the ensemble simulations 
#  and perform post-processing of model output.

parser = OptionParser()


parser.add_option("--case", dest="case", default="", \
                  help="Case name")
parser.add_option("--postproc_only", dest="postproc_only", default=False, \
                  action="store_true")
parser.add_option("--UQ_only", dest="UQ_only", default=False, \
                  action="store_true")
parser.add_option("--run_mcmc", dest="run_mcmc", default=False, \
                  action="store_true", help="Run MCMC after surrogate and GSA analysis")
parser.add_option("--resume", dest="resume", default=False, action="store_true", \
                  help="Skip members that already have their final restart")
parser.add_option("--skip_postproc", dest="skip_postproc", default=False, \
                  action="store_true", help="Run ensemble members without extraction or UQ analysis")
(options, args) = parser.parse_args()

#Load case object
myfile=open('pklfiles/'+options.case+'.pkl','rb')
mycase=pickle.load(myfile)

#get the node file and parse
def get_nodelist():
  # Let Slurm expand ranges using the allocation's actual node-name width.
  # The old hand-written expansion turned blc[001-006] into blc0001...blc0006.
  return subprocess.check_output(
      ['scontrol', 'show', 'hostnames', os.environ['SLURM_JOB_NODELIST']],
      text=True).splitlines()

def get_node_capacities(mynodes):
  # Slurm may allocate fewer tasks than MAX_TASKS_PER_NODE on a given node.
  tasks_per_node = os.environ['SLURM_TASKS_PER_NODE']
  capacities = []
  configured_capacity = mycase.npernode // mycase.np
  for group in tasks_per_node.split(','):
    group = group.strip()
    if '(x' in group:
      tasks, count = group.split('(x')
      capacities.extend([min(int(tasks) // mycase.np, configured_capacity)] * int(count.rstrip(')')))
    else:
      capacities.append(min(int(group) // mycase.np, configured_capacity))
  if len(capacities) != len(mynodes):
    raise RuntimeError('SLURM_TASKS_PER_NODE does not match allocated nodes')
  return capacities

def get_node_submit(pactive,process_nodes,mynodes,node_capacities):
    best_node = None
    best_load = None
    for n in range(0,len(mynodes)):
         ctn=0    #Counter for active processes on each node
         for p in range(0,len(processes)):
                if pactive[p] == 1 and process_nodes[p] == n:
                    ctn=ctn+1
         if ctn < node_capacities[n] and (best_load is None or ctn < best_load):
             best_node = n
             best_load = ctn
    return best_node

def check_run_success(n):
    success=False
    jobst = str(100000+n)
    rundir = mycase.rundir_UQ + '/g'+jobst[1:]
    yst = str(10000+mycase.startyear+mycase.run_n)[1:]
    #yst = '2010'
    if (os.path.isfile(rundir+'/'+mycase.casename+'.elm.r.'+yst+'-01-01-00000.nc')):
        success=True
    return success

def source_restart_available(n):
    """Whether this treatment member has a settled historical restart."""
    source_dir = os.path.normpath(os.path.join(
        mycase.rundir_UQ, '..', mycase.dependcase, f'g{n:05d}'))
    source_file = os.path.join(source_dir, os.path.basename(mycase.finidat))
    try:
        stat = os.stat(source_file)
    except FileNotFoundError:
        return False
    return stat.st_size > 0 and time.time() - stat.st_mtime >= 300

def active_processes(processes,process_jobnum,process_hang):
    """Returns the number of processes that are still running."""
    pactive=[]
    n=0
    for process in processes:
        if process.poll() is None:  # None means the process is still running
            #Check if final restart file created
            pactive.append(1)
            if (check_run_success(process_jobnum[n])):
                process_hang[n] = process_hang[n]+1
            if process_hang[n] == 30:
                process.terminate()  # Signal srun itself so Slurm can release the step
            elif process_hang[n] == 60:
                process.kill()
        else:
            pactive.append(0)
            # srun may exit before the remote task's restart becomes visible
            # on the shared filesystem. Recheck on later polls.
            if (mycase.postprocessed[n] == 0):
                success = check_run_success(process_jobnum[n])
                if success:
                    ierr = postprocess_ensemble(process_jobnum[n])
                    mycase.postprocessed[n] = 1
        n=n+1
    return pactive

def postprocess_ensemble(n):
  #Postprocess
  if mycase.postproc_vars and not options.skip_postproc:
      for v in mycase.postproc_vars:
        hnum=1
        mypfts=[0]
        if ('_pft' in v):
            #PFT level outputs requested
            hnum=2
            mypfts=mycase.postproc_pfts
        for p in mypfts:
          if (mycase.postproc_freq == 'daily' or mycase.postproc_freq == 'hourly'):  #default
            mycase.postprocess(v, ens_num=n,startyear=mycase.postproc_startyear, \
                  endyear=mycase.postproc_endyear,index=p,hnum=hnum)
          elif (mycase.postproc_freq == 'monthly'):  #monthly
            mycase.postprocess(v, ens_num=n,startyear=mycase.postproc_startyear, \
                  endyear=mycase.postproc_endyear,index=p,hnum=hnum, dailytomonthly=True)
          elif (mycase.postproc_freq == 'annual'):  #annual
            mycase.postprocess(v, ens_num=n,startyear=mycase.postproc_startyear, \
                  endyear=mycase.postproc_endyear,index=p,hnum=hnum, annualmean=True)
  return 0

def analysis_vars():
  """Names written to output by postprocess(), including selected PFT indices."""
  result = []
  for var in mycase.postproc_vars:
    if '_pft' in var:
      result.extend(var + str(pft) for pft in mycase.postproc_pfts)
    else:
      result.append(var)
  return result

workdir = os.getcwd()

if (not options.UQ_only):
  mycase.output = {}
  processes=[]
  process_jobnum=[]
  process_hang=[]    #Keep track of how long process has been hanging
  mycase.postprocessed=np.zeros([mycase.nsamples],int)
  n_job = 1
  skipped_source_members = set()
  pactive = []
  if (mycase.noslurm == False):
    process_nodes = []
    mynodes = get_nodelist()
    node_capacities = get_node_capacities(mynodes)

  #Run the simulations 
  while (n_job <= mycase.nsamples):
    if options.resume and check_run_success(n_job):
      n_job += 1
      continue
    if (getattr(mycase, 'allow_missing_source_restarts', False)
            and not source_restart_available(n_job)):
      skipped_source_members.add(n_job)
      n_job += 1
      continue
    pactive = active_processes(processes,process_jobnum,process_hang)
    if (sum(pactive) < int(mycase.np_ensemble)):
      if mycase.noslurm == False:
        node_submit = get_node_submit(pactive, process_nodes, mynodes, node_capacities)
        if node_submit is None:
          time.sleep(1)
          continue
      jobst = str(100000+n_job)
      rundir = mycase.rundir_UQ + '/g'+jobst[1:]+'/'
      log_file_path = f"{rundir}e3sm_log.txt"
      #Copy relevant files
      if not options.postproc_only:
        mycase.ensemble_copy(n_job)
      with open(log_file_path, "w") as log_file:
        if (mycase.noslurm == False):
          # pathfinder's slurm enforces strict core-granularity cpu binding
          # by default, which srun can fail to satisfy for a 1-task/1-cpu
          # step ("CPU binding outside of job step allocation").
          # A nodelist alone does not limit a step to one node: without -N 1,
          # Slurm can inherit the batch allocation's node count and hold all
          # of its nodes, blocking the other ensemble members.
          command = ['srun', '-N', '1', '-n', str(mycase.np), '-c', '1', '--exact']
          if 'pathfinder' in mycase.machine:
              # The batch job reserves all node memory (--mem-per-cpu=0gb).
              # Give each step a positive memory request so parallel steps do
              # not each inherit the full allocation. Match the working OLMT
              # Pathfinder ensemble's 1.3 GiB per-member request.
              command.extend(['--mem=1332M', '--cpu-bind=none'])
          command.extend(['-w', mynodes[node_submit], mycase.exeroot+'/e3sm.exe'])
          process_nodes.append(node_submit)
        else:
          command = [mycase.exeroot+'/e3sm.exe']
        if (options.postproc_only):
            command=['ls']
        process = subprocess.Popen(command, stderr=subprocess.STDOUT, cwd=rundir, stdout=log_file)
        processes.append(process)
        process_jobnum.append(n_job)
        process_hang.append(0)
      n_job=n_job+1
    else:
      time.sleep(1)

  while (sum(pactive) > 0):
    pactive = active_processes(processes,process_jobnum,process_hang)
    time.sleep(1)

  # Check all members after the launchers have exited. A remote task can keep
  # writing its restart briefly after its srun launcher disappears.
  missing = [n for n in range(1, mycase.nsamples+1)
             if n not in skipped_source_members and not check_run_success(n)]
  deadline = time.monotonic() + 3600
  while missing and time.monotonic() < deadline:
    time.sleep(30)
    active_processes(processes, process_jobnum, process_hang)
    missing = [n for n in missing if not check_run_success(n)]
  mycase.create_pkl(outdir=mycase.OLMTdir+'/pklfiles/')
  if skipped_source_members:
    print(f'Skipped {len(skipped_source_members)} members without settled source restarts; '
          f'first missing: {sorted(skipped_source_members)[:10]}', flush=True)
  if missing:
    raise SystemExit('Ensemble members missing final restarts: '+str(missing))

#UQ part of code

if mycase.postproc_vars and not options.skip_postproc and not (
        not options.UQ_only and skipped_source_members):
    variables = analysis_vars()
    #Train surrogate models
    mycase.train_surrogate(variables)
    mycase.plot_surrogate(variables)

    #run GSA
    mycase.GSA(variables)
    mycase.plot_GSA(variables)

    # Plot ensemble percentiles for each postprocessed variable
    for var in variables:
      mycase.plot_ensemble(var)
    
    #Save postprocessed output
    mycase.create_pkl(outdir=mycase.OLMTdir+'/pklfiles/')

    #run MCMC
    #Set intial values for parameters
    if options.run_mcmc and mycase.obs:
        #Run MCMC for the observation variables
        obs_mcmc = [v for v in mycase.postproc_vars if v in mycase.obs.keys()]
        # Always run single-site MCMC first
        mycase.MCMC(obs_mcmc, nwalkers=24, nsteps=10000, multisite=False)
        
        # Check if multisite MCMC should be run
        if hasattr(mycase, 'all_sites') and mycase.all_sites is not None and len(mycase.all_sites) > 1:
            print(f"Running multisite MCMC for {len(mycase.all_sites)} sites: {mycase.all_sites}")
            mycase.MCMC(obs_mcmc, nwalkers=24, nsteps=10000, multisite=True)
            
        #Save postprocessed output
        mycase.create_pkl(outdir=mycase.OLMTdir+'/pklfiles/')

elif not options.UQ_only and skipped_source_members and mycase.postproc_vars and not options.skip_postproc:
    print('Deferring ensemble analysis until the missing source members have run.', flush=True)




