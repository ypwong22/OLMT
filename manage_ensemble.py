#!/usr/bin/env python
import sys,os, time
import numpy as np
import subprocess
import pickle
import model_ELM
from optparse import OptionParser
import copy
from concurrent.futures import ProcessPoolExecutor, as_completed


#Python code used to manage the ensemble simulations 
#  and perform post-processing of model output.

parser = OptionParser()


parser.add_option("--case", dest="case", default="", \
                  help="Case name")
parser.add_option("--postproc_only", action="store_true", dest="postproc_only", \
                  default=False, help="Skip ensemble simulations and only post-process existing output")
(options, args) = parser.parse_args()

#Load case object
myfile=open('pklfiles/'+options.case+'.pkl','rb')
mycase=pickle.load(myfile)

#get the node file and parse
def get_nodelist():
  mynodes=[]
  nodelist=os.environ['SLURM_JOB_NODELIST'].split('xxx')
  print(nodelist)
  for n in nodelist:
    if ('[' in n):
        node_prefix=n.split('[')[0]
        nodelist2=n.split('[')[1].split(',')
        for n2 in nodelist2:
          if ('-' in n2):
            firstnode=n2.split('-')[0]
            lastnode=n2.split('-')[1].strip(']')
            for nn in range(int(firstnode),int(lastnode)+1):
              if ('baseline' in mycase.machine):
                nstr = str(nn)
              elif ('pathfinder' in mycase.machine):
                nstr = str(1000+nn)[1:]
              else:
                nstr = str(10000+nn)[1:]
              mynodes.append(node_prefix+nstr)
          else:
              n2=n2.strip(']')
              if ('baseline' in mycase.machine):
                nstr=str(n2)
              elif ('pathfinder' in mycase.machine):
                nstr = str(1000+int(n2))[1:]
              else:
                nstr=str(10000+n2)[1:]
              mynodes.append(node_prefix+nstr)
    else:
        mynodes.append(n)
  return mynodes

def get_node_submit(pactive,process_nodes,mynodes):
    node_submit=0
    for n in range(0,len(mynodes)):
         ctn=0    #Counter for active processes on each node
         for p in range(0,len(processes)):
                if pactive[p] == 1 and process_nodes[p] == n:
                    ctn=ctn+1
         if (ctn < mycase.npernode/mycase.np):
             #If this node is not full, submit
             node_submit=n
    return(node_submit)

def check_run_success(n):
    success=False
    jobst = str(100000+n)
    rundir = mycase.runroot+'/UQ/'+mycase.casename+'/g'+jobst[1:]
    yst = str(10000+mycase.startyear+mycase.run_n)[1:]
    if (os.path.isfile(rundir+'/'+mycase.casename+'.elm.r.'+yst+'-01-01-00000.nc')):
        success=True
    return success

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
            if (process_hang[n] > 30):
                process.kill()  # Force kill the process
        else:
            pactive.append(0)

            # severe serial blockage bug; do this separately
            ##Post-process ensemble member if it hasn't yet been done
            #if (mycase.postprocessed[n] == 0):
            #    print(n, check_run_success(process_jobnum[n]))
            #    if (check_run_success(process_jobnum[n])):
            #        ierr = postprocess_ensemble(process_jobnum[n])
            #    else:
            #        print('Ensemble member '+str(process_jobnum[n])+ \
            #                'Failed to complete')
            #    mycase.postprocessed[n] = 1
        n=n+1
    return pactive

def postprocess_ensemble(n):
  #Postprocess
  if (mycase.postproc_vars != []):
      for v in mycase.postproc_vars:
        hnum=1
        mypfts=[0]
        if ('_pft' in v):
            #PFT level outputs requested
            hnum=2
            mypfts=mycase.postproc_pfts
        for p in mypfts:
          if (mycase.postproc_freq == 'daily'):  #default
            mycase.postprocess(v, ens_num=n,startyear=mycase.postproc_startyear, \
                  endyear=mycase.postproc_endyear,index=p,hnum=hnum)
          elif (mycase.postproc_freq == 'monthly'):  #monthly
            mycase.postprocess(v, ens_num=n,startyear=mycase.postproc_startyear, \
                  endyear=mycase.postproc_endyear,index=p,hnum=hnum, dailytomonthly=True)
          elif (mycase.postproc_freq == 'annual'):  #annual
            mycase.postprocess(v, ens_num=n,startyear=mycase.postproc_startyear, \
                  endyear=mycase.postproc_endyear,index=p,hnum=hnum, annualmean=True)
  return 0

workdir = os.getcwd()

if not options.postproc_only:
    processes=[]
    process_jobnum=[]
    process_hang=[]    #Keep track of how long process has been hanging
    mycase.postprocessed=np.zeros([mycase.nsamples],int)
    n_job = 1
    if (mycase.noslurm == False):
        process_nodes = []
        mynodes = get_nodelist()

    print(mynodes)

    # estimated memory need per member, GB -> MB
    memory_per_member_mb = int(np.ceil(1.3*1024))

    # schedulable memory on pathfinder
    node_memory_mb = 474040
    members_per_node = int(np.floor(min(mycase.npernode/mycase.np, float(node_memory_mb)/memory_per_member_mb)))

    #Run the simulations
    while (n_job <= mycase.nsamples):
      pactive = active_processes(processes,process_jobnum,process_hang)
      if (sum(pactive) < int(mycase.np_ensemble)):
        jobst = str(100000+n_job)
        rundir = mycase.runroot+'/UQ/'+mycase.casename+'/g'+jobst[1:]+'/'
        log_file_path = f"{rundir}e3sm_log.txt"
        #Copy relevant files
        mycase.ensemble_copy(n_job)
        with open(log_file_path, "w") as log_file:
           if (mycase.noslurm == False):
             node_submit=get_node_submit(pactive,process_nodes,mynodes)
             ## command = ['srun -n '+str(mycase.np)+' -c 1 -w '+mynodes[node_submit]+' '+mycase.exeroot+'/e3sm.exe']
             # fix pathfinder CPU binding and unavailable memory errors
             command = ('srun --exclusive -N 1 -n '+str(mycase.np)+' -c 1'
                        +' --mem='+str(memory_per_member_mb)+'M --cpu-bind=threads'
                        +' -w '+mynodes[node_submit]+' '+mycase.exeroot+'/e3sm.exe')
             process_nodes.append(node_submit)
           else:
             command = [mycase.exeroot+'/e3sm.exe']
           print(command, flush=True)
           process = subprocess.Popen(command, shell=True, stderr=subprocess.STDOUT, cwd=rundir, stdout=log_file)
           processes.append(process)
           process_jobnum.append(n_job)
           process_hang.append(0)
        n_job=n_job+1
      else:
        time.sleep(1)

    while (sum(pactive) > 0):
        pactive = active_processes(processes,process_jobnum,process_hang)
        time.sleep(1)

    mycase.create_pkl()   # snapshot current state so workers can load a consistent copy

    print('Successfully finished the simulation phase.', flush=True)
else:
    print('Skipping the simulation phase (--postproc_only).', flush=True)


#Moved from above to here to avoid blocking ensemble member submission
#Postprocess all completed ensemble members now that the run phase is done
workdir = os.getcwd()   # already captured early in the script, before any chdir happens

def _postprocess_worker(casename, member):
    myfile = open(workdir+'/pklfiles/'+casename+'.pkl','rb')
    mycase = pickle.load(myfile)
    myfile.close()
    result = {}
    if (mycase.postproc_vars != []):
        for v in mycase.postproc_vars:
            hnum=1
            mypfts=[0]
            if ('_pft' in v):
                hnum=2
                mypfts=mycase.postproc_pfts
            for p in mypfts:
                if (mycase.postproc_freq == 'daily'):
                    mycase.postprocess(v, ens_num=member, startyear=mycase.postproc_startyear,
                          endyear=mycase.postproc_endyear, index=p, hnum=hnum)
                elif (mycase.postproc_freq == 'monthly'):
                    mycase.postprocess(v, ens_num=member, startyear=mycase.postproc_startyear,
                          endyear=mycase.postproc_endyear, index=p, hnum=hnum, dailytomonthly=True)
                elif (mycase.postproc_freq == 'annual'):
                    mycase.postprocess(v, ens_num=member, startyear=mycase.postproc_startyear,
                          endyear=mycase.postproc_endyear, index=p, hnum=hnum, annualmean=True)
                var_out = v+str(p) if '_pft' in v else v
                result[var_out] = mycase.output[var_out][:, member-1].copy()
    return member, result

successful_members = [n for n in range(1, mycase.nsamples+1) if check_run_success(n)]
for n in range(1, mycase.nsamples+1):
    if n not in successful_members:
        print('Ensemble member '+str(n)+' failed to complete')

with ProcessPoolExecutor(max_workers=min(16, os.cpu_count())) as executor:
    futures = {executor.submit(_postprocess_worker, mycase.casename, n): n for n in successful_members}  
    for future in as_completed(futures):
        member, result = future.result()
        for var_out, values in result.items():
            if var_out not in mycase.output:
                mycase.output[var_out] = np.zeros([len(values), mycase.nsamples], float)
            mycase.output[var_out][:, member-1] = values

mycase.create_pkl()   # snapshot current state

print('Successfully finished the postproc phase.', flush=True)


#Train surrogate models
##mycase.train_surrogate(mycase.postproc_vars)

###run GSA
##mycase.GSA(mycase.postproc_vars)

#Save postprocessed output
#mycase.create_pkl()
