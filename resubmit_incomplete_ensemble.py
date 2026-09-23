#!/usr/bin/env python3
"""Clean and concurrently rerun incomplete members of an existing ELM ensemble."""

import os
import pickle
import subprocess
import time
from pathlib import Path
from optparse import OptionParser
from concurrent.futures import ProcessPoolExecutor, as_completed

import model_ELM


parser = OptionParser()

parser.add_option("--case", dest="case", default="", \
                  help="Case name")
parser.add_option("--expect_count", dest="expect_count", \
                  help="Expected number of history and restart files named in the pattern <case_name>.*.nc")
parser.add_option("--check_only", action="store_true", dest="check_only", default=False, \
                  help="Only check the missing files.")
(options, args) = parser.parse_args()


# Change settings here; this script intentionally has no command-line arguments.
case_name = options.case
expected_output_count = int(options.expect_count)
members_to_rerun = []  # Leave empty to discover every incomplete g*/ directory automatically.
tasks_per_member = 1  # Each makeup simulation uses one MPI task and one CPU core.
jobs_per_node = 16 #None  # None uses mycase.npernode // tasks_per_member, matching the original manager.
max_parallel = None  # None uses all calculated core slots, capped by mycase.np_ensemble.
poll_seconds = 2


with open(Path("pklfiles") / f"{case_name}.pkl", "rb") as case_file:
    mycase = pickle.load(case_file)

ensemble_root = Path(mycase.runroot) / "UQ" / mycase.casename
output_pattern = "*.nc" # f"{mycase.casename}.*.nc"
restart_year = f"{mycase.startyear + mycase.run_n:04d}"

if members_to_rerun:
    members = sorted(set(members_to_rerun))
else:
    members = []
    for run_directory in sorted(ensemble_root.glob("g*/")):
        if run_directory.name[1:].isdigit() and len(list(run_directory.glob(output_pattern))) != expected_output_count:
            members.append(int(run_directory.name[1:]))

members = [member for member in members if 1 <= member <= mycase.nsamples]
if not members:
    print(f"Every ensemble directory contains {expected_output_count} matching NetCDF files; nothing to rerun.")
    raise SystemExit(0)
else:
    print(f"Incomplete members ({len(members)}): {' '.join(str(member) for member in members)}", flush=True)

if not options.check_only:

    if tasks_per_member < 1:
        raise SystemExit("tasks_per_member must be positive.")
    calculated_jobs_per_node = max(1, int(mycase.npernode) // tasks_per_member)
    jobs_per_node = calculated_jobs_per_node if jobs_per_node is None else int(jobs_per_node)
    requested_parallel = int(mycase.np_ensemble) if max_parallel is None else int(max_parallel)
    if requested_parallel < 1 or jobs_per_node < 1 or tasks_per_member < 1:
        raise SystemExit("max_parallel, jobs_per_node, and tasks_per_member must be positive when they are set.")

    requested_parallel = int(mycase.np_ensemble) if max_parallel is None else int(max_parallel)
    if requested_parallel < 1 or jobs_per_node < 1:
        raise SystemExit("max_parallel and jobs_per_node must both be positive when they are set.")
    if mycase.noslurm:
        nodes = ["local"]
        node_capacity = {"local": requested_parallel}
    else:
        if "SLURM_JOB_NODELIST" not in os.environ:
            raise SystemExit("This case requires Slurm, but the script is not running inside a Slurm allocation.")
        node_result = subprocess.run(["scontrol", "show", "hostnames", os.environ["SLURM_JOB_NODELIST"]],
                                    check=True, capture_output=True, text=True)
        nodes = [node for node in node_result.stdout.splitlines() if node]
        if not nodes:
            raise SystemExit("Slurm returned an empty node list for this allocation.")
        node_capacity = {node: jobs_per_node for node in nodes}

    parallel_limit = min(requested_parallel, sum(node_capacity.values()))
    node_active = {node: 0 for node in nodes}
    pending = list(members)
    active = []
    failed = []

    print(f"Running at most {parallel_limit} members concurrently on {len(nodes)} node(s).", flush=True)

    try:
        while pending or active:
            for job in active[:]:
                return_code = job["process"].poll()
                if return_code is None:
                    continue
                job["log_file"].close()
                active.remove(job)
                node_active[job["node"]] -= 1
                member = job["member"]
                run_directory = job["run_directory"]
                restart_file = run_directory / f"{mycase.casename}.elm.r.{restart_year}-01-01-00000.nc"
                if return_code == 0 and restart_file.is_file():
                    print(f"Member {member} completed successfully on {job['node']}.", flush=True)
                else:
                    failed.append(member)
                    print(f"Member {member} failed; inspect {run_directory / 'e3sm_log_resubmit.txt'}.", flush=True)

            while pending and len(active) < parallel_limit:
                available_node = next((node for node in nodes if node_active[node] < node_capacity[node]), None)
                if available_node is None:
                    break
                member = pending.pop(0)
                run_directory = ensemble_root / f"g{member:05d}"
                if not run_directory.is_dir():
                    failed.append(member)
                    print(f"Member {member} skipped because {run_directory} does not exist.", flush=True)
                    continue

                old_outputs = list(run_directory.glob(f"{mycase.casename}.*.nc"))
                for output_file in old_outputs:
                    output_file.unlink()
                print(f"Member {member}: removed {len(old_outputs)} incomplete output files.", flush=True)
                mycase.ensemble_copy(member)

                if mycase.noslurm:
                    command = [mycase.exeroot + "/e3sm.exe"]
                else:
                    command = ["srun", "--exact", "--nodes=1", f"--ntasks={mycase.np}", "--cpus-per-task=1",
                            f"--nodelist={available_node}", mycase.exeroot + "/e3sm.exe"]
                log_file = open(run_directory / "e3sm_log_resubmit.txt", "w")
                process = subprocess.Popen(command, cwd=run_directory, stdout=log_file, stderr=subprocess.STDOUT)
                active.append({"member": member, "node": available_node, "process": process, "log_file": log_file,
                            "run_directory": run_directory})
                node_active[available_node] += 1
                print(f"Member {member} started on {available_node} with PID {process.pid}.", flush=True)

            if pending or active:
                time.sleep(poll_seconds)
    except KeyboardInterrupt:
        print("Stopping active resubmission steps...", flush=True)
        for job in active:
            job["process"].terminate()
            job["log_file"].close()
        raise

    if failed:
        raise SystemExit(f"Failed or skipped members ({len(failed)}): {' '.join(str(member) for member in failed)}")

    print(f"All {len(members)} makeup simulations completed successfully.", flush=True)

    #mycase.create_pkl()
    workdir = os.getcwd()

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

    with ProcessPoolExecutor(max_workers=min(16, os.cpu_count())) as executor:
        futures = {executor.submit(_postprocess_worker, mycase.casename, n): n for n in members}
        for future in as_completed(futures):
            member, result = future.result()
            for var_out, values in result.items():
                if var_out not in mycase.output:
                    raise KeyError('Postprocessed output '+var_out+' does not exist in the saved case; refusing to '
                                   'initialize it with zeros during a partial ensemble rerun')
                mycase.output[var_out][:, member-1] = values

    mycase.create_pkl()

    print('Successfully finished the postproc phase.', flush=True)
