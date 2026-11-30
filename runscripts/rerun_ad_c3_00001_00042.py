#!/usr/bin/env python3
"""Rebuild and rerun only the damaged 20261127 AD spin-up C3 members."""

import os
import pickle
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
CASE = '20261127_US-SPR_ICB1850CNPMYCICTCBC_ad_spinup__spinup_myci_c3'
MEMBERS = range(1, 43)
EXPECTED_NC = 423


def member_dir(n):
    return ROOT / 'e3sm_run' / 'UQ' / 'ensembles' / CASE / f'g{n:05d}'


def final_restart(n):
    return member_dir(n) / f'{CASE}.elm.r.0208-01-01-00000.nc'


def netcdf_count(n):
    return sum(1 for _ in member_dir(n).glob('*.nc'))


def complete(n):
    return netcdf_count(n) == EXPECTED_NC and final_restart(n).is_file()


def main():
    if len(sys.argv) == 2 and sys.argv[1] == '--check':
        for n in MEMBERS:
            print(f'g{n:05d}: {netcdf_count(n)} / {EXPECTED_NC}, '
                  f'final restart: {final_restart(n).is_file()}')
        return 0
    if len(sys.argv) != 1:
        raise SystemExit('usage: rerun_ad_c3_00001_00042.py [--check]')
    if 'SLURM_JOB_ID' not in os.environ:
        raise SystemExit('Run this script through rerun_ad_c3_00001_00042.sbatch')

    sys.path.insert(0, str(ROOT))
    import model_ELM  # noqa: F401: needed to unpickle the case

    with (ROOT / 'pklfiles' / f'{CASE}.pkl').open('rb') as handle:
        case = pickle.load(handle)
    if case.casename != CASE or Path(case.rundir_UQ).resolve() != member_dir(1).parent.resolve():
        raise SystemExit('Case pickle does not point to the expected ensemble')
    exe = Path(case.exeroot) / 'e3sm.exe'
    if not exe.is_file():
        raise SystemExit(f'Missing model executable: {exe}')

    members = [n for n in MEMBERS if not complete(n)]
    print(f'Rerunning {len(members)} members: {[f"g{n:05d}" for n in members]}', flush=True)
    processes = []
    for n in members:
        case.ensemble_copy(n)
        rundir = member_dir(n)
        log = (rundir / 'e3sm_log.txt').open('w')
        command = ['srun', '-N', '1', '-n', str(case.np), '-c', '1',
                   '--exact', '--mem=1332M', '--cpu-bind=none', str(exe)]
        try:
            process = subprocess.Popen(command, cwd=rundir, stdout=log,
                                       stderr=subprocess.STDOUT)
        except BaseException:
            log.close()
            raise
        log.close()
        processes.append((n, process))
        print(f'Started g{n:05d} (step launcher PID {process.pid})', flush=True)

    failures = []
    for n, process in processes:
        status = process.wait()
        count = netcdf_count(n)
        good = status == 0 and complete(n)
        print(f'g{n:05d}: exit={status}, NetCDF={count}, '
              f'final restart={final_restart(n).is_file()}', flush=True)
        if not good:
            failures.append(n)
    if failures:
        raise SystemExit(f'Incomplete members: {[f"g{n:05d}" for n in failures]}')
    print('All selected members have 423 NetCDF files and a final restart.', flush=True)


if __name__ == '__main__':
    main()
