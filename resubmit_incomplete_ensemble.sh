#!/bin/bash
#SBATCH -p parallel
#SBATCH -q normal
#SBATCH --constraint=BL
#SBATCH --mem=0
#SBATCH --time=24:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=84
#SBATCH -c 1
#SBATCH -J resubmit_incomplete_ensemble
#SBATCH -o %x-%J.out
#SBATCH -e %x-%J.err

# Keep the original #SBATCH account, partition, time, node, and task directives above this line.
# Request exclusive nodes if your Pathfinder partition permits it, especially after node-memory failures:
#SBATCH --exclusive

case_name=20260909_US-SPR_ICB20TRCNPMYCICTCBC_T6.75eCO2_MYCI_full
expect_count=96

case_directory=/scratch/hpcl-cli185/ywo/ELM_SPRUCE/e3sm_cases/${case_name}

cd "$case_directory" || exit 1
export LD_LIBRARY_PATH=/software/baseline/nsp/spack-envs/base-25.05/opt/gcc-12.4.0/parallel-netcdf-1.12.3-uxv6pfdmjakpoqesfehfvup4a6likqmv/lib:/software/baseline/nsp/spack-envs/base-25.05/opt/gcc-12.4.0/netcdf-fortran-4.6.1-dpqjrikidtzwxfym4vsrrmobz77mlzwo/lib:/software/baseline/nsp/spack-envs/base-25.05/opt/gcc-12.4.0/netcdf-c-4.9.2-tr7a3kauxhjzi6donei4k6a4cvrbpllp/lib:/software/baseline/nsp/spack-envs/base-25.05/opt/gcc-12.4.0/openblas-0.3.28-j6vin5uxzhdkcfmzllwqfjfrrniv2vhk/lib:/software/baseline/nsp/spack-envs/base-25.05/opt/gcc-12.4.0/openmpi-5.0.5-ajpfcyc4knmqijf7z6bdiihugbld46zz/lib:/software/baseline/nsp/gcc/12.4.0/lib64:/software/baseline/nsp/spack-envs/base-25.05/opt/gcc-12.4.0/hdf5-1.14.5-62cn3btjtjtipyahzkw24m6m5k5obqxp/lib

./preview_namelists
ulimit -n 5024

cd /home/ywo/models/OLMT/
/home/ywo/.conda/envs/OLMT_pf/bin/python resubmit_incomplete_ensemble.py --case ${case_name} --expect_count ${expect_count}
