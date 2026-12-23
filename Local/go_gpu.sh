#!/bin/bash
# Local machines (Milton, Tersicore): no queue, NYCPU*NZCPU = number of GPUs (one rank per GPU)
# run from set_run: ./go.sh  (or nohup ./go.sh > test.out 2> test.err &)

# to avoid perl warning
export LC_CTYPE=en_US.UTF-8
export LC_ALL=en_US.UTF-8

# same NVHPC used to compile (version written by compile.sh)
NVHPC_VERSION=NVHPCVER
NVARCH=Linux_x86_64; export NVARCH
NVCOMPILERS=/opt/nvidia/hpc_sdk; export NVCOMPILERS
export PATH=$NVCOMPILERS/$NVARCH/$NVHPC_VERSION/compilers/bin:$PATH
export PATH=$NVCOMPILERS/$NVARCH/$NVHPC_VERSION/comm_libs/mpi/bin:$PATH

# the code uses paths relative to set_run (./sc_compiled, ./results, ./initial_fields)
cd "$(dirname "$0")"
if [ -d ./set_run/sc_compiled ]; then cd ./set_run; fi

NGPU=$(nvidia-smi -L | grep -c "^GPU")
echo "Local run, NUMTASKS tasks, $NGPU GPUs, NVHPC $NVHPC_VERSION, host $(hostname)"
nvidia-smi -L
# more ranks than GPUs: it works (main.f90 shares the GPUs), but it is slower
if [ NUMTASKS -gt "$NGPU" ]; then echo "WARNING: more tasks than GPUs, set NYCPU*NZCPU=$NGPU in compile.sh"; fi

mpirun -np NUMTASKS ./binder_local.sh ./sc_compiled/flow36
