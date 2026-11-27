#!/bin/bash

# script for convenient use of bm4d-pc from terminal

SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
echo "Script dir: $SCRIPT_DIR"

# Check if at least one argument was provided
if [ $# -lt 1 ]; then
    echo "Usage: $0 /path/to/nifti_magnitude.nii.gz /path/to/nifti_phase.nii.gz /path/to/outputdir/output.nii.gz"
    exit 1
fi

if [ $# -lt 2 ]; then
    DIR_PATH=$(dirname "$1")
    cmd="addpath(genpath('$SCRIPT_DIR/aux_functions')); denoise_BM4D_PC('$1');"
    echo "running command: matlab -batch \"$cmd\" -logfile \"$DIR_PATH/bm4dpc.log\""
elif [ $# -lt 3 ]; then
    DIR_PATH=$(dirname "$1")
    cmd="addpath(genpath('$SCRIPT_DIR/aux_functions')); denoise_BM4D_PC('$1','$2');"
    echo "running command: matlab -batch \"$cmd\" -logfile \"$DIR_PATH/bm4dpc.log\""
else
    DIR_PATH=$(dirname "$3")
    cmd="addpath(genpath('$SCRIPT_DIR/aux_functions')); denoise_BM4D_PC('$1','$2',[],'$3');"
    echo "running command: matlab -batch \"$cmd\" -logfile \"$DIR_PATH/bm4dpc.log\""
fi

matlab -batch "$cmd" -logfile "$DIR_PATH/bm4dpc.log"


