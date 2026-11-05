#!/bin/bash

printf "\nGenerate html documentation...\n"
# do not use the makefile that wipes the venv environment
mkdir -p build/mpi
suffix=""
if [ "${ASTER_BUILD}" = "debug" ]; then
    suffix="_debug"
fi
./waf${suffix} doc 2>&1 | tee build/mpi/doc_html.log

iret=0

if grep -q 'ERROR:' build/mpi/doc_html.log; then
    printf "\n❌ ERROR: Sphinx build failed:\n"
    grep 'ERROR:' build/mpi/doc_html.log
    iret=1
fi

getstatus="git status -uno --porcelain"
if [ $(${getstatus} | wc -l) != 0 ]; then
    printf "\n❌ ERROR: Changes must be committed:\n"
    ${getstatus}
    iret=1
fi

exit ${iret}
