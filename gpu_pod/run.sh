#!/bin/sh
# One command on a rented GPU machine (CUDA toolkit with nvcc, gcc, python3 with numpy and scipy):   sh gpu_pod/run.sh
# 1. builds the CPU library, the CPU compile of the CUDA source and the CUDA library;
# 2. runs the sync check (CPU, CUDA source on CPU, CUDA on the card) against the versioned reference: the timing is NOT run if it fails;
# 3. times 60000 chunks (about 96 star-nights) on the GPU and 6000 on the CPU (all cores and one core).
# Everything is printed and copied to gpu_pod/result.txt. Needs about 12 GiB of GPU memory for one batch of 60000 chunks; with less
# memory the driver splits the work into several batches by itself. Expected run time: a few minutes (unmeasured until the first run).
set -e
cd "$(dirname "$0")/.."
PY=${PY:-python3}
$PY -c "import numpy, scipy" || pip install --quiet numpy scipy
{
  nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
  nvcc --version | tail -1
  make -s clean; make -s all cuda PY=$PY
  echo "== sync check =="
  $PY tests/check_sync.py --backends cpu,emu,cuda
  echo "== timing =="
  $PY bench/gpu_bench.py --backends cuda --chunks 60000
  $PY bench/gpu_bench.py --backends cpu,cuda --chunks 6000 --threads 0
  $PY bench/gpu_bench.py --backends cpu --chunks 1248 --threads 1
} 2>&1 | tee gpu_pod/result.txt
