#!/bin/bash
# Overlay figures for every finished run (a few seconds each). Run from the repo folder, e.g. in an srun shell:
#   srun -p batch -c 2 --mem=4G --time=00:20:00 --pty bash plot_all.sh
source /cluster/home/mpetro03/miniconda3/etc/profile.d/conda.sh
conda activate /cluster/home/mpetro03/sokolovlab/conda_envs/hrafm
export AFM_LIBS=$PWD/code OMP_NUM_THREADS=1
mkdir -p figures
for RUN in runs/*/ runs_fixed/*/; do
  RUN=${RUN%/}; [ -f "$RUN/structures.json" ] && [ -f "$RUN/work/grow.out" ] || continue
  for K in 1 2 3; do python code_fixed/plot_overlay.py "$RUN" --rank $K --out figures/$(basename $(dirname $RUN))_$(basename $RUN)_rank$K.png || true; done
done
for RUN in runs_core/*/; do
  RUN=${RUN%/}; [ -f "$RUN/work/core.out" ] || continue
  MOL=$(basename "$RUN"); MOL=${MOL%_*}; MZ=$(ls -t runs/${MOL}*/merged.npz runs/TOAT_*/merged.npz 2>/dev/null | head -1)
  [ -f "$RUN/merged.npz" ] && MZ=$RUN/merged.npz
  python code_fixed/plot_overlay.py "$RUN" --merged "$MZ" --out figures/core_$(basename $RUN).png || true
done
ls figures
