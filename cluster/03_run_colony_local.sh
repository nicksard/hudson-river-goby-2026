#!/bin/bash
#SBATCH --job-name=colony_local
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
# Runs one COLONY .dat per array task on local scratch (/workdir), and copies
# results to colony_final_outputs/<run_id>/ only if COLONY wrote a .Ne file.
# Incomplete runs go to colony_failed/ and the task exits non-zero (SLURM: FAILED).
#
# Setup in PROJ_DIR, the folder you submit from:
#   colony_dat_files/      <- the .dat files from results/06_colony/
#   sbatch_job_list.txt    <- results/06_colony/job_list.txt, renamed
# Submit:    sbatch --array=1-$(wc -l < sbatch_job_list.txt) 03_run_colony_local.sh
# Afterward: download colony_final_outputs/* into results/06_colony/outputs/

PROJ_DIR="$SLURM_SUBMIT_DIR"
DAT=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$PROJ_DIR/sbatch_job_list.txt" | tr -d '\r')
[ -z "$DAT" ] && { echo "No line $SLURM_ARRAY_TASK_ID in sbatch_job_list.txt"; exit 1; }
RUN_ID="${DAT%.dat}"
SCRATCH="/workdir/$USER/colony/$RUN_ID"
echo "Task $SLURM_ARRAY_TASK_ID | $(hostname) | $RUN_ID | scratch $SCRATCH | $(date)"

rm -rf "$SCRATCH"; mkdir -p "$SCRATCH"
cp "$PROJ_DIR/colony_dat_files/$DAT" "$SCRATCH/colony2.dat" || exit 1
cd "$SCRATCH" || exit 1

/usr/bin/time -v colony
echo "COLONY exit code: $?  at $(date)"

cd "$PROJ_DIR" || exit 1
if ls "$SCRATCH"/*.Ne >/dev/null 2>&1; then
  mkdir -p colony_final_outputs
  rm -rf "colony_final_outputs/$RUN_ID"
  cp -r "$SCRATCH" "colony_final_outputs/$RUN_ID" && rm -rf "$SCRATCH"
  echo "Finished $RUN_ID"
else
  mkdir -p colony_failed
  cp -r "$SCRATCH" "colony_failed/${RUN_ID}_$(date +%Y%m%d_%H%M)"
  rm -rf "$SCRATCH"
  echo "FAILED: no .Ne for $RUN_ID"
  exit 1
fi
