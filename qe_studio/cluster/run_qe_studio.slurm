#!/bin/bash
# QE Studio pipeline as a SLURM job. Submit from the qe_studio folder:
#   sbatch cluster/run_qe_studio.slurm                  new run (INPUT and FLAGS below)
#   sbatch cluster/run_qe_studio.slurm <run id>         continue a stopped run
# When the wall-time limit is near, the run stops cleanly and the job resubmits itself to continue
# (relaxation from its last structure, ph.x with recover, finite-difference Raman from the next mode).
# Afterwards copy runs/<run id>/ to the runs folder of QE Studio on your own computer and open it there.
#
#SBATCH --job-name=qe_studio
#SBATCH --nodes=1
#SBATCH --ntasks=64                 # MPI processes (QE Studio reads SLURM_NTASKS)
#SBATCH --cpus-per-task=1
#SBATCH --time=48:00:00
#SBATCH --output=%x-%j.log
##SBATCH --partition=...            # edit for your cluster
##SBATCH --account=...
##SBATCH --mem=...                  # Ph-Te3-Ph: about 25 GB in total (phonon steps, without Gamma tricks)

# ---------------------------------------------------------------- edit for your cluster
INPUT=cluster/ph_te3_ph.in
FLAGS="--relax relax --ir-raman"     # see: python batch.py run --help
module load quantum-espresso 2>/dev/null || true        # or: export QE_BIN=/path/to/qe/bin
# Python 3 with numpy, scipy, ase, spglib (e.g. conda create -n qestudio -c conda-forge python numpy scipy ase spglib)
source ~/miniforge3/etc/profile.d/conda.sh 2>/dev/null && conda activate qestudio
export QE_STUDIO_MPI="srun"          # or "mpirun -np {np}"
export QE_STUDIO_SCRATCH=${SCRATCH:-$HOME/scratch}/qe_studio   # a fast file system; keep it the same for resumes
MARGIN=600                           # seconds before the limit at which the run stops cleanly
# ----------------------------------------------------------------------------------------

cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1

# stop cleanly MARGIN seconds before the wall-time limit
END=$(squeue -h -j "$SLURM_JOB_ID" -o %e 2>/dev/null)
LEFT=$(( $(date -d "$END" +%s 2>/dev/null || echo $(( $(date +%s) + 172800 ))) - $(date +%s) - MARGIN ))

RUN_ID=$1
if [ -z "$RUN_ID" ]; then
  python batch.py run "$INPUT" $FLAGS --id-file .run_id_$SLURM_JOB_ID &
else
  python batch.py resume "$RUN_ID" &
fi
PID=$!
( sleep "$LEFT"; kill -TERM $PID 2>/dev/null ) &
TIMER=$!
wait $PID
RC=$?
kill $TIMER 2>/dev/null

[ -z "$RUN_ID" ] && RUN_ID=$(cat .run_id_$SLURM_JOB_ID 2>/dev/null) && rm -f .run_id_$SLURM_JOB_ID
if [ "$RC" -eq 3 ] && [ -n "$RUN_ID" ]; then      # stopped at the time limit: continue in a new job
  echo "Resubmitting to continue $RUN_ID"
  sbatch cluster/run_qe_studio.slurm "$RUN_ID"     # not "$0": SLURM runs a spooled copy of this script
fi
exit $RC
