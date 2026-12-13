#!/bin/bash
# QE Studio on the Lesum cluster (BCCMS, Uni Bremen). Submit from the qe_studio folder:
#   sbatch cluster/lesum.slurm                  new run (INPUT and FLAGS below)
#   sbatch cluster/lesum.slurm <run id>         continue a stopped run
# Settings follow the Lesum wiki: partition normal (up to 10 days, single cores), --mem-per-cpu, srun for
# OpenMPI, scratch in /scratch/$USER, the wall time must always be set (default 0).
# Quick test (H2O, a few minutes, express partition):
#   sbatch --partition=express --time=00:50:00 --ntasks-per-node=8 --export=ALL,INPUT=cluster/h2o_test.in cluster/lesum.slurm
#
#SBATCH --job-name=qe_studio
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64        # one full node, 64 MPI processes
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2000M         # 64 x 2 GB = 128 GB; Ph-Te3-Ph needs about 25 GB
#SBATCH --time=5-00:00:00           # days-hours:minutes:seconds; normal allows up to 10 days
#SBATCH --output=%x-%j.log
##SBATCH --mail-type=END,FAIL        # remove one '#' to get an email when the job ends

# ---------------------------------------------------------------- what to run
# (or give them when submitting: sbatch --export=ALL,INPUT=cluster/h2o_test.in cluster/lesum.slurm)
INPUT=${INPUT:-cluster/ph_te3_ph.in}
FLAGS=${FLAGS:-"--relax relax --ir-raman"}   # IR only (much faster): add --no-fd-raman ; see python batch.py run --help
# ----------------------------------------------------------------------------

module purge
module load quantum-espresso/7.2.0-intel-mkl-ompi      # QE 7.2 with OpenMPI -> started with srun
source ~/miniforge3/etc/profile.d/conda.sh && conda activate qestudio
export QE_STUDIO_MPI="srun"
export QE_STUDIO_SCRATCH=/scratch/$USER/qe_studio
export OMP_NUM_THREADS=1
ulimit -s unlimited                  # Lesum's default stack limit (8 MB) is too small for QE
MARGIN=600                           # stop cleanly this many seconds before the time limit

cd "$SLURM_SUBMIT_DIR"
mkdir -p "$QE_STUDIO_SCRATCH"
echo "Node $(hostname), $SLURM_NTASKS processes, pw.x = $(which pw.x)"

END=$(squeue -h -j "$SLURM_JOB_ID" -o %e 2>/dev/null)
LEFT=$(( $(date -d "$END" +%s 2>/dev/null || echo $(( $(date +%s) + 864000 ))) - $(date +%s) - MARGIN ))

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
  sbatch cluster/lesum.slurm "$RUN_ID"
fi
echo "Run $RUN_ID finished with exit code $RC (0 = done). Status: python batch.py status $RUN_ID"
exit $RC
