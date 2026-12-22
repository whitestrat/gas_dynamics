#!/bin/bash
set -e
cd "$(dirname "$0")/../.."
mkdir -p logs

GAS_RUN=$(date +%Y%m%d-%H%M%S)
export GAS_RUN

calculation=$(sbatch --parsable <<'JOB'
#!/bin/bash
#SBATCH --job-name=gas-calc
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:40:00
#SBATCH --output=logs/slurm-%j.out
set -e
cmake --preset release -DBUILD_TESTING=ON -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build --preset release --parallel "$SLURM_CPUS_PER_TASK"
python3 -u python/test/run_tests.py --calculate-only --run-name "$GAS_RUN"
JOB
)
calculation=${calculation%%;*}
echo "Расчёт: $calculation"

sbatch --dependency=afterok:"$calculation" --kill-on-invalid-dep=yes <<'JOB'
#!/bin/bash
#SBATCH --job-name=gas-plot
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --output=logs/slurm-%j.out
set -e
python3 -u python/cluster/postprocess.py "results/runs/$GAS_RUN"
JOB
