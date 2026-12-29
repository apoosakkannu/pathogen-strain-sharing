#!/bin/bash
#SBATCH --job-name=rpk
#SBATCH --account=project_2023029
#SBATCH --partition=small
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/rpk_%A_%a.log
P=/scratch/project_2023029/pathogen-sharing
PER=${PER:-6}
export CHK
s=$(( (SLURM_ARRAY_TASK_ID-1)*PER+1 )); e=$(( SLURM_ARRAY_TASK_ID*PER ))
sed -n "${s},${e}p" $P/refine_all_runs.txt | while read r; do
  [ -n "$r" ] || continue
  if cut -f1 $P/refine_all/summary.tsv 2>/dev/null | grep -qx "$r"; then echo "SKIP $r"; continue; fi
  idx=$(grep -nx "$r" $P/refine_all_runs.txt | head -n 1 | cut -d: -f1)
  echo "$(date +%T) START $r"
  if SLURM_ARRAY_TASK_ID=$idx bash $P/refine_all.sbatch < /dev/null; then echo "RUNOK $r"; else echo "RUNFAIL $r"; fi
done
echo PACKED_DONE
