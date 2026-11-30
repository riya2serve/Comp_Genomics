#!/bin/bash
#SBATCH --job-name=relax
#SBATCH --account=bot4935
#SBATCH --qos=bot4935
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=24:00:00
#SBATCH --output=logs/relax_%j.log

#Step 5. HyPhy RELAX test for relaxed vs intensified selection on Psitt branches vs autotrophs

module load hyphy

mkdir -p results/relax

for group in Core Other Control; do
	echo "RELAX: $group"
	hyphy relax \
		--alignment results/concat/${group}.fasta \
		--tree results/tree/labelled.nwk \
		--test Test \
		--reference Reference \
		--models Minimal \
		--output results/relax/${group}.json

done

echo "Done"
