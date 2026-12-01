#!/bin/bash
#SBATCH --job-name=relax-genes
#SBATCH --account=bot4935
#SBATCH --qos=bot4935
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=24:00:00
#SBATCH --output=logs/relax_core_%j.log

#Exploratory: RELAX on core genes only (separately)

module load hyphy

mkdir -p results/relax_core

for gene in psaA psaB psbA psbB psbC psbD; do
	echo "RELAX: $gene"
	hyphy relax \
		--alignment results/aligned/${gene}_NT.fasta \
		--tree results/tree/labelled.nwk \
		--test Test \
		--reference Reference \
		--models Minimal \
		--output results/relax_core/${gene}.json
done

echo "Done"
