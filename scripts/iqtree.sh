#!/bin/bash
#SBATCH --job-name=iqtree
#SBATCH --account=bot4935
#SBATCH --qos=bot4935
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/iqtree_%j.log

# Step 4. Run maximum-likelihood test to create best fit species tree for concatenated alignments.
# Run from Comp_Genomics folder: sbatch scripts/run_iqtree.sh

module load gcc/14.2.0 openmpi/5.0.7 iq-tree/2.4.0

mkdir -p results/tree

# -s concatenated alignment
# -p partitioned file (each will get its own model)
# -m MFP ModelFinder will pick the best substitution model for each gene
# -B 1000 bootstrapping 1000 ultrafast replicates 
# -o outgroup used to root the tree
# -T number of CPU threatds (matches --cpus-per-task above)

iqtree2 -s results/concat/all_genes.fasta \
	-p results/concat/all_genes.nex \
	-m MFP -B 1000 \
	-o Vitis_vinifera \
	-T 4 \
	--prefix results/tree/all_genes

echo "Done"
