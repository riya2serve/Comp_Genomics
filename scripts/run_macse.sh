#!/bin/bash
#SBATCH --job-name = macse
#SBATCH --account=bot4935
#SBATCH --qos=bot4935
#SBATCH --cpus-per-task=4
#SBATCH --mem=4gb
#SBATCH --time=02:00:00
#SBATCH --output/logs/macse_%j.log

#Step 3. codon-aware alignment of each gene with MACSE v2.07.
#Cleanup so alignments can be read by HyPhy.
#Run from Comp_Genomics folder: sbatch scripts/run_macse.sh

module load macse/2.07
MACSE="macse"

IN = results/cds
OUT = results/aligned
mkdir -p $OUT

for f in $IN/*.fasta; do
	gene$(basename $f .fasta)
	echo "Aligning $gene"

	#1. Codon alignment guided by protein translation
	#     (-gc_def 11 = basterial/plastid genetic code)
	$MACSE -prog alignSequences -seq $f -gc_def 11 \
	    -out_NT $OUT/${gene}_raw_NT.fasta \
	    -out_AA $OUT/${gene}_raw_AA.fasta

	#2. Clean for HyPhy: remove final stop codons; mask internal stops and frameshifts
	$MACSE -prof exportAlignment -align $OUT/${gene}_raw_NT.fasta -gc_def 11 \
	    -codonForFinalStop --- \
	    -codonForInternalStop NNN \
	    -codonForInternalFS --- \
	    -charForRemainingFS - \
	    -out_NT $OUT/${gene}_NT.fasta \
	    -out_AA $OUT/${gene}_AA.fasta
done

echo "Done" #prints this 

