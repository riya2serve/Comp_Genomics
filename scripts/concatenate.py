"""
concatenate.py
Joins the per-gene codon alignments.

Makes:
    all_genes.fasta + all_genes.ex > used for IQ-TREE species tree
    <group>.fasta + <group>.nex > one per gene group 

The .nex files are partition files: record where each gene starts and ends within the alignments.

Usage:
    python3 concatenate.py gene_table.csv aligned_folder output_folder
"""

import sys
import os
import csv

def read_fasta(path):
    """ Return {species: sequence} from FASTA file."""
    seqs = {}
    name = None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = ""
        elif name:
            seqs[name] += line
    return seqs

def concatenate(genes, aligned_dir, out_prefix):
    """Join the alignment sequences for each gene and write FASTA + NEXUS partition files."""
    combined = {}
    partitions = []
    position = 1

    for gene in genes:
        aln = read_fasta(os.path.join(aligned_dir, f"{gene}_NT.fasta"))

        #Every gene will have the same length
        lengths = {len(s) for s in aln.values()}
        if len(lengths) != 1:
            sys.exit(f"ERROR: {gene} sequences have different lengths {lengths}")
        length = lengths.pop()

        if combined and set(aln) != set(combined):
            sys.exit(f"ERROR: {gene} does not have the same species as the others")

        for species, seq in aln.items():
            combined[species] = combined.get(species, "") + seq

        partitions.append((gene, position, position + length - 1))
        position += length

    #Write concatenated alignments
    with open(out_prefix + ".fasta", "w") as f:
        for species in sorted(combined):
            f.write(f">{species}\n{combined[species]}\n")

    #Write the partition files (NEXUS format to be read by IQ-TREE)
    with open(out_prefix + ".nex", "w") as f:
        f.write("#nexus\nbegin sets; \n")
        for gene, start, end in partitions:
            f.write(f"   charset {gene} = {start}-{end};\n")
        f.write("end;\n")

    total = position - 1
    print(f"os.path.basename(out_prefix)}: {len(genes)} genes, "
          f"{len(combined)} species, {total} bp ({total // 3} codons)")


def main():
    table_file, aligned_dir, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(out_dir, exist_ok=True)

    #Genes to use, grouped by category...
    groups = {}
    with open(table_file) as f:
        for row in csv.DictReader(f):
            if row["use"].strip() == "yes":
                groups.setdefault(row["category"], []).append(row["gene"])

    all_genes = [g for genes in groups.values() for g in genes]
    concatenate(all_genes, aligned_dir, os.path.join(out_dir, "all_genes"))

    for group, genes in groups.items():
        name = group.replace(" ", "_")
        concatenate(genes, aligned_dir, os.path.join(out_dir, name))


if __name__ == "__main__":
    main()




