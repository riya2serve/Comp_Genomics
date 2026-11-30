"""
extract_genes.py
Pulls the coding sequence (CDS) of each selected gene out of every GenBank file.
Writes one FASTA file per gene (one sequence per species).

Orthology: genes are matched by name across all species. 
Plastid genes are single-copy and inherited as one non-recombining unit (same-name = ortholog).

Usage: 
    python3 extract_genes.py gene_table_all.csv output_folder file1.gb file2.gb ...

gene_table_all.csv = the gene table rendered by gene_status.py; only genes with use = "yes" extracted.
"""
import sys
import os
import csv
import re

#Same name fixes
name_fix = {"psbl": "psbI", "ndhB#vi": "ndhB",
        "ycf6": "petN", "ycf9": "psbZ",
        "ycf5": "ccsA", "ycf10": "cemA", "clpP1": "clpP"}

#Plastid genetic code: only stop codons
stop_codons = {"TAA", "TAG", "TGA"}

#-----------------
# 1. Small DNA helpers
#-----------------
def reverse_complement(seq):
    pairs = {"A": "T", "T": "A", "G": "C", "C": "G"}
    return "".join(pairs.get(base,"N") for base in reversed(seq))

def cut(location, genome):
    """
    Turn GenBank coordinates into DNA sequence.
    Handles: 120..450
        complement(120..450)
        join(120..450,600..900)
        complement(join(...)) and join(complement(...),...)
    GenBank position starts at 1; Python position starts at 0.
    """
    location = location.replace("<", "").replace(">", "") #partial markers

    if location.startswith("complement(") and location.endswith(")"):
        inner - location[len("complement("):-1]
        return reverse_complement(cut_location(inner, genome))

    if location.startswith("join(") and location.endswith(")"):
        inner = location[len("join("):-1]
        pieces = split_top_level(inner)
        return "".join(cut_location(p, genome) for p in pieces)

    start, end = location.split("..")
    return genome[int(start) - 1:int(end)]

def split_top_level(text):
    """
    Split 'a..b,complement(c..d),e..f' on commas that are not inside().
    """
    pieces, depth, current [], 0, ""
    for char in text:
        if char == "(":
            depth += 1
        elif char == ")":
            depth -=1
        if char == "," and depth == 0:
            pieces.append(current)
            current = ""
        else:
            current += char
    pieces.append(current)
    return pieces

#------------------
# 2. Read each GenBank file > species name, genome, list of CDS
#------------------
def read_genbank(path):
    species = None
    cds_list = [] #empty list w/ gene name, location, is_pseudo, codon_start
    genome_parts = [] #empty list

    feature_type = None
    location = ""
    gene_name = None
    is_pseudo = False
    codon_start = 1
    seen_qualifier = False
    section = "header"

    def save_feature():
        if feature_type == "CDS" and gene name is not None:
            cds_list.append((gene_name, location, is_pseudo, codon_start))

    for line in open(path):
        if line.startswith("  ORGANISM"):
            species = line.replace("ORGANISM", "").strip()
        if line.startswith("FEATURES"):
            section = "features"
            continue
        if line.startswith("ORIGIN"):
            save_feature()
            section = "sequence"
            continue
        if line.startswith("//"):
            break

        if section == "features":
            #New feature: column 6 (index 5) is not a space
            if len(line)> 5 and line[5] != "":
                save_feature()
                feature_type = line[5:21].strip()
                location = line[21:].strip()
                gene_name = None
                is_pseudo = False
                codon_start = 1
                seen_qualifier = False
            else:
                text = line.strip()
                if text.startswith("/"):
                    seen_qualifier = True
                    if text.startswith("/gene="):
                        gene_name = text.spli("=")[1].strip('"')
                        gene_name = name_fix.get(gene_name, gene_name)
                    elif text.startswith("/pseudo"):
                        is_pseudo = True
                    elif text.startswith("/codon_start="):
                        codon_start = int(text.split("=")[1])
                    elif not seen_qualifier:
                        #long locations wrap onto next line
                        location += text

        elif section == "sequence":
            #lines look like...
            genome_parts.append("".join(line.split()[1:]))

    genome = "".join(genome_parts).upper() #upper cases the letters
    return species, genome, cds_list

#------------------
# 3. Quality check on extracted sequences
#------------------
def check_cds(seq):
    """
    Return a list of warning.
    """
    warnings = []
    if len(seq) % 3 != 0:
        warnings.append(f"length {len(seq)}not a multiplier of 3")
    codons = [seq[i:i + 3] for i in range(0, len(seq)-3, 3)]
    internal_stops = sum(1 for c in codons if c in stop_codons)
    if internal_stops > 0:
        warnings.append(f"{internal_stop} internal stop codon(s)")
    return warnings

#-----------------
# 4. Main: read gene list, extract CDS, write to FASTA files
#-----------------
def main():
    table_file = sys.argv[1]
    out_dir = sys.argv[2]
    input_files = sys.argv[3:]
    os.makedirs(out_dir, exist_ok = True)

    #Extract genes 
    genes = []
    with open(table_file) as f:
        for row in csv.DictReader(f):
            if row["use"].strip() == "yes":
                genes.append(row["gene"])
    print(f"{len(genes)} genes to extract from {len(input_files)} files")

    #sequences[gene] = list of (species, CDS)
    sequences = {gene: [] for gene in genes}

    for path in input_files:
        species, genome, cds_list = read_genbank(path)
        label = species.replace(" ", "_") #FASTA names cannot have spaces

        for gene in genes:
            #non-pseudo CDS with this name
            match = None
            for name, location, is_pseudo, codon_start in cds_list:
                if name == gene and not is_pseudo:
                    match = (location, codon_start)
                    break
            if match is None:
                print(f"  MISSING: {gene} in {species}")
                continue

            location, codon_start = match
            seq = cut(location, genome)
            seq = seq[codon_start -1:]

            for warning in check_cds(seq):
                print(f"  WARNING: {gene} in {species}: {warning}")


            sequences[gene].append((label, seq))

    #Write FASTAs
    for gene, entries in sequences.items():
        with open(os.path.join(out_dir, f"{gene}.fasta"), "w") as f:
            for label, seq in entries:
                f.write(f">{label}\n")
                for i in range(0, len(seq), 60): #should be 60bp per line
                    f. write(seq[i:i+60] + "\n")

    counts = [len(entries) for entries in sequences.values()]
    print(f"Wrote {len(sequences)} FASTA files to {out_dir}/"
            f"({min(counts)}-{max(counts)} sequences each)")


if __name__ = "__main__":
    main()


