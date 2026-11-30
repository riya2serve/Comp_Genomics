"""
#Build table of plastid protein-coding genes that are:
- intact
- pseudogenized
- absent 
In each of the Psittacanthus plastomes (using GenBank annotations).

Usage: 
    python gene_status.py
    input file1.gb, file2.gb,...., n.gb
    output .csv
"""
import sys
import csv

#-----------------------
# 1. Gene categories 
#-----------------------
CATEGORY = {
        #Main reaction-center proteins of photosystem I and II
        "Core": ["psaA", "psaB", "psbA", "psbB", "psbC", "psbD"],
        #Other retained photosynthesis genes
        "Other": [
            #small photosystem subunits
            "psaC", "psaJ", "psbE", "psbF", "psbH", "psbI", "psbJ", "psbK", "psbL", "psbM",
            "psbN", "psbT", "psbZ",
            #cytochrome
            "petA", "petB", "petD", "petG", "petL", "petN",
            #ATP synthase
            "atpA", "atpB", "atpF", "atpH", "atpI",
            #rubisco
            "rbcL",
            #photosystem I assembly
            "ycf3", "ycf4",
        ],

        #ribosomal proteins and RNA polymerase
        "Control": [
            "rps2", "rps3", "rps4", "rps7", "rps8", "rps11", "rps12", "rps14", "rps18", "rps19",
            "rpl2", "rpl14", "rpl20", "rpl22", "rpl23", "rpoA", "rpoB", "rpoC1", "rpoC2",
        ],

        #intact but excluded: mixed/unclear function; long and fast-evolving
        "Excluded": ["accD", "ccsA", "cemA", "clpP", "ycf1", "ycf2",
            #pseudo/absent in some reference mistletoes:
            #psaI (Loranthus), rpl16 (Loranthus, Scurrula, Taxillus),
            #atpE (Scurrula; has not been annotated)
            "psaI", "rpl16", "atpE"],
        #lost/pseuedogenized in Psittacanthus
        "NDH complex": [
            "ndhA", "ndhB", "ndhC", "ndhD", "ndhE", "ndhF", "ndhG", "ndhH", "ndhI", "ndhJ", "ndhK"],
}

#Groups being tested by RELAX
test_groups = ["Core", "Other", "Control"]
#Spelling mistakes found in GenBank files -> correct gene names
name_fix = {"psbl": "psbI", "ndhB#vi": "ndhB"}

#High number = better status. Use when a gene appears more than once.
rank = {"absent": 0, "pseudo": 1, "intact": 2}

def get_category(gene):
    for category, genes in CATEGORY.items():
        if gene in genes:
            return category
    return "Unassigned" #when a gene is not intact in all Psittacanthus species

#-----------------------
# 2. Read GenBank files
#-----------------------
def read_genbank(path):
    species = None
    statuses = {} #empty dictionary

    feature_type = None
    gene_name = None
    is_pseudo = False
    in_features = False

    def save_feature():
       """Record the feature we finished reading."""
       if feature_type not in ("gene", "CDS") or gene_name is None:
           return
       if gene_name.startswith("trn") or gene_name.startswith("rrn"):
           return #choosing to skip tRNA and rRNA genes

       if is_pseudo:
           status = "pseudo"
       elif feature_type == "CDS":
           status = "intact"
       else: 
           return

        #Keep best status if a gene appears more than once
       old = statuses.get(gene_name, "absent")
       if rank[status] > rank [old]:
            statuses[gene_name] = status

    for line in open(path):
       if line.startswith("  ORGANISM"):
            species = line.replace("ORGANISM", "").strip()
       if line.startswith("FEATURES"):
            in_features = True
            continue
       if line.startswith("ORIGIN"):
            break #indicates where a DNA sequence starts; do not need
       if not in_features:
            continue

        #New feature starts when column 6 (index 5) is not a space
       if len(line) > 5 and line[5] != " ":
            save_feature()
            feature_type = line[5:21].strip()
            gene_name = None
            is_pseudo = False

        #Qualifier lines
       else:
            qualifier = line.strip()
            if qualifier.startswith("/gene="): #from GenBank
                gene_name = qualifier.split("=")[1].strip('"')
                gene_name = name_fix.get(gene_name, gene_name)
            elif qualifier.startswith("/pseudo"):
                is_pseudo = True

    save_feature()
    return species, statuses

#-----------------------
# 3. Combine all files into single table + write out
#-----------------------
def main(): #function to do all of above
    output_file = sys.argv[1]
    input_files = sys.argv[2:]

    species_list = [] #empty list
    all_status = {} #empty dictionary; species > {gene:status}
    for path in input_files:
        species, status = read_genbank(path)
        species_list.append(species)
        all_status[species] = status

    #Find every gene seen in a species
    all_genes = set()
    for status in all_status.values():
        all_genes.update(status.keys())

    with open(output_file, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["category", "gene"] + species_list +
                ["intact_in_all", "use"])

        for gene in sorted(all_genes, key = lambda g: (get_category(g), g.lower())):
            category = get_category(gene)
            row = [all_status[sp].get(gene, "absent") for sp in species_list]
            intact_in_all = all (s == "intact" for s in row)
            
            #Only analyze a gene if it is intact in ALL Psittacanthus species +
            #if gene belongs to 1 of 3 defined test groups
            if intact_in_all and category in test_groups:
                use = "yes"
            else:
                use = "no"

            writer.writerow([category, gene] + row +
                    ["yes" if intact_in_all else "no", use])
    print(f"Wrote {len(all_genes)} genes x {len(species_list)} species to {output_file}")

if __name__ == "__main__":
    main()


