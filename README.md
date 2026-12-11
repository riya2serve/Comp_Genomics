# Relaxed Selection on Core Photosystem Genes in the Hemiparasitic Mistletoe, *Psittacanthus*

Course: Comparative Genomics
Student: Riya Rampalli
Semester: Fall 2026

# I. Introduction
The evolution of plant parasitism has often been accompanied by changes in plastid genomes (plastomes). These changes include gene loss, pseudogenization, and shifts in selection pressure (Wicke et al., 2016; Edlund et al., 2025). The extent of these changes tends to correlate with the degree of a dependence on a host. Holoparasites obtain all of their carbon from hosts and have lost the ability to photosynthesize; hemiparasites remain photosynthetic while still relying on water and mineral nutrients from their hosts (Nickrent, 2020). Relaxed selection on plastid genes has been reported in hemiparasitic Santalales (Petersen et al., 2015; Edlund et al., 2025).

*Psittacanthus* is the largest geneus of New World mistletoes (Loranthaceae, Santalales), with ~110 species ranging from Baja, California to northern Argentina (Carmona-Gallego et al., 2026). Morales-Saldana et al. (2025) sequenced the plastomes of five *Psittacanthus* species and found that 10 of their 11 *ndh* genes have been lost. The remaining one appears to be pseudogenized; other photosynthesis genes are intact. An intact gene, however, can still be under weaker purifying selection than in a fully autotrophic (non-parasitic) plant. Whether these retained photosynthesis genes in *Psittacanthus* have experienced a shift in selective pressure remains unknown. 

Answering this question requires a comparative approach. One approach for detecting shifts in selective pressure involves comparing the rates of nonsynonymous (protein-changing) and synonymous (silent) substitutions. This project tests whether selection intensity (k) on retained plastid genes has shifed in *Psittacanthus* relative to its autotrophic relatives. Furthermore, it  tests whether any detected shift is dependent on gene function.

- **H0 (null):** There is no *Psittacanthus*-specific shift in selection intensity
- **H1 (alternative):** There is a *Psittacanthus*-selection shift and it depends on the functional role of genes

I predicted that there will be relaxed purifying selection on non-core photosynthesis genes, while coro photosystem genes will remain strongly conserved. 

# II. Methods
All scripts are in `scripts/` and are run from the project root. Python scripts use only the Python 3 standard library. Batch jobs were run on UF HiPerGator with SLURM.

*Run order* of SLURM jobs (logs written to (`logs/`); must exist before submitting job):
```bash
mkdir -p logs
python3 scripts/gene_status.py results/gene_status_all.csv data/*.gb
python3 scripts/extract_genes.py results/gene_status_all.csv results/cds data/*.gb
sbatch  scripts/run_macse.sh
python3 scripts/concatenate.py results/gene_status_all.csv results/aligned results/concat
sbatch  scripts/iqtree.sh
python3 scripts/label_tree.py results/tree/all_genes.treefile results/tree/labelled.nwk
sbatch  scripts/run_relax.sh
sbatch  scripts/relax_on_core.sh
python3 scripts/summarize_relax.py results/relax/relax_summary.csv \
        results/relax/Core.json results/relax/Other.json results/relax/Control.json
python3 scripts/summarize_relax.py results/relax_core/core_genes_summary.csv \
        results/relax_core/psaA.json results/relax_core/psaB.json results/relax_core/psbA.json \
        results/relax_core/psbB.json results/relax_core/psbC.json results/relax_core/psbD.json 
```

## 1. Dataset
Fifteen complete plastome GenBank records were downloaded from NCBI GenBank and are stored in (`data/`).

- 5 *Psittacanthus* species: *P. auriculatus*, *P. palmeri*, *P. rhynchanthus*, *P. schiedeanus*, *P. sonorae* (**test** set)
- 3 autotrophic (non-parasitic) species: *Erythropalum scandens*, *Scorodocarpus borneensis*, *Vitis vinifera* (**reference** set)
- 7 other parasitic species (included to build an accurate phylogeny): *Nuytsia floribunda*, *Macrosolen cochinchinensis*, *Loranthus europaeus*, *Moquiniella rubra*, *Scurrula parasitica*, *Taxillus chinensis*, *Schoepfia jasminodora*

Comparison taxa and their acession IDs were found in Supplementary Table S2 of Morales-Saldana et al. (2025). The table has been adapted and modified here:

| **Species** | **Role** | **Accession** | **File** |
|-------|-------|-------|-------|
| *Psittacanthus auriculatus* | Test | PP236145.1 | `Psitt_auriculatus_seq.gb` |
| *Psittacanthus palmeri* | Test | PP236144.1 | `Psitt_palmeri_seq.gb` |
| *Psittacanthus rhynchanthus* | Test | PP579889.1 | `Psitt_rhynchanthus_seq.gb` |
| *Psittacanthus schiedeanus* | Test | OR701826.1 | `Psitt_schiedeanus_seq.gb` |
| *Psittacanthus sonorae* | Test | PP313080.1 | `Psitt_sonorae_seq.gb` |
| *Erythropalum scandens* | Reference | MG661263.1 | `Eryth.scandens.gb` |
| *Scorodocarpus borneensis* | Reference | OR684446.1 | `Scoro_borneensis.gb` |
| *Vitis vinifera* | Reference | NC_007957.1 | `Vitis_vinifera.gb` |
| *Nuytsia floribunda* | Other | MT987640.1 | `Nuyt_floribunda.gb` |
| *Macrosolen cochinchinensis* | Other | MH161424.1 | `Macro_cochinchinensis.gb` |
| *Loranthus europaeus* | Other | MT987629.1 | `Loran_europaeus.gb` |
| *Moquiniella rubra* | Other | MT987639.1 | `Moquin_rubra.gb` |
| *Scurrula parasitica* | Other | NC_040862.1 | `Scurr_parasitica.gb` |
| *Taxillus chinensis* | Other | KY996492.1 | `Taxil_chinensis.gb` |
| *Schoepfia jasminodora* | Other | KX775962.1 | `Schoe_jasminodora.gb` |

## 2. Gene Selection and Classification
Each protein-coding gene was classified as intact, pseudogenized or absent in every plastome from its GenBank annotation. Legacy and misspelled genes were standardized in both `scripts/gene_status.py` and `scripts/extract_genes.py` (e.g. `ycf6` -> *petN*, `ycf9` -> *psbZ*, `psbl` -> *psbI*). *Psittacanthus* gene status was checked against Fig 2b of Morales-Saldana et al. (2025). 

```bash
python3  scripts/gene_status.py results/gene_status_Psitt.csv data/Psitt_*.gb
python 3 scripts/gene_status.py results/gene_status_all.csv data/*.gb
```
Genes were assigned to one of three functional categories **before** any downstream analysis:

| Group | Genes | n |
|-------|-------|--:|
| Core photosystem| *psaA, psaB, psbA, psbB, psbC, psbD* | 6 |
| Other photosynthetic | *psaC, psaJ, psbE, psbF, psbH, psbI, psbJ, psbK, psbL, psbM, psbN, psbT, psbZ, petA, petB, petD, petG, petL, petN, atpA, atpB, atpF, atpH, atpI, rbcL, ycf3, ycf4* | 27 |
| Control (non-photosynthetic) | *rps2, rps3, rps4, rps7, rps8, rps11, rps12, rps14, rps18, rps19, rpl2, rpl14, rpl22, rpl23, rpoA, rpoB, rpoC1, rpoC2* | 19| 

Only genes that were intact in all 15 species (52) were analyzed further. I excluded *ndh* genes; *accD, ccsA, cemA, clpP, ycf1* and *ycf2*, because of mixed and/or unclear function and poor alignment; *psaI, rpl16*, and *atpE*, which were pseudogenized and/or unannotated in one or more comparison species.

## 3. Extraction of Coding Sequences
Coding sequences of each intact gene were cut away from every plastome using its GenBank coordinates. Sequences were written to one FASTA file per gene. Since each plastid gene is single-copy and inherited as a non-recombining unit, genes with the same name were treated as orthologs. 

```bash
python3 scripts/extract_genes.py results/gene_status_all.csv results/cds data/*.gb
```

## 4. Codon Alignment
Each gene was aligned codon-by-codon using MACSE v2.07 (Ranwez et al., 2018) and the plastid genetic code (translation table 11). Terminal stop codons were removed and frameshifts and/or internal stops were masked, for compatibility with HyPhy v2.5.32 (Kosakovsky-Pond et al., 2020). 

```bash
macse -prog alignSequences -seq results/cds/${gene}.fasta -gc_def 11 \
    -out_NT results/aligned/${gene}_raw_NT.fasta \
    -out_AA results/aligned/${gene}_raw_AA.fasta

macse -prog exportAlignment -align results/aligned/${gene}_raw_NT.fasta -gc_def 11 \
    -codonForFinalStop --- -codonForInternalStop NNN \
    -codonForInternalFS --- charForRemainingFS - \
    -out_NT results/aligned/${gene}_NT.fasta \
    -out_AA results/aligned/${gene}_AA.fasta
```

These commands were run for all 52 genes by `scripts/run_macse.sh`. Aligned genes were then concatenated into one alignment of all 52 genes (38,997 bp) and one alignment per gene category: core 9,516 bp, other photsynthetic 11,742 bp, control 17,739 bp. A NEXUS partition file recorded each gene's position. 

```bash
python3 scripts/cocatenate.py results/gene_status_all.csv results/aligned results/concat
```

## 5. Phylogenetic Analysis
A maximum-likelihood phylogeny was inferred from the concatenated alignment with IQ-TREE v2.4.0 (Minh et al., 2020). Substition models were chosen by ModelFinder (Kalyaanamoorthy et al., 2017) and included 1,000 ultrafast bootstrap replicates (Hoang et al., 2018). The species tree was rooted on *Vitis vinifera*. 

```bash
# -m MFP: ModelFinder picks the best model per partition
# -B 1000: number of ultrafast bootstrap replicates
# -o: outgroup used to root the tree
# -T: number of CPU threads
iqtree2 -s results/concat/all_genes.fasta \
        -p results/concat/all_genes.nex \
        -m MFP -B 1000 \ 
        -o Vitis_vinifera \ 
        -T 4 \ 
        --prefix results/tree/all_genes #prefix of output file
```

## 6. RELAX 
RELAX (Wertheim et al., 2015), implemented in HyPhy, asks whether the strength of natural selection has been *relaxed* or *intensified* for a set of branches (*test* set) relative to another set of branches (*reference* set), on a phylogenetic tree.

Branches of the species tree were labelled with label_tree.py. Every branch within the *Psittacanthus* clade, plus the stem branch leading to it, was labelled **Test**. The three autotrophic species, and the internal branch joining *Erythropalum* and *Scorodocarpus* were labelled **Reference**. All other branches were left unlabelled so they did not contribute to the test. 

```bash
python3 scripts/label_tree.py results/tree/all_genes.treefile results/tree/labelled.nwk
```
I ran RELAX on each gene group alignment. RELAX is based on ω (dN/dS), the ratio of non-synonymous (protein-changing) to synonymous (silent) substitutions:

- ω < 1 indicates purifying selection
- ω ~ 1 neutral evolution
- ω > 1 positive selection

RELAX fits a  distribution of ω across sites and estimates a selection-intensity parameter (k):
- k < 1 means ω values on *test* branches are pulled toward 1, relaxed selection
- k > 1 means ω values on *test* branches are pushed away from 1, intensified selection (either purifying or positive)

Significance of k was assessed using a likelihood-ratio test, which compared a null model (k = 1) to an alternative model (k = estimated). P-values were Bonferroni-corrected to control for family-wise error. 

```bash
hyphy relax --alignment results/concat/${group}.fasta \
            --tree results/tree/labelled.nwk \
            --test Test --refrence Reference \
            --models Minimal \
            --output results/relax/${group}.json #files are all .json

python3 scripts/summarize_relax.py results/relax/relax_summary.csv \
        results/relax/Core.json results/relax/Other.json results/relax/Control.json
```
Group tests were run using `scripts/run_relax.sh`. Per-gene tests (for the 6 core genes) were run using `scripts/relax_on_core.sh`, on each gene's alignment in `results/aligned`, and summarized with `scripts/summarize_relax.py`. See Run order for command. 

# III. Results and Discussion
The phylogeny recovered *Psittacanthus* as a clade with 100% bootstrap support, and with the same internal relationships as Morales-Saldana et al., (2025)(Figure 1). Only two nodes had weaker support: *Erythropalum* + *Scorodocarpus* (50%) and the placement of *Psittacanthus* among other Loranthaceae (77%). Neither affects the **test** set, which depends only on *Psittacanthus* forming a clade. The weakly supported *Erythropalum* + *Scorodocarpus* node determines whether a short internal branch (0.001 substitutions per site) is included in the **reference** set.  

![Species phylogeny](figures/species_tree.png)

**Figure 1.** Maximum-likelihood phylogeny of 15 species inferred from 52 concatenated plastid genes, rooted on *V. vinifera*. Numbers at nodes are ultrafast bootstrap support values (%). Blue branches and the grey box (including stem branch) are the RELAX *test* set; species colored in orange are the autotrophic (non-parasitic) *reference* set. Scale bar represents the substitutions per site. Made in IQ-TREE. 

RELAX detected significant relaxation of selection in only the core photosystem genes (k = 0.78; Bonferroni-corrected p-value = 0.001; Figure 2, Table 1). The other photosynthetic genes (k = 0.95) and control genes (k = 1.01) showed no significant shift.

![RELAX k by gene group](figures/relax_k_by_group.png)

**Figure 2.** RELAX selection parameter (k) for each gene category. The dashed line marks k = 1 (no difference between **test** and **reference** branches). P-values are Bonferroni-corrected. Made in BioRender.

**Table 1.** RELAX results per gene category. Values of ω are shown for the dominant ω class.
| Group | Genes | k | LR | P | P (Bonferroni) | ω Test | ω Reference | Result |
|-------|------:|--:|---:|--:|---------------:|-------:|------------:|--------|
| Core photosystem | 6 | 0.783 | 12.46 | 0.0004 | 0.001 | 0.084 (99.3%) | 0.042 (99.3%) | **Relaxed** |
| Other photosynthetic | 27 | 0.948 | 0.87 | 0.35 | 1 | 0.140 (99.8%) | 0.125 (99.8%) | No change |
| Control | 19 | 1.013 | 0.01 | 0.91 | 1 | 0.000 (70.1%) | 0.000 (70.1%) | No change |

In the core photosystem genes, ω nearly doubled, from 0.042 in autotrophs to 0.084 in *Psittacanthus*. With ω < 1, these genes still remain under strong purifying selection. This makes sense given that *Psittacanthus* can still photosynthesize. Since other photosynthetic and control genes show no shift, the relaxation appears to  be specific to the photosystem core genes. 

Exploratory per-gene tests indicated that the signal is shared across the core genes, rather than being driven by a single one (Table 2). Four of the six core genes had k < 1; *psbB* was individually significant, while *psaA* was bordering on significant. 

**Table 2.** Exploratory RELAX results for the six core photosystem genes. Values of ω are shown for the dominant ω class. P-values are Bonferroni-corrected. 
| Gene | Protein | ω Reference → ω *Psittacanthus* | k | P (Bonferroni) | Reading |
|------|---------|------:|-----:|-----:|---------|
| *psbB* | PSII antenna CP47 | 0.049 → 0.151 | 0.63 | 0.03 | Relaxed, significant |
| *psaA* | PSI reaction centre | 0.035 → 0.114 | 0.65 | 0.08 | Relaxed, borderline |
| *psbD* | PSII reaction centre D2 | 0.007 → 0.033 | 0.69 | 0.90 | Same direction, n.s. |
| *psbA* | PSII reaction centre D1 | 0.043 → 0.069 | 0.85 | 1 | Same direction, n.s. |
| *psbC* | PSII antenna CP43 | 0.037 → 0.035 | 1.02 | 1 | No shift |
| *psaB* | PSI reaction centre | 0.000 → 0.000 | 5.82* | 0.48 | No shift |

\* For *psaB*, the rate of genetic change is determined by only 0.3% (2 codons) of its sequence; the other 99.7% of sites have identical ω for their **test** and **reference** sets. This k is therefore not interpretable. 

Together, these results reject my null hypothesis (H0): selection intensity has shifted in *Psittacanthus*. The shift differs among gene categories, which supports H1, although I did not formally test whether k differs between categories. Interestingly, the shift is opposite to my prediction: relaxation is confined to the core photosystem genes rather than the other photosynthetic genes. This pattern is narrower than in other Santalales misltetoes. Using RELAX, Petersen et al., (2026) found relaxed selection on photosynthesis genes as a whole in *Viscum*, an obligate stem-parasitic mistletoe, and in the root parasite *Osyris*. In Orobanchaceae, Wicke et al., (2016) linked relaxed purifying selection across all plastid genes, rather than to the loss of photosynthesis. Since *Psittacanthus* is also an obligate parasite, broad relaxation might have been expected in my results. 

An explanation for why I might not have is that partial reliance on host-derived resources reduces the demand for a photosynthetic apparatus. This would parallel the loss of *ndh* in the *Psittacanthus* clade, although *ndh* loss has also occurred many times in autotrophic plants (Petersen et al., 2026). A statistical explanation is also possible: core genes have the lowest ω in the **reference** set (0.042), so a small absolute increase in ω would be considered a large relative change to RELAX. The other photoysynthetic genes also have k < 1 (0.95), so weaker relaxation in that group cannot be completely ruled out.

**Limitations.** My **reference** set contains only three autotrophic lineages, two of which are from Santalales. *Psittacanthus* branches are also short. Both factors limit statistical power. The core group contains only six genes, and single-gene tests generally have low power. A non-significant result therefore does not necessarily show that selection is unchanged. Gene presence and pseudogenization status relies on published annotations. 

**Future Directions.** Including all Loranthaceae in my **test** set would show whether relaxation is specific to *Psittacanthus* or shared across mistletoes. Branch-sites tests could also address whether some sites are under positive selection, an alternative this design does not test. 

# Project Directory

```
#tree file
Comp_Genomics/
│
├── README.md
├── data/                         # 15 plastome GenBank records (.gb)
│
├── scripts/
│   ├── gene_status.py            # intact / pseudo / absent table + gene groups
│   ├── extract_genes.py          # one CDS FASTA per gene
│   ├── run_macse.sh              # codon alignment (SLURM)
│   ├── concatenate.py            # all-gene and per-group alignments
│   ├── iqtree.sh                 # species tree (SLURM)
│   ├── label_tree.py             # Test / Reference branch labels
│   ├── run_relax.sh              # RELAX per gene group (SLURM)
│   ├── relax_on_core.sh          # RELAX per core gene (SLURM)
│   └── summarize_relax.py        # k, LR, P, Bonferroni table
│
├── results/
│   ├── gene_status_Psitt.csv
│   ├── gene_status_all.csv
│   ├── cds/                      # unaligned gene FASTAs
│   ├── aligned/                  # MACSE codon alignments
│   ├── concat/                   # concatenated alignments + partitions
│   ├── tree/                     # IQ-TREE output, labelled tree
│   ├── relax/                    # group-level RELAX JSON + summary
│   └── relax_core/               # per-gene RELAX JSON + summary
│
└── figures/
    ├── species_tree.png
    └── relax_k_by_group.png
``` 

# References
1. Carmona-Gallego I, Roldán-Palacio FJ, Murillo-Serna JS. 2026. Novelties in *Psittacanthus* (Loranthaceae) from Colombia: a new species and four new records for the Andean and Amazon Regions. *Plant Ecology and Evolution* 159:347–355.

2. Edlund M, Anderson BM, Su HJ, Robison T, Caraballo-Ortiz MA, Der JP, Nickrent DL, Petersen G. 2025. Plastome evolution in Santalales involves relaxed selection prior to loss of ndh genes and major boundary shifts of the inverted repeat. *Ann Bot.* 135(3):515-530.
   
3. Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS. 2018. UFBoot2: improving the ultrafast bootstrap approximation. *Molecular Biology and Evolution* 35:518–522.

4. Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. 2017. ModelFinder: fast model selection for accurate phylogenetic estimates. *Nature Methods* 14:587–589.

5. Kosakovsky Pond SL, Poon AFY, Velazquez R, et al. 2020. HyPhy 2.5: a customizable platform for evolutionary hypothesis testing using phylogenies. *Molecular Biology and Evolution* 37:295–299.

6. Minh BQ, Schmidt HA, Chernomor O, et al. 2020. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution* 37:1530–1534.

7. Morales-Saldaña S, Barraza-Ochoa AI, Villafán E, Vásquez-Aguilar AA, Ramírez-Barahona S, Ibarra-Laclette E, Ornelas JF. 2025. Comparative plastomes of five *Psittacanthus* species: genome organization, structural features, and patterns of pseudogenization and gene loss. *AoB PLANTS* 17:plaf032.

8. Nickrent DL. 2020. Parasitic angiosperms: how often and how many? *Taxon* 69:5–27.
   
9. Petersen G, Cuenca A, Seberg, O. 2015. Plastome evolution in hemiparasitic mistletoes. *Genome Biology and Evolution* 7(9):2520-2532.
    
10. Petersen G. 2026. Repeated loss of plastid NDH during evolution of land plants. *Ann Bot* 137(1):25-46.
    
12. Ranwez V, Douzery EJP, Cambon C, Chantret N, Delsuc F. 2018. MACSE v2: toolkit for the alignment of coding sequences accounting for frameshifts and stop codons. *Molecular Biology and Evolution* 35:2582–2584.
    
13. Wertheim JO, Murrell B, Smith MD, Kosakovsky Pond SL, Scheffler K. 2015. RELAX: detecting relaxed selection in a phylogenetic framework. *Molecular Biology and Evolution* 32:820–832.
    
14. Wicke S, Müller KF, dePamphilis CW, Quandt D, Bellot S, Schneeweiss GM. 2016. Mechanistic mode of evolutionary rate variation en route to a nonphotosynthetic lifestyle in plants. *PNAS* 113(32):9045-9050. 
