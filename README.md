                 ____        _                 _____  __  __  ____   _____
                |  _ \      | |               |  __ \|  \/  |/ __ \ / ____|
                | |_) |_____| | ___  ___ ___  | |__) | \  / | |  | | (___
                |  _ <______| |/ _ \/ __/ __| |  ___/| |\/| | |  | |\___ \
                | |_) |     | |  __/\__ \__ \ | |    | |  | | |__| |____) |
                |____/      |_|\___||___/___/ |_|    |_|  |_|\____/|_____/
                
                                  .--.           .--.
                                 /    \.-"""""-./    \
                                 \    /         \    /
                                  `--|  ()   ()  |--'
                                  ---|     ^     |---
                                  ---\   `---'   /---
                                      `-._____.-'
                                     .'         `.
                                    /   _     _   \
                                   |   (_)   (_)   |
                                   |               |
                                   |               |
                                    \             /
                                     `-._______.-'
                                     (___)   (___)~~~~~~.
                                                         )
                                                  .~~~~~'
                
                          A B-cell-deficient PMOS-like mouse for testing
                                     human-derived therapeutics


Author: Gustaw Eriksson  
Date: 07-12-2026  
Version: 1.0  
Contact: gustaw.eriksson@ki.se  
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25278575.svg)](https://doi.org/10.5281/zenodo.25278575)  

# Introduction
B-less PMOS is a set of bulk RNA-seq pipelines (DESeq2) for a PMOS-like (formerly PCOS) mouse model on a wild-type (WT) and a B-cell-deficient (KO) background. Female mice were exposed to prenatal androgen (PNA) or vehicle, and the ovaries and uteri were sequenced, which gives four Genotype x Tissue groups: WT_Ovary, KO_Ovary, WT_Uterus and KO_Uterus. One pipeline analyses PNA vs vehicle within one group, and two pipelines compare the groups with each other.

## Description
Every pipeline is a script that sets its variables and calls functions kept in one tools file, `bin/B-less_PMOS_tools.R`, which every pipeline sources:
- SECTION 0-10: functions for one Genotype x Tissue group (count input, DESeq2, QC, DEG tables, volcano plots, heatmaps, Venn and Jaccard, GO BP enrichment).
- SECTION 11: loading the saved dds of a group.
- SECTION 12: functions for the WT vs KO overlap of the PNA response (interaction model, overlap classes and tests, log2FC concordance, GO BP of the overlap sets).

## Project directory
```
B-less_PMOS/
  bin/
    B-less_PMOS_tools.R
  1_Single_Group/
    PNA_vs_Vehicle_B-less_PMOS_DESeq2.R
  2_Group_Comparison/
    WT_KO_Overlap_DESeq2.R
    All_Groups_Heatmaps.R
```
Every pipeline sits one folder below the project folder, so its `source("../bin/B-less_PMOS_tools.R")` line finds the tools file.

## Input directory
The PNA vs vehicle pipeline reads its input from a `Data/` folder in `1_Single_Group/`. The paths are set in the `######### Input paths ##########` block at the top of the script, one per group:
```
cd 1_Single_Group
mkdir -p Data/zUMI_outputs Data/Barcodes
```
- `Data/zUMI_outputs/<Genotype>_<Tissue>_zUMIs_output/expression/` - zUMIs count matrix (`PNA_<Genotype>_<Tissue>.dgecounts.rds`) and gene name table (`.gene_names.txt`) of each group.
- `Data/Barcodes/` - zUMIs barcode table of each group, barcode -> Sample_ID (`.tsv`).
- `Data/PNA_WT_KO_Experimental_design.xlsx` - one experimental design for all four groups, with the Sample_ID as first column and the columns Group (e.g. WT_PNA_veh, WT_PNA), Phenotype, Condition (PNA veh / PNA), Tissue, Mouse_ID, Dam_ID, Pool and RNA_ng_ul.

Samples are excluded with `remove.samples` (Sample_ID, one entry per group). The two group-comparison pipelines need no `Data/` folder, they read the dds saved by the PNA vs vehicle pipeline (`Output_<Genotype>_<Tissue>_<yymmdd>.../2_DEG/dds_<Genotype>_<Tissue>.rds`, `../1_Single_Group`, or take it from `analysis.results` when the PNA vs vehicle pipeline was run in the same R session.

## Output directory
Each pipeline writes to `Output_<run.metrics>/` in its own folder, with numbered sub-folders (`1_QC`, `2_DEG`, `3_GO`, ...). The PNA vs vehicle runs are written to `1_Single_Group/Output_<Genotype>_<Tissue>_<yymmdd>.../`, and the two group-comparison pipelines write to `2_Group_Comparison/`, each with its own run name (`Output_<yymmdd>_WT_KO_Overlap_<Tissue>...` and `Output_<yymmdd>_AllGroups...`).

## Running the scripts
Open the pipeline's folder as the working directory and run the script, e.g.
```
cd 1_Single_Group
Rscript PNA_vs_Vehicle_B-less_PMOS_DESeq2.R

cd ../2_Group_Comparison
Rscript WT_KO_Overlap_DESeq2.R
Rscript All_Groups_Heatmaps.R
```
Run the PNA vs vehicle pipeline for all four groups before the group-comparison pipelines. Please edit the variable section of each script to fit your analysis.

### 1. PNA vs vehicle (one Genotype x Tissue group)
- `PNA_vs_Vehicle_B-less_PMOS_DESeq2.R`: Set `Genotype` ("WT" or "KO") and `Tissue` ("Ovary" or "Uterus") at the top; paths, sample exclusions, colours and GO terms of the group follow from these two settings. The script runs QC (mtDNA, library size, PCA, Euclidean distance, Spearman correlation, variance partition with litter as a random effect), the DESeq2 Wald test of PNA vs vehicle with ashr shrinkage, DEG tables, volcano plots, heatmaps and GO BP enrichment. The fitted dds is saved in `2_DEG/`. When two or more groups are run in the same R session, a cross-group section (Venn, Jaccard, shared-DEG scatter) is written to `Output_CrossGroup_<yymmdd>.../`.

### 2. Group comparison
- `WT_KO_Overlap_DESeq2.R`: WT vs KO overlap of the PNA response in one tissue (set `Tissue`): overlap classes (shared, WT only, KO only), Fisher tests, the genotype x PNA interaction model, threshold-free concordance and GO BP of the WT-specific, overlapping and KO-specific genes. When both tissues are run in the same R session, the overlap classes are also compared between ovary and uterus.
- `All_Groups_Heatmaps.R`: The four groups merged into one object: PCA of all samples and heatmaps of gene panels (per sample and per group mean). No differential expression.
