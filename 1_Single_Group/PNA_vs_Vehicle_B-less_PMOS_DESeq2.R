# PNA_vs_Vehicle_B-less_PMOS_DESeq2.R
# PNA vs vehicle in one Genotype x Tissue group (WT/KO x Ovary/Uterus): QC, Wald DEGs and GO BP.
# Run once per group (Genotype and Tissue below).
# Results of each group are kept in analysis.results; once two or more groups are run in the same
# R session, the cross-group section at the end (Venn, Jaccard, shared-DEG scatter) runs as well.

# Packages
library("tximport")
library("readr")
library("DESeq2")
library("vsn")
library("ashr")
library("pheatmap")
library("RColorBrewer")
library("ggplot2")
library("cowplot")
library("EnhancedVolcano")
library("org.Mm.eg.db")
library("openxlsx")
library("ggvenn")
library("scales")
library("clusterProfiler")
library("enrichplot")
library("dplyr")
library("tibble")
library("ggbeeswarm")
library("ggrepel")
library("reformulas")
library("variancePartition")

# Source B-less PMOS tools
source("../bin/B-less_PMOS_tools.R")

######### Group selection ##########
Genotype = "WT" # "WT" or "KO"
Tissue = "Uterus" # "Ovary" or "Uterus"
group.key = paste0(Genotype, "_", Tissue)
if (!group.key %in% c("KO_Ovary", "KO_Uterus", "WT_Ovary", "WT_Uterus")) {
  stop("Genotype must be 'KO' or 'WT', and Tissue must be 'Ovary' or 'Uterus'.")
}
print(paste("Running group:", group.key))

######### Input paths ##########
# zUMIs count matrix, barcode table (barcode -> Sample_ID) and gene name table of each group
count.matrix.path = c(KO_Ovary = "Data/zUMI_outputs/KO_Ovary_zUMIs_output/expression/PNA_KO_Ovary.dgecounts.rds",
    KO_Uterus = "Data/zUMI_outputs/KO_Uterus_zUMIs_output/expression/PNA_KO_Uterus.dgecounts.rds",
    WT_Ovary = "Data/zUMI_outputs/WT_Ovary_zUMIs_output/expression/PNA_WT_Ovary.dgecounts.rds",
    WT_Uterus = "Data/zUMI_outputs/WT_Uterus_zUMIs_output/expression/PNA_WT_Uterus.dgecounts.rds")[[group.key]]
barcode.table.path = c(KO_Ovary = "Data/Barcodes/PNA_KO_Ovaries.tsv",
    KO_Uterus = "Data/Barcodes/PNA_KO_Uterus.tsv",
    WT_Ovary = "Data/Barcodes/PNA_WT_Ovaries.tsv",
    WT_Uterus = "Data/Barcodes/PNA_WT_Uterus.tsv")[[group.key]]
zUMI.genename.table.path = c(KO_Ovary = "Data/zUMI_outputs/KO_Ovary_zUMIs_output/expression/PNA_KO_Ovary.gene_names.txt",
    KO_Uterus = "Data/zUMI_outputs/KO_Uterus_zUMIs_output/expression/PNA_KO_Uterus.gene_names.txt",
    WT_Ovary = "Data/zUMI_outputs/WT_Ovary_zUMIs_output/expression/PNA_WT_Ovary.gene_names.txt",
    WT_Uterus = "Data/zUMI_outputs/WT_Uterus_zUMIs_output/expression/PNA_WT_Uterus.gene_names.txt")[[group.key]]
experimental.design.path = "Data/PNA_WT_KO_Experimental_design.xlsx" # All four groups (.xlsx)

######### Variable section ##########

# Groups (Control = vehicle, Case = PNA)
Control.name = paste0(Genotype, "_PNA_veh")
Case.name = paste0(Genotype, "_PNA")
condition.order = c(Control.name, Case.name)
comparison.name = paste(Genotype, Tissue) # e.g. "WT Uterus"

# Statistical thresholds
p.value.cutoff = 0.05
p.adj.cutoff = 0.05 # 0.05 or 0.1
padj.value.GO = 0.05 # Default enrichGO cut-off
q.value.GO = 0.2 # Default enrichGO q-value cut-off
gene_count.GO = 2
log2FC.cutoff = 0.5 # 0, 0.5 or 1

# Analyses to run
Run.VariancePartition = TRUE
universe.all = TRUE # TRUE: whole annotation database as universe; FALSE: genes kept in the dds
Selected.GO.DEG.level = "FDR" # "FDR" or "Pval", the GO BP result the selected GO terms are taken from
Run.CrossGroup = TRUE # Runs once two or more groups are in analysis.results

# Gene ID conversion
Ensembl_to_GeneSymbol = TRUE
Ensembl.species = "Mouse" # "Human" or "Mouse"

# Filtering flags
Remove.ncRNA = TRUE # Keep protein-coding genes only
keep.introns = FALSE # Default is FALSE
Remove.rRNA.mtRNA = TRUE # Remove MT and ribosomal genes
Remove.low.counts = TRUE # Default is TRUE
low.count.limit = 10 # 1, 5 or 10
keep.highest.duplicate = TRUE
make.unique.duplicates = FALSE

# Transformation & shrinkage
do.lfc.shrink = TRUE
do.vst.trans = TRUE
do.log2.trans = FALSE

# Input format
countsTabMatrix.input = FALSE
countsSalmonTxi.input = FALSE
zUMI.input = TRUE

# Model formula
Walds.design = ~ Group

# Contrast factor
contrast.factor = "Group"

# Colours (blue = WT, red = KO; light = vehicle, dark = PNA)
group.color.vec = c(WT_PNA_veh = "#72ABDE", WT_PNA = "#45579A",
    KO_PNA_veh = "#CF9A7E", KO_PNA = "#B83D21")[condition.order]
group.shape.vec = c(WT_PNA_veh = 16, WT_PNA = 15,
    KO_PNA_veh = 18, KO_PNA = 17)[condition.order]
sample.color.vec = c("#7FC97F", "#BEAED4", "#FDC086", "#FFFF99",
    "#386CB0", "#F0027F", "#BF5B17", "#666666")
condition.color.vec = c("PNA veh" = unname(group.color.vec[Control.name]),
    "PNA" = unname(group.color.vec[Case.name]))
litter.color.vec = c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
    "#1A9641", "#A6D96A", "#762A83", "#C2A5CF") # Stretched to the number of litters

# Genes of interest
GOI.vec = c("Hsd17b1", "Pgr")
GOI.sample.var = "Dam_ID" # Points coloured by litter and joined by litter; "Mouse_ID" colours each mouse
ECM.vec = c("Serpinh1", "Plod1", "Pcolce", "Fkbp10", "Bmp1", # Collagen maturation & processing
    "Col1a1", "Col1a2", "Col3a1", "Col14a1", "Col16a1", # Fibrillar collagens
    "Col6a1", "Col6a2", "Col6a3", "Sparc", # ECM structural
    "Mmp2", "Mmp14", "Timp3") # ECM remodelling
heatmap.panel.vec = c("Mmp2", "Itgb1", "Nrp1", "Fn1", "Cdh2", "Vcl", "Dbn1", "Bdnf", "Tnfrsf12a", # Publication heatmap panel
    "Pak1", "Lrp1", "Cdh11", "Septin7", "Flna", "Myh10", "Neo1", "Ptn", "Lamb1", "Thy1",
    "Prkca", "Macf1", "Lamc1", "Vegfa", "Stmn1", "Smn1", "Unc5b", "Ext1")
top.N.label = 10 # Top up- and top down-regulated genes labelled in the volcano plots

# Curated GO BP terms per group (names), plotted from the FDR GO BP result
GO.terms = list(KO_Ovary = c("cell-substrate adhesion", "blood vessel development", "synapse organization",
        "muscle system process", "developmental cell growth", "regulation of BMP signaling pathway",
        "small GTPase-mediated signal transduction", "receptor internalization", "ERK1 and ERK2 cascade",
        "gonad development"),
    KO_Uterus = c("cell-substrate adhesion", "axon extension", "response to muscle activity",
        "positive regulation of phosphorylation", "cell surface receptor protein tyrosine kinase signaling pathway",
        "angiogenesis", "fibroblast migration", "reproductive structure development", "L-glutamate import",
        "BMP signaling pathway"),
    WT_Ovary = c("cell-substrate adhesion", "blood vessel development", "extracellular matrix organization",
        "response to growth factor", "axonogenesis", "developmental growth", "gonad development",
        "receptor clustering", "muscle system process", "ovarian follicle development"),
    WT_Uterus = c("extracellular matrix organization", "extracellular structure organization",
        "external encapsulating structure organization", "cell-substrate adhesion", "blood vessel development",
        "vasculature development", "vascular endothelial growth factor signaling pathway", "angiogenesis",
        "axon development", "response to growth factor"))[[group.key]]

# Selected GO BP IDs per group (Selected_GO.docx)
GO.IDs = list(KO_Ovary = c("GO:0031589", "GO:0043062", "GO:0090287", "GO:0038084", "GO:0099173",
        "GO:0003012", "GO:0030111", "GO:0051056", "GO:0008406", "GO:0030510"),
    KO_Uterus = c("GO:0031589", "GO:0030198", "GO:0035987", "GO:0048675", "GO:0010761",
        "GO:0048659", "GO:0048608", "GO:0032355", "GO:0043534", "GO:0016055"),
    WT_Ovary = c("GO:0031589", "GO:0043062", "GO:0042060", "GO:0007492", "GO:2000146",
        "GO:0043534", "GO:0008406", "GO:0048675", "GO:0016055", "GO:0014909"),
    WT_Uterus = c("GO:0031589", "GO:0002181", "GO:0022411", "GO:0030198", "GO:0071560",
        "GO:0016055", "GO:0038084", "GO:0048608", "GO:0060294", "GO:0140236"))[[group.key]]

### DANGER ZONE - samples to exclude ###
remove.samples = list(KO_Ovary = "KO_PNA_veh_Ovaries_922469",
    KO_Uterus = NULL,
    WT_Ovary = "WT_PNA_Ovaries_926118",
    WT_Uterus = NULL)[[group.key]]
#########################################

# Contrast list
contrast.list = list(Case_vs_Control = c(contrast.factor, Case.name, Control.name)) # PNA vs vehicle

# Run identifier (removed samples tagged by the last three digits of the Sample_ID)
remove.tag = if (length(remove.samples) == 0) "_Remove_none" else paste0("_Remove", paste(sub("^.*(.{3})$", "\\1", remove.samples), collapse = "_"))
run.metrics = paste0(group.key,
                     "_", format(Sys.Date(), "%y%m%d"),
                     remove.tag,
                     "_AdjP_", p.adj.cutoff,
                     "_Pval_", p.value.cutoff,
                     "_Log2FC_", log2FC.cutoff,
                     "_Remove_ncRNA_", Remove.ncRNA,
                     "_Remove_lowCount_", Remove.low.counts, "_", low.count.limit,
                     "_LFCshrink_", do.lfc.shrink,
                     if (universe.all) "_FullUniverse" else "_DDSUniverse")
run.metrics
########## END OF VARIABLE SETTING ##########

# Output folders
base.dir = paste0("Output_", run.metrics, "/")
QC.dir = Make.dir(paste0(base.dir, "1_QC"))
DEG.dir = Make.dir(paste0(base.dir, "2_DEG"))
GO.dir = Make.dir(paste0(base.dir, "3_GO"))
Publication_main.dir = Make.dir(paste0(base.dir, "Publication_main"))
Publication_supp.dir = Make.dir(paste0(base.dir, "Publication_supp"))
print(paste("Output root:", base.dir))

## DATA LOADING

### Read count matrix ###
if (length(count.matrix.path) == 1) {
  print("Generating count matrix")
  cts.output = Generate.CTS(input.count.matrix = count.matrix.path,
                            input.barcode.table = barcode.table.path,
                            countsTabMatrix = countsTabMatrix.input,
                            countsSalmonTxi = countsSalmonTxi.input,
                            zUMI = zUMI.input,
                            zUMI.exon_intron = keep.introns)
} else if (length(count.matrix.path) > 1) {
  print("Merging multiple count matrices")
  cts.output = Merge.CTS(input.count.matrix.list = count.matrix.path,
                         input.barcode.table.list = barcode.table.path,
                         countsTabMatrix = countsTabMatrix.input,
                         countsSalmonTxi = countsSalmonTxi.input,
                         zUMI = zUMI.input)
}
cts = cts.output$cts
head(cts)

### Mitochondrial QC ###
mtDNA.QC = Calculate.mtDNA(cts.x = cts, species.ref = Ensembl.species)

### Experimental design ###
coldata = read.xlsx(xlsxFile = experimental.design.path, rowNames = TRUE)
coldata$Sample_ID = rownames(coldata)

# The RNA concentration column is "RNA_ng/ul" or "RNA_ng_ul" depending on the design version
rna.col = intersect(c("RNA_ng/ul", "RNA_ng_ul", "RNA_ng.ul"), colnames(coldata))
coldata$RNA_ng_ul = if (length(rna.col) > 0) as.numeric(coldata[[rna.col[1]]]) else NA_real_

# Add mtDNA stats to coldata (matched by key, row order kept)
coldata$mito.percentage = mtDNA.QC[[1]]$mito.percentage[match(coldata$Sample_ID, mtDNA.QC[[1]]$sample)]

# mtDNA plot with Mouse_ID on the x-axis; the labels are named by Sample_ID, because ggplot sorts
# the x-axis alphabetically
mito.mouse.labels = setNames(as.character(coldata$Mouse_ID[match(mtDNA.QC[[1]]$sample, coldata$Sample_ID)]),
    mtDNA.QC[[1]]$sample)
mtDNA.QC[[2]] = mtDNA.QC[[2]] + scale_x_discrete(labels = mito.mouse.labels)
ggsave2(plot = mtDNA.QC[[2]], filename = paste0(QC.dir, "mtDNA_percentage.pdf"),
        width = 9, height = 5, dpi = 700)

# The design table holds all four groups: keep the samples of this group
coldata = coldata[coldata$Sample_ID %in% colnames(cts), ]

if (all(rownames(coldata) %in% colnames(cts))) {
  message("Coldata and cts match")
  if (length(remove.samples) > 0 && all(!is.na(remove.samples))) {
    message("REMOVING SELECTED SAMPLES: ", paste(remove.samples, collapse = ", "))
    coldata = coldata[!coldata$Sample_ID %in% remove.samples, ]
  }
} else {
  stop("Coldata and cts are NOT matching")
}

## SAMPLE ORDERING & FACTORS

coldata$Group = factor(coldata$Group, levels = condition.order)
coldata$Phenotype = factor(coldata$Phenotype)
coldata$Condition = factor(coldata$Condition, levels = c("PNA veh", "PNA"))
coldata$Tissue = factor(coldata$Tissue)
coldata$Mouse_ID = factor(coldata$Mouse_ID)
coldata$Dam_ID = factor(coldata$Dam_ID)
coldata$Pool = factor(coldata$Pool)

# Vehicle first, then PNA; within a group by litter, then mouse
coldata = coldata[order(coldata$Group, coldata$Dam_ID, coldata$Mouse_ID), ]
cts = cts[, rownames(coldata), drop = FALSE]

timepoint.order.group = coldata$Sample_ID
gap.condition = sum(coldata$Group == Control.name) # Heatmap gap between vehicle and PNA

message("Samples per group:")
print(table(coldata$Group))
message("Litters (Dam_ID) per group:")
print(table(coldata$Dam_ID, coldata$Group))

# Litter colours, sized to the litters of this group
dam.levels = levels(droplevels(coldata$Dam_ID))
dam.color.vec = setNames(colorRampPalette(litter.color.vec)(length(dam.levels)), dam.levels)

## DESEQ2 DDS OBJECT - WALD'S TEST

dds = Generate.DDS(cts.x = cts, coldata.x = coldata,
                   dds.design = Walds.design, countsSalmonTxi = countsSalmonTxi.input)
dds

### QC before filtering ###
# Mouse_ID labels named by Sample_ID, so the order of the bars does not matter
mouse.labels = setNames(as.character(colData(dds)$Mouse_ID), colnames(dds))

LibSize.prefiltering = Plot.Total_counts(dds.x = dds)
LibSize.prefiltering[[2]] = LibSize.prefiltering[[2]] + scale_x_discrete(labels = mouse.labels)
ggsave2(plot = LibSize.prefiltering[[2]],
        filename = paste0(QC.dir, "Prefiltering_LibSize.pdf"), width = 9, height = 5, dpi = 700)
coldata$Library.Size.prefiltering = LibSize.prefiltering[[1]]$LibrarySize[match(coldata$Sample_ID, LibSize.prefiltering[[1]]$Sample)]

Pre_filtering.Gene_counts = Plot.Mean_Gene_Count(dds.x = dds, dashed.line = low.count.limit)
ggsave2(plot = Pre_filtering.Gene_counts[["Log2.plot"]],
        filename = paste0(QC.dir, "Prefiltering_Gene_Count_Log2.pdf"), width = 6, height = 5, dpi = 700)

### Gene ID conversion ###
print(paste("Pre conversion:", nrow(dds), "Ensembl IDs"))
dds = DDS.Ensembl.converter(dds.x = dds,
                            convert.Ensembl.GeneSymbol = Ensembl_to_GeneSymbol,
                            zUMI.genename.table = zUMI.genename.table.path,
                            countsTabMatrix = countsTabMatrix.input,
                            countsSalmonTxi = countsSalmonTxi.input,
                            zUMI = zUMI.input,
                            Ensembl.Ref = Ensembl.species,
                            remove.non.protein.coding = Remove.ncRNA,
                            do.local = TRUE)
print(paste("Post conversion:", nrow(dds), "gene symbols"))

### Remove MT and rRNA ###
if (Remove.rRNA.mtRNA) {
  print("Removing rRNA and mtDNA")
  dds = Remove.mtDNA_rRNA(dds.x = dds)
}

### Handle duplicate gene symbols ###
if (keep.highest.duplicate && !make.unique.duplicates) {
  print("Keeping highest-expressed duplicate gene")
  dds = Keep.highest.duplicate.gene(dds.x = dds)
  print(paste("Post deduplication:", nrow(dds), "gene symbols"))
} else if (make.unique.duplicates && !keep.highest.duplicate) {
  print("Making duplicate genes unique")
  rownames(dds) = make.unique(rownames(dds))
}

### Low-count filtering ###
if (Remove.low.counts) {
  print(paste("Pre low-count filter:", nrow(dds), "genes"))
  dds = dds.remove_low_count(dds.x = dds, counts.limit = low.count.limit)
  print(paste("Post low-count filter:", nrow(dds), "genes"))
}

### QC post filtering ###
LibSize.postfiltering = Plot.Total_counts(dds.x = dds)
LibSize.postfiltering[[2]] = LibSize.postfiltering[[2]] + scale_x_discrete(labels = mouse.labels)
ggsave2(plot = LibSize.postfiltering[[2]],
        filename = paste0(QC.dir, "Postfiltering_LibSize.pdf"), width = 9, height = 5, dpi = 700)
coldata$Library.Size.postfiltering = LibSize.postfiltering[[1]]$LibrarySize[match(coldata$Sample_ID, LibSize.postfiltering[[1]]$Sample)]

# Covariates centred and scaled (z-score) after sample removal
stopifnot(identical(rownames(coldata), colnames(dds)))
coldata$Library.Size.postfiltering.scaled = scale(coldata$Library.Size.postfiltering)[, 1]
coldata$mito.percentage.scaled = scale(coldata$mito.percentage)[, 1]
coldata$RNA_ng_ul.scaled = if (all(is.na(coldata$RNA_ng_ul))) NA_real_ else scale(coldata$RNA_ng_ul)[, 1]

LibSize_diff.df = LibSize.prefiltering[[1]] %>%
  full_join(LibSize.postfiltering[[1]], by = "Sample") %>%
  dplyr::rename(Prefiltering = LibrarySize.x, Postfiltering = LibrarySize.y) %>%
  as.data.frame()
LibSize_diff.df$Mouse_ID = as.character(coldata[LibSize_diff.df$Sample, "Mouse_ID"])
LibSize_diff.df$Difference = LibSize_diff.df$Postfiltering - LibSize_diff.df$Prefiltering
write.xlsx(LibSize_diff.df, file = paste0(QC.dir, "Postfiltering_LibSize.xlsx"), overwrite = TRUE)

Post_filtering.Gene_counts = Plot.Mean_Gene_Count(dds.x = dds, dashed.line = NULL)
ggsave2(plot = Post_filtering.Gene_counts[["Log2.plot"]],
        filename = paste0(QC.dir, "Postfiltering_Gene_Count_Log2.pdf"), width = 6, height = 5, dpi = 700)

### Data transformation ###
if (do.vst.trans && !do.log2.trans) {
  dds.trans = vst(dds, blind = FALSE)
  trans.method = "vst"
} else if (do.log2.trans && !do.vst.trans) {
  dds.trans = normTransform(dds)
  trans.method = "log2"
} else {
  stop("Set exactly one of do.vst.trans and do.log2.trans to TRUE")
}

pdf(paste0(QC.dir, "MeanSdPlot_VST_transformation.pdf"))
print(meanSdPlot(assay(vst(dds, blind = FALSE)), plot = FALSE)$gg)
dev.off()
pdf(paste0(QC.dir, "MeanSdPlot_log2_transformation.pdf"))
print(meanSdPlot(assay(normTransform(dds)), plot = FALSE)$gg)
dev.off()

## QC PLOTS - PCA, EUCLIDEAN DISTANCE, SPEARMAN, VARIANCE PARTITION

### PCA - all genes, top 1000 and top 500 ###
for (ntop.x in c(nrow(dds.trans), 1000, 500)) {
  PCA.data = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE, ntop = ntop.x)
  percentVar = round(100 * attr(PCA.data, "percentVar"))
  PCA.plots = Plot.PCA(PCA.x = PCA.data,
                       percent.x = percentVar,
                       PCn = ntop.x,
                       trans.x = trans.method,
                       custom.group.col.vec = group.color.vec,
                       custom.sample.col.vec = sample.color.vec,
                       custom.shapes = group.shape.vec)
  for (plot.name in names(PCA.plots)) {
    ggsave2(plot = PCA.plots[[plot.name]],
            filename = paste0(QC.dir, plot.name), width = 7, height = 6, dpi = 700)
  }
}

### Euclidean distance ###
Euclidean.Distance.Group = plot.Euclidean.distances(dds.x = dds.trans, var.x = "Group")
Euclidean.Distance.Sample = plot.Euclidean.distances(dds.x = dds.trans, var.x = "Mouse_ID")
ggsave2(plot = Euclidean.Distance.Group,
        filename = paste0(QC.dir, "Euclidean_distance_Groups_", trans.method, ".pdf"),
        width = 8, height = 7, dpi = 700)
ggsave2(plot = Euclidean.Distance.Sample,
        filename = paste0(QC.dir, "Euclidean_distance_Mice_", trans.method, ".pdf"),
        width = 8, height = 7, dpi = 700)

### Spearman sample-sample correlation ###
# Only a Condition annotation (PNA veh / PNA): the design has no Treatment column
for (gene.set.x in c("all", "hvg")) {
  corr.x = Run.Safely(Plot.Spearman.Correlation(dds.trans.x = dds.trans,
                                                coldata.x = coldata,
                                                gene.set = gene.set.x,
                                                n.hvg = 1000,
                                                condition.color = condition.color.vec,
                                                order.samples.x = timepoint.order.group,
                                                out.dir = QC.dir,
                                                file.suffix = trans.method),
                      paste0("Spearman (", gene.set.x, ")"))
  if (!is.null(corr.x)) {
    message("Spearman r range (", gene.set.x, "): ",
            round(min(corr.x$corr.matrix[lower.tri(corr.x$corr.matrix)]), 4), " - ",
            round(max(corr.x$corr.matrix[lower.tri(corr.x$corr.matrix)]), 4))
  }
}

### Variance partitioning ###
if (Run.VariancePartition) {
  vp.formula = ~ (1 | Group) + (1 | Dam_ID) + mito.percentage.scaled + Library.Size.postfiltering.scaled
  if (!anyNA(coldata$RNA_ng_ul.scaled)) vp.formula = update(vp.formula, ~ . + RNA_ng_ul.scaled)

  variance.res = Run.Safely(Do.Variance_Partition(dds.x = dds, coldata.x = coldata, formula.x = vp.formula),
                            "Variance partition")
  if (!is.null(variance.res)) {
    ggsave2(plot = variance.res[[3]],
            filename = paste0(QC.dir, "Variance_Partition.pdf"), width = 8, height = 6, dpi = 700)
    write.xlsx(cbind(Gene = rownames(variance.res[[1]]), as.data.frame(variance.res[[1]])),
               file = paste0(QC.dir, "Variance_Partition_per_gene.xlsx"), overwrite = TRUE)
  }
}

## WALD'S DIFFERENTIAL EXPRESSION

### Run DESeq2 ###
dds = DESeq(dds)
resultsNames(dds)

# Save the fitted dds; the group comparison pipelines read it from here
saveRDS(dds, file = paste0(DEG.dir, "dds_", group.key, ".rds"))
saveRDS(dds.trans, file = paste0(DEG.dir, "dds.trans_", group.key, ".rds"))

### Gene-of-interest counts ###
# Points coloured by GOI.sample.var (litter by default); the line plot joins littermates
GOI.sample.color.vec = if (GOI.sample.var == "Dam_ID") {
  dam.color.vec
} else {
  colorRampPalette(sample.color.vec)(nlevels(droplevels(coldata[[GOI.sample.var]])))
}

# Line plots (beeswarm + lines, boxplot behind)
plots.GOI = plotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = GOI.sample.var,
    sample.color.vec = GOI.sample.color.vec,
    group.color.vec = group.color.vec[condition.order],
    show.boxplot = TRUE,
    group.level.order = condition.order)
lapply(names(plots.GOI), function(gene.x) {
  ggsave2(plot = plots.GOI[[gene.x]],
          filename = paste0(DEG.dir, gene.x),
          dpi = 700, width = 6, height = 5)
})

# Boxplots
plots.GOI.box = boxplotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = GOI.sample.var,
    group.color.vec = group.color.vec[condition.order],
    sample.color.vec = GOI.sample.color.vec,
    group.level.order = condition.order)
lapply(names(plots.GOI.box), function(gene.x) {
  ggsave2(plot = plots.GOI.box[[gene.x]],
          filename = paste0(DEG.dir, gene.x),
          dpi = 700, width = 4, height = 5)
})

### Extract results with and without LFC shrinkage ###
res.list.raw_shrunk = DESeq2.results.extractor(dds.x = dds,
                                               contrast.list.x = contrast.list,
                                               shrink.x = "ashr",
                                               out.dir = QC.dir)
names(res.list.raw_shrunk$raw) = names(contrast.list)
names(res.list.raw_shrunk$shrunk) = names(contrast.list)

### Compare raw vs shrunk DEG counts ###
deg_comparison = compare_DEG_counts(res.list.raw_shrunk,
                                    padj.threshold = p.adj.cutoff,
                                    lfc.threshold = log2FC.cutoff)
print(deg_comparison)

### Select results for downstream analysis ###
if (do.lfc.shrink) {
  res.list = res.list.raw_shrunk$shrunk
  cat("\nUsing LFC SHRUNK results\n")
} else {
  res.list = res.list.raw_shrunk$raw
  cat("\nUsing RAW LFC results\n")
}

for (res.i in seq_along(res.list)) {
  print(names(res.list[res.i]))
  summary(res.list[[res.i]])
}

### Output DEG tables, volcano plots, and heatmaps ###
res.FDR.list = list()
res.Pval.list = list()

# Top up- and top down-regulated genes, labelled in the volcano plots
get.top.labels = function(DEG.df, n.x = top.N.label) {
  c(head(DEG.df$GeneName[order(DEG.df$log2FoldChange, decreasing = TRUE)], n.x),
    head(DEG.df$GeneName[order(DEG.df$log2FoldChange, decreasing = FALSE)], n.x))
}

for (i in seq_along(res.list)) {

  Output.DE = Output.DEG.tables(x = res.list[[i]],
      x.name = names(res.list[i]),
      p.value.cutoff.x = p.value.cutoff,
      p.adj.cutoff.x = p.adj.cutoff,
      log2FC.cutoff.x = log2FC.cutoff)

  res.FDR.list[[names(res.list[i])]] = Output.DE$AdjP_Significant
  res.Pval.list[[names(res.list[i])]] = Output.DE$Pval_Significant

  print(paste0("Pval < ", p.value.cutoff, ": ", nrow(Output.DE$Pval_Significant), " DEGs"))
  print(paste0("FDR  < ", p.adj.cutoff, ": ", nrow(Output.DE$AdjP_Significant), " DEGs"))

  # Pval and FDR significant: volcano + heatmap
  for (level.x in c("Pval", "FDR")) {
    DEG.df.x = if (level.x == "Pval") Output.DE$Pval_Significant else Output.DE$AdjP_Significant
    if (nrow(DEG.df.x) == 0) next

    Do.VolcanoPlot(x.df = res.list[[i]], x.name = names(res.list[i]),
                   p_value.type = if (level.x == "Pval") "pvalue" else "padj",
                   label.genes = get.top.labels(DEG.df.x),
                   p.cutoff.x = if (level.x == "Pval") p.value.cutoff else p.adj.cutoff)

    Do.Heatmap.fun(trans.df = dds.trans,
                   x.name = paste0(names(res.list[i]), "_", level.x),
                   DEG.df = DEG.df.x,
                   reorder.col = TRUE,
                   set_gaps_cols = gap.condition,
                   hierarchical.clustering = TRUE,
                   hierarchical.clustering.rows = TRUE,
                   order.samples = timepoint.order.group)
  }
}

## ENRICHMENT UNIVERSE

# universe.all = TRUE: the whole annotation database is the universe (NULL)
if (universe.all) {
  universe.symbols = NULL
} else {
  universe.symbols = rownames(dds)
  print(paste(length(universe.symbols), "genes in symbol universe"))
}

## GO ENRICHMENT - WALD'S TEST DEGS

GO.enrichment.Pval.list = lapply(seq_along(res.Pval.list), function(i) {
  Do.GO_enrichment(DEG.df = res.Pval.list[[i]],
                   x.name = paste0("Pval_", names(res.Pval.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO)
})
names(GO.enrichment.Pval.list) = names(res.Pval.list)

GO.enrichment.FDR.list = lapply(seq_along(res.FDR.list), function(i) {
  Do.GO_enrichment(DEG.df = res.FDR.list[[i]],
                   x.name = paste0("FDR_", names(res.FDR.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO)
})
names(GO.enrichment.FDR.list) = names(res.FDR.list)

## PUBLICATION FIGURES

### Heatmap of the FDR DEGs ###
DEG.df.pub = res.FDR.list[["Case_vs_Control"]]
if (nrow(DEG.df.pub) > 1) {
  Do.Heatmap.fun(trans.df = dds.trans,
                 x.name = paste0("Pub_", Case.name, "_vs_", Control.name, "_FDR"),
                 DEG.df = DEG.df.pub[order(DEG.df.pub$log2FoldChange, decreasing = TRUE), ],
                 reorder.col = FALSE,
                 set_gaps_cols = gap.condition,
                 set.rownames = TRUE,
                 hierarchical.clustering = TRUE,
                 order.samples = timepoint.order.group)
} else {
  message("Heatmap skipped - fewer than 2 FDR DEGs for ", Case.name, " vs ", Control.name)
}

### Heatmap of the gene panel (FDR DEGs only) ###
DEG.df.panel = res.FDR.list[["Case_vs_Control"]]
DEG.df.panel = DEG.df.panel[DEG.df.panel$GeneName %in% heatmap.panel.vec, ]
if (nrow(DEG.df.panel) > 1) {
  Do.Heatmap.fun(trans.df = dds.trans,
                 x.name = paste0("PNA_veh_vs_PNA_", group.key),
                 DEG.df = DEG.df.panel[order(DEG.df.panel$log2FoldChange, decreasing = TRUE), ],
                 reorder.col = FALSE,
                 set_gaps_cols = gap.condition,
                 set.rownames = TRUE,
                 hierarchical.clustering = TRUE,
                 order.samples = timepoint.order.group)
} else {
  message("Panel heatmap skipped - fewer than 2 panel genes are FDR DEGs")
}

### Volcano plots and GOI boxplots ###
volcano.files = list.files(DEG.dir, pattern = "Volcano_Case_vs_Control", full.names = TRUE)
if (length(volcano.files) > 0) {
  file.copy(volcano.files, to = paste0(Publication_main.dir, "Pub_", basename(volcano.files)), overwrite = TRUE)
}
for (plot.name in names(plots.GOI.box)) {
  ggsave2(plot = plots.GOI.box[[plot.name]], filename = paste0(Publication_main.dir, "Pub_", plot.name),
          width = 4, height = 5, dpi = 700)
}

### ECM / collagen boxplots ###
plots.ECM.box = boxplotCounts.gene(dds.x = dds,
    gene.vec = ECM.vec,
    group.x = "Group",
    group.y = GOI.sample.var,
    group.color.vec = group.color.vec[condition.order],
    sample.color.vec = GOI.sample.color.vec,
    group.level.order = condition.order)
for (plot.name in names(plots.ECM.box)) {
  ggsave2(plot = plots.ECM.box[[plot.name]], filename = paste0(Publication_supp.dir, plot.name),
          dpi = 700, width = 4, height = 5)
}

### Curated and selected GO BP terms ###
# Curated terms (names) from the FDR GO BP result -> Publication_main
GO.FDR.res = GO.enrichment.FDR.list[["Case_vs_Control"]]
if (is.list(GO.FDR.res) && !is.null(GO.FDR.res[["All"]])) {
  Plot.CuratedEnrichment(enrich.obj = GO.FDR.res[["All"]],
                         DEG.df.x = res.FDR.list[["Case_vs_Control"]],
                         select.terms = GO.terms,
                         x.name = comparison.name,
                         prefix = "GO",
                         out.dir = Publication_main.dir,
                         number.show = 15,
                         up.col = unname(group.color.vec[Case.name]),
                         down.col = unname(group.color.vec[Control.name]))
} else {
  message("Curated GO plot skipped - no FDR GO BP result for ", group.key)
}

# Selected terms (GO IDs) from the GO BP result of Selected.GO.DEG.level -> 3_GO/Selected_GO
# GO IDs that are not in the result are listed in the console and the "Not_in_results" sheet
Selected.GO.dir = Make.dir(paste0(GO.dir, "Selected_GO"))
if (Selected.GO.DEG.level == "FDR") {
  GO.selected.res = GO.enrichment.FDR.list[["Case_vs_Control"]]
  GO.selected.DEG = res.FDR.list[["Case_vs_Control"]]
} else if (Selected.GO.DEG.level == "Pval") {
  GO.selected.res = GO.enrichment.Pval.list[["Case_vs_Control"]]
  GO.selected.DEG = res.Pval.list[["Case_vs_Control"]]
} else {
  stop("Selected.GO.DEG.level must be 'FDR' or 'Pval'")
}

Selected.GO.res = NULL
if (is.list(GO.selected.res) && !is.null(GO.selected.res[["All"]])) {
  Selected.GO.res = Plot.CuratedEnrichment(enrich.obj = GO.selected.res[["All"]],
                                           DEG.df.x = GO.selected.DEG,
                                           select.terms = GO.IDs,
                                           x.name = paste0(Selected.GO.DEG.level, "_", comparison.name),
                                           prefix = "GO_BP_Selected",
                                           out.dir = Selected.GO.dir,
                                           number.show = length(GO.IDs),
                                           up.col = unname(group.color.vec[Case.name]),
                                           down.col = unname(group.color.vec[Control.name]))
} else {
  message("Selected GO plot skipped - no ", Selected.GO.DEG.level, " GO BP result for ", group.key)
}

### PCA (top 500), plain and labelled by litter ###
PCA.data.pub = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE, ntop = 500)
percentVar.pub = round(100 * attr(PCA.data.pub, "percentVar"))
PCA.Fig1 = Plot.PCA(PCA.x = PCA.data.pub,
                    percent.x = percentVar.pub,
                    PCn = 500,
                    trans.x = trans.method,
                    custom.group.col.vec = group.color.vec,
                    custom.sample.col.vec = sample.color.vec,
                    custom.shapes = group.shape.vec)
for (plot.name in names(PCA.Fig1)) {
  ggsave2(plot = PCA.Fig1[[plot.name]], filename = paste0(Publication_main.dir, "Fig1A_", plot.name),
          width = 7, height = 6, dpi = 700)
}

# The labelled variant (Alt_3) with Dam_ID as label
PCA.data.dam = PCA.data.pub
PCA.data.dam$name = as.character(colData(dds.trans)[rownames(PCA.data.dam), "Dam_ID"])
PCA.Fig1.dam = Plot.PCA(PCA.x = PCA.data.dam,
                        percent.x = percentVar.pub,
                        PCn = 500,
                        trans.x = trans.method,
                        custom.group.col.vec = group.color.vec,
                        custom.sample.col.vec = sample.color.vec,
                        custom.shapes = group.shape.vec)
labelled.plot.name = grep("Alt_3", names(PCA.Fig1.dam), value = TRUE)
ggsave2(plot = PCA.Fig1.dam[[labelled.plot.name]],
        filename = paste0(Publication_main.dir, "Fig1A_DamID_", labelled.plot.name),
        width = 7, height = 6, dpi = 700)

## NORMALISED COUNTS OF THE GENES OF INTEREST

# One column per sample, with Group, Tissue, Mouse_ID and Dam_ID as bold header rows
norm.counts = counts(dds, normalized = TRUE)
GOI.present = intersect(GOI.vec, rownames(norm.counts))
if (length(setdiff(GOI.vec, GOI.present)) > 0) message("Not found: ", paste(setdiff(GOI.vec, GOI.present), collapse = ", "))

norm.counts.df = data.frame(GeneName = GOI.present, norm.counts[GOI.present, , drop = FALSE],
                            check.names = FALSE, row.names = NULL)
sample.meta = as.data.frame(colData(dds))
meta.cols = intersect(c("Group", "Tissue", "Mouse_ID", "Dam_ID"), colnames(sample.meta))
header.df = as.data.frame(do.call(rbind, lapply(meta.cols, function(col.x) {
  c(col.x, as.character(sample.meta[colnames(norm.counts), col.x]))
})), stringsAsFactors = FALSE)
colnames(header.df) = colnames(norm.counts.df)
GOI.counts.df = rbind(header.df, norm.counts.df)

wb.GOI = openxlsx::createWorkbook()
addWorksheet(wb.GOI, "NormCounts")
writeData(wb.GOI, "NormCounts", GOI.counts.df)
addStyle(wb.GOI, "NormCounts", createStyle(textDecoration = "bold"),
         rows = 1:(length(meta.cols) + 1), cols = 1:ncol(GOI.counts.df), gridExpand = TRUE)
openxlsx::saveWorkbook(wb.GOI, file = paste0(DEG.dir, group.key, "_Normalised_Counts_GenesOfInterest.xlsx"),
                       overwrite = TRUE)

## STORE THE RESULTS OF THIS GROUP

if (!exists("analysis.results")) analysis.results = list()
analysis.results[[group.key]] = list(dds = dds,
    dds.trans = dds.trans,
    coldata = coldata,
    res.list = res.list,
    res.list.raw = res.list.raw_shrunk$raw,
    res.Pval.list = res.Pval.list,
    res.FDR.list = res.FDR.list,
    Selected.GO = Selected.GO.res)
message("Stored ", group.key, " in analysis.results (now: ", paste(names(analysis.results), collapse = ", "), ")")

## CROSS-GROUP COMPARISON

# Runs once two or more groups are in analysis.results: Venn and Jaccard of the DEG sets and
# log2FC scatter of the shared DEGs per pair of groups
groups.done = names(analysis.results)

if (Run.CrossGroup && length(groups.done) >= 2) {

  cross.dir = Make.dir(paste0("Output_CrossGroup_", format(Sys.Date(), "%y%m%d"),
                              "_AdjP_", p.adj.cutoff, "_Log2FC_", log2FC.cutoff))

  cross.res = lapply(analysis.results, function(x) x$res.list[["Case_vs_Control"]])
  cross.FDR = lapply(analysis.results, function(x) x$res.FDR.list[["Case_vs_Control"]])
  cross.Pval = lapply(analysis.results, function(x) x$res.Pval.list[["Case_vs_Control"]])
  cross.color.vec = c(WT_Ovary = "#45579A", KO_Ovary = "#B83D21",
      WT_Uterus = "#72ABDE", KO_Uterus = "#CF9A7E")[groups.done]

  ### Venn diagrams (up to four groups) ###
  for (use.adj in c(TRUE, FALSE)) {
    Create.DEG.Venn(res.list = cross.res,
                    comparison.names = groups.done,
                    output.name = "Venn_PNA_vs_veh_AllGroups",
                    use.padj = use.adj,
                    p.threshold = if (use.adj) p.adj.cutoff else p.value.cutoff,
                    log2FC.threshold = log2FC.cutoff,
                    output.dir.x = cross.dir,
                    Venn.color = unname(cross.color.vec))
  }

  ### Jaccard index ###
  for (level.x in c("FDR", "Pval")) {
    jac.out = Compute_Jaccard.DEG(if (level.x == "FDR") cross.FDR else cross.Pval)
    Run.Safely(Plot.Jaccard.DEG(jac.out, x.name = paste0(level.x, "_AllGroups"), out.dir = cross.dir),
               paste0("Jaccard (", level.x, ")"))
  }

  ### Shared-DEG log2FC scatter ###
  # Genotype pairs within a tissue and tissue pairs within a genotype
  pair.list = list(c("WT_Ovary", "KO_Ovary"), c("WT_Uterus", "KO_Uterus"),
      c("WT_Ovary", "WT_Uterus"), c("KO_Ovary", "KO_Uterus"))
  pair.list = Filter(function(pair.x) all(pair.x %in% groups.done), pair.list)

  shared.scatter.list = list()
  shared.scatter.stats = list()
  for (pair in pair.list) {
    for (p.type in c("padj", "pvalue")) {
      sc = Plot.Shared.DEG.Scatter(df.A = cross.res[[pair[1]]],
          df.B = cross.res[[pair[2]]],
          name.A = pair[1],
          name.B = pair[2],
          p.col = p.type,
          lfc.label.x = "log2FC (PNA/veh)",
          label.top.n = 30,
          out.dir.x = cross.dir)
      key = paste0(ifelse(p.type == "padj", "FDR", "Pval"), "_", pair[1], "_vs_", pair[2])
      shared.scatter.list[[key]] = sc
      shared.scatter.stats[[key]] = sc$stats
    }
  }
  if (length(shared.scatter.list) > 0) {
    wb.sc = openxlsx::createWorkbook()
    Add.Styled.Sheet(wb.sc, "Summary_stats", do.call(rbind, shared.scatter.stats))
    for (nm in names(shared.scatter.list)) {
      Add.Styled.Sheet(wb.sc, nm, shared.scatter.list[[nm]]$merged)
    }
    openxlsx::saveWorkbook(wb.sc, file = paste0(cross.dir, "Shared_DEG_scatter_tables.xlsx"), overwrite = TRUE)
  }

  message("Cross-group outputs written to ", cross.dir)
} else {
  message("Cross-group section waiting - groups run so far: ", paste(groups.done, collapse = ", "))
}

###### THE END - set Genotype and Tissue to the next group and run again #####
