# All_Groups_Heatmaps.R
# The four Genotype x Tissue groups merged (WT/KO x Ovary/Uterus, 8 groups of vehicle and PNA):
# PCA of all samples and heatmaps of gene panels, per sample and per group mean. No differential
# expression.

# Packages
library("DESeq2")
library("SummarizedExperiment")
library("pheatmap")
library("RColorBrewer")
library("ggplot2")
library("cowplot")
library("ggrepel")
library("openxlsx")
library("dplyr")

# Source B-less PMOS tools
source("../bin/B-less_PMOS_tools.R")

######### Input paths ##########
# Folder with the Output_<Genotype>_<Tissue>_... folders of the PNA vs vehicle pipeline
# (the dds_<Genotype>_<Tissue>.rds of the most recent run of each group is used)
pipeline.root = "../1_Single_Group"
use.session.results = TRUE # Use analysis.results if the PNA vs vehicle pipeline ran in this R session
# Optional: full path to the dds .rds of a group (overrides the search)
dds.path.override = list(WT_Ovary = NULL, KO_Ovary = NULL, WT_Uterus = NULL, KO_Uterus = NULL)

######### Variable section ##########

# Groups
group.keys = c("WT_Ovary", "KO_Ovary", "WT_Uterus", "KO_Uterus")
Tissue.order = c("Ovary", "Uterus")
Group.order = c("WT_PNA_veh", "WT_PNA", "KO_PNA_veh", "KO_PNA") # Order within each tissue, as in the figure
group.labels = c(WT_PNA_veh = "WT veh", WT_PNA = "WT PNA",
    KO_PNA_veh = "KO veh", KO_PNA = "KO PNA") # Row labels of the figure-style heatmap

# Transformation
trans.method = "vst" # "vst" or "log2" (normTransform). Default is "vst"

# Heatmap settings
heatmap.scale.within.tissue = TRUE # FALSE: z-score across all 8 groups. TRUE: z-score within each tissue
heatmap.samples = TRUE # Every sample (Do.Heatmap.fun)
heatmap.group.mean = TRUE # Mean per group (Do.Heatmap.fun)
heatmap.figure.style = TRUE # Group means, groups as rows and genes as columns (Plot.Group_Mean.Heatmap)
heatmap.cluster.rows = TRUE # Cluster the genes in the Do.Heatmap.fun heatmaps
heatmap.scale.limit = 1.5 # Colour scale cap (z-score) of the figure-style heatmap
heatmap.colors = rev(brewer.pal(n = 7, name = "RdYlBu")) # Figure-style heatmap: blue (low) - yellow - red (high)

# PCA
PCA.ntop.vec = c(1000, 500) # Number of most variable genes

# Colours (blue = WT, red = KO; light = vehicle, dark = PNA)
group.color.vec = c(Ovary_WT_PNA_veh = "#72ABDE", Ovary_WT_PNA = "#45579A",
    Ovary_KO_PNA_veh = "#CF9A7E", Ovary_KO_PNA = "#B83D21",
    Uterus_WT_PNA_veh = "#72ABDE", Uterus_WT_PNA = "#45579A",
    Uterus_KO_PNA_veh = "#CF9A7E", Uterus_KO_PNA = "#B83D21")
# Filled shapes = ovary, open shapes = uterus (same shape per group as the PNA vs vehicle pipeline)
group.shape.vec = c(Ovary_WT_PNA_veh = 16, Ovary_WT_PNA = 15,
    Ovary_KO_PNA_veh = 18, Ovary_KO_PNA = 17,
    Uterus_WT_PNA_veh = 1, Uterus_WT_PNA = 0,
    Uterus_KO_PNA_veh = 5, Uterus_KO_PNA = 2)
sample.color.vec = c("#7FC97F", "#BEAED4", "#FDC086", "#FFFF99",
    "#386CB0", "#F0027F", "#BF5B17", "#666666")
tissue.color.vec = c(Ovary = "#E3A6B4", Uterus = "#8FB996")

# Genes of interest - one heatmap per panel, genes plotted in the order given
# Add panels to the list, e.g. Steroidogenesis = c("Star", "Cyp11a1", "Hsd3b1", "Cyp17a1", "Cyp19a1")
heatmap.gene.list = list(ECM_organisation = c("Fap", "Mmp2", "Col8a1", "Sulf1", "Itgb1", "Postn", "Col1a1", "Fn1", # Extracellular matrix organisation
        "Col1a2", "Col5a1", "Pxdn", "Tgfbi", "Col3a1", "Prdx4", "Grem1", "Lamb1",
        "Ccn2", "Smarca4", "Col5a2", "P4ha1", "Lamc1", "Hmcn1", "Ext1"),
    Gonad_development = c("Mmp2", "Fgf7", "Hmgb2", "Prdx4", "Angpt1", "Flna", "Arid5b", "Rhobtb3", # Gonad development
        "Tfpi", "Eif2s2", "Kmt2b", "Zfp830", "Vegfa", "Arid4b", "Jmjd1c", "Esr1"),
    Angiogenesis = c("Fap", "Mmp2", "Col8a1", "Sulf1", "Itgb1", "Nrp1", "Cdh13", "Col1a1", # Angiogenesis
        "Fn1", "Cdh2", "Thbs1", "Col1a2", "Col5a1", "Sars1", "Pxdn", "Tnfrsf12a",
        "Itga5", "Tgfbi", "Col3a1", "Thbs2", "Kctd10", "Vegfc", "Lrp1", "Adgra2",
        "Angpt1", "Grem1", "Flna", "Myh10", "Ptk7", "Ptn", "Thy1", "Prkca",
        "Pdcd10", "Ccn2", "Epha2", "Tjp1", "Prrx1", "Smarca4", "Wasf2", "Luzp1",
        "Vegfa", "Cald1", "Unc5b", "Cd47", "Stab1", "Tspan12"))

### DANGER ZONE - samples to exclude ###
# Samples removed in the PNA vs vehicle runs are not in the saved dds.
# Sample_IDs added here are removed from the merged object only.
remove.samples = NULL
#########################################

# Run identifier
run.metrics = paste0(format(Sys.Date(), "%y%m%d"),
                     "_AllGroups_", trans.method,
                     "_ScaleWithinTissue_", heatmap.scale.within.tissue)
run.metrics

########## END OF VARIABLE SETTING ##########

# Output folders
base.dir = paste0("Output_", run.metrics, "/")
QC.dir = Make.dir(paste0(base.dir, "1_QC"))
DEG.dir = Make.dir(paste0(base.dir, "2_Heatmaps")) # Do.Heatmap.fun() writes to DEG.dir
print(paste("Output root:", base.dir))

## DATA LOADING

### dds of the four groups ###
# Only the counts are used, so a dds saved before DESeq() is not fitted here
dds.list = lapply(setNames(group.keys, group.keys), function(key.x) {
  Load.Group_DDS(group.key = key.x,
                 path.override = dds.path.override[[key.x]],
                 use.session = use.session.results,
                 root = pipeline.root,
                 fit.model = FALSE)
})

for (key.x in group.keys) {
  print(paste0(key.x, ": ", ncol(dds.list[[key.x]]), " samples, ", nrow(dds.list[[key.x]]), " genes"))
  print(table(colData(dds.list[[key.x]])$Group))
}

### Merge the four groups ###
# Genes kept in all four groups (each PNA vs vehicle run filtered low counts on its own)
common.genes = Reduce(intersect, lapply(dds.list, rownames))
print(paste("Genes in all four groups:", length(common.genes)))

cts = do.call(cbind, lapply(group.keys, function(key.x) counts(dds.list[[key.x]])[common.genes, , drop = FALSE]))

coldata = bind_rows(lapply(group.keys, function(key.x) {
  cd.x = as.data.frame(colData(dds.list[[key.x]]))
  data.frame(Sample_ID = colnames(dds.list[[key.x]]),
             Genotype = sub("_.*$", "", key.x),
             Tissue = sub("^.*_", "", key.x),
             Group = as.character(cd.x$Group),
             Mouse_ID = if ("Mouse_ID" %in% colnames(cd.x)) as.character(cd.x$Mouse_ID) else NA_character_,
             Dam_ID = if ("Dam_ID" %in% colnames(cd.x)) as.character(cd.x$Dam_ID) else NA_character_,
             stringsAsFactors = FALSE)
}))

# Sanity checks: Group matches the genotype of the run, Group levels are known, sample IDs unique
if (!all(sub("_.*$", "", coldata$Group) == coldata$Genotype)) {
  stop("Group labels do not match the genotype of their run - check the colData of the saved dds")
}
if (!all(coldata$Group %in% Group.order)) {
  stop(paste0("Unexpected Group levels: ", paste(setdiff(unique(coldata$Group), Group.order), collapse = ", ")))
}
if (anyDuplicated(coldata$Sample_ID)) {
  # Same sample name in ovary and uterus: made unique with the tissue
  message("Duplicate Sample_IDs across tissues - prefixing with the tissue name")
  coldata$Sample_ID = paste0(coldata$Tissue, "_", coldata$Sample_ID)
}
colnames(cts) = coldata$Sample_ID
rownames(coldata) = coldata$Sample_ID

if (length(remove.samples) > 0) {
  message("REMOVING SELECTED SAMPLES FROM COLDATA AND CTS: ", paste(remove.samples, collapse = ", "))
  coldata = coldata[!coldata$Sample_ID %in% remove.samples, ]
}

## SAMPLE ORDERING & FACTORS

# Sample order: tissue, group (as in the figure), litter, mouse
Tissue_Group.order = paste0(rep(Tissue.order, each = length(Group.order)), "_", rep(Group.order, times = length(Tissue.order)))
coldata$Tissue = factor(coldata$Tissue, levels = Tissue.order)
coldata$Genotype = factor(coldata$Genotype, levels = c("WT", "KO"))
coldata$Group = factor(coldata$Group, levels = Group.order)
coldata$Treatment = factor(ifelse(grepl("_veh$", coldata$Group), "veh", "PNA"), levels = c("veh", "PNA"))
coldata$Tissue_Group = factor(paste0(coldata$Tissue, "_", coldata$Group), levels = Tissue_Group.order)
coldata = coldata[order(coldata$Tissue_Group, coldata$Dam_ID, coldata$Mouse_ID), ]
cts = cts[, rownames(coldata), drop = FALSE]

if (all(rownames(coldata) == colnames(cts))) {
  message("Coldata and cts match")
} else {
  stop("Coldata and cts are NOT matching")
}
message("Samples per group:")
print(table(coldata$Tissue_Group))

sample.order = coldata$Sample_ID
gap.groups = cumsum(table(coldata$Tissue_Group))
gap.groups = unname(gap.groups[-length(gap.groups)]) # Heatmap gaps between the 8 groups
write.xlsx(coldata, file = paste0(QC.dir, "Samples_used_AllGroups.xlsx"), overwrite = TRUE)

## DESEQ2 OBJECT AND TRANSFORMATION

# ~ Tissue_Group (8 levels) is only used for the dispersion trend of vst(blind = FALSE); no test is run
dds = DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = ~ Tissue_Group)
dds = estimateSizeFactors(dds)

if (trans.method == "vst") {
  dds.trans = vst(dds, blind = FALSE)
} else if (trans.method == "log2") {
  dds.trans = normTransform(dds)
} else {
  stop("trans.method must be 'vst' or 'log2'")
}

saveRDS(dds, file = paste0(QC.dir, "dds_AllGroups.rds"))
saveRDS(dds.trans, file = paste0(QC.dir, "dds.trans_AllGroups_", trans.method, ".rds"))

# DESeq2 normalised counts (counts / size factors), all genes, one column per sample
norm.counts = counts(dds, normalized = TRUE)
norm.counts.df = data.frame(GeneName = rownames(norm.counts), norm.counts, check.names = FALSE)
write.xlsx(norm.counts.df, file = paste0(QC.dir, "Normalised_counts_AllGroups.xlsx"), overwrite = TRUE)

## PCA - ALL GROUPS

for (ntop.x in PCA.ntop.vec) {
  PCA.data = plotPCA(dds.trans, intgroup = "Tissue_Group", returnData = TRUE, ntop = ntop.x)
  percentVar = round(100 * attr(PCA.data, "percentVar"))
  PCA.plots = Plot.PCA(PCA.x = PCA.data,
                       set.group = "Tissue_Group",
                       percent.x = percentVar,
                       PCn = ntop.x,
                       trans.x = trans.method,
                       custom.group.col.vec = group.color.vec,
                       custom.sample.col.vec = sample.color.vec,
                       custom.shapes = group.shape.vec)
  for (plot.name in names(PCA.plots)) {
    ggsave2(plot = PCA.plots[[plot.name]], filename = paste0(QC.dir, "AllGroups_", plot.name),
            width = 8, height = 6, dpi = 700)
  }
}

## HEATMAPS OF THE GENE PANELS

### Expression used for the heatmaps ###
# Sample level: the transformed matrix, or z-scores within tissue if heatmap.scale.within.tissue = TRUE.
# Do.Heatmap.fun() then z-scores each gene (scale = "row"), which keeps the within-tissue pattern.
heatmap.trans = dds.trans
if (heatmap.scale.within.tissue) {
  assay(heatmap.trans) = Scale.Within_Group(assay(dds.trans), coldata$Tissue)
}

# Group level: mean of the transformed expression per group (8 columns)
group.mean = Compute.Group_Means(trans.x = dds.trans,
                                 group.vec = coldata$Tissue_Group,
                                 group.order = Tissue_Group.order)
mean.tissue.vec = sub("_.*$", "", colnames(group.mean))
if (heatmap.scale.within.tissue) {
  assay(group.mean) = Scale.Within_Group(assay(group.mean), mean.tissue.vec)
}

# Row annotation and labels of the figure-style heatmap
figure.row.anno = data.frame(Tissue = factor(mean.tissue.vec, levels = Tissue.order), row.names = colnames(group.mean))
figure.row.labels = unname(group.labels[sub(paste0("^(", paste(Tissue.order, collapse = "|"), ")_"), "", colnames(group.mean))])

### Plot each panel ###
heatmap.genes.used = list()
for (panel.name in names(heatmap.gene.list)) {

  genes.x = unique(heatmap.gene.list[[panel.name]])
  genes.found = genes.x[genes.x %in% rownames(dds.trans)]
  genes.missing = setdiff(genes.x, genes.found)
  if (length(genes.missing) > 0) {
    message(panel.name, ": not in the merged data (filtered or other symbol): ", paste(genes.missing, collapse = ", "))
  }

  # Genes with no variation give NaN after row scaling in pheatmap
  gene.sd = apply(assay(heatmap.trans)[genes.found, , drop = FALSE], 1, sd)
  genes.found = genes.found[gene.sd > 0]

  print(paste0(panel.name, ": ", length(genes.found), " of ", length(genes.x), " genes plotted"))
  heatmap.genes.used[[panel.name]] = data.frame(GeneName = genes.x, Plotted = genes.x %in% genes.found)
  if (length(genes.found) < 2) {
    message(panel.name, ": fewer than 2 genes - skipped")
    next
  }

  # Every sample, ordered tissue -> group -> litter, gaps between the 8 groups
  if (heatmap.samples) {
    Do.Heatmap.fun(trans.df = heatmap.trans,
                   x.name = paste0(panel.name, "_Samples"),
                   selected.genes = genes.found,
                   reorder.col = FALSE,
                   order.samples = sample.order,
                   set_gaps_cols = gap.groups,
                   hierarchical.clustering = FALSE,
                   hierarchical.clustering.rows = heatmap.cluster.rows,
                   height.x = max(5, length(genes.found) * 0.16 + 3),
                   width.x = max(10, length(sample.order) * 0.15 + 3))
  }

  # Mean per group (8 columns), gap between the tissues
  if (heatmap.group.mean) {
    Do.Heatmap.fun(trans.df = group.mean,
                   x.name = paste0(panel.name, "_GroupMean"),
                   selected.genes = genes.found,
                   reorder.col = FALSE,
                   order.samples = Tissue_Group.order,
                   set_gaps_cols = length(Group.order),
                   hierarchical.clustering = FALSE,
                   hierarchical.clustering.rows = heatmap.cluster.rows,
                   height.x = max(5, length(genes.found) * 0.16 + 3),
                   width.x = 6)
  }

  # Same group means laid out like the figure: groups as rows, genes as columns
  if (heatmap.figure.style) {
    Plot.Group_Mean.Heatmap(mean.x = group.mean,
                            gene.vec = genes.found,
                            x.name = panel.name,
                            row.labels = figure.row.labels,
                            row.annotation = figure.row.anno,
                            annotation.colors = list(Tissue = tissue.color.vec),
                            gaps.row = length(Group.order),
                            already.scaled = heatmap.scale.within.tissue,
                            heat.colors = heatmap.colors,
                            scale.limit = heatmap.scale.limit,
                            out.dir = DEG.dir)
  }
}

### Tables: group means and genes plotted per panel ###
wb.panels = openxlsx::createWorkbook()
for (panel.name in names(heatmap.gene.list)) {
  genes.x = heatmap.genes.used[[panel.name]]$GeneName[heatmap.genes.used[[panel.name]]$Plotted]
  if (length(genes.x) == 0) next
  mean.df = data.frame(GeneName = genes.x, assay(group.mean)[genes.x, , drop = FALSE], check.names = FALSE)
  Add.Styled.Sheet(wb.panels, paste0(panel.name, "_mean"), mean.df)
  Add.Styled.Sheet(wb.panels, paste0(panel.name, "_genes"), heatmap.genes.used[[panel.name]])
}
openxlsx::saveWorkbook(wb.panels, file = paste0(DEG.dir, "Heatmap_panels_GroupMean_", trans.method, ".xlsx"),
                       overwrite = TRUE)

###### THE END #####
