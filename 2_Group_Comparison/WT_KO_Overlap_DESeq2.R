# WT_KO_Overlap_DESeq2.R
# WT vs KO overlap of the PNA (vs vehicle) response in one tissue: overlap classes and tests,
# genotype x PNA interaction model, threshold-free concordance, GO BP of the WT-specific,
# overlapping and KO-specific genes. Run once per tissue (Tissue below); once both tissues are run
# in the same R session, the cross-tissue section at the end runs as well.

# Packages
library("DESeq2")
library("ashr")
library("pheatmap")
library("RColorBrewer")
library("ggplot2")
library("cowplot")
library("ggrepel")
library("ggvenn")
library("org.Mm.eg.db")
library("clusterProfiler")
library("enrichplot")
library("openxlsx")
library("dplyr")
library("tibble")
library("ggbeeswarm")

# Source B-less PMOS tools
source("../bin/B-less_PMOS_tools.R")

######### Tissue selection ##########
Tissue = "Uterus" # "Ovary" or "Uterus"
if (!Tissue %in% c("Ovary", "Uterus")) stop("Tissue must be 'Ovary' or 'Uterus'.")

######### Input paths ##########
# Folder with the Output_<Genotype>_<Tissue>_... folders of the PNA vs vehicle pipeline
# (the dds_<Genotype>_<Tissue>.rds of the most recent run of each group is used)
pipeline.root = "../1_Single_Group"
use.session.results = TRUE # Use analysis.results if the PNA vs vehicle pipeline ran in this R session
# Optional: full path to the dds .rds of a genotype (overrides the search)
dds.path.override = list(WT = NULL, KO = NULL)

######### Variable section ##########

# Genotypes and contrasts (PNA vs vehicle)
genotypes = c(WT = "WT", KO = "KO")
group.keys = c(WT = paste0("WT_", Tissue), KO = paste0("KO_", Tissue))
contrast.def = list(WT = c("Group", "WT_PNA", "WT_PNA_veh"),
    KO = c("Group", "KO_PNA", "KO_PNA_veh"))

# Statistical thresholds (the same as the PNA vs vehicle pipeline)
p.value.cutoff = 0.05
p.adj.cutoff = 0.05
log2FC.cutoff = 0.5
padj.value.GO = 0.05 # Default enrichGO cut-off
q.value.GO = 0.2 # Default enrichGO q-value cut-off
gene_count.GO = 2
do.lfc.shrink = TRUE

# Gene ID conversion
Ensembl.species = "Mouse"

# Interaction model (genotype x PNA)
Run.Interaction = TRUE
Interaction.p.type = "padj" # "padj" or "pvalue", the p-value that flags interaction support
n.top.interaction = 12 # Genes in the interaction line plot
n.heatmap.interaction = 50 # Genes in the interaction heatmap

# Concordance
Run.RRHO = TRUE # Needs RRHO2: devtools::install_github("RRHO2/RRHO2")

# Enrichment
Enrichment.levels = c("FDR", "Pval")
universe.all = TRUE # TRUE: whole annotation database as universe; FALSE: genes tested in both genotypes

# GO BP of the WT-specific, overlapping and KO-specific genes
GO.specific.require.interaction = FALSE # TRUE: the specific sets need a significant genotype x PNA interaction
GO.number.terms = 15 # Terms shown per GO plot
GO.compare.terms.per.set = 10 # Terms per set in the cross-set dotplot and heatmap

# PCA of WT and KO together
PCA.ntop.vec = c(1000, 500) # Number of most variable genes

# Overlap sets (GO BP): overlap category and the genotype whose log2FC is used.
# Overlap = DEG in both genotypes; Up/Down follows the WT log2FC and the Category column flags
# discordant genes. WT_specific / KO_specific = DEG in one genotype, tested but not DEG in the other.
GO.set.def = list(WT_specific = list(category = "WT_only", lfc = "WT"),
    Overlap = list(category = c("Shared_concordant", "Shared_discordant"), lfc = "WT"),
    KO_specific = list(category = "KO_only", lfc = "KO"))

# Selected GO BP terms per overlap set (Selected_GO.docx): Overlap = "Shared" in the docx,
# WT_specific = "WT only", KO_specific = "KO only"
Selected.GO.level = "FDR" # "FDR" or "Pval", the GO BP result the terms are taken from
Selected.GO.ids = list(Ovary = list(Overlap = c("GO:0031589", "GO:0007015", "GO:0030198", "GO:0038084", "GO:0042692",
            "GO:0048193", "GO:0045765", "GO:0007411", "GO:0070372", "GO:0008406"),
        WT_specific = c("GO:0051169", "GO:0008406", "GO:0051028", "GO:0006909", "GO:1902903",
            "GO:0016055", "GO:0002064", "GO:0031669", "GO:0045930", "GO:1903532"),
        KO_specific = c("GO:0048144", "GO:0006401", "GO:0048771", "GO:0001959", "GO:0042116",
            "GO:0006417", "GO:0042060", "GO:2001233", "GO:0030111", "GO:0150076")),
    Uterus = list(Overlap = c("GO:0031589", "GO:0030198", "GO:0048675", "GO:0007369", "GO:0048659",
            "GO:0008406", "GO:0043534", "GO:0016055", "GO:0070371", "GO:0030509"),
        WT_specific = c("GO:0140236", "GO:0060294", "GO:0001578", "GO:0060271", "GO:0022411",
            "GO:0072594", "GO:0048193", "GO:0038084", "GO:0032984", "GO:0006888"),
        KO_specific = c("GO:0032355", "GO:0050798", "GO:0001906", "GO:0046651")))

# Colours (blue = WT, red = KO, purple = overlap; light = vehicle, dark = PNA)
group.color.vec = c(WT_PNA_veh = "#72ABDE", WT_PNA = "#45579A",
    KO_PNA_veh = "#CF9A7E", KO_PNA = "#B83D21")
group.shape.vec = c(WT_PNA_veh = 16, WT_PNA = 15,
    KO_PNA_veh = 18, KO_PNA = 17) # Same shapes as the PNA vs vehicle pipeline
sample.color.vec = c("#7FC97F", "#BEAED4", "#FDC086", "#FFFF99",
    "#386CB0", "#F0027F", "#BF5B17", "#666666")
genotype.color.vec = c(WT = "#45579A", KO = "#B83D21")
direction.color.vec = c(WT_up = "#45579A", WT_down = "#72ABDE", KO_up = "#B83D21", KO_down = "#CF9A7E")
GO.set.color.vec = c(WT_specific = "#45579A", Overlap = "#6A3D9A", KO_specific = "#B83D21")
selected.GO.color.list = list(Overlap = c(up = "#6A3D9A", down = "#CAB2D6"), # Up / down bars of the selected GO plots
    WT_specific = c(up = "#45579A", down = "#72ABDE"),
    KO_specific = c(up = "#B83D21", down = "#CF9A7E"))
category.color.vec = c(Shared_concordant = "#6A3D9A",
    Shared_discordant = "#FF8C00",
    WT_only = "#45579A",
    KO_only = "#B83D21",
    WT_only_not_tested_in_KO = "#A6BDDB",
    KO_only_not_tested_in_WT = "#FCBBA1",
    Not_DE = "grey85")

# Run identifier
run.metrics = paste0(format(Sys.Date(), "%y%m%d"),
                     "_WT_KO_Overlap_", Tissue,
                     "_AdjP_", p.adj.cutoff,
                     "_Pval_", p.value.cutoff,
                     "_Log2FC_", log2FC.cutoff)
run.metrics

########## END OF VARIABLE SETTING ##########

# Output folders
base.dir = paste0("Output_", run.metrics, "/")
QC.dir = Make.dir(paste0(base.dir, "1_QC"))
DEG.dir = Make.dir(paste0(base.dir, "2_Overlap_DEG"))
GO.dir = Make.dir(paste0(base.dir, "3_GO"))
Interaction.dir = Make.dir(paste0(base.dir, "4_Interaction"))
Concordance.dir = Make.dir(paste0(base.dir, "5_Concordance"))
print(paste("Output root:", base.dir))

## DATA LOADING

### Fitted dds of WT and KO ###
dds.list = lapply(genotypes, function(genotype.x) {
  Load.Group_DDS(group.key = group.keys[[genotype.x]],
                 path.override = dds.path.override[[genotype.x]],
                 use.session = use.session.results,
                 root = pipeline.root)
})

for (genotype.x in genotypes) {
  group.levels.x = levels(colData(dds.list[[genotype.x]])$Group)
  if (!all(contrast.def[[genotype.x]][2:3] %in% group.levels.x)) {
    stop(paste0(genotype.x, ": Group levels are ", paste(group.levels.x, collapse = ", "),
                " - expected ", paste(contrast.def[[genotype.x]][2:3], collapse = " / ")))
  }
  message(group.keys[[genotype.x]], ": ", ncol(dds.list[[genotype.x]]), " samples, ", nrow(dds.list[[genotype.x]]), " genes")
  print(table(colData(dds.list[[genotype.x]])$Group))
}

sample.sheet = bind_rows(lapply(genotypes, function(genotype.x) {
  cd.x = as.data.frame(colData(dds.list[[genotype.x]]))
  data.frame(Genotype = genotype.x, Sample_ID = colnames(dds.list[[genotype.x]]),
             Group = as.character(cd.x$Group),
             Mouse_ID = if ("Mouse_ID" %in% colnames(cd.x)) as.character(cd.x$Mouse_ID) else NA,
             Dam_ID = if ("Dam_ID" %in% colnames(cd.x)) as.character(cd.x$Dam_ID) else NA)
}))
write.xlsx(sample.sheet, file = paste0(QC.dir, "Samples_used.xlsx"), overwrite = TRUE)

## PNA VS VEHICLE RESULTS PER GENOTYPE

# The same functions as the PNA vs vehicle pipeline, so the numbers are identical
res.raw = list()
res.use = list()
DEG.tables = list()

for (genotype.x in genotypes) {
  comp.name = paste0(Tissue, "_", genotype.x, "_PNA_vs_veh")
  res.list.raw_shrunk = DESeq2.results.extractor(dds.x = dds.list[[genotype.x]],
                                                 contrast.list.x = setNames(list(contrast.def[[genotype.x]]), comp.name),
                                                 shrink.x = "ashr",
                                                 out.dir = QC.dir)
  res.raw[[genotype.x]] = res.list.raw_shrunk$raw[[1]]
  res.use[[genotype.x]] = if (do.lfc.shrink) res.list.raw_shrunk$shrunk[[1]] else res.list.raw_shrunk$raw[[1]]

  DEG.tables[[genotype.x]] = Output.DEG.tables(x = res.use[[genotype.x]], x.name = comp.name)
  message(comp.name, " - FDR DEGs: ", nrow(DEG.tables[[genotype.x]]$AdjP_Significant),
          " | Pval DEGs: ", nrow(DEG.tables[[genotype.x]]$Pval_Significant))
}

### Master table: both genotypes side by side ###
keep.cols = c("GeneName", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")
merged.df = merge(DEG.tables$WT$All[, intersect(keep.cols, colnames(DEG.tables$WT$All))],
                  DEG.tables$KO$All[, intersect(keep.cols, colnames(DEG.tables$KO$All))],
                  by = "GeneName", all = TRUE, suffixes = c("_WT", "_KO"))
# Unshrunk log2FC, used for the response-retention slopes
merged.df$LFC_raw_WT = res.raw$WT$log2FoldChange[match(merged.df$GeneName, rownames(res.raw$WT))]
merged.df$LFC_raw_KO = res.raw$KO$log2FoldChange[match(merged.df$GeneName, rownames(res.raw$KO))]

## ENRICHMENT UNIVERSE AND COMMON TESTED GENES

# common.genes = genes tested (non-NA p-value) in BOTH genotypes: the background of the overlap
# tests, the log2FC scatter, RRHO2 and the cross-tissue tests
tested.WT = merged.df$GeneName[!is.na(merged.df$pvalue_WT)]
tested.KO = merged.df$GeneName[!is.na(merged.df$pvalue_KO)]
common.genes = intersect(tested.WT, tested.KO)
message("Genes tested - WT: ", length(tested.WT), " | KO: ", length(tested.KO), " | both: ", length(common.genes))

# universe.all = TRUE: the whole annotation database is the universe (NULL)
if (universe.all) {
  universe.symbols = NULL
  message("Enrichment universe: whole annotation database (universe.all = TRUE)")
} else {
  universe.symbols = common.genes
  message("Enrichment universe: ", length(universe.symbols), " genes tested in both genotypes")
}

## GENOTYPE X PNA INTERACTION MODEL

# WT and KO counts of this tissue combined, design ~ Genotype + Treatment + Genotype:Treatment.
dds.int = NULL
res.int.raw = NULL
int.tables = NULL

if (Run.Interaction) {
  dds.int = Build.Interaction_DDS(dds.WT = dds.list$WT, dds.KO = dds.list$KO, group.levels = names(group.color.vec))
  int.name = grep("^Genotype.*Treatment", resultsNames(dds.int), value = TRUE)
  message("Interaction coefficient: ", int.name)
  saveRDS(dds.int, file = paste0(Interaction.dir, "dds_Interaction_", Tissue, ".rds"))

  res.int.raw = results(dds.int, name = int.name)
  res.int.shrunk = lfcShrink(dds.int, coef = int.name, res = res.int.raw, type = "ashr")
  res.int.use = if (do.lfc.shrink) res.int.shrunk else res.int.raw

  # Sanity check: PNA effect of the pooled model vs the separate per-genotype models
  pooled.res = list(WT = results(dds.int, name = "Treatment_PNA_vs_veh"),
      KO = results(dds.int, contrast = list(c("Treatment_PNA_vs_veh", int.name))))
  for (genotype.x in genotypes) {
    common.x = intersect(rownames(pooled.res[[genotype.x]]), rownames(res.raw[[genotype.x]]))
    message(genotype.x, " PNA effect, pooled vs separate model - Spearman rho = ",
            round(cor(pooled.res[[genotype.x]][common.x, "log2FoldChange"], res.raw[[genotype.x]][common.x, "log2FoldChange"],
                      method = "spearman", use = "complete.obs"), 3))
  }

  # Interaction tables (written to 2_Overlap_DEG/ with the other DEG tables)
  int.tables = Output.DEG.tables(x = res.int.use, x.name = paste0(Tissue, "_Interaction_KOvsWT_PNAresponse"))
  message("Interaction - FDR genes: ", nrow(int.tables$AdjP_Significant), " | Pval genes: ", nrow(int.tables$Pval_Significant))

  int.idx = match(merged.df$GeneName, int.tables$All$GeneName)
  merged.df$log2FoldChange_Interaction = int.tables$All$log2FoldChange[int.idx]
  merged.df$pvalue_Interaction = int.tables$All$pvalue[int.idx]
  merged.df$padj_Interaction = int.tables$All$padj[int.idx]

  int.p = merged.df[[paste0(Interaction.p.type, "_Interaction")]]
  int.cutoff = if (Interaction.p.type == "padj") p.adj.cutoff else p.value.cutoff
  merged.df$Interaction_sig = !is.na(int.p) & int.p < int.cutoff

  ### Interaction figures ###
  # FDR interaction genes, or the p-value genes when fewer than 2 pass FDR
  int.genes = if (nrow(int.tables$AdjP_Significant) >= 2) int.tables$AdjP_Significant else int.tables$Pval_Significant
  int.genes = int.genes$GeneName[order(int.genes$pvalue)]

  if (length(int.genes) >= 2) {
    Plot.Interaction.Heatmap(dds.int = dds.int, gene.vec = head(int.genes, n.heatmap.interaction),
                             genotype.color.vec = genotype.color.vec, x.name = Tissue, out.dir = Interaction.dir)
    Plot.Interaction.Lines(dds.int = dds.int, gene.vec = head(int.genes, n.top.interaction),
                           genotype.color.vec = genotype.color.vec, x.name = Tissue, out.dir = Interaction.dir)

    # Four-group boxplots
    plots.int.box = boxplotCounts.gene(dds.x = dds.int,
        gene.vec = head(int.genes, n.top.interaction),
        group.x = "Group",
        group.color.vec = group.color.vec,
        group.level.order = names(group.color.vec))
    for (plot.name in names(plots.int.box)) {
      ggsave2(plot = plots.int.box[[plot.name]], filename = paste0(Interaction.dir, "Interaction_", plot.name),
              width = 5, height = 5, dpi = 700)
    }
  } else {
    message("Fewer than 2 interaction genes - interaction plots skipped")
  }
}

## PCA - WT AND KO COMBINED

# VST of the combined counts (genes kept in both genotypes). WT and KO were sequenced in separate
# runs, so a WT/KO split is genotype AND run; vehicle vs PNA within a genotype is comparable.
dds.comb = if (!is.null(dds.int)) dds.int else Build.Interaction_DDS(dds.WT = dds.list$WT, dds.KO = dds.list$KO,
    group.levels = names(group.color.vec), fit.model = FALSE)
dds.comb.trans = vst(dds.comb, blind = FALSE)

for (ntop.x in PCA.ntop.vec) {
  PCA.data = plotPCA(dds.comb.trans, intgroup = "Group", returnData = TRUE, ntop = ntop.x)
  percentVar = round(100 * attr(PCA.data, "percentVar"))
  PCA.plots = Plot.PCA(PCA.x = PCA.data,
                       percent.x = percentVar,
                       PCn = ntop.x,
                       trans.x = "vst",
                       custom.group.col.vec = group.color.vec,
                       custom.sample.col.vec = sample.color.vec,
                       custom.shapes = group.shape.vec)
  for (plot.name in names(PCA.plots)) {
    ggsave2(plot = PCA.plots[[plot.name]], filename = paste0(QC.dir, Tissue, "_WT_KO_", plot.name),
            width = 7, height = 6, dpi = 700)
  }

  # The labelled variant (Alt_3) with Dam_ID as label
  if ("Dam_ID" %in% colnames(colData(dds.comb.trans))) {
    PCA.data.dam = PCA.data
    PCA.data.dam$name = as.character(colData(dds.comb.trans)[rownames(PCA.data.dam), "Dam_ID"])
    PCA.plots.dam = Plot.PCA(PCA.x = PCA.data.dam,
                             percent.x = percentVar,
                             PCn = ntop.x,
                             trans.x = "vst",
                             custom.group.col.vec = group.color.vec,
                             custom.sample.col.vec = sample.color.vec,
                             custom.shapes = group.shape.vec)
    labelled.plot.name = grep("Alt_3", names(PCA.plots.dam), value = TRUE)
    ggsave2(plot = PCA.plots.dam[[labelled.plot.name]],
            filename = paste0(QC.dir, Tissue, "_WT_KO_DamID_", labelled.plot.name),
            width = 7, height = 6, dpi = 700)
  }
}

## OVERLAP CLASSIFICATION

for (level.x in c("FDR", "Pval")) {
  merged.df[[paste0("Category_", level.x)]] = Classify.Overlap(merged.df = merged.df, level = level.x)
  # Genotype-dependent: specific or discordant AND a significant interaction
  if (Run.Interaction) {
    merged.df[[paste0("Genotype_dependent_", level.x)]] = merged.df[[paste0("Category_", level.x)]] %in%
      c("WT_only", "KO_only", "Shared_discordant") & merged.df$Interaction_sig
  }
  message("Overlap categories (", level.x, "):")
  print(table(merged.df[[paste0("Category_", level.x)]]))
}

### Venn diagrams ###
venn.res = setNames(list(res.use$WT, res.use$KO), c(paste0(Tissue, "_WT"), paste0(Tissue, "_KO")))
for (use.adj in c(TRUE, FALSE)) {
  Create.DEG.Venn(res.list = venn.res,
                  comparison.names = names(venn.res),
                  p.threshold = if (use.adj) p.adj.cutoff else p.value.cutoff,
                  log2FC.threshold = log2FC.cutoff,
                  use.padj = use.adj,
                  output.name = paste0(Tissue, "_Venn_WT_vs_KO"),
                  output.dir.x = DEG.dir,
                  Venn.color = unname(genotype.color.vec))
}

### Directional Venn (WT up/down x KO up/down) ###
for (level.x in c("FDR", "Pval")) {
  dir.sets = list(WT_up = Get.Genotype_DEGs(DEG.tables, level.x, "WT", "Up"),
      WT_down = Get.Genotype_DEGs(DEG.tables, level.x, "WT", "Down"),
      KO_up = Get.Genotype_DEGs(DEG.tables, level.x, "KO", "Up"),
      KO_down = Get.Genotype_DEGs(DEG.tables, level.x, "KO", "Down"))
  if (sum(lengths(dir.sets)) == 0) next
  p.dir = ggvenn(dir.sets, fill_color = unname(direction.color.vec[names(dir.sets)]), stroke_size = 0.5,
                 set_name_size = 3.5, text_size = 3, show_percentage = FALSE) +
    labs(title = paste0(Tissue, " - directional overlap (", level.x, ", |log2FC| > ", log2FC.cutoff, ")")) +
    theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
  ggsave2(plot = p.dir, filename = paste0(DEG.dir, Tissue, "_Venn_Directional_", level.x, ".pdf"),
          width = 7, height = 6, dpi = 700)
}

## OVERLAP SIGNIFICANCE

# One-sided Fisher test on common.genes (tested in both genotypes), not the enrichment universe
overlap.pairs = list(All = c("All", "All"), Up_Up = c("Up", "Up"), Down_Down = c("Down", "Down"),
    WTup_KOdown = c("Up", "Down"), WTdown_KOup = c("Down", "Up")) # WT direction, KO direction
overlap.stats = bind_rows(lapply(c("FDR", "Pval"), function(level.x) {
  bind_rows(lapply(names(overlap.pairs), function(pair.x) {
    Test.Overlap(genes.A = Get.Genotype_DEGs(DEG.tables, level.x, "WT", overlap.pairs[[pair.x]][1]),
                 genes.B = Get.Genotype_DEGs(DEG.tables, level.x, "KO", overlap.pairs[[pair.x]][2]),
                 universe.x = common.genes, level = level.x, set.label = pair.x)
  }))
}))
print(overlap.stats)

## THRESHOLD-FREE CONCORDANCE

### log2FC scatter of every common gene ###
Plot.LFC_Concordance(common.df = merged.df[merged.df$GeneName %in% common.genes, ],
                     category.color.vec = category.color.vec, x.name = Tissue, out.dir = Concordance.dir)

### Shared-DEG scatter ###
shared.scatter = list()
for (p.type in c("padj", "pvalue")) {
  shared.scatter[[p.type]] = Plot.Shared.DEG.Scatter(df.A = res.use$WT, df.B = res.use$KO,
      name.A = paste0(Tissue, "_WT"), name.B = paste0(Tissue, "_KO"),
      p.col = p.type, lfc.label.x = "log2FC (PNA/veh)",
      label.top.n = 30, out.dir.x = Concordance.dir)
}

### Response retention ###
retention.stats = bind_rows(lapply(c("FDR", "Pval"), function(level.x) {
  bind_rows(Compute.Response_Retention(merged.df, level.x, ref = "WT", other = "KO"),
            Compute.Response_Retention(merged.df, level.x, ref = "KO", other = "WT"))
}))
print(retention.stats)

### RRHO2 rank-rank overlap ###
if (Run.RRHO) {
  Do.RRHO_Overlap(res.A = res.raw$WT, res.B = res.raw$KO, gene.universe = common.genes,
                  labels.x = c(paste0(Tissue, "_WT"), paste0(Tissue, "_KO")),
                  file.x = paste0(Concordance.dir, "RRHO2_WT_vs_KO_", Tissue, ".pdf"))
}

## MASTER WORKBOOK

merged.df = merged.df[order(merged.df$Category_FDR == "Not_DE", merged.df$padj_WT), ]
wb.master = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.master, "All_genes_WT_KO", merged.df)
Add.Styled.Sheet(wb.master, "Overlap_tests", overlap.stats)
Add.Styled.Sheet(wb.master, "Response_retention", retention.stats)
for (level.x in c("FDR", "Pval")) {
  for (category.x in setdiff(names(category.color.vec), "Not_DE")) {
    Add.Styled.Sheet(wb.master, paste0(level.x, "_", category.x),
                     merged.df[merged.df[[paste0("Category_", level.x)]] == category.x, ])
  }
  if (Run.Interaction) {
    Add.Styled.Sheet(wb.master, paste0(level.x, "_Genotype_dependent"),
                     merged.df[merged.df[[paste0("Genotype_dependent_", level.x)]], ])
  }
}
openxlsx::saveWorkbook(wb.master, file = paste0(DEG.dir, Tissue, "_DEG_overlap_WT_vs_KO.xlsx"), overwrite = TRUE)

## GO BP OF THE WT-SPECIFIC, OVERLAPPING AND KO-SPECIFIC GENES

if (GO.specific.require.interaction && !Run.Interaction) {
  stop("GO.specific.require.interaction = TRUE needs Run.Interaction = TRUE")
}

GO.dir.main = GO.dir
GO.compare.dir = Make.dir(paste0(GO.dir.main, "Comparison"))
GO.set.results = list()
GO.set.genes = list()
GO.set.terms = list()
GO.set.summary = list()

for (level.x in Enrichment.levels) {
  for (set.name in names(GO.set.def)) {

    set.df = Make.Overlap_Set(merged.df = merged.df, level = level.x,
                              category.x = GO.set.def[[set.name]]$category,
                              lfc.genotype = GO.set.def[[set.name]]$lfc,
                              require.interaction = GO.specific.require.interaction && set.name != "Overlap")
    tag = paste0(level.x, "_", Tissue, "_", set.name)
    GO.set.genes[[tag]] = set.df

    # Do.GO_enrichment() writes to GO.dir: one folder per set
    GO.dir = Make.dir(paste0(GO.dir.main, level.x, "_", set.name))
    write.xlsx(set.df, file = paste0(GO.dir, "Genes_", tag, ".xlsx"), overwrite = TRUE)

    n.up = sum(set.df$regulation == "Upregulated")
    n.down = sum(set.df$regulation == "Downregulated")
    message("GO ", tag, ": ", nrow(set.df), " genes (", n.up, " up / ", n.down, " down)")

    GO.res = NULL
    if (nrow(set.df) >= gene_count.GO) {
      GO.res = Run.Safely(Do.GO_enrichment(DEG.df = set.df,
                                           x.name = tag,
                                           number.GOs = GO.number.terms,
                                           universe.x = universe.symbols,
                                           count.cutoff = gene_count.GO,
                                           split.up_down = TRUE,
                                           custom.gradient.scale = c("#3C5488FF", "white", unname(GO.set.color.vec[set.name]))),
                          paste("GO", tag))
      if (Count.Sig_Terms(GO.res, "All") == 0) {
        Diagnose.GO(gene.vec = set.df$GeneName, x.name = tag, universe.x = universe.symbols, out.dir = GO.dir)
      }
    }
    GO.set.results[[tag]] = GO.res

    # Significant terms (All / Up / Down) for the cross-set comparison
    if (is.list(GO.res)) {
      for (slot.x in intersect(c("All", "Up", "Down"), names(GO.res))) {
        terms.x = GO.res[[slot.x]]@result
        terms.x = terms.x[!is.na(terms.x$p.adjust) & terms.x$p.adjust <= padj.value.GO & terms.x$Count >= gene_count.GO, ]
        if (nrow(terms.x) > 0) {
          GO.set.terms[[paste(tag, slot.x)]] = data.frame(Level = level.x, Set = set.name, Direction = slot.x, terms.x,
                                                          row.names = NULL, check.names = FALSE)
        }
      }
    }

    GO.set.summary[[tag]] = data.frame(Level = level.x, Set = set.name, N_genes = nrow(set.df),
                                       N_up = n.up, N_down = n.down,
                                       GO_All_sig = Count.Sig_Terms(GO.res, "All"),
                                       GO_Up_sig = Count.Sig_Terms(GO.res, "Up"),
                                       GO_Down_sig = Count.Sig_Terms(GO.res, "Down"))
  }
}
GO.dir = GO.dir.main

GO.set.summary.df = bind_rows(GO.set.summary)
GO.set.terms.df = bind_rows(GO.set.terms)
print(GO.set.summary.df)

### Cross-set comparison ###
GO.term.matrix = list()
for (level.x in Enrichment.levels) {
  set.genes.list = lapply(setNames(names(GO.set.def), names(GO.set.def)), function(set.name) {
    GO.set.genes[[paste0(level.x, "_", Tissue, "_", set.name)]]
  })
  terms.level = if (nrow(GO.set.terms.df) > 0) {
    GO.set.terms.df[GO.set.terms.df$Level == level.x & GO.set.terms.df$Direction == "All", , drop = FALSE]
  } else {
    NULL
  }
  GO.term.matrix[[level.x]] = Plot.GO_Set.Comparison(set.genes.list = set.genes.list,
      terms.df = terms.level,
      set.color.vec = GO.set.color.vec,
      x.name = paste0(level.x, "_", Tissue),
      universe.x = universe.symbols,
      number.terms = GO.compare.terms.per.set,
      out.dir = GO.compare.dir)
}

# Combined GO workbook
wb.GO = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.GO, "Summary", GO.set.summary.df)
Add.Styled.Sheet(wb.GO, "All_significant_terms", GO.set.terms.df)
for (level.x in names(GO.term.matrix)) {
  Add.Styled.Sheet(wb.GO, paste0("Term_x_Set_", level.x), GO.term.matrix[[level.x]])
}
for (tag in names(GO.set.genes)) {
  Add.Styled.Sheet(wb.GO, paste0("Genes_", sub(paste0("_", Tissue), "", tag)), GO.set.genes[[tag]])
}
openxlsx::saveWorkbook(wb.GO, file = paste0(GO.compare.dir, "GO_BP_WTspecific_Overlap_KOspecific_", Tissue, ".xlsx"),
                       overwrite = TRUE)

### Selected GO terms (Selected_GO.docx) ###
# GO IDs per overlap set, plotted from the GO BP result of that set (no re-run). GO IDs that are
# not in the result are listed in the console and the "Not_in_results" sheet.
if (!Selected.GO.level %in% Enrichment.levels) {
  stop(paste0("Selected.GO.level must be one of Enrichment.levels: ", paste(Enrichment.levels, collapse = ", ")))
}

Selected.GO.dir = Make.dir(paste0(GO.dir.main, "Selected_GO"))
Selected.GO.results = list()
for (set.name in names(Selected.GO.ids[[Tissue]])) {
  tag = paste0(Selected.GO.level, "_", Tissue, "_", set.name)
  GO.res = GO.set.results[[tag]]
  if (!is.list(GO.res) || is.null(GO.res[["All"]])) {
    message("Selected GO plot skipped - no GO BP result for ", tag)
    next
  }
  Selected.GO.results[[tag]] = Plot.CuratedEnrichment(enrich.obj = GO.res[["All"]],
                                                      DEG.df.x = GO.set.genes[[tag]],
                                                      select.terms = Selected.GO.ids[[Tissue]][[set.name]],
                                                      x.name = tag,
                                                      prefix = "GO_BP_Selected",
                                                      out.dir = Selected.GO.dir,
                                                      number.show = length(Selected.GO.ids[[Tissue]][[set.name]]),
                                                      up.col = unname(selected.GO.color.list[[set.name]]["up"]),
                                                      down.col = unname(selected.GO.color.list[[set.name]]["down"]))
}

## STORE THE RESULTS OF THIS TISSUE

if (!exists("overlap.results")) overlap.results = list()
overlap.results[[Tissue]] = list(merged.df = merged.df,
    common.genes = common.genes,
    overlap.stats = overlap.stats,
    retention.stats = retention.stats,
    res.int.raw = res.int.raw,
    int.tables = int.tables,
    GO.set.summary = GO.set.summary.df,
    GO.set.terms = GO.set.terms.df,
    Selected.GO = Selected.GO.results)

## CROSS-TISSUE OVERLAP

# Runs once both tissues are in overlap.results: overlap of each overlap class between ovary and
# uterus, on the genes tested in both genotypes in BOTH tissues
if (all(c("Ovary", "Uterus") %in% names(overlap.results))) {

  cross.dir = Make.dir(paste0("Output_", format(Sys.Date(), "%y%m%d"), "_WT_KO_Overlap_CrossTissue"))
  cross.universe = intersect(overlap.results$Ovary$common.genes, overlap.results$Uterus$common.genes)

  # Genes of one class in one tissue (the column is missing when the interaction model was not run)
  get.class.genes = function(tissue.x, col.x, value.x) {
    merged.x = overlap.results[[tissue.x]]$merged.df
    if (!col.x %in% colnames(merged.x)) return(character(0))
    merged.x$GeneName[merged.x[[col.x]] %in% value.x]
  }

  cross.tests = list()
  for (level.x in c("FDR", "Pval")) {
    class.def = list(Shared_concordant = list(col = paste0("Category_", level.x), value = "Shared_concordant"),
        WT_only = list(col = paste0("Category_", level.x), value = "WT_only"),
        KO_only = list(col = paste0("Category_", level.x), value = "KO_only"),
        Genotype_dependent = list(col = paste0("Genotype_dependent_", level.x), value = TRUE))
    for (class.name in names(class.def)) {
      genes.ovary = get.class.genes("Ovary", class.def[[class.name]]$col, class.def[[class.name]]$value)
      genes.uterus = get.class.genes("Uterus", class.def[[class.name]]$col, class.def[[class.name]]$value)
      test.x = Test.Overlap(genes.A = genes.ovary, genes.B = genes.uterus, universe.x = cross.universe,
                            level = level.x, set.label = class.name, name.A = "Ovary", name.B = "Uterus")
      test.x$Genes = paste(sort(intersect(intersect(genes.ovary, genes.uterus), cross.universe)), collapse = ", ")
      cross.tests[[paste(level.x, class.name)]] = test.x
    }
  }
  cross.df = bind_rows(cross.tests)
  print(cross.df[, setdiff(colnames(cross.df), "Genes")])
  write.xlsx(cross.df, file = paste0(cross.dir, "CrossTissue_overlap_of_overlap_sets.xlsx"), overwrite = TRUE)
  message("Cross-tissue outputs written to ", cross.dir)
} else {
  message("Cross-tissue section waiting - tissues run so far: ", paste(names(overlap.results), collapse = ", "))
}

###### THE END - set Tissue to the other tissue and run again #####
