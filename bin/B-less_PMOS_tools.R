## B-less_PMOS_tools.R
# Functions for the B-less PMOS bulk RNA-seq (DESeq2) pipelines. Every pipeline sources this file.
# Globals from the driver: p.value.cutoff, p.adj.cutoff, log2FC.cutoff, padj.value.GO, q.value.GO,
# gene_count.GO, Ensembl.species and the output folders (QC.dir, DEG.dir, GO.dir,
# Interaction.dir, Concordance.dir).

# Packages
library("tximport")
library("readr")
library("DESeq2")
library("SummarizedExperiment")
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
# ComplexHeatmap, circlize and RRHO2 are called with :: where they are needed

## SECTION 0: SHARED UTILITIES

# Directory creation helper
Make.dir = function(path.x) {
  if (!dir.exists(path.x)) {
    dir.create(path.x, recursive = TRUE)
    print(paste0("Created directory: ", path.x))
  }
  return(paste0(path.x, "/"))
}

# Styled Excel workbook helper
Add.Styled.Sheet = function(wb.x, sheet.name, data.x) {

  if (is.null(data.x) || nrow(data.x) == 0) {
    print(paste("No data for sheet", sheet.name, "— skipping"))
    return(invisible(wb.x))
  }

  # Truncate sheet name to Excel 31-character limit
  sheet.name = substr(sheet.name, 1, 31)

  addWorksheet(wb.x, sheet.name)
  writeData(wb.x, sheet.name, data.x)

  header.style = createStyle(fontColour = "white",
      fgFill = "#2c5f8a",
      halign = "CENTER",
      fontName = "Arial",
      fontSize = 10,
      textDecoration = "bold",
      border = "Bottom",
      borderColour = "white")

  addStyle(wb.x, sheet.name, header.style,
           rows = 1, cols = 1:ncol(data.x), gridExpand = TRUE)
  setColWidths(wb.x, sheet.name,
               cols = 1:ncol(data.x), widths = "auto")

  return(invisible(wb.x))
}

## SECTION 1: COUNT MATRIX INPUT / PROCESSING

# Build a count matrix from zUMI, Salmon, or a table input
Generate.CTS = function(input.count.matrix = NULL, input.barcode.table = NULL,
                        countsTabMatrix = FALSE, countsSalmonTxi = FALSE, zUMI = FALSE,
                        zUMI.exon_intron = FALSE, tab.seperator = "\t",
                        convert.barcodes = TRUE) {

  n.true = sum(c(countsTabMatrix, countsSalmonTxi, zUMI))
  if (n.true != 1) {
    stop("Exactly one of countsTabMatrix, countsSalmonTxi, or zUMI must be TRUE")
  }

  if (countsTabMatrix && !countsSalmonTxi && !zUMI) {
    print("Input from countsTabMatrix")
    cts = read.table(file = input.count.matrix, sep = tab.seperator, header = TRUE)
    rownames(cts) = cts[, 1]
    cts = cts[, -1]

  } else if (countsSalmonTxi && !zUMI && !countsTabMatrix) {
    print("Input from countsSalmonTxi")
    cts = readRDS(input.count.matrix)

  } else if (zUMI && !countsTabMatrix && !countsSalmonTxi) {
    print("Input from zUMI")
    cts = readRDS(input.count.matrix)
    if (!zUMI.exon_intron) {
      cts = as.matrix(cts$umicount$exon$all)
    } else {
      cts = as.matrix(cts$umicount$inex$all)
    }
  }

  if (convert.barcodes) {
    bc.table = read_tsv(input.barcode.table)
    bc.sample = setNames(bc.table$sample, bc.table$barcode)
    colnames(cts) = bc.sample[colnames(cts)]
    cts = cts[, !is.na(colnames(cts))]
  }

  LibSize.prefiltering = colSums(cts)
  output.list = list("cts" = cts, "LibSize.prefiltering" = LibSize.prefiltering)
  return(output.list)
}

# Merge multiple count matrices into one
Merge.CTS = function(input.count.matrix.list = NULL, input.barcode.table.list = NULL,
                     countsTabMatrix = FALSE, countsSalmonTxi = FALSE, zUMI = FALSE,
                     zUMI.exon_intron = FALSE,
                     keep.Only_Common_Genes = FALSE) {

  if (length(input.count.matrix.list) != length(input.barcode.table.list)) {
    print("The length of input count matrix and barcode tables are not the same")
    return()
  }

  n.true = sum(c(countsTabMatrix, countsSalmonTxi, zUMI))
  if (n.true != 1) {
    stop("Exactly one of countsTabMatrix, countsSalmonTxi, or zUMI must be TRUE")
  }

  Output.cts = list()

  for (run.i in seq_along(input.count.matrix.list)) {

    if (countsTabMatrix && !countsSalmonTxi && !zUMI) {
      print("Input from countsTabMatrix")
      cts = read.table(file = input.count.matrix.list[run.i], sep = "\t", header = TRUE)
      rownames(cts) = cts[, 1]
      cts = cts[, -1]

    } else if (countsSalmonTxi && !zUMI && !countsTabMatrix) {
      print("Input from countsSalmonTxi")
      cts = readRDS(input.count.matrix.list[run.i])

    } else if (zUMI && !countsTabMatrix && !countsSalmonTxi) {
      print("Input from zUMI")
      cts = readRDS(input.count.matrix.list[run.i])
      if (!zUMI.exon_intron) {
        cts = as.matrix(cts$umicount$exon$all)
      } else {
        cts = as.matrix(cts$umicount$inex$all)
      }
      bc.table = read_tsv(input.barcode.table.list[run.i])
      bc.sample = setNames(bc.table$sample, bc.table$barcode)
      colnames(cts) = bc.sample[colnames(cts)]
      cts = cts[, !is.na(colnames(cts))]
    }

    Output.cts[[paste0("CTS_#", run.i)]] = cts
  }

  common.genes = Reduce(intersect, lapply(Output.cts, rownames))
  Output.cts = lapply(Output.cts, function(x) x[common.genes, ])
  cts = do.call(cbind, Output.cts)

  if (countsTabMatrix && !countsSalmonTxi && !zUMI) {
    LibSize.prefiltering = colSums(cts)
  } else if (countsSalmonTxi && !zUMI && !countsTabMatrix) {
    LibSize.prefiltering = colSums(cts$counts)
  } else if (zUMI && !countsTabMatrix && !countsSalmonTxi) {
    LibSize.prefiltering = colSums(cts)
  }

  output.list = list("cts" = cts, "LibSize.prefiltering" = LibSize.prefiltering)
  return(output.list)
}

# Calculate mitochondrial read percentage per sample
Calculate.mtDNA = function(cts.x, species.ref = "Human", mtDNA.threshold = 10) {

  require(AnnotationDbi)
  require(ggplot2)
  require(cowplot)

  if (species.ref == "Human") {
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
      stop("Install org.Hs.eg.db: BiocManager::install('org.Hs.eg.db')")
    require(org.Hs.eg.db)
    orgDb = org.Hs.eg.db
    symbol_col = "SYMBOL"
    print("Using Human annotation database (org.Hs.eg.db)")
  } else if (species.ref == "Mouse") {
    if (!requireNamespace("org.Mm.eg.db", quietly = TRUE))
      stop("Install org.Mm.eg.db: BiocManager::install('org.Mm.eg.db')")
    require(org.Mm.eg.db)
    orgDb = org.Mm.eg.db
    symbol_col = "SYMBOL"
    print("Using Mouse annotation database (org.Mm.eg.db)")
  } else {
    stop("species.ref must be 'Human' or 'Mouse'")
  }

  gene.ensembl = rownames(cts.x)
  gene.ensembl_clean = sub("\\..*", "", gene.ensembl)
  cat("   Total genes in count matrix:", length(gene.ensembl_clean), "\n\n")

  annot.success = FALSE
  tryCatch({
    annot = AnnotationDbi::select(orgDb,
                                  keys = gene.ensembl_clean,
                                  columns = c("ENSEMBL", symbol_col, "CHR"),
                                  keytype = "ENSEMBL")
    colnames(annot) = c("ENSEMBL", "SYMBOL", "CHROMOSOME")
    annot = annot[!is.na(annot$ENSEMBL) & annot$ENSEMBL != "", ]
    annot = annot[!duplicated(annot$ENSEMBL), ]
    match.idx = match(gene.ensembl_clean, annot$ENSEMBL)
    gene.anno = data.frame(ensembl_id_versioned = gene.ensembl,
        ensembl_id = gene.ensembl_clean,
        gene_symbol = annot$SYMBOL[match.idx],
        chromosome = annot$CHROMOSOME[match.idx],
        stringsAsFactors = FALSE)
    gene.anno$is_mito = gene.anno$chromosome %in% c("MT", "M") & !is.na(gene.anno$chromosome)
    annot.success = TRUE
    cat("   Annotation method: AnnotationDbi\n")
  }, error = function(e) cat("   Falling back to Ensembl ID pattern matching\n"))

  if (!annot.success) {
    gene.anno = data.frame(ensembl_id_versioned = gene.ensembl,
        ensembl_id = gene.ensembl_clean,
        gene_symbol = NA_character_,
        chromosome = NA_character_,
        stringsAsFactors = FALSE)
    if (species.ref == "Human") {
      gene.anno$is_mito = grepl("^ENSG00000(198[0-9]{3}|209[0-9]{3}|210[0-9]{3}|211[0-9]{3}|212[0-9]{3}|228253)$",
          gene.ensembl_clean)
    } else {
      gene.anno$is_mito = grepl("^ENSMUSG0000006[45][0-9]{3}$", gene.ensembl_clean)
    }
  }

  is.mito = gene.anno$is_mito
  n.mito = sum(is.mito, na.rm = TRUE)
  cat("   Mitochondrial genes detected:", n.mito, "\n")

  if (n.mito > 0) {
    mito.genes = gene.anno$gene_symbol[is.mito]
    mito.genes = mito.genes[!is.na(mito.genes)]
    if (length(mito.genes) > 0) {
      cat("   MT gene symbols:", paste(head(mito.genes, 20), collapse = ", "))
      if (length(mito.genes) > 20) cat(", ...")
      cat("\n\n")
    }
  } else {
    cat("   WARNING: No mitochondrial genes found!\n\n")
  }

  total.counts = colSums(cts.x)
  mito.counts = colSums(cts.x[is.mito, , drop = FALSE])
  mito.percentage = (mito.counts / total.counts) * 100

  mito.stats = data.frame(sample = names(total.counts),
      total.counts = as.integer(total.counts),
      mito.counts = as.integer(mito.counts),
      mito.percentage = round(mito.percentage, 2),
      stringsAsFactors = FALSE)
  rownames(mito.stats) = NULL

  cat("\n===== RESULTS =====\n\n")
  cat("Mitochondrial Percentage Summary:\n")
  cat("  Mean:   ", sprintf("%.2f%%", mean(mito.percentage)), "\n")
  cat("  Median: ", sprintf("%.2f%%", median(mito.percentage)), "\n")
  cat("  Min:    ", sprintf("%.2f%%", min(mito.percentage)), "\n")
  cat("  Max:    ", sprintf("%.2f%%", max(mito.percentage)), "\n\n")

  high.mito_samples = mito.stats$sample[mito.stats$mito.percentage > mtDNA.threshold]
  if (length(high.mito_samples) > 0) {
    cat("WARNING: Samples with >", mtDNA.threshold, "% mitochondrial reads:\n")
    for (s in high.mito_samples)
      cat("  -", s, sprintf("(%.2f%%)", mito.stats$mito.percentage[mito.stats$sample == s]), "\n")
  } else {
    cat("All samples have <", mtDNA.threshold, "% mitochondrial reads\n\n")
  }

  plot.x = ggplot(mito.stats, aes(x = sample, y = mito.percentage)) +
    geom_col(fill = "#2c5f8a", alpha = 0.85, width = 0.7) +
    geom_hline(yintercept = mtDNA.threshold, linetype = "dashed",
               colour = "#CC0000", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.1f%%", mito.percentage)),
              vjust = -0.4, size = 2.8, fontface = "bold") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(title = "Mitochondrial gene expression per sample",
        x = NULL, y = "% Mitochondrial reads") +
    theme_cowplot() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  n_mapped = sum(!is.na(gene.anno$gene_symbol))
  pct_mapped = round(n_mapped / length(gene.ensembl_clean) * 100, 1)
  cat("Mapping Statistics:\n")
  cat(paste0("   Mapped ", n_mapped, " genes (", pct_mapped, "%)\n"))
  cat(paste0("   Unmapped: ", sum(is.na(gene.anno$gene_symbol)), " genes\n\n"))

  output.list = list(Stats = mito.stats, mtDNA.plot = plot.x, gene.anno = gene.anno)
  return(output.list)
}

## SECTION 2: DESeq2 OBJECT GENERATION & QC

# Build a DESeq2 dds object from counts and coldata
Generate.DDS = function(cts.x = cts, coldata.x = coldata,
                        dds.design = ~ Group, countsSalmonTxi = FALSE) {

  if (!countsSalmonTxi) {
    print("DDS from count matrix")
    dds = DESeqDataSetFromMatrix(countData = cts.x,
                                 colData = coldata.x,
                                 design = dds.design)
  } else {
    print("DDS from Salmon using tximport")
    dds = DESeqDataSetFromTximport(txi = cts.x,
                                   colData = coldata.x,
                                   design = dds.design)
  }

  print("DDS object generated")
  return(dds)
}

# Partition expression variance across model terms
Do.Variance_Partition = function(dds.x = dds, coldata.x = coldata,
                                 formula.x = ~ Timepoint + Condition, n = 1000) {

  dds.x = estimateSizeFactors(dds.x)
  isexpr = rowSums(fpm(dds.x) > 1) >= 0.5 * ncol(dds.x)
  quantLog = log2(fpm(dds.x)[isexpr, ] + 1)

  print(paste0("Do.Variance_Partition: ", sum(isexpr), " of ", nrow(dds.x),
               " genes pass the expression filter"))

  has.random.effect = grepl("\\|", paste(deparse(formula.x), collapse = " "))
  print(paste0("Model type: ", if (has.random.effect) "mixed model (lmer)" else "fixed-effects (lm)",
               " | formula: ", paste(deparse(formula.x), collapse = " ")))

  lmer.warnings = character(0)
  varPart = withCallingHandlers(fitExtractVarPartModel(quantLog, formula.x, coldata.x),
      warning = function(w) {
        lmer.warnings <<- c(lmer.warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })

  if (length(lmer.warnings) > 0) {
    warn.tab = table(lmer.warnings)
    message("Do.Variance_Partition: ", length(lmer.warnings),
            " fitting warning(s) across ", nrow(quantLog), " genes (",
            length(warn.tab), " distinct message(s)) — most likely near-singular",
            " fits from few levels of a random-effect grouping variable:")
    for (msg.x in names(warn.tab)) {
      message("  [", warn.tab[[msg.x]], "x] ", msg.x)
    }
  }

  sort.varPart = sortCols(varPart)

  barplot.x = plotPercentBars(sort.varPart[1:10, ])
  vlnplot.x = plotVarPart(sort.varPart)

  ggsave2(plot = barplot.x, filename = paste0(QC.dir, "Variance_Partitioning_genes_barplot.pdf"))
  ggsave2(plot = vlnplot.x, filename = paste0(QC.dir, "Variance_Partitioning_Variable_violinplot.pdf"))

  output.list = list("Variance_matrix" = sort.varPart,
                     "Gene_variance_barplot" = barplot.x,
                     "Variable_variance_violinplot" = vlnplot.x,
                     "Fit_warnings" = lmer.warnings)
  return(output.list)
}

# Plot total library sizes per sample
Plot.Total_counts = function(dds.x) {

  LibSize.count = enframe(colSums(dds.x@assays@data$counts),
                          name = "Sample", value = "LibrarySize")

  plot.x = ggplot(LibSize.count, aes(x = Sample, y = LibrarySize)) +
    geom_col(fill = "#2c5f8a", width = 0.75) +
    scale_y_continuous(labels = scales::label_comma(),
                       expand = expansion(mult = c(0, 0.08))) +
    labs(title = "Library sizes per sample", x = NULL, y = "Library size (counts)") +
    theme_cowplot() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  out.list = list("Library_size.table" = LibSize.count, "Library_size.plot" = plot.x)
  return(out.list)
}

# Plot mean gene count distribution before/after filtering
Plot.Mean_Gene_Count = function(dds.x, dashed.line = NULL) {

  count.matrix = rowMeans(dds.x@assays@data$counts)
  count.matrix = count.matrix[!is.na(count.matrix)]
  summarized.count = summary(count.matrix)
  log_count.matrix = log2(count.matrix + 1)

  df.raw = data.frame(mean = count.matrix)
  df.log2 = data.frame(log2_mean = log_count.matrix)

  if (!is.null(dashed.line)) {
    dashed.line.log2 = log2(dashed.line + 1)

    plot.count = ggplot(df.raw, aes(x = mean)) +
      geom_density(fill = "#4DBBD5", alpha = 0.55) +
      geom_vline(xintercept = dashed.line,
                 colour = "#CC0000", linetype = "dashed", linewidth = 0.8) +
      labs(title = "Density of mean counts", x = "Mean count", y = "Density") +
      theme_cowplot()

    plot.log2 = ggplot(df.log2, aes(x = log2_mean)) +
      geom_density(fill = "#4DBBD5", alpha = 0.55) +
      geom_vline(xintercept = dashed.line.log2,
                 colour = "#CC0000", linetype = "dashed", linewidth = 0.8) +
      labs(title = "Density of log2(mean counts + 1)",
           x = "log2(mean count + 1)", y = "Density") +
      theme_cowplot()
  } else {

    plot.count = ggplot(df.raw, aes(x = mean)) +
      geom_density(fill = "#4DBBD5", alpha = 0.55) +
      labs(title = "Density of mean counts", x = "Mean count", y = "Density") +
      theme_cowplot()

    plot.log2 = ggplot(df.log2, aes(x = log2_mean)) +
      geom_density(fill = "#4DBBD5", alpha = 0.55) +
      labs(title = "Density of log2(mean counts + 1)",
           x = "log2(mean count + 1)", y = "Density") +
      theme_cowplot()
  }


  out.list = list("Count.plot" = plot.count, "Log2.plot" = plot.log2,
                  "Summary.count" = summarized.count)
  return(out.list)
}

# Remove low-count genes from a dds object
dds.remove_low_count = function(dds.x, counts.limit = 10, group.size.limit = 3) {
  keep.rows = rowSums(counts(dds.x) >= counts.limit) >= group.size.limit
  dds.x = dds.x[keep.rows, ]
  return(dds.x)
}

## SECTION 3: GENE ID CONVERSION

# Convert Ensembl IDs to gene symbols in a dds object
DDS.Ensembl.converter = function(dds.x,
                                 convert.Ensembl.GeneSymbol = FALSE,
                                 zUMI.genename.table = NULL,
                                 countsTabMatrix = FALSE,
                                 countsSalmonTxi = FALSE,
                                 zUMI = FALSE,
                                 Ensembl.Ref = NULL,
                                 remove.non.protein.coding = FALSE,
                                 remove.pseudogenes = TRUE,
                                 do.local = FALSE) {

  if (!convert.Ensembl.GeneSymbol) {

    if (zUMI && !countsTabMatrix) {
      print("Using zUMI genename table")
      genename.zUMI = read.table(file = zUMI.genename.table, header = TRUE)
      match_index = match(rownames(dds.x), genename.zUMI$gene_id)
      rownames(dds.x) = genename.zUMI$gene_name[match_index]
    }

  } else {

    rownames(dds.x) = sub("\\..*", "", rownames(dds.x))
    dds.ensembl = rownames(dds.x)

    if (do.local) {
      print("Using local annotation database (org.db)")
      if (Ensembl.Ref == "Human") {
        library(org.Hs.eg.db)
        orgdb = org.Hs.eg.db
      } else if (Ensembl.Ref == "Mouse") {
        library(org.Mm.eg.db)
        orgdb = org.Mm.eg.db
      } else {
        stop("Ensembl.Ref must be 'Human' or 'Mouse'")
      }

      annot = tryCatch(AnnotationDbi::select(orgdb, keys = dds.ensembl,
                                             columns = c("SYMBOL", "GENETYPE"), keytype = "ENSEMBL"),
          error = function(e) { message("org.db error: ", e$message); NULL })
      if (is.null(annot) || nrow(annot) == 0) stop("No annotations retrieved from local database.")
      colnames(annot) = c("ENSEMBL", "SYMBOL", "BIOTYPE")
      annot = annot[!is.na(annot$SYMBOL) & annot$SYMBOL != "", ]
      annot = annot[!duplicated(annot$ENSEMBL), ]
      print(paste0("Retrieved annotations for ", nrow(annot), " genes"))

    } else {
      if (Ensembl.Ref == "Human") {
        dataset = "hsapiens_gene_ensembl"
        attr_symbol = "hgnc_symbol"
      } else if (Ensembl.Ref == "Mouse") {
        dataset = "mmusculus_gene_ensembl"
        attr_symbol = "mgi_symbol"
      } else {
        stop("Ensembl.Ref must be 'Human' or 'Mouse'")
      }

      library(biomaRt)
      mart = useEnsembl(biomart = "genes", dataset = dataset)
      annot = getBM(attributes = c("ensembl_gene_id", attr_symbol, "gene_biotype"),
                    filters = "ensembl_gene_id", values = dds.ensembl, mart = mart)
      if (nrow(annot) == 0) {
        message("No annotations found — retrying with Ensembl archive v105...")
        mart = useMart("ENSEMBL_MART_ENSEMBL", dataset = dataset,
                       host = "https://nov2021.archive.ensembl.org")
        annot = getBM(attributes = c("ensembl_gene_id", attr_symbol, "gene_biotype"),
                      filters = "ensembl_gene_id", values = dds.ensembl, mart = mart)
      }
      colnames(annot) = c("ENSEMBL", "SYMBOL", "BIOTYPE")
      annot = annot[annot$ENSEMBL != "" & annot$SYMBOL != "", ]
      annot = annot[!duplicated(annot$ENSEMBL), ]
    }

    if (remove.non.protein.coding) {
      print("Filtering out non-protein-coding genes...")
      before = nrow(annot)
      biotype.label = if (do.local) "protein-coding" else "protein_coding"
      annot = annot[annot$BIOTYPE == biotype.label, ]
      print(paste0("Removed ", before - nrow(annot), " non-protein-coding genes"))
    }

    # Remove pseudogenes but keep ncRNA (only when remove.non.protein.coding = FALSE)
    if (remove.pseudogenes && !remove.non.protein.coding) {
      print("Removing pseudogenes while preserving ncRNA...")
      before = nrow(annot)

      # Correct Ensembl/Bioconductor pseudogene biotype labels
      pseudogene_types = c("pseudogene",
          "processed_pseudogene",
          "unprocessed_pseudogene",
          "transcribed_processed_pseudogene",
          "transcribed_unprocessed_pseudogene",
          "transcribed_unitary_pseudogene",
          "polymorphic_pseudogene",
          "unitary_pseudogene",
          "IG_pseudogene",
          "TR_pseudogene",
          "rRNA_pseudogene",
          "pseudo") # org.db local biotype label

      annot = annot[!annot$BIOTYPE %in% pseudogene_types, ]

      n_removed_biotype = before - nrow(annot)
      if (n_removed_biotype > 0) {
        print(paste0("Removed ", n_removed_biotype, " pseudogene entries"))
      }
    }

    # Map symbols back to DDS object
    dds.symbols = annot$SYMBOL[match(dds.ensembl, annot$ENSEMBL)]
    valid = !is.na(dds.symbols)
    dds.x = dds.x[valid, ]
    rownames(dds.x) = dds.symbols[valid]
    print(paste0("Mapped ", sum(valid), " genes (",
                 round(sum(valid) / length(dds.ensembl) * 100, 1), "%)"))

  }

  return(dds.x)
}

# Remove mitochondrial and ribosomal RNA genes
Remove.mtDNA_rRNA = function(dds.x) {

  gene_names = rownames(dds.x)
  mt_genes = grep("^MT-|^mt-", gene_names, value = TRUE)
  rrna_patterns = paste(c("^RNA5S", "^RNA18S", "^RNA28S", "^RN7S", "^RNA7SL",
                          "^RMRP", "rRNA", "^Rn5s", "^Rn18s", "^Rn28s"), collapse = "|")
  rrna_genes = grep(rrna_patterns, gene_names, value = TRUE, ignore.case = TRUE)
  genes_to_remove = unique(c(mt_genes, rrna_genes))

  if (length(genes_to_remove) > 0) {
    message(paste("Removing", length(mt_genes), "mitochondrial genes"))
    message(paste("Removing", length(rrna_genes), "ribosomal RNA genes"))
    dds.filtered = dds.x[!rownames(dds.x) %in% genes_to_remove, ]
    return(dds.filtered)
  } else {
    message("No MT/rRNA genes found")
    return(dds.x)
  }
}

# Keep only the highest-expressed duplicate gene symbol
Keep.highest.duplicate.gene = function(dds.x) {

  gene_means = rowMeans(counts(dds.x, normalized = FALSE))

  df.x = data.frame(gene = rownames(dds.x),
      mean_expr = gene_means,
      row_index = seq_len(nrow(dds.x)),
      stringsAsFactors = FALSE)

  keep_indices = df.x %>%
    group_by(gene) %>%
    arrange(desc(mean_expr), row_index) %>%
    slice(1) %>%
    ungroup() %>%
    pull(row_index)

  # Report any ties that were broken
  tie_genes = df.x %>%
    group_by(gene) %>%
    filter(n() > 1) %>%
    summarise(n_dups = n(),
              max_expr = max(mean_expr),
              n_at_max = sum(mean_expr == max(mean_expr)),
              .groups = "drop") %>%
    filter(n_at_max > 1)

  if (nrow(tie_genes) > 0) {
    message("Tiebreaker applied for ", nrow(tie_genes), " gene(s) with equal mean expression:")
    print(tie_genes)
  }

  dds.x = dds.x[keep_indices, ]
  return(dds.x)
}

## SECTION 4: PCA & SAMPLE DISTANCES

# PCA plot (default, custom colours, and labelled variants)
Plot.PCA = function(PCA.x = PCA.data,
                    set.group = "group",
                    percent.x = percentVar,
                    PCn,
                    trans.x = "NA",
                    default.colors = NULL,
                    custom.group.col.vec = NULL,
                    custom.sample.col.vec = NULL,
                    custom.shapes = NULL,
                    draw.ellipse = FALSE, # Ellipse parameters
                    ellipse.groups = NULL,
                    ellipse.type = "norm",
                    ellipse.level = 0.95,
                    ellipse.alpha = 0.12,
                    ellipse.linewidth = 0.8,
                    ellipse.linetype = "dashed") {

  if (!set.group %in% colnames(PCA.x)) {
    warning(paste0("Column '", set.group, "' not found. Falling back to 'group'."))
    set.group = "group"
  }
  group.var = PCA.x[[set.group]]
  n.groups = length(unique(group.var))

  # Colour palette
  if (is.null(default.colors)) {
    if (n.groups <= 6)
      default.colors = c("#00A087FF", "#E64B35FF", "#4DBBD5FF", "#3C5488FF", "#F39B7FFF", "#8491B4FF")[1:n.groups]
    else if (n.groups <= 12)
      default.colors = RColorBrewer::brewer.pal(n.groups, "Set3")
    else
      default.colors = colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(n.groups)
  } else if (length(default.colors) < n.groups) {
    default.colors = colorRampPalette(default.colors)(n.groups)
  }

  if (is.null(custom.group.col.vec)) {
    custom.group.col.vec = default.colors
  } else if (length(custom.group.col.vec) < n.groups) {
    custom.group.col.vec = colorRampPalette(custom.group.col.vec)(n.groups)
  }

  # Shapes
  if (is.null(custom.shapes)) {
    if (n.groups <= 6) custom.shapes = c(16, 17, 15, 18, 3, 4)[1:n.groups]
    else custom.shapes = rep(c(16, 17, 15, 18, 3, 4, 8, 0, 1, 2, 5, 6), length.out = n.groups)
  } else if (length(custom.shapes) < n.groups) {
    custom.shapes = rep(custom.shapes, length.out = n.groups)
  }

  PCA.plot.data = PCA.x
  PCA.plot.data$plot_group = group.var

  # Ellipse helper
  make_ellipse_layer = function(col.vec) {

    ellipse.data = PCA.plot.data

    if (!is.null(ellipse.groups)) {
      ellipse.data$plot_group = ifelse(as.character(ellipse.data$plot_group) %in% ellipse.groups,
          as.character(ellipse.data$plot_group),
          NA_character_)
    }

    stat_ellipse(data = ellipse.data,
        aes(PC1, PC2, colour = plot_group, fill = plot_group),
        type = ellipse.type,
        level = ellipse.level,
        geom = "polygon",
        alpha = ellipse.alpha,
        linewidth = ellipse.linewidth,
        linetype = ellipse.linetype,
        show.legend = FALSE)
  }

  # Base plot
  pca_base = ggplot(PCA.plot.data, aes(PC1, PC2,
                                       colour = plot_group,
                                       shape = plot_group)) +
    geom_point(size = 3.5, stroke = 1.2) +
    xlab(paste0("PC1: ", percent.x[1], "% variance")) +
    ylab(paste0("PC2: ", percent.x[2], "% variance")) +
    coord_fixed() +
    labs(colour = set.group, shape = set.group) +
    theme_cowplot()

  # Three plot variants
  PCA.plot.alt1 = pca_base +
    scale_colour_manual(values = default.colors) +
    scale_fill_manual(values = default.colors) +
    scale_shape_manual(values = custom.shapes)

  PCA.plot.alt2 = pca_base +
    scale_colour_manual(values = custom.group.col.vec) +
    scale_fill_manual(values = custom.group.col.vec) +
    scale_shape_manual(values = custom.shapes)

  PCA.plot.alt3 = pca_base +
    scale_colour_manual(values = custom.group.col.vec) +
    scale_fill_manual(values = custom.group.col.vec) +
    scale_shape_manual(values = custom.shapes) +
    geom_text_repel(aes(label = name), size = 3.2, max.overlaps = 15)

  # Optionally inject ellipse layers
  if (draw.ellipse || !is.null(ellipse.groups)) {
    ellipse_layer1 = make_ellipse_layer(default.colors)
    ellipse_layer2 = make_ellipse_layer(custom.group.col.vec)

    PCA.plot.alt1 = PCA.plot.alt1 + ellipse_layer1
    PCA.plot.alt2 = PCA.plot.alt2 + ellipse_layer2
    PCA.plot.alt3 = PCA.plot.alt3 + ellipse_layer2
  }

  output.PCA = list(PCA.plot.alt1, PCA.plot.alt2, PCA.plot.alt3)
  names(output.PCA) = c(paste0("PCA_plot_Alt_1_", trans.x, "_", PCn, "_features.pdf"),
      paste0("PCA_plot_Alt_2_", trans.x, "_", PCn, "_features.pdf"),
      paste0("PCA_plot_Alt_3_", trans.x, "_", PCn, "_features.pdf"))
  return(output.PCA)
}

# Euclidean distance heatmap
plot.Euclidean.distances = function(dds.x, var.x, color.pal = "Blues") {

  sampleDists = dist(t(assay(dds.x)))
  sampleDistMatrix = as.matrix(sampleDists)
  rownames(sampleDistMatrix) = paste(dds.x[[var.x]])
  colnames(sampleDistMatrix) = NULL
  colors = colorRampPalette(rev(brewer.pal(9, color.pal)))(255)

  euclidean.plot = pheatmap(sampleDistMatrix,
                            clustering_distance_rows = sampleDists,
                            clustering_distance_cols = sampleDists,
                            col = colors)
  return(euclidean.plot)
}

# Spearman sample-sample correlation heatmap
Plot.Spearman.Correlation = function(dds.trans.x,
                                     coldata.x,
                                     gene.set = c("all", "hvg", "deg"),
                                     n.hvg = 1000,
                                     deg.df = NULL,
                                     group.color.vec.x = NULL,
                                     condition.color = NULL,
                                     treatment.color = NULL,
                                     order.samples.x = NULL,
                                     out.dir = QC.dir,
                                     file.suffix = "",
                                     width.x = 9,
                                     height.x = 8) {

  gene.set = match.arg(gene.set)

  # Extract expression matrix
  expr.mat = assay(dds.trans.x)

  # Gene selection
  if (gene.set == "hvg") {
    gene.vars = rowVars(expr.mat)
    top.genes = order(gene.vars, decreasing = TRUE)[seq_len(min(n.hvg, nrow(expr.mat)))]
    expr.mat = expr.mat[top.genes, ]
    set.label = paste0("Top", n.hvg, "HVG")
    message("Spearman correlation: using top ", n.hvg, " most variable genes")

  } else if (gene.set == "deg") {
    if (is.null(deg.df) || !"GeneName" %in% colnames(deg.df))
      stop("deg.df must be a data.frame with a 'GeneName' column when gene.set = 'deg'")
    keep = intersect(deg.df$GeneName, rownames(expr.mat))
    if (length(keep) < 2)
      stop("Fewer than 2 DEGs found in dds.trans.x — cannot compute correlation.")
    expr.mat = expr.mat[keep, ]
    set.label = paste0(nrow(expr.mat), "DEGs")
    message("Spearman correlation: using ", nrow(expr.mat), " DEGs")

  } else {
    set.label = "AllGenes"
    message("Spearman correlation: using all ", nrow(expr.mat), " expressed genes")
  }

  # Optional sample reordering
  if (!is.null(order.samples.x)) {
    valid.order = order.samples.x[order.samples.x %in% colnames(expr.mat)]
    if (length(valid.order) > 1) expr.mat = expr.mat[, valid.order, drop = FALSE]
  }

  # Spearman correlation
  corr.mat = cor(expr.mat, method = "spearman")

  # Annotation data frame
  anno.df = coldata.x[colnames(corr.mat), , drop = FALSE]

  anno.cols = c("Condition", "Treatment")
  anno.cols = anno.cols[anno.cols %in% colnames(anno.df)]
  anno.df = anno.df[, anno.cols, drop = FALSE]

  # Annotation colours (default palette over the levels present if not given)
  cond.levels = unique(as.character(anno.df$Condition))
  if (is.null(condition.color)) {
    condition.color = setNames(colorRampPalette(c("#E8956D", "#4e7b97"))(length(cond.levels)), cond.levels)
  }
  # Trim to levels actually present
  condition.color = condition.color[names(condition.color) %in% cond.levels]

  # Treatment colours
  treat.levels = unique(as.character(anno.df$Treatment))
  if (is.null(treatment.color)) {
    treatment.color = setNames(colorRampPalette(c("#b0dfd9", "#79abd2", "#4e7b97"))(length(treat.levels)), treat.levels)
  }
  treatment.color = treatment.color[names(treatment.color) %in% treat.levels]

  anno.colors = list(Condition = condition.color,
      Treatment = treatment.color)
  anno.colors = anno.colors[names(anno.colors) %in% colnames(anno.df)]

  # Colour scale for correlation values, centred at ~0.95
  corr.colors = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdYlBu"))
      )(100)

  # Set breaks to focus on the biologically relevant range
  min.corr = floor(min(corr.mat) * 100) / 100
  corr.breaks = seq(min.corr, 1, length.out = 101)

  # Plot
  suffix.clean = if (nchar(file.suffix) > 0) paste0("_", file.suffix) else ""
  out.file = paste0(out.dir, "Spearman_Correlation_", set.label, suffix.clean, ".pdf")

  heatmap.obj = pheatmap(corr.mat,
      color = corr.colors,
      breaks = corr.breaks,
      annotation_col = anno.df,
      annotation_colors = anno.colors,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      show_rownames = TRUE,
      show_colnames = TRUE,
      fontsize_row = 7,
      fontsize_col = 7,
      border_color = NA,
      main = paste0("Spearman correlation — ", set.label),
      filename = out.file,
      width = width.x,
      height = height.x)

  message("Saved: ", out.file)

  return(invisible(list(corr.matrix = corr.mat,
                        heatmap = heatmap.obj)))
}

## SECTION 5: GENE EXPRESSION PLOTTING

# Plot normalised counts for genes of interest
plotCounts.gene = function(dds.x, gene.vec, group.x, group.y,
                           plot.type = "Normalized",
                           gene.lengths = NULL,
                           y_axis.log2 = FALSE,
                           group.color.vec = NULL,
                           sample.color.vec = NULL,
                           show.boxplot = FALSE,
                           group.level.order = NULL) {

  output.plot = list()
  counts.dds = counts(dds.x, normalized = FALSE)

  if (plot.type == "TPM") {
    if (is.null(gene.lengths)) stop("gene.lengths required for TPM.")
    rpk = counts.dds / (gene.lengths[rownames(counts.dds)] / 1000)
    expression.data = t(t(rpk) / colSums(rpk) * 1e6)
    y_label = "TPM"
  } else if (plot.type == "FPKM") {
    if (is.null(gene.lengths)) stop("gene.lengths required for FPKM.")
    lib_sizes = colSums(counts.dds)
    expression.data = t(t(counts.dds * 1e9) / lib_sizes) / gene.lengths[rownames(counts.dds)]
    y_label = "FPKM"
  } else {
    expression.data = counts(dds.x, normalized = TRUE)
    y_label = "Normalised counts"
  }

  for (gene.x in gene.vec) {
    if (!gene.x %in% rownames(expression.data)) {
      warning(paste("Gene", gene.x, "not found — skipping."))
      next
    }

    gene.expression = expression.data[gene.x, ]
    gene.count = data.frame(count = gene.expression, colData(dds.x)[, c(group.x, group.y)])

    # Group level ordering & filtering
    existing.groups = unique(as.character(gene.count[[group.x]]))
    if (!is.null(group.level.order)) {
      missing = setdiff(group.level.order, existing.groups)
      if (length(missing)) warning(paste("Groups not found in data:", paste(missing, collapse = ", ")))
      ordered.levels = intersect(group.level.order, existing.groups)
      gene.count = gene.count[gene.count[[group.x]] %in% ordered.levels, , drop = FALSE]
    } else {
      ordered.levels = existing.groups[order(sub("_D.*", "", existing.groups),
          as.numeric(sub(".*_D", "", existing.groups)))]
    }
    gene.count[[group.x]] = factor(gene.count[[group.x]], levels = ordered.levels)
    gene.count[[group.y]] = factor(gene.count[[group.y]])

    if (y_axis.log2) {
      gene.count$count = log10(gene.count$count)
      y_label = paste(y_label, "(log10)")
    }

    # Group-level colour palette (boxplot fill + fallback point colour)
    n.groups = nlevels(gene.count[[group.x]])
    if (!is.null(group.color.vec)) {
      fill.vec = setNames(rep_len(group.color.vec, n.groups), levels(gene.count[[group.x]]))
    } else {
      fill.vec = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                             "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.groups),
          levels(gene.count[[group.x]]))
    }

    # Sample-level colour palette (beeswarm points + lines)
    n.patients = nlevels(gene.count[[group.y]])
    if (!is.null(sample.color.vec)) {
      patient.cols = setNames(rep_len(sample.color.vec, n.patients),
                              levels(gene.count[[group.y]]))
    } else {
      patient.cols = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                                 "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.patients),
          levels(gene.count[[group.y]]))
    }

    plot.x = ggplot(gene.count, aes(x = .data[[group.x]], y = count))

    # Boxplot layer (optional, drawn first so it sits behind)
    if (show.boxplot) {
      plot.x = plot.x +
        geom_boxplot(aes(fill = .data[[group.x]]),
                     outlier.shape = NA, width = 0.55, alpha = 0.45,
                     linewidth = 0.55, colour = "grey30") +
        scale_fill_manual(values = fill.vec)
    }

    # Lines + beeswarm on top
    plot.x = plot.x +
      geom_line(aes(colour = .data[[group.y]], group = .data[[group.y]]),
                linewidth = 0.75, alpha = 0.7) +
      geom_beeswarm(aes(colour = .data[[group.y]]),
                    cex = 3, size = 2.8, alpha = 0.85) +
      scale_colour_manual(values = patient.cols) +
      labs(x = NULL,
           y = y_label,
           title = paste0("*", gene.x, "*  (", plot.type, ")")) +
      theme_cowplot() +
      theme(legend.title = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1))

    output.plot[[paste0("Plot_", plot.type, "_Gene_", gene.x, ".pdf")]] = plot.x
  }

  return(output.plot)
}

# Boxplot of normalised counts for genes of interest
boxplotCounts.gene = function(dds.x, gene.vec, group.x, group.y = NULL,
                              plot.type = "Normalized",
                              gene.lengths = NULL,
                              y_axis.log2 = FALSE,
                              group.color.vec = NULL,
                              sample.color.vec = NULL,
                              jitter.points = TRUE,
                              show.signif = FALSE,
                              signif.comparisons = NULL,
                              group.level.order = NULL) {

  output.plot = list()
  counts.dds = counts(dds.x, normalized = FALSE)

  if (plot.type == "TPM") {
    if (is.null(gene.lengths)) stop("gene.lengths required for TPM.")
    rpk = counts.dds / (gene.lengths[rownames(counts.dds)] / 1000)
    expression.data = t(t(rpk) / colSums(rpk) * 1e6)
    y_label = "TPM"
  } else if (plot.type == "FPKM") {
    if (is.null(gene.lengths)) stop("gene.lengths required for FPKM.")
    lib_sizes = colSums(counts.dds)
    expression.data = t(t(counts.dds * 1e9) / lib_sizes) / gene.lengths[rownames(counts.dds)]
    y_label = "FPKM"
  } else {
    expression.data = counts(dds.x, normalized = TRUE)
    y_label = "Normalised counts"
  }

  for (gene.x in gene.vec) {
    if (!gene.x %in% rownames(expression.data)) {
      warning(paste("Gene", gene.x, "not found — skipping."))
      next
    }

    gene.expression = expression.data[gene.x, ]
    meta.cols = if (!is.null(group.y)) c(group.x, group.y) else group.x
    gene.count = data.frame(count = gene.expression, colData(dds.x)[, meta.cols, drop = FALSE])

    # Group level ordering & filtering
    existing.groups = unique(as.character(gene.count[[group.x]]))
    if (!is.null(group.level.order)) {
      missing = setdiff(group.level.order, existing.groups)
      if (length(missing)) warning(paste("Groups not found in data:", paste(missing, collapse = ", ")))
      ordered.levels = intersect(group.level.order, existing.groups)
      # Filter data to selected groups only
      gene.count = gene.count[gene.count[[group.x]] %in% ordered.levels, , drop = FALSE]
    } else {
      ordered.levels = existing.groups[order(sub("_D.*", "", existing.groups),
          as.numeric(sub(".*_D", "", existing.groups)))]
    }
    gene.count[[group.x]] = factor(gene.count[[group.x]], levels = ordered.levels)
    if (!is.null(group.y)) gene.count[[group.y]] = factor(gene.count[[group.y]])

    if (y_axis.log2) {
      gene.count$count = log10(gene.count$count)
      y_label = paste(y_label, "(log10)")
    }

    n.groups = nlevels(gene.count[[group.x]])
    if (!is.null(group.color.vec)) {
      col.vec = setNames(rep_len(group.color.vec, n.groups), levels(gene.count[[group.x]]))
    } else {
      col.vec = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                            "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.groups),
          levels(gene.count[[group.x]]))
    }

    plot.x = ggplot(gene.count, aes(x = .data[[group.x]], y = count)) +
      geom_boxplot(aes(fill = .data[[group.x]]),
                   outlier.shape = NA, width = 0.55, alpha = 0.45,
                   linewidth = 0.55, colour = "grey30") +
      scale_fill_manual(values = col.vec) +
      labs(x = NULL, y = y_label,
           title = paste0("*", gene.x, "*  (", plot.type, ")")) +
      theme_cowplot() +
      theme(legend.title = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1))

    if (jitter.points) {
      if (!is.null(group.y)) {
        n.patients = nlevels(gene.count[[group.y]])

        if (!is.null(sample.color.vec)) {
          patient.cols = setNames(sample.color.vec,
                                  levels(gene.count[[group.y]]))
        } else if (is.null(sample.color.vec)) {
          patient.cols = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                                     "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.patients),
              levels(gene.count[[group.y]]))
        }

        plot.x = plot.x +
          geom_beeswarm(aes(colour = .data[[group.y]]), cex = 3, size = 2.5, alpha = 0.9) +
          scale_colour_manual(values = patient.cols)
      } else {
        plot.x = plot.x +
          geom_beeswarm(aes(colour = .data[[group.x]]),
                        cex = 3, size = 2.5, alpha = 0.9) +
          scale_colour_manual(values = col.vec) +
          guides(colour = "none")
      }
    }

    if (show.signif) {
      comparisons.x = if (!is.null(signif.comparisons)) {
        signif.comparisons
      } else {
        combn(levels(gene.count[[group.x]]), 2, simplify = FALSE)
      }
      plot.x = plot.x +
        stat_compare_means(comparisons = comparisons.x,
                           method = "wilcox.test", label = "p.signif",
                           tip.length = 0.01, step.increase = 0.08)
    }

    output.plot[[paste0("BoxPlot_", plot.type, "_Gene_", gene.x, ".pdf")]] = plot.x
  }

  return(output.plot)
}

## SECTION 6: DESeq2 RESULTS EXTRACTION & DEG OUTPUT

# Extract DESeq2 contrasts, raw and LFC-shrunk
DESeq2.results.extractor = function(dds.x, contrast.list.x, shrink.x = "ashr",
                                    out.dir = QC.dir) {

  output.raw = list()
  output.shrunk = list()

  for (contrast.name in names(contrast.list.x)) {
    print(contrast.name)
    contrast = contrast.list.x[[contrast.name]]
    message("Processing contrast: ", contrast.name)

    # Extract raw results
    res.raw = results(dds.x, contrast = contrast)

    res.shrunk = tryCatch({
      if (shrink.x == "ashr") {
        lfcShrink(dds.x, res = res.raw, type = "ashr")
      } else if (shrink.x == "normal") {
        lfcShrink(dds.x, contrast = contrast, type = "normal")
      } else if (shrink.x == "apeglm") {
        warning("apeglm requires coef, falling back to ashr for: ", contrast.name)
        lfcShrink(dds.x, res = res.raw, type = "ashr")
      } else {
        warning("Unknown shrinkage type, using ashr for: ", contrast.name)
        lfcShrink(dds.x, res = res.raw, type = "ashr")
      }
    }, error = function(e) {
      warning("lfcShrink failed for ", contrast.name, ": ", e$message)
      res.raw
    })

    # Diagnostic output: verify shrinkage worked
    max_raw_lfc = max(abs(res.raw$log2FoldChange), na.rm = TRUE)
    max_shrunk_lfc = max(abs(res.shrunk$log2FoldChange), na.rm = TRUE)
    reduction_pct = 100 * (max_raw_lfc - max_shrunk_lfc) / max_raw_lfc

    cat(sprintf("  Max |LFC| - Raw: %.2f  Shrunk: %.2f  (%.1f%% reduction)\n",
                max_raw_lfc, max_shrunk_lfc, reduction_pct))

    if (reduction_pct < 5) {
      warning("Shrinkage had minimal effect (<5% reduction) for ", contrast.name,
              " - check that shrinkage is working correctly")
    }

    # MA plots to QC directory
    pdf(file.path(out.dir, paste0("Plot_MA_", contrast.name, "_RAW.pdf")))
    DESeq2::plotMA(res.raw, ylim = c(-5, 5), main = paste(contrast.name, "- Raw"))
    dev.off()

    if (!is.null(res.shrunk)) {
      pdf(file.path(out.dir, paste0("Plot_MA_", contrast.name, "_SHRUNK.pdf")))
      DESeq2::plotMA(res.shrunk, ylim = c(-5, 5), main = paste(contrast.name, "- Shrunk"))
      dev.off()
    } else {
      warning("Shrunk results are NULL for ", contrast.name,
              " - raw results will be used")
    }

    output.raw[[contrast.name]] = res.raw
    output.shrunk[[contrast.name]] = res.shrunk
  }

  output.list = list(raw = output.raw, shrunk = output.shrunk)
  return(output.list)
}

# Compare DEG counts between raw and LFC-shrunk results
compare_DEG_counts = function(res.list.raw_shrunk,
                              padj.threshold = 0.1,
                              lfc.threshold = 1) {

  comparison_df = data.frame(Comparison = character(), Raw_DEGs = integer(), Shrunk_DEGs = integer(),
      Raw_Up = integer(), Shrunk_Up = integer(), Raw_Down = integer(), Shrunk_Down = integer(),
      stringsAsFactors = FALSE)

  for (i in seq_along(res.list.raw_shrunk$raw)) {
    raw_res = res.list.raw_shrunk$raw[[i]]
    shrunk_res = res.list.raw_shrunk$shrunk[[i]]

    raw_sig = sum(!is.na(raw_res$padj) & raw_res$padj < padj.threshold & abs(raw_res$log2FoldChange) > lfc.threshold, na.rm = TRUE)
    raw_up = sum(!is.na(raw_res$padj) & raw_res$padj < padj.threshold & raw_res$log2FoldChange > lfc.threshold, na.rm = TRUE)
    raw_down = sum(!is.na(raw_res$padj) & raw_res$padj < padj.threshold & raw_res$log2FoldChange < -lfc.threshold, na.rm = TRUE)
    shr_sig = sum(!is.na(shrunk_res$padj) & shrunk_res$padj < padj.threshold & abs(shrunk_res$log2FoldChange) > lfc.threshold, na.rm = TRUE)
    shr_up = sum(!is.na(shrunk_res$padj) & shrunk_res$padj < padj.threshold & shrunk_res$log2FoldChange > lfc.threshold, na.rm = TRUE)
    shr_down = sum(!is.na(shrunk_res$padj) & shrunk_res$padj < padj.threshold & shrunk_res$log2FoldChange < -lfc.threshold, na.rm = TRUE)

    comparison_df = rbind(comparison_df, data.frame(Comparison = names(res.list.raw_shrunk$raw)[i],
        Raw_DEGs = raw_sig, Shrunk_DEGs = shr_sig,
        Raw_Up = raw_up, Shrunk_Up = shr_up,
        Raw_Down = raw_down, Shrunk_Down = shr_down))
  }

  comparison_df$Difference = comparison_df$Raw_DEGs - comparison_df$Shrunk_DEGs
  comparison_df$More_with = ifelse(comparison_df$Difference > 0, "Raw",
                                   ifelse(comparison_df$Difference < 0, "Shrunk", "Equal"))
  return(comparison_df)
}

# Output DEG tables (All/Pval/AdjP) to Excel
Output.DEG.tables = function(x, x.name, comparison.label = TRUE,
                             p.value.cutoff.x = p.value.cutoff,
                             p.adj.cutoff.x = p.adj.cutoff,
                             log2FC.cutoff.x = log2FC.cutoff) {

  x.df = data.frame(x)
  orig.cols = colnames(x.df)
  x.df$GeneName = rownames(x.df)
  x.df$regulation = ifelse(x.df$log2FoldChange >= 0, "Upregulated", "Downregulated")
  x.df = x.df[c("GeneName", orig.cols, "regulation")]

  if (comparison.label) x.df$comparison = x.name

  # Filtered tables
  x.df.Pval = subset(x.df, pvalue < p.value.cutoff.x &
                     (log2FoldChange > log2FC.cutoff.x | log2FoldChange < -log2FC.cutoff.x))
  x.df.Pval = x.df.Pval[order(x.df.Pval$log2FoldChange, decreasing = TRUE), ]

  x.df.AdjP = subset(x.df, padj < p.adj.cutoff.x &
                     (log2FoldChange > log2FC.cutoff.x | log2FoldChange < -log2FC.cutoff.x))
  x.df.AdjP = x.df.AdjP[order(x.df.AdjP$log2FoldChange, decreasing = TRUE), ]

  # Merged workbook: one file per comparison in DEG.dir
  wb = openxlsx::createWorkbook()
  Add.Styled.Sheet(wb, "All_genes", x.df)
  Add.Styled.Sheet(wb, paste0("Pval_", p.value.cutoff, "_log2FC_", log2FC.cutoff), x.df.Pval)
  Add.Styled.Sheet(wb, paste0("Padj_", p.adj.cutoff, "_log2FC_", log2FC.cutoff), x.df.AdjP)
  openxlsx::saveWorkbook(wb,
                         file = paste0(DEG.dir, x.name, "_DE_results.xlsx"),
                         overwrite = TRUE)

  output.list = list("All" = x.df, "Pval_Significant" = x.df.Pval, "AdjP_Significant" = x.df.AdjP)
  return(output.list)
}

## SECTION 7: VOLCANO PLOTS

# 4-colour volcano plot (EnhancedVolcano)
Do.VolcanoPlot = function(x.df, x.name, label.genes = NA,
                          convert.Ensembl = FALSE,
                          set.xlim = NA,
                          set.ylim = NA,
                          p_value.type = "padj",
                          p.cutoff.x = 0.05,
                          legend.color = c("grey70", "#00A651", "#4169E1", "#CC0000")) {

  print(paste("Generating volcano plot:", x.name))

  if (p_value.type == "padj") {
    p_value.label = "-log10 adjusted p-value"
    suffix = "_FDR_4colour.pdf"
    p_value_legend = c("NS", "Log2 FC", "Adjusted p-value", "Adjusted p-value and log2 FC")
  } else {
    p_value.label = "-log10 p-value"
    suffix = "_Pval_4colour.pdf"
    p_value_legend = c("NS", "Log2 FC", "p-value", "p-value and log2 FC")
  }

  x.df = data.frame(x.df)
  x.df$GeneName = rownames(x.df)
  x.df = x.df[c("GeneName", setdiff(colnames(x.df), "GeneName"))]

  if (!p_value.type %in% colnames(x.df) || all(is.na(x.df[[p_value.type]]))) {
    message(paste("Skipping volcano for", x.name, "— column", p_value.type, "is absent or all NA"))
    return(invisible(NULL))
  }

  # Helper: replace text layers with italic equivalents
  Add.ItalicLabels = function(ev.plot, df, p_col, selected) {
    if (length(selected) == 0) {
      label.df = df[0, , drop = FALSE]
    } else if (!all(is.na(selected))) {
      label.df = df[df$GeneName %in% selected, , drop = FALSE]
    } else {
      label.df = df
    }

    # Always strip EnhancedVolcano's own text layers first
    ev.plot$layers = ev.plot$layers[!sapply(ev.plot$layers, function(l)
                                            inherits(l$geom, c("GeomText", "GeomLabel",
                             "GeomTextRepel", "GeomLabelRepel")))]

    if (nrow(label.df) == 0) return(ev.plot)

    label.df$neg_log10_p = -log10(label.df[[p_col]])

    ev.plot = ev.plot +
      ggrepel::geom_text_repel(data = label.df,
          aes(x = log2FoldChange, y = neg_log10_p, label = GeneName),
          fontface = "italic",
          size = 5.5,
          box.padding = 0.5,
          segment.size = 0.3,
          segment.color = "grey50",
          max.overlaps = Inf,
          inherit.aes = FALSE)
    return(ev.plot)
  }

  # 4-colour plot (NS / FC only / p-value only / both)
  ev.args = list(toptable = x.df,
      lab = x.df$GeneName,
      x = "log2FoldChange",
      y = p_value.type,
      title = x.name,
      subtitle = "",
      selectLab = label.genes,
      ylab = p_value.label,
      drawConnectors = TRUE,
      arrowheads = FALSE,
      legendLabels = p_value_legend,
      legendLabSize = 12,
      legendIconSize = 4,
      pCutoff = p.cutoff.x,
      FCcutoff = log2FC.cutoff,
      pointSize = 2.0,
      labSize = 0,
      gridlines.major = FALSE,
      gridlines.minor = FALSE,
      col = legend.color)

  if (!is.na(set.xlim)) ev.args$xlim = set.xlim
  if (!is.na(set.ylim)) ev.args$ylim = set.ylim

  Volcano.plot = do.call(EnhancedVolcano, ev.args)
  Volcano.plot = Add.ItalicLabels(Volcano.plot, x.df, p_value.type, label.genes)

  ggsave2(plot = Volcano.plot,
          filename = paste0(DEG.dir, "Volcano_", x.name, suffix),
          width = 8, height = 7, dpi = 700)
}

## SECTION 8: HEATMAPS

# Heatmap of DEGs or a selected gene list
Do.Heatmap.fun = function(trans.df, x.name, selected.name = "",
                          DEG.df = NULL, selected.genes = NULL,
                          reorder.col = TRUE,
                          height.x = 10,
                          width.x = 6,
                          set.rownames = TRUE,
                          set_gaps_rows = NULL,
                          set_gaps_cols = NULL,
                          order.samples = NULL,
                          hierarchical.clustering = FALSE,
                          hierarchical.clustering.rows = FALSE) {

  if (is.null(DEG.df) && is.null(selected.genes)) { print("Nothing to plot"); return(NA) }

  output.list = list()

  if (reorder.col) {
    trans.df = assay(trans.df)
    trans.df = trans.df[order(rowMeans(trans.df), decreasing = TRUE), ]
  } else {
    trans.df = assay(trans.df)
  }

  if (!is.null(order.samples)) {
    valid.samples = order.samples[order.samples %in% colnames(trans.df)]
    if (length(valid.samples) > 0) trans.df = trans.df[, valid.samples, drop = FALSE]
  }

  anno.colours = NA

  # DEG heatmaps
  if (!is.null(DEG.df) && is.null(selected.genes)) {

    if (nrow(DEG.df) <= 1) { print("Fewer than 2 DEGs — skipping heatmap"); return(NA) }

    DEG.index = match(DEG.df$GeneName, rownames(trans.df))
    DEG.index = DEG.index[!is.na(DEG.index)]

    if (length(DEG.index) == 0) { print("No DEGs found in transformed data"); return(NA) }

    if (!hierarchical.clustering) {
      heatmap.x = pheatmap(trans.df[DEG.index, ],
                           cluster_rows = FALSE, cluster_cols = FALSE,
                           show_rownames = set.rownames, show_colnames = TRUE,
                           annotation_col = NA, annotation_colors = anno.colours,
                           gaps_col = set_gaps_cols, gaps_row = set_gaps_rows,
                           scale = "row")
      ggsave2(plot = heatmap.x,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs"]] = heatmap.x
    }

    if (hierarchical.clustering) {
      heatmap.clustered = pheatmap(trans.df[DEG.index, ],
                                   cluster_rows = TRUE, cluster_cols = TRUE,
                                   show_rownames = set.rownames, show_colnames = TRUE,
                                   annotation_col = NA, annotation_colors = anno.colours,
                                   gaps_col = NULL,
                                   scale = "row")
      ggsave2(plot = heatmap.clustered,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs_clustered.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs_clustered"]] = heatmap.clustered
    }

    if (hierarchical.clustering.rows) {
      heatmap.clustered.rows = pheatmap(trans.df[DEG.index, ],
                                        cluster_rows = TRUE, cluster_cols = FALSE,
                                        show_rownames = set.rownames, show_colnames = TRUE,
                                        annotation_col = NA, annotation_colors = anno.colours,
                                        gaps_col = set_gaps_cols,
                                        scale = "row")
      ggsave2(plot = heatmap.clustered.rows,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs_rows_clustered.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs_clustered"]] = heatmap.clustered.rows
    }

  }

  # Selected gene heatmaps
  if (!is.null(selected.genes)) {

    sel.index = match(selected.genes, rownames(trans.df))
    sel.index = sel.index[!is.na(sel.index)]

    if (length(sel.index) == 0) { print("No selected genes found in data"); return(NA) }

    if (!hierarchical.clustering) {
      heatmap.x = pheatmap(trans.df[sel.index, ],
                           cluster_rows = FALSE, cluster_cols = FALSE,
                           show_rownames = set.rownames, show_colnames = TRUE,
                           annotation_col = NA, annotation_colors = anno.colours,
                           gaps_col = set_gaps_cols, gaps_row = set_gaps_rows,
                           scale = "row")
      ggsave2(plot = heatmap.x,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs"]] = heatmap.x
    }

    if (hierarchical.clustering) {
      heatmap.clustered = pheatmap(trans.df[sel.index, ],
                                   cluster_rows = TRUE, cluster_cols = TRUE,
                                   show_rownames = set.rownames, show_colnames = TRUE,
                                   annotation_col = NA, annotation_colors = anno.colours,
                                   gaps_col = NULL,
                                   scale = "row")
      ggsave2(plot = heatmap.clustered,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs_clustered.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs_clustered"]] = heatmap.clustered
    }

    if (hierarchical.clustering.rows) {
      heatmap.clustered.rows = pheatmap(trans.df[sel.index, ],
                                        cluster_rows = TRUE, cluster_cols = FALSE,
                                        show_rownames = set.rownames, show_colnames = TRUE,
                                        annotation_col = NA, annotation_colors = anno.colours,
                                        gaps_col = set_gaps_cols,
                                        scale = "row")
      ggsave2(plot = heatmap.clustered.rows,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs_rows_clustered.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs_clustered"]] = heatmap.clustered.rows
    }

  }

  return(output.list)
}

# Mean of the transformed expression per group, returned as a SummarizedExperiment
# so it can be passed to Do.Heatmap.fun() as trans.df
Compute.Group_Means = function(trans.x, group.vec, group.order = NULL) {

  mat = if (is(trans.x, "SummarizedExperiment")) assay(trans.x) else as.matrix(trans.x)

  # Input checks
  if (length(group.vec) != ncol(mat)) stop("group.vec must have one value per column of trans.x.")
  group.vec = as.character(group.vec)
  if (is.null(group.order)) group.order = unique(group.vec)
  if (!all(group.order %in% group.vec)) {
    stop(paste0("Groups not in group.vec: ", paste(setdiff(group.order, group.vec), collapse = ", ")))
  }

  mean.mat = sapply(group.order, function(g) rowMeans(mat[, group.vec == g, drop = FALSE]))
  colnames(mean.mat) = group.order
  return(SummarizedExperiment::SummarizedExperiment(assays = list(Mean = mean.mat)))
}

# Row z-score within each level of group.vec (e.g. per tissue)
Scale.Within_Group = function(mat.x, group.vec) {

  # Input checks
  if (length(group.vec) != ncol(mat.x)) stop("group.vec must have one value per column of mat.x.")
  group.vec = as.character(group.vec)

  out = mat.x
  for (g in unique(group.vec)) {
    idx = which(group.vec == g)
    sub = mat.x[, idx, drop = FALSE]
    z = (sub - rowMeans(sub)) / apply(sub, 1, sd)
    # Genes with no variation inside a group get 0 instead of NaN
    z[!is.finite(z)] = 0
    out[, idx] = z
  }
  return(out)
}

# Group x gene heatmap of group means (groups as rows, genes as columns), laid out like the
# figure panels: row z-score per gene, purple (low) to yellow (high) by default
Plot.Group_Mean.Heatmap = function(mean.x, gene.vec, x.name, row.labels = NULL,
    row.annotation = NULL, annotation.colors = NULL, gaps.row = NULL, already.scaled = FALSE,
    heat.colors = c("#4B3A8C", "#8E80C0", "#F5F3F2", "#F2E2A0", "#E8C95A"), scale.limit = 1.5,
    out.dir = DEG.dir, cell.size = 11, title.x = NULL) {

  mat = if (is(mean.x, "SummarizedExperiment")) assay(mean.x) else as.matrix(mean.x)

  # Input checks
  genes.found = gene.vec[gene.vec %in% rownames(mat)]
  if (length(genes.found) < 2) {
    message("Plot.Group_Mean.Heatmap: fewer than 2 genes found for ", x.name, " - skipped")
    return(invisible(NULL))
  }
  mat = mat[genes.found, , drop = FALSE]

  # Row z-score per gene across the groups (skipped when the input is already scaled)
  if (!already.scaled) {
    mat = (mat - rowMeans(mat)) / apply(mat, 1, sd)
    mat[!is.finite(mat)] = 0
  }
  plot.mat = t(mat)

  # Values outside the colour scale are set to its limits
  breaks.x = seq(-scale.limit, scale.limit, length.out = 101)
  plot.mat[plot.mat > scale.limit] = scale.limit
  plot.mat[plot.mat < -scale.limit] = -scale.limit

  if (is.null(row.labels)) row.labels = rownames(plot.mat)
  gene.labels = as.expression(lapply(colnames(plot.mat), function(g) bquote(italic(.(g)))))

  heatmap.x = pheatmap(plot.mat, cluster_rows = FALSE, cluster_cols = FALSE,
      color = colorRampPalette(heat.colors)(100), breaks = breaks.x,
      labels_row = row.labels, labels_col = gene.labels,
      annotation_row = row.annotation, annotation_colors = annotation.colors,
      annotation_names_row = FALSE, gaps_row = gaps.row, angle_col = 45,
      cellwidth = cell.size, cellheight = cell.size, border_color = "grey60",
      main = if (is.null(title.x)) gsub("_", " ", x.name) else title.x, silent = TRUE)

  ggsave2(plot = heatmap.x$gtable,
      filename = paste0(out.dir, "Heatmap_GroupMean_Figure_", x.name, ".pdf"),
      width = 3 + ncol(plot.mat) * cell.size / 72 * 1.1,
      height = 2.5 + nrow(plot.mat) * cell.size / 72 * 1.1,
      limitsize = FALSE, dpi = 700)

  return(invisible(list(heatmap = heatmap.x, z.matrix = plot.mat)))
}

## SECTION 9: VENN DIAGRAMS, JACCARD INDEX & SHARED DEGS

# Venn diagram of DEG overlap between comparisons
Create.DEG.Venn = function(res.list, comparison.names,
                           p.threshold = 0.05,
                           log2FC.threshold = log2FC.cutoff,
                           output.name = "Venn_Comparison",
                           output.dir.x = DEG.dir,
                           use.padj = FALSE,
                           max.comparisons = 5,
                           Venn.color = NULL) {

  library(ggvenn)

  if (length(comparison.names) < 2) stop("Need at least 2 comparisons.")
  if (length(comparison.names) > max.comparisons) {
    warning(paste("Limiting to first", max.comparisons, "comparisons."))
    comparison.names = comparison.names[1:max.comparisons]
  }

  gene.lists = list()
  for (comp.name in comparison.names) {
    if (!comp.name %in% names(res.list)) {
      warning(paste("Comparison", comp.name, "not found")); next
    }
    res = res.list[[comp.name]]

    if (use.padj) {
      p.col = res$padj
      threshold.label = paste0("FDR < ", p.threshold)
    } else {
      p.col = res$pvalue
      threshold.label = paste0("p < ", p.threshold)
    }

    # Apply both p-value and |log2FC| thresholds
    sig.mask = !is.na(p.col) & p.col < p.threshold &
      !is.na(res$log2FoldChange) & abs(res$log2FoldChange) >= log2FC.threshold
    sig.genes = rownames(res)[sig.mask]

    gene.lists[[comp.name]] = sig.genes
  }

  if (length(gene.lists) < 2) { warning("Not enough comparisons with genes."); return(NULL) }

  if (!is.null(Venn.color)) {
    if (length(Venn.color) < length(gene.lists)) {
      stop(paste0("Venn.color must have at least ", length(gene.lists),
                  " color(s) for ", length(gene.lists), " comparison(s)."))
    }
    fill.colors = Venn.color[1:length(gene.lists)]
  } else {
    fill.colors = brewer.pal(max(3, length(gene.lists)), "Set2")
  }

  # Encode both thresholds in the filename
  lfc.label = paste0("LFC", log2FC.threshold)
  filename = paste0(output.dir.x, output.name, "_",
                    gsub("\\.", "", gsub(" ", "_", threshold.label)),
                    "_", lfc.label, ".pdf")

  if (length(gene.lists) <= 4) {
    p = ggvenn(gene.lists,
               fill_color = fill.colors,
               stroke_size = 0.5,
               set_name_size = 3.8,
               text_size = 3.2,
               show_percentage = TRUE) +
      labs(title = output.name,
           subtitle = paste0(threshold.label, "  |log₂FC| ≥ ", log2FC.threshold)) +
      theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40"))
    ggsave2(plot = p, filename = filename, width = 7, height = 5.5, dpi = 700)
  }

  cat("Venn diagram saved:", filename, "\n")
  result = list(gene.lists = gene.lists, filename = filename)
  return(invisible(result))
}

# Jaccard index of DEG overlap between comparisons
Compute_Jaccard.DEG = function(deg.list.x,
                               label.map = NULL) {

  gene.sets = lapply(deg.list.x, function(df) {
    if (is.null(df) || nrow(df) == 0) return(character(0))
    if ("GeneName" %in% colnames(df)) return(as.character(df$GeneName))
    warning("No GeneName column found — returning empty gene set")
    return(character(0))
  })

  if (!is.null(label.map)) {
    matched = names(label.map)[names(label.map) %in% names(gene.sets)]
    if (length(matched) > 0)
      names(gene.sets)[match(matched, names(gene.sets))] = label.map[matched]
  }

  n = length(gene.sets)
  nms = names(gene.sets)

  j.mat = matrix(NA_real_, n, n, dimnames = list(nms, nms))
  c.mat = matrix(NA_integer_, n, n, dimnames = list(nms, nms))
  u.mat = matrix(NA_integer_, n, n, dimnames = list(nms, nms))

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      a = gene.sets[[i]]; b = gene.sets[[j]]
      inter = length(intersect(a, b))
      uni = length(union(a, b))
      j.mat[i, j] = if (uni == 0) 0 else inter / uni
      c.mat[i, j] = as.integer(inter)
      u.mat[i, j] = as.integer(uni)
    }
  }
  diag(j.mat) = 1L

  n.deg = setNames(lengths(gene.sets), nms)

  message("Compute_Jaccard.DEG — ", n, " comparisons")
  for (nm in nms) message("  ", nm, ": ", n.deg[nm], " DEGs")

  return(list(jaccard.mat = j.mat,
              count.mat = c.mat,
              union.mat = u.mat,
              n.deg = n.deg))
}

# Plot a Jaccard index matrix as a heatmap
Plot.Jaccard.DEG = function(jac.out,
                            x.name = "DEG_Jaccard",
                            out.dir = DEG.dir,
                            col.low = "#f7f7f7",
                            col.high = "#1a6696",
                            fontsize = 12,
                            width.x = 7,
                            height.x = 6,
                            save.xlsx = TRUE,
                            lower.tri.only = FALSE) {

  jac.mat = jac.out$jaccard.mat
  count.mat = jac.out$count.mat
  union.mat = jac.out$union.mat
  n.deg = jac.out$n.deg
  n = nrow(jac.mat)

  # Axis labels: comparison name + DEG count
  axis.labels = paste0(rownames(jac.mat), "\n(n = ", n.deg[rownames(jac.mat)], ")")

  # Mask for lower-triangle-only display
  show.cell = matrix(TRUE, n, n, dimnames = dimnames(jac.mat))
  if (lower.tri.only) {
    show.cell = lower.tri(show.cell, diag = FALSE)
    jac.mat[!show.cell] = NA_real_
  }

  # Cell text: "J = x.xx" off-diagonal, "-" on diagonal
  cell.labels = matrix("", n, n, dimnames = dimnames(jac.mat))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      cell.labels[i, j] = if (i == j) "—" else sprintf("J = %.2f", jac.out$jaccard.mat[i, j])
    }
  }

  # Colour scale
  col.fun = circlize::colorRamp2(c(0, 0.25, 0.5, 1),
      colorRampPalette(c(col.low, col.high))(4))

  # Cell rendering
  cell.fun = function(j, i, x, y, width, height, fill) {

    # Hidden cells (upper triangle + diagonal when lower.tri.only): draw nothing
    if (lower.tri.only && !show.cell[i, j]) return(invisible(NULL))

    if (i == j) {
      # Diagonal: grey rectangle + em dash (only reached when NOT lower.tri.only)
      grid::grid.rect(x = x, y = y, width = width, height = height,
                      gp = grid::gpar(fill = "#d9d9d9", col = "white", lwd = 2))
      grid::grid.text(cell.labels[i, j], x = x, y = y,
                      gp = grid::gpar(fontsize = fontsize - 1, col = "grey60"))
    } else {
      grid::grid.rect(x = x, y = y, width = width, height = height,
                      gp = grid::gpar(fill = fill, col = "white", lwd = 2))
      grid::grid.text(cell.labels[i, j], x = x, y = y,
          gp = grid::gpar(fontsize = fontsize - 1,
              fontface = "bold",
              col = ifelse(jac.out$jaccard.mat[i, j] > 0.5, "white", "grey15")))
    }
  }

  # Build heatmap
  ht = ComplexHeatmap::Heatmap(jac.mat,
      name = "Jaccard\nIndex",
      col = col.fun,
      na_col = "white",
      cell_fun = cell.fun,
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      row_labels = axis.labels,
      column_labels = axis.labels,
      row_names_side = "left",
      row_names_gp = grid::gpar(fontsize = fontsize),
      column_names_gp = grid::gpar(fontsize = fontsize),
      column_names_rot = 45,
      rect_gp = if (lower.tri.only)
                               grid::gpar(type = "none")
      else
                               grid::gpar(col = "white", lwd = 2),
      heatmap_legend_param = list(at = c(0, 0.25, 0.5, 0.75, 1),
          labels = c("0", "0.25", "0.50", "0.75", "1.00"),
          legend_height = grid::unit(3, "cm"),
          title_gp = grid::gpar(fontsize = fontsize - 1, fontface = "bold"),
          labels_gp = grid::gpar(fontsize = fontsize - 2)),
      column_title = character(0))

  padding = grid::unit(c(4, 4, 4, 4), "mm")

  # Save PDF
  pdf.path = paste0(out.dir, "Jaccard_", x.name, ".pdf")
  pdf(pdf.path, width = width.x, height = height.x)
  ComplexHeatmap::draw(ht, padding = padding)
  dev.off()

  # Save PNG (600 dpi)
  png.path = paste0(out.dir, "Jaccard_", x.name, ".png")
  png(png.path, width = width.x * 600, height = height.x * 600, res = 600)
  ComplexHeatmap::draw(ht, padding = padding)
  dev.off()

  # Save xlsx (always the FULL matrix, not the masked one)
  if (save.xlsx) {
    full.jac = jac.out$jaccard.mat
    wb = openxlsx::createWorkbook()
    Add.Styled.Sheet(wb, "Jaccard_Index",
                     cbind(Comparison = rownames(full.jac), as.data.frame(round(full.jac, 4))))
    Add.Styled.Sheet(wb, "Intersection_n",
                     cbind(Comparison = rownames(count.mat), as.data.frame(count.mat)))
    Add.Styled.Sheet(wb, "Union_n",
                     cbind(Comparison = rownames(union.mat), as.data.frame(union.mat)))
    Add.Styled.Sheet(wb, "DEG_counts",
                     data.frame(Comparison = names(n.deg), N_DEGs = as.integer(n.deg)))
    openxlsx::saveWorkbook(wb,
                           file = paste0(out.dir, "Jaccard_", x.name, "_tables.xlsx"),
                           overwrite = TRUE)
  }

  message("Plot.Jaccard.DEG — saved: ", pdf.path)
  return(invisible(ht))
}

# log2FC scatter of genes that are DEGs in both of two comparisons
Plot.Shared.DEG.Scatter = function(df.A, df.B, name.A, name.B,
                                   p.col = c("padj", "pvalue"),
                                   lfc.cutoff.x = log2FC.cutoff,
                                   lfc.label.x = "log2FC",
                                   label.top.n = 30, # Inf = label all
                                   min.n = 3,
                                   out.dir.x) {

  p.col = match.arg(p.col)
  cutoff.x = if (p.col == "padj") p.adj.cutoff else p.value.cutoff
  label.tag = if (p.col == "padj") "FDR" else "Pval"
  p.label = if (p.col == "padj") paste0("FDR < ", cutoff.x) else paste0("p < ", cutoff.x)

  # Significant genes in each table
  Sig = function(df) {
    df = as.data.frame(df)
    df$GeneName = rownames(df)
    df[which(df[[p.col]] < cutoff.x & abs(df$log2FoldChange) > lfc.cutoff.x),
       c("GeneName", "log2FoldChange")]
  }
  df.m = merge(setNames(Sig(df.A), c("GeneName", "LFC_A")),
               setNames(Sig(df.B), c("GeneName", "LFC_B")),
               by = "GeneName")

  df.m$Direction = ifelse(df.m$LFC_A > 0 & df.m$LFC_B > 0, "Both Up",
                          ifelse(df.m$LFC_A < 0 & df.m$LFC_B < 0, "Both Down", "Discordant"))

  # Stats row (NA when skipped)
  n = nrow(df.m)
  ok = n >= min.n
  rho = if (ok) cor.test(df.m$LFC_A, df.m$LFC_B, method = "spearman", exact = FALSE) else NULL
  fit = if (ok) lm(LFC_B ~ LFC_A, data = df.m) else NULL
  stats = data.frame(Comparison_A = name.A,
                     Comparison_B = name.B,
                     P_type = p.col,
                     N_shared = n,
                     N_both_up = sum(df.m$Direction == "Both Up"),
                     N_both_down = sum(df.m$Direction == "Both Down"),
                     N_discordant = sum(df.m$Direction == "Discordant"),
                     Spearman_rho = if (ok) unname(rho$estimate) else NA,
                     Spearman_p = if (ok) rho$p.value else NA,
                     Slope_B_on_A = if (ok) unname(coef(fit)[2]) else NA,
                     R2 = if (ok) summary(fit)$r.squared else NA)

  if (!ok) {
    message("Skipping ", label.tag, " ", name.A, " x ", name.B, ": only ", n, " shared DEG(s)")
    return(list(merged = df.m, plot = NULL, stats = stats))
  }

  # Labels: top N by largest |log2FC|
  top = head(df.m$GeneName[order(-pmax(abs(df.m$LFC_A), abs(df.m$LFC_B)))], label.top.n)
  df.m$Label = ifelse(df.m$GeneName %in% top, df.m$GeneName, "")

  p = ggplot(df.m, aes(LFC_A, LFC_B, colour = Direction)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE,
                colour = "black", fill = "grey85", linewidth = 0.8) +
    ggrepel::geom_text_repel(aes(label = Label), colour = "black", size = 3.2,
                             fontface = "italic", max.overlaps = Inf,
                             segment.size = 0.3, box.padding = 0.4, seed = 42) +
    scale_colour_manual(values = c("Both Up" = "#CC0000", "Both Down" = "#0000FF",
                                   "Discordant" = "#FF8C00")) +
    labs(x = paste0(lfc.label.x, " (", name.A, ")"),
         y = paste0(lfc.label.x, " (", name.B, ")"),
         title = paste0("DEGs only (", label.tag, "): ", name.A, " x ", name.B),
         subtitle = sprintf("Spearman rho = %.3f, R2 = %.3f, p = %.3g\nn = %d genes (DEGs in both, %s)",
                            stats$Spearman_rho, stats$R2, stats$Spearman_p, n, p.label)) +
    theme_cowplot() +
    theme(legend.position = "bottom",
          plot.title = element_text(size = 10),
          plot.subtitle = element_text(size = 8, colour = "grey30", lineheight = 1.1))

  ggsave2(plot = p, width = 6.5, height = 7.2, dpi = 700,
          filename = paste0(out.dir.x, "Scatter_DEGsOnly_", label.tag, "_", name.A, "_vs_", name.B, ".pdf"))

  df.m$Label = NULL
  list(merged = df.m, plot = p, stats = stats)
}

## SECTION 10: GO BP ENRICHMENT

# OrgDb annotation object of the species ("Human" or "Mouse")
Get.OrgDb = function(Species.ref = Ensembl.species) {
  pkg = c(Human = "org.Hs.eg.db", Mouse = "org.Mm.eg.db")[Species.ref]
  if (is.na(pkg)) stop("Species.ref must be 'Human' or 'Mouse'")
  if (!requireNamespace(pkg, quietly = TRUE)) stop(paste0("Install ", pkg, ": BiocManager::install('", pkg, "')"))
  return(getExportedValue(pkg, pkg))
}

# Shared plotting and table engine for the GO BP enrichment
Plot.Enrichment = function(res.list,
                           x.name,
                           DEG.df,
                           out.dir,
                           prefix,
                           number.show = 10,
                           count.cutoff = 3,
                           compare.obj = NULL,
                           scale.color = c("#CC0000", "grey80"),
                           gradient.color = c("#3C5488FF", "white", "#CC0000")) {

  # Shared FC vector
  fc.vec = setNames(DEG.df$log2FoldChange, DEG.df$GeneName)
  fc.limit = ceiling(max(abs(fc.vec), na.rm = TRUE))

  n.treeplot.cluster = 3

  gradient.color = c("Upregulated" = gradient.color[3],
                     "Zero" = gradient.color[2],
                     "Downregulated" = gradient.color[1])

  # Per-slot plots: dotplot, barplot, heatplot, upsetplot, goplot, volplot
  for (i in names(res.list)) {

    if (i == "Compare") next

    res.i = res.list[[i]]
    if (is.null(res.i) || nrow(res.i@result) == 0) {
      message(sprintf("  [%s] No terms for %s — skipping plots", prefix, i)); next
    }

    enrich.x = clusterProfiler::filter(res.i, Count >= count.cutoff)
    if (nrow(enrich.x) == 0) {
      message(sprintf("  [%s] No terms pass count cutoff for %s — skipping plots",
                      prefix, i)); next
    }

    # Dotplot
    i.dotplot = enrichplot::dotplot(enrich.x, showCategory = number.show,
                                    x = "GeneRatio", color = "p.adjust") +
      scale_colour_gradient(low = scale.color[1], high = scale.color[2],
                            name = "Adjusted\np-value") +
      labs(title = paste0(prefix, " — ", i, " — ", x.name)) +
      theme_cowplot() +
      theme(axis.text.y = element_text(size = 9))
    ggsave2(plot = i.dotplot,
            filename = paste0(out.dir, "Dotplot_", prefix, "_", x.name, "_", i, ".pdf"),
            height = max(4, nrow(i.dotplot$data) * 0.55 + 1.5),
            width = 7.5, dpi = 700)

    # Barplot
    i.barplot = barplot(enrich.x, showCategory = number.show, x = "Count") +
      scale_fill_gradient(low = scale.color[1], high = scale.color[2],
                          name = "Adjusted\np-value") +
      labs(title = paste0(prefix, " — ", i, " — ", x.name)) +
      theme_cowplot() +
      theme(axis.text.y = element_text(size = 9))
    ggsave2(plot = i.barplot,
            filename = paste0(out.dir, "Barplot_", prefix, "_", x.name, "_", i, ".pdf"),
            height = max(4, nrow(i.barplot$data) * 0.55 + 1.5),
            width = 8, dpi = 700)

    # Heatplot
    n.cats = min(number.show, nrow(res.i@result))
    n.genes = length(unique(unlist(strsplit(head(res.i@result$geneID, n.cats), "/"))))

    i.heatplot = suppressWarnings(enrichplot::heatplot(enrich.x, showCategory = number.show,
                                                       foldChange = fc.vec) +
                                  scale_fill_gradient2(low = gradient.color[1], mid = gradient.color[2], high = gradient.color[3],
                               midpoint = 0, limits = c(-fc.limit, fc.limit),
                               na.value = "grey88",
                               name = expression(log[2]~"FC")) +
                                  theme_cowplot() +
                                  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1,
                                                                   size = 7.5, face = "italic"),
                axis.text.y = element_text(size = 9),
                axis.title = element_blank(),
                legend.title = element_text(size = 9),
                legend.text = element_text(size = 8),
                plot.title = element_text(size = 11, face = "bold"),
                panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3)) +
                                  labs(title = paste0(prefix, " heatplot — ", i, " — ", x.name)))
    ggsave2(plot = i.heatplot,
            filename = paste0(out.dir, "Heatplot_", prefix, "_", x.name, "_", i, ".pdf"),
            width = max(8, n.genes * 0.18 + 3),
            height = max(3, n.cats * 0.45 + 2),
            limitsize = FALSE,
            dpi = 700)

    # Upsetplot
    if (nrow(enrich.x) >= 2) {
      tryCatch({
        i.upsetplot = enrichplot::upsetplot(enrich.x, n = min(number.show, 10)) +
          labs(title = paste0(prefix, " upsetplot — ", i, " — ", x.name)) +
          theme_cowplot() +
          theme(plot.title = element_text(size = 11, face = "bold"))
        ggsave2(plot = i.upsetplot,
                filename = paste0(out.dir, "Upsetplot_", prefix, "_", x.name, "_", i, ".pdf"),
                width = 10, height = 6, dpi = 700)
      }, error = function(e) message(sprintf("  [upsetplot %s] Skipped for %s — %s: %s",
                                             prefix, x.name, i, conditionMessage(e))))
    } else {
      message(sprintf("  [upsetplot %s] Skipped for %s — %s: fewer than 2 terms",
                      prefix, x.name, i))
    }

    # goplot
    if (prefix == "GO_BP") {
      tryCatch({
        i.goplot = enrichplot::goplot(enrich.x, showCategory = number.show,
                                      color = "p.adjust") +
          labs(title = paste0(prefix, " goplot — ", i, " — ", x.name)) +
          scale_colour_gradient(low = scale.color[1], high = scale.color[2],
                                name = "Adjusted\np-value")
        ggsave2(plot = i.goplot,
                filename = paste0(out.dir, "Goplot_", prefix, "_", x.name, "_", i, ".pdf"),
                width = 12, height = 10, dpi = 700)
      }, error = function(e) message(sprintf("  [goplot %s] Skipped for %s — %s: %s",
                                             prefix, x.name, i, conditionMessage(e))))
    }

    # volplot (volcano plot for ORA)
    tryCatch({
      i.volplot = enrichplot::volplot(enrich.x, showCategory = number.show) +
        scale_colour_gradient(low = scale.color[1], high = scale.color[2],
                              name = "Adjusted\np-value") +
        labs(title = paste0(prefix, " volplot — ", i, " — ", x.name)) +
        theme_cowplot() +
        theme(axis.text.y = element_text(size = 9))
      ggsave2(plot = i.volplot,
              filename = paste0(out.dir, "Volplot_", prefix, "_", x.name, "_", i, ".pdf"),
              width = 8, height = 7, dpi = 700)
    }, error = function(e) message(sprintf("  [volplot %s] Skipped for %s — %s: %s",
                                           prefix, x.name, i, conditionMessage(e))))
  }

  # Treeplot - All slot only
  if (!is.null(res.list$All)) {

    n.sig = nrow(res.list$All@result[res.list$All@result$p.adjust <= padj.value.GO, ])
    n.show = min(number.show, n.sig)

    if (n.sig > n.treeplot.cluster) {
      tryCatch({
        tree.all = enrichplot::pairwise_termsim(res.list$All)
        if (nrow(tree.all@termsim) <= n.treeplot.cluster) {
          message(sprintf("  [treeplot %s] Skipped for %s — termsim too small (n = %d)",
                          prefix, x.name, nrow(tree.all@termsim)))
        } else {
          i.treeplot = enrichplot::treeplot(tree.all, showCategory = n.show,
                                            nCluster = n.treeplot.cluster,
                                            hilight = TRUE) +
            labs(title = paste0(prefix, " treeplot — All — ", x.name)) +
            theme_cowplot()
          ggsave2(plot = i.treeplot,
                  filename = paste0(out.dir, "Treeplot_", prefix, "_All_", x.name, ".pdf"),
                  height = 10, width = 14, dpi = 700)
        }
      }, error = function(e) message(sprintf("  [treeplot %s] Skipped for %s: %s",
                                             prefix, x.name, conditionMessage(e))))
    } else {
      message(sprintf("  [treeplot %s] Skipped for %s — too few sig terms (n = %d)",
                      prefix, x.name, n.sig))
    }
  }

  # compareCluster plots
  if (!is.null(compare.obj)) {

    enrich.cmp = clusterProfiler::filter(compare.obj, Count >= count.cutoff)

    tryCatch({
      i.dotplot.cmp = dotplot(enrich.cmp, by = "Count") +
        theme_cowplot() +
        labs(title = paste0(prefix, " Up vs Down — ", x.name))
      ggsave2(plot = i.dotplot.cmp,
              filename = paste0(out.dir, "Dotplot_", prefix, "_", x.name, "_UpDown.pdf"),
              height = max(4, nrow(i.dotplot.cmp$data) * 0.55 + 1.5),
              width = 7.5, dpi = 700)
    }, error = function(e) message(sprintf("  [compare dotplot %s] Skipped for %s: %s",
                                           prefix, x.name, conditionMessage(e))))

    # Mirrored directional barplot
    cmp.df = compare.obj@compareClusterResult
    cmp.df$Log10_padj = -log10(cmp.df$p.adjust)
    cmp.df$Log10_padj[cmp.df$Cluster == "Downregulated"] =
      -abs(cmp.df$Log10_padj[cmp.df$Cluster == "Downregulated"])
    cmp.df = cmp.df[order(cmp.df$Log10_padj, decreasing = TRUE), ]
    cmp.df = cmp.df[cmp.df$Count >= count.cutoff, ]
    cmp.df = cmp.df[cmp.df$p.adjust <= padj.value.GO, ]

    if (nrow(cmp.df) > 0) {
      df.mirror = rbind(head(cmp.df, number.show), tail(cmp.df, number.show))
      df.mirror = df.mirror[!duplicated(df.mirror$Description), ]
      log10.min = round(min(df.mirror$Log10_padj) - 1)
      log10.max = round(max(df.mirror$Log10_padj) + 1)

      i.barplot.dir = ggplot(df.mirror,
                             aes(x = reorder(Description, Log10_padj),
                                 y = Log10_padj, fill = Cluster)) +
        geom_col(colour = "white", linewidth = 0.25) +
        scale_fill_manual(values = gradient.color[c("Upregulated", "Downregulated")]) +
        geom_hline(yintercept = 0, colour = "black", linewidth = 0.5) +
        ylim(log10.min, log10.max) +
        coord_flip() +
        scale_x_discrete(position = "top") +
        labs(x = NULL,
             y = expression(-log[10]~"(adj. p-value)"),
             title = paste0(prefix, " directional — ", x.name),
             fill = "Direction") +
        theme_cowplot()
      ggsave2(plot = i.barplot.dir,
              filename = paste0(out.dir, "Barplot_", prefix, "_", x.name,
                                "_UpDown_directional.pdf"),
              height = 7, width = 9, dpi = 700)
    }
  }

  return(invisible(NULL))
}

# GO enrichment (clusterProfiler) on a DEG list
Do.GO_enrichment = function(DEG.df, x.name, number.GOs = 10, count.cutoff = 3,
                            LRT.input = FALSE, Species.ref = Ensembl.species,
                            split.up_down = FALSE, universe.x = NULL,
                            custom.col.scale = c("#CC0000", "grey80"),
                            custom.gradient.scale = c("#3C5488FF", "white", "#CC0000")) {


  if (nrow(DEG.df) < count.cutoff) {
    print("No DEGs to analyse or fewer than count cutoff"); return(NA)
  }

  print(paste(nrow(DEG.df), if (LRT.input) "DEGs from LRT" else "DEGs from Wald's test"))

  up.df = DEG.df[DEG.df$regulation == "Upregulated", ]
  down.df = DEG.df[DEG.df$regulation == "Downregulated", ]
  print(paste(nrow(up.df), "upregulated |", nrow(down.df), "downregulated"))

  if (Species.ref == "Human") Species.ref = "org.Hs.eg.db"
  else if (Species.ref == "Mouse") Species.ref = "org.Mm.eg.db"

  universe.genes = if (!is.null(universe.x)) {
    print(paste("Using provided universe of", length(universe.x), "gene symbols"))
    universe.x
  } else { warning("No universe provided."); NULL }

  # All genes
  enrichGO.all = enrichGO(DEG.df$GeneName, OrgDb = Species.ref, ont = "BP", keyType = "SYMBOL",
      readable = TRUE, pvalueCutoff = padj.value.GO, qvalueCutoff = q.value.GO,
      universe = universe.genes)

  if (is.null(enrichGO.all) || nrow(enrichGO.all@result) == 0 ||
      nrow(enrichGO.all@result[enrichGO.all@result$p.adjust <= padj.value.GO, ]) == 0) {
    print(paste("No significant GO BP terms for", x.name, "— returning NULL"))
    return(NULL)
  }

  enrichGO.res.list = list(All = enrichGO.all)

  # compareCluster Up vs Down
  enrichGO.compare = NULL
  if (nrow(up.df) >= count.cutoff && nrow(down.df) >= count.cutoff) {
    enrichGO.compare = tryCatch(compareCluster(geneClusters = GeneName ~ regulation, data = DEG.df,
                                               fun = "enrichGO", OrgDb = Species.ref,
                                               keyType = "SYMBOL", ont = "BP",
                                               pAdjustMethod = "BH",
                                               pvalueCutoff = padj.value.GO, qvalueCutoff = q.value.GO,
                                               universe = universe.genes),
        error = function(e) { message("[compareCluster GO] Failed: ", e$message); NULL })
    if (!is.null(enrichGO.compare)) {
      cmp.df = enrichGO.compare@compareClusterResult
      if (nrow(cmp.df[cmp.df$p.adjust <= padj.value.GO & cmp.df$Count >= count.cutoff, ]) >= 1)
        enrichGO.res.list$Compare = enrichGO.compare
    }
  }

  # Split up/down if requested
  if (split.up_down) {
    for (direction in c("Up", "Down")) {
      sub.df = if (direction == "Up") up.df else down.df
      if (nrow(sub.df) > count.cutoff) {
        enrich.x = enrichGO(sub.df$GeneName, OrgDb = Species.ref, ont = "BP",
                            keyType = "SYMBOL", readable = TRUE,
                            pvalueCutoff = padj.value.GO, qvalueCutoff = q.value.GO,
                            universe = universe.genes)
        if (!is.null(enrich.x) &&
            nrow(enrich.x@result[enrich.x@result$p.adjust <= padj.value.GO, ]) >= 1)
          enrichGO.res.list[[direction]] = enrich.x
      }
    }
  }

  # Workbook
  wb = openxlsx::createWorkbook()
  Add.Styled.Sheet(wb, "GO_BP_All", enrichGO.all@result)
  if (!is.null(enrichGO.compare))
    Add.Styled.Sheet(wb, "GO_BP_UpDown", enrichGO.compare@compareClusterResult)
  openxlsx::saveWorkbook(wb,
                         file = paste0(GO.dir, "GO_BP_", x.name, "_tables.xlsx"),
                         overwrite = TRUE)

  # Plots via shared engine
  Plot.Enrichment(res.list = enrichGO.res.list,
                  x.name = x.name,
                  DEG.df = DEG.df,
                  out.dir = GO.dir,
                  prefix = "GO_BP",
                  number.show = number.GOs,
                  count.cutoff = count.cutoff,
                  compare.obj = enrichGO.compare,
                  scale.color = custom.col.scale,
                  gradient.color = custom.gradient.scale)

  return(enrichGO.res.list)
}

# Hand-picked terms from a GO enrichResult
Plot.CuratedEnrichment = function(enrich.obj, DEG.df.x, select.terms, x.name = "Comparison",
    prefix = "GO", out.dir = GO.dir, number.show = 15, up.col = "#CC0000", down.col = "#3C5488",
    low.col = "grey80", high.col = "#CC0000") {

  # Input checks
  if (is.null(enrich.obj) || !isS4(enrich.obj)) {
    message("Plot.CuratedEnrichment: no enrichment object for ", x.name, " - skipped")
    return(invisible(NULL))
  }

  # Match each selected term on ID or Description
  select.terms = unique(trimws(select.terms))
  res = enrich.obj@result
  term.found = select.terms %in% res$ID | select.terms %in% res$Description
  missing.terms = select.terms[!term.found]
  if (length(missing.terms) > 0) {
    message("Plot.CuratedEnrichment: ", length(missing.terms), " term(s) not in results for ",
        x.name, ": ", paste(missing.terms, collapse = "; "))
  }

  res = res[res$ID %in% select.terms | res$Description %in% select.terms, , drop = FALSE]
  if (nrow(res) == 0) {
    message("Plot.CuratedEnrichment: none of the curated terms found - skipped")
    return(invisible(NULL))
  }
  res = head(res[order(res$p.adjust), ], number.show)

  ratio = strsplit(as.character(res$GeneRatio), "/")
  res$GeneRatio.num = sapply(ratio, function(r) as.numeric(r[1]) / as.numeric(r[2]))
  res$neglog10.padj = -log10(res$p.adjust)

  # Up- and down-regulated DEGs in each term
  up.genes = DEG.df.x$GeneName[DEG.df.x$regulation == "Upregulated"]
  down.genes = DEG.df.x$GeneName[DEG.df.x$regulation == "Downregulated"]
  term.genes = strsplit(res$geneID, "/")
  res$N_up = sapply(term.genes, function(g) sum(g %in% up.genes))
  res$N_down = sapply(term.genes, function(g) sum(g %in% down.genes))
  res$Description = factor(res$Description, levels = rev(res$Description))

  p.dot = ggplot(res, aes(x = GeneRatio.num, y = Description)) +
    geom_point(aes(size = Count, colour = neglog10.padj)) +
    scale_colour_gradient(low = low.col, high = high.col, name = expression(-log[10]~"padj")) +
    scale_size_continuous(range = c(3, 8)) +
    labs(x = "Gene ratio", y = NULL, title = paste0(prefix, " (curated) - ", x.name)) +
    theme_cowplot() +
    theme(axis.text.y = element_text(size = 10))

  bar.df = rbind(data.frame(Description = res$Description, Direction = "Up", N = res$N_up),
      data.frame(Description = res$Description, Direction = "Down", N = -res$N_down))
  p.bar = ggplot(bar.df, aes(x = N, y = Description, fill = Direction)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    scale_fill_manual(values = c(Up = up.col, Down = down.col)) +
    scale_x_continuous(labels = abs) +
    labs(x = "DEGs in term (down | up)", y = NULL) +
    theme_cowplot() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

  # The same barplot with term names, saved on its own
  p.bar.labelled = p.bar +
    labs(title = paste0(prefix, " (curated) - ", x.name)) +
    theme(axis.text.y = element_text(size = 10), axis.ticks.y = element_line())

  p.comb = cowplot::plot_grid(p.dot, p.bar, nrow = 1, rel_widths = c(2.2, 1), align = "h", axis = "tb")

  file.stub = paste0(out.dir, "Curated_", prefix, "_", gsub(" ", "_", x.name))
  height.x = max(4, nrow(res) * 0.4 + 1.8)
  ggsave2(plot = p.dot, filename = paste0(file.stub, "_dotplot.pdf"), width = 8, height = height.x, dpi = 700)
  ggsave2(plot = p.bar.labelled, filename = paste0(file.stub, "_barplot.pdf"), width = 8, height = height.x, dpi = 700)
  ggsave2(plot = p.comb, filename = paste0(file.stub, "_combined.pdf"), width = 12, height = height.x, dpi = 700)

  wb = openxlsx::createWorkbook()
  out.df = res
  out.df$Description = as.character(out.df$Description)
  Add.Styled.Sheet(wb, "Curated_terms", out.df)
  Add.Styled.Sheet(wb, "Not_in_results", data.frame(Term = missing.terms))
  openxlsx::saveWorkbook(wb, file = paste0(file.stub, "_table.xlsx"), overwrite = TRUE)

  return(invisible(list(table = res, missing = missing.terms, dotplot = p.dot,
      barplot = p.bar.labelled, combined = p.comb)))
}

## SECTION 11: LOAD SAVED PIPELINE OBJECTS

# Path to the most recent dds_<group.key>.rds written by the PNA vs vehicle pipeline
# Output folders start with Output_<Genotype>_<Tissue>_<yymmdd>; the newest file is used.
Find.Group_DDS = function(group.key, root = ".") {
  dirs = list.dirs(root, recursive = FALSE, full.names = TRUE)
  dirs = dirs[grepl(paste0("^Output_", group.key, "_[0-9]{6}"), basename(dirs))]
  rds = file.path(dirs, "2_DEG", paste0("dds_", group.key, ".rds"))
  rds = rds[file.exists(rds)]
  if (length(rds) == 0) {
    stop(paste0("No dds_", group.key, ".rds under '", root, "'. Run the PNA vs vehicle pipeline for this group or set dds.path.override."))
  }
  if (length(rds) > 1) message(group.key, ": ", length(rds), " runs found - using the most recent")
  return(rds[which.max(file.mtime(rds))])
}

# dds of one group: from analysis.results in this R session, a given path, or the newest saved run
# fit.model = TRUE fits a dds that was saved before DESeq() (older runs)
Load.Group_DDS = function(group.key, path.override = NULL, use.session = TRUE, root = ".", fit.model = TRUE) {

  dds.x = NULL
  if (use.session && exists("analysis.results", envir = .GlobalEnv)) {
    session.res = get("analysis.results", envir = .GlobalEnv)
    if (group.key %in% names(session.res)) {
      message(group.key, ": using dds from analysis.results (this session)")
      dds.x = session.res[[group.key]]$dds
    }
  }
  if (is.null(dds.x)) {
    path.x = if (!is.null(path.override)) path.override else Find.Group_DDS(group.key, root = root)
    message(group.key, ": reading ", path.x)
    dds.x = readRDS(path.x)
  }

  if (fit.model && !"dispersion" %in% colnames(mcols(dds.x))) {
    message(group.key, ": dds has no fitted model - running DESeq()")
    dds.x = DESeq(dds.x)
  }
  return(dds.x)
}

## SECTION 12: WT VS KO OVERLAP OF THE PNA RESPONSE

# Run one step and return NULL with a message when it fails, so one failed step does not stop the script
Run.Safely = function(expr, label) {
  tryCatch(expr, error = function(e) { message(label, " failed: ", e$message); NULL })
}

# WT and KO counts of one tissue in one dds with design ~ Genotype + Treatment + Genotype:Treatment
Build.Interaction_DDS = function(dds.WT, dds.KO, group.levels, fit.model = TRUE) {

  genes.x = intersect(rownames(dds.WT), rownames(dds.KO))
  cts.x = cbind(counts(dds.WT)[genes.x, ], counts(dds.KO)[genes.x, ])
  if (anyDuplicated(colnames(cts.x))) stop("Duplicate sample IDs between the WT and KO dds")

  # Convert to data.frame first, then intersect: as.data.frame() renames syntactically invalid
  # columns (e.g. "RNA_ng/ul" -> "RNA_ng.ul"), so names taken from colData() would not all exist
  cd.WT = as.data.frame(colData(dds.WT))
  cd.KO = as.data.frame(colData(dds.KO))
  cd.cols = setdiff(intersect(colnames(cd.WT), colnames(cd.KO)), c("sizeFactor", "replaceable"))
  if (!"Group" %in% cd.cols) stop("No shared 'Group' column in the WT and KO colData")
  cd.x = rbind(cd.WT[, cd.cols, drop = FALSE], cd.KO[, cd.cols, drop = FALSE])
  cd.x[] = lapply(cd.x, function(x) if (is.factor(x)) as.character(x) else x)
  rownames(cd.x) = colnames(cts.x)

  cd.x$Genotype = factor(sub("_.*$", "", cd.x$Group), levels = c("WT", "KO"))
  cd.x$Treatment = factor(ifelse(grepl("_veh$", cd.x$Group), "veh", "PNA"), levels = c("veh", "PNA"))
  cd.x$Group = factor(cd.x$Group, levels = group.levels)
  print(table(cd.x$Genotype, cd.x$Treatment))

  dds.x = DESeqDataSetFromMatrix(countData = cts.x, colData = cd.x,
      design = ~ Genotype + Treatment + Genotype:Treatment)
  if (fit.model) dds.x = DESeq(dds.x)
  return(dds.x)
}

# Heatmap of the top interaction genes (VST of the combined data, row z-score, ordered by group)
Plot.Interaction.Heatmap = function(dds.int, gene.vec, genotype.color.vec, x.name, out.dir = Interaction.dir) {

  vsd.int = vst(dds.int, blind = FALSE)
  cd.int = as.data.frame(colData(dds.int))
  col.order = order(cd.int$Group, cd.int$Dam_ID)
  mat = assay(vsd.int)[gene.vec, col.order, drop = FALSE]
  anno = data.frame(Genotype = cd.int$Genotype[col.order], Treatment = cd.int$Treatment[col.order],
      row.names = colnames(mat))
  gaps = cumsum(table(cd.int$Group[col.order]))

  pheatmap(mat, scale = "row", cluster_cols = FALSE, cluster_rows = TRUE, annotation_col = anno,
      annotation_colors = list(Genotype = genotype.color.vec, Treatment = c(veh = "grey80", PNA = "grey25")),
      gaps_col = gaps[-length(gaps)], show_colnames = FALSE, border_color = NA, fontsize_row = 7,
      main = paste0(x.name, " - top genotype x PNA interaction genes"),
      filename = paste0(out.dir, "Heatmap_Interaction_top", nrow(mat), "_", x.name, ".pdf"),
      width = 8, height = max(5, nrow(mat) * 0.14 + 2))
  return(invisible(mat))
}

# Interaction (reaction-norm) plot: mean +- SE of log2 normalised counts per genotype and treatment
Plot.Interaction.Lines = function(dds.int, gene.vec, genotype.color.vec, x.name, out.dir = Interaction.dir) {

  norm.counts = counts(dds.int, normalized = TRUE)
  cd.int = as.data.frame(colData(dds.int))
  long.df = do.call(rbind, lapply(gene.vec, function(gene.x) {
    data.frame(Gene = gene.x, log2Expr = log2(norm.counts[gene.x, ] + 1),
        Genotype = cd.int$Genotype, Treatment = cd.int$Treatment)
  }))
  long.df$Gene = factor(long.df$Gene, levels = gene.vec)
  summary.df = long.df %>%
    dplyr::group_by(Gene, Genotype, Treatment) %>%
    dplyr::summarise(mean = mean(log2Expr), se = sd(log2Expr) / sqrt(dplyr::n()), .groups = "drop")

  p.int = ggplot(long.df, aes(x = Treatment, y = log2Expr, colour = Genotype)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.35), alpha = 0.5, size = 1.6) +
    geom_line(data = summary.df, aes(y = mean, group = Genotype), position = position_dodge(0.35), linewidth = 0.9) +
    geom_errorbar(data = summary.df, aes(y = mean, ymin = mean - se, ymax = mean + se),
        width = 0.12, position = position_dodge(0.35)) +
    facet_wrap(~ Gene, scales = "free_y") +
    scale_colour_manual(values = genotype.color.vec) +
    labs(x = NULL, y = "log2(normalised count + 1)",
        title = paste0(x.name, " - genotype x PNA interaction (top ", length(gene.vec), ")")) +
    theme_cowplot() +
    theme(strip.text = element_text(face = "italic"), strip.background = element_blank())
  ggsave2(plot = p.int, filename = paste0(out.dir, "InteractionPlot_top", length(gene.vec), "_", x.name, ".pdf"),
      width = 10, height = 2.4 * ceiling(length(gene.vec) / 4) + 1, dpi = 700)
  return(invisible(p.int))
}

# Overlap category of every gene in the WT and KO master table:
# Shared_concordant / Shared_discordant / WT_only / KO_only / *_only_not_tested_in_<other> / Not_DE
Classify.Overlap = function(merged.df, level = c("FDR", "Pval"), p.value.cutoff.x = p.value.cutoff,
    p.adj.cutoff.x = p.adj.cutoff, log2FC.cutoff.x = log2FC.cutoff) {

  level = match.arg(level)
  p.col = if (level == "FDR") "padj" else "pvalue"
  p.cutoff.x = if (level == "FDR") p.adj.cutoff.x else p.value.cutoff.x

  Is.Sig = function(genotype) {
    p.x = merged.df[[paste0(p.col, "_", genotype)]]
    lfc.x = merged.df[[paste0("log2FoldChange_", genotype)]]
    !is.na(p.x) & p.x < p.cutoff.x & !is.na(lfc.x) & abs(lfc.x) > log2FC.cutoff.x
  }
  sig.WT = Is.Sig("WT")
  sig.KO = Is.Sig("KO")
  tested.WT = !is.na(merged.df$pvalue_WT)
  tested.KO = !is.na(merged.df$pvalue_KO)
  same.sign = sign(merged.df$log2FoldChange_WT) == sign(merged.df$log2FoldChange_KO)

  return(dplyr::case_when(sig.WT & sig.KO & same.sign ~ "Shared_concordant",
      sig.WT & sig.KO ~ "Shared_discordant",
      sig.WT & !tested.KO ~ "WT_only_not_tested_in_KO",
      sig.WT ~ "WT_only",
      sig.KO & !tested.WT ~ "KO_only_not_tested_in_WT",
      sig.KO ~ "KO_only",
      TRUE ~ "Not_DE"))
}

# DEGs of one genotype from its Output.DEG.tables() result, all or one direction
Get.Genotype_DEGs = function(DEG.tables.x, level = c("FDR", "Pval"), genotype, direction = c("All", "Up", "Down")) {
  level = match.arg(level)
  direction = match.arg(direction)
  tab = if (level == "FDR") DEG.tables.x[[genotype]]$AdjP_Significant else DEG.tables.x[[genotype]]$Pval_Significant
  if (direction == "Up") tab = tab[tab$log2FoldChange > 0, ]
  if (direction == "Down") tab = tab[tab$log2FoldChange < 0, ]
  return(tab$GeneName)
}

# One-sided Fisher test of the overlap of two gene sets within a background (universe.x)
Test.Overlap = function(genes.A, genes.B, universe.x, level, set.label, name.A = "WT", name.B = "KO") {

  if (length(universe.x) == 0) stop("Test.Overlap: empty universe.x - pass the genes tested in both sets")
  genes.A = intersect(genes.A, universe.x)
  genes.B = intersect(genes.B, universe.x)
  n.universe = length(universe.x)
  n.overlap = length(intersect(genes.A, genes.B))
  n.union = length(union(genes.A, genes.B))

  fisher.x = fisher.test(matrix(c(n.overlap, length(genes.A) - n.overlap, length(genes.B) - n.overlap,
      n.universe - n.union), 2), alternative = "greater")
  expected.x = length(genes.A) * length(genes.B) / n.universe

  out.df = data.frame(Level = level, Direction = set.label, N_universe = n.universe,
      N_A = length(genes.A), N_B = length(genes.B), Overlap = n.overlap, Expected = round(expected.x, 2),
      Fold_enrichment = if (expected.x > 0) round(n.overlap / expected.x, 2) else NA,
      Odds_ratio = unname(fisher.x$estimate), Fisher_P = fisher.x$p.value,
      Jaccard = if (n.union > 0) round(n.overlap / n.union, 3) else NA)
  colnames(out.df)[colnames(out.df) == "N_A"] = paste0("N_", name.A)
  colnames(out.df)[colnames(out.df) == "N_B"] = paste0("N_", name.B)
  return(out.df)
}

# Response retention: among the DEGs of the reference genotype, slope of the other genotype's (raw)
Compute.Response_Retention = function(merged.df, level, ref, other) {

  keep.x = merged.df[[paste0("Category_", level)]] %in% c("Shared_concordant", "Shared_discordant", paste0(ref, "_only"))
  x = merged.df[[paste0("LFC_raw_", ref)]][keep.x]
  y = merged.df[[paste0("LFC_raw_", other)]][keep.x]
  ok = is.finite(x) & is.finite(y)
  x = x[ok]
  y = y[ok]
  if (length(x) < 3) return(NULL)

  fit.x = lm(y ~ 0 + x)
  ci.x = confint(fit.x)
  n.same = sum(sign(x) == sign(y))
  return(data.frame(Level = level, Reference_DEGs = ref, Compared_to = other, N_genes = length(x),
      Slope = unname(coef(fit.x)[1]), Slope_CI_low = ci.x[1, 1], Slope_CI_high = ci.x[1, 2],
      Spearman_rho = cor(x, y, method = "spearman"), N_same_direction = n.same,
      Pct_same_direction = round(100 * n.same / length(x), 1),
      Binom_P = binom.test(n.same, length(x), 0.5)$p.value,
      Median_absLFC_ref = median(abs(x)), Median_absLFC_other = median(abs(y))))
}

# log2FC of WT vs KO over every common gene, coloured by overlap category; returns the Spearman test
Plot.LFC_Concordance = function(common.df, category.color.vec, x.name, out.dir = Concordance.dir, n.label = 6) {

  plot.df = common.df
  plot.df$Category = factor(plot.df$Category_FDR, levels = names(category.color.vec))
  plot.df = plot.df[order(plot.df$Category != "Not_DE"), ] # DEGs drawn on top
  rho.x = cor.test(plot.df$log2FoldChange_WT, plot.df$log2FoldChange_KO, method = "spearman", exact = FALSE)

  # Label the genes with the largest log2FC in each category
  label.genes = plot.df %>%
    dplyr::filter(Category != "Not_DE") %>%
    dplyr::mutate(score = pmax(abs(log2FoldChange_WT), abs(log2FoldChange_KO))) %>%
    dplyr::group_by(Category) %>%
    dplyr::slice_max(score, n = n.label, with_ties = FALSE) %>%
    dplyr::pull(GeneName)

  p.scatter = ggplot(plot.df, aes(log2FoldChange_WT, log2FoldChange_KO, colour = Category)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, colour = "grey40", linewidth = 0.4) +
    geom_point(size = 1.2, alpha = 0.75) +
    ggrepel::geom_text_repel(data = plot.df[plot.df$GeneName %in% label.genes, ], aes(label = GeneName),
        size = 3, fontface = "italic", max.overlaps = Inf, show.legend = FALSE, seed = 42) +
    scale_colour_manual(values = category.color.vec, drop = TRUE) +
    coord_equal() +
    labs(x = "log2FC PNA/veh (WT)", y = "log2FC PNA/veh (KO)",
        title = paste0(x.name, " - PNA response, WT vs KO (all ", nrow(plot.df), " common genes)"),
        subtitle = sprintf("Spearman rho = %.3f (p = %.2g); colour = FDR category", rho.x$estimate, rho.x$p.value)) +
    theme_cowplot() +
    theme(legend.title = element_blank(), plot.title = element_text(size = 11))
  ggsave2(plot = p.scatter, filename = paste0(out.dir, "Scatter_AllGenes_LFC_WT_vs_KO_", x.name, ".pdf"),
      width = 8.5, height = 7.5, dpi = 700)
  return(invisible(rho.x))
}

# RRHO2 rank-rank hypergeometric overlap map (threshold-free), ranked by sign(log2FC) * -log10(p)
Do.RRHO_Overlap = function(res.A, res.B, gene.universe, labels.x, file.x) {

  if (!requireNamespace("RRHO2", quietly = TRUE)) {
    message("RRHO2 not installed - skipped (devtools::install_github('RRHO2/RRHO2'))")
    return(invisible(NULL))
  }
  Rank.df = function(res.x) {
    d = as.data.frame(res.x)
    d$GeneName = rownames(d)
    d = d[d$GeneName %in% gene.universe & !is.na(d$pvalue), ]
    data.frame(Gene = d$GeneName, Score = sign(d$log2FoldChange) * -log10(pmax(d$pvalue, 1e-300)))
  }
  tryCatch({
    rrho.x = RRHO2::RRHO2_initialize(Rank.df(res.A), Rank.df(res.B), labels = labels.x, log10.ind = TRUE)
    pdf(file.x, width = 7, height = 6)
    RRHO2::RRHO2_heatmap(rrho.x)
    dev.off()
  }, error = function(e) {
    try(dev.off(), silent = TRUE)
    message("RRHO2 failed: ", e$message)
  })
  return(invisible(NULL))
}

# Genes of one overlap set with the log2FC, p-values and regulation of one genotype (lfc.genotype)
# require.interaction = TRUE keeps only genes with a significant genotype x PNA interaction
Make.Overlap_Set = function(merged.df, level, category.x, lfc.genotype, require.interaction = FALSE) {

  keep.x = merged.df[[paste0("Category_", level)]] %in% category.x
  if (require.interaction) keep.x = keep.x & merged.df$Interaction_sig
  d = merged.df[keep.x, ]
  lfc.x = d[[paste0("log2FoldChange_", lfc.genotype)]]

  out.df = data.frame(GeneName = d$GeneName, log2FoldChange = lfc.x,
      pvalue = d[[paste0("pvalue_", lfc.genotype)]], padj = d[[paste0("padj_", lfc.genotype)]],
      regulation = ifelse(lfc.x >= 0, "Upregulated", "Downregulated"),
      log2FoldChange_WT = d$log2FoldChange_WT, padj_WT = d$padj_WT,
      log2FoldChange_KO = d$log2FoldChange_KO, padj_KO = d$padj_KO,
      Category = d[[paste0("Category_", level)]], stringsAsFactors = FALSE)
  if ("padj_Interaction" %in% colnames(d)) {
    out.df$log2FoldChange_Interaction = d$log2FoldChange_Interaction
    out.df$padj_Interaction = d$padj_Interaction
  }
  return(out.df[order(out.df$log2FoldChange, decreasing = TRUE), ])
}

# Number of significant terms (p.adjust <= padj.value.GO) in one slot of an enrichment result
Count.Sig_Terms = function(enrich.x, slot = "All") {
  if (is.list(enrich.x) && !is.null(enrich.x[[slot]])) {
    return(sum(enrich.x[[slot]]@result$p.adjust <= padj.value.GO, na.rm = TRUE))
  }
  return(0L)
}

# Unfiltered top GO BP terms of a gene set, written when no term passes the cut-off
Diagnose.GO = function(gene.vec, x.name, universe.x = NULL, Species.ref = Ensembl.species, out.dir = GO.dir) {

  ego = Run.Safely(enrichGO(gene = gene.vec, universe = universe.x, OrgDb = Get.OrgDb(Species.ref),
      keyType = "SYMBOL", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 10), "GO diagnostic")
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(invisible(NULL))

  ego.df = as.data.frame(ego)
  ego.df = head(ego.df[order(ego.df$pvalue), c("ID", "Description", "GeneRatio", "BgRatio", "Count",
      "pvalue", "p.adjust", "geneID")], 25)
  write.xlsx(ego.df, file = paste0(out.dir, "GO_diagnostic_unfiltered_", x.name, ".xlsx"), overwrite = TRUE)
  message("  GO diagnostic (", x.name, "): ", length(gene.vec), " genes | terms with raw p < 0.05: ",
      sum(ego.df$pvalue < 0.05), " | min p.adjust: ", signif(min(ego.df$p.adjust), 3))
  return(invisible(ego.df))
}

# GO BP of several gene sets compared: compareCluster dotplots
Plot.GO_Set.Comparison = function(set.genes.list, terms.df, set.color.vec, x.name, universe.x = NULL,
    number.terms = 10, Species.ref = Ensembl.species, count.cutoff = gene_count.GO, out.dir = GO.dir) {

  set.levels = names(set.genes.list)

  # compareCluster: (a) the sets, (b) set x direction
  cc.inputs = list(Sets = lapply(set.genes.list, function(d) d$GeneName),
      Sets_by_direction = unlist(lapply(set.levels, function(s) {
        d = set.genes.list[[s]]
        setNames(list(d$GeneName[d$regulation == "Upregulated"], d$GeneName[d$regulation == "Downregulated"]),
            paste0(s, "_", c("Up", "Down")))
      }), recursive = FALSE))

  for (cc.name in names(cc.inputs)) {
    gene.lists = cc.inputs[[cc.name]]
    gene.lists = gene.lists[lengths(gene.lists) >= count.cutoff]
    if (length(gene.lists) < 2) {
      message("compareCluster ", cc.name, " (", x.name, "): fewer than 2 non-empty sets - skipped")
      next
    }
    cc = Run.Safely(compareCluster(geneClusters = gene.lists, fun = "enrichGO", OrgDb = Get.OrgDb(Species.ref),
        keyType = "SYMBOL", ont = "BP", universe = universe.x, pvalueCutoff = padj.value.GO,
        qvalueCutoff = q.value.GO), paste("compareCluster", cc.name))
    if (is.null(cc) || nrow(cc@compareClusterResult) == 0) {
      message("compareCluster ", cc.name, " (", x.name, "): no significant terms")
      next
    }
    cc.simple = Run.Safely(clusterProfiler::simplify(cc, cutoff = 0.7), "simplify")
    if (is.null(cc.simple)) cc.simple = cc

    p.cc = enrichplot::dotplot(cc.simple, showCategory = number.terms) +
      labs(title = paste0(gsub("_", " ", x.name), " - GO BP per set")) +
      theme_cowplot() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(angle = 45, hjust = 1))
    ggsave2(plot = p.cc, filename = paste0(out.dir, "CompareCluster_GO_BP_", cc.name, "_", x.name, ".pdf"),
        width = 3 + 1.3 * length(gene.lists), height = max(5, length(unique(p.cc$data$Description)) * 0.25 + 2.5),
        limitsize = FALSE, dpi = 700)
    write.xlsx(cc.simple@compareClusterResult,
        file = paste0(out.dir, "CompareCluster_GO_BP_", cc.name, "_", x.name, ".xlsx"), overwrite = TRUE)
  }

  if (is.null(terms.df) || nrow(terms.df) == 0) {
    message("No significant GO terms in any set (", x.name, ") - no term matrix")
    return(invisible(NULL))
  }

  # Term x set matrix (-log10 padj)
  terms.df$neglog10padj = -log10(terms.df$p.adjust)
  term.list = split(terms.df, terms.df$ID)
  mat.df = do.call(rbind, lapply(term.list, function(t) {
    row.x = data.frame(ID = t$ID[1], Description = t$Description[1],
        Pattern = paste(set.levels[set.levels %in% t$Set], collapse = " + "))
    for (s in set.levels) row.x[[s]] = t$neglog10padj[match(s, t$Set)]
    row.x$Max_neglog10padj = max(t$neglog10padj)
    row.x
  }))
  mat.df = mat.df[order(mat.df$Pattern, -mat.df$Max_neglog10padj), ]
  rownames(mat.df) = NULL

  # Heatmap of the top terms per set (cell = -log10 padj, label = gene count)
  top.ids = unique(unlist(lapply(split(terms.df, terms.df$Set), function(d) head(d$ID[order(d$p.adjust)], number.terms))))
  tile.df = terms.df[terms.df$ID %in% top.ids, c("ID", "Description", "Set", "p.adjust", "Count")]
  tile.df$Set = factor(tile.df$Set, levels = set.levels)
  term.order = mat.df[mat.df$ID %in% top.ids, ]
  tile.df$Description = factor(tile.df$Description, levels = rev(unique(term.order$Description)))

  p.tile = ggplot(tile.df, aes(x = Set, y = Description, fill = -log10(p.adjust))) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = Count), size = 2.8) +
    scale_fill_gradient(low = "#FDE0D9", high = "#B2182B", name = expression(-log[10]~"padj")) +
    scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = paste0(gsub("_", " ", x.name), " - GO BP terms by set"),
        subtitle = "Number = genes in term; blank = not significant in that set") +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1),
        plot.subtitle = element_text(size = 8, colour = "grey40"))
  ggsave2(plot = p.tile, filename = paste0(out.dir, "Heatmap_GO_terms_by_set_", x.name, ".pdf"),
      width = 7.5, height = max(4, length(levels(tile.df$Description)) * 0.22 + 2), limitsize = FALSE, dpi = 700)

  # Venn of significant term IDs across the sets
  term.sets = lapply(setNames(set.levels, set.levels), function(s) unique(terms.df$ID[terms.df$Set == s]))
  p.venn = ggvenn(term.sets, fill_color = unname(set.color.vec[set.levels]), stroke_size = 0.5,
      set_name_size = 3.5, text_size = 3.2, show_percentage = FALSE) +
    labs(title = paste0(gsub("_", " ", x.name), " - significant GO BP terms per set")) +
    theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
  ggsave2(plot = p.venn, filename = paste0(out.dir, "Venn_GO_terms_by_set_", x.name, ".pdf"),
      width = 6.5, height = 5.5, dpi = 700)

  return(invisible(mat.df))
}
