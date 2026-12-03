buildSobj <- function(counts_matrix, metadata,
                      norm_method = "LogNormalize",
                      vars.to.regress = NULL,
                      ntop = 2000,
                      npcs = 10,
                      nNeighbors = 5) {
  suppressPackageStartupMessages(require(Seurat))

  if (is.null(counts_matrix)) {
    stop("You need to provide a counts matrix.")
  }

  if (is.null(metadata)) {
    stop("You need to provide a metadata file.")
  }

  if (!is.matrix(counts_matrix)) {
    stop("The counts matrix must be a matrix.")
  }

  if (!is.data.frame(metadata)) {
    stop("The metadata must be a data frame.")
  }

  if (!is.numeric(ntop)) {
    stop("ntop must be numeric.")
  }

  logger::log_info("Building Seurat object")

  sobj <- CreateSeuratObject(counts = counts_matrix, meta.data = metadata, project = "sobj")

  if (!is.na(norm_method)) {
    sobj <- sobj %>%
      NormalizeData(normalization.method = norm_method)
  } else {
    sobj <- sobj %>%
      NormalizeData(normalization.method = "CLR")

    sobj[["RNA"]]$data <- sobj[["RNA"]]$counts
  }


  Initial_npcs <- min(50, ncol(counts_matrix) - 1)
  sobj <- sobj %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = ntop) %>%
    ScaleData(vars.to.regress = vars.to.regress) %>%
    RunPCA(npcs = Initial_npcs) %>%
    RunUMAP(dims = 1:npcs, n.neighbors = nNeighbors) %>%
    RunTSNE(dims = 1:npcs, perplexity = 5, check_duplicates = FALSE)

  sobj[["RNA"]] <- as(sobj[["RNA"]], "Assay")
  return(sobj)
}

perform_diff_analysis <- function(mobj, reference, compareTo, name, rank, formula) {
  # Create a copy of mobj to avoid modifying the original
  mobj_copy <- clone(mobj)

  # Re-level the factor to make the reference level the baseline
  mobj_copy$sample_table$Stage <- factor(mobj_copy$sample_table$Stage,
    levels = c(reference, compareTo)
  )

  # Perform differential analysis
  tst_species <- trans_diff$new(
    dataset = mobj_copy, method = "lme",
    formula = formula,
    taxa_level = rank,
    transformation = "clr",
    filter_thres = 0.001
  )

  diff_species <- tst_species$res_diff

  # Format species names based on rank
  diff_species$Species <- switch(rank,
    "Species" = gsub(".*\\|s__", "s__", diff_species$Taxa),
    "Genus" = gsub(".*\\|g__", "g__", diff_species$Taxa),
    "Phylum" = gsub(".*\\|p__", "p__", diff_species$Taxa)
  )

  # Extract the comparisons we want
  comparison_factors <- paste0("Stage", compareTo)
  diff_species_subset <- subset(diff_species, Factors %in% comparison_factors)

  # Adjust p-values and add significance labels
  diff_species_subset$P.adj <- p.adjust(diff_species_subset$P.unadj, method = "BH")
  diff_species_subset$Significance <- microeco:::generate_p_siglabel(diff_species_subset$P.adj,
    nonsig = "ns"
  ) %>% as.character()

  # Sort by p-value and add comparison label
  diff_species_subset <- diff_species_subset %>% arrange(P.unadj)
  factor_label <- gsub("Stage", "", diff_species_subset$Factors)
  diff_species_subset$Comparison <- paste0(factor_label, "_", name)

  return(diff_species_subset)
}

writeExcelSheet <- function(data, sheetName, outputFilePath) {
  # Load the openxlsx package
  suppressPackageStartupMessages(require(openxlsx))

  # Create a workbook
  wb <- createWorkbook()

  # Add a worksheet
  addWorksheet(wb = wb, sheetName = sheetName)

  # Write data to the worksheet
  writeDataTable(wb,
    sheet = sheetName,
    x = data,
    tableStyle = "TableStyleLight15",
    bandedCols = FALSE,
    bandedRows = FALSE
  )

  # Create a style for rotating header cells by 45 degrees
  rotatedHeaderStyle <- createStyle(textRotation = 45)

  # Apply the style to header cells
  addStyle(wb,
    sheet = sheetName, style = rotatedHeaderStyle,
    rows = 1, cols = 1:ncol(data), gridExpand = TRUE
  )

  # Optionally, set column widths
  setColWidths(wb, sheet = sheetName, cols = 1:ncol(data), widths = "auto")

  # Save the workbook
  saveWorkbook(wb, outputFilePath, overwrite = TRUE)
}

significance <- function(p) {
  p_sig <- rep("ns", length(p))

  p_sig[p < 0.05] <- "*"
  p_sig[p < 0.01] <- "**"
  p_sig[p < 0.001] <- "***"

  p_sig
}

my.fromList <- function(input) {
  elements <- unique(unlist(input))
  data <- unlist(lapply(input, function(x) {
    x <- as.vector(match(elements, x))
  }))
  data[is.na(data)] <- as.integer(0)
  data[data != 0] <- as.integer(1)
  data <- data.frame(matrix(data, ncol = length(input), byrow = FALSE))
  data <- data[which(rowSums(data) != 0), ]
  names(data) <- names(input)
  rownames(data) <- elements[which(rowSums(data) != 0)]
  return(data)
}

volcano_plot <- function(deRes, cmp, fcthrehold = 2, qvalthreshold = 0.05,
                         pt.size = 1,
                         label.size = 4, ntop = 10) {
  suppressPackageStartupMessages(require(ggplot2))
  suppressPackageStartupMessages(require(ggrepel))
  suppressPackageStartupMessages(require(ggrastr))

  deRes$score <- deRes$log2FC * -log10(deRes$P.Value)

  deRes$Regulation <- "Other"

  UpReg <- subset(deRes, log2FC >= log2(fcthrehold) & FDR < qvalthreshold)
  DownReg <- subset(deRes, log2FC <= -log2(fcthrehold) & FDR < qvalthreshold)


  o1 <- order(UpReg$score, decreasing = TRUE)
  topUp <- UpReg[head(o1, ntop), ]

  o2 <- order(DownReg$score)
  topDown <- DownReg[head(o2, ntop), ]


  n_up <- nrow(UpReg)
  n_down <- nrow(DownReg)


  deRes$neglog10FDR <- -log10(pmax(deRes$FDR, .Machine$double.eps))
  y_cut <- -log10(qvalthreshold)
  y_max <- max(deRes$neglog10FDR, y_cut, na.rm = TRUE)
  y_breaks <- sort(unique(c(pretty(c(0, y_max), n = 5))))

  label_right <- as.expression(bquote(-log[10](.(qvalthreshold))))

  # Generate the plot


  p <- ggplot(deRes, aes(x = log2FC, y = -log10(FDR), label = geneSymbol)) +
    rasterise(geom_point(color = "grey80", alpha = 0.5, size = pt.size), dpi = 300)

  if (nrow(UpReg) > 0) {
    p <- p +
      geom_point(data = UpReg, color = "red3", alpha = 0.8, size = pt.size) +
      geom_point(data = topUp, fill = "red3", color = "black", alpha = 0.5, size = pt.size, stroke = 0.75, shape = 21) +
      geom_text_repel(data = topUp, color = "black", size = label.size)
  }

  if (nrow(DownReg) > 0) {
    p <- p +
      geom_point(data = DownReg, color = "royalblue", alpha = 0.8, size = pt.size) +
      geom_point(data = topDown, fill = "royalblue", color = "black", alpha = 0.5, size = pt.size, stroke = 0.75, shape = 21) +
      geom_text_repel(data = topDown, color = "black", size = label.size)
  }

  p <- p +
    geom_vline(xintercept = c(-1, 1) * log2(fcthrehold), linetype = "dashed") +
    geom_hline(yintercept = -log10(qvalthreshold), linetype = "dashed") +
    scale_y_continuous(
      # breaks = y_breaks,
      # labels = y_breaks,
      expand = expansion(mult = c(0.02, 0.08)),
      sec.axis = dup_axis(
        name = NULL,
        breaks = y_cut,
        labels = label_right
      )
    ) +
    theme_scp() +
    labs(x = expression(-log[2](FDR)), y = expression(-log[10](FDR))) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      axis.text = element_text(color = "black")
    ) +
    ggtitle(gsub("_vs_", " Vs ", cmp))

  return(p)
}

plot_heatmap <- function(deRes, expr, meta, cmp, cols = NULL,
                         fcthreshold = 2,
                         fdrthreshold = 0.05,
                         do.log = FALSE,
                         show_row_names = FALSE,
                         show_col_names = FALSE) {
  suppressPackageStartupMessages(require(ComplexHeatmap))
  suppressPackageStartupMessages(require(RColorBrewer))
  suppressPackageStartupMessages(require(circlize))

  # Initialize new column 'Regulation' with 'Other'
  deRes$Regulation <- "Other"

  # Update 'Regulation' based on conditions

  # deRes$Regulation[which(deRes$log2FC >= log2(1.5) & deRes$P.Value < 0.05)] <- 'Up1.5NoFDR'
  # deRes$Regulation[which(deRes$log2FC <= -log2(1.5) & deRes$P.Value < 0.05)] <- 'Down1.5NoFDR'
  #
  # deRes$Regulation[which(deRes$log2FC >= log2(1.5) & deRes$FDR < 0.05)] <- 'Up1.5'
  # deRes$Regulation[which(deRes$log2FC <= -log2(1.5) & deRes$FDR < 0.05)] <- 'Down1.5'
  #
  #
  # deRes$Regulation[which(deRes$log2FC >= 1 & deRes$P.Value < 0.05)] <- 'Up2NoFDR'
  # deRes$Regulation[which(deRes$log2FC <= -1 & deRes$P.Value < 0.05)] <- 'Down2NoFDR'


  deRes$Regulation[which(deRes$log2FC >= log2(fcthreshold) & deRes$FDR < fdrthreshold)] <- "Up"
  deRes$Regulation[which(deRes$log2FC <= -log2(fcthreshold) & deRes$FDR < fdrthreshold)] <- "Down"

  sigDEG <- deRes %>%
    filter(Regulation %in% c("Up", "Down"))


  if (nrow(sigDEG) == 0) {
    return(NULL)
  }

  smpNames <- rownames(meta)
  sigDEG_expr <- expr[sigDEG$geneSymbol, smpNames] %>% data.matrix()

  de_direction <- ifelse(sigDEG$log2FC > 0, glue("Up-regulated (n={sum(sigDEG$log2FC>0)})"),
    glue("Down-regulated (n={sum(sigDEG$log2FC < 0)})")
  )

  if (do.log) {
    mat_scaled <- pheatmap:::scale_rows(log2(sigDEG_expr + 0.5))
  } else {
    mat_scaled <- pheatmap:::scale_rows(sigDEG_expr)
  }


  gps <- strsplit(cmp, split = "_vs_") %>%
    unlist() %>%
    gsub(pattern = "T\\d+_", replacement = "")

  if (length(unique(gps)) == 1) {
    gps <- strsplit(cmp, split = "_vs_") %>%
      unlist() %>%
      gsub(pattern = "_.*", replacement = "")

    column_ha <- HeatmapAnnotation(
      Group = factor(gsub("_.*", "", meta$GROUP)),
      col = list(Group = cols[gps]),
      gp = gpar(col = "black")
    )
  } else {
    column_ha <- HeatmapAnnotation(
      Group = factor(gsub("T\\d+_", "", meta$GROUP)),
      col = list(Group = cols[gps]),
      gp = gpar(col = "black")
    )
  }


  # Generate the RdBu color palette
  my_palette <- colorRampPalette(rev(brewer.pal(11, "RdYlBu")))(11)

  # Create color mapping
  color_mapping <- colorRamp2(seq(-2, 2, length.out = 11), my_palette)

  splt <- factor(meta$GROUP, levels = gps)
  ht_noNames <- Heatmap(mat_scaled,
    name = "z-score",
    border = TRUE,
    top_annotation = column_ha,
    row_names_gp = gpar(fontsize = 8),
    row_split = de_direction,
    column_split = meta$GROUP,
    show_row_dend = FALSE,
    show_row_names = show_row_names,
    show_column_dend = FALSE,
    show_column_names = show_col_names,
    col = color_mapping,
    column_title = glue("{cmp} (FDR < 0.05 & FC>2)"),
    row_title_rot = 0
  )

  return(ht_noNames)
}

limmaVoomDEG <- function(expr_fit = NULL,
                         voom_res = NULL,
                         cmp = NULL,
                         fdrthreshold = 0.05,
                         fcthreshold = 2,
                         samplesInfo = NULL,
                         annotation = NULL,
                         dout = NULL,
                         cols = NULL) {
  suppressPackageStartupMessages(require(limma))

  if (is.null(expr_fit)) {
    stop("You need to provide an expression fit.")
  }

  if (is.null(voom_res)) {
    stop("You need to provide a voom object.")
  }

  if (is.null(cmp)) {
    stop("You need to provide a comparison to run DEG.")
  }

  if (is.null(samplesInfo)) {
    stop("You need to provide sample information.")
  }

  if (is.null(annotation)) {
    stop("You need to provide an annotation")
  }

  if (is.null(dout)) {
    stop("You need to provide an output directory.")
  }

  logger::log_info(glue("Running DEG for {cmp}"))

  dout <- normalizePath(dout)

  cmp2 <- gsub("_vs_", "-", cmp)
  keywords <- unlist(strsplit(cmp, "_vs_"))

  cont.matrix <- makeContrasts(contrasts = cmp2, levels = colnames(coef(expr_fit)))
  fitcon <- contrasts.fit(expr_fit, cont.matrix)
  fitcon <- eBayes(fitcon)
  comb <- topTable(fitcon, n = nrow(expr_fit))

  comb <- comb[, !colnames(comb) %in% c("B", "t")] #
  comb$logFC <- round(comb$logFC, 2)
  comb$AveExpr <- round(comb$AveExpr, 2)

  comb_ncol <- ncol(comb)

  gps <- strsplit(cmp, split = "_vs_") %>% unlist()

  smp1 <- subset(samplesInfo, GROUP == gps[1])
  smp2 <- subset(samplesInfo, GROUP == gps[2])

  cpm_mat <- 2^voom_res$E

  if (nrow(smp1) > 1) {
    Exp.mean <- log2(rowMeans(cpm_mat[, smp1$ID]) + 1)
  } else {
    Exp.mean <- log2(cpm_mat[, smp1$ID] + 1)
  }


  if (nrow(smp2) > 1) {
    Ctl.mean <- log2(rowMeans(cpm_mat[, smp2$ID]) + 1)
  } else {
    Ctl.mean <- log2(cpm_mat[, smp2$ID] + 1)
  }


  used <- cbind(comb, round(Exp.mean[rownames(comb)], 2), round(Ctl.mean[rownames(comb)], 2))
  colnames(used)[(comb_ncol + 1):(comb_ncol + 2)] <- paste(keywords, ".AveExpr", sep = "")

  allSamples <- c(smp1$ID, smp2$ID)

  res <- cbind(used, round(voom_res$E[rownames(comb), allSamples], 2))
  diff_table <- cbind(gene = rownames(res), res)

  outFile <- file.path(dout, glue("{cmp}_log2CPM.tsv"))
  finalTable <- res
  colnames(finalTable) <- gsub("logFC", "log2FC", colnames(finalTable))
  colnames(finalTable) <- gsub("adj.P.Val", "FDR", colnames(finalTable))

  rnames <- rownames(finalTable)
  rnames <- gsub("_ENSG.*", "", rnames)

  pos <- match(rnames, annotation$Gene_Symbol)

  anno <- tibble(geneID = rownames(finalTable), geneSymbol = rownames(finalTable))
  anno$geneID[!is.na(pos)] <- annotation$Ensembl_ID[pos[!is.na(pos)]]

  finalTable <- cbind(anno, finalTable)

  # smp_expr = cpm_mat[rownames(finalTable), c(smp1$ID, smp2$ID)]
  # finalTable = cbind(finalTable,smp_expr)

  logger::log_info("Saving DEG results of {cmp} to: {outFile}")
  readr::write_tsv(finalTable, file = outFile)


  pca <- pca_plot(
    expr = cpm_mat[, c(smp1$ID, smp2$ID)],
    do.log = TRUE,
    group = c(smp1$GROUP, smp2$GROUP),
    ntop = 3000,
    ttl = gsub("_vs_", " Vs ", cmp)
  )

  # cor_ht = PCAcorrelation_plot(expr.pca = pca$fvizObj,
  #                              meta = rbind(smp1, smp2),
  #                              cols = cols
  # )

  # if(sum(finalTable$FDR < 0.05) == 0){
  #   finalTable$FDR = finalTable$P.Value
  # }


  volcano <- volcano_plot(finalTable,
    cmp = cmp,
    fcthrehold = fcthreshold,
    qvalthreshold = fdrthreshold
  )

  # ma = ma_plot(deRes = finalTable, cmp = cmp)


  ht <- plot_heatmap(
    deRes = finalTable, expr = cpm_mat[, c(smp1$ID, smp2$ID)],
    meta = rbind(smp1, smp2),
    cmp = cmp,
    do.log = TRUE,
    show_col_names = T,
    cols = cols
  )


  fout <- file.path(dout, glue("{cmp}_Heatmap.pdf"))

  if (!is.null(ht)) {
    pdf(fout, width = 8, height = 12)
    draw(ht, merge_legend = TRUE)
    dev.off()

    fout <- file.path(dout, glue("{cmp}_Heatmap.png"))
    png(fout, width = 8, height = 12, units = "in", res = 300)
    draw(ht, merge_legend = TRUE)
    dev.off()
  }


  # Save the plots as PDF files directly inside ggsave
  # ggsave(filename = file.path(dout, glue("{cmp}_PCA.pdf")), plot = pca$ggplotObj, width = 5,height = 4)
  ggsave(filename = file.path(dout, glue("{cmp}_Volcano.pdf")), plot = volcano, width = 5, height = 6)
  # ggsave(filename = file.path(dout, glue("{cmp}_MAplot.pdf")), plot = ma, width = 6, height = 4)

  # Save the plots as PNG files directly inside ggsave
  # ggsave(filename = file.path(dout, glue("{cmp}_PCA.png")), plot = pca$ggplotObj, width = 5,height = 4)
  ggsave(filename = file.path(dout, glue("{cmp}_Volcano.png")), plot = volcano, width = 5, height = 6)
  # ggsave(filename = file.path(dout, glue("{cmp}_MAplot.png")), plot = ma, width = 6, height = 4)


  resObj <- list(
    DE = finalTable,
    meta = rbind(smp1, smp2),
    comparison = cmp,
    Stats = getDEGStats(DEres = finalTable, cmp = cmp, n1 = nrow(smp1), n2 = nrow(smp2)),
    PCA = pca,
    Volcano = volcano,
    heatmap = ht
    # MA = ma
  )

  return(resObj)
}

my.GSEAPlot <- function(gseaResList, pvalueCutoff = NULL, padjustCutoff = 0.05,
                        nesCutoff = 1, palette = "Spectral", palcolor = NULL,
                        prefix = NULL,
                        keys.to.filter = "",
                        pt.size = "setSize",
                        cmpOrder = NULL,
                        filter = TRUE,
                        topTerm = 15) {
  metric <- ifelse(is.null(padjustCutoff), "pvalue", "p.adjust")
  metric_value <- ifelse(is.null(padjustCutoff), pvalueCutoff, padjustCutoff)
  pvalueCutoff <- ifelse(is.null(pvalueCutoff), 1.01, pvalueCutoff)
  padjustCutoff <- ifelse(is.null(padjustCutoff), 1.01, padjustCutoff)


  ## Get the list of top enriched in either dataset
  res_sub <- gseaResList %>%
    imap(.f = function(enrichment, cmp) {
      df <- enrichment@result
      df$Comparison <- cmp

      df$nCore <- sapply(strsplit(df$core_enrichment, split = "/"), length)
      df$score <- abs(df$NES) * -log10(df$pvalue) * df$nCore



      if (filter) {
        df.Up <- df %>%
          subset(pvalue < pvalueCutoff & p.adjust < padjustCutoff & NES >= nesCutoff) %>%
          arrange(-score)

        df.Down <- df %>%
          subset(pvalue < pvalueCutoff & p.adjust < padjustCutoff & NES <= -nesCutoff) %>%
          arrange(-score)

        ntop <- round(topTerm / 2)

        df <- rbind(head(df.Up, ntop), head(df.Down, ntop))
        return(df)
      } else {
        df <- df[order(df[["score"]], decreasing = TRUE), , drop = FALSE]
        return(head(df, topTerm))
      }
    }) %>%
    do.call(what = "rbind")

  ## Combine info about the top-enriched genesets from both datasets
  topTerms <- res_sub$Description %>% unique()

  if (length(keys.to.filter) > 0) {
    for (term in keys.to.filter) {
      topTerms <- grep(pattern = term, x = topTerms, value = T, invert = T)
    }
  }

  res_sub <- gseaResList %>%
    imap(.f = function(enrichment, cmp) {
      df <- enrichment@result
      df$Comparison <- cmp

      df$nCore <- sapply(strsplit(df$core_enrichment, split = "/"), length)
      df$score <- abs(df$NES) * -log10(df$pvalue) * df$nCore

      df.sig <- df %>%
        subset(pvalue < pvalueCutoff & p.adjust < padjustCutoff & abs(NES) >= nesCutoff) %>%
        arrange(-score)

      df.sig <- subset(df.sig, Description %in% topTerms)

      return(df.sig)
    }) %>%
    do.call(what = "rbind")



  res_sub[["Description"]] <- toupper(res_sub[["Description"]])
  res_sub[["Description"]] <- gsub(prefix, "", res_sub[["Description"]])
  res_sub[["Description"]] <- stringr::str_trunc(res_sub[["Description"]], width = 80, side = "right")


  res_sub[["Significant"]] <- res_sub[[metric]] < metric_value
  res_sub[["Significant"]] <- factor(res_sub[["Significant"]], levels = c("TRUE", "FALSE"))

  res_sub.mat <- res_sub %>%
    dplyr::select(Description, Comparison, NES) %>%
    pivot_wider(names_from = Comparison, values_from = NES, values_fill = 0) %>%
    column_to_rownames("Description")


  hc <- hclust(dist(res_sub.mat))
  lvl <- rownames(res_sub.mat)[hc$order]
  res_sub$Description <- factor(res_sub$Description, levels = lvl)


  if (!is.null(cmpOrder)) {
    res_sub$Comparison <- factor(res_sub$Comparison, levels = cmpOrder)
  }


  res_sub$score <- abs(res_sub$NES) * -log10(res_sub$pvalue) * res_sub$nCore

  res_sub <- res_sub %>%
    arrange(Comparison, -score)


  res_sub$Description <- factor(res_sub$Description, levels = unique(res_sub$Description))

  p <- ggplot(res_sub, aes(x = Comparison, y = Description)) +
    geom_point(aes_string(size = pt.size, fill = "NES", color = "Significant"), shape = 21, stroke = 0.5) +
    scale_size_area(name = pt.size, max_size = 6, n.breaks = 4) +
    guides(size = guide_legend(override.aes = list(fill = "grey30", shape = 21), order = 2)) +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.5)) +
    scale_fill_gradientn(
      name = "NES",
      n.breaks = 4,
      limits = c(-max(abs(res_sub[["NES"]])), max(abs(res_sub[["NES"]]))),
      colors = SCP:::palette_scp(palette = palette, palcolor = palcolor),
      guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", barheight = 4, barwidth = 1, order = 1)
    ) +
    scale_color_manual(
      name = paste0("Significant\n(", metric, "<", metric_value, ")", collapse = ""), values = c("TRUE" = "black", "FALSE" = "grey90"),
      # guide = if (isTRUE(only_sig)) guide_none() else guide_legend()
      guide = guide_legend()
    ) +
    SCP::theme_scp(
      legend.position = "right",
      legend.direction = "vertical",
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(lineheight = 0.7, hjust = 1),
      plot.subtitle = element_text(hjust = 0.5)
    )

  #+
  # facet_grid(Database ~ ., scales = "free") +
  # SCP:::theme_scp(
  #   aspect.ratio = NULL,
  #   base_size = 12,
  #   panel.grid.major = element_line(colour = "grey80", linetype = 2),
  #   strip.background.y = element_rect(fill = "white", color = "black", linetype = 1, linewidth = 1),
  #   legend.position = "right",
  #   legend.direction = "vertical",
  #   axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
  #   axis.text.y = element_text(
  #     lineheight = 0.7, hjust = 1,
  #     face = ifelse(grepl("\n", levels(res_sub[["Description"]])), "italic", "plain")
  #   )
  # )

  return(p)
}

GSEAPlot <- function(gseaResList, pvalueCutoff = NULL,
                     padjustCutoff = 0.05,
                     nesCutoff = 1,
                     palette = "Spectral", palcolor = NULL,
                     filter = TRUE,
                     toremove = NULL,
                     topTerm = 15) {
  metric <- ifelse(is.null(padjustCutoff), "pvalue", "p.adjust")
  metric_value <- ifelse(is.null(padjustCutoff), pvalueCutoff, padjustCutoff)
  pvalueCutoff <- ifelse(is.null(pvalueCutoff), 1, pvalueCutoff)
  padjustCutoff <- ifelse(is.null(padjustCutoff), 1, padjustCutoff)



  res_sub <- gseaResList %>%
    imap(.f = function(enrichment, cmp) {
      df <- enrichment@result
      df$Comparison <- cmp


      if (filter) {
        df <- df %>%
          subset(pvalue < pvalueCutoff & p.adjust < padjustCutoff & abs(NES) >= nesCutoff)
      }

      df <- df[order(df[[metric]]), , drop = FALSE]
      return(head(df, topTerm))
    }) %>%
    do.call(what = "rbind")


  res_sub <- gseaResList %>%
    imap(.f = function(enrichment, cmp) {
      df <- enrichment@result
      df$Comparison <- cmp

      if (!is.null(toremove)) {
        for (w in toremove) {
          pos <- grep(w, df$Description, invert = T, ignore.case = T)
          df <- df[pos, ]
        }
      }

      df$nCore <- sapply(strsplit(df$core_enrichment, split = "/"), length)
      df$score <- abs(df$NES) * -log10(df$pvalue) * df$nCore

      df.sig <- df %>%
        subset(pvalue < pvalueCutoff & p.adjust < padjustCutoff & abs(NES) >= nesCutoff) %>%
        arrange(-score)

      df.sig <- head(df.sig, topTerm)

      return(df.sig)
    }) %>%
    do.call(what = "rbind")


  res_sub[["Description"]] <- toupper(res_sub[["Description"]])
  res_sub[["Description"]] <- gsub("GOBP_", "", res_sub[["Description"]])
  res_sub[["Description"]] <- stringr::str_trunc(res_sub[["Description"]], width = 50, side = "right")


  res_sub[["Significant"]] <- res_sub[[metric]] < metric_value
  res_sub[["Significant"]] <- factor(res_sub[["Significant"]], levels = c("TRUE", "FALSE"))


  res_sub$score <- abs(res_sub$NES) * -log10(res_sub$pvalue) * res_sub$nCore
  res_sub <- res_sub %>%
    arrange(Comparison, -score)
  res_sub$Description <- factor(res_sub$Description, levels = unique(res_sub$Description) %>% rev())

  p <- ggplot(res_sub, aes(x = Comparison, y = Description)) +
    geom_point(aes(size = setSize, fill = NES, color = Significant), shape = 21, stroke = 0.5) +
    scale_size_area(name = "setSize", max_size = 6, n.breaks = 4) +
    guides(size = guide_legend(override.aes = list(fill = "grey30", shape = 21), order = 2)) +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.5)) +
    scale_fill_gradientn(
      name = "NES",
      n.breaks = 4,
      limits = c(-max(abs(res_sub[["NES"]])), max(abs(res_sub[["NES"]]))),
      colors = SCP:::palette_scp(palette = palette, palcolor = palcolor),
      guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", barheight = 4, barwidth = 1, order = 1)
    ) +
    scale_color_manual(
      name = paste0("Significant\n(", metric, "<", metric_value, ")", collapse = ""), values = c("TRUE" = "black", "FALSE" = "grey90"),
      # guide = if (isTRUE(only_sig)) guide_none() else guide_legend()
      guide = guide_legend()
    ) +
    SCP::theme_scp(
      legend.position = "right",
      legend.direction = "vertical",
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
      axis.text.y = element_text(lineheight = 0.7, hjust = 1, size = 8),
      plot.subtitle = element_text(hjust = 0.5)
    )

  #+
  # facet_grid(Database ~ ., scales = "free") +
  # SCP:::theme_scp(
  #   aspect.ratio = NULL,
  #   base_size = 12,
  #   panel.grid.major = element_line(colour = "grey80", linetype = 2),
  #   strip.background.y = element_rect(fill = "white", color = "black", linetype = 1, linewidth = 1),
  #   legend.position = "right",
  #   legend.direction = "vertical",
  #   axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
  #   axis.text.y = element_text(
  #     lineheight = 0.7, hjust = 1,
  #     face = ifelse(grepl("\n", levels(res_sub[["Description"]])), "italic", "plain")
  #   )
  # )

  return(p)
}

# Adapted from SCP: https://raw.githubusercontent.com/zhanghao-njmu/SCP/857572c014e7dec16d42771000ea91fc5434fe7f/R/SCP-plot.R
GSEAPlot.lines <- function(res_enrich, pvalueCutoff = NULL, padjustCutoff = 0.05,
                           nesCutoff = 1, palette = "Spectral", palcolor = NULL,
                           topTerm = 6, geneSetID = NULL, linewidth = 1.5,
                           line_alpha = 1, line_color = "#6BB82D",
                           n_coregene = 5, features_label = NULL,
                           rel_heights = c(1.5, 0.5, 1),
                           rel_width = 3,
                           subplots = 1:3,
                           comparison = NULL) {
  if (is.null(geneSetID)) {
    cli::cli_abort("Please provide a geneSetID")
  } else {
    geneSetID_use <- geneSetID
  }

  metric <- ifelse(is.null(padjustCutoff), "pvalue", "p.adjust")
  metric_value <- ifelse(is.null(padjustCutoff), pvalueCutoff, padjustCutoff)
  pvalueCutoff <- ifelse(is.null(pvalueCutoff), 1, pvalueCutoff)
  padjustCutoff <- ifelse(is.null(padjustCutoff), 1, padjustCutoff)


  #
  # res_sub <- gseaResList %>%
  #   imap(.f = function(enrichment, cmp){
  #     df = enrichment@result
  #     df$Comparison = cmp
  #
  #     df = df %>%
  #       subset(pvalue < pvalueCutoff & p.adjust < padjustCutoff & abs(NES)>=nesCutoff)
  #
  #     df <- df[order(df[[metric]]), , drop = FALSE]
  #     return(df)
  #   }) %>%
  #   do.call(what="rbind")

  pos <- match(geneSetID_use, res_enrich@result$Description)

  gsdata <- SCP:::gsInfo(object = res_enrich, id_use = pos)

  stat <- res_enrich[pos, c("Description", "NES", metric)]
  rownames(stat) <- stat[, "Description"]
  stat$p.sig <- case_when(
    stat[[metric]] > 0.05 ~ "ns  ",
    stat[[metric]] <= 0.05 & stat[[metric]] > 0.01 ~ "*   ",
    stat[[metric]] <= 0.01 & stat[[metric]] > 0.001 ~ "**  ",
    stat[[metric]] <= 0.001 & stat[[metric]] > 0.0001 ~ "*** ",
    stat[[metric]] <= 0.0001 ~ "****"
  )

  gsdata$p.sig <- stat[gsdata$Description, "p.sig"]
  gsdata[["Description"]] <- SCP:::capitalize(gsdata[["Description"]])
  gsdata$DescriptionP <- paste(gsdata$p.sig, gsdata$Description)
  gsdata$DescriptionP <- factor(gsdata$DescriptionP, levels = unique(gsdata$DescriptionP))
  p <- ggplot(gsdata, aes(x = x)) +
    xlab(NULL) +
    theme_classic(12) +
    theme(
      panel.grid.major = element_line(colour = "grey90", linetype = 2),
      panel.grid.minor = element_line(colour = "grey90", linetype = 2)
    ) +
    scale_x_continuous(expand = c(0.01, 0))

  es_layer <- geom_line(aes(y = runningScore, color = DescriptionP),
    linewidth = linewidth, alpha = line_alpha
  )

  bg_dat <- data.frame(xmin = -Inf, xmax = Inf, ymin = c(0, -Inf), ymax = c(Inf, 0), fill = c(alpha("#C40003", 0.2), alpha("#1D008F", 0.2)))

  p1 <- p +
    geom_rect(data = bg_dat, mapping = aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill)), inherit.aes = FALSE) +
    geom_hline(yintercept = 0, linetype = 1, color = "grey40") +
    es_layer +
    ylab("Enrichment Score") +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line = element_blank(),
      panel.border = element_rect(color = "black", fill = "transparent", linewidth = 1),
      plot.margin = margin(t = 0.2, r = 0.2, b = 0, l = 0.2, unit = "cm"),
      legend.position = "right",
      legend.title = element_blank(),
      legend.background = element_rect(fill = "transparent")
    )

  i <- 0
  for (term in rev(levels(gsdata$DescriptionP))) {
    idx <- which(gsdata$ymin != 0 & gsdata$DescriptionP ==
      term)
    gsdata[idx, "ymin"] <- i
    gsdata[idx, "ymax"] <- i + 1
    i <- i + 1
  }

  ## add the genes FC bars
  p2 <- ggplot(gsdata, aes(x = x)) +
    geom_linerange(aes(ymin = ymin, ymax = ymax, color = DescriptionP), alpha = line_alpha) +
    xlab(NULL) +
    ylab(NULL) +
    theme_classic(12) +
    theme(
      legend.position = "none",
      plot.margin = margin(t = -0.1, b = 0, r = 0.2, l = 0.2, unit = "cm"),
      panel.border = element_rect(color = "black", fill = "transparent", linewidth = 1),
      axis.line.y = element_blank(), axis.line.x = element_blank(),
      axis.ticks = element_blank(), axis.text = element_blank()
    ) +
    scale_x_continuous(expand = c(0.01, 0)) +
    scale_y_continuous(expand = c(0, 0))


  ## Add annotations
  subtitle_use <- paste0("(NES=", round(stat[["NES"]], 3), ", ", metric, "=", format(stat[[metric]], digits = 3, scientific = TRUE), ", ", stat[["p.sig"]], ")")
  p1 <- p1 +
    annotate(
      geom = "segment", x = 0, xend = p$data$x[which.max(abs(p$data$runningScore))],
      y = p$data$runningScore[which.max(abs(p$data$runningScore))], yend = p$data$runningScore[which.max(abs(p$data$runningScore))], linetype = 2
    ) +
    annotate(
      geom = "segment", x = p$data$x[which.max(abs(p$data$runningScore))], xend = p$data$x[which.max(abs(p$data$runningScore))],
      y = 0, yend = p$data$runningScore[which.max(abs(p$data$runningScore))], linetype = 2
    ) +
    annotate(
      geom = "point", x = p$data$x[which.max(abs(p$data$runningScore))],
      y = p$data$runningScore[which.max(abs(p$data$runningScore))],
      fill = ifelse(stat[["NES"]] < 0, "#5E34F5", "#F52323"), color = "black", size = 2.5,
      shape = ifelse(stat[["NES"]] < 0, 25, 24)
    ) +
    labs(subtitle = subtitle_use) +
    theme(plot.subtitle = element_text(face = "italic"))


  ## Annotate some leading-edge genes
  if ((is.numeric(n_coregene) && n_coregene > 1) || length(features_label) > 0) {
    if (length(features_label) == 0) {
      features_label <- unlist(strsplit(gsdata$CoreGene[1], "/"))
      n_coregene <- min(n_coregene, length(features_label))
      features_label <- gsdata$GeneName[gsdata$GeneName %in% features_label][1:n_coregene]
    }

    df_gene <- gsdata[gsdata$position == 1 & gsdata$GeneName %in% features_label, , drop = FALSE]
    gene_drop <- features_label[!features_label %in% df_gene$GeneName]
    if (length(gene_drop) > 0) {
      warning("Gene ", paste(gene_drop, collapse = ","), " is not in the geneset of the ", gsdata$Description[1], immediate. = TRUE)
    }
    x_nudge <- diff(range(gsdata$x)) * 0.05
    y_nudge <- diff(range(gsdata$runningScore)) * 0.05
    p1 <- p1 + geom_point(
      data = df_gene,
      mapping = aes(y = runningScore), color = "black"
    ) +
      geom_text_repel(
        data = df_gene,
        mapping = aes(y = runningScore, label = GeneName),
        min.segment.length = 0, max.overlaps = 100, segment.colour = "grey40",
        color = "black", bg.color = "white", bg.r = 0.1, size = 4,
        nudge_x = ifelse(df_gene$runningScore >= 0, x_nudge, -x_nudge),
        nudge_y = ifelse(df_gene$runningScore > 0, -y_nudge, y_nudge)
      )
  }


  ### Add the FC scalling bar
  x <- p$data$x
  y <- y_raw <- p$data$geneList
  y[y > quantile(y_raw, 0.98)] <- quantile(y_raw, 0.98)
  y[y < quantile(y_raw, 0.02)] <- quantile(y_raw, 0.02)
  col <- rep("white", length(y))
  y_pos <- which(y > 0)
  if (length(y_pos) > 0) {
    y_pos_i <- cut(y[y_pos],
      breaks = seq(min(y[y_pos], na.rm = TRUE), max(y[y_pos], na.rm = TRUE), len = 100),
      include.lowest = TRUE
    )
    col[y_pos] <- colorRampPalette(c("#F5DCDC", "#C40003"))(100)[y_pos_i]
  }

  y_neg <- which(y < 0)
  if (length(y_neg) > 0) {
    y_neg_i <- cut(y[y_neg],
      breaks = seq(min(y[y_neg], na.rm = TRUE), max(y[y_neg], na.rm = TRUE), len = 100),
      include.lowest = TRUE
    )
    col[y_neg] <- colorRampPalette(c("#1D008F", "#DDDCF5"))(100)[y_neg_i]
  }


  ymin <- min(p2$data$ymin, na.rm = TRUE)
  ymax <- max(p2$data$ymax - p2$data$ymin, na.rm = TRUE) * 0.3
  xmin <- which(!duplicated(col))
  xmax <- xmin + as.numeric(table(col)[as.character(unique(col))])
  d <- data.frame(
    ymin = ymin, ymax = ymax, xmin = xmin,
    xmax = xmax, col = unique(col)
  )
  p2 <- p2 + geom_rect(
    aes(
      xmin = xmin, xmax = xmax,
      ymin = ymin, ymax = ymax, fill = I(col)
    ),
    data = d,
    alpha = 0.95, inherit.aes = FALSE
  )

  ### Add the FC bars

  df2 <- p$data
  df2$y <- p$data$geneList[df2$x]
  min_y <- df2$y[which.min(abs(df2$y))]
  corss_x <- median(df2$x[df2$y == min_y])
  p3 <- p + geom_segment(data = df2, aes(
    x = x, xend = x,
    y = y, yend = 0
  ), color = "grey30")

  positive_label <- " Positively correlated"
  negative_label <- "Negtively correlated "

  if (!is.null(comparison)) {
    cmp <- strsplit(comparison, split = "_vs_") %>% unlist()
    positive_label <- glue(" High in {cmp[1]}")
    negative_label <- glue("High in {cmp[2]} ")
  }


  if (max(df2$y) > 0) {
    p3 <- p3 + annotate(geom = "text", x = 0, y = Inf, vjust = 1.3, hjust = 0, color = "#C81A1F", size = 4, label = positive_label)
  }
  if (min(df2$y) < 0) {
    p3 <- p3 + annotate(geom = "text", x = Inf, y = -Inf, vjust = -0.3, hjust = 1, color = "#3C298C", size = 4, label = negative_label)
  }
  if (max(df2$y) > 0 && min(df2$y) < 0) {
    p3 <- p3 + geom_vline(xintercept = corss_x, linetype = 2, color = "black") +
      annotate(geom = "text", y = 0, x = corss_x, vjust = ifelse(diff(abs(range(df2$y))) > 0, -0.3, 1.3), size = 4, label = paste0("Zero cross at ", corss_x))
  }
  p3 <- p3 + ylab("Ranked List Metric") + xlab("Rank in Ordered Dataset") +
    theme(
      plot.margin = margin(t = -0.1, r = 0.2, b = 0.2, l = 0.2, unit = "cm"),
      axis.line = element_blank(), axis.line.x = element_blank(),
      panel.border = element_rect(color = "black", fill = "transparent", linewidth = 1)
    )
  if (length(geneSetID_use) == 1) {
    p1 <- p1 + ggtitle(gsdata$Description[1], subtitle = subtitle_use)
  }
  if (length(line_color) != length(geneSetID_use)) {
    color_use <- palette_scp(levels(gsdata$DescriptionP), palette = palette, palcolor = palcolor)
  } else {
    color_use <- line_color
  }
  p1 <- p1 + scale_color_manual(values = color_use)
  if (length(color_use) == 1) {
    p1 <- p1 + theme(legend.position = "none")
    p2 <- p2 + scale_color_manual(values = "black")
  } else {
    p2 <- p2 + scale_color_manual(values = color_use)
  }
  legend <- SCP:::get_legend(
    p1 +
      guides(color = guide_legend(
        ncol = 2,
        label.theme = element_text(size = 12),
        override.aes = list(size = 3)
      )) +
      theme(
        legend.position = "bottom",
        legend.spacing = unit(0, "cm"),
        legend.background = element_blank(),
        legend.box.margin = margin(0, 0, 0, 0),
        legend.margin = margin(0, 0, 0, 0)
      )
  )
  plotlist <- list(p1 + theme(legend.position = "none"), p2, p3)[subplots]
  if (length(subplots) == 1) {
    p_out <- plotlist[[1]] + theme(
      aspect.ratio = rel_heights[subplots] / rel_width,
      plot.margin = margin(t = 0.2, r = 0.2, b = 0.2, l = 0.2, unit = "cm")
    )
  } else {
    plotlist <- lapply(plotlist[subplots], SCP:::as_grob)
    rel_heights <- rel_heights[subplots]
    for (i in seq_along(plotlist)) {
      plotlist[[i]] <- SCP:::panel_fix(plotlist[[i]], height = rel_heights[i], units = "null", margin = 0, respect = TRUE, return_grob = TRUE)
      plotlist[[i]] <- SCP:::panel_fix(plotlist[[i]], width = rel_width, units = "null", margin = 0, respect = TRUE, return_grob = TRUE)
    }
    p_out <- do.call(rbind, c(plotlist, size = "first"))

    if (length(geneSetID_use) > 1) {
      p_out <- add_grob(p_out, legend, "top")
    }
    # lab <- textGrob(label = nm, rot = -90, hjust = 0.5)
    # p_out <- add_grob(p_out, lab, "right", clip = "off")
    p_out <- patchwork::wrap_plots(p_out)
  }

  return(p_out)
}

fixGeneNames <- function(counts) {
  if (!all(c("id", "symbol") %in% colnames(counts))) {
    stop("The 'counts' dataframe must contain both 'id' and 'symbol' columns.")
  }
  colsToUse <- setdiff(colnames(counts), c("id", "symbol"))

  isDup <- duplicated(counts$symbol)

  newNames <- counts$symbol
  newNames[isDup] <- glue::glue("{counts$symbol[isDup]}_{counts$id[isDup]}")

  mat <- data.matrix(counts[, -c(1:2)])

  rownames(mat) <- newNames

  return(mat)
}

getTopMAD <- function(mat, topgenes = 3000, log = TRUE, pseudo = 1) {
  suppressPackageStartupMessages(library("preprocessCore"))

  if (log) {
    mat_mad <- apply(mat, 1, function(x) mad(log2(x + pseudo), center = median(log2(x + 1))))
  } else {
    mat <- pheatmap:::scale_mat(mat, scale = "column")
    mat_mad <- apply(mat, 1, function(x) mad(x, center = median(x)))
  }

  mat_order <- mat[order(mat_mad, decreasing = T), ]
  mat_order <- mat_order[1:topgenes, ]
  return(mat_order)
}

getDEGStats <- function(DEres, cmp, n1, n2) {
  Up2 <- subset(DEres, log2FC >= 1 & FDR < 0.05)
  Down2 <- subset(DEres, log2FC <= -1 & FDR < 0.05)

  Up2NoFDR <- subset(DEres, log2FC >= 1 & P.Value < 0.05)
  Down2NoFDR <- subset(DEres, log2FC <= -1 & P.Value < 0.05)

  Up1.5 <- subset(DEres, log2FC >= log2(1.5) & FDR < 0.05)
  Down1.5 <- subset(DEres, log2FC <= -log2(1.5) & FDR < 0.05)

  Up1.5NoFDR <- subset(DEres, log2FC >= log2(1.5) & P.Value < 0.05)
  Down1.5NoFDR <- subset(DEres, log2FC <= -log2(1.5) & P.Value < 0.05)

  gps <- strsplit(cmp, split = "_vs_") %>% unlist()

  DEstats <- tibble(
    Target_Group = gps[1],
    Control_Group = gps[2],
    nTarget_samples = n1,
    nControl_samples = n2,
    Criteria = c("FC >= 2 & FDR < 0.05", "FC >= 2 & P.Value < 0.05", "FC >= 1.5 & FDR < 0.05", "FC >= 1.5 & P.Value < 0.05"),
    Up = c(nrow(Up2), nrow(Up2NoFDR), nrow(Up1.5), nrow(Up1.5NoFDR)),
    Down = c(nrow(Down2), nrow(Down2NoFDR), nrow(Down1.5), nrow(Down1.5NoFDR))
  )
  DEstats$Total <- DEstats$Up + DEstats$Down


  return(DEstats)
}

build_diablo <- function(stool_mobj,
                         BM_v,
                         BM_RNA_meta2,
                         degSpecies,
                         degGenes,
                         group_to_use = c("Term", "Preterm"),
                         ncomp = 4,
                         comp_plot = 1,
                         output_dir = "../data/BM_reAnalysis2/Analysis/IntegrativeAnalysis",
                         seed = 123,
                         force_min_microbiome_keepX = 15,
                         quant_edge = 0.85,
                         selected_gene_vectors = NULL,
                         heatmap_highlight_genes = NULL) {
  # group_to_use <- match.arg(group_to_use)
  fs::dir_create(output_dir)

  species_cpt <- stool_mobj$taxa_abund$Species
  if (all(rownames(stool_mobj$sample_table) == colnames(species_cpt))) {
    colnames(species_cpt) <- stool_mobj$sample_table$ID
  } else {
    cli::cli_abort("Sample name mismatch between stool_mobj and species_cpt")
  }

  expr_touse <- BM_v$E
  if (all(colnames(expr_touse) == BM_RNA_meta2$SampleID)) {
    colnames(expr_touse) <- BM_RNA_meta2$ID
  }

  meta_sub <- BM_RNA_meta2 %>%
    filter(Group %in% group_to_use)

  ids_use <- meta_sub$ID
  grp_factor <- meta_sub$Stage2

  species_cpt <- species_cpt[, ids_use, drop = FALSE]

  species_cpt <- vegan::decostand(t(species_cpt),
    method = "hellinger",
    pseudocount = 1, logbase = 2, MARGIN = 1
  ) %>% t()
  species_cpt <- 100 * species_cpt
  rownames(species_cpt) <- gsub(".*\\|s_", "s_", rownames(species_cpt))
  species_cpt <- species_cpt[intersect(rownames(species_cpt), degSpecies), , drop = FALSE]

  # Remove near-zero variance species
  nzv <- nearZeroVar(t(species_cpt), uniqueCut = 10)
  kp <- setdiff(1:nrow(species_cpt), nzv$Position)
  species_cpt <- species_cpt[kp, ]


  expr_touse <- expr_touse[intersect(rownames(expr_touse), degGenes), ids_use, drop = FALSE]

  data_list <- list(
    Expression  = t(expr_touse),
    Microbiome  = t(species_cpt)
  )
  Y <- factor(grp_factor)

  design <- matrix(0.1,
    ncol = length(data_list), nrow = length(data_list),
    dimnames = list(names(data_list), names(data_list))
  )
  diag(design) <- 0

  set.seed(seed)
  diablo_init <- block.plsda(data_list, Y, ncomp = min(10, ncomp), design = design)
  suppressMessages(
    perf_init <- perf(diablo_init, validation = "Mfold", folds = 3, nrepeat = 3, progressBar = FALSE)
  )

  # test.keepX <- list(
  #   Expression = round(seq(5, min(40, ncol(data_list$Expression)), length.out = 12)),
  #   Microbiome = round(seq(5, min(15, ncol(data_list$Microbiome)), length.out = 8))
  # )

  # tune_res <- tune.block.splsda(
  #   data_list, Y,
  #   ncomp = ncomp,
  #   test.keepX = test.keepX,
  #   design = design,
  #   validation = "Mfold",
  #   folds = 3,
  #   nrepeat = 5,
  #   progressBar = TRUE,
  #   BPPARAM = BiocParallel::SnowParam(workers = 6),
  #   dist = "max.dist"
  # )
  #
  # list.keepX <- tune_res$choice.keepX
  # if(!is.null(force_min_microbiome_keepX)){
  #   list.keepX$Microbiome[ list.keepX$Microbiome < force_min_microbiome_keepX ] <- force_min_microbiome_keepX
  #   list.keepX$Microbiome[ list.keepX$Microbiome > ncol(data_list$Microbiome) ] <- ncol(data_list$Microbiome)
  # }

  list.keepX <- list(
    Expression = rep(ncol(data_list$Expression), ncomp),
    Microbiome = rep(ncol(data_list$Microbiome), ncomp)
  )


  model <- block.splsda(data_list, Y, ncomp = ncomp, keepX = list.keepX, design = design)

  return(model)
}

build_integration_network <- function(stool_mobj,
                                      BM_v,
                                      BM_RNA_meta2,
                                      degSpecies,
                                      degGenes,
                                      group_to_use = c("Term", "Preterm"),
                                      ncomp = 4,
                                      comp_plot = 1,
                                      output_dir = "../data/BM_reAnalysis2/Analysis/IntegrativeAnalysis",
                                      seed = 123,
                                      force_min_microbiome_keepX = 15,
                                      quant_edge = 0.85,
                                      selectegenes_diablo = NULL,
                                      selectedspecies = NULL,
                                      heatmap_highlight_genes = NULL) {
  # group_to_use <- match.arg(group_to_use)
  fs::dir_create(output_dir)

  species_cpt <- stool_mobj$taxa_abund$Species
  if (all(rownames(stool_mobj$sample_table) == colnames(species_cpt))) {
    colnames(species_cpt) <- stool_mobj$sample_table$ID
  } else {
    cli::cli_abort("Sample name mismatch between stool_mobj and species_cpt")
  }

  expr_touse <- BM_v$E
  if (all(colnames(expr_touse) == BM_RNA_meta2$SampleID)) {
    colnames(expr_touse) <- BM_RNA_meta2$ID
  }

  meta_sub <- BM_RNA_meta2 %>%
    filter(Group %in% group_to_use)

  ids_use <- meta_sub$ID
  grp_factor <- meta_sub$Stage2

  species_cpt <- species_cpt[, ids_use, drop = FALSE]

  species_cpt <- vegan::decostand(t(species_cpt),
    method = "hellinger",
    pseudocount = 1, logbase = 2, MARGIN = 1
  ) %>% t()
  species_cpt <- 100 * species_cpt
  rownames(species_cpt) <- gsub(".*\\|s_", "s_", rownames(species_cpt))
  species_cpt <- species_cpt[intersect(rownames(species_cpt), degSpecies), , drop = FALSE]

  # Remove near-zero variance species
  nzv <- nearZeroVar(t(species_cpt), uniqueCut = 10)
  kp <- setdiff(1:nrow(species_cpt), nzv$Position)
  species_cpt <- species_cpt[kp, ]

  expr_touse <- expr_touse[intersect(rownames(expr_touse), degGenes), ids_use, drop = FALSE]

  data_list <- list(
    Expression  = t(expr_touse),
    Microbiome  = t(species_cpt)
  )
  Y <- factor(grp_factor)

  design <- matrix(0.1,
    ncol = length(data_list), nrow = length(data_list),
    dimnames = list(names(data_list), names(data_list))
  )
  diag(design) <- 0

  set.seed(seed)
  diablo_init <- block.plsda(data_list, Y, ncomp = min(10, ncomp), design = design)
  suppressMessages(
    perf_init <- perf(diablo_init, validation = "Mfold", folds = 3, nrepeat = 3, progressBar = FALSE)
  )

  test.keepX <- list(
    Expression = round(seq(5, min(40, ncol(data_list$Expression)), length.out = 12)),
    Microbiome = round(seq(5, min(15, ncol(data_list$Microbiome)), length.out = 8))
  )

  tune_res <- tune.block.splsda(
    data_list, Y,
    ncomp = ncomp,
    test.keepX = test.keepX,
    design = design,
    validation = "Mfold",
    folds = 3,
    nrepeat = 5,
    progressBar = TRUE,
    BPPARAM = BiocParallel::SnowParam(workers = 6),
    dist = "max.dist"
  )

  list.keepX <- tune_res$choice.keepX
  if (!is.null(force_min_microbiome_keepX)) {
    list.keepX$Microbiome[list.keepX$Microbiome < force_min_microbiome_keepX] <- force_min_microbiome_keepX
    list.keepX$Microbiome[list.keepX$Microbiome > ncol(data_list$Microbiome)] <- ncol(data_list$Microbiome)
  }

  model <- block.splsda(data_list, Y, ncomp = ncomp, keepX = list.keepX, design = design)

  # Optional re-weighting of selected genes (e.g. to jitter or emphasize)

  if (!is.null(selectegenes_diablo)) {
    for (g in rownames(selectegenes_diablo$loadings$Expression)) {
      if (g %in% rownames(model$loadings$Expression)) {
        if (all(model$loadings$Expression[g, ] == 0)) {
          model$loadings$Expression[g, ] <- selectegenes_diablo$loadings$Expression[g, ]
        }
      }
    }
  }


  if (!is.null(selectegenes_diablo)) {
    for (g in rownames(selectegenes_diablo$loadings$Microbiome)) {
      if (g %in% rownames(model$loadings$Microbiome)) {
        if (all(model$loadings$Microbiome[g, ] == 0)) {
          model$loadings$Microbiome[g, ] <- selectegenes_diablo$loadings$Microbiome[g, ]
        }
      }
    }
  }


  # Heatmap / CIM (not saved automatically unless desired)
  # cim_res <- cimDiablo(model)
  # cim_mat <- t(cim_res$mat)

  # Network
  net_tmp <- mixOmics::network(model,
    blocks = c(1, 2),
    cutoff = 0, plot.graph = FALSE,
    size.node = 0.05,
    layout.fun = layout_with_mds,
    lwd.edge = 2,
    color.edge = colorRampPalette(c("#ff0000", "white", "#008000"))(6),
    show.color.key = FALSE
  )

  g_all <- net_tmp$gR
  E(g_all)$association <- E(g_all)$weight
  # thr <- quantile(abs(E(g_all)$weight), quant_edge)
  thr <- quant_edge

  net_filtered <- mixOmics::network(model,
    blocks = c(1, 2),
    cutoff = thr,
    plot.graph = FALSE,
    size.node = 0.05,
    layout.fun = layout_with_mds,
    lwd.edge = 2,
    color.edge = colorRampPalette(c("#ff0000", "white", "#008000"))(6),
    show.color.key = TRUE
  )

  gR <- net_filtered$gR
  V(gR)$shape[V(gR)$group == "Microbiome"] <- "square"
  V(gR)$shape[V(gR)$group == "Expression"] <- "circle"
  V(gR)$color[V(gR)$group == "Microbiome"] <- "#F2C811"
  V(gR)$color[V(gR)$group == "Expression"] <- "#8C57A2FF"

  # Decompose & merge layouts
  subgraphs <- decompose(gR)
  layouts <- lapply(subgraphs, layout_nicely)
  merged_layout <- merge_coords(subgraphs, layouts)
  g_disjoint <- disjoint_union(subgraphs)

  # Rank important nodes per omics by betweenness
  top_nodes <- lapply(unique(V(g_disjoint)$group), function(gr) {
    sg <- induced_subgraph(g_disjoint, V(g_disjoint)$group == gr)
    head(names(sort(betweenness(sg), decreasing = TRUE)), 15)
  })
  names(top_nodes) <- unique(V(g_disjoint)$group)

  node_sizes <- rep(4, vcount(g_disjoint))
  node_sizes[V(g_disjoint)$label %in% unlist(top_nodes)] <- 10


  lbl <- V(g_disjoint)$label
  lbl[!lbl %in% c(heatmap_highlight_genes, gsub("_Microbiome", "", top_nodes[[2]]), selectedspecies)] <- ""

  bb <- layout_as_backbone(g_disjoint, keep = 0.9)
  global_alpha <- 0.7
  E(g_disjoint)$weight <- 10 * abs(E(g_disjoint)$weight) / max(abs(E(g_disjoint)$weight))

  cmp <- glue::glue_collapse(group_to_use, sep = "_vs_")

  readr::write_rds(g_disjoint, file = glue::glue("{cmp}_final_Network.rds"))
  pdf(
    file = file.path(output_dir, glue::glue("{cmp}_final_Network.pdf")),
    width = 10, height = 10
  )
  plot(g_disjoint,
    layout = bb$xy,
    vertex.label = lbl,
    vertex.size = node_sizes,
    vertex.label.cex = 0.9,
    edge.curved = 0.1,
    edge.color = adjustcolor(E(g_disjoint)$color, alpha.f = global_alpha),
    vertex.color = adjustcolor(V(g_disjoint)$color, alpha.f = global_alpha)
  )
  dev.off()


  # Degree table


  degree_tbl <- tibble::tibble(
    Comparison = cmp,
    node = V(g_disjoint)$name %||% V(g_disjoint)$label,
    type = dplyr::recode(V(g_disjoint)$group,
      "Microbiome" = "Bacteria",
      "Expression" = "Gene",
      .default = V(g_disjoint)$group
    ),
    degree = igraph::degree(g_disjoint, mode = "all"),
    betweenness = igraph::betweenness(g_disjoint, directed = FALSE, normalized = F, weights = V(g_disjoint)$weight),
    eigen_centrality = igraph::eigen_centrality(g_disjoint, directed = FALSE, scale = T)$vector
  )

  writeExcelSheet(
    data = degree_tbl,
    sheetName = "Association_Network",
    outputFilePath = file.path(
      output_dir,
      glue::glue("{cmp}_final_Network.xlsx")
    )
  )

  # Component scores correlation plot
  comp_df <- do.call(cbind, lapply(model$variates, function(x) x[, comp_plot, drop = FALSE])) %>%
    as.data.frame()
  colnames(comp_df) <- names(model$variates)
  comp_df$Group <- model$Y

  cr <- cor(comp_df$Expression, comp_df$Microbiome)

  p_scatter <- plotthis::DimPlot(comp_df,
    group_by = "Group",
    pt_size = 3,
    palette = "qPBI",
    add_mark = TRUE,
    mark_type = "ellipse"
  ) +
    ggplot2::geom_text(
      data = data.frame(
        x = min(comp_df$Expression),
        y = min(comp_df$Microbiome),
        label = glue::glue("r={round(cr,2)}")
      ),
      ggplot2::aes(x = x, y = y, label = label),
      size = 5
    )

  ggplot2::ggsave(
    filename = file.path(
      output_dir,
      glue::glue("{cmp}_Expression_16S_Correlation.pdf")
    ),
    plot = p_scatter, width = 5, height = 5
  )


  col_fun1 <- colorRamp2(
    c(-0.4, 0, 0.4),
    c("#3FA9F5", "white", "#FF931E")
  )

  assoc_mat <- igraph::as_adjacency_matrix(net_filtered$gR, attr = "weight") %>% as.matrix()

  omics <- sapply(rownames(assoc_mat), function(x) {
    x <- gsub("_Microbiome|_Expression", "", x)
    for (dt in names(model$X)) {
      if (x %in% colnames(model$X[[dt]])) {
        return(dt)
      }
    }
  })

  assoc_mat_interOmics <- assoc_mat[omics == "Expression", omics == "Microbiome"]

  colnames(assoc_mat_interOmics) <- gsub("_Microbiome|_Expression", "", colnames(assoc_mat_interOmics))
  rownames(assoc_mat_interOmics) <- gsub("_Microbiome|_Expression", "", rownames(assoc_mat_interOmics))

  colnames(assoc_mat_interOmics) <- gsub("[kpcofgs]__", "", colnames(assoc_mat_interOmics))
  rownames(assoc_mat_interOmics) <- gsub("[kpcofgs]__", "", rownames(assoc_mat_interOmics))


  if (!is.null(heatmap_highlight_genes)) {
    pos <- which(rownames(assoc_mat_interOmics) %in% heatmap_highlight_genes)

    ha <- rowAnnotation(foo = anno_mark(
      at = pos,
      labels = rownames(assoc_mat_interOmics)[pos],
      labels_gp = gpar(fontsize = 12)
    ))

    ht <- Heatmap(
      assoc_mat_interOmics,
      border = TRUE,
      right_annotation = ha,
      col = col_fun1,
      rect_gp = gpar(col = "white", lwd = 1.5),
      border_gp = gpar(col = "gray20", lty = 1, lwd = 1.2),
      row_gap = unit(1.5, "mm"),
      column_gap = unit(1.5, "mm"),
      row_names_gp = gpar(fontsize = 8),
      column_names_gp = gpar(fontsize = 8),
      show_row_names = F,
      show_column_dend = F,
      show_row_dend = F,
      name = "Association"
    )
  } else {
    ht <- Heatmap(
      assoc_mat_interOmics,
      border = TRUE,
      col = col_fun1,
      rect_gp = gpar(col = "white", lwd = 1.5),
      border_gp = gpar(col = "gray20", lty = 1, lwd = 1.2),
      row_gap = unit(1.5, "mm"),
      column_gap = unit(1.5, "mm"),
      row_names_gp = gpar(fontsize = 8),
      column_names_gp = gpar(fontsize = 8),
      show_row_names = T,
      show_column_dend = F,
      show_row_dend = F,
      name = "Association"
    )
  }

  pdf(glue("{output_dir}/{cmp}_Expression_16S_Association_heatmap.pdf"), width = 9, height = 10)
  draw(ht, heatmap_legend_side = "right", column_title = "Association between selected features", column_title_gp = gpar(fontsize = 14, fontface = "bold"))
  dev.off()

  list(
    model = model,
    net_tmp = net_tmp,
    net_filtered = net_filtered,
    network_graph = g_disjoint,
    degree_table = degree_tbl,
    top_nodes = top_nodes,
    cutoff = thr,
    component_plot = p_scatter,
    heatmap = ht
  )
}

save_figure <- function(plot, path, width = 7, height = 6, dpi = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  ggsave(
    filename = paste0(path, ".pdf"),
    plot = plot,
    width = width,
    height = height
  )

  ggsave(
    filename = paste0(path, ".png"),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi
  )
}

