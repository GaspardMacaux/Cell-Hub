# venn_diagram_functions.R

safeIntersect <- function(x, y) {
  # Safe intersection function
  if (length(x) > 0 && length(y) > 0) {
    return(intersect(x, y))
  } else {
    return(character(0))
  }
}

safeSetdiff <- function(x, y) {
  # Safe set difference function
  if (length(x) > 0) {
    if (length(y) > 0) {
      return(setdiff(x, y))
    } else {
      return(x)
    }
  } else {
    return(character(0))
  }
}

calculateOverlaps <- function(gene_lists, list_names, gene_directions = NULL) {
  # Function to calculate overlaps between sets
  # gene_directions: named list of dataframes with columns 'gene' and 'direction' ('+' or '-')
  
  if (length(gene_lists) < 2) {
    return(NULL)
  }
  
  # All individual sets
  all_combinations <- list()
  for (i in 1:length(gene_lists)) {
    name <- list_names[i]
    all_combinations[[name]] <- gene_lists[[i]]
  }
  
  # Intersections between sets - WITH DIRECTION CHECKING
  if (length(gene_lists) >= 2) {
    for (i in 2:length(gene_lists)) {
      # All combinations of i elements
      combos <- combn(1:length(gene_lists), i, simplify = FALSE)
      for (combo in combos) {
        # Start with first set
        intersection <- gene_lists[[combo[1]]]
        name_parts <- list_names[combo[1]]
        
        # Add intersections with other sets
        for (j in 2:length(combo)) {
          intersection <- safeIntersect(intersection, gene_lists[[combo[j]]])
          name_parts <- c(name_parts, list_names[combo[j]])
        }
        
        # CRITICAL FIX: Filter intersection to keep only genes with SAME direction
        if (!is.null(gene_directions) && length(intersection) > 0) {
          # Check direction consistency for each gene in intersection
          valid_genes <- character(0)
          
          for (gene in intersection) {
            # Get direction of this gene in each set of the combo
            directions <- character(length(combo))
            all_found <- TRUE
            
            for (k in 1:length(combo)) {
              set_idx <- combo[k]
              set_name <- list_names[set_idx]
              
              # Find gene direction in this set
              if (!is.null(gene_directions[[set_name]])) {
                gene_row <- gene_directions[[set_name]][gene_directions[[set_name]]$gene == gene, ]
                if (nrow(gene_row) > 0) {
                  directions[k] <- gene_row$direction[1]
                } else {
                  all_found <- FALSE
                  break
                }
              } else {
                all_found <- FALSE
                break
              }
            }
            
            # Only keep gene if it has the same direction in ALL sets
            if (all_found && length(unique(directions)) == 1) {
              valid_genes <- c(valid_genes, gene)
            }
          }
          
          intersection <- valid_genes
          message(paste("Filtered intersection for", paste(name_parts, collapse = " & "), 
                        "- kept", length(valid_genes), "genes with consistent direction"))
        }
        
        combo_name <- paste(name_parts, collapse = " & ")
        all_combinations[[combo_name]] <- intersection
      }
    }
  }
  
  return(all_combinations)
}

storeDETable <- function(table_storage, table_data, table_name, description, type, parameters) {
  # Store differential expression table for Venn diagrams, volcano plots and enrichment.
  # Gene names are kept both as row names (read by filterGeneList and the volcano plot) and in a 'gene' column:
  # some tables (exclusive biomarkers) arrive with row numbers as row names and the genes in a 'gene' column.
  if (is.null(table_data) || nrow(table_data) == 0) {
    showNotification("Cannot store an empty table.", type = "warning")
    return(list(success = FALSE, storage = table_storage, message = "Cannot store an empty table."))
  }
  table_data <- as.data.frame(table_data)
  if ("gene" %in% colnames(table_data)) {
    genes <- as.character(table_data$gene)
    if (anyNA(genes) || any(genes == "") || anyDuplicated(genes) > 0) {
      msg <- "The 'gene' column has missing or duplicated values: table not stored."
      showNotification(msg, type = "warning")
      return(list(success = FALSE, storage = table_storage, message = msg))
    }
    rownames(table_data) <- genes
  } else {
    if (all(grepl("^[0-9]+$", rownames(table_data)))) {
      msg <- "The table has no gene names (no 'gene' column and numeric row names): table not stored."
      showNotification(msg, type = "warning")
      return(list(success = FALSE, storage = table_storage, message = msg))
    }
    table_data$gene <- rownames(table_data)
  }
  
  # Create entry for storage
  table_entry <- list(
    name = table_name,
    description = description,
    data = table_data,
    type = type,
    gene_list = rownames(table_data),
    timestamp = Sys.time(),
    parameters = parameters
  )
  
  # Add to storage
  current_tables <- table_storage
  current_tables[[table_name]] <- table_entry
  
  msg <- paste0("Stored ", nrow(table_data), " genes in '", description, "'")
  showNotification(msg, type = "message")
  return(list(success = TRUE, storage = current_tables, message = msg))
}

filterGeneList <- function(table_storage, table_name, significant_only, log_fc_threshold, p_val_threshold, use_adjusted_p, direction) {
  # Genes of a stored table passing the user filters. Rows are selected with which(): a logical index containing NA
  # (missing p-value or fold change) would otherwise add rows named "NA", "NA.1", ... that end up in the Venn lists
  if (is.null(table_name) || table_name == "" || is.null(table_storage[[table_name]])) return(character(0))
  gene_table <- table_storage[[table_name]]$data
  p_val <- suppressWarnings(as.numeric(gene_table$p_val))
  p_val_adj <- suppressWarnings(as.numeric(gene_table$p_val_adj))
  log_fc <- suppressWarnings(as.numeric(gene_table$avg_log2FC))
  keep <- !is.na(log_fc)
  # Significance filter: genes without a p-value (e.g. exclusive markers found without a test) are not significant
  if (isTRUE(significant_only)) {
    p <- if (isTRUE(use_adjusted_p)) p_val_adj else p_val
    keep <- keep & !is.na(p) & p < p_val_threshold
  }
  keep <- keep & switch(direction, up = log_fc > log_fc_threshold, down = log_fc < -log_fc_threshold, abs(log_fc) > log_fc_threshold)
  return(rownames(gene_table)[which(keep)])
}

# Set label of a Venn diagram wrapped on several lines: stored table descriptions run to 100 characters and more,
# and two of them on one line overprinted each other and ran past the image borders
wrapVennLabel <- function(label, width = 32, max_lines = 4) {
  # Line breaks preferred at the " | " separators of the descriptions, then at spaces; very long words are cut
  parts <- unlist(strsplit(as.character(label), " | ", fixed = TRUE))
  lines <- unlist(lapply(parts, function(p) {
    wrapped <- strwrap(p, width = width)
    unlist(lapply(wrapped, function(w) if (nchar(w) > width) substring(w, seq(1, nchar(w), width), pmin(seq(1, nchar(w), width) + width - 1, nchar(w))) else w))
  }))
  if (length(lines) > max_lines) lines <- c(lines[seq_len(max_lines - 1)], paste0(substr(lines[max_lines], 1, width - 3), "..."))
  return(paste(lines, collapse = "\n"))
}

generateVennDiagram <- function(gene_lists, list_names, colors = c("#FF6B6B", "#4ECDC4", "#45B7D1")) {
  # Generate Venn diagram object; set labels are wrapped and placed so that each stays inside the image
  # (labels above a circle are bottom-justified and labels below are top-justified, so extra lines grow away from the circles)
  n_sets <- length(list_names)
  if (!n_sets %in% c(2, 3)) stop("Venn diagrams support only 2 or 3 sets")
  x <- setNames(lapply(seq_len(n_sets), function(i) gene_lists[[i]]), LETTERS[seq_len(n_sets)])
  if (n_sets == 2) {
    # One label above the first circle and one below the second: long labels no longer share a line
    venn_obj <- venn.diagram(x = x, category.names = vapply(list_names, wrapVennLabel, character(1), width = 34), filename = NULL,
                             output = TRUE, lwd = 2, lty = "blank", fill = colors[1:2], alpha = 0.5, cex = 2, fontfamily = "sans",
                             cat.cex = 1.1, cat.fontfamily = "sans", cat.default.pos = "outer", cat.pos = c(0, 180),
                             cat.dist = c(0.03, 0.03), cat.just = list(c(0.5, 0), c(0.5, 1)), margin = 0.12, euler.d = FALSE, scaled = FALSE)
  } else {
    # Labels of A and B sit above their circles and C below; narrower wrapping keeps A and B apart
    venn_obj <- venn.diagram(x = x, category.names = vapply(list_names, wrapVennLabel, character(1), width = 24), filename = NULL,
                             output = TRUE, lwd = 2, lty = "blank", fill = colors[1:3], alpha = 0.5, cex = 1.5, fontfamily = "sans",
                             cat.cex = 1, cat.fontfamily = "sans", cat.default.pos = "outer", cat.pos = c(-25, 25, 180),
                             cat.dist = c(0.03, 0.03, 0.03), cat.just = list(c(0.5, 0), c(0.5, 0), c(0.5, 1)), margin = 0.2, euler.d = FALSE, scaled = FALSE)
  }
  return(venn_obj)
}

updateVennSelectInputs <- function(session, table_storage, input_ids) {
  # Update Venn diagram select inputs with available tables; an empty storage empties them too (after deleting every
  # table or loading another dataset, the deleted tables were still offered)
  table_choices <- c("None" = "", names(table_storage))
  for (input_id in input_ids) {
    updateSelectInput(session, input_id, choices = table_choices)
  }
}

processVennGeneration <- function(table_storage, selected_tables, filter_params, colors) {
  # Process complete Venn diagram generation
  tryCatch({
    selected_tables <- selected_tables[!is.na(selected_tables) & selected_tables != ""]
    if (length(selected_tables) < 2) return(list(success = FALSE, message = "Please select at least 2 gene lists for comparison"))
    missing_tables <- selected_tables[!selected_tables %in% names(table_storage)]
    if (length(missing_tables) > 0) return(list(success = FALSE, message = paste("Stored table not found (deleted?):", paste(missing_tables, collapse = ", "))))
    # Labels made unique: two runs of the same comparison share a description, and a duplicated label made one set overwrite the other
    descriptions <- vapply(selected_tables, function(tn) { d <- table_storage[[tn]]$description; if (is.null(d) || !nzchar(d)) tn else as.character(d) }, character(1))
    list_names <- make.unique(unname(descriptions), sep = " #")
    gene_lists <- list()
    gene_directions <- list()
    venn_lists <- list()
    for (i in seq_along(selected_tables)) {
      table_name <- selected_tables[i]
      gene_lists[[i]] <- filterGeneList(table_storage, table_name, filter_params$significant_only[[i]], filter_params$log_fc_threshold[[i]],
                                        filter_params$p_val_threshold, filter_params$use_adjusted_p, filter_params$direction)
      gene_table <- table_storage[[table_name]]$data
      fc <- suppressWarnings(as.numeric(gene_table$avg_log2FC[match(gene_lists[[i]], rownames(gene_table))]))
      direction <- ifelse(fc > 0, "+", "-")
      gene_directions[[list_names[i]]] <- data.frame(gene = gene_lists[[i]], direction = direction, stringsAsFactors = FALSE)
      # Diagram drawn on gene|direction tokens so its intersection counts match the direction-consistent lists of the table
      venn_lists[[i]] <- paste(gene_lists[[i]], direction, sep = "|")
      message(sprintf("[Venn] %s: %d genes (up %d, down %d)", list_names[i], length(gene_lists[[i]]), sum(direction == "+"), sum(direction == "-")))
    }
    # Calculate all overlaps with direction checking
    overlaps <- calculateOverlaps(gene_lists, list_names, gene_directions)
    venn_obj <- generateVennDiagram(venn_lists, list_names, colors)
    return(list(success = TRUE, venn_plot = venn_obj, overlaps = overlaps, list_names = list_names))
  }, error = function(e) {
    return(list(success = FALSE, message = paste("Error generating Venn diagram:", conditionMessage(e)[1])))
  })
}