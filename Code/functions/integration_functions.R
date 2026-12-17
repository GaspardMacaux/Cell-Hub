# integration_functions.R


############################## Seurat v5 Layer Management ##############################

prepareSeuratV5ForIntegration <- function(seurat_object) {
  # Prepare Seurat v5 object for integration by managing layers properly
  # Args:
  #   seurat_object: Seurat object to prepare
  # Returns:
  #   Prepared Seurat object with joined RNA layers, a counts layer and a log-normalized data layer
  if (packageVersion("Seurat") >= "5.0.0") {
    message("Preparing Seurat v5 object for integration...")
    tryCatch({
      if ("RNA" %in% names(seurat_object@assays)) {
        rna_layers <- names(seurat_object[["RNA"]]@layers)
        if (length(rna_layers) > 1) {
          message(paste("Found", length(rna_layers), "RNA layers, joining..."))
          seurat_object[["RNA"]] <- JoinLayers(seurat_object[["RNA"]])
        }
        existing <- names(seurat_object[["RNA"]]@layers)
        # Fallback counts from data only — never from scale.data or unknown layer order
        if (!"counts" %in% existing && "data" %in% existing) {
          message("Adding counts layer from data...")
          seurat_object[["RNA"]]@layers$counts <- seurat_object[["RNA"]]@layers[["data"]]
        }
        # A missing data layer is computed by log-normalization (copying raw counts would make every downstream
        # expression value, average and test read raw counts)
        if (!"data" %in% existing && "counts" %in% existing) {
          message("Adding data layer (LogNormalize of the counts)...")
          seurat_object <- NormalizeData(seurat_object, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
        }
      }
      message("Seurat v5 object prepared successfully")
    }, error = function(e) {
      message(paste("Warning: Could not prepare Seurat v5 object:", e$message))
    })
  }
  return(seurat_object)
}

cleanIntegratedSeuratV5 <- function(seurat_object) {
  # Join split layers of every Seurat v5 (Assay5) assay after integration; v3 assays (e.g. "integrated") and SCT assays have no layers to join
  for (assay_name in names(seurat_object@assays)) {
    if (!inherits(seurat_object[[assay_name]], "Assay5")) next
    if (length(SeuratObject::Layers(seurat_object[[assay_name]])) > 1) {
      message(paste("Joining layers in", assay_name, "assay"))
      seurat_object[[assay_name]] <- SeuratObject::JoinLayers(seurat_object[[assay_name]])
    }
  }
  return(seurat_object)
}

# Normalization, variable features and PCA of one raw dataset before integration (SCTransform or Seurat NormalizeData methods)
normalizeDatasetForIntegration <- function(seurat_object, normalization_method = "LogNormalize", log_function = message) {
  log_function("Normalizing and preprocessing...", "info")
  if (normalization_method == "SCTransform") {
    log_function("Using SCTransform for normalization", "info")
    seurat_object <- SCTransform(seurat_object, variable.features.n = 4000, verbose = FALSE)
    log_function("SCTransform completed", "success")
    DefaultAssay(seurat_object) <- "SCT"
    seurat_object <- runPCA_reproducible(seurat_object, npcs = 50, seed = 42, features = VariableFeatures(seurat_object), verbose = FALSE)
    log_function(paste("Variable features found:", length(VariableFeatures(seurat_object))), "info")
    log_function(paste("Default assay set to:", DefaultAssay(seurat_object)), "info")
  } else {
    log_function(paste0("Using ", normalization_method, " for normalization"), "info")
    seurat_object <- NormalizeData(seurat_object, normalization.method = normalization_method, verbose = FALSE)
    seurat_object <- FindVariableFeatures(seurat_object, selection.method = "vst", nfeatures = 4000, verbose = FALSE)
    # Variable features only (they are the only ones used by the PCA)
    seurat_object <- ScaleData(seurat_object, features = VariableFeatures(seurat_object), verbose = FALSE)
    seurat_object <- runPCA_reproducible(seurat_object, npcs = 50, seed = 42, features = VariableFeatures(seurat_object), verbose = FALSE)
    DefaultAssay(seurat_object) <- "RNA"
    log_function(paste("Variable features found:", length(VariableFeatures(seurat_object))), "info")
  }
  log_function("Preprocessing completed", "success")
  return(seurat_object)
}

# Gene Expression counts of a 10x matrix read by Read10X / Read10X_h5, which return a list when the file holds
# several feature types (Multiome peaks, antibody capture, CRISPR guides); the other modalities are not integrated
extract_gene_expression_counts <- function(data_10x, log_function = message) {
  if (!is.list(data_10x)) return(data_10x)
  if (!"Gene Expression" %in% names(data_10x)) {
    stop(paste("No Gene Expression matrix found. Feature types in the file:", paste(names(data_10x), collapse = ", ")))
  }
  other_types <- setdiff(names(data_10x), "Gene Expression")
  if (length(other_types) > 0) log_function(paste("Using the Gene Expression matrix; not loaded:", paste(other_types, collapse = ", ")), "info")
  data_10x[["Gene Expression"]]
}


preprocessRawDataset <- function(file_path, dataset_type, species,
                                 dataset_name, qc_params,
                                 normalization_method = "LogNormalize",
                                 log_function = message) {
  # Preprocess a single raw dataset for integration
  # Args:
  #   file_path: Path to the uploaded file (ZIP, H5, H5AD, or RDS)
  #   dataset_type: "snRNA_merge", "multiome_merge", or "seurat_object_merge"
  #   species: Species for mitochondrial pattern
  #   dataset_name: Name for the dataset
  #   qc_params: List with min_features_merge, max_features_merge, max_mt_percent_merge, skip_qc
  #   normalization_method: "LogNormalize", "SCTransform", "CLR", or "RC"
  #   log_function: Function to call for logging
  # Returns:
  #   Processed Seurat object ready for integration
  log_function(paste("Starting preprocessing for dataset:", dataset_name), "info")
  mt_pattern <- switch(species,
                       "mouse" = "^mt-",
                       "human" = "^MT-",
                       "rat" = "^Mt-",
                       "^mt-")
  skip_qc <- isTRUE(qc_params$skip_qc)
  log_function(paste("Mitochondrial pattern:", mt_pattern), "info")
  log_function("QC Parameters:", "info")
  # Thresholds are logged only when they are applied (hidden inputs keep their values when QC is skipped)
  if (skip_qc) {
    log_function("  - QC filtering: skipped (all cells kept)", "info")
  } else {
    log_function(paste("  - Min features:", qc_params$min_features_merge), "info")
    log_function(paste("  - Max features:", qc_params$max_features_merge), "info")
    log_function(paste("  - Max MT%:", qc_params$max_mt_percent_merge), "info")
  }
  log_function(paste("  - Normalization method:", normalization_method), "info")
  seurat_object <- NULL
  temp_dir <- NULL
  file_extension <- tolower(tools::file_ext(file_path))
  tryCatch({
    if (dataset_type == "seurat_object_merge") {
      # Processed object path (RDS or H5AD)
      log_function("Loading pre-processed object", "info")
      seurat_object <- loadSeuratObject(
        rds_path = file_path,
        add_dataset_column = FALSE,
        file_format = tolower(tools::file_ext(file_path)),
        log_function = log_function
      )
      if (!inherits(seurat_object, "Seurat")) {
        stop("Loaded file is not a valid Seurat object")
      }
      DefaultAssay(seurat_object) <- "RNA"
      cells_before <- ncol(seurat_object)
      genes_before <- nrow(seurat_object)
      log_function(paste("Cells before QC:", format(cells_before, big.mark = ",")), "info")
      log_function(paste("Genes:", format(genes_before, big.mark = ",")), "info")
      if ("dataset" %in% colnames(seurat_object@meta.data)) {
        original_datasets <- unique(seurat_object@meta.data$dataset)
        log_function(paste("✓ Object contains datasets:",
                           paste(original_datasets, collapse = ", ")), "info")
        log_function(paste("  Total:", length(original_datasets), "original datasets"), "info")
      } else {
        log_function("⚠ No 'dataset' column found in object", "warning")
        log_function("  Creating one based on project name", "info")
        seurat_object@meta.data$dataset <- seurat_object@project.name
      }
      seurat_object@meta.data$integration_group <- dataset_name
      log_function(paste("✓ Created 'integration_group' column with value:", dataset_name), "success")
      log_function("✓ Preserved 'dataset' column with original sample names", "success")
      if (!"integration_level" %in% colnames(seurat_object@meta.data)) {
        seurat_object@meta.data$integration_level <- 1
      }
      seurat_object@meta.data$integration_level <- seurat_object@meta.data$integration_level + 1
      log_function(paste("✓ Integration level:",
                         unique(seurat_object@meta.data$integration_level)), "info")
      seurat_object <- validateAndCompleteSeurat(seurat_object, log_function)
    } else if (file_extension == "h5ad") {
      # Raw H5AD path — load counts via schard, then run full preprocessing
      log_function("Processing raw H5AD (AnnData) data", "info")
      seurat_object <- loadFromH5AD(
        h5ad_path = file_path,
        dataset_type = gsub("_merge$", "", dataset_type),
        mt_pattern = mt_pattern,
        log_function = log_function
      )
      # Strip imported reductions — user will re-compute via integration pipeline
      if (length(seurat_object@reductions) > 0) {
        log_function(paste("Clearing imported reductions:",
                           paste(names(seurat_object@reductions), collapse = ", ")), "info")
        for (red_name in names(seurat_object@reductions)) {
          seurat_object[[red_name]] <- NULL
        }
      }
      seurat_object@project.name <- dataset_name
      log_function(paste("Cells loaded:", format(ncol(seurat_object), big.mark = ",")), "info")
      log_function(paste("Genes:", format(nrow(seurat_object), big.mark = ",")), "info")
      seurat_object@meta.data$integration_group <- dataset_name
    } else if (file_extension %in% c("zip", "h5", "hdf5")) {
      # Raw 10X data: Cell Ranger matrix folder in a ZIP, or Cell Ranger HDF5 file (filtered_feature_bc_matrix.h5)
      if (file_extension == "zip") {
        log_function("Processing raw 10X data from ZIP", "info")
        temp_dir <- createTempDirectory(paste0("dataset_", dataset_name))
        log_function("Extracting ZIP file...", "info")
        unzip(file_path, exdir = temp_dir)
        log_function("Searching for 10X files in extracted directory...", "info")
        valid_folder <- find10XFolder(temp_dir)
        if (is.null(valid_folder)) {
          stop("No complete set of 10X files found in ZIP. Please ensure the ZIP contains barcodes.tsv.gz, features.tsv.gz, and matrix.mtx.gz files.")
        }
        log_function(paste("Found 10X files in:", valid_folder), "info")
        log_function("Reading 10X data...", "info")
        data_10x <- Read10X(valid_folder)
      } else {
        log_function("Processing raw 10X data from HDF5 (.h5)", "info")
        # hdf5r errors are long API traces: the user gets the expected format instead
        data_10x <- tryCatch(Read10X_h5(file_path), error = function(e) {
          message("Read10X_h5 error: ", conditionMessage(e)[1])
          stop("Could not read the file as a 10X Cell Ranger HDF5 matrix (e.g. filtered_feature_bc_matrix.h5). An AnnData file must have the .h5ad extension.")
        })
      }
      if (dataset_type == "multiome_merge" && !(is.list(data_10x) && "Gene Expression" %in% names(data_10x))) {
        log_function("Multiome type selected but the file holds a single matrix: loaded as gene expression", "warning")
      }
      counts <- extract_gene_expression_counts(data_10x, log_function)
      rm(data_10x)
      log_function(paste("Raw matrix dimensions:", format(nrow(counts), big.mark = ","),
                         "genes x", format(ncol(counts), big.mark = ","), "barcodes"), "info")
      # An unfiltered matrix (raw_feature_bc_matrix) mostly holds empty droplets, removed here by min.features
      if (ncol(counts) > 500000) log_function("Unfiltered matrix detected (> 500,000 barcodes): the filtered_feature_bc_matrix is recommended", "warning")
      log_function("Creating Seurat object with initial filtering...", "info")
      # Cells are filtered by applyQCAndPreprocessing (qc_pass_cells), so that "before QC" counts every barcode of the file: the
      # min.features pre-filter removed the low-feature cells before the statistics (1176 instead of 1222 for the v3 demo).
      # Unfiltered matrices (> 500,000 barcodes, mostly empty droplets) keep the pre-filter to limit memory; min.cells = 3 still
      # removes genes detected in < 3 cells, as in the single-dataset module
      unfiltered <- ncol(counts) > 500000
      seurat_object <- CreateSeuratObject(counts = counts, project = dataset_name,
                                          min.cells = 3, min.features = if (unfiltered && !skip_qc) qc_params$min_features_merge else 0)
      if (unfiltered && !skip_qc) log_function("Unfiltered matrix: barcodes below the minimum number of genes removed before QC (not counted in the QC statistics)", "warning")
      rm(counts)
      log_function(paste("Cells before QC:", format(ncol(seurat_object), big.mark = ",")), "info")
      if (!is.null(temp_dir)) unlink(temp_dir, recursive = TRUE)
      seurat_object@meta.data$integration_group <- dataset_name
    } else {
      stop(paste0("Unsupported file format '.", file_extension, "' for raw data. Provide a ZIP (10X folder), H5 (Cell Ranger) or H5AD file."))
    }
    # Pre-processed objects keep their 'dataset' column (original samples); raw files get the dataset name
    run_qc <- function(obj) applyQCAndPreprocessing(seurat_object = obj, mt_pattern = mt_pattern, qc_params = qc_params, dataset_name = dataset_name,
                                                    is_preprocessed = TRUE, keep_dataset_column = (dataset_type == "seurat_object_merge"), log_function = log_function)
    if (dataset_type == "seurat_object_merge") {
      seurat_object <- run_qc(seurat_object)
    } else if (normalization_method == "SCTransform") {
      # SCTransform: QC on the raw counts first, so that the SCT model is fitted on the kept cells only
      # (QC after SCT computed percent.mt on the SCT-corrected counts and kept another set of cells)
      seurat_object <- run_qc(seurat_object)
      seurat_object <- normalizeDatasetForIntegration(seurat_object, normalization_method, log_function)
    } else {
      # Other methods: order of releases <= 2.0.5 kept (results unchanged); percent.mt is computed on the RNA assay
      seurat_object <- normalizeDatasetForIntegration(seurat_object, normalization_method, log_function)
      seurat_object <- run_qc(seurat_object)
    }
    log_function(paste("Dataset", dataset_name, "preprocessing completed successfully"), "success")
    return(seurat_object)
  }, error = function(e) {
    if (!is.null(temp_dir) && dir.exists(temp_dir)) {
      unlink(temp_dir, recursive = TRUE)
    }
    log_function(paste("Error preprocessing dataset:", conditionMessage(e)[1]), "error")
    stop(paste("Error preprocessing dataset", dataset_name, ":", conditionMessage(e)[1]))
  })
}

applyQCAndPreprocessing <- function(seurat_object, mt_pattern, qc_params,
                                    dataset_name, is_preprocessed = FALSE,
                                    keep_dataset_column = FALSE,
                                    log_function = message) {
  # Apply QC filtering and standard preprocessing steps with v5 compatibility
  # Args:
  #   seurat_object: Seurat object to process
  #   mt_pattern: Mitochondrial gene pattern
  #   qc_params: List with min_features_merge, max_features_merge, max_mt_percent_merge, skip_qc
  #   dataset_name: Dataset identifier
  #   is_preprocessed: TRUE = QC filter only (normalization done elsewhere)
  #   keep_dataset_column: keep an existing 'dataset' column (pre-processed objects with several original samples)
  #   log_function: Function for logging
  # Returns:
  #   QC-filtered (and, if requested, preprocessed) Seurat object
  log_function("Applying QC and preprocessing steps", "info")
  skip_qc <- isTRUE(qc_params$skip_qc)
  seurat_object <- prepareSeuratV5ForIntegration(seurat_object)
  n_mt <- NA_integer_
  if (!"percent.mt" %in% colnames(seurat_object@meta.data)) {
    log_function("Calculating mitochondrial percentage...", "info")
    # Always on the raw RNA counts, whatever the default assay (SCT-corrected counts gave another percentage)
    mt_assay <- if ("RNA" %in% names(seurat_object@assays)) "RNA" else DefaultAssay(seurat_object)
    n_mt <- sum(grepl(mt_pattern, rownames(seurat_object[[mt_assay]])))
    seurat_object[["percent.mt"]] <- PercentageFeatureSet(seurat_object, pattern = mt_pattern, assay = mt_assay)
    # No gene matches the pattern of the selected species: percent.mt is 0 everywhere and the MT filter does nothing
    if (n_mt == 0) log_function(sprintf("No mitochondrial gene matches '%s' in dataset %s: percent.mt is 0 for every cell and the MT filter has no effect. Check the species.", mt_pattern, dataset_name), "warning")
  }
  pre_filter_cells <- ncol(seurat_object)
  log_function(paste("Pre-QC cell count:", format(pre_filter_cells, big.mark = ",")), "info")
  md <- seurat_object@meta.data
  qc_before <- list(median_genes = round(stats::median(md$nFeature_RNA, na.rm = TRUE)), median_counts = round(stats::median(md$nCount_RNA, na.rm = TRUE)),
                    median_mt = round(stats::median(md$percent.mt, na.rm = TRUE), 2))
  if (skip_qc) {
    # Datasets already filtered upstream: every cell is kept
    log_function("QC filtering skipped (option checked): all cells kept", "info")
  } else {
    # QC filters from the UI parameters (same rule as the single-dataset module: qc_pass_cells)
    log_function("Applying QC filters...", "info")
    keep <- qc_pass_cells(md, qc_params$min_features_merge, qc_params$max_features_merge, qc_params$max_mt_percent_merge)
    if (!any(keep)) stop(paste("No cells remain after QC filtering for dataset", dataset_name, "- consider relaxing QC parameters"))
    seurat_object <- subset(seurat_object, cells = colnames(seurat_object)[keep])
  }
  post_filter_cells <- ncol(seurat_object)
  log_function(paste("Post-QC cell count:", format(post_filter_cells, big.mark = ",")), "success")
  log_function(paste("Retained:", round(post_filter_cells / pre_filter_cells * 100, 2), "% of cells"), "success")
  log_function(paste("Removed:", format(pre_filter_cells - post_filter_cells, big.mark = ","), "cells"), "info")
  if (!is_preprocessed) {
    log_function("Applying normalization, scaling, and PCA", "info")
    log_function("  - Normalizing data...", "info")
    seurat_object <- NormalizeData(seurat_object, verbose = FALSE)
    log_function("  - Finding variable features...", "info")
    seurat_object <- FindVariableFeatures(seurat_object, selection.method = "vst", nfeatures = 4000, verbose = FALSE)
    log_function("  - Scaling data...", "info")
    seurat_object <- ScaleData(seurat_object, features = VariableFeatures(seurat_object), verbose = FALSE)
    log_function("  - Running PCA...", "info")
    seurat_object <- runPCA_reproducible(seurat_object, npcs = 50, seed = 42, features = VariableFeatures(seurat_object), verbose = FALSE)
    log_function("Preprocessing completed", "success")
  } else {
    log_function("Object already preprocessed, skipping normalization steps", "info")
  }
  # Dataset metadata: pre-processed objects keep their 'dataset' and 'orig.ident' columns (one value per original sample)
  if (keep_dataset_column && "dataset" %in% colnames(seurat_object@meta.data)) {
    samples <- unique(as.character(seurat_object$dataset))
    log_function(paste("Original samples kept in 'dataset':", paste(utils::head(samples, 10), collapse = ", "), if (length(samples) > 10) "..." else ""), "info")
  } else {
    seurat_object$dataset <- dataset_name
    seurat_object$orig.ident <- dataset_name
  }
  # Thresholds and statistics of this QC run, read by build_merge_qc_stats() before the datasets are merged (merge() drops @misc);
  # thresholds are NA when QC was skipped (none applied)
  seurat_object@misc$qc_params <- list(min_features = if (skip_qc) NA else qc_params$min_features_merge,
                                       max_features = if (skip_qc) NA else qc_params$max_features_merge,
                                       max_mt_percent = if (skip_qc) NA else qc_params$max_mt_percent_merge,
                                       qc_skipped = skip_qc, n_before = pre_filter_cells, n_after = post_filter_cells,
                                       median_genes_before = qc_before$median_genes, median_counts_before = qc_before$median_counts,
                                       median_mt_before = qc_before$median_mt, n_mt_genes = n_mt)
  if ("nFeature_RNA" %in% colnames(seurat_object@meta.data)) log_function(paste("Median features/cell:", round(median(seurat_object$nFeature_RNA))), "info")
  if ("nCount_RNA" %in% colnames(seurat_object@meta.data)) log_function(paste("Median UMI/cell:", round(median(seurat_object$nCount_RNA))), "info")
  if ("percent.mt" %in% colnames(seurat_object@meta.data)) log_function(paste("Median MT%:", round(median(seurat_object$percent.mt), 2), "%"), "info")
  return(seurat_object)
}

############################## Batch Processing Function ##############################

processDatasetsForIntegration <- function(file_inputs, dataset_types, dataset_names, 
                                          species, qc_params) {
  # Process multiple datasets for integration
  # Args:
  #   file_inputs: List of file paths
  #   dataset_types: Vector of dataset types
  #   dataset_names: Vector of dataset names
  #   species: Species identifier
  #   qc_params: QC parameters from UI
  # Returns:
  #   List of processed Seurat objects
  
  if (length(file_inputs) != length(dataset_types) || 
      length(file_inputs) != length(dataset_names)) {
    stop("Mismatch in number of files, types, and names")
  }
  
  message(paste("Processing", length(file_inputs), "datasets for integration"))
  
  seurat_list <- list()
  
  for (i in 1:length(file_inputs)) {
    message(paste("Processing dataset", i, "of", length(file_inputs)))
    
    processed_object <- preprocessRawDataset(
      file_path = file_inputs[[i]],
      dataset_type = dataset_types[i],
      species = species,
      dataset_name = dataset_names[i],
      qc_params = qc_params
    )
    
    seurat_list[[i]] <- processed_object
  }
  
  # Validate all objects
  validateSeuratList(seurat_list)
  
  message("All datasets processed successfully")
  return(seurat_list)
}

############################## Integration Functions ##############################

performDataIntegration <- function(seurat_list, integration_method = "standard", 
                                   harmony_vars = NULL, harmony_dims = NULL,
                                   mnn_dims = NULL, mnn_k = NULL,
                                   rpca_dims = NULL, rpca_k_anchor = NULL) {
  # Perform data integration using specified method
  # Args:
  #   seurat_list: List of preprocessed Seurat objects
  #   integration_method: "standard", "harmony", "fastmnn", "rpca", or "simple"
  #   harmony_vars: Variables to correct for with Harmony (optional)
  #   harmony_dims: Number of dimensions for Harmony (optional)
  #   mnn_dims: Number of corrected dimensions for fastMNN (optional, default 50)
  #   mnn_k: Number of MNN neighbors for fastMNN (optional, default 20)
  #   rpca_dims: Number of PCs used by RPCA (optional, default 30)
  #   rpca_k_anchor: Number of neighbors used to pick RPCA anchors (optional, default 5)
  # Returns:
  #   Integrated Seurat object
  
  if (length(seurat_list) < 2) {
    stop("At least two datasets are required for integration")
  }
  
  message(paste("Starting", integration_method, "integration with", 
                length(seurat_list), "datasets"))
  
  validateSeuratList(seurat_list)
  
  if (integration_method == "simple") {
    return(performSimpleMerge(seurat_list))
    
  } else if (integration_method == "harmony") {
    if (is.null(harmony_vars)) harmony_vars <- "dataset"
    if (is.null(harmony_dims)) harmony_dims <- 30
    return(performHarmonyIntegration(seurat_list, 
                                     harmony_vars = harmony_vars,
                                     harmony_dims = harmony_dims))
    
  } else if (integration_method == "fastmnn") {
    if (is.null(mnn_dims)) mnn_dims <- 50
    if (is.null(mnn_k)) mnn_k <- 20
    return(performFastMNNIntegration(seurat_list,
                                     mnn_dims = mnn_dims,
                                     mnn_k = mnn_k))
    
  } else if (integration_method == "rpca") {
    if (is.null(rpca_dims)) rpca_dims <- 30
    if (is.null(rpca_k_anchor)) rpca_k_anchor <- 5
    return(performRPCAIntegration(seurat_list, rpca_dims = rpca_dims, k_anchor = rpca_k_anchor))
    
  } else if (integration_method == "standard") {
    return(performStandardIntegration(seurat_list))
    
  } else {
    stop(paste("Unknown integration method:", integration_method))
  }
}

performStandardIntegration <- function(seurat_list) {
  # Perform standard Seurat integration workflow with v5 compatibility
  # Args:
  #   seurat_list: List of preprocessed Seurat objects
  # Returns:
  #   Integrated Seurat object with "integrated" assay
  
  message("Starting standard Seurat integration")
  
  # Prepare objects for Seurat v5 integration
  seurat_list <- lapply(seurat_list, prepareSeuratV5ForIntegration)
  
  # Calculate dataset statistics for parameter adjustment
  dataset_sizes <- sapply(seurat_list, function(obj) ncol(obj))
  min_cells <- min(dataset_sizes)
  total_cells <- sum(dataset_sizes)
  
  message(paste("Dataset sizes:", paste(dataset_sizes, collapse = ", ")))
  message(paste("Minimum cells:", min_cells, "Total cells:", total_cells))
  
  # Adjust integration parameters based on dataset sizes
  integration_params <- calculateIntegrationParameters(min_cells)
  
  message(paste("Using integration parameters:",
                "k.filter =", integration_params$k_filter,
                "k.score =", integration_params$k_score,
                "k.anchor =", integration_params$k_anchor,
                "k.weight =", integration_params$k_weight))
  
  # Select integration features
  message("Selecting integration features")
  features <- SelectIntegrationFeatures(
    object.list = seurat_list,
    nfeatures = 2000
  )
  
  # Find integration anchors
  message("Finding integration anchors")
  anchors <- FindIntegrationAnchors(
    object.list = seurat_list,
    dims = 1:30,
    k.filter = integration_params$k_filter,
    k.score = integration_params$k_score,
    k.anchor = integration_params$k_anchor,
    anchor.features = features
  )
  
  # IntegrateData requires k.weight below the number of anchor cells of each dataset
  anchor_table <- anchors@anchors
  n_anchor_cells <- min(vapply(seq_along(seurat_list), function(i) length(unique(anchor_table$cell1[anchor_table$dataset1 == i])), numeric(1)))
  if (integration_params$k_weight >= n_anchor_cells) {
    integration_params$k_weight <- max(5, n_anchor_cells - 1)
    message(paste("k.weight lowered to", integration_params$k_weight, "(", n_anchor_cells, "anchor cells in the smallest dataset )"))
  }
  
  # Integrate data
  message("Integrating datasets")
  integrated_object <- IntegrateData(
    anchorset = anchors,
    dims = 1:30,
    features.to.integrate = features,
    k.weight = integration_params$k_weight
  )
  
  # Clean integrated object for v5 compatibility
  integrated_object <- cleanIntegratedSeuratV5(integrated_object)
  # Parameters actually applied, kept with the object for the parameter export
  integrated_object@misc$integration_params <- list(method = "Seurat CCA anchors (FindIntegrationAnchors + IntegrateData)", dims = 30,
                                                    n_features = length(features), k_filter = integration_params$k_filter,
                                                    k_score = integration_params$k_score, k_anchor = integration_params$k_anchor,
                                                    k_weight = integration_params$k_weight, n_anchors = nrow(anchor_table))
  
  # Set default assay and clean up metadata
  DefaultAssay(integrated_object) <- "integrated"
  integrated_object <- cleanIntegratedMetadata(integrated_object)
  
  message("Standard integration completed successfully")
  return(integrated_object)
}


performSimpleMerge <- function(seurat_list, dataset_names = NULL, compute_reductions = TRUE) {
  # Perform simple merge without integration, preserving original clusters
  # Args:
  #   seurat_list: List of preprocessed Seurat objects (can be named list)
  #   dataset_names: Optional. If NULL, will auto-detect from objects or list names
  #   compute_reductions: TRUE for the Simple merge button (normalization, PCA and UMAP of the merged object, shown directly);
  #     FALSE when called by an integration method, which normalizes and reduces the merged object itself (avoids doing it twice)
  # Returns:
  #   Merged Seurat object with preserved cluster and dataset information (+ reductions when compute_reductions = TRUE)
  
  message("Starting simple merge without integration")
  # Method chosen at loading, applied again to the merged object (it was always LogNormalized)
  norm_method <- mergedNormalizationMethod(seurat_list)
  
  if (is.null(dataset_names)) {
    message("Auto-detecting dataset names...")
    
    if (!is.null(names(seurat_list)) && all(names(seurat_list) != "")) {
      dataset_names <- names(seurat_list)
      message(paste("✓ Using list names:", paste(dataset_names, collapse = ", ")))
    } 
    else {
      dataset_names <- sapply(seurat_list, function(obj) {
        if (!is.null(obj@project.name) && obj@project.name != "") {
          return(obj@project.name)
        } else {
          return(NULL)
        }
      })
      
      if (!any(is.null(dataset_names))) {
        message(paste("✓ Using project names:", paste(dataset_names, collapse = ", ")))
      } else {
        dataset_names <- paste0("Dataset_", 1:length(seurat_list))
        message(paste("⚠ No names found, using default:", paste(dataset_names, collapse = ", ")))
      }
    }
  } else {
    message(paste("✓ Using provided names:", paste(dataset_names, collapse = ", ")))
  }
  
  if (length(dataset_names) != length(seurat_list)) {
    stop(paste("Number of dataset names (", length(dataset_names), 
               ") must match number of Seurat objects (", length(seurat_list), ")"))
  }
  
  for (i in 1:length(seurat_list)) {
    dataset_name <- dataset_names[i]
    
    message(paste("\nProcessing", dataset_name, "..."))
    
    if ("integration_group" %in% colnames(seurat_list[[i]]@meta.data)) {
      message("  ✓ Pre-integrated object detected (has integration_group column)")
      
      if ("dataset" %in% colnames(seurat_list[[i]]@meta.data)) {
        original_samples <- unique(seurat_list[[i]]@meta.data$dataset)
        message(paste("  ✓ Preserving original samples:", 
                      paste(head(original_samples, 5), collapse = ", "),
                      if(length(original_samples) > 5) "..." else ""))
      }
      
    } else {
      message("  ✓ First-time integration (raw data)")
      seurat_list[[i]]$dataset <- dataset_name
      seurat_list[[i]]$integration_group <- dataset_name
    }
    
    if (!"dataset_origin" %in% colnames(seurat_list[[i]]@meta.data)) {
      seurat_list[[i]]$dataset_origin <- dataset_name
    }
    
    existing_meta <- colnames(seurat_list[[i]]@meta.data)
    message(paste("  Metadata columns:", length(existing_meta)))
    
    cluster_names <- NULL
    
    if ("ClusterIdents" %in% existing_meta) {
      cluster_names <- as.character(seurat_list[[i]]$ClusterIdents)
      message("  ✓ Using ClusterIdents column for cluster names")
    }
    else if ("annotated_clusters" %in% existing_meta) {
      cluster_names <- as.character(seurat_list[[i]]$annotated_clusters)
      message("  ✓ Using annotated_clusters column for cluster names")
    }
    else if (!all(grepl("^[0-9]+$", as.character(Idents(seurat_list[[i]]))))) {
      cluster_names <- as.character(Idents(seurat_list[[i]]))
      message("  ✓ Using Idents for cluster names")
    }
    else if ("seurat_clusters" %in% existing_meta) {
      cluster_names <- paste0("C", seurat_list[[i]]$seurat_clusters)
      message("  ⚠ Using numbered clusters (no annotation found)")
    }
    else {
      cluster_names <- as.character(Idents(seurat_list[[i]]))
      message("  ⚠ Using default identities")
    }
    
    seurat_list[[i]]$original_clusters <- paste0(dataset_name, "_", cluster_names)
    seurat_list[[i]]$cluster_name_only <- cluster_names
    
    n_unique_clusters <- length(unique(cluster_names))
    message(paste("  ✓ Preserved", n_unique_clusters, "unique cluster names"))
    message(paste("    Example clusters:", paste(head(unique(cluster_names), 3), collapse = ", ")))
    
    if ("seurat_clusters" %in% existing_meta) {
      seurat_list[[i]]$original_seurat_clusters <- as.character(seurat_list[[i]]$seurat_clusters)
    }
    
    if ("cell_type" %in% existing_meta) {
      seurat_list[[i]]$original_cell_type <- as.character(seurat_list[[i]]$cell_type)
      message("  ✓ Preserved cell_type column")
    }
    
    if ("ClusterIdents" %in% existing_meta) {
      seurat_list[[i]]$original_ClusterIdents <- as.character(seurat_list[[i]]$ClusterIdents)
      message("  ✓ Preserved ClusterIdents column")
    }
    
    custom_cols <- setdiff(existing_meta, c("nCount_RNA", "nFeature_RNA", "orig.ident"))
    if (length(custom_cols) > 0) {
      message(paste("  ✓ Preserving", length(custom_cols), "additional metadata columns"))
    }
  }
  
  message("\nMerging objects...")
  merged_object <- merge(
    seurat_list[[1]], 
    y = seurat_list[-1],
    add.cell.ids = dataset_names,
    project = "Merged_Datasets",
    merge.data = TRUE
  )
  
  message("\n========== CHECKING SEURAT VERSION ==========")
  seurat_version <- packageVersion("Seurat")
  message(paste("Seurat version:", seurat_version))
  
  if (seurat_version >= "5.0.0") {
    message("Seurat v5 detected, checking for layers...")
    
    has_layers <- tryCatch({
      test_assay <- merged_object[["RNA"]]
      "layers" %in% slotNames(test_assay)
    }, error = function(e) {
      FALSE
    })
    
    if (has_layers) {
      message("✓ Layers slot found, joining layers...")
      tryCatch({
        for (assay_name in names(merged_object@assays)) {
          # Only Seurat v5 assays have layers: the SCT assay (SCTAssay) stopped the loop with a console warning
          if (!inherits(merged_object[[assay_name]], "Assay5")) next
          assay_layers <- names(merged_object[[assay_name]]@layers)
          if (length(assay_layers) > 1) {
            message(paste("  Joining", length(assay_layers), "layers in", assay_name, "assay"))
            merged_object[[assay_name]] <- JoinLayers(merged_object[[assay_name]])
            message(paste("  ✓", assay_name, "layers joined"))
          } else {
            message(paste("  ✓", assay_name, "has single layer, no joining needed"))
          }
        }
        message("✓ All layers joined successfully")
      }, error = function(e) {
        warning(paste("Could not join layers:", e$message, 
                      "\nContinuing without joining - may cause issues with some functions"))
      })
    } else {
      message("✓ No layers slot found (object created with older Seurat version)")
      message("  This is normal - continuing without layer joining")
    }
  } else {
    message("✓ Seurat v4 or earlier detected - no layer joining needed")
  }
  message("=============================================\n")
  
  if ("cluster_name_only" %in% colnames(merged_object@meta.data)) {
    Idents(merged_object) <- "cluster_name_only"
    message("✓ Set identities to cluster names")
  } else if ("original_clusters" %in% colnames(merged_object@meta.data)) {
    Idents(merged_object) <- "original_clusters"
    message("✓ Set identities to original clusters")
  } else {
    Idents(merged_object) <- "dataset"
    message("✓ Set identities to dataset")
  }
  
  merged_object$merge_method <- "simple_merge"
  
  message("\n========== MERGE SUMMARY ==========")
  message(paste("Total cells:", ncol(merged_object)))
  message(paste("Total features:", nrow(merged_object)))
  message(paste("\nDatasets merged:", length(unique(merged_object$dataset))))
  
  dataset_counts <- table(merged_object$dataset)
  for (ds in names(dataset_counts)) {
    message(paste("  -", ds, ":", dataset_counts[ds], "cells"))
  }
  
  if ("cluster_name_only" %in% colnames(merged_object@meta.data)) {
    unique_clusters <- unique(merged_object$cluster_name_only)
    message(paste("\nUnique cluster names:", length(unique_clusters)))
    message(paste("Clusters:", paste(head(unique_clusters, 10), collapse = ", "), 
                  if(length(unique_clusters) > 10) "..." else ""))
  }
  
  message("===================================\n")
  
  # Integration methods normalize, scale and reduce the merged object themselves: stop here for them
  if (!isTRUE(compute_reductions)) {
    DefaultAssay(merged_object) <- "RNA"
    message("✓ Merged object returned without reductions (computed by the integration method)")
    return(merged_object)
  }
  
  message("\n========== COMPUTING REDUCTIONS ==========")
  message("Running normalization pipeline...")
  
  DefaultAssay(merged_object) <- "RNA"
  
  message("  [1/5] Normalizing (", norm_method, ")...")
  merged_object <- NormalizeData(merged_object, normalization.method = norm_method, verbose = FALSE)
  
  message("  [2/5] Finding variable features...")
  merged_object <- FindVariableFeatures(merged_object, 
                                        selection.method = "vst",
                                        nfeatures = 2000,
                                        verbose = FALSE)
  
  message("  [3/5] Scaling data...")
  merged_object <- ScaleData(merged_object, verbose = FALSE)
  
  message("  [4/5] Computing PCA...")
  merged_object <- runPCA_reproducible(
    object = merged_object,
    npcs = 30,
    seed = 42,
    verbose = FALSE
  )
  
  message("  [5/5] Computing UMAP...")
  merged_object <- runUMAP_reproducible(
    object = merged_object,
    dims = 1:20,
    seed = 42,
    verbose = FALSE
  )
  
  message("✓ Reductions computed successfully")
  message("==========================================\n")
  
  if (!("umap" %in% names(merged_object@reductions))) {
    stop("ERROR: UMAP was not created. Object cannot be plotted.")
  }
  
  message("✓ Merged object ready for visualization!")
  message("\nPlotting options:")
  message("  DimPlot(merged, reduction = 'umap', group.by = 'dataset')")
  message("  DimPlot(merged, reduction = 'umap', group.by = 'cluster_name_only')")
  message("  DotPlot(merged, features = c('gene1', 'gene2'))")
  
  return(merged_object)
}

sctMergedVariableFeatures <- function(seurat_object, nfeatures = 3000) {
  # Variable features of a merged SCT assay (one SCT model per dataset): merge() leaves the assay without variable features, so
  # the PCA on SCT had no feature. Each model ranks its genes by residual variance; genes selected by more models come first,
  # then by median rank (same rule as SelectIntegrationFeatures). Returns character(0) when the assay has no SCT model
  if (!"SCT" %in% names(seurat_object@assays)) return(character(0))
  models <- tryCatch(slot(seurat_object[["SCT"]], "SCTModel.list"), error = function(e) list())
  if (length(models) == 0) return(character(0))
  genes <- rownames(seurat_object[["SCT"]])
  ranked <- lapply(models, function(m) {
    fa <- tryCatch(m@feature.attributes, error = function(e) NULL)
    if (is.null(fa) || !"residual_variance" %in% colnames(fa)) return(character(0))
    fa <- fa[rownames(fa) %in% genes & !is.na(fa$residual_variance), , drop = FALSE]
    head(rownames(fa)[order(fa$residual_variance, decreasing = TRUE)], nfeatures)
  })
  candidates <- unique(unlist(ranked))
  if (length(candidates) == 0) return(character(0))
  n_models <- vapply(candidates, function(g) sum(vapply(ranked, function(r) g %in% r, logical(1))), numeric(1))
  median_rank <- vapply(candidates, function(g) stats::median(unlist(lapply(ranked, function(r) match(g, r))), na.rm = TRUE), numeric(1))
  head(candidates[order(-n_models, median_rank)], nfeatures)
}

mergedNormalizationMethod <- function(seurat_list) {
  # Normalization method chosen at loading (LogNormalize, CLR or RC), read from the NormalizeData command of each dataset, so that
  # the merged object is normalized again with the same method (it was always LogNormalized). SCTransform datasets keep
  # LogNormalize on their RNA assay; datasets normalized with different methods fall back to LogNormalize
  methods <- unique(vapply(seurat_list, function(o) {
    m <- tryCatch(extract_applied_params(o)$normalization_method, error = function(e) "N/A")
    if (is.null(m) || length(m) == 0 || !m[1] %in% c("LogNormalize", "CLR", "RC")) "LogNormalize" else m[1]
  }, character(1)))
  if (length(methods) == 1) methods else "LogNormalize"
}

performHarmonyIntegration <- function(seurat_list, harmony_vars = "dataset", 
                                      harmony_dims = 30) {
  # Harmony integration: merge, log-normalize, scale variable features, PCA, then Harmony on the batch variable(s)
  # Args:
  #   seurat_list: List of preprocessed Seurat objects
  #   harmony_vars: Metadata column(s) to correct for (default "dataset")
  #   harmony_dims: Number of PCs given to Harmony (capped at 30)
  # Returns:
  #   Merged Seurat object with a "harmony" reduction; parameters stored in @misc$integration_params
  n_datasets <- length(seurat_list)
  message(paste("Starting Harmony with", n_datasets, "datasets"))
  gc()
  message("Step 1/3: Merging datasets")
  # Method chosen at loading, applied again to the merged object (it was always LogNormalized)
  norm_method <- mergedNormalizationMethod(seurat_list)
  merged_object <- performSimpleMerge(seurat_list, compute_reductions = FALSE)
  rm(seurat_list)
  gc()
  message("Step 2/3: Normalizing and preprocessing")
  merged_object <- NormalizeData(merged_object, normalization.method = norm_method, verbose = FALSE)
  n_cells <- ncol(merged_object)
  # Fewer variable features on very large datasets to limit the memory used by ScaleData
  n_features <- if (n_cells > 150000) 2000 else if (n_cells > 100000) 2500 else 3000
  message(paste("Using", n_features, "variable features"))
  merged_object <- FindVariableFeatures(merged_object, selection.method = "vst", nfeatures = n_features, verbose = FALSE)
  message("Scaling ONLY variable features (memory optimization)")
  merged_object <- ScaleData(merged_object, features = VariableFeatures(merged_object), verbose = FALSE)
  gc()
  message("Running PCA")
  merged_object <- runPCA_reproducible(merged_object, npcs = 50, seed = 42, features = VariableFeatures(merged_object), verbose = FALSE)
  gc()
  message("Step 3/3: Running Harmony batch correction")
  available_vars <- colnames(merged_object@meta.data)
  valid_vars <- harmony_vars[harmony_vars %in% available_vars]
  if (length(valid_vars) == 0) {
    warning("Harmony variables not found, using 'dataset'")
    valid_vars <- "dataset"
  }
  # Harmony needs at least 2 levels per correction variable
  vars_to_remove <- c()
  for (var in valid_vars) {
    unique_levels <- unique(merged_object@meta.data[[var]])
    unique_levels <- unique_levels[!is.na(unique_levels)]
    n_levels <- length(unique_levels)
    if (n_levels < 2) {
      message(paste("⚠ WARNING: Variable", var, "has only", n_levels, "level(s)"))
      message(paste("    Values:", paste(unique_levels, collapse = ", ")))
      vars_to_remove <- c(vars_to_remove, var)
    } else {
      message(paste("✓ Variable", var, "has", n_levels, "levels:", paste(head(unique_levels, 5), collapse = ", "), if (n_levels > 5) "..." else ""))
    }
  }
  if (length(vars_to_remove) > 0) {
    valid_vars <- setdiff(valid_vars, vars_to_remove)
    message(paste("Removed", length(vars_to_remove), "variable(s) with insufficient levels"))
  }
  if (length(valid_vars) == 0) {
    stop(paste(
      "ERROR: No valid batch correction variables found.",
      "\nAll specified variables have less than 2 levels.",
      "\nHarmony requires at least one variable with 2+ levels to correct batch effects.",
      "\n\nSuggestions:",
      "\n  1. Check that your datasets are actually different (not the same dataset loaded 4 times)",
      "\n  2. Verify metadata columns have multiple values across datasets",
      "\n  3. Try 'Simple Merge' if no batch correction is needed",
      "\n\nAvailable metadata columns:", paste(available_vars, collapse = ", ")
    ))
  }
  dims_use <- min(harmony_dims, 30)
  max_iter <- 20
  harmony_version <- utils::packageVersion("harmony")
  message(paste("Harmony", harmony_version, "parameters: dims =", dims_use, ", max_iter =", max_iter, ", group.by.vars =", paste(valid_vars, collapse = ", "), ", seed = 42"))
  # Harmony initializes its clusters with k-means (random starts): fixed seed for reproducibility
  set.seed(42)
  # harmony >= 1.0 renamed max.iter.harmony to max_iter and stops when the old name is given
  if (harmony_version >= "1.0.0") {
    merged_object <- RunHarmony(merged_object, group.by.vars = valid_vars, dims.use = 1:dims_use, max_iter = max_iter, verbose = TRUE, plot_convergence = FALSE)
  } else {
    merged_object <- RunHarmony(merged_object, group.by.vars = valid_vars, dims.use = 1:dims_use, max.iter.harmony = max_iter, verbose = TRUE, plot_convergence = FALSE)
  }
  gc()
  merged_object$integration_method <- "harmony"
  # Parameters actually applied, kept with the object for the report and reproducibility
  merged_object@misc$integration_params <- list(method = "harmony", harmony_version = as.character(harmony_version), group_by_vars = valid_vars, dims = dims_use,
                                                max_iter = max_iter, n_variable_features = n_features, npcs = 50, seed = 42)
  DefaultAssay(merged_object) <- "RNA"
  message(paste("✓ Harmony completed successfully:", ncol(merged_object), "cells integrated"))
  return(merged_object)
}

############################## Helper Functions ##############################

calculateIntegrationParameters <- function(min_cells) {
  # Seurat CCA anchor parameters: Seurat defaults (k.filter 200, k.score 30, k.anchor 5, k.weight 100), lowered only when
  # the smallest dataset is too small for them. k.weight is checked again against the anchors found (performStandardIntegration).
  # Args:
  #   min_cells: Minimum number of cells across datasets
  # Returns:
  #   List of integration parameters
  return(list(
    k_filter = min(200, max(5, floor(min_cells / 15))),
    k_score = min(30, max(5, floor(min_cells / 20))),
    k_anchor = min(5, max(2, floor(min_cells / 50))),
    k_weight = min(100, max(5, floor(min_cells / 15)))
  ))
}

cleanIntegratedMetadata <- function(seurat_object) {
  # Clean and standardize metadata for integrated object
  # Args:
  #   seurat_object: Integrated Seurat object
  # Returns:
  #   Seurat object with cleaned metadata
  
  # Standardize dataset column name
  metadata <- seurat_object@meta.data
  if ("orig.ident" %in% colnames(metadata) && !"dataset" %in% colnames(metadata)) {
    colnames(metadata)[colnames(metadata) == "orig.ident"] <- "dataset"
    seurat_object <- AddMetaData(seurat_object, metadata = metadata)
  }
  
  return(seurat_object)
}

validateSeuratList <- function(seurat_list) {
  # Validate that all objects in list are proper Seurat objects
  # Args:
  #   seurat_list: List of objects to validate
  # Returns:
  #   TRUE if all valid, throws error otherwise
  
  if (length(seurat_list) == 0) {
    stop("Empty Seurat object list provided")
  }
  
  for (i in 1:length(seurat_list)) {
    if (is.null(seurat_list[[i]])) {
      stop(paste("Seurat object", i, "is NULL"))
    }
    
    if (!inherits(seurat_list[[i]], "Seurat")) {
      stop(paste("Object", i, "is not a valid Seurat object"))
    }
    
    if (ncol(seurat_list[[i]]) == 0) {
      stop(paste("Seurat object", i, "has no cells"))
    }
  }
  
  message("All Seurat objects validated successfully")
  return(TRUE)
}

extractQCParams <- function(input) {
  # Extract QC parameters from Shiny input
  # Args:
  #   input: Shiny input object
  # Returns:
  #   List of QC parameters (skip_qc = TRUE keeps every cell)
  skip_qc <- isTRUE(input$skip_qc_merge)
  if (skip_qc) return(list(min_features_merge = input$min_features_merge, max_features_merge = input$max_features_merge,
                           max_mt_percent_merge = input$max_mt_percent_merge, skip_qc = TRUE))
  # Thresholds checked before any processing: letters or an empty field gave "missing value where TRUE/FALSE needed"
  min_f <- check_number(input$min_features_merge, "Min features/cell", 0, 1e6, integer = TRUE)
  max_f <- check_number(input$max_features_merge, "Max features/cell", 0, 1e6, integer = TRUE)
  if (max_f <= min_f) stop("Max features/cell must be above Min features/cell", call. = FALSE)
  return(list(
    min_features_merge = min_f,
    max_features_merge = max_f,
    max_mt_percent_merge = check_number(input$max_mt_percent_merge, "Max MT %", 0, 100),
    skip_qc = FALSE
  ))
}

############################## Metadata Management Functions ##############################

addDatasetMetadata <- function(seurat_object, metadata_fields, metadata_values, dataset_name) {
  # Add custom metadata to a specific dataset
  # Args:
  #   seurat_object: Integrated Seurat object
  #   metadata_fields: Vector of metadata field names
  #   metadata_values: Vector of metadata values for this dataset
  #   dataset_name: Name of the dataset to update
  # Returns:
  #   Seurat object with updated metadata
  
  if (length(metadata_fields) != length(metadata_values)) {
    stop("Metadata fields and values must have the same length")
  }
  
  # Find cells belonging to this dataset
  dataset_cells <- which(seurat_object@meta.data$dataset == dataset_name)
  
  if (length(dataset_cells) == 0) {
    warning(paste("No cells found for dataset:", dataset_name))
    return(seurat_object)
  }
  
  # Add metadata for each field
  for (i in 1:length(metadata_fields)) {
    field_name <- metadata_fields[i]
    field_value <- metadata_values[i]
    
    # Initialize field if it doesn't exist
    if (!field_name %in% colnames(seurat_object@meta.data)) {
      seurat_object@meta.data[[field_name]] <- NA
    }
    
    # Set values for this dataset
    seurat_object@meta.data[dataset_cells, field_name] <- field_value
  }
  
  message(paste("Added metadata for dataset:", dataset_name))
  return(seurat_object)
}

processMetadataFromUI <- function(seurat_object, input, num_fields, split_column = "dataset") {
  # Process metadata inputs from UI and add to Seurat object
  # Args:
  #   seurat_object: Integrated Seurat object
  #   input: Shiny input object
  #   num_fields: Number of metadata fields to process
  #   split_column: Column to use for splitting metadata values
  # Returns:
  #   Seurat object with updated metadata
  
  message("=== processMetadataFromUI DEBUG ===")
  message(paste("Split column requested:", split_column))
  message(paste("Available columns:", paste(head(colnames(seurat_object@meta.data), 20), collapse = ", ")))
  
  # CRITICAL FIX: Verify split_column exists
  if (!split_column %in% colnames(seurat_object@meta.data)) {
    warning(paste("Split column", split_column, "not found in metadata"))
    
    # Try to find alternative columns
    possible_cols <- c("dataset", "orig.ident", "dataset_origin", "integration_group")
    found_col <- NULL
    for (col in possible_cols) {
      if (col %in% colnames(seurat_object@meta.data)) {
        found_col <- col
        break
      }
    }
    
    if (!is.null(found_col)) {
      message(paste("Using alternative column:", found_col))
      split_column <- found_col
    } else {
      # No split column found - apply metadata globally
      message("No split column found - applying metadata globally to all cells")
      split_values <- "all_cells"
      
      for (j in 1:num_fields) {
        metadata_field_name <- input[[paste0("metadata_name_", j)]]
        
        if (is.null(metadata_field_name) || metadata_field_name == "") {
          next
        }
        
        # Get value from first available input
        metadata_field_value <- input[[paste0("metadata_value_all_cells_", j)]]
        if (is.null(metadata_field_value)) {
          metadata_field_value <- input[[paste0("metadata_value_1_", j)]]
        }
        
        if (!is.null(metadata_field_value) && metadata_field_value != "") {
          seurat_object@meta.data[[metadata_field_name]] <- metadata_field_value
          message(paste("  Applied", metadata_field_name, "=", metadata_field_value, 
                        "to all", ncol(seurat_object), "cells"))
        }
      }
      
      message("==================================")
      return(seurat_object)
    }
  }
  
  # Get unique values from the split column
  split_values <- unique(seurat_object@meta.data[[split_column]])
  split_values <- split_values[!is.na(split_values)]
  
  if (length(split_values) == 0) {
    stop(paste("No valid values found in split column:", split_column))
  }
  
  message(paste("Processing metadata split by column:", split_column))
  message(paste("Split values:", paste(split_values, collapse = ", ")))
  
  for (j in 1:num_fields) {
    metadata_field_name <- input[[paste0("metadata_name_", j)]]
    
    if (is.null(metadata_field_name) || metadata_field_name == "") {
      next  # Skip empty fields
    }
    
    message(paste("Processing field:", metadata_field_name))
    
    # Initialize field in metadata
    if (!metadata_field_name %in% colnames(seurat_object@meta.data)) {
      seurat_object@meta.data[[metadata_field_name]] <- NA
    }
    
    # Process each split value
    for (split_value in split_values) {
      # Try different input name formats
      metadata_field_value <- input[[paste0("metadata_value_", split_value, "_", j)]]
      if (is.null(metadata_field_value)) {
        metadata_field_value <- input[[paste0("metadata_value_", j, "_", split_value)]]
      }
      
      message(paste("  Looking for input:", paste0("metadata_value_", split_value, "_", j)))
      message(paste("  Value found:", ifelse(is.null(metadata_field_value), "NULL", metadata_field_value)))
      
      if (!is.null(metadata_field_value) && metadata_field_value != "") {
        # Find cells with this split value
        split_cells <- which(seurat_object@meta.data[[split_column]] == split_value)
        
        if (length(split_cells) > 0) {
          seurat_object@meta.data[split_cells, metadata_field_name] <- metadata_field_value
          
          message(paste("  ✓ Assigned", metadata_field_value, "to", length(split_cells), 
                        "cells where", split_column, "=", split_value))
        } else {
          warning(paste("  ⚠ No cells found where", split_column, "=", split_value))
        }
      } else {
        message(paste("  ⚠ No value provided for", split_column, "=", split_value))
      }
    }
  }
  
  message("Processed metadata from UI successfully")
  message("==================================")
  return(seurat_object)
}
############################## Memory Management Functions ##############################

cleanupIntegrationMemory <- function() {
  # Clean up memory after integration process
  # Returns:
  #   Nothing (performs garbage collection)
  
  # Force garbage collection
  gc()
  
  # Clean temporary directories related to integration
  temp_dirs <- list.dirs(tempdir(), full.names = TRUE, recursive = FALSE)
  integration_dirs <- temp_dirs[grepl("dataset_|integration_", basename(temp_dirs))]
  
  for (dir in integration_dirs) {
    if (dir.exists(dir)) {
      unlink(dir, recursive = TRUE)
      message(paste("Cleaned temporary directory:", basename(dir)))
    }
  }
  
  message("Memory cleanup completed")
}

monitorIntegrationProgress <- function(current_step, total_steps, step_name) {
  # Monitor and log integration progress
  # Args:
  #   current_step: Current step number
  #   total_steps: Total number of steps
  #   step_name: Name of current step
  # Returns:
  #   Progress percentage
  
  progress_pct <- round((current_step / total_steps) * 100, 1)
  message(paste("Integration Progress:", progress_pct, "% -", step_name))
  
  return(progress_pct)
}

performFastMNNIntegration <- function(seurat_list, mnn_dims = 50, mnn_k = 20) {
  # Perform fastMNN integration via batchelor on log-normalized counts
  # Args:
  #   seurat_list: List of preprocessed Seurat objects
  #   mnn_dims: Number of dimensions for the corrected embedding (default 50)
  #   mnn_k: Number of nearest neighbors for MNN matching (default 20)
  # Returns:
  #   Merged Seurat object with "integrated.mnn" reduction
  # Note: fastMNN keeps LogNormalize + FindVariableFeatures but skips ScaleData
  #       and RunPCA upstream — fastMNN runs its own multiBatchPCA internally
  
  n_datasets <- length(seurat_list)
  message(paste("Starting fastMNN with", n_datasets, "datasets"))
  
  if (!requireNamespace("batchelor", quietly = TRUE)) {
    stop("Package 'batchelor' is required for fastMNN integration")
  }
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop("Package 'SingleCellExperiment' is required for fastMNN integration")
  }
  
  gc()
  
  message("Step 1/4: Merging datasets")
  # Method chosen at loading, applied again to the merged object (it was always LogNormalized)
  norm_method <- mergedNormalizationMethod(seurat_list)
  merged_object <- performSimpleMerge(seurat_list, compute_reductions = FALSE)
  
  rm(seurat_list)
  gc()
  
  message("Step 2/4: Log-normalizing merged object")
  merged_object <- NormalizeData(merged_object, normalization.method = norm_method, verbose = FALSE)
  
  n_cells <- ncol(merged_object)
  n_features <- if (n_cells > 150000) {
    2000
  } else if (n_cells > 100000) {
    2500
  } else {
    3000
  }
  
  message(paste("Step 3/4: Selecting", n_features, "variable features"))
  merged_object <- FindVariableFeatures(
    merged_object,
    selection.method = "vst",
    nfeatures = n_features,
    verbose = FALSE
  )
  
  # Validate that 'dataset' metadata exists and has at least 2 levels
  if (!"dataset" %in% colnames(merged_object@meta.data)) {
    stop("fastMNN requires a 'dataset' metadata column for batch assignment")
  }
  batch_vec <- as.character(merged_object$dataset)
  unique_batches <- unique(batch_vec[!is.na(batch_vec)])
  if (length(unique_batches) < 2) {
    stop(paste(
      "ERROR: fastMNN requires at least 2 batches in 'dataset' column.",
      "\nFound only", length(unique_batches), "level:", paste(unique_batches, collapse = ", "),
      "\n\nSuggestions:",
      "\n  1. Check that your datasets are actually different",
      "\n  2. Try 'Simple Merge' if no batch correction is needed"
    ))
  }
  
  hvg <- VariableFeatures(merged_object)
  log_mat <- GetAssayData(merged_object, assay = "RNA", layer = "data")
  
  # Subset to HVGs (fastMNN's subset.row argument supports gene names)
  log_mat <- log_mat[hvg, , drop = FALSE]
  
  message(paste("Step 4/4: Running fastMNN (d =", mnn_dims, ", k =", mnn_k, 
                ", batches =", length(unique_batches), ")"))
  
  # Seed for reproducibility — fastMNN uses IRLBA for SVD which has random init
  set.seed(42)
  
  mnn_out <- batchelor::fastMNN(
    log_mat,
    batch = batch_vec,
    d = mnn_dims,
    k = mnn_k,
    BSPARAM = BiocSingular::IrlbaParam(deferred = TRUE),
    BPPARAM = BiocParallel::SerialParam()
  )
  
  # Extract corrected embedding and inject as a Seurat reduction
  mnn_embeddings <- SingleCellExperiment::reducedDim(mnn_out, "corrected")
  rownames(mnn_embeddings) <- colnames(merged_object)
  colnames(mnn_embeddings) <- paste0("MNN_", seq_len(ncol(mnn_embeddings)))
  
  merged_object[["integrated.mnn"]] <- CreateDimReducObject(
    embeddings = mnn_embeddings,
    key = "MNN_",
    assay = DefaultAssay(merged_object)
  )
  
  rm(mnn_out, log_mat)
  gc()
  
  merged_object$integration_method <- "fastmnn"
  DefaultAssay(merged_object) <- "RNA"
  
  message(paste("✓ fastMNN completed successfully:",
                ncol(merged_object), "cells integrated,",
                ncol(mnn_embeddings), "MNN dimensions"))
  
  return(merged_object)
}

performRPCAIntegration <- function(seurat_list, rpca_dims = 30, k_anchor = 5) {
  # Seurat v5 reciprocal PCA integration: merge, split the RNA assay by dataset, log-normalize, scale, PCA per dataset
  # projected onto the others (IntegrateLayers + RPCAIntegration), then join the layers back
  # Args:
  #   seurat_list: List of preprocessed Seurat objects
  #   rpca_dims: Number of PCs used to find anchors and in the corrected embedding (default 30)
  #   k_anchor: Number of neighbors used to pick anchors (default 5; higher = stronger correction)
  # Returns:
  #   Merged Seurat object with an "integrated.rpca" reduction; parameters stored in @misc$integration_params
  n_datasets <- length(seurat_list)
  message(paste("Starting RPCA with", n_datasets, "datasets"))
  gc()
  message("Step 1/4: Merging datasets")
  # Method chosen at loading, applied again to the merged object (it was always LogNormalized)
  norm_method <- mergedNormalizationMethod(seurat_list)
  merged_object <- performSimpleMerge(seurat_list, compute_reductions = FALSE)
  rm(seurat_list)
  gc()
  DefaultAssay(merged_object) <- "RNA"
  if (!"dataset" %in% colnames(merged_object@meta.data)) stop("RPCA requires a 'dataset' metadata column to split the datasets")
  batch_vec <- as.character(merged_object$dataset)
  batch_sizes <- table(batch_vec[!is.na(batch_vec)])
  if (length(batch_sizes) < 2) stop(paste("RPCA requires at least 2 datasets in the 'dataset' column; found:", paste(names(batch_sizes), collapse = ", ")))
  if (any(is.na(batch_vec))) stop("Some cells have no value in the 'dataset' column")
  # The anchor search needs enough cells per dataset for the PCA dimensions and the neighbor graph
  if (min(batch_sizes) <= rpca_dims) stop(paste0("Dataset '", names(which.min(batch_sizes)), "' has only ", min(batch_sizes), " cells: RPCA needs more cells than PCA dimensions (", rpca_dims, ")"))
  message("Step 2/4: Splitting the RNA assay by dataset and log-normalizing")
  # Objects saved in the v3 format have an Assay that cannot be split into layers
  if (!inherits(merged_object[["RNA"]], "Assay5")) merged_object[["RNA"]] <- as(merged_object[["RNA"]], "Assay5")
  merged_object[["RNA"]] <- split(merged_object[["RNA"]], f = batch_vec)
  merged_object <- NormalizeData(merged_object, normalization.method = norm_method, verbose = FALSE)
  n_cells <- ncol(merged_object)
  # Fewer variable features on very large datasets to limit the memory used by ScaleData
  n_features <- if (n_cells > 150000) 2000 else if (n_cells > 100000) 2500 else 3000
  merged_object <- FindVariableFeatures(merged_object, selection.method = "vst", nfeatures = n_features, verbose = FALSE)
  message(paste("Step 3/4: Scaling", n_features, "variable features and running PCA"))
  merged_object <- ScaleData(merged_object, features = VariableFeatures(merged_object), verbose = FALSE)
  merged_object <- runPCA_reproducible(merged_object, npcs = 50, seed = 42, features = VariableFeatures(merged_object), verbose = FALSE)
  gc()
  # Anchor weighting uses k.weight neighbors among the anchor cells: Seurat's default (100) fails when a dataset has fewer
  # anchors, so the value Seurat reports as the maximum is taken and the integration rerun (anchors are only known after the search)
  k_weight <- 100
  integrated <- NULL
  for (attempt in 1:3) {
    message(paste("Step 4/4: Running RPCA (dims = 1:", rpca_dims, ", k.anchor =", k_anchor, ", k.weight =", k_weight, ", datasets =", length(batch_sizes), ")"))
    set.seed(42)
    integrated <- tryCatch(IntegrateLayers(merged_object, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated.rpca",
                                           dims = 1:rpca_dims, k.anchor = k_anchor, k.weight = k_weight, verbose = FALSE),
                           error = function(e) e)
    if (!inherits(integrated, "error")) break
    max_weight <- suppressWarnings(as.integer(sub(".*less than ([0-9]+).*", "\\1", conditionMessage(integrated))))
    if (!grepl("anchor cells is less than k.weight", conditionMessage(integrated)) || is.na(max_weight) || max_weight < 6) stop(conditionMessage(integrated))
    k_weight <- max_weight - 1
    message(paste("Too few anchor cells for the previous k.weight: retrying with k.weight =", k_weight))
  }
  if (inherits(integrated, "error")) stop(conditionMessage(integrated))
  merged_object <- integrated
  rm(integrated)
  merged_object[["RNA"]] <- JoinLayers(merged_object[["RNA"]])
  gc()
  merged_object$integration_method <- "rpca"
  # Parameters actually applied, kept with the object for the report and reproducibility
  merged_object@misc$integration_params <- list(method = "Seurat RPCA (IntegrateLayers + RPCAIntegration)", seurat_version = as.character(utils::packageVersion("Seurat")),
                                                split_by = "dataset", dims = rpca_dims, k_anchor = k_anchor, k_weight = k_weight,
                                                n_variable_features = n_features, npcs = 50, seed = 42)
  DefaultAssay(merged_object) <- "RNA"
  message(paste("✓ RPCA completed successfully:", ncol(merged_object), "cells integrated"))
  return(merged_object)
}

# QC statistics of an integration (qc_stats of the multiple-datasets module), built from the datasets before merging,
# while their @misc$qc_params and command history still exist (merge() drops both). Thresholds hold one value per
# dataset (they can differ when the interface was changed between two uploads); normalization settings likewise.
build_merge_qc_stats <- function(seurat_list) {
  seurat_list <- Filter(Negate(is.null), seurat_list)
  if (length(seurat_list) == 0) return(NULL)
  ds_names <- vapply(seq_along(seurat_list), function(i) {
    g <- seurat_list[[i]]@meta.data$integration_group
    if (length(g) > 0 && !is.na(g[1]) && nzchar(as.character(g[1]))) as.character(g[1]) else paste0("Dataset_", i)
  }, character(1))
  med <- function(x, digits = 0) if (is.null(x) || length(x) == 0) NA else round(stats::median(x, na.rm = TRUE), digits)
  per_dataset <- stats::setNames(lapply(seurat_list, function(o) {
    q <- o@misc$qc_params; md <- o@meta.data
    list(n_before = q$n_before %||% NA, n_after = ncol(o),
         median_genes_before = q$median_genes_before %||% NA, median_genes_after = med(md$nFeature_RNA),
         median_counts_before = q$median_counts_before %||% NA, median_counts_after = med(md$nCount_RNA),
         median_mt_before = q$median_mt_before %||% NA, median_mt_after = med(md$percent.mt, 2))
  }), ds_names)
  thr_keys <- c("min_features", "max_features", "max_mt_percent")
  has_thr <- vapply(seurat_list, function(o) !is.null(o@misc$qc_params), logical(1))
  thresholds <- if (!any(has_thr)) NULL else stats::setNames(lapply(thr_keys, function(k) vapply(seurat_list[has_thr], function(o) {
    v <- o@misc$qc_params[[k]]
    if (is.null(v) || length(v) == 0) NA_real_ else as.numeric(v[1])
  }, numeric(1))), thr_keys)
  applied <- lapply(seurat_list, extract_applied_params)
  field <- function(k) vapply(applied, function(a) as.character(a[[k]]), character(1))
  return(list(dataset_names = ds_names, per_dataset = per_dataset, thresholds = thresholds,
              normalization_method = field("normalization_method"), scale_factor = field("scale_factor"),
              n_variable_features = field("n_variable_features")))
}

# Dataset names typed in the loading modal, applied at integration time (rule 10: names can change after upload).
# Raw datasets were preprocessed under a placeholder (Dataset_<i>): their dataset / orig.ident columns and project name
# (used by merge() to prefix cell names) take the final name too. A processed object holding a single sample (an object
# analysed and saved in the Single module) is renamed the same way, so the typed name replaces the old file name and two
# samples saved under the same Cell Ranger file name stay distinct. Objects holding several samples (already integrated)
# keep their 'dataset' column, which holds the original samples, and only get the integration group.
applyDatasetNamesFromInputs <- function(seurat_objects_rv, num_datasets, input) {
  loaded <- which(vapply(seq_len(num_datasets), function(i) !is.null(seurat_objects_rv[[paste0("seurat_object", i)]]), logical(1)))
  final_names <- vapply(loaded, function(i) {
    nm <- trimws(input[[paste0("dataset_name", i)]] %||% "")
    if (nzchar(nm)) nm else paste0("Dataset_", i)
  }, character(1))
  # Identical names would give identical cell-name prefixes, and 10x barcodes are shared between samples
  if (anyDuplicated(final_names)) stop("Two datasets have the same name (", paste(unique(final_names[duplicated(final_names)]), collapse = ", "), "): give each dataset a distinct name")
  for (k in seq_along(loaded)) {
    obj_key <- paste0("seurat_object", loaded[k])
    obj <- seurat_objects_rv[[obj_key]]
    obj@meta.data$integration_group <- final_names[k]
    n_samples <- if ("dataset" %in% colnames(obj@meta.data)) length(unique(stats::na.omit(as.character(obj@meta.data$dataset)))) else 0
    single_sample <- !"integration_level" %in% colnames(obj@meta.data) || n_samples <= 1
    if (single_sample) {
      old_name <- obj@project.name
      obj@meta.data$dataset <- final_names[k]
      # orig.ident holding several samples (donors of an object merged in R, which has no dataset column) is kept: it was
      # replaced by the dataset name and the donors were lost as replicates and batches
      n_orig <- length(unique(stats::na.omit(as.character(obj@meta.data$orig.ident))))
      if (n_orig <= 1) obj@meta.data$orig.ident <- factor(final_names[k])
      else message(sprintf("Dataset %d: orig.ident kept (%d samples)", loaded[k], n_orig))
      obj@project.name <- final_names[k]
      # A dataset without clusters has one identity, the placeholder name given at loading: it is copied into
      # cluster_name_only / original_clusters at integration, so it takes the final name too (clusters are left untouched)
      ident_levels <- levels(droplevels(SeuratObject::Idents(obj)))
      if (length(ident_levels) == 1 && ident_levels %in% c(old_name, paste0("Dataset_", loaded[k]), "SeuratProject")) {
        SeuratObject::Idents(obj) <- factor(rep(final_names[k], ncol(obj)), levels = final_names[k])
      }
    }
    seurat_objects_rv[[obj_key]] <- obj
    message(sprintf("Dataset %d -> integration_group%s: %s", loaded[k], if (single_sample) " and dataset" else "", final_names[k]))
  }
  return(seurat_objects_rv)
}
