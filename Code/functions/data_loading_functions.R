# data_loading_functions.R

############################## Utility Functions ##############################

getDatasetFileName <- function(file_inputs = NULL, default_name = "Dataset") {
  # Extract dataset file name from various input sources
  # Args:
  #   file_inputs: List of file inputs to check (e.g., list(input$file, input$load_seurat_file))
  #   default_name: Default name if no file found
  
  tryCatch({
    file_name <- ""
    
    # If specific inputs provided, check them
    if (!is.null(file_inputs)) {
      for (file_input in file_inputs) {
        if (!is.null(file_input) && 
            !is.null(file_input$name) && 
            nchar(file_input$name) > 0) {
          file_name <- tools::file_path_sans_ext(basename(file_input$name))
          break  # Use first valid file found
        }
      }
    }
    
    # Return file name or default
    if (nchar(file_name) == 0) {
      return(default_name)
    } else {
      return(file_name)
    }
    
  }, error = function(e) {
    message(paste("Error extracting file name:", e$message))
    return(default_name)
  })
}

getClusters <- function(seurat_object) {
  # Get clusters from Seurat object
  # Args:
  #   seurat_object: Seurat object
  # Returns:
  #   Vector of cluster levels
  
  if (is.null(seurat_object)) {
    return(NULL)
  }
  
  tryCatch({
    return(levels(Idents(seurat_object)))
  }, error = function(e) {
    message(paste("Error getting clusters:", e$message))
    return(NULL)
  })
}

find10XFolder <- function(base_dir) {
  # Locate and normalize a 10X Genomics output folder.
  # Accepts non-standard file names by matching on keywords (barcode/feature/gene/matrix)
  # and copies renamed files to a temp dir so Read10X() can consume them.
  # Read10X reads a folder as-is only in two layouts: v3 (barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz) and
  # v2 (barcodes.tsv, genes.tsv, matrix.mtx, uncompressed). Without genes.tsv it expects .gz files, so any other
  # layout (uncompressed features.tsv, mixed compression, custom names) is copied as compressed canonical files.
  # Returns path to a folder with canonical 10X filenames, or NULL.
  message(paste("Searching for 10X files in:", base_dir))
  # Canonical names written by the normalization step
  canonical <- list(
    barcodes = list(pattern = "barcode", canonical = "barcodes.tsv.gz"),
    features = list(pattern = "feature|gene", canonical = "features.tsv.gz"),
    matrix   = list(pattern = "matrix", canonical = "matrix.mtx.gz")
  )
  # Exact (case-insensitive) names accepted for each file, compressed or not, v3 and v2 feature file names
  exact_names <- list(barcodes = c("barcodes.tsv.gz", "barcodes.tsv"), features = c("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"),
                      matrix = c("matrix.mtx.gz", "matrix.mtx"))
  # Try to match the three required files in a given folder (exact names first, keywords second)
  matchFilesInFolder <- function(folder) {
    all_files <- list.files(folder, full.names = TRUE, recursive = FALSE)
    basenames_lower <- tolower(basename(all_files))
    matched <- list()
    for (slot_name in names(canonical)) {
      exact <- basenames_lower %in% exact_names[[slot_name]]
      fuzzy <- grepl(canonical[[slot_name]]$pattern, basenames_lower, perl = TRUE) & grepl("\\.(tsv|tsv\\.gz|mtx|mtx\\.gz)$", basenames_lower, perl = TRUE)
      idx <- c(which(exact), which(fuzzy & !exact))[1]
      if (is.na(idx)) return(NULL)
      matched[[slot_name]] <- all_files[idx]
    }
    return(matched)
  }
  folders <- list.dirs(base_dir, recursive = TRUE, full.names = TRUE)
  folders <- folders[!grepl("__MACOSX", folders, fixed = TRUE)]
  # Every folder holding a 10x set, and the number of matrix files in each: a ZIP of several samples (GEO archive with GSM
  # prefixes, one folder per sample) loaded the first one only, with nothing said
  hits <- Filter(Negate(is.null), lapply(folders, function(f) {
    if (is.null(matchFilesInFolder(f))) return(NULL)
    n_mtx <- sum(grepl("matrix.*\\.mtx(\\.gz)?$", tolower(list.files(f)), perl = TRUE))
    list(folder = f, n_matrix = n_mtx)
  }))
  hit_folders <- vapply(hits, `[[`, character(1), "folder")
  # cellranger multi / count outputs: the filtered matrix is the cell matrix; the raw one holds every barcode (empty droplets)
  if (length(hit_folders) > 1 && any(grepl("filtered", hit_folders))) hits <- hits[!grepl("raw_feature_bc_matrix|/raw[^/]*$", hit_folders)]
  n_samples <- sum(vapply(hits, `[[`, numeric(1), "n_matrix"))
  if (length(hits) > 1 || n_samples > 1) {
    where <- vapply(hits, function(h) substring(h$folder, nchar(base_dir) + 2), character(1))
    stop(sprintf("This ZIP holds %d samples (%s): it must hold one sample. Load one ZIP per sample, and use the Multiple datasets module to analyse several samples together.",
                 max(n_samples, length(hits)), paste(head(ifelse(nzchar(where), where, "top folder"), 5), collapse = ", ")), call. = FALSE)
  }
  folders <- vapply(hits, `[[`, character(1), "folder")
  for (folder in folders) {
    matched <- matchFilesInFolder(folder)
    if (is.null(matched)) next
    message(paste("Found 10X-compatible files in:", folder))
    for (slot_name in names(matched)) message(paste0("  [", slot_name, "] -> ", basename(matched[[slot_name]])))
    names_lower <- vapply(matched, function(p) tolower(basename(p)), character(1))
    # Layouts Read10X reads unchanged: v3 compressed, or v2 uncompressed
    is_v3_gz <- identical(unname(names_lower), c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"))
    is_v2_plain <- identical(unname(names_lower), c("barcodes.tsv", "genes.tsv", "matrix.mtx"))
    if (is_v3_gz || is_v2_plain) {
      message("Filenames already readable by Read10X — using folder as-is")
      return(folder)
    }
    # Copy files to a unique temp dir under compressed canonical names (v3 layout)
    norm_dir <- tempfile(pattern = paste0("10x_normalized_", basename(folder), "_"))
    dir.create(norm_dir, showWarnings = FALSE, recursive = TRUE)
    message(paste("Copying renamed files to:", norm_dir))
    success <- TRUE
    for (slot_name in names(matched)) {
      src <- matched[[slot_name]]
      dest_gz <- file.path(norm_dir, canonical[[slot_name]]$canonical)
      ok <- if (grepl("\\.gz$", src, ignore.case = TRUE)) {
        file.copy(src, dest_gz, overwrite = TRUE)
      } else {
        # Compress on the fly
        tryCatch({
          R.utils::gzip(src, destname = dest_gz, overwrite = TRUE, remove = FALSE)
          TRUE
        }, error = function(e) {
          message(paste("gzip failed for", basename(src), ":", conditionMessage(e)[1]))
          FALSE
        })
      }
      if (!ok) {
        message(paste("Failed to copy/compress:", basename(src)))
        success <- FALSE
        break
      }
      message(paste0("  ", basename(src), " -> ", canonical[[slot_name]]$canonical))
    }
    if (!success) next
    return(norm_dir)
  }
  message("No complete set of 10X-compatible files found")
  return(NULL)
}

compressFiles <- function(files) {
  gz_files <- sapply(files, function(file) {
    gz_file <- paste0(file, ".gz")
    if (!file.exists(gz_file)) {
      message(paste("Compressing file:", file))
      R.utils::gzip(file, destname = gz_file, overwrite = TRUE)
      message(paste("Compressed", file, "to", gz_file))
    } else {
      message(gz_file, "already exists.")
    }
    return(gz_file)
  })
  return(gz_files)
}

extractAndProcessZip <- function(zip_path, dataset_name = NULL) {
  # Extract and process ZIP file with handling for nested ZIP files
  # Args:
  #   zip_path: Path to ZIP file
  #   dataset_name: Name for dataset (optional, used as a readable prefix of the folder name)
  # Returns:
  #   Path to folder containing 10X files (the caller reads it, then may unlink the dataset folder)
  temp_base_dir <- file.path(tempdir(), "single_dataset")
  dir.create(temp_base_dir, showWarnings = FALSE, recursive = TRUE)
  # tempfile gives a unique folder: two uploads in the same second never share (and mix) their files
  prefix <- paste0("dataset_", if (is.null(dataset_name)) "" else paste0(gsub("[^A-Za-z0-9_.-]", "_", dataset_name), "_"))
  dataset_dir <- tempfile(pattern = prefix, tmpdir = temp_base_dir)
  dir.create(dataset_dir, showWarnings = FALSE, recursive = TRUE)
  message(paste("Extracting zip file to unique directory:", dataset_dir))
  # Extract ZIP file — let errors propagate so log_function in the caller sees them
  unzip(zip_path, exdir = dataset_dir)
  # Search for nested ZIP files
  nested_zips <- list.files(dataset_dir, pattern = "\\.zip$", recursive = TRUE, full.names = TRUE)
  while (length(nested_zips) > 0) {
    for (nested_zip in nested_zips) {
      message(paste("Extracting nested zip file:", nested_zip))
      nested_dir <- file.path(dirname(nested_zip), tools::file_path_sans_ext(basename(nested_zip)))
      dir.create(nested_dir, showWarnings = FALSE)
      unzip(nested_zip, exdir = nested_dir)
      file.remove(nested_zip)
    }
    nested_zips <- list.files(dataset_dir, pattern = "\\.zip$", recursive = TRUE, full.names = TRUE)
  }
  # Search for folder containing 10X files
  valid_folder <- find10XFolder(dataset_dir)
  if (is.null(valid_folder)) {
    # List extracted files to help diagnose detection failures
    all_files <- list.files(dataset_dir, recursive = TRUE)
    file_detail <- if (length(all_files) == 0) {
      "no files found after extraction"
    } else {
      paste0(length(all_files), " file(s) extracted: ",
             paste(head(all_files, 20), collapse = ", "),
             if (length(all_files) > 20) paste0(" ... and ", length(all_files) - 20, " more") else "")
    }
    unlink(dataset_dir, recursive = TRUE, force = TRUE)
    stop(paste0("No complete set of 10X files found in the uploaded ZIP. ",
                "Expected barcodes.tsv(.gz), features.tsv(.gz), matrix.mtx(.gz). ",
                file_detail))
  }
  return(valid_folder)
}


validateAndCompleteSeurat <- function(seurat_object, log_function = message) {
  # Validate and complete preprocessing steps for a Seurat object
  # Compatible with both Seurat v4 and v5
  
  log_function("Validating Seurat object preprocessing...", "info")
  
  # Determine Seurat version
  seurat_v5 <- packageVersion("Seurat") >= "5.0.0"
  
  # Check 1: Normalized data layer
  has_data <- FALSE
  if (seurat_v5) {
    # Seurat v5: Check layers
    has_data <- "data" %in% names(seurat_object[["RNA"]]@layers)
  } else {
    # Seurat v4: Check slot
    has_data <- length(seurat_object[["RNA"]]@data) > 0
  }
  
  if (!has_data) {
    log_function("Missing normalized data - normalizing...", "warning")
    seurat_object <- NormalizeData(seurat_object, verbose = FALSE)
    log_function("Normalization completed", "success")
  } else {
    log_function("Normalized data found", "success")
  }
  
  # Check 2: Variable features
  has_variable_features <- length(VariableFeatures(seurat_object)) > 0
  
  if (!has_variable_features) {
    log_function("Missing variable features - calculating...", "warning")
    seurat_object <- FindVariableFeatures(seurat_object,
                                          selection.method = "vst",
                                          nfeatures = 4000,
                                          verbose = FALSE)
    log_function(paste("Found", length(VariableFeatures(seurat_object)), "variable features"), "success")
  } else {
    log_function(paste("Found", length(VariableFeatures(seurat_object)), "variable features"), "success")
  }
  
  # Check 3: Scaled data - FIXED FOR SEURAT V5
  has_scaled <- FALSE
  if (seurat_v5) {
    # Seurat v5: Check if scale.data layer exists
    tryCatch({
      has_scaled <- "scale.data" %in% names(seurat_object[["RNA"]]@layers)
    }, error = function(e) {
      # If error, assume no scaled data
      has_scaled <<- FALSE
    })
  } else {
    # Seurat v4: Check slot
    has_scaled <- length(seurat_object[["RNA"]]@scale.data) > 0
  }
  
  if (!has_scaled) {
    log_function("Missing scaled data - scaling...", "warning")
    seurat_object <- ScaleData(seurat_object,
                               features = VariableFeatures(seurat_object),
                               verbose = FALSE)
    log_function("Scaling completed", "success")
  } else {
    log_function("Scaled data found", "success")
  }
  
  # Check 4: PCA
  has_pca <- "pca" %in% names(seurat_object@reductions)
  if (!has_pca) {
    log_function("Missing PCA - running...", "warning")
    seurat_object <- runPCA_reproducible(seurat_object,
                                         features = VariableFeatures(seurat_object),
                                         verbose = FALSE)
    log_function("PCA completed", "success")
  } else {
    log_function("PCA found", "success")
  }
  
  log_function("Object validation and completion finished", "success")
  
  return(seurat_object)
}

############################## Main Loading Functions ##############################

loadRawData <- function(file_path, dataset_type, species, log_function = message) {
  # Load raw data from ZIP (10X), H5 (10X HDF5), or H5AD (AnnData) format
  # Args:
  #   file_path: Path to ZIP, H5, or H5AD file
  #   dataset_type: Type of dataset ("snRNA" or "multiome")
  #   species: Species for mitochondrial pattern
  #   log_function: Function for logging (default: message)
  # Returns:
  #   Seurat object
  file_extension <- tolower(tools::file_ext(file_path))
  mt_pattern <- switch(species,
                       "human" = "^MT-",
                       "mouse" = "^mt-|^Mt-",
                       "rat"   = "^Mt-",
                       "^MT-")
  log_function(paste("Mitochondrial pattern:", mt_pattern), "info")
  seuratObj <- NULL
  if (file_extension == "zip") {
    log_function("Processing ZIP file...", "info")
    seuratObj <- loadFromZip(file_path, dataset_type, mt_pattern, log_function)
  } else if (file_extension %in% c("h5", "hdf5")) {
    log_function("Processing H5 file...", "info")
    seuratObj <- loadFromH5(file_path, dataset_type, mt_pattern, log_function)
  } else if (file_extension == "h5ad") {
    log_function("Processing H5AD (AnnData) file...", "info")
    seuratObj <- loadFromH5AD(h5ad_path = file_path,
                              dataset_type = dataset_type,
                              mt_pattern = mt_pattern,
                              log_function = log_function)
  } else {
    stop("Unsupported file format. Provide ZIP, H5, HDF5, or H5AD file.")
  }
  if (is.null(seuratObj)) {
    stop("Failed to create Seurat object from raw data")
  }
  seuratObj@meta.data$dataset_type <- dataset_type
  seuratObj@meta.data$species <- species
  seuratObj@meta.data$source_format <- file_extension
  return(seuratObj)
}



loadFromZip <- function(zip_path, dataset_type, mt_pattern, log_function = message) {
  log_function("Extracting ZIP file...", "info")
  valid_folder <- extractAndProcessZip(zip_path)
  if (is.null(valid_folder)) stop("Could not extract and process ZIP file")
  
  log_function("Reading 10X data...", "info")
  data_10x <- Read10X(valid_folder)
  
  # Detect whether Read10X returned multimodal data (list) or single matrix
  is_multimodal <- is.list(data_10x) && !is.matrix(data_10x) && !is.null(names(data_10x))
  
  if (is_multimodal) {
    log_function(paste("Read10X returned a multimodal list with", length(data_10x),
                       "element(s):", paste(names(data_10x), collapse = ", ")), "warning")
  } else {
    log_function(paste("Read10X returned a single matrix:",
                       format(nrow(data_10x), big.mark = ","), "genes x",
                       format(ncol(data_10x), big.mark = ","), "barcodes"), "info")
  }
  
  n_barcodes <- if (is_multimodal) ncol(data_10x[[1]]) else ncol(data_10x)
  n_features  <- if (is_multimodal) nrow(data_10x[[1]]) else nrow(data_10x)
  log_function(paste("Matrix dimensions:", format(n_features, big.mark = ","),
                     "genes x", format(n_barcodes, big.mark = ","), "barcodes"), "info")
  
  log_function("Creating Seurat object...", "info")
  
  # Auto-detect RNA assay from multimodal list
  extractRNAAssay <- function(data_list) {
    if ("Gene Expression" %in% names(data_list)) return("Gene Expression")
    candidates <- grep("RNA|Gene|Expression", names(data_list), ignore.case = TRUE, value = TRUE)
    if (length(candidates) > 0) return(candidates[1])
    return(NULL)
  }
  
  if (is_multimodal) {
    # Always extract RNA assay regardless of dataset_type — passing a list to
    # CreateSeuratObject stacks all feature sets and inflates nrow(obj)
    rna_assay <- extractRNAAssay(data_10x)
    if (is.null(rna_assay)) stop("Could not identify RNA assay in multimodal data")
    log_function(paste("Using RNA assay:", rna_assay), "info")
    
    seuratObj <- CreateSeuratObject(
      counts  = data_10x[[rna_assay]],
      project = "RawData"
    )
    
    # Add non-RNA assays only if user explicitly selected multiome
    if (dataset_type == "multiome") {
      log_function("Adding additional assays (multiome mode)...", "info")
      for (assay_name in names(data_10x)) {
        if (assay_name != rna_assay) {
          log_function(paste("  - Adding assay:", assay_name), "info")
          seuratObj[[assay_name]] <- CreateAssayObject(counts = data_10x[[assay_name]])
        }
      }
    } else {
      other_assays <- setdiff(names(data_10x), rna_assay)
      if (length(other_assays) > 0) {
        log_function(paste("snRNA mode: ignoring non-RNA modalities:",
                           paste(other_assays, collapse = ", ")), "warning")
      }
    }
    
  } else {
    # Single matrix — safe to pass directly
    seuratObj <- CreateSeuratObject(
      counts  = data_10x,
      project = "RawData"
    )
  }
  
  log_function("Calculating mitochondrial percentage...", "info")
  seuratObj[["percent.mt"]] <- PercentageFeatureSet(seuratObj, pattern = mt_pattern)
  
  log_function(paste("Cells loaded:", format(ncol(seuratObj), big.mark = ",")), "success")
  log_function(paste("Genes loaded (RNA assay):", format(nrow(seuratObj), big.mark = ",")), "success")
  
  return(seuratObj)
}

loadFromH5 <- function(h5_path, dataset_type, mt_pattern, log_function = message) {
  # Load data from a 10X H5 file. Multimodal files (cellranger-arc, CITE-seq) return a list: the RNA modality always
  # becomes the RNA assay (a list passed to CreateSeuratObject would stack every feature set into one assay);
  # the other modalities are added as separate assays in multiome mode only.
  log_function("Reading H5 file structure...", "info")
  h5_data <- Read10X_h5(h5_path)
  is_multimodal <- is.list(h5_data) && !is.matrix(h5_data) && !inherits(h5_data, "Matrix")
  rna_assay <- NULL
  if (is_multimodal) {
    log_function(paste("Multimodal H5 with", length(h5_data), "modalities:", paste(names(h5_data), collapse = ", ")), "info")
    rna_assay <- if ("Gene Expression" %in% names(h5_data)) "Gene Expression" else grep("RNA|Gene|Expression", names(h5_data), ignore.case = TRUE, value = TRUE)[1]
    if (is.null(rna_assay) || is.na(rna_assay)) stop("Could not identify the RNA modality in the H5 file")
    log_function(paste("Using RNA modality:", rna_assay), "info")
  }
  rna_data <- if (is_multimodal) h5_data[[rna_assay]] else h5_data
  n_barcodes <- ncol(rna_data)
  n_features <- nrow(rna_data)
  log_function(paste("Matrix dimensions:", format(n_features, big.mark = ","), "genes x", format(n_barcodes, big.mark = ","), "barcodes"), "info")
  # Raw (unfiltered) matrices hold every barcode of the chip: empty droplets are removed at creation
  is_raw_file <- n_barcodes > 500000
  if (is_raw_file) {
    log_function("Detected RAW file - applying initial filtering", "warning")
    log_function("Filtering: min.cells=3, min.features=200", "info")
    min_cells_filter <- 3
    min_features_filter <- 200
  } else {
    log_function("Detected FILTERED file - loading without initial filtering", "info")
    min_cells_filter <- 0
    min_features_filter <- 0
  }
  log_function("Creating Seurat object...", "info")
  seuratObj <- CreateSeuratObject(counts = rna_data, project = "RawData", min.cells = min_cells_filter, min.features = min_features_filter)
  if (is_multimodal) {
    other_assays <- setdiff(names(h5_data), rna_assay)
    if (identical(dataset_type, "multiome")) {
      log_function("Adding additional assays (multiome mode)...", "info")
      for (assay_name in other_assays) {
        log_function(paste("  - Adding assay:", assay_name), "debug")
        # Restricted to the cells kept by the RNA filtering, so every assay has the same cells
        seuratObj[[assay_name]] <- CreateAssayObject(counts = h5_data[[assay_name]][, colnames(seuratObj), drop = FALSE])
      }
    } else if (length(other_assays) > 0) {
      log_function(paste("snRNA mode: ignoring non-RNA modalities:", paste(other_assays, collapse = ", ")), "warning")
    }
  }
  log_function("Calculating mitochondrial percentage...", "info")
  seuratObj[["percent.mt"]] <- PercentageFeatureSet(seuratObj, pattern = mt_pattern)
  cells_kept <- ncol(seuratObj)
  genes_kept <- nrow(seuratObj)
  pct_cells_kept <- round(100 * cells_kept / n_barcodes, 2)
  log_function(paste("Cells retained:", format(cells_kept, big.mark = ","), paste0("(", pct_cells_kept, "%)")), "success")
  log_function(paste("Genes retained:", format(genes_kept, big.mark = ",")), "success")
  if (is_raw_file && pct_cells_kept < 5) {
    log_function(paste("Only", pct_cells_kept, "% of barcodes retained - this is normal for RAW files"), "info")
    log_function("Empty droplets successfully removed", "success")
  }
  return(seuratObj)
}

convertSCEToSeurat <- function(sce, log_function = message) {
  # Convert a SingleCellExperiment (e.g. from scater/scran/Bioconductor workflows) into a Seurat v5 object
  # counts -> RNA counts, logcounts (if present) -> RNA data, colData -> meta.data, reducedDims -> reductions
  # Args:
  #   sce: SingleCellExperiment object with at least a "counts" assay
  #   log_function: Logging function
  # Returns:
  #   Seurat object with an Assay5 "RNA" assay
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) stop("Package 'SingleCellExperiment' is required to read SingleCellExperiment objects")
  assay_names <- SummarizedExperiment::assayNames(sce)
  if (!"counts" %in% assay_names) stop("The SingleCellExperiment object has no 'counts' assay")
  has_log <- "logcounts" %in% assay_names
  log_function(sprintf("Converting SingleCellExperiment (%d genes x %d cells; assays: %s)", nrow(sce), ncol(sce),
                       paste(assay_names, collapse = ", ")), "info")
  # Seurat requires unique, non-empty feature and cell names
  rownames(sce) <- make.unique(as.character(rownames(sce)))
  colnames(sce) <- make.unique(as.character(colnames(sce)))
  # Ensembl IDs as row names with the symbols in rowData (DropletUtils::read10xCounts, CELLxGENE): the symbols are used, so that
  # genes can be found by name and the mitochondrial genes matched
  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  sym_col <- intersect(c("Symbol", "symbol", "gene_name", "feature_name", "gene_symbols", "SYMBOL"), colnames(rd))
  if (length(sym_col) > 0 && mean(grepl("^ENS[A-Z]*G[0-9]+", rownames(sce))) > 0.5) {
    sym <- as.character(rd[[sym_col[1]]]); ok <- !is.na(sym) & nzchar(sym)
    new_names <- rownames(sce); new_names[ok] <- sym[ok]
    rownames(sce) <- make.unique(new_names)
    log_function(sprintf("Ensembl IDs replaced by the gene symbols of rowData$%s (%d genes)", sym_col[1], sum(ok)), "info")
  }
  seurat_obj <- Seurat::as.Seurat(sce, counts = "counts", data = if (has_log) "logcounts" else NULL)
  # as.Seurat names the assay after mainExpName() or "originalexp": the app expects "RNA"
  current_assay <- DefaultAssay(seurat_obj)
  if (current_assay != "RNA") seurat_obj <- RenameAssays(seurat_obj, assay.name = current_assay, new.assay.name = "RNA")
  if (!inherits(seurat_obj[["RNA"]], "Assay5")) seurat_obj[["RNA"]] <- as(seurat_obj[["RNA"]], "Assay5")
  if (!has_log) {
    log_function("No 'logcounts' assay found: running LogNormalize", "info")
    seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)
  } else {
    # scater / scran logcounts are log2(x + 1); Seurat reads the data layer as natural logarithms (expm1 in the fold changes,
    # dot plots), so every log2 fold change was wrong. Converted to natural log: ln(x + 1) = log2(x + 1) * ln(2)
    lc <- SeuratObject::LayerData(seurat_obj[["RNA"]], layer = "data")
    SeuratObject::LayerData(seurat_obj[["RNA"]], layer = "data") <- lc * log(2)
    msg <- "The logcounts of the SingleCellExperiment (log2, scater/scran convention) were converted to natural logarithms, the scale used by Seurat."
    log_function(msg, "info"); seurat_obj@misc$load_warnings <- c(seurat_obj@misc$load_warnings, msg)
  }
  seurat_obj <- cleanH5ADFactors(seurat_obj, log_function)
  log_function(sprintf("✓ Converted to Seurat (%d reduction(s): %s)", length(seurat_obj@reductions),
                       paste(names(seurat_obj@reductions), collapse = ", ")), "success")
  seurat_obj
}

# Load and restore colors after loading Seurat object for single dataset
loadSeuratObject <- function(rds_path, add_dataset_column = FALSE, dataset_name = NULL,
                             clean_before = FALSE, module_type = "single",
                             file_format = NULL,
                             log_function = message) {
  # Load processed Seurat object from RDS or H5AD file
  # Handles: Seurat v4 objects (auto-converts to v5), combined Seurat+CellChat,
  #          SingleCellExperiment objects (converted to Seurat),
  #          H5AD via schard, multi-layer v5 objects (auto-joins)
  # Args:
  #   rds_path: Path to RDS or H5AD file (Shiny temp path — may lack extension)
  #   add_dataset_column: Whether to add/verify dataset column in metadata
  #   dataset_name: Name for dataset column (if NULL, extracted from filename)
  #   clean_before: Whether to clean workspace before loading
  #   module_type: Module type for cleaning ("single", "multiple", etc.)
  #   file_format: File format override ("rds", "h5ad"). If NULL, inferred from rds_path extension.
  #   log_function: Function for logging (default: message)
  # Returns:
  #   Seurat v5 object with Assay5 class assays, joined layers
  if (clean_before) {
    log_function("Cleaning workspace...", "info")
    cleanWorkspace(module_type)
  }
  # Determine file format: use explicit override if provided, else infer from path
  if (is.null(file_format) || !nzchar(file_format)) {
    file_format <- tolower(tools::file_ext(rds_path))
  }
  if (file_format == "h5ad") {
    log_function("Detected H5AD (AnnData) file - loading via schard", "info")
    inspectH5ADFile(rds_path, log_function)
    seuratObj <- loadFromH5AD(h5ad_path = rds_path,
                              dataset_type = "snRNA",
                              mt_pattern = "^MT-|^mt-|^Mt-",
                              log_function = log_function)
    log_function("✓ H5AD loaded as Seurat object", "success")
  } else {
    log_function("Loading Seurat object from RDS...", "info")
    loaded_data <- read_rds_upload(rds_path)
    if (is.list(loaded_data) && !is.null(loaded_data$seurat) && !is.null(loaded_data$cellchat)) {
      log_function("✓ Detected combined Seurat + CellChat file", "success")
      log_function(paste("  Found", length(loaded_data$cellchat), "CellChat object(s)"), "info")
      log_function("  Extracting Seurat object only...", "info")
      seuratObj <- loaded_data$seurat
      if (!is.null(loaded_data$cellchat) && length(loaded_data$cellchat) > 0) {
        seuratObj@misc$cellchat_available <- TRUE
        seuratObj@misc$cellchat_names <- names(loaded_data$cellchat)
        log_function(paste("  Note: CellChat objects available:",
                           paste(names(loaded_data$cellchat), collapse = ", ")), "info")
        log_function("  (Use CellChat module to load full analysis)", "info")
      }
    } else if (inherits(loaded_data, "cell_data_set")) {
      # A Monocle object (Trajectory download) is a SingleCellExperiment whose conversion failed with a raw message
      stop("This file holds a Monocle 3 object (Trajectory module): load it in the Trajectory module, or load a Seurat object here")
    } else if (inherits(loaded_data, "SingleCellExperiment")) {
      # Bioconductor objects (scater/scran workflows) are converted to Seurat before any other step
      log_function("✓ Detected SingleCellExperiment object", "success")
      seuratObj <- convertSCEToSeurat(loaded_data, log_function = log_function)
    } else {
      seuratObj <- loaded_data
    }
  }
  if (!inherits(seuratObj, "Seurat")) {
    log_function("File is not a valid Seurat or SingleCellExperiment object", "error")
    stop("File is not a valid Seurat or SingleCellExperiment object")
  }
  log_function("✓ Valid Seurat object detected", "success")
  # Convert Seurat v4 Assay objects to v5 Assay5 if needed
  # UpdateSeuratObject() updates the outer Seurat structure but does NOT convert
  # Assay → Assay5. We must do that explicitly with as(assay, "Assay5").
  v4_assays_found <- FALSE
  for (assay_name in names(seuratObj@assays)) {
    if (inherits(seuratObj[[assay_name]], "Assay") &&
        !inherits(seuratObj[[assay_name]], "Assay5")) {
      v4_assays_found <- TRUE
      break
    }
  }
  if (v4_assays_found) {
    log_function("Detected Seurat v4 assay format — converting to v5...", "info")
    # First update the outer object structure (slots, keys, dimreduc names)
    tryCatch({
      seuratObj <- UpdateSeuratObject(seuratObj)
      log_function("✓ Object structure updated", "success")
    }, error = function(e) {
      log_function(paste("UpdateSeuratObject warning:", conditionMessage(e)[1]), "warning")
    })
    # Then force-convert each Assay → Assay5
    for (assay_name in names(seuratObj@assays)) {
      if (inherits(seuratObj[[assay_name]], "Assay") &&
          !inherits(seuratObj[[assay_name]], "Assay5")) {
        # The "integrated" assay of a Standard (CCA) integration has no counts and only the integration features: it stays
        # a v3 Assay, as IntegrateData builds it (converted, it lost its variable features and Scale + PCA reselected them,
        # which undid the integration after a session reload)
        v3_counts <- methods::slot(seuratObj[[assay_name]], "counts")
        if (assay_name == "integrated" || length(v3_counts) == 0 || ncol(v3_counts) == 0) {
          log_function(paste("  Assay", assay_name, "kept in v3 format (no counts: integration assay)"), "info")
          next
        }
        tryCatch({
          log_function(paste("  Converting assay:", assay_name), "info")
          # as(..., "Assay5") drops the variable features: restored after the conversion
          var_features <- VariableFeatures(seuratObj[[assay_name]])
          seuratObj[[assay_name]] <- as(seuratObj[[assay_name]], "Assay5")
          if (length(var_features) > 0) VariableFeatures(seuratObj[[assay_name]]) <- var_features
          log_function(paste("  ✓", assay_name, "converted to Assay5"), "success")
        }, error = function(e) {
          log_function(paste("  ✗ Failed to convert", assay_name, ":",
                             conditionMessage(e)[1]), "warning")
        })
      }
    }
  }
  # Single assay with another name (as.Seurat() of a SingleCellExperiment gives "originalexp"): renamed RNA, the name every module
  # reads (raw messages such as "'nFeature_RNA' not found" at each step), with the QC columns recomputed under the RNA name
  if (!"RNA" %in% names(seuratObj@assays) && length(seuratObj@assays) == 1) {
    old_name <- names(seuratObj@assays)[1]
    seuratObj <- tryCatch({
      obj <- RenameAssays(seuratObj, assay.name = old_name, new.assay.name = "RNA")
      log_function(sprintf("Assay '%s' renamed RNA", old_name), "info"); obj
    }, error = function(e) { log_function(paste("Assay could not be renamed:", conditionMessage(e)[1]), "warning"); seuratObj })
  }
  if ("RNA" %in% names(seuratObj@assays)) {
    cnt_layers <- grep("^counts", SeuratObject::Layers(seuratObj[["RNA"]]), value = TRUE)
    if (length(cnt_layers) > 0) {
      cnt <- tryCatch(SeuratObject::LayerData(seuratObj[["RNA"]], layer = cnt_layers[1]), error = function(e) NULL)
      if (!is.null(cnt) && ncol(cnt) == ncol(seuratObj)) {
        md <- seuratObj@meta.data
        if (!"nCount_RNA" %in% colnames(md)) seuratObj$nCount_RNA <- Matrix::colSums(cnt)
        if (!"nFeature_RNA" %in% colnames(md)) seuratObj$nFeature_RNA <- Matrix::colSums(cnt > 0)
        # Objects made outside Cell-Hub often name the column percent_mito, pct_counts_mt or subsets_Mito_percent, or have none:
        # the QC tab needs percent.mt ("No cells found", raw "'percent.mt' not found")
        if (!"percent.mt" %in% colnames(md)) {
          mt_genes <- grep("^[Mm][Tt]-", rownames(cnt), value = TRUE)
          seuratObj$percent.mt <- if (length(mt_genes) > 0) 100 * Matrix::colSums(cnt[mt_genes, , drop = FALSE]) / pmax(Matrix::colSums(cnt), 1) else 0
          msg <- if (length(mt_genes) > 0) sprintf("percent.mt computed from the counts (%d mitochondrial genes, MT-/mt- prefix).", length(mt_genes))
                 else "No mitochondrial gene (MT-/mt- prefix) found in this object: percent.mt is 0 for every cell and the mitochondrial filter has no effect."
          log_function(msg, if (length(mt_genes) > 0) "info" else "warning")
          if (length(mt_genes) == 0) seuratObj@misc$load_warnings <- c(seuratObj@misc$load_warnings, msg)
        }
      }
    }
  }
  # Ensure a usable default assay. An SCTransform object keeps SCT active: its PCA and graphs (SCT_nn / SCT_snn) were built on it,
  # and resetting RNA made clustering and PCA fail after a reload ("Provided graph.name not present in Seurat object")
  if (identical(DefaultAssay(seuratObj), "SCT") && "SCT" %in% names(seuratObj@assays)) {
    log_function("SCTransform object: SCT kept as the active assay", "info")
  } else if ("RNA" %in% names(seuratObj@assays)) {
    DefaultAssay(seuratObj) <- "RNA"
  } else {
    first_assay <- names(seuratObj@assays)[1]
    DefaultAssay(seuratObj) <- first_assay
    log_function(paste("No RNA assay found — using", first_assay, "as default"), "info")
  }
  # Objects normalized with RC (relative counts, no logarithm; no longer offered): markers, heatmaps and dot plots read the data
  # layer as log values (fold changes of 1e137 or Inf). Log-normalized again from the counts, with a message
  rc_used <- tryCatch(any(vapply(seuratObj@commands, function(cmd) identical(cmd@assay.used, "RNA") && identical(cmd@params$normalization.method, "RC"), logical(1))), error = function(e) FALSE)
  if (rc_used && "RNA" %in% names(seuratObj@assays)) {
    seuratObj <- tryCatch({
      obj <- NormalizeData(seuratObj, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
      msg <- "This object was normalized with RC (relative counts, not on a log scale): the RNA data were log-normalized again (LogNormalize) so that fold changes and plots are correct."
      log_function(msg, "warning"); obj@misc$load_warnings <- c(obj@misc$load_warnings, msg); obj
    }, error = function(e) seuratObj)
  }
  if ("RNA" %in% names(seuratObj@assays)) {
    rna_layers <- SeuratObject::Layers(seuratObj[["RNA"]])
    counts_layers <- grep("^counts", rna_layers, value = TRUE)
    # RNA without normalized values (objects normalized with SCTransform only): gene plots and markers on RNA failed or showed raw
    # counts; log-normalized here so that RNA can be used next to SCT
    if (length(grep("^data", rna_layers)) == 0 && length(counts_layers) > 0) {
      seuratObj <- tryCatch({
        obj <- NormalizeData(seuratObj, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
        log_function("RNA assay had no normalized values: log-normalized (LogNormalize) for gene plots and differential expression", "info")
        obj
      }, error = function(e) { log_function(paste("RNA assay could not be log-normalized:", conditionMessage(e)[1]), "warning"); seuratObj })
    }
    # Counts that are not raw integer counts (log values copied into counts, or no counts) were treated as UMI counts without a word:
    # normalization, UMI thresholds and pseudobulk then gave wrong values. Said at load, as for h5ad files
    if (!any(grepl("counts", seuratObj@misc$load_warnings %||% character(0)))) {
      msg <- if (length(counts_layers) == 0) {
        "The RNA assay has no raw counts: normalization, UMI thresholds and the pseudobulk test cannot be used with this object (its normalized values are used for plots and markers)."
      } else if (!is_integer_matrix(SeuratObject::LayerData(seuratObj[["RNA"]], layer = counts_layers[1]))) {
        "The 'counts' layer of the RNA assay holds non-integer values (normalized or corrected data, not raw UMI counts): do not normalize it again, and UMI thresholds and the pseudobulk test do not apply."
      } else NULL
      if (!is.null(msg)) { log_function(msg, "warning"); seuratObj@misc$load_warnings <- c(seuratObj@misc$load_warnings, msg) }
    }
  }
  # Check and preserve cluster colors
  if (!is.null(seuratObj@misc$cluster_colors)) {
    log_function("Found existing cluster colors in Seurat object", "info")
    cluster_colors <- seuratObj@misc$cluster_colors
    current_clusters <- as.character(unique(Idents(seuratObj)))
    stored_clusters <- names(cluster_colors)
    if (all(current_clusters %in% stored_clusters)) {
      log_function("Cluster colors are compatible with current clusters", "success")
    } else {
      log_function("Cluster colors don't match current clusters, will generate new ones", "warning")
      seuratObj@misc$cluster_colors <- NULL
    }
  }
  # Restore metadata columns from backup — covers all custom columns regardless of name
  # (ClusterIdents, annotations, condition, etc.) not just Seurat defaults.
  if (!is.null(seuratObj@misc$metadata_backup)) {
    backup <- seuratObj@misc$metadata_backup
    common_cells <- intersect(rownames(seuratObj@meta.data), rownames(backup))
    if (length(common_cells) > 0) {
      missing_cols <- setdiff(colnames(backup), colnames(seuratObj@meta.data))
      if (length(missing_cols) > 0) {
        seuratObj@meta.data[common_cells, missing_cols] <- backup[common_cells, missing_cols, drop = FALSE]
        message(paste("Restored", length(missing_cols), "metadata column(s) from backup:",
                      paste(missing_cols, collapse = ", ")))
      } else {
        message("Metadata backup found — all columns already present, nothing to restore")
      }
    }
  }
  # Join multi-fragment layers (Seurat v5 only, Assay5 only)
  if (packageVersion("Seurat") >= "5.0.0") {
    log_function("Checking for layers to join...", "info")
    for (assay_name in names(seuratObj@assays)) {
      assay_obj <- seuratObj[[assay_name]]
      if (!inherits(assay_obj, "Assay5")) {
        log_function(paste("Skipping", assay_name, "— still v4 Assay class (conversion may have failed)"), "info")
        next
      }
      tryCatch({
        n_layers <- length(names(assay_obj@layers))
        if (n_layers > 1) {
          log_function(paste("Found", n_layers, "layers in", assay_name, ", joining..."), "info")
          seuratObj[[assay_name]] <- JoinLayers(seuratObj[[assay_name]])
          log_function(paste("✓", assay_name, "layers joined"), "success")
        } else {
          log_function(paste(assay_name, ":", n_layers, "layer(s), no join needed"), "info")
        }
      }, error = function(e) {
        log_function(paste("Could not join layers for", assay_name, ":",
                           conditionMessage(e)[1]), "warning")
      })
    }
  }
  # Handle dataset column for multiple datasets workflow
  if (add_dataset_column) {
    if (!"dataset" %in% colnames(seuratObj@meta.data)) {
      log_function("Adding 'dataset' column to metadata", "info")
      if (is.null(dataset_name)) {
        dataset_name <- tools::file_path_sans_ext(basename(rds_path))
        if (is.null(dataset_name) || dataset_name == "") {
          dataset_name <- "Dataset"
        }
      }
      seuratObj$dataset <- dataset_name
      log_function(paste("Set dataset name to:", dataset_name), "success")
    } else {
      datasets <- unique(seuratObj$dataset)
      log_function(paste("Found existing datasets:", paste(datasets, collapse = ", ")), "info")
    }
  }
  log_function(paste("Loaded Seurat object:", format(ncol(seuratObj), big.mark = ","),
                     "cells,", format(nrow(seuratObj), big.mark = ","), "genes"), "success")
  log_function(paste("Available assays:", paste(names(seuratObj@assays), collapse = ", ")), "info")
  if (length(seuratObj@reductions) > 0) {
    log_function(paste("Available reductions:", paste(names(seuratObj@reductions), collapse = ", ")), "info")
  }
  return(seuratObj)
}
# TRUE when the stored values of a counts matrix (first 1,000 non-zero values) are whole numbers
is_integer_matrix <- function(m) {
  values <- if (inherits(m, "dgCMatrix")) head(m@x, 1000) else head(as.vector(as.matrix(m[seq_len(min(nrow(m), 200)), , drop = FALSE])), 1000)
  return(length(values) > 0 && all(abs(values - round(values)) < 1e-9))
}

# Raw counts stored by scanpy in an AnnData layer (layers/counts, raw_counts or raw), as a genes x cells dgCMatrix.
# AnnData stores cells x genes: a CSR matrix of cells x genes has the same arrays as a CSC matrix of genes x cells.
# n_genes / n_cells orient a dense layer. Returns list(matrix, name), or NULL when the file has no such layer.
read_h5ad_counts_layer <- function(h5ad_path, n_genes, n_cells, layer_names = c("counts", "raw_counts", "raw")) {
  h5 <- hdf5r::H5File$new(h5ad_path, mode = "r")
  on.exit(try(h5$close_all(), silent = TRUE), add = TRUE)
  paths <- paste0("layers/", layer_names)
  path <- paths[vapply(paths, function(p) h5$exists("layers") && h5$exists(p), logical(1))][1]
  if (is.na(path)) return(NULL)
  node <- h5[[path]]
  if (inherits(node, "H5D")) {
    # Dense layer: oriented genes x cells whatever the order in which hdf5r returns the dimensions
    m <- node$read()
    if (identical(as.integer(dim(m)), as.integer(c(n_cells, n_genes)))) m <- t(m)
    return(list(matrix = methods::as(Matrix::Matrix(m, sparse = TRUE), "CsparseMatrix"), name = path))
  }
  encoding <- if (node$attr_exists("encoding-type")) hdf5r::h5attr(node, "encoding-type") else "csr_matrix"
  shape <- as.integer(hdf5r::h5attr(node, "shape"))
  x <- as.numeric(node[["data"]]$read()); i <- as.integer(node[["indices"]]$read()); p <- as.integer(node[["indptr"]]$read())
  if (identical(encoding, "csr_matrix")) {
    m <- Matrix::sparseMatrix(i = i + 1L, p = p, x = x, dims = c(shape[2], shape[1]))
  } else {
    m <- Matrix::t(Matrix::sparseMatrix(i = i + 1L, p = p, x = x, dims = c(shape[1], shape[2])))
  }
  return(list(matrix = methods::as(m, "CsparseMatrix"), name = path))
}

get_umap_reduction <- function(seurat_obj) {
  # Detect the best available UMAP reduction.
  # Prefers "umap", then "wnn.umap" (multiome WNN), then any reduction containing "umap".
  reductions <- names(seurat_obj@reductions)
  if ("umap" %in% reductions) return("umap")
  if ("wnn.umap" %in% reductions) return("wnn.umap")
  # Imported UMAPs (Xumap_ of an h5ad) and umap.unintegrated come last: a UMAP computed on the integration is preferred
  umap_like <- reductions[grepl("umap", reductions, ignore.case = TRUE)]
  umap_like <- c(umap_like[!grepl("^X|unintegrated", umap_like)], umap_like[grepl("^X|unintegrated", umap_like)])
  if (length(umap_like) > 0) return(umap_like[1])
  return(NULL)
}

materializeIdentsAsColumn <- function(seurat_obj, column_name = "ClusterIdents", log_function = message) {
  # Copy active identities into a metadata column when they carry cluster names not stored in any existing column
  stopifnot(inherits(seurat_obj, "Seurat"), is.character(column_name), length(column_name) == 1)
  if (column_name %in% colnames(seurat_obj@meta.data)) return(seurat_obj)
  idents_chr <- as.character(Idents(seurat_obj))
  # Purely numeric identities are plain cluster numbers, already covered by seurat_clusters
  if (all(grepl("^[0-9]+$", idents_chr))) return(seurat_obj)
  # Skip if an existing column already holds exactly the same label for every cell
  already_stored <- vapply(seurat_obj@meta.data, function(col) identical(as.character(col), idents_chr), logical(1))
  if (any(already_stored)) {
    log_function(paste("Identities already stored in:", paste(names(already_stored)[already_stored], collapse = ", ")), "info")
    return(seurat_obj)
  }
  seurat_obj@meta.data[[column_name]] <- idents_chr
  log_function(paste0("Stored active identities in '", column_name, "' (", length(unique(idents_chr)), " clusters)"), "success")
  seurat_obj
}


# Order in which cluster labels are drawn and coloured: factor levels when the values are a factor, numeric order for
# cluster numbers ("2" before "10"), alphabetical otherwise. Seurat assigns its default colours in this order.
cluster_levels <- function(values) {
  if (is.factor(values)) return(levels(droplevels(values)))
  values <- unique(as.character(values[!is.na(values)]))
  numbers <- suppressWarnings(as.numeric(values))
  if (length(values) > 0 && !anyNA(numbers)) return(values[order(numbers)])
  return(sort(values))
}

generateInitialPlot <- function(seurat_obj, remove_axes = FALSE, remove_legend = FALSE, cluster_col = NULL) {
  # Clustering UMAP coloured by the active identities, with the stored cluster colours when they cover every identity
  # Args:
  #   seurat_obj: Seurat object
  #   remove_axes: Remove axes from plot
  #   remove_legend: Remove legend from plot
  #   cluster_col: kept for compatibility (the plot follows the active identities)
  # Returns:
  #   List with plot and seurat object, or NULL when the object has no UMAP-like reduction
  # Any UMAP-like reduction is used (an h5ad X_umap is imported as "Xumap_"); only "umap" was accepted before
  reduction <- if (!is.null(seurat_obj)) get_umap_reduction(seurat_obj) else NULL
  if (is.null(reduction)) return(NULL)
  plot <- DimPlot(seurat_obj, reduction = reduction, group.by = "ident", label = FALSE) + ggtitle("")
  # Stored colours applied by identity name, in the identity order, only when they cover every identity
  stored <- seurat_obj@misc$cluster_colors
  idents <- cluster_levels(Idents(seurat_obj))
  if (!is.null(stored) && length(idents) > 0 && all(idents %in% names(stored))) {
    message("Restoring cluster colors from Seurat object.")
    plot <- plot + scale_color_manual(values = unlist(stored)[idents], breaks = idents)
  }
  if (remove_axes) { plot <- plot + NoAxes() }
  if (remove_legend) { plot <- plot + NoLegend() }
  return(list(plot = plot, seurat_obj = seurat_obj))
}

############################## Logging Functions ##############################

createLogSystem <- function() {
  # Create a reactive log system for a module
  # Returns:
  #   List with log_value (reactiveVal) and add_log (function)
  
  log_value <- reactiveVal("")
  
  add_log <- function(message, type = "info") {
    timestamp <- format(Sys.time(), "%H:%M:%S")
    
    # Add color prefix based on type
    prefix <- switch(type,
                     "info" = "[INFO]",
                     "warning" = "[⚠️ WARN]",
                     "error" = "[❌ ERROR]",
                     "success" = "[✓ SUCCESS]",
                     "debug" = "[🔍 DEBUG]",
                     "[INFO]"
    )
    
    new_log <- paste0(timestamp, " ", prefix, " ", message)
    current_logs <- log_value()
    
    if (current_logs == "") {
      log_value(new_log)
    } else {
      log_value(paste(current_logs, new_log, sep = "\n"))
    }
  }
  
  clear_logs <- function() {
    log_value("")
  }
  
  return(list(
    log_value = log_value,
    add_log = add_log,
    clear_logs = clear_logs
  ))
}

logFileInfo <- function(file_name, file_path, log_function) {
  # Log basic file information
  # Args:
  #   file_name: Name of the uploaded file
  #   file_path: Path to the file
  #   log_function: Function to call for logging
  
  file_extension <- tolower(tools::file_ext(file_name))
  file_size_mb <- round(file.size(file_path) / 1024^2, 1)
  
  log_function(paste("File detected:", file_name), "info")
  log_function(paste("File extension:", file_extension), "info")
  log_function(paste("File size:", file_size_mb, "MB"), "info")
  
  return(file_extension)
}

inspectH5File <- function(h5_path, log_function) {
  # Inspect H5 file and log diagnostics without loading full data
  # Args:
  #   h5_path: Path to H5 file
  #   log_function: Function to call for logging
  # Returns:
  #   List with n_barcodes, assays, is_raw
  
  log_function("Inspecting H5 file structure...", "info")
  
  h5_info <- tryCatch({
    h5_conn <- hdf5r::H5File$new(h5_path, mode = "r")
    
    # Get barcode count
    n_barcodes <- NA
    if (h5_conn$exists("matrix/barcodes")) {
      n_barcodes <- h5_conn[["matrix/barcodes"]]$dims
    }
    
    # Get available assays
    assays <- character(0)
    if (h5_conn$exists("matrix/features")) {
      features <- h5_conn[["matrix/features"]]
      if ("feature_type" %in% names(features)) {
        assays <- unique(as.character(features[["feature_type"]][]))
      }
    }
    
    h5_conn$close()
    
    list(n_barcodes = n_barcodes, assays = assays, success = TRUE)
  }, error = function(e) {
    log_function(paste("Could not inspect H5 structure:", e$message), "warning")
    list(n_barcodes = NA, assays = character(0), success = FALSE)
  })
  
  # Log diagnostics
  if (!is.na(h5_info$n_barcodes)) {
    log_function(paste("Barcodes detected:", format(h5_info$n_barcodes, big.mark = ",")), "info")
    
    is_raw <- h5_info$n_barcodes > 500000
    h5_info$is_raw <- is_raw
    
    if (is_raw) {
      log_function("⚠️ WARNING: File contains >500k barcodes", "warning")
      log_function("This looks like a RAW file (raw_feature_bc_matrix.h5)", "warning")
      log_function("Recommendation: Use filtered_feature_bc_matrix.h5 for faster loading", "warning")
      log_function("Initial filtering will be applied to remove empty droplets", "info")
    } else if (h5_info$n_barcodes < 100000) {
      log_function("✓ File appears to be pre-filtered (filtered_feature_bc_matrix.h5)", "success")
    }
  } else {
    h5_info$is_raw <- FALSE
  }
  
  if (length(h5_info$assays) > 0) {
    log_function(paste("Available assays:", paste(h5_info$assays, collapse = ", ")), "info")
  }
  
  return(h5_info)
}

logSeuratObjectStats <- function(seurat_obj, log_function) {
  # Log comprehensive statistics about a Seurat object
  # Args:
  #   seurat_obj: Seurat object to analyze
  #   log_function: Function to call for logging
  
  log_function("=== LOADING COMPLETED ===", "success")
  log_function(paste("Final cells:", format(ncol(seurat_obj), big.mark = ",")), "success")
  log_function(paste("Final genes:", format(nrow(seurat_obj), big.mark = ",")), "success")
  log_function(paste("Available assays:", paste(names(seurat_obj@assays), collapse = ", ")), "info")
  
  # QC metrics
  if ("nFeature_RNA" %in% colnames(seurat_obj@meta.data)) {
    log_function(paste("Median nFeature_RNA:", round(median(seurat_obj$nFeature_RNA))), "info")
  }
  
  if ("nCount_RNA" %in% colnames(seurat_obj@meta.data)) {
    log_function(paste("Median nCount_RNA:", round(median(seurat_obj$nCount_RNA))), "info")
  }
  
  if ("percent.mt" %in% colnames(seurat_obj@meta.data)) {
    log_function(paste("Median percent.mt:", round(median(seurat_obj$percent.mt), 2), "%"), "info")
  }
}

renderLogsUI <- function(output_id, title = "Data Loading Logs") {
  # Create a standardized logs UI panel
  # Args:
  #   output_id: ID for the verbatimTextOutput
  #   title: Title for the logs panel
  # Returns:
  #   Shiny tags div with logs display
  
  tags$div(
    style = "margin-top: 20px; background-color: #f8f9fa; padding: 20px; 
           border-radius: 8px; border: 2px solid #dee2e6;",
    tags$h4(
      icon("terminal"), paste(" ", title), 
      style = "color: #495057; margin-top: 0; margin-bottom: 15px; font-weight: bold;"
    ),
    tags$pre(
      style = "background-color: #1e272e; color: #00ff00; padding: 15px; 
             border-radius: 6px; font-family: 'Courier New', monospace; 
             font-size: 11px; max-height: 400px; overflow-y: auto; 
             margin: 0; border-left: 4px solid #667eea; white-space: pre-wrap;",
      verbatimTextOutput(output_id)
    ),
    tags$div(
      style = "margin-top: 10px; padding: 10px; background-color: #fff3cd; 
             border-radius: 5px; border-left: 3px solid #ffc107;",
      icon("info-circle"), tags$strong(" Tip: "),
      "These logs help diagnose loading issues. If you see warnings about RAW files, 
      consider using filtered_feature_bc_matrix.h5 for faster loading."
    )
  )
}


inspectH5ADFile <- function(h5ad_path, log_function = message) {
  # Inspect H5AD (AnnData) file structure and log diagnostics without loading
  # Args:
  #   h5ad_path: Path to .h5ad file
  #   log_function: Logging function
  # Returns:
  #   List with structural metadata
  log_function("Inspecting H5AD file structure...", "info")
  result <- list(
    n_cells = NA, n_genes = NA,
    has_raw = FALSE, has_layers_counts = FALSE,
    obsm_keys = character(0), obs_columns = character(0),
    encoding_version = NA_character_, success = FALSE
  )
  tryCatch({
    h5 <- hdf5r::H5File$new(h5ad_path, mode = "r")
    on.exit(try(h5$close_all(), silent = TRUE), add = TRUE)
    # Encoding version (anndata >= 0.8)
    if (h5$attr_exists("encoding-version")) {
      result$encoding_version <- as.character(hdf5r::h5attr(h5, "encoding-version"))
    }
    # X dimensions: dataset (dense) or group (sparse with shape attr)
    if (h5$exists("X")) {
      x_obj <- h5[["X"]]
      if (inherits(x_obj, "H5D")) {
        dims <- x_obj$dims
        result$n_cells <- dims[1]; result$n_genes <- dims[2]
      } else if (inherits(x_obj, "H5Group") && x_obj$attr_exists("shape")) {
        shape <- hdf5r::h5attr(x_obj, "shape")
        result$n_cells <- shape[1]; result$n_genes <- shape[2]
      }
    }
    # Raw counts presence
    result$has_raw <- h5$exists("raw") || h5$exists("raw.X")
    result$has_layers_counts <- h5$exists("layers/counts") ||
      h5$exists("layers/raw_counts") ||
      h5$exists("layers/raw")
    # Embeddings
    if (h5$exists("obsm")) result$obsm_keys <- names(h5[["obsm"]])
    # Metadata columns
    if (h5$exists("obs")) result$obs_columns <- names(h5[["obs"]])
    result$success <- TRUE
  }, error = function(e) {
    log_function(paste("H5AD inspection failed:", conditionMessage(e)[1]), "warning")
  })
  # Log findings
  if (result$success) {
    if (!is.na(result$encoding_version) && nzchar(result$encoding_version)) {
      log_function(paste("AnnData encoding version:", result$encoding_version), "info")
    }
    if (!is.na(result$n_cells)) {
      log_function(paste("Dimensions:", format(result$n_cells, big.mark = ","), "cells x",
                         format(result$n_genes, big.mark = ","), "genes"), "info")
    }
    log_function(paste("raw slot present:", result$has_raw), "info")
    log_function(paste("layers/counts present:", result$has_layers_counts), "info")
    if (length(result$obsm_keys) > 0) {
      log_function(paste("Embeddings (obsm):", paste(result$obsm_keys, collapse = ", ")), "info")
    }
    if (length(result$obs_columns) > 0) {
      n_show <- min(10, length(result$obs_columns))
      cols_show <- paste(result$obs_columns[seq_len(n_show)], collapse = ", ")
      if (length(result$obs_columns) > n_show) {
        cols_show <- paste0(cols_show, ", ... (+", length(result$obs_columns) - n_show, " more)")
      }
      log_function(paste("Metadata columns:", cols_show), "info")
    }
    if (!result$has_raw && !result$has_layers_counts) {
      log_function("⚠️ No raw counts detected - X will be used as counts", "warning")
      log_function("If X is normalized, downstream NormalizeData would corrupt the data", "warning")
    }
  }
  return(result)
}

cleanH5ADFactors <- function(seurat_obj, log_function = message) {
  # Apply droplevels() on all factor columns in meta.data (CellChat compatibility, rule #5)
  # Args:
  #   seurat_obj: Seurat object
  #   log_function: Logging function
  # Returns:
  #   Seurat object with cleaned factor levels
  factor_cols <- vapply(seurat_obj@meta.data, is.factor, logical(1))
  if (any(factor_cols)) {
    n_factors <- sum(factor_cols)
    log_function(paste("Cleaning", n_factors, "factor column(s) with droplevels()"), "info")
    for (col_name in names(seurat_obj@meta.data)[factor_cols]) {
      seurat_obj@meta.data[[col_name]] <- droplevels(seurat_obj@meta.data[[col_name]])
    }
  }
  return(seurat_obj)
}

loadFromH5AD <- function(h5ad_path, dataset_type = "snRNA",
                         mt_pattern = "^MT-|^mt-|^Mt-",
                         log_function = message) {
  # Load Seurat object from H5AD (AnnData) file via schard
  # Handles Ensembl ID → gene symbol remapping before Seurat object creation
  # Args:
  #   h5ad_path: Path to .h5ad file
  #   dataset_type: "snRNA" or "multiome" (informational only)
  #   mt_pattern: Mitochondrial gene regex (only used if percent.mt absent in obs)
  #   log_function: Logging function
  # Returns:
  #   Seurat object with gene symbols, counts, embeddings, and metadata
  if (!requireNamespace("schard", quietly = TRUE)) {
    stop("Package 'schard' is required to read .h5ad files. ",
         "Install via: remotes::install_github('cellgeni/schard')")
  }
  # ── Step 1: Ensembl ID -> gene symbol map from var and raw/var ──
  # Built by name, not by position: CELLxGENE files name the index of var after its column (attribute "_index", e.g. "feature_id"),
  # and Scanpy files keep all genes in raw/var while var holds the variable genes only. Both layouts kept the Ensembl IDs
  # (percent.mt = 0 for every cell, genes not found by their symbol)
  symbol_map <- NULL
  ensembl_pattern <- "^ENS[A-Z]*G[0-9]+"
  read_h5_column <- function(group, name) {
    obj <- group[[name]]
    if (inherits(obj, "H5Group") && obj$exists("categories") && obj$exists("codes")) obj[["categories"]]$read()[obj[["codes"]]$read() + 1L] else obj$read()
  }
  tryCatch({
    h5 <- hdf5r::H5File$new(h5ad_path, mode = "r")
    on.exit(try(h5$close_all(), silent = TRUE), add = TRUE)
    for (grp in c("raw/var", "var")) {
      if (!h5$exists(grp)) next
      var_group <- h5[[grp]]; var_cols <- names(var_group)
      index_name <- tryCatch(as.character(hdf5r::h5attr(var_group, "_index")), error = function(e) "_index")
      if (!index_name %in% var_cols) index_name <- if ("_index" %in% var_cols) "_index" else NA_character_
      if (is.na(index_name)) next
      var_index <- as.character(read_h5_column(var_group, index_name))
      if (mean(grepl(ensembl_pattern, var_index)) <= 0.5) next
      symbol_candidates <- c("feature_name", "gene_short_name", "gene_symbols", "gene_symbol", "gene_name", "symbol", "name")
      for (cand in symbol_candidates) {
        col_name <- var_cols[tolower(var_cols) == tolower(cand) & var_cols != index_name][1]
        if (is.na(col_name)) next
        values <- as.character(read_h5_column(var_group, col_name))
        if (length(values) == length(var_index) && mean(grepl(ensembl_pattern, values)) < 0.5 && mean(!is.na(values) & nzchar(values)) > 0.9) {
          bad <- is.na(values) | values == ""; values[bad] <- var_index[bad]
          m <- stats::setNames(values, var_index)
          symbol_map <- if (is.null(symbol_map)) m else c(symbol_map, m[setdiff(names(m), names(symbol_map))])
          log_function(sprintf("Gene symbols found in %s/%s (%d genes)", grp, col_name, length(values)), "info")
          break
        }
      }
    }
    if (is.null(symbol_map)) log_function("Gene names kept as in the file (no Ensembl index with a symbol column)", "info")
  }, error = function(e) {
    log_function(paste("Var pre-read failed:", conditionMessage(e)[1]), "warning")
  })
  # ── Step 2: Load via schard ──
  log_function("Reading H5AD via schard (this may take a while for large files)...", "info")
  seuratObj <- tryCatch({
    schard::h5ad2seurat(h5ad_path, use.raw = TRUE)
  }, error = function(e) {
    log_function(paste("schard with use.raw=TRUE failed:", conditionMessage(e)[1]), "warning")
    log_function("Falling back to use.raw=FALSE (X matrix as counts)", "info")
    tryCatch({
      schard::h5ad2seurat(h5ad_path, use.raw = FALSE)
    }, error = function(e2) {
      stop(paste("schard could not parse H5AD:", conditionMessage(e2)[1]))
    })
  })
  if (!inherits(seuratObj, "Seurat")) {
    stop("schard returned a non-Seurat object")
  }
  # ── Step 3: Apply gene symbol remapping if detected ──
  gene_symbols <- NULL
  if (!is.null(symbol_map) && mean(grepl(ensembl_pattern, rownames(seuratObj))) > 0.5) {
    mapped <- unname(symbol_map[rownames(seuratObj)]); miss <- is.na(mapped); mapped[miss] <- rownames(seuratObj)[miss]
    gene_symbols <- make.unique(mapped)
    log_function(sprintf("Ensembl IDs mapped to symbols: %d of %d genes", sum(!miss), length(mapped)), "info")
  }
  if (!is.null(gene_symbols) && length(gene_symbols) == nrow(seuratObj)) {
    log_function("Applying Ensembl → gene symbol remapping...", "info")
    # Extract counts, rename, rebuild — one shot, before Seurat caches anything
    assay_name <- names(seuratObj@assays)[1]
    assay_obj <- seuratObj[[assay_name]]
    if (inherits(assay_obj, "Assay")) {
      # v4 Assay: direct Dimnames access on sparse matrices
      if (length(assay_obj@counts) > 0) assay_obj@counts@Dimnames[[1]] <- gene_symbols
      if (length(assay_obj@data) > 0) assay_obj@data@Dimnames[[1]] <- gene_symbols
      if (nrow(assay_obj@meta.features) > 0) rownames(assay_obj@meta.features) <- gene_symbols
    } else if (inherits(assay_obj, "Assay5")) {
      # v5 Assay5: rename each layer + features metadata
      for (ln in names(assay_obj@layers)) {
        assay_obj@layers[[ln]]@Dimnames[[1]] <- gene_symbols
      }
      if (nrow(assay_obj@meta.data) > 0) rownames(assay_obj@meta.data) <- gene_symbols
    }
    seuratObj[[assay_name]] <- assay_obj
    # Verify
    actual_genes <- head(rownames(seuratObj), 5)
    if (any(grepl("^ENS[A-Z]*G[0-9]+", actual_genes))) {
      log_function("⚠️ Remapping may not have persisted — Ensembl IDs still detected", "warning")
    } else {
      log_function(paste0("✓ Remapped → gene symbols (", paste(actual_genes, collapse = ", "), ")"), "success")
    }
  } else if (!is.null(gene_symbols)) {
    log_function(paste("Gene count mismatch: mapping has", length(gene_symbols),
                       "but object has", nrow(seuratObj), "— skipping remap"), "warning")
  }
  # ── Step 4: Verify counts ──
  assay_name <- names(seuratObj@assays)[1]
  counts_layer <- tryCatch(LayerData(seuratObj, assay = assay_name, layer = "counts"), error = function(e) NULL)
  if (is.null(counts_layer) || length(counts_layer) == 0) {
    stop("No counts matrix found in H5AD - cannot proceed")
  }
  is_integer_like <- is_integer_matrix(counts_layer)
  counts_from_layer <- FALSE
  # Scanpy layout: X holds normalized values and the raw counts are in a layer. schard reads X as counts, so the layer
  # replaces them (UMI totals, percent.mt and pseudobulk were computed from normalized values); X is kept as the data layer
  if (!is_integer_like) {
    raw_layer <- tryCatch(read_h5ad_counts_layer(h5ad_path, nrow(counts_layer), ncol(counts_layer)), error = function(e) {
      log_function(paste("Counts layer could not be read:", conditionMessage(e)[1]), "warning")
      NULL
    })
    layer_ok <- !is.null(raw_layer) && all(dim(raw_layer$matrix) == dim(counts_layer))
    if (!is.null(raw_layer) && !layer_ok) {
      # A counts layer of another size cannot be matched to X: X stays as counts, and the user is told (not only the log)
      msg <- sprintf("The counts layer (%s, %d genes x %d cells) does not match X (%d genes x %d cells) and was ignored: the normalized X values are used as counts, so UMI totals, mitochondrial percentages and pseudobulk tests will be wrong.",
                     raw_layer$name, nrow(raw_layer$matrix), ncol(raw_layer$matrix), nrow(counts_layer), ncol(counts_layer))
      log_function(msg, "warning")
      seuratObj@misc$load_warnings <- c(seuratObj@misc$load_warnings, msg)
    }
    if (layer_ok) {
      layer_values <- if (inherits(raw_layer$matrix, "dgCMatrix")) raw_layer$matrix@x else as.vector(raw_layer$matrix)
      if (any(!is.finite(layer_values)) || any(layer_values < 0)) {
        layer_ok <- FALSE
        msg <- paste0("The counts layer (", raw_layer$name, ") holds negative or missing values and was ignored: the normalized X values are used as counts.")
        log_function(msg, "warning")
        seuratObj@misc$load_warnings <- c(seuratObj@misc$load_warnings, msg)
      } else if (!is_integer_matrix(raw_layer$matrix)) {
        # Non-integer counts are legitimate (ambient RNA correction by SoupX or CellBender): used, with a warning
        msg <- paste0("The counts layer (", raw_layer$name, ") holds non-integer values (for example after ambient RNA correction): it is used as counts, but the pseudobulk test needs integer counts.")
        log_function(msg, "warning")
        seuratObj@misc$load_warnings <- c(seuratObj@misc$load_warnings, msg)
      }
    }
    if (layer_ok) {
      raw_counts <- raw_layer$matrix
      dimnames(raw_counts) <- dimnames(counts_layer)
      LayerData(seuratObj, assay = assay_name, layer = "data") <- counts_layer
      LayerData(seuratObj, assay = assay_name, layer = "counts") <- raw_counts
      seuratObj[[paste0("nCount_", assay_name)]] <- Matrix::colSums(raw_counts)
      seuratObj[[paste0("nFeature_", assay_name)]] <- Matrix::colSums(raw_counts > 0)
      # percent.mt computed from X values is replaced by the value from the raw counts
      seuratObj@meta.data$percent.mt <- NULL
      log_function(paste0("✓ Raw counts read from ", raw_layer$name, " (X kept as the normalized data layer)"), "success")
      is_integer_like <- TRUE
      counts_from_layer <- TRUE
    }
  }
  if (!is_integer_like && !isTRUE(counts_from_layer)) {
    log_function("⚠️ counts matrix contains non-integer values", "warning")
    log_function("This H5AD likely stores normalized data - downstream QC may produce wrong results", "warning")
    # Without a usable counts layer the user is told in the interface, not only in the module log
    if (length(seuratObj@misc$load_warnings) == 0) {
      seuratObj@misc$load_warnings <- "X holds non-integer (normalized) values and the file has no usable counts layer: they are used as counts, so UMI totals, mitochondrial percentages and pseudobulk tests will be wrong."
    }
  } else if (isTRUE(counts_from_layer)) {
    log_function("✓ Counts taken from the counts layer", "success")
  } else {
    log_function("✓ Counts matrix appears integer-valued", "success")
    # X holds raw counts and no normalized values exist: the data layer was a copy of the counts, so DE, log2FC (Inf) and
    # plots ran on raw counts. Log-normalized here, as the RDS and SingleCellExperiment loaders do, and the user is told
    seuratObj <- NormalizeData(seuratObj, assay = assay_name, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    msg <- "X holds raw counts: they were log-normalized at load (LogNormalize, scale factor 10,000)."
    log_function(paste("✓", msg), "success")
    seuratObj@misc$load_warnings <- c(seuratObj@misc$load_warnings, msg)
  }
  # ── Step 5: Metadata ──
  seuratObj@project.name <- tools::file_path_sans_ext(basename(h5ad_path))
  if (!"percent.mt" %in% colnames(seuratObj@meta.data)) {
    log_function("Computing percent.mt (not present in metadata)...", "info")
    seuratObj[["percent.mt"]] <- PercentageFeatureSet(seuratObj, pattern = mt_pattern)
  } else {
    log_function("✓ percent.mt already present in metadata", "info")
  }
  seuratObj <- cleanH5ADFactors(seuratObj, log_function)
  # ── Step 6: Auto-detect clustering column ──
  cluster_candidates <- c("leiden", "louvain", "cell_type", "celltype", "CellType",
                          "cell_type_ontology_term_id", "cluster", "clusters",
                          "seurat_clusters", "annotation", "cell_annotation",
                          "author_cell_type")
  found_cluster_col <- NULL
  for (cand in cluster_candidates) {
    if (cand %in% colnames(seuratObj@meta.data)) {
      found_cluster_col <- cand
      break
    }
  }
  if (!is.null(found_cluster_col)) {
    log_function(paste("Setting active identity from column:", found_cluster_col), "info")
    Idents(seuratObj) <- found_cluster_col
    n_clusters <- length(levels(Idents(seuratObj)))
    log_function(paste("Found", n_clusters, "clusters"), "success")
  } else {
    log_function("No standard clustering column found in metadata - Idents unchanged", "warning")
    log_function(paste("Available columns:", paste(colnames(seuratObj@meta.data), collapse = ", ")), "info")
  }
  # ── Step 7: Log results ──
  log_function(paste("Cells loaded:", format(ncol(seuratObj), big.mark = ",")), "success")
  log_function(paste("Genes loaded:", format(nrow(seuratObj), big.mark = ",")), "success")
  if (length(seuratObj@reductions) > 0) {
    log_function(paste("Imported reductions:", paste(names(seuratObj@reductions), collapse = ", ")), "info")
  }
  meta_cols <- colnames(seuratObj@meta.data)
  if (length(meta_cols) > 0) {
    n_show <- min(15, length(meta_cols))
    cols_show <- paste(meta_cols[seq_len(n_show)], collapse = ", ")
    if (length(meta_cols) > n_show) cols_show <- paste0(cols_show, ", ...")
    log_function(paste("Metadata columns:", cols_show), "info")
  }
  return(seuratObj)
}

slimSeuratObject <- function(seurat_obj, keep_counts = TRUE, keep_scale_data = FALSE, level = "slim", log_function = message) {
  # Reduce the memory footprint of a Seurat object, at two levels:
  #   "slim" (safe): removes the scale.data layer of the RNA assay only. Nothing is lost: RNA scale.data is only used
  #     by PCA and the application runs ScaleData before every PCA on RNA. Other assays are left untouched, because
  #     their scale.data may be needed to re-run PCA (SCT residuals, integrated values)
  #   "aggressive": also removes every assay other than RNA and the default assay (SCT, integrated, ADT...).
  #     Batch-corrected (integrated) and SCT values are lost: re-running PCA or clustering then uses uncorrected RNA data
  # Counts, normalized data, reductions, graphs, metadata and identities are always kept
  # Layers are removed one by one with LayerData<- so that the result does not depend on the DietSeurat() version
  # Args:
  #   seurat_obj: Seurat object
  #   keep_counts: Keep RNA counts layers (needed for DEG, pseudobulk, CellChat)
  #   keep_scale_data: Keep the RNA scale.data layer
  #   level: "slim" (safe) or "aggressive"; any other value (e.g. "full") returns the object unchanged
  #   log_function: Logging function
  # Returns:
  #   Slimmed Seurat object
  if (!isTRUE(level %in% c("slim", "aggressive"))) return(seurat_obj)
  mem_before <- as.numeric(object.size(seurat_obj)) / 1024^2
  default_assay <- DefaultAssay(seurat_obj)
  if (level == "aggressive") {
    assays_to_keep <- intersect(unique(c("RNA", default_assay)), names(seurat_obj@assays))
    dropped_assays <- setdiff(names(seurat_obj@assays), assays_to_keep)
    # Dropping SCT must never leave RNA without normalized data (SCT-normalized objects reloaded with RNA as default)
    if (length(dropped_assays) > 0 && "RNA" %in% assays_to_keep && inherits(seurat_obj[["RNA"]], "Assay5") &&
        !any(grepl("^data(\\.|$)", Layers(seurat_obj[["RNA"]])))) {
      log_function("RNA assay has no normalized data: running LogNormalize before dropping the other assays", "warning")
      seurat_obj <- NormalizeData(seurat_obj, assay = "RNA", verbose = FALSE)
    }
    for (assay in dropped_assays) seurat_obj[[assay]] <- NULL
    if (length(dropped_assays) > 0) {
      log_function(paste("Dropped assays:", paste(dropped_assays, collapse = ", "),
                         "- batch-corrected / SCT values are no longer available for re-running PCA or clustering"), "warning")
    }
  }
  # RNA layers to keep, split layers included (counts.dataset1, data.dataset1...)
  if ("RNA" %in% names(seurat_obj@assays) && inherits(seurat_obj[["RNA"]], "Assay5")) {
    keep_bases <- c("data", if (keep_counts) "counts", if (keep_scale_data) "scale.data")
    keep_regex <- paste0("^(", paste(gsub(".", "\\.", keep_bases, fixed = TRUE), collapse = "|"), ")(\\.|$)")
    layers <- Layers(seurat_obj[["RNA"]])
    layers_rm <- layers[!grepl(keep_regex, layers)]
    # Never remove the only expression values left (counts of an object that is not normalized yet)
    if (!any(grepl("^data(\\.|$)", layers))) layers_rm <- layers_rm[!grepl("^counts(\\.|$)", layers_rm)]
    for (lyr in layers_rm) LayerData(seurat_obj, assay = "RNA", layer = lyr) <- NULL
    if (length(layers_rm) > 0) log_function(paste("Dropped RNA layers:", paste(layers_rm, collapse = ", ")), "info")
  }
  DefaultAssay(seurat_obj) <- if (default_assay %in% names(seurat_obj@assays)) default_assay else names(seurat_obj@assays)[1]
  invisible(gc())
  mem_after <- as.numeric(object.size(seurat_obj)) / 1024^2
  log_function(paste0("Memory optimization (", level, "): ", round(mem_before), " MB → ", round(mem_after),
                      " MB (saved ", round(mem_before - mem_after), " MB)"), "success")
  seurat_obj
}
logMemoryUsage <- function(log_function = message, seurat_obj = NULL, label = NULL) {
  # Log memory usage — works in Docker, local Linux, macOS, Windows
  # Uses only base R: gc(), file.exists(), readLines(), object.size()
  # Args:
  #   log_function: Logging function (e.g. log_system$add_log)
  #   seurat_obj: Optional Seurat object to measure
  #   label: Optional label for the object
  log_function("--- Memory Usage ---", "info")
  # R heap via gc() — works everywhere
  tryCatch({
    gc_result <- gc(verbose = FALSE, reset = FALSE)
    r_heap_mb <- round(sum(gc_result[, 2]), 1)
    log_function(paste0("R heap: ", format(r_heap_mb, big.mark = ","), " MB"), "info")
  }, error = function(e) NULL)
  # System RAM via /proc/meminfo — works on Linux (Docker + local Ubuntu)
  # Silently skipped on macOS/Windows
  tryCatch({
    if (file.exists("/proc/meminfo")) {
      meminfo <- readLines("/proc/meminfo", warn = FALSE)
      total_kb <- as.numeric(gsub("[^0-9]", "", grep("^MemTotal:", meminfo, value = TRUE)))
      avail_kb <- as.numeric(gsub("[^0-9]", "", grep("^MemAvailable:", meminfo, value = TRUE)))
      used_gb <- round((total_kb - avail_kb) / 1024^2, 1)
      total_gb <- round(total_kb / 1024^2, 1)
      avail_gb <- round(avail_kb / 1024^2, 1)
      pct <- round(100 * (total_kb - avail_kb) / total_kb, 0)
      log_function(paste0("System RAM: ", used_gb, " / ", total_gb, " GB (",
                          pct, "% used, ", avail_gb, " GB free)"), "info")
      if (pct > 85) {
        log_function("⚠️ RAM usage is high — consider enabling memory optimization", "warning")
      }
    }
  }, error = function(e) NULL)
  # Seurat object size via object.size() — works everywhere
  if (!is.null(seurat_obj) && inherits(seurat_obj, "Seurat")) {
    obj_mb <- round(as.numeric(object.size(seurat_obj)) / 1024^2, 1)
    obj_label <- if (!is.null(label)) label else "Seurat object"
    n_assays <- length(names(seurat_obj@assays))
    assay_names <- paste(names(seurat_obj@assays), collapse = ", ")
    n_layers <- sum(vapply(names(seurat_obj@assays), function(a) {
      assay <- seurat_obj[[a]]
      if (inherits(assay, "Assay5")) {
        length(names(assay@layers))
      } else {
        # Seurat v4 Assay: count non-empty slots as layers
        sum(c(length(assay@counts) > 0, length(assay@data) > 0, length(assay@scale.data) > 0))
      }
    }, integer(1)))
    
    log_function(paste0(obj_label, ": ~", format(obj_mb, big.mark = ","), " MB (",
                        n_assays, " assay(s): ", assay_names, ", ",
                        n_layers, " layer(s) total)"), "info")
  }
  log_function("--------------------", "info")
}


remapEnsemblToSymbols <- function(seurat_obj, h5ad_path, log_function = message) {
  # Detect Ensembl IDs as rownames and remap to gene symbols from h5ad var metadata
  # Common in public datasets (CELLxGENE, HCA, GEO)
  # Args:
  #   seurat_obj: Seurat object with potential Ensembl ID rownames
  #   h5ad_path: Path to original h5ad file (to read var columns)
  #   log_function: Logging function
  # Returns:
  #   Seurat object with gene symbols as rownames (if mapping found)
  current_genes <- rownames(seurat_obj)
  # Detect Ensembl IDs: ENSG (human), ENSMUSG (mouse), ENSRNOG (rat)
  ensembl_pattern <- "^ENS[A-Z]*G[0-9]+"
  pct_ensembl <- mean(grepl(ensembl_pattern, current_genes))
  if (pct_ensembl < 0.5) {
    log_function("Gene names appear to be symbols (not Ensembl IDs) — no remapping needed", "info")
    return(seurat_obj)
  }
  log_function(paste0("Detected Ensembl IDs as gene names (", round(pct_ensembl * 100), "%)"), "info")
  log_function("Searching for gene symbol column in H5AD var metadata...", "info")
  # Read var columns from h5ad to find gene symbols
  symbol_col <- NULL
  symbol_values <- NULL
  var_cols <- character(0)
  tryCatch({
    h5 <- hdf5r::H5File$new(h5ad_path, mode = "r")
    on.exit(try(h5$close_all(), silent = TRUE), add = TRUE)
    if (!h5$exists("var")) {
      log_function("No var group found in H5AD — cannot remap", "warning")
      return(seurat_obj)
    }
    var_group <- h5[["var"]]
    var_cols <- names(var_group)
    # Priority order for gene symbol columns (most common naming conventions)
    symbol_candidates <- c("feature_name", "gene_short_name", "gene_symbols",
                           "gene_symbol", "gene_name", "symbol", "name",
                           "gene_ids", "_index", "index")
    var_cols_lower <- tolower(var_cols)
    for (cand in symbol_candidates) {
      match_idx <- which(var_cols_lower == tolower(cand))
      if (length(match_idx) > 0) {
        col_name <- var_cols[match_idx[1]]
        col_obj <- var_group[[col_name]]
        # h5ad categorical columns are stored as groups with codes + categories
        if (inherits(col_obj, "H5Group")) {
          if (col_obj$exists("categories") && col_obj$exists("codes")) {
            categories <- col_obj[["categories"]]$read()
            codes <- col_obj[["codes"]]$read()
            values <- categories[codes + 1L]
          } else {
            next
          }
        } else {
          values <- col_obj$read()
        }
        # Check if this column looks like symbols (not Ensembl IDs themselves)
        if (mean(grepl(ensembl_pattern, values)) < 0.5 && mean(nchar(values) > 0) > 0.9) {
          symbol_col <- col_name
          symbol_values <- values
          break
        }
      }
    }
  }, error = function(e) {
    log_function(paste("Error reading var metadata:", conditionMessage(e)[1]), "warning")
  })
  if (is.null(symbol_col) || is.null(symbol_values)) {
    log_function("No gene symbol column found in var metadata — keeping Ensembl IDs", "warning")
    if (length(var_cols) > 0) {
      log_function(paste("Available var columns:", paste(var_cols, collapse = ", ")), "info")
    }
    return(seurat_obj)
  }
  log_function(paste("Found gene symbol column:", symbol_col), "info")
  if (length(symbol_values) != length(current_genes)) {
    log_function(paste("Length mismatch: var has", length(symbol_values),
                       "entries but object has", length(current_genes), "genes"), "warning")
    return(seurat_obj)
  }
  # Handle NA/empty symbols: fall back to Ensembl ID
  bad_idx <- is.na(symbol_values) | symbol_values == ""
  symbol_values[bad_idx] <- current_genes[bad_idx]
  # Handle duplicate symbols
  n_dupes <- sum(duplicated(symbol_values))
  if (n_dupes > 0) {
    log_function(paste("Resolving", n_dupes, "duplicate gene symbols with make.unique()"), "info")
    symbol_values <- make.unique(symbol_values)
  }
  # Apply renaming at the matrix level for each assay (handles both v4 Assay and v5 Assay5)
  for (assay_name in names(seurat_obj@assays)) {
    tryCatch({
      assay_obj <- seurat_obj[[assay_name]]
      if (inherits(assay_obj, "Assay5")) {
        # Seurat v5: rename rownames in each layer + feature metadata
        for (layer_name in names(assay_obj@layers)) {
          rownames(assay_obj@layers[[layer_name]]) <- symbol_values
        }
        if (nrow(assay_obj@meta.data) > 0) {
          rownames(assay_obj@meta.data) <- symbol_values
        }
        # Update cells (features are stored in @features if it exists)
        if (!is.null(assay_obj@features)) {
          rownames(assay_obj@features) <- symbol_values
        }
      } else {
        # Seurat v4: rename rownames in @counts, @data, @scale.data
        if (length(assay_obj@counts) > 0) {
          rownames(assay_obj@counts) <- symbol_values
        }
        if (length(assay_obj@data) > 0) {
          rownames(assay_obj@data) <- symbol_values
        }
        if (length(assay_obj@scale.data) > 0) {
          # scale.data may have fewer genes (only variable features)
          old_scaled_genes <- rownames(assay_obj@scale.data)
          new_scaled_genes <- symbol_values[match(old_scaled_genes, current_genes)]
          rownames(assay_obj@scale.data) <- new_scaled_genes
        }
      }
      seurat_obj[[assay_name]] <- assay_obj
    }, error = function(e) {
      log_function(paste("Could not rename features in assay", assay_name, ":",
                         conditionMessage(e)[1]), "warning")
    })
  }
  log_function(paste0("✓ Remapped ", length(current_genes), " Ensembl IDs → gene symbols"), "success")
  log_function(paste("Examples:", paste(head(symbol_values, 5), collapse = ", ")), "info")
  return(seurat_obj)
}

