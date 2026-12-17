# download_functions.R

generateFileName <- function(object_name = "Dataset", plot_name = NULL, file_type = "pdf", max_bytes = 120) {
  # Generate a standardized, length-capped file name for downloads
  # Args:
  #   object_name: Name of the dataset/object
  #   plot_name: Name of the plot or table (optional; may contain a gene list)
  #   file_type: File extension (pdf, png, tiff, csv, rds, etc.)
  #   max_bytes: Maximum length of the full name. Names built from long gene lists exceeded the 255-byte limit
  #              of Linux/macOS file systems (143 on eCryptfs home folders) and the browser dropped the download
  # Returns:
  #   "<object>_<plot>_<YYYYmmdd_HHMMSS>.<ext>"; when too long, the plot part is cut at the last "_" that fits and ends with "_etc"
  # Accents transliterated first (é -> e) when the platform can; perl = TRUE keeps [A-Za-z] ASCII-only whatever the locale,
  # so one character = one byte below
  clean <- function(x) {
    ascii <- suppressWarnings(iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT", sub = "_"))
    if (!is.na(ascii)) x <- ascii
    gsub("_+", "_", gsub("[^A-Za-z0-9_-]", "_", x, perl = TRUE))
  }
  first_or <- function(x, default) if (length(x) == 0 || is.na(x[1]) || !nzchar(trimws(x[1]))) default else as.character(x[1])
  clean_object_name <- substr(clean(first_or(object_name, "Dataset")), 1, 40)
  clean_plot_name <- clean(first_or(plot_name, ""))
  clean_ext <- tolower(gsub("[^A-Za-z0-9]", "", first_or(file_type, "pdf"), perl = TRUE))
  if (!nzchar(clean_ext)) clean_ext <- "pdf"
  base_name <- gsub("_+", "_", if (nzchar(clean_plot_name)) paste(clean_object_name, clean_plot_name, sep = "_") else clean_object_name)
  # Timestamp and extension are always kept whole; only the object/plot part is shortened
  suffix <- paste0("_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".", clean_ext)
  room <- max_bytes - nchar(suffix)
  if (nchar(base_name) > room) {
    cut_name <- substr(base_name, 1, room - 4)
    last_sep <- max(gregexpr("_", cut_name, fixed = TRUE)[[1]])
    # Cut on a gene boundary when the separator lies after the object name, so no gene name is left half-written
    if (last_sep > nchar(clean_object_name) + 1) cut_name <- substr(cut_name, 1, last_sep - 1)
    base_name <- paste0(sub("_+$", "", cut_name), "_etc")
  }
  paste0(base_name, suffix)
}


# Resolution of a raster export read from a user field. A negative value makes the PNG device crash R (segfault, every
# session lost) and 0 writes an empty file, so anything outside min_dpi-max_dpi stops the download with a message.
checked_export_dpi <- function(dpi, min_dpi = 72, max_dpi = 1200, notify = FALSE) {
  # notify = TRUE also shows the message in the interface: called directly in a downloadHandler content function,
  # the error only reached the R console and the browser cancelled the download without any message
  value <- suppressWarnings(as.numeric(dpi))
  if (length(value) == 0 || is.na(value[1]) || !is.finite(value[1]) || value[1] < min_dpi || value[1] > max_dpi) {
    shown <- if (length(dpi) == 0 || is.na(dpi[1]) || !nzchar(as.character(dpi[1]))) "empty" else as.character(dpi[1])
    msg <- sprintf("Resolution must be between %d and %d dpi (value entered: %s)", min_dpi, max_dpi, shown)
    if (isTRUE(notify) && !is.null(shiny::getDefaultReactiveDomain())) shiny::showNotification(msg, type = "error", duration = 8)
    stop(msg, call. = FALSE)
  }
  return(value[1])
}

# Raster exports larger than max_px on one side fail in the graphics device (ragg refuses 50,000 px and may crash R):
# the download stops with the pixel size and what to reduce
check_export_pixels <- function(width_in, height_in, dpi, max_px = 50000) {
  px <- c(width_in, height_in) * dpi
  if (any(!is.finite(px)) || any(px <= 0)) stop("Invalid export size", call. = FALSE)
  if (max(px) > max_px) {
    stop(sprintf("Export too large: %d x %d pixels (limit %d per side). Lower the resolution or plot fewer genes, or export as PDF/SVG.",
                 round(px[1]), round(px[2]), max_px), call. = FALSE)
  }
  return(invisible(TRUE))
}

summarizeGenesForFileName <- function(genes, max_genes = 4) {
  # Short gene label for download file names: the first genes, then the number of the others
  # Args:
  #   genes: Character vector of gene names (e.g. the output of parse_gene_tokens)
  #   max_genes: Number of gene names written in full
  # Returns:
  #   "Myod1_Myog_Pax7_Des_plus55genes", "Myod1_Myog", or "nogenes"
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 0) return("nogenes")
  if (length(genes) <= max_genes) return(paste(genes, collapse = "_"))
  paste0(paste(genes[seq_len(max_genes)], collapse = "_"), "_plus", length(genes) - max_genes, "genes")
}

downloadPlot <- function(plot_object, object_name, plot_name, file_type = "pdf", 
                         width = 10, height = 8, dpi = 300) {
  # Download plot with specified parameters
  # Args:
  #   plot_object: ggplot or other plot object
  #   object_name: Name of the dataset
  #   plot_name: Name of the plot
  #   file_type: "pdf", "png", "tiff", "jpeg", "svg"
  #   width: Plot width in inches
  #   height: Plot height in inches
  #   dpi: DPI for raster files (PNG, TIFF, JPEG)
  # Returns:
  #   List with filename and content function
  
  if (is.null(plot_object)) stop("plot_object is NULL")
  
  tryCatch({
    # Generate file name
    filename <- generateFileName(object_name, plot_name, file_type)
    
    # Map file extensions to proper ggsave device names
    device_mapping <- list(
      "pdf" = "pdf",
      "png" = "png", 
      "tiff" = "tiff",
      "tif" = "tiff",    # Handle both extensions
      "jpeg" = "jpeg",
      "jpg" = "jpeg",    # Handle both extensions
      "svg" = "svg"
    )
    
    # Get proper device name
    device_name <- device_mapping[[tolower(file_type)]]
    if (is.null(device_name)) {
      stop(paste("Unsupported file format:", file_type))
    }
    
    # Create content function with explicit device specification
    content <- function(file) {
      # Ensure proper parameters based on device type
      if (device_name %in% c("png", "tiff", "jpeg")) {
        ggsave(file, plot = plot_object, device = device_name, 
               width = width, height = height, dpi = dpi, units = "in")
      } else if (device_name == "pdf") {
        ggsave(file, plot = plot_object, device = device_name, 
               width = width, height = height, units = "in")
      } else if (device_name == "svg") {
        ggsave(file, plot = plot_object, device = device_name, 
               width = width, height = height, units = "in")
      }
    }
    
    # Set proper content type
    content_type <- switch(device_name,
                           "pdf" = "application/pdf",
                           "png" = "image/png",
                           "tiff" = "image/tiff",
                           "jpeg" = "image/jpeg",
                           "svg" = "image/svg+xml"
    )
    
    return(list(
      filename = filename,
      content = content,
      contentType = content_type
    ))
    
  }, error = function(e) {
    message(paste("Error creating plot download:", e$message))
    return(NULL)
  })
}

downloadCSV <- function(data_object, object_name, data_name = "data") {
  # Download data as CSV file
  # Args:
  #   data_object: Data frame or matrix to download
  #   object_name: Name of the dataset
  #   data_name: Name of the data (e.g., "metadata", "markers", etc.)
  # Returns:
  #   List with filename and content function
  
  if (is.null(data_object)) stop("data_object is NULL")
  
  tryCatch({
    # Convert to data frame if needed
    if (is.matrix(data_object)) {
      data_df <- as.data.frame(data_object)
    } else if (is.data.frame(data_object)) {
      data_df <- data_object
    } else {
      stop("Data object must be a data frame or matrix")
    }
    
    # Generate file name
    filename <- generateFileName(object_name, data_name, "csv")
    
    # Create content function
    content <- function(file) {
      write.csv(data_df, file, row.names = TRUE)
    }
    
    return(list(
      filename = filename,
      content = content,
      contentType = "text/csv"
    ))
    
  }, error = function(e) {
    message(paste("Error creating CSV download:", e$message))
    return(NULL)
  })
}


downloadOpenDocumentSpreadsheet <- function(data_lists, object_name, data_name = "gene_lists") {
  # Download multiple data sets as OpenDocument Spreadsheet with multiple sheets
  # Args:
  #   data_lists: Named list of data frames or vectors
  #   object_name: Name of the dataset
  #   data_name: Name of the data type
  # Returns:
  #   List with filename and content function
  
  if (is.null(data_lists) || length(data_lists) == 0) stop("data_lists is NULL or empty")
  
  tryCatch({
    # Generate file name with .ods extension
    filename <- generateFileName(object_name, data_name, "ods")
    
    # Create content function
    content <- function(file) {
      # Load required library
      if (!requireNamespace("readODS", quietly = TRUE)) {
        stop("Package 'readODS' is required but not installed. Please install it with: install.packages('readODS')")
      }
      library(readODS)
      
      # Prepare data for ODS format
      sheet_data <- list()
      
      # Create data frame for each gene list
      for (list_name in names(data_lists)) {
        data_content <- data_lists[[list_name]]
        
        # Create clean sheet name (ODS sheet names have restrictions)
        sheet_name <- gsub("[\\/:*?\"<>|\\[\\]]", "_", list_name)
        sheet_name <- gsub("&", "and", sheet_name)  # Replace & with 'and'
        sheet_name <- substr(sheet_name, 1, 30)  # Limit length
        
        # Ensure unique sheet names
        original_name <- sheet_name
        counter <- 1
        while (sheet_name %in% names(sheet_data)) {
          sheet_name <- paste0(substr(original_name, 1, 27), "_", counter)
          counter <- counter + 1
        }
        
        # Handle different data types
        if (is.vector(data_content)) {
          if (length(data_content) > 0) {
            df_to_write <- data.frame(
              Gene = as.character(data_content), 
              Gene_Set = rep(list_name, length(data_content)),
              stringsAsFactors = FALSE
            )
          } else {
            df_to_write <- data.frame(
              Gene = "No genes found",
              Gene_Set = list_name,
              stringsAsFactors = FALSE
            )
          }
        } else if (is.data.frame(data_content)) {
          df_to_write <- data_content
        } else {
          df_to_write <- data.frame(
            Gene = "Invalid data type",
            Gene_Set = list_name,
            stringsAsFactors = FALSE
          )
        }
        
        sheet_data[[sheet_name]] <- df_to_write
      }
      
      # Add index sheet
      index_data <- data.frame(
        Sheet_Name = names(sheet_data),
        Original_Name = names(data_lists),
        Gene_Count = sapply(data_lists, function(x) {
          if (is.vector(x)) length(x) else if (is.data.frame(x)) nrow(x) else 0
        }),
        stringsAsFactors = FALSE
      )
      sheet_data[["00_Index"]] <- index_data
      
      # Write ODS file - add debug messages
      message("About to write ODS file with ", length(sheet_data), " sheets")
      message("File path: ", file)
      
      readODS::write_ods(sheet_data, path = file)
      
      message("ODS file written successfully")
      
      # Verify file was created
      if (file.exists(file)) {
        message("File verified: ", file.size(file), " bytes")
      } else {
        stop("ODS file was not created!")
      }
    }
    
    return(list(
      filename = filename,
      content = content,
      contentType = "application/octet-stream"
    ))
    
  }, error = function(e) {
    message("ERROR in downloadOpenDocumentSpreadsheet: ", e$message)
    return(NULL)  # <-- C'est ça qui cause le problème !
  })
}



downloadSeuratObject <- function(seurat_object, object_name, show_modal = TRUE) {
  # Download Seurat object as RDS file
  # Slims the object before saving (removes scale.data) and backs up full metadata
  # so all custom columns survive any post-load pipeline that resets @meta.data.
  # Args:
  #   seurat_object: Seurat object to download
  #   object_name: Name of the dataset
  #   show_modal: Whether to show modal dialog during download
  # Returns:
  #   List with filename and content function
  
  if (is.null(seurat_object)) stop("seurat_object is NULL")
  
  tryCatch({
    # Validate Seurat object
    if (!inherits(seurat_object, "Seurat")) {
      stop("Object is not a valid Seurat object")
    }
    
    # Generate file name
    filename <- generateFileName(object_name, "seurat_object", "rds")
    
    # Create content function with modal management
    content <- function(file) {
      if (show_modal) {
        showModal(modalDialog(
          title = "Please Wait",
          "Preparing the Seurat object for download...",
          footer = NULL,
          easyClose = FALSE
        ))
      }
      
      tryCatch({
        # Slim the object to remove scale.data (heavy, recomputed on demand)
        seurat_to_save <- tryCatch(
          slimSeuratObject(seurat_object, keep_counts = TRUE, keep_scale_data = FALSE),
          error = function(e) {
            message(paste("slimSeuratObject failed, saving as-is:", e$message))
            seurat_object
          }
        )
        # Back up full metadata so all custom columns (ClusterIdents, annotations,
        # condition, etc.) survive any post-load pipeline that resets @meta.data
        seurat_to_save@misc$metadata_backup <- seurat_object@meta.data
        message(paste("Metadata backup saved:", ncol(seurat_object@meta.data), "columns"))
        saveRDS(seurat_to_save, file)
        if (show_modal) {
          removeModal()
        }
      }, error = function(e) {
        if (show_modal) {
          removeModal()
        }
        stop(e$message)
      })
    }
    
    return(list(
      filename = filename,
      content = content,
      contentType = "application/octet-stream"
    ))
    
  }, error = function(e) {
    message(paste("Error creating Seurat object download:", e$message))
    return(NULL)
  })
}

createDownloadHandler <- function(reactive_data, object_name_reactive, data_name,
                                  download_type, plot_params = NULL, show_modal = FALSE,
                                  plot_modifier = NULL) {
  # Create a downloadHandler for Shiny
  # Args:
  #   reactive_data: Reactive expression containing the data/plot
  #   object_name_reactive: Reactive expression containing object name
  #   data_name: Name of the data/plot
  #   download_type: "csv", "plot", "seurat", "ods"
  #   plot_params: List with plot parameters (file_type, width, height, dpi)
  #   show_modal: Whether to show modal for Seurat downloads
  #   plot_modifier: Optional function(plot) -> plot to apply theme/styling before export
  # Returns:
  #   downloadHandler function
  
  downloadHandler(
    filename = function() {
      message("=== DEBUG: Starting filename generation ===")
      message("download_type: ", download_type)
      
      tryCatch({
        # Get object name without causing reactivity issues
        obj_name <- isolate({
          if (is.reactive(object_name_reactive)) {
            object_name_reactive()
          } else {
            object_name_reactive
          }
        })
        message("obj_name: ", obj_name)
        
        # Get data name
        name <- isolate({
          if (is.reactive(data_name)) data_name() else data_name
        })
        message("name: ", name)
        
        if (download_type == "plot") {
          file_type <- isolate({
            if (!is.null(plot_params$file_type)) {
              if (is.reactive(plot_params$file_type)) plot_params$file_type() else plot_params$file_type
            } else "pdf"
          })
          result <- generateFileName(obj_name, name, file_type)
          message("Generated filename (plot): ", result)
          return(result)
        } else if (download_type == "csv") {
          result <- generateFileName(obj_name, name, "csv")
          message("Generated filename (csv): ", result)
          return(result)
        } else if (download_type == "ods") {
          result <- generateFileName(obj_name, name, "ods")
          message("Generated filename (ods): ", result)
          return(result)
        } else if (download_type == "seurat") {
          result <- generateFileName(obj_name, "seurat_object", "rds")
          message("Generated filename (seurat): ", result)
          return(result)
        }
        
        message("No matching download_type found!")
        return("no_match.txt")
        
      }, error = function(e) {
        message("ERROR in filename generation: ", e$message)
        return("download_error.txt")
      })
    },
    
    content = function(file) {
      tryCatch({
        # Get data
        data <- if (is.reactive(reactive_data)) {
          reactive_data()
        } else {
          reactive_data
        }
        req(data)
        
        # Get object name
        obj_name <- if (is.reactive(object_name_reactive)) {
          object_name_reactive()
        } else {
          object_name_reactive
        }
        
        # Get data name
        name <- if (is.reactive(data_name)) data_name() else data_name
        
        if (download_type == "plot") {
          # Apply plot_modifier for theme/styling if provided
          if (!is.null(plot_modifier) && is.function(plot_modifier) && inherits(data, "gg")) {
            data <- plot_modifier(data)
          }
          
          # Get plot parameters
          file_type <- if (!is.null(plot_params$file_type)) {
            if (is.reactive(plot_params$file_type)) plot_params$file_type() else plot_params$file_type
          } else "pdf"
          
          width <- if (!is.null(plot_params$width)) {
            if (is.reactive(plot_params$width)) plot_params$width() else plot_params$width
          } else 10
          
          height <- if (!is.null(plot_params$height)) {
            if (is.reactive(plot_params$height)) plot_params$height() else plot_params$height
          } else 8
          
          dpi <- if (!is.null(plot_params$dpi)) {
            if (is.reactive(plot_params$dpi)) plot_params$dpi() else plot_params$dpi
          } else 300
          # Raster resolution and size checked before any device opens: a negative resolution crashes R in the PNG device
          if (tolower(file_type) %in% c("png", "tiff", "tif", "jpeg", "jpg")) {
            dpi <- checked_export_dpi(dpi)
            check_export_pixels(width, height, dpi)
          }

          # Map file type to proper device name
          device_name <- switch(tolower(file_type),
                                "pdf" = "pdf",
                                "png" = "png",
                                "tiff" = "tiff",
                                "tif" = "tiff",
                                "jpeg" = "jpeg",
                                "jpg" = "jpeg",
                                "svg" = "svg",
                                "png")  # default fallback
          
          # Check if it's a Venn diagram (gList) or regular plot
          if (inherits(data, "gList")) {
            # For Venn diagrams, use base R graphics devices
            if (device_name == "pdf") {
              pdf(file, width = width, height = height)
            } else if (device_name == "png") {
              png(file, width = width, height = height, units = "in", res = dpi)
            } else if (device_name == "tiff") {
              tiff(file, width = width, height = height, units = "in", res = dpi, compression = "lzw")
            } else if (device_name == "jpeg") {
              jpeg(file, width = width, height = height, units = "in", res = dpi, quality = 100)
            } else if (device_name == "svg") {
              svg(file, width = width, height = height)
            }
            grid.draw(data)
            dev.off()
          } else {
            # Layers jittered at drawing time (Seurat VlnPlot points) must give the same file at every export
            set.seed(42)
            # For regular ggplots, use ggsave with corrected device name. limitsize = FALSE: ggsave refuses 50 inches or more,
            # which broke tall heatmaps of many genes; raster sizes are checked in pixels above, vector sizes are capped here
            if (device_name %in% c("png", "tiff", "jpeg")) {
              ggsave(file, plot = data, device = device_name,
                     width = width, height = height, dpi = dpi, units = "in", limitsize = FALSE)
            } else {
              if (max(width, height) > 200) stop(sprintf("Export too large: %.0f x %.0f inches (limit 200)", width, height), call. = FALSE)
              ggsave(file, plot = data, device = device_name,
                     width = width, height = height, units = "in", limitsize = FALSE)
            }
          }
          
        } else if (download_type == "csv") {
          # Convert to data frame if needed
          if (is.matrix(data)) {
            data_df <- as.data.frame(data)
          } else if (is.data.frame(data)) {
            data_df <- data
          } else {
            stop("Data object must be a data frame or matrix")
          }
          write.csv(data_df, file, row.names = TRUE)
          
        } else if (download_type == "ods") {
          # Download as OpenDocument Spreadsheet
          req(data)
          download_info <- downloadOpenDocumentSpreadsheet(data, obj_name, name)
          download_info$content(file)
          
        } else if (download_type == "seurat") {
          # Validate Seurat object
          if (!inherits(data, "Seurat")) {
            stop("Object is not a valid Seurat object")
          }
          
          if (show_modal) {
            showModal(modalDialog(
              title = "Please Wait",
              "Preparing the Seurat object for download...",
              footer = NULL,
              easyClose = FALSE
            ))
          }
          
          tryCatch({
            saveRDS(data, file)
            if (show_modal) {
              removeModal()
            }
          }, error = function(e) {
            if (show_modal) {
              removeModal()
            }
            stop(e$message)
          })
        }
        
      }, error = function(e) {
        # req() on missing data raises a silent error with an empty message: say what is missing instead of "Download failed: "
        no_data <- inherits(e, "shiny.silent.error") || !nzchar(conditionMessage(e))
        msg <- if (no_data) "nothing to download yet (no result available: run the analysis first)" else conditionMessage(e)
        log_name <- tryCatch(isolate(if (is.reactive(data_name)) data_name() else data_name), error = function(e2) "unknown")
        message("ERROR in download content function [", log_name, "]: ", msg)
        showNotification(paste("Download failed:", msg), type = if (no_data) "warning" else "error", duration = 8)
        # Re-raised so the browser cancels the download: a device opened before the error would otherwise leave an empty file
        stop(msg, call. = FALSE)
      })
    }
  )
}

getObjectNameForDownload <- function(seurat_object = NULL, input_name = NULL, default_name = "Dataset") {
  # Get object name for download file naming
  # Args:
  #   seurat_object: Seurat object (to get project name)
  #   input_name: Input field with dataset name
  #   default_name: Default name if others fail
  # Returns:
  #   Object name for file naming
  
  tryCatch({
    # Try to get from Seurat object project name
    if (!is.null(seurat_object) && !is.null(seurat_object@project.name)) {
      return(seurat_object@project.name)
    }
    
    # Try to get from input field
    if (!is.null(input_name) && input_name != "") {
      return(input_name)
    }
    
    # Return default
    return(default_name)
    
  }, error = function(e) {
    return(default_name)
  })
}

# Generate the PDF analysis report by calling generate_report.py (Python/ReportLab CLI).
# Returns list(success, message, script_path); the caller decides how to notify the user.
generate_pdf_report <- function(params_df, output_file, module = c("single", "multiple")) {
  module <- match.arg(module)
  # /app is the copy installed by the Dockerfile; the app directory is the fallback for local runs
  script_candidates <- c("/app/generate_report.py", file.path(getwd(), "generate_report.py"))
  script_path <- script_candidates[file.exists(script_candidates)][1]
  if (is.na(script_path)) return(list(success = FALSE, message = "generate_report.py not found in /app/ or the app directory", script_path = NA_character_))
  python_bin <- Sys.which("python3")
  if (!nzchar(python_bin)) return(list(success = FALSE, message = "python3 not found on PATH", script_path = script_path))
  csv_tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(csv_tmp), add = TRUE)
  write.csv(params_df, csv_tmp, row.names = FALSE)
  output <- suppressWarnings(system2(python_bin,
                                     args = c(shQuote(script_path), "--csv", shQuote(csv_tmp),
                                              "--output", shQuote(output_file), "--module", module),
                                     stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  message("[Report] script: ", script_path, " | python: ", python_bin, " | module: ", module)
  # A non-zero exit status or a missing/empty file both mean failure (a partial PDF must not pass)
  if ((!is.null(status) && status != 0) || !file.exists(output_file) || file.size(output_file) == 0) {
    # The last lines of the output carry the Python exception
    return(list(success = FALSE, message = paste(tail(output, 8), collapse = "\n"), script_path = script_path))
  }
  return(list(success = TRUE, message = paste(output, collapse = "\n"), script_path = script_path))
}

# Keeps a download button disabled until the result it exports exists. Called from the *_server.R files (the observer
# belongs to the calling session, like the downloadHandler built by createDownloadHandler). available() returns that
# result: NULL, FALSE, an empty table or list, a req() / validate() failure or any error mean "nothing to download yet".
# The "disabled" class is set too: on a download link (<a class="btn">) it is the class, not the attribute, that blocks the click.
bind_download_state <- function(id, available) {
  apply_state <- function() {
    ok <- tryCatch({
      x <- available()
      !is.null(x) && !isFALSE(x) && !(is.data.frame(x) && nrow(x) == 0) && !(is.list(x) && !is.data.frame(x) && length(x) == 0)
    }, error = function(e) FALSE)
    shinyjs::toggleState(id, condition = ok)
    shinyjs::toggleCssClass(id, "disabled", condition = !ok)
  }
  observe(apply_state())
  # Shiny enables a download link when its output is bound, which can undo the first toggle (enrichment buttons stayed
  # enabled before any result): the state is applied once more after the first flush
  session <- shiny::getDefaultReactiveDomain()
  if (!is.null(session)) session$onFlushed(function() shiny::withReactiveDomain(session, shiny::isolate(apply_state())), once = TRUE)
}

# Stops a download with a visible message when its result does not exist yet (req() cancelled it without any message)
stop_if_no_result <- function(available, message_text) {
  if (isTRUE(available)) return(invisible(TRUE))
  shiny::showNotification(message_text, type = "warning", duration = 8)
  stop(message_text, call. = FALSE)
}