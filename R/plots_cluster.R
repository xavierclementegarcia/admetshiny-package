# ---------------------------------------------------------------------------
# plots_cluster.R
# Cluster heatmap with dendrogram for chemical space analysis.
#
# Combines hierarchical clustering (on rows/compounds) with a heatmap of
# physicochemical properties, producing a publication-quality visualization
# that reveals clusters of similar molecules.
# ---------------------------------------------------------------------------

#' Cluster heatmap with dendrogram
#'
#' Produces a heatmap of physicochemical properties with a dendrogram
#' coupled to the left side (compounds) showing hierarchical clustering.
#' The properties (columns) are also clustered and the column dendrogram
#' appears on top. Values are z-score standardized per property.
#'
#' The plot is rendered using the \pkg{pheatmap} package. The cophenetic
#' correlation coefficient (Sokal & Rohlf, 1962) is reported in the title
#' as a measure of how faithfully the dendrogram preserves the original
#' pairwise distances.
#'
#' @param data A data.frame with physicochemical property columns.
#' @param variables Character vector of numeric column names to use. If
#'   \code{NULL}, a default set of common descriptors is used.
#' @param id_col Character. Name of the column to use as row labels. If
#'   \code{NULL} or \code{"None"}, row numbers are used.
#' @param method Character. Agglomeration method for hierarchical clustering:
#'   one of \code{"ward.D"}, \code{"ward.D2"}, \code{"single"}, \code{"complete"},
#'   \code{"average"} (= UPGMA), \code{"mcquitty"}, \code{"median"}, \code{"centroid"}.
#'   Default \code{"ward.D2"}.
#' @param scale_data Logical. Whether to z-score standardize each property
#'   before clustering. Default \code{TRUE}.
#' @param palette Character. Colour palette name: one of \code{"default"},
#'   \code{"viridis"}, \code{"magma"}, \code{"inferno"}, \code{"RdBu"},
#'   \code{"Set1"}, \code{"Set2"}, \code{"Dark2"}, \code{"Spectral"}.
#'   Default \code{"default"} (blue-white-red, optimal for z-scores).
#' @param display_numbers Logical. If \code{TRUE}, display the numeric value
#'   inside each cell. Default \code{FALSE}.
#' @param number_format Character. C-style format string for the displayed
#'   cell values, e.g. \code{"\%.2f"}. Default \code{"\%.2f"}.
#' @param cutree_rows Integer. Number of clusters to cut the row dendrogram
#'   into (draws coloured borders between groups). \code{0} = no cut.
#'   Default \code{0}.
#' @param cutree_cols Integer. Number of clusters to cut the column dendrogram
#'   into. \code{0} = no cut. Default \code{0}.
#' @param clustering_distance Character. Distance metric for clustering:
#'   one of \code{"euclidean"}, \code{"maximum"}, \code{"manhattan"},
#'   \code{"canberra"}, \code{"binary"}, \code{"minkowski"}, or
#'   \code{"correlation"} (1 - Pearson). Default \code{"euclidean"}.
#' @param border_color Character. Cell border colour. \code{NA} = no border.
#'   Default \code{"grey80"}.
#' @param na_col Character. Colour for \code{NA} cells.
#'   Default \code{"grey50"}.
#' @param show_rownames Logical. Show row (compound) labels. Default \code{TRUE}.
#' @param show_colnames Logical. Show column (descriptor) labels.
#'   Default \code{TRUE}.
#' @param angle_col Numeric. Rotation angle for column labels:
#'   \code{0}, \code{45}, \code{90}, \code{270}, or \code{315}.
#'   Default \code{45}.
#' @param fontsize Numeric. Base font size in pt. Default \code{10}.
#' @param annotation_row Either a \code{data.frame} with row annotations, or
#'   a single string naming a column in \code{data} to use as a grouping
#'   factor. Row names must match the compound labels. Default \code{NULL}.
#' @return Invisible \code{NULL}; called for the side-effect of drawing the
#'   plot on the current graphics device.
#' @export
#' @references Murtagh, F., & Contreras, P. (2012). Algorithms for
#'   hierarchical clustering: an overview. \emph{Wiley Interdisciplinary
#'   Reviews: Data Mining and Knowledge Discovery}, 2(1), 86-97.
#'
#'   Sokal, R. R., & Rohlf, F. J. (1962). The comparison of dendrograms by
#'   objective methods. \emph{Taxon}, 11(2), 33-40.
#' @examples
#' \donttest{
#' ## 1. Basic cluster heatmap
#' d <- data.frame(
#'   Name = c("Drug A", "Drug B", "Drug C", "Drug D", "Drug E",
#'            "Drug F", "Drug G", "Drug H"),
#'   MW = c(300, 350, 600, 320, 450, 380, 500, 410),
#'   LogP = c(2, 3, 5, 1, 4, 2.5, 4.5, 3.5),
#'   TPSA = c(50, 60, 120, 40, 90, 70, 100, 80),
#'   MR = c(70, 85, 130, 65, 100, 80, 110, 95),
#'   check.names = FALSE)
#' plotClusterHeatmap(d, id_col = "Name")
#'
#' ## 2. With cell values and dendrogram cutting
#' plotClusterHeatmap(d, id_col = "Name", display_numbers = TRUE,
#'                    cutree_rows = 2, cutree_cols = 2,
#'                    palette = "viridis")
#'
#' ## 3. With Spearman correlation distance and average linkage
#' plotClusterHeatmap(d, id_col = "Name",
#'                    clustering_distance = "correlation",
#'                    method = "average")
#'
#' ## 4. With row annotation (grouping by a categorical column)
#' d$Class <- c("A", "A", "B", "A", "B", "A", "B", "B")
#' plotClusterHeatmap(d, id_col = "Name",
#'                    annotation_row = "Class",
#'                    cutree_rows = 2)
#'
#' ## 5. Custom appearance
#' plotClusterHeatmap(d, id_col = "Name",
#'                    border_color = NA,
#'                    fontsize = 12, angle_col = 90,
#'                    palette = "Spectral")
#' }
plotClusterHeatmap <- function(data, variables = NULL, id_col = NULL,
                               method = "ward.D2", scale_data = TRUE,
                               palette = "default",
                               display_numbers = FALSE,
                               number_format = "%.2f",
                               cutree_rows = 0,
                               cutree_cols = 0,
                               clustering_distance = "euclidean",
                               border_color = "grey80",
                               na_col = "grey50",
                               show_rownames = TRUE,
                               show_colnames = TRUE,
                               angle_col = 45,
                               fontsize = 10,
                               annotation_row = NULL) {

  ## ===== Guards: Shiny inputs can be NULL before UI initialization =====
  if (is.null(method) || length(method) == 0 || is.na(method[1]) || method[1] == "")
    method <- "ward.D2"
  if (is.null(palette) || length(palette) == 0 || is.na(palette[1]) || palette[1] == "")
    palette <- "default"
  scale_data <- isTRUE(scale_data)
  display_numbers <- isTRUE(display_numbers)
  if (is.null(number_format) || !is.character(number_format) || length(number_format) == 0)
    number_format <- "%.2f"
  else number_format <- number_format[1]
  if (is.null(cutree_rows)) cutree_rows <- 0L
  if (is.null(cutree_cols)) cutree_cols <- 0L
  if (is.null(angle_col))   angle_col   <- 45L
  if (is.null(fontsize))    fontsize    <- 10
  cutree_rows <- suppressWarnings(as.integer(cutree_rows[1]))
  if (is.na(cutree_rows) || cutree_rows < 0) cutree_rows <- 0L
  cutree_cols <- suppressWarnings(as.integer(cutree_cols[1]))
  if (is.na(cutree_cols) || cutree_cols < 0) cutree_cols <- 0L
  if (is.null(clustering_distance) || length(clustering_distance) == 0 ||
      is.na(clustering_distance[1]) || clustering_distance[1] == "")
    clustering_distance <- "euclidean"
  else clustering_distance <- clustering_distance[1]
  if (is.null(border_color) || length(border_color) == 0 ||
      is.na(border_color[1]) || border_color[1] == "" || border_color[1] == "NA")
    border_color <- NA
  else border_color <- border_color[1]
  if (is.null(na_col) || length(na_col) == 0 || is.na(na_col[1]))
    na_col <- "grey50"
  else na_col <- na_col[1]
  show_rownames <- isTRUE(show_rownames)
  show_colnames <- isTRUE(show_colnames)
  angle_col <- suppressWarnings(as.integer(angle_col[1]))
  if (is.na(angle_col)) angle_col <- 45L
  fontsize <- suppressWarnings(as.numeric(fontsize[1]))
  if (is.na(fontsize) || fontsize <= 0) fontsize <- 10
  ## =====================================================================

  ## ---- Require pheatmap (no base-heatmap fallback) ----------------------
  if (!requireNamespace("pheatmap", quietly = TRUE)) {
    stop("The 'pheatmap' package is required for plotClusterHeatmap().\n",
         "Install it with: install.packages('pheatmap')",
         call. = FALSE)
  }

  default_vars <- c(
    "MW", "LogP", "TPSA", "MR",
    "#H-bond acceptors", "#H-bond donors",
    "#Rotatable bonds", "#Heavy atoms"
  )

  if (is.null(variables) || length(variables) == 0) {
    variables <- intersect(default_vars, names(data))
  }
  variables <- intersect(variables, names(data))
  if (length(variables) < 2) {
    stop("At least two numeric variables are required.", call. = FALSE)
  }

  ## Coerce to numeric explicitly
  mat_data <- as.data.frame(
    lapply(data[, variables, drop = FALSE],
           function(x) suppressWarnings(as.numeric(as.character(x)))),
    stringsAsFactors = FALSE
  )
  names(mat_data) <- variables

  ## Remove rows with NA
  cc <- complete.cases(mat_data)
  mat_data <- mat_data[cc, , drop = FALSE]
  if (nrow(mat_data) < 3) {
    stop("At least 3 complete observations are required.", call. = FALSE)
  }

  ## Remove zero-variance columns
  col_vars <- sapply(mat_data, var, na.rm = TRUE)
  zero_var <- names(mat_data)[is.na(col_vars) | col_vars == 0]
  if (length(zero_var) > 0) {
    mat_data <- mat_data[, !(names(mat_data) %in% zero_var), drop = FALSE]
    variables <- setdiff(variables, zero_var)
  }
  if (ncol(mat_data) < 2) {
    stop("After removing zero-variance columns, fewer than 2 variables remain.",
         call. = FALSE)
  }

  ## ---- Row labels (with duplicate detection) ---------------------------
  use_id_col <- !is.null(id_col) &&
    is.character(id_col) &&
    length(id_col) == 1 &&
    !is.na(id_col[1]) &&
    id_col[1] != "None" &&
    id_col[1] != "" &&
    id_col[1] %in% names(data)

  if (use_id_col) {
    row_labels <- as.character(data[[id_col[1]]][cc])
    row_labels[is.na(row_labels)] <- "NA"
    ## Detect and warn about duplicates BEFORE make.unique
    dup_count <- sum(duplicated(row_labels))
    if (dup_count > 0 && interactive()) {
      message(paste0("Note: ", dup_count, " duplicate compound name(s) detected. ",
                     "Suffixes added (e.g., 'name.1', 'name.2'). ",
                     "This is expected when the same molecule appears ",
                     "multiple times in the dataset."))
    }
    row_labels <- make.unique(row_labels)
  } else {
    row_labels <- paste0("C", seq_len(nrow(mat_data)))
  }

  ## Convert to matrix
  mat <- as.matrix(mat_data)
  rownames(mat) <- row_labels

  ## Scale per column (z-score)
  if (scale_data) {
    mat <- scale(mat)
    mat[is.nan(mat) | is.infinite(mat)] <- 0
    attr(mat, "scaled:center") <- NULL
    attr(mat, "scaled:scale") <- NULL
  }
  rownames(mat) <- row_labels

  ## ---- Get colour palette ------------------------------------------------
  colors <- .get_heatmap_palette(palette)

  ## ---- Clustering with configurable distance metric ---------------------
  if (clustering_distance == "correlation") {
    row_dist <- as.dist(1 - cor(t(mat), use = "pairwise.complete.obs"))
    col_dist <- as.dist(1 - cor(mat,   use = "pairwise.complete.obs"))
  } else {
    row_dist <- dist(mat,    method = clustering_distance)
    col_dist <- dist(t(mat), method = clustering_distance)
  }
  row_hclust <- hclust(row_dist, method = method)
  col_hclust <- hclust(col_dist, method = method)

  ## ---- Cophenetic correlation (dendrogram fidelity) --------------------
  ## Measures how well the dendrogram preserves the original pairwise
  ## distances. Values close to 1.0 indicate a good fit.
  coph_row <- cor(row_dist, cophenetic(row_hclust))
  coph_col <- cor(col_dist, cophenetic(col_hclust))

  ## ---- Title with clustering metadata ----------------------------------
  title_str <- sprintf(
    "Cluster Heatmap | %s linkage, %s distance\nCophenetic r: rows = %.3f, cols = %.3f",
    method, clustering_distance, coph_row, coph_col
  )

  ## ---- Process annotation_row (accepts data.frame OR a column name) -----
  annotation_colors <- NULL
  if (!is.null(annotation_row)) {
    if (is.character(annotation_row) && length(annotation_row) == 1 &&
        annotation_row %in% names(data)) {
      ann_name <- annotation_row
      ann_values <- data[[ann_name]][cc]
      annotation_row <- data.frame(
        Group = as.factor(ann_values),
        row.names = row_labels
      )
      names(annotation_row) <- ann_name
    } else if (!is.data.frame(annotation_row)) {
      annotation_row <- NULL
    } else {
      if (is.null(rownames(annotation_row)) ||
          length(rownames(annotation_row)) != nrow(mat))
        rownames(annotation_row) <- row_labels
    }

    ## Generate distinct colours for each annotation level.
    ## This ensures the legend shows ALL groups with visually
    ## distinguishable colours, even when there are many (e.g. 17+).
    if (!is.null(annotation_row) && ncol(annotation_row) > 0) {
      ann_col <- annotation_row[[1]]
      if (!is.factor(ann_col)) ann_col <- as.factor(ann_col)
      n_lv <- nlevels(ann_col)
      if (n_lv > 1) {
        if (n_lv <= 8) {
          lev_cols <- rainbow(n_lv, s = 0.7, v = 0.85)
        } else {
          lev_cols <- rainbow(n_lv, s = 0.5, v = 0.9, start = 0, end = 0.9)
        }
        names(lev_cols) <- levels(ann_col)
        annotation_colors <- list(lev_cols)
        names(annotation_colors) <- names(annotation_row)[1]
      }
    }
  }

  ## ---- Truncate row labels if too many ---------------------------------
  n_rows <- nrow(mat)
  if (n_rows > 50) {
    lab_row <- rep("", n_rows)
  } else if (n_rows > 30) {
    lab_row <- substr(rownames(mat), 1, 10)
  } else {
    lab_row <- rownames(mat)
  }

  cex_row <- if (n_rows > 40) 0.5 else if (n_rows > 25) 0.6 else
    if (n_rows > 15) 0.7 else 0.8

  ## ---- Draw the heatmap via pheatmap -----------------------------------
  pheatmap::pheatmap(
    mat,
    cluster_rows        = row_hclust,
    cluster_cols        = col_hclust,
    scale               = "none",
    color               = colors,
    labels_row          = if (show_rownames) lab_row else rep("", n_rows),
    labels_col          = if (show_colnames) colnames(mat) else rep("", ncol(mat)),
    main                = title_str,
    fontsize            = fontsize,
    fontsize_row        = cex_row * 10,
    fontsize_col        = fontsize * 0.8,
    angle_col           = angle_col,
    border_color        = border_color,
    na_col              = na_col,
    legend              = TRUE,
    legend_breaks       = NULL,
    legend_labels       = NULL,
    annotation_row      = annotation_row,
    annotation_colors   = annotation_colors,
    annotation_legend   = TRUE,
    annotation_names_row = TRUE,
    treeheight_row      = 50,
    treeheight_col      = 50,
    display_numbers     = display_numbers,
    number_format       = number_format,
    fontsize_number     = fontsize * 0.7,
    number_color        = "grey20",
    cutree_rows         = if (cutree_rows > 0) cutree_rows else NA,
    cutree_cols         = if (cutree_cols > 0) cutree_cols else NA,
    silent              = FALSE
  )



  invisible(NULL)
}

#' Get heatmap colour palette
#'
#' Internal helper that returns a colour vector for the cluster heatmap
#' based on the selected palette name. Supports the same palette names
#' as the shared \code{\link{palette_selector_ui}} so that the cluster
#' heatmap respects the global colour selector.
#'
#' @param palette_name Character. Palette name.
#' @return A character vector of colour hex codes.
#' @keywords internal
.get_heatmap_palette <- function(palette_name) {

  n_colors <- 100

  if (palette_name == "viridis") {
    if (requireNamespace("viridisLite", quietly = TRUE)) {
      return(viridisLite::viridis(n_colors))
    }
    return(colorRampPalette(c("#440154", "#3b528b", "#21918c", "#5ec962",
                              "#fde725"))(n_colors))
  }

  if (palette_name == "magma") {
    if (requireNamespace("viridisLite", quietly = TRUE)) {
      return(viridisLite::magma(n_colors))
    }
    return(colorRampPalette(c("#000004", "#3b0f70", "#8c2981", "#de4968",
                              "#fe9f6d", "#fcfdbf"))(n_colors))
  }

  if (palette_name == "inferno") {
    if (requireNamespace("viridisLite", quietly = TRUE)) {
      return(viridisLite::inferno(n_colors))
    }
    return(colorRampPalette(c("#000004", "#420a68", "#932667", "#dd513a",
                              "#fca50a", "#fcffa4"))(n_colors))
  }

  if (palette_name == "RdBu") {
    return(colorRampPalette(c("#2166AC", "#67A9CF", "white",
                              "#F4A582", "#B2182B"))(n_colors))
  }

  if (palette_name == "Set1") {
    return(colorRampPalette(c("#e41a1c", "#377eb8", "#4daf4a", "#984ea3",
                              "#ff7f00", "#ffff33", "#a65628"))(n_colors))
  }

  if (palette_name == "Set2") {
    return(colorRampPalette(c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3",
                              "#a6d854", "#ffd92f", "#e5c494"))(n_colors))
  }

  if (palette_name == "Dark2") {
    return(colorRampPalette(c("#1b9e77", "#d95f02", "#7570b3", "#e7298a",
                              "#66a61e", "#e6ab02", "#a6761d",
                              "#666666"))(n_colors))
  }

  if (palette_name == "Spectral") {
    return(colorRampPalette(c("#9e0142", "#d53e4f", "#f46d43", "#fdae61",
                              "#fee08b", "#e6f598", "#abdda4", "#66c2a5",
                              "#3288bd", "#5e4fa2"))(n_colors))
  }

  ## Default: blue-white-red (optimal for z-scores)
  colorRampPalette(c("#2166AC", "#67A9CF", "white",
                     "#F4A582", "#B2182B"))(n_colors)
}
