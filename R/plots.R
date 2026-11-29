# ---------------------------------------------------------------------------
# plots.R
# Plotting functions: BOILED-Egg, descriptor histograms, correlation heatmap,
# radar chart, Tanimoto/AGNES clustering, PCA, t-SNE, UMAP, parallel
# coordinates and violin plot.
# ---------------------------------------------------------------------------

## --------------------------- BOILED-Egg (official polygons) ---------------
## Uses the official polygon coordinates from the BOILED-Egg supplementary
## data (Daina & Zoete, 2016, Data S3). The polygon coordinates are defined
## in R/boiled_egg_data.R as internal objects (.hia_polygon, .bbb_polygon).
##
## Axis convention:
##   X-axis = TPSA (0 to 200)
##   Y-axis = LogP (-2 to 7)
##
## The generic "LogP" column is used as a proxy for WLOGP.
## Point-in-polygon classification uses a self-contained ray-casting
## algorithm (no external dependency). NA-safe: points with missing
## coordinates return NA.

## Internal helper: point-in-polygon test (ray-casting algorithm)
## Returns a logical vector (TRUE/FALSE) of the same length as x/y,
## with NA for points whose coordinates are NA.
..point_in_polygon <- function(x, y, poly) {
  n <- nrow(poly)
  inside <- rep(FALSE, length(x))
  for (k in seq_along(x)) {
    xi <- x[k]; yi <- y[k]
    if (is.na(xi) || is.na(yi)) { inside[k] <- NA; next }
    is_inside <- FALSE
    j <- n
    for (i in seq_len(n)) {
      if (((poly[i, 2] > yi) != (poly[j, 2] > yi)) &&
          (xi < (poly[j, 1] - poly[i, 1]) * (yi - poly[i, 2]) /
           (poly[j, 2] - poly[i, 2]) + poly[i, 1])) {
        is_inside <- !is_inside
      }
      j <- i
    }
    inside[k] <- is_inside
  }
  inside
}

## shapiro.test() stops for n < 3 or n > 5000; constant data gives p = NA.
.safe_shapiro <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3 || length(x) > 5000) return(list(p.value = NA_real_))
  if (stats::sd(x) == 0) return(list(p.value = NA_real_))
  tryCatch(stats::shapiro.test(x), error = function(e) list(p.value = NA_real_))
}

## ---------------------------------------------------------------------------
## Internal: console output for BOILED-Egg
## @keywords internal
.stats_boiledegg_console <- function(data, use_wlogp, console_stats = TRUE) {

  if (!console_stats || !interactive() ||
      !requireNamespace("cli", quietly = TRUE))
    return(invisible(NULL))

  n_total <- nrow(data)
  logp_src <- if (use_wlogp) "WLOGP (official polygons)" else "ALogP (trained polygons)"

  cli::cli_h1("BOILED-Egg")
  cli::cli_text("{.strong Compounds:} {n_total}    {.strong LogP source:} {logp_src}")
  cli::cli_text("")

  ## HIA
  n_hia <- sum(data$HIA == 1, na.rm = TRUE)
  n_no_hia <- sum(data$HIA == 0, na.rm = TRUE)
  pct_hia <- if (n_total > 0) round(100 * n_hia / n_total, 1) else NA
  pct_no <- if (n_total > 0) round(100 * n_no_hia / n_total, 1) else NA
  cli::cli_h3("GI Absorption (HIA)")
  cli::cli_text("  {.field Absorbed} (inside white region): {n_hia} ({pct_hia}%)")
  cli::cli_text("  {.field Not absorbed}:                   {n_no_hia} ({pct_no}%)")
  cli::cli_text("")

  ## BBB
  n_bbb <- sum(data$BBB == 1, na.rm = TRUE)
  n_no_bbb <- sum(data$BBB == 0, na.rm = TRUE)
  pct_bbb <- if (n_total > 0) round(100 * n_bbb / n_total, 1) else NA
  pct_no_bbb <- if (n_total > 0) round(100 * n_no_bbb / n_total, 1) else NA
  cli::cli_h3("BBB Permeability")
  cli::cli_text("  {.field Permeant} (inside yellow region): {n_bbb} ({pct_bbb}%)")
  cli::cli_text("  {.field Not permeant}:                     {n_no_bbb} ({pct_no_bbb}%)")
  cli::cli_text("")

  ## P-gp
  if ("PGP" %in% names(data)) {
    n_pgp_yes <- sum(data$PGP == "PGP+", na.rm = TRUE)
    n_pgp_no  <- sum(data$PGP == "PGP-", na.rm = TRUE)
    n_pgp_na  <- sum(data$PGP == "NA", na.rm = TRUE)
    pct_yes <- if (n_total > 0) round(100 * n_pgp_yes / n_total, 1) else NA
    pct_no  <- if (n_total > 0) round(100 * n_pgp_no / n_total, 1) else NA
    cli::cli_h3("P-glycoprotein Substrate")
    cli::cli_text("  {.field PGP+} (substrate):   {n_pgp_yes} ({pct_yes}%)")
    cli::cli_text("  {.field PGP-} (non-substrate): {n_pgp_no} ({pct_no}%)")
    if (n_pgp_na > 0)
      cli::cli_text("  {.field N/A}:                {n_pgp_na}")
    cli::cli_text("")
  }

  ## Interpretation
  cli::cli_h3("Interpretation")
  cli::cli_text("  White region (HIA) = predicted GI-absorbed.")
  cli::cli_text("  Yellow region (BBB) = predicted BBB-permeant.")
  cli::cli_text("  {.field Blue} points = P-gp substrate; {.field red} = non-substrate.")
  cli::cli_text("")
  cli::cli_alert_info("{.emph Reference:} Daina & Zoete (2016). ChemMedChem 11(11):1117-1121.")

  invisible(NULL)
}


#' BOILED-Egg plot
#'
#' Produces the BOILED-Egg model plot (Daina & Zoete, 2016) using the
#' official polygon coordinates from the supplementary data (Data S3).
#' Points are coloured by P-gp substrate status when a
#' \code{"Pgp substrate"} column is available.
#'
#' The BOILED-Egg model was originally calibrated with WLOGP; the application
#' uses the generic \code{LogP} column as an approximation. When WLOGP
#' polygons are selected (either explicitly via \code{logp_source = "WLOGP"}
#' or by auto-detection from a \code{WLOGP} column in \code{data}), the
#' y-axis label changes to "WLOGP" for clarity; otherwise it reads "LogP".
#' The axes are TPSA on the x-axis and LogP (or WLOGP) on the y-axis.
#'
#' @param data A data.frame that must contain the columns \code{LogP} and
#'   \code{TPSA}. A \code{"Pgp substrate"} column (with values "Yes"/"No") is
#'   optional and used for point colouring.
#' @param logp_source Character. Which LogP variant is being used for the
#'   BOILED-Egg. If \code{"WLOGP"}, use the official WLOGP polygons from
#'   Daina & Zoete (2016). If any other value (or \code{NULL}), use the
#'   ALogP-trained polygons. Defaults to auto-detection: if the data has
#'   a \code{WLOGP} column, WLOGP polygons are used; otherwise ALogP.
#' @param console_stats Logical. If \code{TRUE} (default), print detailed
#'   statistical results to the R console. Set to \code{FALSE} to suppress.
#' @return A \pkg{ggplot2} object.
#' @export
#' @references Daina, A., & Zoete, V. (2016). A boiled egg to predict
#'   gastrointestinal absorption and brain penetration of small molecules.
#'   \emph{ChemMedChem}, 11(11), 1117-1121.
#' @examples
#' ## 1. Basic usage with generic LogP
#' d <- data.frame(LogP = c(2, 5), TPSA = c(50, 150))
#' plotBoiledEgg(d)
#'
#' ## 2. With WLOGP column (uses official WLOGP polygons, axis label = "WLOGP")
#' d2 <- data.frame(
#'   LogP = c(1.5, 3.0, 4.5, 2.0, 5.5),
#'   WLOGP = c(1.8, 2.8, 4.2, 2.3, 5.2),
#'   TPSA = c(40, 80, 120, 60, 150))
#' plotBoiledEgg(d2)
#'
#' ## 3. With P-gp substrate classification
#' d3 <- data.frame(
#'   LogP = c(1.5, 3.0, 4.5, 2.0, 5.5, 3.5, 2.8, 4.0),
#'   TPSA = c(40, 80, 120, 60, 150, 90, 70, 100),
#'   `Pgp substrate` = c("Yes", "No", "Yes", "No", "Yes", "No", "No", "Yes"),
#'   check.names = FALSE)
#' plotBoiledEgg(d3)
#'
#' ## 4. Explicitly choose ALogP polygons
#' plotBoiledEgg(d2, logp_source = "ALogP")
#'
#'
plotBoiledEgg <- function(data, logp_source = NULL, console_stats = TRUE) {

  req_cols <- c("LogP", "TPSA")
  miss <- setdiff(req_cols, names(data))
  if (length(miss) > 0) {
    stop("Missing required columns: ", paste(miss, collapse = ", "),
         call. = FALSE)
  }

  ## Select the appropriate BOILED-Egg polygon based on the LogP source.
  ## Explicit logp_source takes priority; otherwise auto-detect from columns.
  if (is.null(logp_source)) {
    use_wlogp <- "WLOGP" %in% names(data)
  } else {
    use_wlogp <- (logp_source == "WLOGP")
  }
  hia_poly <- if (use_wlogp) .hia_polygon else .hia_polygon_alogp
  bbb_poly <- if (use_wlogp) .bbb_polygon else .bbb_polygon_alogp

  ## Classify points using point-in-polygon
  ## Polygons are stored as (TPSA, LogP) = (x, y)
  data$LogP <- suppressWarnings(as.numeric(data$LogP))
  data$TPSA <- suppressWarnings(as.numeric(data$TPSA))
  logp <- data$LogP
  tpsa <- data$TPSA
  data$HIA <- ..point_in_polygon(tpsa, logp, hia_poly)
  data$BBB <- ..point_in_polygon(tpsa, logp, bbb_poly)

  ## P-gp substrate colours
  if ("Pgp substrate" %in% names(data)) {
    pgp_raw <- tolower(trimws(as.character(data[["Pgp substrate"]])))
    data$PGP <- ifelse(
      is.na(data[["Pgp substrate"]]) | pgp_raw == "",
      "NA",
      ifelse(pgp_raw %in% c("yes", "true", "1"),
             "PGP+",
             "PGP-")
    )
  } else {
    data$PGP <- "NA"
  }

  colores <- c(
    "PGP+" = "#2C7FB8",
    "PGP-" = "#D7301F",
    "NA"   = "grey40"
  )

  ## Convert polygon matrices to data.frames for geom_polygon
  ## Use the selected polygons (WLOGP or ALogP depending on data source)
  hia_df <- data.frame(x = hia_poly[, 1], y = hia_poly[, 2])
  bbb_df <- data.frame(x = bbb_poly[, 1], y = bbb_poly[, 2])

  ## ---- Console output (R console only, not Shiny browser) --------------
  .stats_boiledegg_console(data, use_wlogp, console_stats = console_stats)

  ggplot(data, aes(x = TPSA, y = LogP)) +
    annotate("rect", xmin = 0, xmax = 200, ymin = -2, ymax = 7,
             fill = "#BDBDBD") +
    geom_polygon(data = hia_df, aes(x = x, y = y), inherit.aes = FALSE,
                 fill = "white", colour = NA) +
    geom_polygon(data = bbb_df, aes(x = x, y = y), inherit.aes = FALSE,
                 fill = "#F5D548", colour = NA) +
    geom_point(aes(fill = PGP), shape = 21, colour = "black",
               stroke = .25, size = 2.8) +
    scale_fill_manual(values = colores, name = "P-gp") +
    coord_cartesian(xlim = c(0, 200), ylim = c(-2, 7)) +
    scale_x_continuous(breaks = seq(0, 200, 20)) +
    scale_y_continuous(breaks = -2:7) +
    labs(title = "BOILED-Egg",
         x = expression(TPSA~(ring(A)^2)),
         y = if (use_wlogp) "WLOGP" else "LogP") +
    theme_classic(base_size = 13) +
    theme(panel.grid = element_blank(),
          legend.position = "right",
          plot.title = element_text(hjust = .5, face = "bold"),
          axis.title = element_text(face = "bold"),
          axis.line = element_line(colour = "black"),
          legend.title = element_text(face = "bold"))
}

## ---------------------- Descriptor histograms -----------------------------

#' Molecular weight distribution histogram
#'
#' @param data A data.frame containing a numeric \code{MW} column.
#' @return A \pkg{ggplot2} object.
#' @examples
#' ## 1. Approximately normal distribution (symmetric, mesokurtic)
#' d1 <- data.frame(MW = c(330, 350, 360, 370, 380, 390, 395, 400, 405,
#'   410, 415, 420, 430, 440, 460, 480))
#' plotMW(d1)
#'
#' ## 2. Right-skewed (leptokurtic: most compounds small, few very large)
#' d2 <- data.frame(MW = c(250, 270, 280, 290, 300, 300, 310, 310, 320,
#'   330, 340, 350, 360, 400, 500, 650))
#' plotMW(d2)
#'
#' ## 3. Uniform / platykurtic (flat, no central peak)
#' d3 <- data.frame(MW = c(200, 250, 300, 350, 400, 450, 500, 550, 600,
#'   650, 700, 230, 280, 330, 420, 570))
#' plotMW(d3)
#' @export
plotMW <- function(data) {
  if (!"MW" %in% names(data)) {
    stop("Column 'MW' not found in data.", call. = FALSE)
  }
  data$MW <- suppressWarnings(as.numeric(data$MW))
  x <- data$MW[!is.na(data$MW)]
  if (length(x) < 3) {
    stop("At least 3 non-NA MW values are required to plot the distribution.",
         call. = FALSE)
  }
  n <- length(x)
  m <- mean(x)
  s <- sd(x)
  med <- median(x)
  q1 <- quantile(x, 0.25)
  q3 <- quantile(x, 0.75)
  sw <- .safe_shapiro(x)
  subtitle <- paste0("n = ", n,
                     " | Mean = ", round(m, 1), " \u00B1 ", round(s, 1),
                     " | Median = ", round(med, 1), " (IQR: ", round(q1, 1), "\u2013", round(q3, 1), ")",
                     " | Shapiro-Wilk p = ", if (is.na(sw$p.value)) "n/a" else format.pval(sw$p.value, digits = 3))

  ggplot(data, aes(x = MW)) +
    geom_histogram(bins = 30, fill = "#3366CC", color = "white", na.rm = TRUE) +
    labs(title = "Distribution of Molecular Weight",
         subtitle = subtitle,
         x = "MW (g/mol)", y = "Frequency") +
    theme_minimal(base_size = 13) +
    theme(plot.subtitle = element_text(size = 10))
}

#' TPSA distribution histogram
#'
#' @param data A data.frame containing a numeric \code{TPSA} column.
#' @return A \pkg{ggplot2} object.
#' @examples
#' ## 1. Approximately normal distribution
#' d1 <- data.frame(TPSA = c(40, 50, 55, 60, 65, 70, 75, 80, 85, 90,
#'   95, 100, 110, 120, 130, 140))
#' plotTPSA(d1)
#'
#' ## 2. Right-skewed (leptokurtic: most compounds have low TPSA)
#' d2 <- data.frame(TPSA = c(20, 25, 30, 30, 35, 35, 40, 40, 45, 50,
#'   55, 60, 80, 100, 130, 160))
#' plotTPSA(d2)
#'
#' ## 3. Bimodal (two peaks — two structural families)
#' d3 <- data.frame(TPSA = c(30, 35, 40, 40, 45, 50, 90, 95, 100, 100,
#'   105, 110, 115, 120, 125, 130))
#' plotTPSA(d3)
#' @export
plotTPSA <- function(data) {
  if (!"TPSA" %in% names(data)) {
    stop("Column 'MW' not found in data.", call. = FALSE)
  }
  data$TPSA <- suppressWarnings(as.numeric(data$TPSA))
  x <- data$TPSA[!is.na(data$TPSA)]
  if (length(x) < 3) {
    stop("At least 3 non-NA TPSA values are required to plot the distribution.",
         call. = FALSE)
  }
  n <- length(x)
  m <- mean(x)
  s <- sd(x)
  med <- median(x)
  q1 <- quantile(x, 0.25)
  q3 <- quantile(x, 0.75)
  sw <- .safe_shapiro(x)
  subtitle <- paste0("n = ", n,
                     " | Mean = ", round(m, 1), " \u00B1 ", round(s, 1),
                     " | Median = ", round(med, 1), " (IQR: ", round(q1, 1), "\u2013", round(q3, 1), ")",
                     " | Shapiro-Wilk p = ", if (is.na(sw$p.value)) "n/a" else format.pval(sw$p.value, digits = 3))

  ggplot(data, aes(x = TPSA)) +
    geom_histogram(bins = 30, fill = "#33A02C", color = "white", na.rm = TRUE) +
    labs(title = "Distribution of TPSA", subtitle = subtitle,
         x = expression(TPSA~(ring(A)^2)), y = "Frequency") +
    theme_minimal(base_size = 13)+
    theme(plot.subtitle = element_text(size = 10))
}

#' LogP distribution histogram
#'
#' @param data A data.frame containing a numeric \code{LogP} column.
#' @return A \pkg{ggplot2} object.
#' @examples
#' ## 1. Approximately normal distribution (drug-like range centered ~3)
#' d1 <- data.frame(LogP = c(1.5, 2.0, 2.5, 2.8, 3.0, 3.2, 3.5, 3.8,
#'   4.0, 4.2, 4.5, 5.0, 1.8, 2.2, 3.3, 4.8))
#' plotLogP(d1)
#'
#' ## 2. Left-skewed (most compounds lipophilic, few hydrophilic)
#' d2 <- data.frame(LogP = c(-1, 0, 1, 2, 3, 3.5, 4, 4.5, 5, 5.5,
#'   6, 4.2, 4.8, 5.2, 5.8, 6.5))
#' plotLogP(d2)
#'
#' ## 3. Platykurtic (flat, wide range of lipophilicity)
#' d3 <- data.frame(LogP = c(-2, -1, 0, 1, 2, 3, 4, 5, 6, 7,
#'   -1.5, 0.5, 2.5, 4.5, 6.5, 3.5))
#' plotLogP(d3)
#' @export
plotLogP <- function(data) {
  if (!"LogP" %in% names(data)) {
    stop("Column 'MW' not found in data.", call. = FALSE)
  }
  data$LogP <- suppressWarnings(as.numeric(data$LogP))
  x <- data$LogP[!is.na(data$LogP)]
  if (length(x) < 3) {
    stop("At least 3 non-NA MW values are required to plot the distribution.",
         call. = FALSE)
  }
  n <- length(x)
  m <- mean(x)
  s <- sd(x)
  med <- median(x)
  q1 <- quantile(x, 0.25)
  q3 <- quantile(x, 0.75)
  sw <- .safe_shapiro(x)
  subtitle <- paste0("n = ", n,
                     " | Mean = ", round(m, 1), " \u00B1 ", round(s, 1),
                     " | Median = ", round(med, 1), " (IQR: ", round(q1, 1), "\u2013", round(q3, 1), ")",
                     " | Shapiro-Wilk p = ", if (is.na(sw$p.value)) "n/a" else format.pval(sw$p.value, digits = 3))
  ggplot(data, aes(x = LogP)) +
    geom_histogram(bins = 30, fill = "#E31A1C", color = "white", na.rm = TRUE) +
    labs(title = "Distribution of LogP", subtitle = subtitle,
         x = "LogP", y = "Frequency") +
    theme_minimal(base_size = 13) +
    theme(plot.subtitle = element_text(size = 10))
}

## ---------------------- Radar (physicochemical profile) -------------------
## Compares up to 15 molecules simultaneously on 6 key properties, normalized
## 0-1 against the range observed in the (filtered) dataset. Requires the
## 'fmsb' package.

#' Radar plot of physicochemical profile
#'
#' Compares up to 15 molecules simultaneously on a radar chart using 6 key
#' physicochemical properties, normalized 0-1 against the range observed in
#' the full dataset. Requires the suggested package \pkg{fmsb}.
#'
#' @param data A data.frame with the physicochemical properties.
#' @param id_col Character. Name of the identifier column.
#' @param ids Character vector of molecule identifiers to compare (max 5
#'   recommended).
#' @param props Character vector of property column names to display. Defaults
#'   to \code{MW, LogP, TPSA, #H-bond acceptors, #H-bond donors,
#'   #Rotatable bonds}.
#' @return Invisibly \code{NULL}; called for the side-effect of drawing the
#'   radar chart on the current graphics device.
#' @examples
#' \donttest{
#' ## 1. Compare 3 molecules on default properties
#' d3 <- data.frame(
#'   Name = c("Aspirin", "Ibuprofen", "Caffeine"),
#'   MW = c(180, 206, 194),
#'   LogP = c(1.2, 3.5, 0.1),
#'   TPSA = c(63, 37, 62),
#'   "#H-bond acceptors" = c(4, 1, 6),
#'   "#H-bond donors" = c(1, 0, 0),
#'   "#Rotatable bonds" = c(3, 4, 0),
#'   check.names = FALSE)
#' plotRadar(d3, id_col = "Name", ids = c("Aspirin", "Ibuprofen", "Caffeine"))
#'
#' ## 2. Compare 5 molecules with custom property set
#' d5 <- data.frame(
#'   Name = c("Drug A", "Drug B", "Drug C", "Drug D", "Drug E"),
#'   MW = c(280, 350, 420, 500, 380),
#'   LogP = c(1.5, 2.8, 4.2, 5.5, 3.0),
#'   TPSA = c(90, 60, 40, 30, 75),
#'   "#H-bond acceptors" = c(6, 4, 2, 1, 5),
#'   "#H-bond donors" = c(3, 1, 0, 0, 2),
#'   "#Rotatable bonds" = c(2, 5, 8, 10, 4),
#'   check.names = FALSE)
#' plotRadar(d5, id_col = "Name",
#'           ids = c("Drug A", "Drug B", "Drug C", "Drug D", "Drug E"),
#'           props = c("MW", "LogP", "TPSA", "#H-bond acceptors",
#'                     "#H-bond donors", "#Rotatable bonds"))
#'
#' ## 3. Compare 2 molecules on a subset of properties
#' plotRadar(d3, id_col = "Name",
#'           ids = c("Aspirin", "Caffeine"),
#'           props = c("MW", "LogP", "TPSA"))
#' }
#' @export
#' @references Nakazawa, M. (2019). \emph{fmsb: Functions for Medical
#'   Statistics Book with some Demographic Data}. R package.
plotRadar <- function(data, id_col, ids, props = c(
  "MW", "LogP", "TPSA", "#H-bond acceptors", "#H-bond donors", "#Rotatable bonds"
)) {

  if (!requireNamespace("fmsb", quietly = TRUE)) {
    stop(
      "The 'fmsb' package is required for the radar plot. Install it with: ",
      "install.packages('fmsb')",
      call. = FALSE
    )
  }

  props <- intersect(props, names(data))
  if (length(props) < 3) {
    stop("At least 3 numeric properties are required for the radar plot.",
         call. = FALSE)
  }

  stopifnot(id_col %in% names(data))

  sub <- data[data[[id_col]] %in% ids, c(id_col, props), drop = FALSE]
  sub <- sub[!duplicated(sub[[id_col]]), ]

  if (nrow(sub) == 0) {
    stop("No molecules were found with the selected identifiers.",
         call. = FALSE)
  }

  ## Normalize 0-1 against the range of the full dataset (not just the
  ## selection) so the radar is comparable across selections.
  ranges <- vapply(data[props], function(x) range(x, na.rm = TRUE),
                   numeric(2))

  norm <- sub
  for (p in props) {
    rmin <- ranges[1, p]
    rmax <- ranges[2, p]
    norm[[p]] <- if (rmax > rmin) {
      (sub[[p]] - rmin) / (rmax - rmin)
    } else {
      0.5
    }
  }

  radar_df <- rbind(
    setNames(as.data.frame(matrix(1, nrow = 1, ncol = length(props))), props),
    setNames(as.data.frame(matrix(0, nrow = 1, ncol = length(props))), props),
    norm[props]
  )
  rownames(radar_df) <- c("max", "min", as.character(norm[[id_col]]))

  colors <- rainbow(nrow(norm), s = 0.7, v = 0.85)

  fmsb::radarchart(
    radar_df,
    pcol = colors,
    plwd = 2,
    cglcol = "grey80",
    cglty = 1,
    axislabcol = "grey40",
    vlcex = 0.9,
    title = "Physicochemical profile (radar)"
  )

  legend(
    "topright",
    legend = as.character(norm[[id_col]]),
    col = colors,
    lty = 1, lwd = 2, bty = "n", cex = 0.8
  )

  invisible(NULL)
}

## --------------------------- Tanimoto / AGNES -----------------------------
## Structural similarity clustering using extended fingerprints and the
## AGNES hierarchical clustering algorithm. Requires rcdk, fingerprint and
## cluster.

#' Tanimoto / AGNES structural similarity dendrogram
#'
#' Parses SMILES strings, computes extended fingerprints, builds a Tanimoto
#' similarity matrix and clusters the molecules with AGNES. Requires the
#' suggested packages \pkg{rcdk}, \pkg{fingerprint} and \pkg{cluster}, plus a
#' working Java JDK (for \pkg{rcdk}).
#'
#' @param data A data.frame containing a SMILES column.
#' @param smiles_col Character. Name of the SMILES column.
#' @param label_col Character. Name of the column to use as dendrogram labels,
#'   or \code{NULL} to use the SMILES themselves.
#' @param max_n Integer. Maximum number of molecules to include. Default 40.
#' @param method Character. AGNES linking method: one of \code{"average"},
#'   \code{"complete"}, \code{"single"}, \code{"ward"}. Default
#'   \code{"average"}.
#' @param k Integer. Number of clusters to highlight with coloured rectangles
#'   on the dendrogram. Set to 0 to disable. Default \code{4}.
#' @param dendro_style Character. Dendrogram orientation: one of
#'   \code{"vertical"} (default), \code{"horizontal"}.
#' @param line_width Numeric. Branch line width. Default \code{1.5}.
#' @param label_size Numeric. Label font size (cex). Default \code{0.8}.
#' @param palette Character. Colour palette for cluster branches and labels.
#'   One of \code{"default"}, \code{"viridis"}, \code{"magma"}, \code{"inferno"},
#'   \code{"RdBu"}, \code{"Set1"}, \code{"Set2"}, \code{"Dark2"},
#'   \code{"Spectral"}. Default \code{"default"}.
#' @return Invisibly the Tanimoto similarity matrix.
#' @examples
#' \donttest{
#' ## 1. Basic: 5 simple molecules with average linkage (UPGMA)
#' d1 <- data.frame(
#'   Name = c("ethanol", "aspirin", "benzene", "toluene", "phenol"),
#'   SMILES = c("CCO", "CC(=O)Oc1ccccc1C(=O)O", "c1ccccc1",
#'             "Cc1ccccc1", "Oc1ccccc1"),
#'   stringsAsFactors = FALSE)
#' plotTanimoto(d1, smiles_col = "SMILES", label_col = "Name")
#'
#' ## 2. Drug-like molecules: NSAIDs + xanthines + aromatics (10 molecules)
#' d2 <- data.frame(
#'   Name = c("Aspirin", "Ibuprofen", "Paracetamol", "Naproxen",
#'            "Caffeine", "Theophylline",
#'            "Benzene", "Toluene", "Phenol", "Aniline"),
#'   SMILES = c(
#'     "CC(=O)Oc1ccccc1C(=O)O",
#'     "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
#'     "CC(=O)Nc1ccc(O)cc1",
#'     "COc1ccc2cc(C(C)C(=O)O)ccc2c1",
#'     "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
#'     "Cn1cnc2c1c(=O)[nH]c(=O)n2C",
#'     "c1ccccc1",
#'     "Cc1ccccc1",
#'     "Oc1ccccc1",
#'     "Nc1ccccc1"),
#'   stringsAsFactors = FALSE)
#'
#' ## 2a. Average linkage (UPGMA) — balanced clustering
#' plotTanimoto(d2, smiles_col = "SMILES", label_col = "Name",
#'              method = "average")
#'
#' ## 2b. Complete linkage — tight, compact clusters
#' plotTanimoto(d2, smiles_col = "SMILES", label_col = "Name",
#'              method = "complete")
#'
#' ## 2c. Single linkage — chaining effect (nearest neighbour)
#' plotTanimoto(d2, smiles_col = "SMILES", label_col = "Name",
#'              method = "single")
#'
#' ## 2d. Ward linkage — minimizes within-cluster variance
#' plotTanimoto(d2, smiles_col = "SMILES", label_col = "Name",
#'              method = "ward")
#'
#' ## 3. Without names — uses SMILES as labels (6 molecules)
#' d3 <- data.frame(
#'   SMILES = c("CCO", "CC(C)O", "c1ccccc1", "Cc1ccccc1",
#'              "Oc1ccccc1", "CC(=O)c1ccccc1"),
#'   stringsAsFactors = FALSE)
#' plotTanimoto(d3, smiles_col = "SMILES")
#'
#' ## 4. Large dataset with max_n limit (only first 8 of 12 are plotted)
#' d4 <- data.frame(
#'   Name = c("M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8",
#'            "M9", "M10", "M11", "M12"),
#'   SMILES = c(
#'     "CCO", "CC(C)O", "CCC(C)O", "CCCCO",
#'     "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1", "CCCc1ccccc1",
#'     "Oc1ccccc1", "CC(=O)c1ccccc1", "Oc1ccc(O)cc1", "Cc1ccc(O)cc1"),
#'   stringsAsFactors = FALSE)
#' plotTanimoto(d4, smiles_col = "SMILES", label_col = "Name", max_n = 8)
#' }
#' @export
#' @references Willett, P., Barnard, J. M., & Downs, G. M. (1998). Chemical
#'   similarity searching. \emph{Journal of Chemical Information and Computer
#'   Sciences}, 38(6), 983-996.
plotTanimoto <- function(data, smiles_col, label_col = NULL,
                         max_n = 40, method = "average", k = 4,
                         dendro_style = "vertical",
                         line_width = 1.5, label_size = 0.8,
                         palette = "default") {

  if (!requireNamespace("rcdk", quietly = TRUE)) {
    stop("This plot requires the 'rcdk' package:\n",
         "  install.packages('rcdk')", call. = FALSE)
  }
  if (!requireNamespace("fingerprint", quietly = TRUE)) {
    stop("This plot requires the 'fingerprint' package:\n",
         "  install.packages('fingerprint')", call. = FALSE)
  }
  if (!requireNamespace("cluster", quietly = TRUE)) {
    stop("This plot requires the 'cluster' package.", call. = FALSE)
  }

  stopifnot(smiles_col %in% names(data))

  smiles <- trimws(as.character(data[[smiles_col]]))
  if (!is.null(label_col) && label_col %in% names(data)) {
    labels <- trimws(as.character(data[[label_col]]))
  } else {
    labels <- smiles
  }

  valid <- !is.na(smiles) & nzchar(smiles)
  smiles <- smiles[valid]
  labels <- labels[valid]

  if (length(smiles) > max_n) {
    idx <- seq_len(max_n)
    smiles <- smiles[idx]
    labels <- labels[idx]
  }

  mols <- rcdk::parse.smiles(smiles)
  ok <- !vapply(mols, is.null, logical(1))
  if (any(!ok)) {
    warning(sum(!ok), " SMILES could not be parsed and were omitted.")
    smiles <- smiles[ok]
    labels <- labels[ok]
    mols   <- mols[ok]
  }

  if (length(mols) < 3) {
    stop("At least 3 valid SMILES are required for Tanimoto/AGNES.",
         call. = FALSE)
  }

  labels <- make.unique(labels)

  fps <- lapply(mols, rcdk::get.fingerprint, type = "extended")

  sim_mat <- fingerprint::fp.sim.matrix(fps, method = "tanimoto")
  rownames(sim_mat) <- labels
  colnames(sim_mat) <- labels

  dist_mat <- as.dist(1 - sim_mat)

  agnes_fit <- cluster::agnes(dist_mat, method = method)

  ac_coeff <- agnes_fit$ac   # Agglomerative Coefficient

  ## ---- Dendrogram plotting with dendextend / ape -----------------------
  hclust_fit <- as.hclust(agnes_fit)
  n_mols <- length(labels)

  ## Guard for k
  k <- suppressWarnings(as.integer(k[1]))
  if (is.na(k) || k < 2) k <- 0L
  if (k > 0) {
    k <- min(k, n_mols - 1,10)
    k <- max(k, 2)
  }

  ## Guard for dendro_style
  dendro_style <- if (is.null(dendro_style) || length(dendro_style) == 0 ||
                      is.na(dendro_style[1]) || dendro_style[1] == "")
    "vertical" else dendro_style[1]

  ## Guard for line_width and label_size
  line_width <- suppressWarnings(as.numeric(line_width[1]))
  if (is.na(line_width) || line_width <= 0) line_width <- 1.5
  label_size <- suppressWarnings(as.numeric(label_size[1]))
  if (is.na(label_size) || label_size <= 0) label_size <- 0.8

  ## Guard for palette
  if (is.null(palette) || length(palette) == 0 || is.na(palette[1]) || palette[1] == "")
    palette <- "default"

  ## Cluster colours from palette
  if (k > 0) {
    pal_colors <- .get_heatmap_palette(palette)
    cluster_colors <- pal_colors[round(seq(1, length(pal_colors), length.out = k))]
  } else {
    cluster_colors <- NULL
  }
  axis_label <- switch(method,
                       "ward" = "Ward merge height",
                       "Linkage distance (1 - Tanimoto)"
  )
  title_str <- paste0("AGNES (", method, ") on Tanimoto similarity")

  ## ---- Vertical or Horizontal (dendextend) -----------------------------
  if (dendro_style %in% c("vertical", "horizontal") &&
      requireNamespace("dendextend", quietly = TRUE)) {

    dend <- as.dendrogram(hclust_fit)

    ## Customize
    dend <- dendextend::set(dend, "branches_lwd", line_width)
    dend <- dendextend::set(dend, "labels_cex", label_size)

    if (k > 0) {
      dend <- dendextend::color_branches(dend, k = k, col = cluster_colors)
      dend <- dendextend::color_labels(dend, k = k, col = cluster_colors)
    }

    horiz <- (dendro_style == "horizontal")

    op <- par(mar = c(5, 4, 4, 8))
    on.exit(par(op))

    plot(dend, horiz = horiz, main = title_str,
         xlab = if (horiz) axis_label else "",
         ylab = if (horiz) "" else axis_label)

    ## ---- Fallback: base R (no dendextend/ape) ----------------------------
  } else {

    op <- par(mar = c(7, 4, 4, 2))
    on.exit(par(op))

    plot(hclust_fit, labels = labels, main = title_str,
         xlab = "", ylab = axis_label, sub = "",
         hang = -1, cex = label_size)

    if (k > 0) {
      rect.hclust(hclust_fit, k = k, border = cluster_colors)
    }
  }

  ## ---- Legend (horizontal, below plot) ---------------------------------
  if (k > 0) {
    legend("topright", legend = paste("Cluster", 1:k),
           fill = cluster_colors, border = NA, bty = "n",
           horiz = TRUE, cex = 0.7, xpd = TRUE, inset = c(0, -0.05))
  }
  invisible(sim_mat)
}

## ---------------------------------------------------------------------------
## Internal: console output for correlation heatmap
## @keywords internal
.stats_corr_console <- function(cor_df, method_label, n_vars, n_obs,
                                console_stats = TRUE) {

  if (!console_stats || !interactive() ||
      !requireNamespace("cli", quietly = TRUE))
    return(invisible(NULL))

  cli::cli_h1(paste0("Correlation Heatmap (", method_label, ")"))
  cli::cli_text("{.strong Variables:} {n_vars}    {.strong Observations:} {n_obs}")
  cli::cli_text("")

  ## Extract off-diagonal pairs (i != j)
  off_diag <- cor_df[cor_df$Var1 != cor_df$Var2, , drop = FALSE]
  off_diag <- off_diag[!is.na(off_diag$Correlation), , drop = FALSE]

  ## Sort by absolute correlation, descending
  off_diag <- off_diag[order(-abs(off_diag$Correlation)), , drop = FALSE]

  ## Take top correlations with |r| >= 0.3
  top <- off_diag[abs(off_diag$Correlation) >= 0.3, , drop = FALSE]

  cli::cli_h3("Top Correlations (|r| \u2265 0.3)")
  if (nrow(top) > 0) {
    for (i in seq_len(min(nrow(top), 10))) {
      r_val <- top$Correlation[i]
      p_val <- top$p_value[i]
      sig <- if (is.na(p_val)) "" else if (p_val < 0.001) "***" else if (p_val < 0.01) "**" else if (p_val < 0.05) "*" else ""
      direction <- if (r_val > 0) "+" else ""
      cli::cli_text("  {top$Var1[i]}  vs  {top$Var2[i]}:  r = {direction}{round(r_val,2)} {sig}")
    }
  } else {
    cli::cli_alert_info("No correlations with |r| \u2265 0.3 detected.")
  }
  cli::cli_text("")

  ## Collinearity warning
  collinear <- off_diag[abs(off_diag$Correlation) >= 0.7 &
                          !is.na(off_diag$p_value) & off_diag$p_value < 0.05, ,
                        drop = FALSE]
  cli::cli_h3("Collinearity Check")
  if (nrow(collinear) > 0) {
    cli::cli_alert_warning("{nrow(collinear)} pair(s) with |r| \u2265 0.7 and p < 0.05:")
    for (i in seq_len(nrow(collinear))) {
      cli::cli_text("    {collinear$Var1[i]} vs {collinear$Var2[i]}:  r = {round(collinear$Correlation[i],2)}")
    }
    cli::cli_text("  \u2192 Consider removing one variable before QSAR modelling.")
  } else {
    cli::cli_alert_success("No strong collinearity detected (|r| < 0.7 for all pairs).")
  }
  cli::cli_text("")

  ## Interpretation
  cli::cli_h3("Interpretation")
  cli::cli_text("  {.field Blue} = negative correlation, {.field red} = positive correlation.")
  cli::cli_text("  Significance: * p<0.05, ** p<0.01, *** p<0.001")
  ref <- if (method_label == "Spearman")
    "Spearman (1904). Am. J. Psychol. 15(1):72-101."
  else
    "Pearson (1895). Proc. R. Soc. Lond. 58:240-242."
  cli::cli_alert_info("{.emph Reference:} {ref}")

  invisible(NULL)
}

## ---------------------------------------------------------------------------
## Internal: console output for PERMANOVA (works with existing adonis2 result)
## @param perm_fit The adonis2 result object (from vegan::adonis2())
## @param groups The grouping variable (factor or character)
## @param scaled_data The scaled descriptor matrix (for post-hoc)
## @param permutations Integer. Default 999.
## @param distance Character. Default "euclidean".
## @param plot_name Character. For the title.
## @param method_name Character. Method description.
## @param scale_info Character. Scaling description.
## @keywords internal
.stats_permanova_console <- function(perm_fit, groups, scaled_data,
                                     permutations = 999, distance = "euclidean",
                                     plot_name, method_name, scale_info,
                                     console_stats = TRUE) {

  if (!console_stats || !interactive() ||
      !requireNamespace("cli", quietly = TRUE))
    return(invisible(NULL))

  if (is.null(perm_fit))
    return(invisible(NULL))

  groups <- as.factor(groups)
  n_groups <- nlevels(groups)
  n_obs <- nrow(scaled_data)
  perm_r2 <- perm_fit$R2[1]
  perm_f  <- perm_fit$F[1]
  perm_p  <- perm_fit$`Pr(>F)`[1]

  cli::cli_h1(paste0(plot_name, " \u00b7 PERMANOVA"))
  cli::cli_text("{.strong Method:} {method_name}")
  cli::cli_text("{.strong Scaling:} {scale_info}")
  cli::cli_text("{.strong Distance:} {distance}    {.strong Permutations:} {permutations}")
  groups_str <- paste0(levels(groups), "=", as.integer(table(groups)), collapse = ", ")
  cli::cli_text("{.strong n:} {n_obs} ({n_groups} groups: {groups_str})")
  cli::cli_text("")

  cli::cli_h3("PERMANOVA (Anderson 2001)")
  cli::cli_text("  R\u00b2 = {round(perm_r2, 3)}    F = {round(perm_f, 2)}    p = {format.pval(perm_p, digits=3)}")
  cli::cli_text("  Effect size: R\u00b2 = {round(perm_r2 * 100, 1)}% of variance explained by group")
  cli::cli_text("")

  cli::cli_h3("Interpretation")
  if (perm_p < 0.05) {
    cli::cli_alert_success("p < 0.05 \u2192 groups occupy significantly different regions of the descriptor space.")
  } else {
    cli::cli_alert_info("p \u2265 0.05 \u2192 no significant difference among groups.")
  }
  cli::cli_text("")

  ## Dispersion test (betadisper)
  if (requireNamespace("vegan", quietly = TRUE)) {
    cli::cli_h3("Dispersion Check (betadisper)")
    tryCatch({
      groups_f <- as.factor(groups)
      bd_fit <- vegan::betadisper(dist(scaled_data, method = distance), groups_f)
      bd_anova <- anova(bd_fit)
      bd_p <- bd_anova$`Pr(>F)`[1]
      if (bd_p < 0.05) {
        cli::cli_alert_warning("Significant dispersion difference (p = {format.pval(bd_p, digits=3)}). ",
                               "PERMANOVA result may reflect unequal variances, ",
                               "not just centroid separation.")
      } else {
        cli::cli_alert_success("No significant dispersion difference (p = {format.pval(bd_p, digits=3)}). ",
                               "PERMANOVA assumption of homogeneous dispersions is met.")
      }
    }, error = function(e) {
      cli::cli_alert_info("Dispersion test could not be computed.")
    })
    cli::cli_text("")
  }

  ## Post-hoc: pairwise PERMANOVA (only if significant and >= 3 groups)
  if (n_groups >= 3 && perm_p < 0.05) {
    cli::cli_h3("Post-hoc \u2014 pairwise PERMANOVA (Holm correction)")
    lvls <- levels(groups)
    pairs <- combn(lvls, 2, simplify = FALSE)
    p_vals <- numeric(length(pairs))
    r2_vals <- numeric(length(pairs))
    for (i in seq_along(pairs)) {
      pr <- pairs[[i]]
      idx <- groups %in% pr
      sub_data <- scaled_data[idx, , drop = FALSE]
      sub_groups <- droplevels(groups[idx])
      if (nrow(sub_data) < 3 || nlevels(sub_groups) < 2) {
        p_vals[i] <- NA; r2_vals[i] <- NA; next
      }
      sub_dist <- dist(sub_data, method = distance)
      sub_fit <- vegan::adonis2(sub_dist ~ sub_groups, permutations = permutations)
      p_vals[i] <- sub_fit$`Pr(>F)`[1]
      r2_vals[i] <- sub_fit$R2[1]
    }
    p_adj <- p.adjust(p_vals, method = "holm")
    for (i in seq_along(pairs)) {
      pv <- p_adj[i]
      sig <- if (is.na(pv)) "ns" else if (pv < 0.001) "***" else if (pv < 0.01) "**" else if (pv < 0.05) "*" else "ns"
      cli::cli_text("  {pairs[[i]][1]} vs {pairs[[i]][2]}:  R\u00b2={round(r2_vals[i],2)}  p = {format.pval(pv, digits=3)} {sig}")
    }
    cli::cli_text("")
  } else if (n_groups >= 3) {
    cli::cli_h3("Post-hoc")
    cli::cli_alert_info("Not performed \u2014 PERMANOVA not significant (p \u2265 0.05).")
    cli::cli_text("")
  }

  cli::cli_alert_info("{.emph Reference:} Anderson (2001). Austral Ecol. 26:32-46.")
  invisible(NULL)
}

## --------------------------- Correlation Heatmap --------------------------
## Heatmap of correlations between key physicochemical properties; useful to
## detect collinearity before SAR/QSAR modelling.

#' Correlation heatmap of physicochemical properties
#'
#' Produces a heatmap of the correlation (Pearson or Spearman) between key
#' physicochemical properties, with significance asterisks in each cell.
#'
#' @param data A data.frame with numeric property columns.
#' @param props Character vector of property column names. Defaults to a set
#'   of common descriptors.
#' @param method Character. Correlation method: one of \code{"pearson"}
#'   (default) or \code{"spearman"}.
#' @param console_stats Logical. If \code{TRUE} (default), print detailed
#'   statistical results to the R console. Set to \code{FALSE} to suppress.
#' @return A \pkg{ggplot2} object.
#' @examples
#' ## 1. Default: Pearson correlation with significance asterisks
#' d <- data.frame(
#'   MW = c(300, 400, 500, 350, 450, 380, 420, 480),
#'   LogP = c(2, 3, 4, 2.5, 3.5, 2.8, 3.2, 3.8),
#'   TPSA = c(60, 80, 100, 70, 90, 65, 75, 95),
#'   MR = c(70, 90, 110, 80, 100, 75, 85, 105))
#' plotCorrHeatmap(d)
#'
#' ## 2. Spearman rank correlation
#' plotCorrHeatmap(d, method = "spearman")
#'
#' ## 3. Custom property set
#' plotCorrHeatmap(d, props = c("MW", "LogP", "TPSA"))
#'
#' ## 4. Suppress console statistics
#' plotCorrHeatmap(d, console_stats = FALSE)
#' @export
plotCorrHeatmap <- function(data, props = c(
  "MW", "LogP", "TPSA", "MR",
  "#H-bond acceptors", "#H-bond donors", "#Rotatable bonds", "#Heavy atoms"
), method = "pearson", console_stats = TRUE) {

  ## Guard for method parameter (handles NULL from Shiny inputs)
  if (is.null(method) || length(method) == 0 || is.na(method[1]) || method[1] == "")
    method <- "pearson"
  method <- match.arg(method[1], c("pearson", "spearman"))

  props <- intersect(props, names(data))
  if (length(props) < 2) {
    stop("At least 2 numeric properties are required for the heatmap.",
         call. = FALSE)
  }

  ## Coerce to numeric explicitly and remove zero-variance columns
  num_data <- as.data.frame(
    lapply(data[, props, drop = FALSE],
           function(x) suppressWarnings(as.numeric(as.character(x)))),
    stringsAsFactors = FALSE
  )
  names(num_data) <- props

  col_vars <- sapply(num_data, var, na.rm = TRUE)
  zero_var <- names(num_data)[is.na(col_vars) | col_vars == 0]
  if (length(zero_var) > 0) {
    num_data <- num_data[, !(names(num_data) %in% zero_var), drop = FALSE]
  }
  if (ncol(num_data) < 2) {
    stop("After removing zero-variance columns, fewer than 2 variables remain.",
         call. = FALSE)
  }

  ## Correlation matrix with selected method
  cor_mat <- cor(num_data, use = "pairwise.complete.obs", method = method)

  ## Significance testing for each pair via cor.test
  n_vars <- ncol(num_data)
  p_mat <- matrix(NA_real_, n_vars, n_vars)
  for (i in seq_len(n_vars)) {
    for (j in seq_len(n_vars)) {
      if (i == j) {
        p_mat[i, j] <- 0
      } else if (i < j) {
        # DESPUÉS
        ct <- suppressWarnings(
          tryCatch(cor.test(num_data[[i]], num_data[[j]], method = method),
                   error = function(e) list(p.value = NA_real_))
        )
        p_mat[i, j] <- ct$p.value
        p_mat[j, i] <- ct$p.value
      }
    }
  }

  cor_df <- as.data.frame(as.table(cor_mat))
  names(cor_df) <- c("Var1", "Var2", "Correlation")

  ## Replace NaN with NA for cleaner display
  cor_df$Correlation[is.nan(cor_df$Correlation)] <- NA

  ## Add p-values
  p_df <- as.data.frame(as.table(p_mat))
  cor_df$p_value <- p_df$Freq

  ## Significance asterisks
  sig_stars <- function(p) {
    if (is.na(p)) return("")
    if (p < 0.001) return("***")
    if (p < 0.01) return("**")
    if (p < 0.05) return("*")
    return("")
  }
  cor_df$Sig <- sapply(cor_df$p_value, sig_stars)

  ## Format label: r value + significance asterisks
  cor_df$Label <- ifelse(is.na(cor_df$Correlation), "N/A",
                         paste0(sprintf("%.2f", cor_df$Correlation),
                                cor_df$Sig))

  method_label <- switch(method, spearman = "Spearman", "Pearson")

  ## ---- Console output (R console only, not Shiny browser) --------------
  .stats_corr_console(cor_df, method_label, n_vars, nrow(num_data),
                      console_stats = console_stats)

  ggplot(cor_df, aes(x = Var1, y = Var2, fill = Correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Label), size = 3, na.rm = TRUE) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-1, 1), na.value = "grey90") +
    labs(title = paste0("Correlation between physicochemical properties (",
                        method_label, ")"),
         subtitle = "Significance: * p<0.05, ** p<0.01, *** p<0.001",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right",
          legend.title = element_text(face = "bold", size = 10),
          legend.text = element_text(size = 9),
          plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 10, color = "grey30"))
}

## --------------------------- PCA (chemical space) -------------------------

#' Principal Component Analysis (PCA) chemical space plot
#'
#' Computes a PCA on the selected numeric physicochemical variables and
#' produces a scatterplot of the first two principal components, optionally
#' coloured by a grouping variable, with 95% confidence ellipses, observation
#' labels and variable loading arrows. Labels require the suggested package
#' \pkg{ggrepel}.
#'
#' @param data A data.frame with numeric property columns.
#' @param variables Character vector of numeric column names to use in the
#'   PCA. If \code{NULL}, a default set of common descriptors is used.
#' @param color_by Character. Name of the column to colour points by, or
#'   \code{"None"} for a single colour.
#' @param label_by Character. Name of the column to use as point labels, or
#'   \code{"None"} for no labels.
#' @param scale_data Logical. Whether to scale variables to unit variance
#'   before the PCA. Default \code{TRUE}.
#' @param ellipse Logical. Whether to draw 95% confidence ellipses per group.
#'   Default \code{TRUE}.
#' @param console_stats Logical. If \code{TRUE} (default), print detailed
#'   statistical results to the R console. Set to \code{FALSE} to suppress.
#' @param permutations Integer. Number of permutations for PERMANOVA.
#'   Default \code{999}. Use \code{9999} for publication quality.
#' @return A \pkg{ggplot2} object.
#' @examples
#' \donttest{
#' ## 1. Basic PCA with grouping and 95% confidence ellipses
#' d <- data.frame(
#'   MW = c(300, 400, 500, 350, 450, 380, 320, 420, 480, 360),
#'   LogP = c(2, 3, 4, 2.5, 3.5, 2.8, 2.2, 3.2, 3.8, 2.6),
#'   TPSA = c(60, 80, 100, 70, 90, 65, 55, 75, 95, 68),
#'   group = rep(c("A", "B"), each = 5))
#' plotPCA(d, variables = c("MW", "LogP", "TPSA"), color_by = "group")
#'
#' ## 2. With compound labels (requires ggrepel)
#' d$Name <- c("C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C9", "C10")
#' plotPCA(d, variables = c("MW", "LogP", "TPSA"),
#'         color_by = "group", label_by = "Name")
#'
#' ## 3. Without scaling (centered only)
#' plotPCA(d, variables = c("MW", "LogP", "TPSA"),
#'         color_by = "group", scale_data = FALSE)
#'
#' ## 4. Suppress console statistics
#' plotPCA(d, variables = c("MW", "LogP", "TPSA"),
#'         color_by = "group", console_stats = FALSE)
#' }
#'
#' @export
plotPCA <- function(data, variables = NULL, color_by = "None",
                    label_by = "None", scale_data = TRUE, ellipse = TRUE,
                    console_stats = TRUE, permutations = 999) {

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

  ## Re-check that variables are actually numeric
  numeric_vars <- variables[sapply(data[variables], is.numeric)]
  if (length(numeric_vars) < 2) {
    stop("Not enough numeric variables available.", call. = FALSE)
  }

  ## Extract PCA data: explicitly coerce to numeric to avoid issues with
  ## factors or mixed-type columns that report is.numeric = TRUE
  pca_data <- as.data.frame(
    lapply(data[, numeric_vars, drop = FALSE],
           function(x) suppressWarnings(as.numeric(as.character(x)))),
    stringsAsFactors = FALSE
  )
  names(pca_data) <- numeric_vars

  ## Remove rows with NA values
  cc <- complete.cases(pca_data)
  pca_data <- pca_data[cc, , drop = FALSE]

  if (nrow(pca_data) < 3) {
    stop("Too few observations to compute a PCA.", call. = FALSE)
  }

  ## Remove zero-variance columns -- these cause scale() to divide by 0,
  ## which triggers the "length of 'scale'" error in prcomp
  col_vars <- sapply(pca_data, var, na.rm = TRUE)
  zero_var_cols <- names(pca_data)[is.na(col_vars) | col_vars == 0]
  if (length(zero_var_cols) > 0) {
    pca_data <- pca_data[, !(names(pca_data) %in% zero_var_cols), drop = FALSE]
    numeric_vars <- setdiff(numeric_vars, zero_var_cols)
  }
  if (length(numeric_vars) < 2) {
    stop("After removing zero-variance columns, fewer than 2 variables remain. ",
         "Please select different variables.", call. = FALSE)
  }

  ## Also keep the color/label columns aligned with the filtered rows
  df_aux <- data[cc, , drop = FALSE]

  ## Compute PCA -- wrap in tryCatch as a safety net
  pca <- tryCatch(
    prcomp(pca_data, center = TRUE, scale. = scale_data),
    error = function(e) {
      ## If scaling fails, retry without scaling
      prcomp(pca_data, center = TRUE, scale. = FALSE)
    }
  )

  scores <- as.data.frame(pca$x)

  ## Use isTRUE() to safely handle NA values in color_by / label_by
  ## (input selects can return NA before a choice is made)
  if (!is.null(color_by) && !is.na(color_by) && color_by != "None" &&
      color_by %in% names(df_aux)) {
    scores$Colour <- df_aux[[color_by]]
  } else {
    scores$Colour <- factor("Compounds")
  }

  if (!is.null(label_by) && !is.na(label_by) && label_by != "None" &&
      label_by %in% names(df_aux)) {
    scores$Label <- ifelse(is.na(df_aux[[label_by]]), "",
                           as.character(df_aux[[label_by]]))
  } else {
    scores$Label <- ""
  }

  loadings <- as.data.frame(pca$rotation)
  loadings$Variable <- rownames(loadings)

  ## Scale the loading arrows to fit the plot; handle edge cases where
  ## the range is zero (all loadings identical for a PC)
  range_pc1_scores <- max(scores$PC1) - min(scores$PC1)
  range_pc2_scores <- max(scores$PC2) - min(scores$PC2)
  range_pc1_load <- max(loadings$PC1) - min(loadings$PC1)
  range_pc2_load <- max(loadings$PC2) - min(loadings$PC2)

  mult <- if (range_pc1_load > 0 && range_pc2_load > 0) {
    min(range_pc1_scores / range_pc1_load, range_pc2_scores / range_pc2_load)
  } else if (range_pc1_load > 0) {
    range_pc1_scores / range_pc1_load
  } else if (range_pc2_load > 0) {
    range_pc2_scores / range_pc2_load
  } else {
    1
  }
  mult <- mult * 0.35
  loadings$PC1 <- loadings$PC1 * mult
  loadings$PC2 <- loadings$PC2 * mult

  var_exp <- summary(pca)$importance[2, ]
  xlabel <- paste0("PC1 (", round(var_exp[1] * 100, 1), "%)")
  ylabel <- paste0("PC2 (", round(var_exp[2] * 100, 1), "%)")



  ## PERMANOVA y R2 (only when a valid grouping variable is selected)
  perm_fit <- NULL
  cum_r2 <- round(summary(pca)$importance[3, 2], 3)
  has_group <- !is.null(color_by) && !is.na(color_by) && color_by != "None" &&
    color_by %in% names(df_aux)
  if (has_group && requireNamespace("vegan", quietly = TRUE)) {
    ## adonis2() cannot handle NA in the grouping variable: drop those rows
    grp_ok  <- !is.na(df_aux[[color_by]])
    pca_sub <- pca_data[grp_ok, , drop = FALSE]
    grp_sub <- factor(df_aux[[color_by]][grp_ok])
    if (nrow(pca_sub) >= 3 && nlevels(droplevels(grp_sub)) >= 2) {
      scaled_for_perm <- if (scale_data) scale(pca_sub) else as.matrix(pca_sub)
      scaled_for_perm[is.nan(scaled_for_perm) | is.infinite(scaled_for_perm)] <- 0
      perm_fit <- tryCatch(
        vegan::adonis2(dist(scaled_for_perm) ~ grp_sub,
                       permutations = permutations),
        error = function(e) NULL
      )
    }
  }
  if (!is.null(perm_fit)) {
    perm_r2 <- round(perm_fit$R2[1], 3)
    perm_f  <- round(perm_fit$F[1], 2)
    perm_p  <- perm_fit$`Pr(>F)`[1]
    subtitle <- paste0("Cumulative R\u00B2 = ", cum_r2,
                       " | PERMANOVA: R\u00B2 = ", perm_r2,
                       ", F = ", perm_f,
                       ", p = ", format.pval(perm_p, digits = 3))
  } else {
    subtitle <- paste0("Cumulative R\u00B2 = ", cum_r2)
  }

  g <- ggplot(scores, aes(PC1, PC2, colour = Colour)) +
    geom_point(size = 3, alpha = .9) +
    labs(title = "Chemical Space (PCA)", x = xlabel, y = ylabel, colour = NULL,
         subtitle = subtitle) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face = "bold", hjust = .5))

  ## Only draw ellipses if there are multiple groups AND each group has
  ## at least 3 points (otherwise stat_ellipse fails with "Too few points")
  if (ellipse && length(unique(scores$Colour)) > 1) {
    group_sizes <- table(scores$Colour)
    if (all(group_sizes >= 3)) {
      g <- g + stat_ellipse(level = .95, linewidth = .7)
    }
  }

  if (any(scores$Label != "")) {
    if (!requireNamespace("ggrepel", quietly = TRUE)) {
      warning("The 'ggrepel' package is required for non-overlapping labels; ",
              "install it with install.packages('ggrepel'). Labels will be ",
              "drawn with geom_text instead.")
      g <- g + geom_text(aes(label = Label), size = 3, show.legend = FALSE)
    } else {
      g <- g + ggrepel::geom_text_repel(
        aes(label = Label), size = 3, max.overlaps = 50, show.legend = FALSE
      )
    }
  }

  ## Loading arrows -- remove any rows with NA to avoid "Removed rows" warnings
  loadings_clean <- loadings[complete.cases(loadings[, c("PC1", "PC2")]), ,
                             drop = FALSE]

  g <- g +
    geom_segment(
      data = loadings_clean,
      aes(x = 0, y = 0, xend = PC1, yend = PC2),
      inherit.aes = FALSE,
      arrow = arrow(length = unit(0.25, "cm")),
      colour = "grey35"
    ) +
    geom_text(
      data = loadings_clean,
      aes(PC1, PC2, label = Variable),
      inherit.aes = FALSE,
      colour = "black", fontface = "bold", size = 4
    )


    ## ---- Console output (R console only, toggleable via UI) -------------
  if (has_group && !is.null(perm_fit)) {
    .stats_permanova_console(perm_fit, df_aux[[color_by]], pca_data,
                             permutations = permutations, distance = "euclidean",
                             plot_name = "PCA \u00b7 Chemical Space",
                             method_name = "Principal Component Analysis (prcomp)",
                             scale_info = if (scale_data) "z-score (center=TRUE, scale.=TRUE)" else "centered only",
                             console_stats = console_stats)
  }

  g
}

## --------------------------- t-SNE (chemical space) -----------------------

#' t-SNE chemical space plot
#'
#' Computes a 2-dimensional t-SNE embedding of the selected numeric
#' physicochemical variables and produces a scatterplot, optionally coloured
#' and labelled. Requires the suggested packages \pkg{Rtsne} and
#' \pkg{ggrepel}.
#'
#' @param data A data.frame with numeric property columns.
#' @param variables Character vector of numeric column names to use.
#' @param color_by Character. Column to colour points by, or \code{"None"}.
#' @param label_by Character. Column to use as labels, or \code{"None"}.
#' @param perplexity Numeric. t-SNE perplexity. Default 30.
#' @param max_iter Integer. Number of iterations. Default 1000.
#' @param scale_data Logical. Whether to scale variables. Default \code{TRUE}.
#' @param console_stats Logical. If \code{TRUE} (default), print detailed
#'   statistical results to the R console. Set to \code{FALSE} to suppress.
#' @param permutations Integer. Number of permutations for PERMANOVA.
#'   Default \code{999}. Use \code{9999} for publication quality.
#' @return A \pkg{ggplot2} object.
#' @examples
#' \donttest{
#' ## 1. Two-group t-SNE with PERMANOVA
#' set.seed(42)
#' d <- data.frame(
#'   MW = c(rnorm(25, 350, 50), rnorm(25, 500, 50)),
#'   LogP = c(rnorm(25, 2.5, 1), rnorm(25, 4.5, 1)),
#'   TPSA = c(rnorm(25, 70, 20), rnorm(25, 100, 20)),
#'   group = rep(c("A", "B"), each = 25))
#' plotTSNE(d, variables = c("MW", "LogP", "TPSA"),
#'          color_by = "group", perplexity = 5)
#'
#' ## 2. Four-group t-SNE
#' d4 <- data.frame(
#'   MW = c(rnorm(10, 300, 30), rnorm(10, 400, 30),
#'          rnorm(10, 500, 30), rnorm(10, 600, 30)),
#'   LogP = c(rnorm(10, 1, 0.5), rnorm(10, 2, 0.5),
#'            rnorm(10, 4, 0.5), rnorm(10, 5, 0.5)),
#'   TPSA = c(rnorm(10, 50, 10), rnorm(10, 70, 10),
#'            rnorm(10, 90, 10), rnorm(10, 110, 10)),
#'   group = rep(c("A", "B", "C", "D"), each = 10))
#' plotTSNE(d4, variables = c("MW", "LogP", "TPSA"),
#'          color_by = "group", perplexity = 8)
#'
#' ## 3. Suppress console statistics
#' plotTSNE(d, variables = c("MW", "LogP", "TPSA"),
#'          color_by = "group", perplexity = 5, console_stats = FALSE)
#' }
#' @export
plotTSNE <- function(data, variables, color_by = "None", label_by = "None",
                     perplexity = 30, max_iter = 1000, scale_data = TRUE,
                     console_stats = TRUE, permutations = 999) {

  if (!requireNamespace("Rtsne", quietly = TRUE)) {
    stop("Install the 'Rtsne' package: install.packages('Rtsne')",
         call. = FALSE)
  }
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop("Install the 'ggrepel' package: install.packages('ggrepel')",
         call. = FALSE)
  }

  if (is.null(variables) || length(variables) < 2) {
    stop("Select at least 2 variables for t-SNE.", call. = FALSE)
  }
  variables <- variables[variables %in% names(data)]
  if (length(variables) < 2) {
    stop("Some selected variables are not present in 'data'; ",
         "at least 2 valid columns are required.", call. = FALSE)
  }

  keep <- complete.cases(data[, variables, drop = FALSE])
  X <- data[keep, variables, drop = FALSE]
  original <- data[keep, , drop = FALSE]

  if (nrow(X) < 3) {
    stop("At least 3 observations are required for t-SNE.", call. = FALSE)
  }

  X <- as.data.frame(lapply(X, function(x) as.numeric(as.character(x))))
  keep2 <- complete.cases(X)
  X <- X[keep2, , drop = FALSE]
  original <- original[keep2, , drop = FALSE]

  if (nrow(X) < 3) {
    stop("After cleaning NAs there are not enough observations.",
         call. = FALSE)
  }

  ## Remove zero-variance columns -- scale() produces NaN for these
  col_vars <- sapply(X, var, na.rm = TRUE)
  zero_var_cols <- names(X)[is.na(col_vars) | col_vars == 0]
  if (length(zero_var_cols) > 0) {
    X <- X[, !(names(X) %in% zero_var_cols), drop = FALSE]
  }
  if (ncol(X) < 2) {
    stop("After removing zero-variance columns, fewer than 2 variables remain.",
         call. = FALSE)
  }

  if (scale_data) {
    X <- scale(X)
    ## Replace any NaN/Inf produced by scaling (shouldn't happen after
    ## zero-variance removal, but as a safety net)
    X[is.nan(X) | is.infinite(X)] <- 0
  }

  max_perplexity <- floor((nrow(X) - 1) / 3)
  perplexity <- min(perplexity, max_perplexity)
  if (perplexity < 2) {
    stop("Perplexity is too low for the number of observations.",
         call. = FALSE)
  }

  tsne <- Rtsne::Rtsne(
    X, dims = 2, perplexity = perplexity, max_iter = max_iter,
    check_duplicates = FALSE
  )

  plot_df <- data.frame(TSNE1 = tsne$Y[, 1], TSNE2 = tsne$Y[, 2])

  if (!is.null(color_by) && !is.na(color_by) && color_by != "None" &&
      color_by %in% names(original)) {
    plot_df$Color <- original[[color_by]]
  }
  if (!is.null(label_by) && !is.na(label_by) && label_by != "None" &&
      label_by %in% names(original)) {
    plot_df$Label <- original[[label_by]]
  }

  ## PERMANOVA (only when a valid grouping variable is selected)
  perm_fit <- NULL
  subtitle <- ""
  has_group <- !is.null(color_by) && !is.na(color_by) && color_by != "None" &&
    color_by %in% names(original)
  if (has_group && requireNamespace("vegan", quietly = TRUE)) {
    ## adonis2() cannot handle NA in the grouping variable: drop those rows
    grp <- original[[color_by]]
    g_ok <- !is.na(grp)
    if (sum(g_ok) >= 3 && length(unique(grp[g_ok])) >= 2) {
      perm_fit <- tryCatch(
        vegan::adonis2(dist(X[g_ok, , drop = FALSE]) ~ factor(grp[g_ok]),
                       permutations = permutations),
        error = function(e) NULL
      )
    }
  }
  if (!is.null(perm_fit)) {
    perm_r2 <- round(perm_fit$R2[1], 3)
    perm_f  <- round(perm_fit$F[1], 2)
    perm_p  <- perm_fit$`Pr(>F)`[1]
    subtitle <- paste0("PERMANOVA: R\u00B2 = ", perm_r2,
                       ", F = ", perm_f,
                       ", p = ", format.pval(perm_p, digits = 3))
  }

  p <- ggplot(plot_df, aes(TSNE1, TSNE2)) + geom_point(size = 3)

  if ("Color" %in% names(plot_df)) {
    p <- p + aes(color = Color)
  }
  if ("Label" %in% names(plot_df)) {
    p <- p + ggrepel::geom_text_repel(
      aes(label = Label), size = 3, max.overlaps = Inf
    )
  }

  p <- p + labs(title = "t-SNE Chemical Space", x = "t-SNE 1", y = "t-SNE 2",
                subtitle = subtitle) +
    theme_classic(base_size = 13)

  ## ---- Console output (R console only, toggleable via UI) -------------
  if (has_group && !is.null(perm_fit)) {
    .stats_permanova_console(perm_fit, original[[color_by]], X,
                             permutations = permutations, distance = "euclidean",
                             plot_name = "t-SNE \u00b7 Chemical Space",
                             method_name = "t-SNE (Rtsne)",
                             scale_info = if (scale_data) "z-score" else "none",
                             console_stats = console_stats)
  }

  p
}

## --------------------------- UMAP ----------------------------------------

#' UMAP chemical space plot
#'
#' Produces a 2D UMAP projection of the selected numeric variables for
#' exploratory analysis of the chemical space. Points can be coloured and
#' labelled. Requires the suggested packages \pkg{uwot} and \pkg{ggrepel}.
#'
#' @param data A data.frame with numeric property columns.
#' @param variables Character vector of numeric column names to use.
#' @param color_by Character. Column to colour points by, or \code{"None"}.
#' @param label_by Character. Column to use as labels, or \code{"None"}.
#' @param n_neighbors Integer. Number of nearest neighbours used by UMAP.
#'   Default 15.
#' @param min_dist Numeric. Minimum distance between points in the embedding.
#'   Default 0.1.
#' @param scale_data Logical. Whether to scale variables. Default \code{TRUE}.
#' @param console_stats Logical. If \code{TRUE} (default), print detailed
#'   statistical results to the R console. Set to \code{FALSE} to suppress.
#' @param permutations Integer. Number of permutations for PERMANOVA.
#'   Default \code{999}. Use \code{9999} for publication quality.
#' @return A \pkg{ggplot2} object.
#' @examples
#' \donttest{
#' ## 1. Two-group UMAP with PERMANOVA
#' set.seed(42)
#' d <- data.frame(
#'   MW = c(rnorm(25, 350, 50), rnorm(25, 500, 50)),
#'   LogP = c(rnorm(25, 2.5, 1), rnorm(25, 4.5, 1)),
#'   TPSA = c(rnorm(25, 70, 20), rnorm(25, 100, 20)),
#'   group = rep(c("A", "B"), each = 25))
#' plotUMAP(d, variables = c("MW", "LogP", "TPSA"),
#'          color_by = "group", n_neighbors = 10)
#'
#' ## 2. Four-group UMAP
#' d4 <- data.frame(
#'   MW = c(rnorm(10, 300, 30), rnorm(10, 400, 30),
#'          rnorm(10, 500, 30), rnorm(10, 600, 30)),
#'   LogP = c(rnorm(10, 1, 0.5), rnorm(10, 2, 0.5),
#'            rnorm(10, 4, 0.5), rnorm(10, 5, 0.5)),
#'   TPSA = c(rnorm(10, 50, 10), rnorm(10, 70, 10),
#'            rnorm(10, 90, 10), rnorm(10, 110, 10)),
#'   group = rep(c("A", "B", "C", "D"), each = 10))
#' plotUMAP(d4, variables = c("MW", "LogP", "TPSA"),
#'          color_by = "group", n_neighbors = 8)
#'
#' ## 3. Suppress console statistics
#' plotUMAP(d, variables = c("MW", "LogP", "TPSA"),
#'          color_by = "group", console_stats = FALSE)
#' }
#' @export
plotUMAP <- function(data, variables, color_by = "None", label_by = "None",
                     n_neighbors = 15, min_dist = 0.1, scale_data = TRUE,
                     console_stats = TRUE, permutations = 999) {

  if (!requireNamespace("uwot", quietly = TRUE)) {
    stop("Install the 'uwot' package: install.packages('uwot')",
         call. = FALSE)
  }
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop("Install the 'ggrepel' package: install.packages('ggrepel')",
         call. = FALSE)
  }

  if (is.null(variables) || length(variables) < 2) {
    stop("Select at least 2 variables for UMAP.", call. = FALSE)
  }
  variables <- variables[variables %in% names(data)]
  if (length(variables) < 2) {
    stop("Some selected variables are not present in 'data'; ",
         "at least 2 valid columns are required.", call. = FALSE)
  }

  keep <- complete.cases(data[, variables, drop = FALSE])
  X <- data[keep, variables, drop = FALSE]
  original <- data[keep, , drop = FALSE]

  if (nrow(X) < 4) {
    stop("At least 4 observations are required for UMAP.", call. = FALSE)
  }

  X <- as.data.frame(lapply(X, function(x) as.numeric(as.character(x))))
  keep2 <- complete.cases(X)
  X <- X[keep2, , drop = FALSE]
  original <- original[keep2, , drop = FALSE]

  if (nrow(X) < 4) {
    stop("After cleaning NAs there are not enough observations.",
         call. = FALSE)
  }

  ## Remove zero-variance columns -- scale() produces NaN for these
  col_vars <- sapply(X, var, na.rm = TRUE)
  zero_var_cols <- names(X)[is.na(col_vars) | col_vars == 0]
  if (length(zero_var_cols) > 0) {
    X <- X[, !(names(X) %in% zero_var_cols), drop = FALSE]
  }
  if (ncol(X) < 2) {
    stop("After removing zero-variance columns, fewer than 2 variables remain.",
         call. = FALSE)
  }

  if (scale_data) {
    X <- scale(X)
    ## Replace any NaN/Inf produced by scaling
    X[is.nan(X) | is.infinite(X)] <- 0
  }

  ## Clamp n_neighbors to the valid range for uwot::umap
  n_obs <- nrow(X)
  n_neighbors <- as.integer(min(max(n_neighbors, 2), n_obs - 1))
  if (n_neighbors < 2) {
    stop("n_neighbors is too small for the number of observations.",
         call. = FALSE)
  }

  ## uwot::umap returns a matrix with `n_components` columns.
  ## Note: uwot::umap is stochastic; users who need reproducible results
  ## should call set.seed() before plotUMAP().
  emb <- uwot::umap(
    X, n_neighbors = n_neighbors, min_dist = min_dist,
    n_components = 2, init = "spectral", verbose = FALSE
  )


  ## PERMANOVA (only when a valid grouping variable is selected)
  perm_fit <- NULL
  subtitle <- ""
  has_group <- !is.null(color_by) && !is.na(color_by) && color_by != "None" &&
    color_by %in% names(original)
  if (has_group && requireNamespace("vegan", quietly = TRUE)) {
    perm_fit <- vegan::adonis2(dist(X) ~ original[[color_by]],
                               permutations = permutations)
    perm_r2 <- round(perm_fit$R2[1], 3)
    perm_f  <- round(perm_fit$F[1], 2)
    perm_p  <- perm_fit$`Pr(>F)`[1]
    subtitle <- paste0("PERMANOVA: R\u00B2 = ", perm_r2,
                       ", F = ", perm_f,
                       ", p = ", format.pval(perm_p, digits = 3))
  }

  plot_df <- data.frame(UMAP1 = emb[, 1], UMAP2 = emb[, 2])

  if (!is.null(color_by) && !is.na(color_by) && color_by != "None" &&
      color_by %in% names(original)) {
    plot_df$Color <- original[[color_by]]
  }
  if (!is.null(label_by) && !is.na(label_by) && label_by != "None" &&
      label_by %in% names(original)) {
    plot_df$Label <- original[[label_by]]
  }

  p <- ggplot(plot_df, aes(UMAP1, UMAP2)) + geom_point(size = 3)

  if ("Color" %in% names(plot_df)) {
    p <- p + aes(color = Color)
  }
  if ("Label" %in% names(plot_df)) {
    p <- p + ggrepel::geom_text_repel(
      aes(label = Label), size = 3, max.overlaps = Inf
    )
  }

  p <- p + labs(title = "UMAP Chemical Space", x = "UMAP 1", y = "UMAP 2",
                subtitle = subtitle) +
    theme_classic(base_size = 13)

  ## ---- Console output (R console only, toggleable via UI) -------------
  if (has_group && !is.null(perm_fit)) {
    .stats_permanova_console(perm_fit, original[[color_by]], X,
                             permutations = permutations, distance = "euclidean",
                             plot_name = "UMAP \u00b7 Chemical Space",
                             method_name = "UMAP (uwot)",
                             scale_info = if (scale_data) "z-score" else "none",
                             console_stats = console_stats)
  }

  p
}
## --------------------------- Parallel coordinates -------------------------

#' Parallel coordinates plot
#'
#' Produces a parallel coordinates plot of the selected numeric variables,
#' optionally coloured by a grouping variable. Requires the suggested package
#' \pkg{GGally}.
#'
#' @param data A data.frame with numeric property columns.
#' @param variables Character vector of numeric column names to display.
#' @param color_by Character. Column to colour lines by, or \code{NULL}/
#'   \code{"None"} for a single colour.
#' @param scale_data Logical. Whether to standardize variables. Default
#'   \code{TRUE}.
#' @param console_stats Logical. If \code{TRUE} (default), print detailed
#'   statistical results to the R console. Set to \code{FALSE} to suppress.
#' @param permutations Integer. Number of permutations for PERMANOVA.
#'   Default \code{999}. Use \code{9999} for publication quality.
#' @return A \pkg{ggplot2} object.
#' @examples
#' \donttest{
#' ## 1. Two-group parallel coordinates with PERMANOVA
#' d <- data.frame(
#'   MW = c(300, 400, 500, 350, 450, 380),
#'   LogP = c(2, 3, 4, 2.5, 3.5, 2.8),
#'   TPSA = c(60, 80, 100, 70, 90, 65),
#'   group = c("A", "A", "A", "B", "B", "B"))
#' plotParallel(d, variables = c("MW", "LogP", "TPSA"), color_by = "group")
#'
#' ## 2. Four-group parallel coordinates
#' d4 <- data.frame(
#'   MW = c(300, 320, 600, 620, 400, 420, 480, 500),
#'   LogP = c(1, 1.5, 5, 5.5, 2.5, 3, 3.5, 4),
#'   TPSA = c(40, 50, 130, 140, 70, 80, 100, 110),
#'   group = rep(c("S", "M", "L", "XL"), each = 2))
#' plotParallel(d4, variables = c("MW", "LogP", "TPSA"), color_by = "group")
#'
#' ## 3. Without scaling (raw values)
#' plotParallel(d, variables = c("MW", "LogP", "TPSA"),
#'              color_by = "group", scale_data = FALSE)
#'
#' ## 4. Suppress console statistics
#' plotParallel(d, variables = c("MW", "LogP", "TPSA"),
#'              color_by = "group", console_stats = FALSE)
#' }
#' @export
plotParallel <- function(data, variables, color_by = NULL,
                         scale_data = TRUE, console_stats = TRUE, permutations = 999) {

  if (!requireNamespace("GGally", quietly = TRUE)) {
    stop("This plot requires the 'GGally' package:\n",
         "  install.packages('GGally')", call. = FALSE)
  }

  if (length(variables) < 2) {
    stop("Select at least two variables.", call. = FALSE)
  }

  ## Coerce to numeric and remove zero-variance columns
  df <- as.data.frame(
    lapply(data[, variables, drop = FALSE],
           function(x) suppressWarnings(as.numeric(as.character(x)))),
    stringsAsFactors = FALSE
  )
  names(df) <- variables

  col_vars <- sapply(df, var, na.rm = TRUE)
  zero_var <- names(df)[is.na(col_vars) | col_vars == 0]
  if (length(zero_var) > 0) {
    df <- df[, !(names(df) %in% zero_var), drop = FALSE]
    variables <- setdiff(variables, zero_var)
  }
  if (length(variables) < 2) {
    stop("After removing zero-variance columns, fewer than 2 variables remain.",
         call. = FALSE)
  }

  ## Remove rows with NA in the numeric columns
  cc <- complete.cases(df)
  df <- df[cc, , drop = FALSE]


  n <- nrow(df)
  k <- ncol(df)
  cor_mat <- cor(df, use = "pairwise.complete.obs")
  mean_r <- round(mean(abs(cor_mat[upper.tri(cor_mat)]), na.rm = TRUE), 3)

  has_group <- !is.null(color_by) && !is.na(color_by) && color_by != "None" &&
    color_by %in% names(data)

  perm_fit <- NULL
  if (has_group && requireNamespace("vegan", quietly = TRUE)) {
    ## adonis2() cannot handle NA in the grouping variable: drop those rows
    grp <- data[[color_by]][cc]
    g_ok <- !is.na(grp)
    if (sum(g_ok) >= 3 && length(unique(grp[g_ok])) >= 2) {
      scaled_for_perm <- if (scale_data) scale(df) else as.matrix(df)
      scaled_for_perm[is.nan(scaled_for_perm) | is.infinite(scaled_for_perm)] <- 0
      perm_fit <- tryCatch(
        vegan::adonis2(
          dist(scaled_for_perm[g_ok, , drop = FALSE]) ~ factor(grp[g_ok]),
          permutations = permutations),
        error = function(e) NULL
      )
    }
  }
  if (!is.null(perm_fit)) {
    perm_r2 <- round(perm_fit$R2[1], 3)
    perm_f  <- round(perm_fit$F[1], 2)
    perm_p  <- perm_fit$`Pr(>F)`[1]
    subtitle <- paste0("n = ", n, ", k = ", k,
                       " | Mean |r| = ", mean_r,
                       " | PERMANOVA: R\u00B2 = ", perm_r2,
                       ", F = ", perm_f,
                       ", p = ", format.pval(perm_p, digits = 3))
  } else {
    subtitle <- paste0("n = ", n, ", k = ", k,
                       " | Mean |r| = ", mean_r)
  }

  if (scale_data) {
    scale_type <- "std"
  } else {
    scale_type <- "uniminmax"
  }

  if (!is.null(color_by) && !is.na(color_by) && color_by != "None" &&
      color_by %in% names(data)) {
    df$Group <- data[[color_by]][cc]
    p <- GGally::ggparcoord(
      data = df, columns = seq_along(variables),
      groupColumn = "Group", scale = scale_type, alphaLines = 0.5
    ) +
      theme_bw() +
      labs(title = "Parallel Coordinates", subtitle = subtitle,
           x = "Descriptors", y = "Scaled value", color = color_by)
  } else {
    p <- GGally::ggparcoord(
      data = df, columns = seq_along(variables),
      scale = scale_type, alphaLines = 0.4
    ) +
      theme_bw() +
      labs(title = "Parallel Coordinates", subtitle = subtitle,
           x = "Descriptors", y = "Scaled value")
  }

  ## ---- Console output (R console only, toggleable via UI) -------------
  if (has_group && !is.null(perm_fit)) {
    .stats_permanova_console(perm_fit, data[[color_by]][cc], df,
                             permutations = permutations, distance = "euclidean",
                             plot_name = "Parallel Coordinates",
                             method_name = "GGally ggparcoord",
                             scale_info = if (scale_data) "z-score (std)" else "uniminmax",
                             console_stats = console_stats)
  }

  p
}
## --------------------------- Violin plot ----------------------------------

#' Violin plot
#'
#' Produces a violin plot of a numeric variable grouped by a categorical
#' variable, with an optional inner boxplot and jittered points.
#'
#' @param data A data.frame.
#' @param variable Character. Name of the numeric variable to plot.
#' @param group_by Character. Name of the categorical grouping variable.
#' @param show_box Logical. Whether to overlay a boxplot. Default \code{TRUE}.
#' @param show_points Logical. Whether to overlay jittered points. Default
#'   \code{FALSE}.
#' @param console_stats Logical. If \code{TRUE} (default), print detailed
#'   statistical results to the R console. Set to \code{FALSE} to suppress.
#' @return A \pkg{ggplot2} object.
#' @examples
#' ## 1. Two groups: Wilcoxon rank-sum
#' d2 <- data.frame(
#'   MW = c(300, 320, 350, 380, 400, 500, 520, 550, 580, 600),
#'   GI = c("High", "High", "High", "High", "High",
#'          "Low", "Low", "Low", "Low", "Low"))
#' plotViolin(d2, variable = "MW", group_by = "GI")
#'
#' ## 2. Four groups: Kruskal-Wallis + post-hoc pairwise
#' d4 <- data.frame(
#'   MW = c(300, 320, 350, 600, 620, 650, 400, 420, 450, 480, 500, 520),
#'   Class = rep(c("A", "B", "C", "D"), each = 3))
#' plotViolin(d4, variable = "MW", group_by = "Class",
#'           show_box = TRUE, show_points = TRUE)
#'
#' ## 3. Suppress console statistics
#' plotViolin(d2, variable = "MW", group_by = "GI",
#'           console_stats = FALSE)
#' @export
plotViolin <- function(data, variable, group_by,
                       show_box = TRUE, show_points = FALSE,
                       console_stats = TRUE) {

  stopifnot(variable %in% names(data))
  stopifnot(group_by %in% names(data))

  ## Coerce to numeric and filter NA in BOTH variable and group
  x <- suppressWarnings(as.numeric(data[[variable]]))
  groups <- data[[group_by]]
  ok <- !is.na(x) & !is.na(groups)
  x <- x[ok]
  groups <- groups[ok]
  n <- length(x)
  n_groups <- length(unique(groups))

  if (n < 2) {
    stop("Not enough non-NA values to build a violin plot.", call. = FALSE)
  }

  ## ---- Shapiro-Wilk helper (handles n > 5000 and constant data) ---------
  safe_shapiro <- function(vals) {
    if (length(vals) < 3 || length(vals) > 5000)
      return(list(p.value = NA_real_))
    if (sd(vals, na.rm = TRUE) == 0)
      return(list(p.value = NA_real_))
    tryCatch(shapiro.test(vals), error = function(e) list(p.value = NA_real_))
  }

  m <- mean(x)
  s <- sd(x)

  if (n_groups == 1) {
    ## Single group: Shapiro-Wilk
    sw <- safe_shapiro(x)
    subtitle <- paste0("n = ", n, " | ", n_groups, " group",
                       " | Mean = ", round(m, 1), " \u00B1 ", round(s, 1),
                       " | Shapiro-Wilk p = ", if (is.na(sw$p.value)) "n/a" else format.pval(sw$p.value, digits = 3))
  } else if (n_groups == 2) {
    ## Two groups: Wilcoxon rank-sum test (= Mann-Whitney U)
    wt <- suppressWarnings(wilcox.test(x ~ groups))
    subtitle <- paste0("n = ", n, " | ", n_groups, " groups",
                       " | Mean = ", round(m, 1), " \u00B1 ", round(s, 1),
                       " | Wilcoxon (Mann-Whitney U): W = ",
                       round(wt$statistic, 1),
                       ", p = ", format.pval(wt$p.value, digits = 3))
  } else {
    ## Three or more groups: Kruskal-Wallis
    kw <- suppressWarnings(kruskal.test(x ~ groups))
    subtitle <- paste0("n = ", n, " | ", n_groups, " groups",
                       " | Mean = ", round(m, 1), " \u00B1 ", round(s, 1),
                       " | Kruskal-Wallis: chi-sq = ",
                       round(kw$statistic, 2),
                       ", p = ", format.pval(kw$p.value, digits = 3))
  }

  ## ---- Console output (R console only, not Shiny browser) --------------
  .stats_histogram_console(
    variable, group_by, x, groups, n, n_groups,
    sw = if (n_groups == 1) safe_shapiro(x) else NULL,
    wt = if (n_groups == 2) wt else NULL,
    kw = if (n_groups >= 3) kw else NULL,
    plot_type = "Violin Plot",
    console_stats = console_stats
  )

  ## Use filtered data for plotting (removes NA rows, avoids ggplot warnings)
  plot_df <- data[ok, , drop = FALSE]
  plot_df[[variable]] <- x

  p <- ggplot(plot_df, aes(x = .data[[group_by]], y = .data[[variable]],
                           fill = .data[[group_by]])) +
    geom_violin(trim = FALSE, alpha = 0.7)

  if (show_box) {
    p <- p + geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.5)
  }
  if (show_points) {
    p <- p + geom_jitter(width = 0.1, alpha = 0.4, size = 1.3)
  }

  p + theme_bw() +
    labs(title = paste0(variable, " by ", group_by),
         subtitle = subtitle,
         x = group_by, y = variable, fill = group_by) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1))
}


## --------------------------- Custom histogram CLI----------------------------

## ---------------------------------------------------------------------------
## Internal: console output for histogram and violin plot statistics
## Uses cli formatting with academic-level detail.
## @keywords internal
.stats_histogram_console <- function(variable, group_by, x, groups,
                                     n, n_groups, sw = NULL,
                                     wt = NULL, kw = NULL,
                                     plot_type = "Custom Histogram",
                                     console_stats = TRUE) {

  if (!console_stats || !interactive() ||
      !requireNamespace("cli", quietly = TRUE))
    return(invisible(NULL))

  ## ---- Title ----
  title <- if (!is.null(group_by))
    paste0(plot_type, " \u00b7 ", variable, " by ", group_by)
  else
    paste0(plot_type, " \u00b7 ", variable)

  cli::cli_h1(title)

  ## ---- No grouping: Shapiro-Wilk only ----
  if (n_groups == 0L) {
    cli::cli_h3("Descriptive Statistics")
    cli::cli_text("  n = {n}    Mean = {round(mean(x),1)} \u00b1 {round(sd(x),1)}")
    cli::cli_text("  Median = {round(median(x),1)}    IQR = [{round(quantile(x,0.25),1)}, {round(quantile(x,0.75),1)}]")
    cli::cli_text("")
    cli::cli_h3("Normality Assessment (Shapiro-Wilk)")
    if (!is.null(sw) && !is.na(sw$p.value)) {
      decision <- if (sw$p.value < 0.05) "reject H0 (non-normal)" else "fail to reject H0 (normal)"
      cli::cli_text("  W = {round(sw$statistic,2)}    p = {format.pval(sw$p.value, digits=3)}")
      cli::cli_alert_info("{decision}")
      cli::cli_text("")
      cli::cli_h3("Interpretation")
      if (sw$p.value < 0.05)
        cli::cli_alert_warning("p < 0.05 \u2192 evidence of non-normality; consider non-parametric methods.")
      else
        cli::cli_alert_success("p \u2265 0.05 \u2192 no evidence against normality.")
    } else {
      cli::cli_alert_info("Shapiro-Wilk not available (n < 3, n > 5000, or constant data).")
    }
    cli::cli_alert_info("{.emph Reference:} Shapiro & Wilk (1965). Biometrika 52(3-4):591-611.")
    return(invisible(NULL))
  }

  ## ---- Grouped ----
  ## Section 1: Descriptive Statistics by Group
  cli::cli_h3("1. Descriptive Statistics by Group")
  grp_levels <- unique(as.character(groups))
  for (gv in grp_levels) {
    vals <- x[groups == gv]
    cli::cli_text("  {.field {gv}} (n={length(vals)}):  Mean={round(mean(vals),1)}  SD={round(sd(vals),1)}  Median={round(median(vals),1)}  IQR=[{round(quantile(vals,0.25),1)}, {round(quantile(vals,0.75),1)}]")
  }
  cli::cli_text("  {.field All} (n={n}):  Mean={round(mean(x),1)}  SD={round(sd(x),1)}  Median={round(median(x),1)}")
  cli::cli_text("")

  ## Section 2: Normality Assessment
  cli::cli_h3("2. Normality Assessment (Shapiro-Wilk per group)")
  safe_sw <- function(v) {
    if (length(v) < 3 || length(v) > 5000 || sd(v, na.rm = TRUE) == 0)
      return(list(statistic = NA, p.value = NA))
    tryCatch(shapiro.test(v), error = function(e) list(statistic = NA, p.value = NA))
  }
  for (gv in grp_levels) {
    vals <- x[groups == gv]
    sw_g <- safe_sw(vals)
    if (!is.na(sw_g$p.value)) {
      decision <- if (sw_g$p.value < 0.05) "non-normal" else "normal"
      cli::cli_text("  {.field {gv}}:  W={round(sw_g$statistic,2)}  p={format.pval(sw_g$p.value, digits=3)}  \u2192 {decision}")
    } else {
      cli::cli_text("  {.field {gv}}:  N/A (insufficient data)")
    }
  }
  cli::cli_text("")

  ## Section 3: Significance Test
  if (n_groups == 1L) {
    cli::cli_h3("3. Significance Test")
    cli::cli_alert_info("Only one group \u2014 no between-group test applicable.")
  } else if (n_groups == 2L && !is.null(wt)) {
    cli::cli_h3("3. Significance Test \u2014 Wilcoxon rank-sum (Mann-Whitney U)")
    cli::cli_text("  W = {round(wt$statistic,1)}    p = {format.pval(wt$p.value, digits=3)}")
    ## Effect size: rank-biserial correlation
    groups_f <- as.factor(groups)
    n1 <- sum(groups_f == levels(groups_f)[1])
    n2 <- sum(groups_f == levels(groups_f)[2])
    r_rb <- 1 - (2 * as.numeric(wt$statistic)) / (n1 * n2)
    es <- if (abs(r_rb) < 0.1) "negligible" else if (abs(r_rb) < 0.3) "small" else if (abs(r_rb) < 0.5) "medium" else "large"
    cli::cli_text("  Effect size: rank-biserial r = {round(r_rb,2)} ({es})")
  } else if (n_groups >= 3L && !is.null(kw)) {
    cli::cli_h3("3. Significance Test \u2014 Kruskal-Wallis")
    df_kw <- n_groups - 1
    cli::cli_text("  chi-sq = {round(kw$statistic,2)}    df = {df_kw}    p = {format.pval(kw$p.value, digits=3)}")
    epsilon_sq <- (as.numeric(kw$statistic) - n_groups + 1) / (n - n_groups)
    es <- if (epsilon_sq < 0.01) "negligible" else if (epsilon_sq < 0.06) "small" else if (epsilon_sq < 0.14) "medium" else "large"
    cli::cli_text("  Effect size: \u03b5\u00b2 = {round(epsilon_sq,3)} ({es})")
  }
  cli::cli_text("")

  ## Section 4: Post-hoc (only for KW with p < 0.05)
  if (n_groups >= 3L && !is.null(kw) && kw$p.value < 0.05) {
    cli::cli_h3("4. Post-hoc \u2014 Dunn's test (Holm correction)")
    if (requireNamespace("dunn.test", quietly = TRUE)) {
      dt <- suppressWarnings(
        dunn.test::dunn.test(x, as.factor(groups), method = "holm")
      )
      lvls <- levels(as.factor(groups))
      pairs <- combn(lvls, 2, simplify = FALSE)
      for (i in seq_along(pairs)) {
        pv <- dt$P.adjusted[i]
        sig <- if (is.na(pv)) "ns" else if (pv < 0.001) "***" else if (pv < 0.01) "**" else if (pv < 0.05) "*" else "ns"
        cli::cli_text("    {pairs[[i]][1]} vs {pairs[[i]][2]}:  p = {format.pval(pv, digits=3)} {sig}")
      }
    } else {
      cli::cli_alert_info("Dunn's test requires the 'dunn.test' package. ",
                          "Install with: install.packages('dunn.test')")
    }
    cli::cli_text("")
  } else if (n_groups >= 3L) {
    cli::cli_h3("4. Post-hoc")
    cli::cli_alert_info("Not performed \u2014 Kruskal-Wallis not significant (p \u2265 0.05).")
    cli::cli_text("")
  }

  ## Section 5: Interpretation
  cli::cli_h3("5. Interpretation")
  if (n_groups == 2L && !is.null(wt)) {
    if (wt$p.value < 0.05)
      cli::cli_alert_success("p < 0.05 \u2192 the two groups have significantly different distributions of {variable}.")
    else
      cli::cli_alert_info("p \u2265 0.05 \u2192 no significant difference between groups.")
  } else if (n_groups >= 3L && !is.null(kw)) {
    if (kw$p.value < 0.05)
      cli::cli_alert_success("p < 0.05 \u2192 at least one group differs from the others in {variable}.")
    else
      cli::cli_alert_info("p \u2265 0.05 \u2192 no significant difference among groups.")
  }
  cli::cli_text("")

  ## Reference
  if (n_groups == 2L)
    cli::cli_alert_info("{.emph Reference:} Mann & Whitney (1947). Ann. Math. Stat. 18(1):50-60.")
  else if (n_groups >= 3L)
    cli::cli_alert_info("{.emph Reference:} Kruskal & Wallis (1952). J. Am. Stat. Assoc. 47(260):583-621.")

  invisible(NULL)
}

## --------------------------- Custom histogram ----------------------------

#' Custom histogram
#'
#' Produces a highly customizable histogram of any numeric column in the
#' dataset, with optional grouping (overlaid), kernel density overlay, rug
#' plot, and configurable number of bins. This complements the pre-defined
#' \code{plotMW}, \code{plotTPSA} and \code{plotLogP} histograms by allowing
#' the user to pick any numeric variable (including user-supplied columns
#' from CSV uploads, ADMET probabilities, etc.).
#'
#' @param data A data.frame.
#' @param variable Character. Name of the numeric variable to histogram.
#' @param bins Integer. Number of bins. Default 30.
#' @param group_by Character. Optional categorical column for overlaid
#'   groups, or \code{"None"}.
#' @param show_density Logical. Overlay a kernel density estimate.
#'   Default \code{TRUE}.
#' @param show_rug Logical. Show a rug plot at the bottom. Default \code{FALSE}.
#' @param console_stats Logical. If \code{TRUE} (default), print detailed
#'   statistical results to the R console. Set to \code{FALSE} to suppress.
#' @return A \pkg{ggplot2} object.
#' @examples
#' ## 1. Ungrouped: Shapiro-Wilk normality test
#' d1 <- data.frame(MW = c(300, 350, 400, 320, 380, 360, 340, 370, 390, 330))
#' plotHistogramCustom(d1, variable = "MW")
#'
#' ## 2. Two groups: Wilcoxon rank-sum (Mann-Whitney U)
#' d2 <- data.frame(
#'   MW = c(300, 320, 350, 380, 400, 500, 520, 550, 580, 600),
#'   GI = c("High", "High", "High", "High", "High",
#'          "Low", "Low", "Low", "Low", "Low"))
#' plotHistogramCustom(d2, variable = "MW", group_by = "GI")
#'
#' ## 3. Four groups: Kruskal-Wallis + post-hoc (Holm correction)
#' d3 <- data.frame(
#'   MW = c(300, 320, 350, 600, 620, 650, 400, 420, 450, 480, 500, 520),
#'   Class = rep(c("A", "B", "C", "D"), each = 3))
#' plotHistogramCustom(d3, variable = "MW", group_by = "Class",
#'                    bins = 15, show_density = TRUE, show_rug = TRUE)
#'
#' ## 4. Suppress console statistics
#' plotHistogramCustom(d2, variable = "MW", group_by = "GI",
#'                    console_stats = FALSE)
#' @export
plotHistogramCustom <- function(data, variable, bins = 30,
                                group_by = "None",
                                show_density = TRUE, show_rug = FALSE,
                                console_stats = TRUE) {

  stopifnot(variable %in% names(data))

  plot_df <- data
  plot_df[[variable]] <- suppressWarnings(as.numeric(plot_df[[variable]]))
  plot_df <- plot_df[!is.na(plot_df[[variable]]), , drop = FALSE]

  if (nrow(plot_df) < 2) {
    stop("Not enough non-NA values to build a histogram.", call. = FALSE)
  }

  bins <- suppressWarnings(as.integer(bins[1]))
  if (is.na(bins) || bins < 2) bins <- 30L

  has_group <- !is.null(group_by) && group_by != "None" &&
    group_by %in% names(plot_df)

  x <- plot_df[[variable]]
  n <- length(x)
  m <- mean(x)
  s <- sd(x)
  med <- median(x)
  q1 <- quantile(x, 0.25)
  q3 <- quantile(x, 0.75)

  ## ---- Shapiro-Wilk helper (handles n > 5000 and constant data) ---------
  safe_shapiro <- function(vals) {
    if (length(vals) < 3 || length(vals) > 5000)
      return(list(p.value = NA_real_))
    if (sd(vals, na.rm = TRUE) == 0)
      return(list(p.value = NA_real_))
    tryCatch(shapiro.test(vals), error = function(e) list(p.value = NA_real_))
  }

  if (has_group) {
    groups <- plot_df[[group_by]]
    ok <- !is.na(groups)
    x_g <- x[ok]
    groups <- groups[ok]
    n_g <- length(x_g)
    n_groups <- length(unique(groups))

    if (n_groups == 1) {
      ## Single group: Shapiro-Wilk (same as ungrouped)
      sw <- safe_shapiro(x_g)
      subtitle <- paste0("n = ", n_g,
                         " | Mean = ", round(mean(x_g), 1), " \u00B1 ",
                         round(sd(x_g), 1),
                         " | Median = ", round(median(x_g), 1),
                         " (IQR: ", round(quantile(x_g, 0.25), 1), "-",
                         round(quantile(x_g, 0.75), 1), ")",
                         " | Shapiro-Wilk p = ", if (is.na(sw$p.value)) "n/a" else format.pval(sw$p.value, digits = 3))
    } else if (n_groups == 2) {
      ## Two groups: Wilcoxon rank-sum test (= Mann-Whitney U)
      wt <- suppressWarnings(wilcox.test(x_g ~ groups))
      subtitle <- paste0("n = ", n_g, " | ", n_groups, " groups",
                         " | Mean = ", round(mean(x_g), 1), " \u00B1 ",
                         round(sd(x_g), 1),
                         " | Wilcoxon (Mann-Whitney U): W = ",
                         round(wt$statistic, 1),
                         ", p = ", format.pval(wt$p.value, digits = 3))
    } else {
      ## Three or more groups: Kruskal-Wallis
      kw <- suppressWarnings(kruskal.test(x_g ~ groups))
      subtitle <- paste0("n = ", n_g, " | ", n_groups, " groups",
                         " | Mean = ", round(mean(x_g), 1), " \u00B1 ",
                         round(sd(x_g), 1),
                         " | Kruskal-Wallis: chi-sq = ",
                         round(kw$statistic, 2),
                         ", p = ", format.pval(kw$p.value, digits = 3))
    }
  } else {
    sw <- safe_shapiro(x)
    subtitle <- paste0("n = ", n,
                       " | Mean = ", round(m, 1), " \u00B1 ", round(s, 1),
                       " | Median = ", round(med, 1),
                       " (IQR: ", round(q1, 1), "-", round(q3, 1), ")",
                       " | Shapiro-Wilk p = ", if (is.na(sw$p.value)) "n/a" else format.pval(sw$p.value, digits = 3))
  }

  ## ---- Console output (R console only, not Shiny browser) --------------
  if (has_group) {
    .stats_histogram_console(variable, group_by, x_g, groups, n_g, n_groups,
                             sw = if (n_groups == 1) sw else NULL,
                             wt = if (n_groups == 2) wt else NULL,
                             kw = if (n_groups >= 3) kw else NULL,
                             console_stats = console_stats)
  } else {
    .stats_histogram_console(variable, NULL, x, NULL, n, 0L,
                             sw = sw, wt = NULL, kw = NULL, console_stats =
                               console_stats)
  }

  p <- ggplot(plot_df, aes(x = .data[[variable]]))

  if (has_group) {
    p <- p + geom_histogram(aes(fill = .data[[group_by]], y = after_stat(density)),
                            bins = bins, alpha = 0.55, position = "identity",
                            colour = "white", linewidth = 0.2)
  } else {
    p <- p + geom_histogram(aes(y = after_stat(density)),
                            bins = bins, alpha = 0.7, fill = "#3B82F6",
                            colour = "white", linewidth = 0.2)
  }

  if (show_density) {
    if (has_group) {
      p <- p + geom_density(aes(colour = .data[[group_by]]), linewidth = 1,
                            alpha = 0.4)
    } else {
      p <- p + geom_density(colour = "#1F2937", linewidth = 1, alpha = 0.4)
    }
  }

  if (show_rug) {
    if (has_group) {
      p <- p + geom_rug(aes(colour = .data[[group_by]]), alpha = 0.5)
    } else {
      p <- p + geom_rug(alpha = 0.5)
    }
  }

  p + theme_bw(base_size = 12) +
    labs(title = paste0("Distribution of ", variable),
         subtitle = subtitle,
         x = variable, y = "Density",
         fill = if (has_group) group_by else NULL,
         colour = if (has_group) group_by else NULL) +
    theme(legend.position = "top")
}
