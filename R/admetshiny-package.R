
#' \if{html}{\figure{hexicon.png}{options: width=70 alt="admetshiny hex logo"}}
#' admetshiny: Interactive ADMET and Drug-Likeness Analysis
#'
#'
#' The \pkg{admetshiny} package provides an interactive Shiny application and a
#' collection of R functions for the management, calculation, filtering,
#' visualization and exploratory analysis of molecular descriptors and ADMET
#' properties of small molecules. It computes descriptors locally via the
#' Chemistry Development Kit (CDK) through \pkg{rcdk}, and offers drug-likeness
#' filters (Lipinski, Veber, Ghose, Egan, Muegge), the BOILED-Egg model, a
#' P-glycoprotein substrate Random Forest classifier, PCA, t-SNE, UMAP,
#' parallel coordinates, radar plots and Tanimoto/AGNES structural similarity
#' clustering.
#'
#' To launch the interactive application simply run:
#'
#' \preformatted{
#' admetshiny::run_app()
#' }
#'
#' The exported functions (filters, plots, data normalisation and CDK helpers)
#' can also be used programmatically in plain R scripts.
#' By Xavier Clemente Garcia Cevallos :3 "Hecho con amor para la ciencia"
#'
#' @section Drug-likeness filters:
#'
#' \itemize{
#'   \item \code{\link{lipinskiFilter}} - Lipinski Rule-of-Five
#'   \item \code{\link{veberFilter}} - Veber oral bioavailability
#'   \item \code{\link{ghoseFilter}} - Ghose qualifying range
#'   \item \code{\link{eganFilter}} - Egan PSA-LogP rule
#'   \item \code{\link{mueggeFilter}} - Muegge pharmacophore filter
#'   \item \code{\link{applyFilters}} - Apply multiple filters in sequence
#'   \item \code{\link{computeViolationColumns}} - Compute violation columns
#' }
#'
#' @section Data normalization:
#'
#' \itemize{
#'   \item \code{\link{mapADMETColumns}} - Map any user dataset to standard schema
#'   \item \code{\link{mapCDKDescriptors}} - Map CDK descriptors to standard schema
#' }
#'
#' @section CDK & webchem:
#'
#' \itemize{
#'   \item \code{\link{getSmilesFromIdentifiers}} - Retrieve SMILES from PubChem
#'   \item \code{\link{calcCDKDescriptors}} - Calculate descriptors with CDK
#'   \item \code{\link{computeADMETProperties}} - Compute BOILED-Egg ADMET properties
#' }
#'
#' @section Visualizations:
#'
#' \itemize{
#'   \item \code{\link{plotBoiledEgg}} - BOILED-Egg model
#'   \item \code{\link{plotMW}}, \code{\link{plotTPSA}}, \code{\link{plotLogP}} - Distributions
#'   \item \code{\link{plotPCA}} - PCA chemical space
#'   \item \code{\link{plotTSNE}} - t-SNE chemical space
#'   \item \code{\link{plotUMAP}} - UMAP chemical space
#'   \item \code{\link{plotParallel}} - Parallel coordinates
#'   \item \code{\link{plotViolin}} - Violin plot
#'   \item \code{\link{plotRadar}} - Radar chart
#'   \item \code{\link{plotTanimoto}} - Tanimoto/AGNES clustering
#'   \item \code{\link{plotCorrHeatmap}} - Correlation heatmap
#'   \item \code{\link{plotClusterHeatmap}} - Cluster heatmap with dendrogram
#'   \item \code{\link{plotHistogramCustom}} - Customizable histogram of any numeric column
#'   \item \code{\link{palette_selector_ui}}, \code{\link{apply_palette}} - Colour customization
#' }
#'
#' @section Application:
#'
#' \itemize{
#'   \item \code{\link{run_app}} - Launch the Shiny application
#'   \item \code{\link{generateReport}} - Generate a report from the R console
#' }
#'
#' @aliases admetshiny-package
#' @name admetshiny-package
#' @docType package
#' @import shiny
#' @import ggplot2 vegan
#' @importFrom dplyr filter mutate select
#' @importFrom magrittr %>%
#' @importFrom DT DTOutput renderDT
#' @importFrom stats prcomp cor cor.test complete.cases as.dist median sd setNames var dist hclust as.dendrogram heatmap as.hclust cophenetic rect.hclust kruskal.test quantile shapiro.test wilcox.test pairwise.wilcox.test p.adjust anova
#' @importFrom utils read.csv write.csv head combn capture.output
#' @importFrom grDevices rainbow colorRampPalette
#' @importFrom graphics legend par layout image axis mtext plot
#' @importFrom grid unit
#' @importFrom cli cli_h1 cli_h3 cli_text cli_alert_info cli_alert_success cli_alert_warning
#' @importFrom cluster agnes
#' @importFrom dendextend set color_branches color_labels
#' @importFrom dunn.test dunn.test
#' @importFrom fingerprint fp.sim.matrix
#' @importFrom fmsb radarchart
#' @importFrom GGally ggparcoord
#' @importFrom ggrepel geom_text_repel
#' @importFrom openxlsx read.xlsx write.xlsx
#' @importFrom pheatmap pheatmap
#' @importFrom rcdk parse.smiles get.fingerprint get.atoms convert.implicit.to.explicit do.aromaticity set.atom.types eval.desc
#' @importFrom rmarkdown render html_document pdf_document word_document
#' @importFrom Rtsne Rtsne
#' @importFrom tools file_ext
#' @importFrom uwot umap
#' @importFrom viridisLite viridis magma inferno
#' @importFrom webchem get_cid pc_prop
"_PACKAGE"

# ---------------------------------------------------------------------------
# globalVariables
#
# Column names that are referenced as bare symbols inside dplyr::filter /
# mutate and ggplot2::aes calls. These are data columns, not true global
# variables, so we declare them here to silence R CMD check "no visible
# binding" NOTEs. This is the standard, CRAN-accepted approach.
# ---------------------------------------------------------------------------
utils::globalVariables(c(
  # ---- filters.R (dplyr::filter / mutate bare column names) ----
  "MW", "LogP", "TPSA", "MR",
  "#H-bond acceptors", "#H-bond donors", "#Rotatable bonds",
  "#Heavy atoms", "#Aromatic heavy atoms",
  "Lipinski #violations", "Ghose #violations", "Veber #violations",
  "Egan #violations", "Muegge #violations",
  ".hb_sum",
  # ---- plots.R (ggplot2::aes bare column names) ----
  "HIA", "BBB", "PGP", "x", "y", "Var1", "Var2", "Correlation",
  "PC1", "PC2", "Colour", "Label", "Variable",
  "TSNE1", "TSNE2", "Color",
  "UMAP1", "UMAP2",
  "Group", "density",
  # ---- boiled_egg_data.R (internal data objects) ----
  ".hia_polygon", ".bbb_polygon",
  ".hia_polygon_alogp", ".bbb_polygon_alogp",
  # ---- pgp_model.R (internal data objects) ----
  ".pgp_rf_trees",
  # ---- report.R (plotViolationsSummary / plotDruglikenessScore) ----
  "Rule", "Violations", "Freq", "Score", "Category", "BinMid"
))
