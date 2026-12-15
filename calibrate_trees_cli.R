# Command-line interface for calibrating a phylogenetic tree with santeria.
#
# Usage:
# Rscript calibrate_trees_cli.R input.tree calibrations.xlsx output.tree

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
  stop(
    "Usage: Rscript calibrate_trees_cli.R <input.tree> <calibrations.xlsx|csv|tsv> <output.tree>",
    call. = FALSE
  )
}

tree_file <- args[[1]]
calibration_file <- args[[2]]
output_file <- args[[3]]

if (!requireNamespace("santeria", quietly = TRUE)) {
  stop(
    "Package 'santeria' is not installed. Install it with ",
    "remotes::install_github('freitas-lucas/santeria').",
    call. = FALSE
  )
}
if (!requireNamespace("ape", quietly = TRUE)) {
  stop("Package 'ape' is required.", call. = FALSE)
}

read_calibrations <- function(path) {
  extension <- tolower(tools::file_ext(path))

  if (extension %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Package 'readxl' is required for Excel calibration tables.", call. = FALSE)
    }
    return(readxl::read_xlsx(path))
  }
  if (extension == "csv") {
    return(utils::read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      colClasses = "character"
    ))
  }
  if (extension %in% c("tsv", "tab")) {
    return(utils::read.delim(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      colClasses = "character"
    ))
  }

  stop("Unsupported calibration table format: .", extension, call. = FALSE)
}

tree <- ape::read.tree(tree_file)
calibration_table <- read_calibrations(calibration_file)
tree <- santeria::clean_tree(tree)

table_check <- santeria::check_calibration_table(calibration_table, tree)
print(table_check)
if (any(table_check$status != "ok")) {
  stop("The calibration table contains errors; the tree was not written.", call. = FALSE)
}

calibrated_tree <- santeria::add_calibrations_to_tree(tree, calibration_table)
root_check <- santeria::check_root_calibration(calibrated_tree)
print(root_check)
if (root_check$status != "ok") {
  stop("The root is not calibrated; the tree was not written.", call. = FALSE)
}

santeria::write_calibrated_tree(calibrated_tree, output_file)
message("Calibrated tree written to: ", normalizePath(output_file, mustWork = FALSE))
