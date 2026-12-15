# Example workflow using the santeria package.
#
# Install the package once, if necessary:
# install.packages("remotes")
# remotes::install_github("freitas-lucas/santeria")

library(ape)
library(readxl)
library(santeria)

tree <- read.tree("br_94.tree")
calibration_table <- read_xlsx("br_94_calibrations.xlsx")
tree <- clean_tree(tree)

table_check <- check_calibration_table(calibration_table, tree)
print(table_check)

calibrated_tree <- add_calibrations_to_tree(tree, calibration_table)
root_check <- check_root_calibration(calibrated_tree)
print(root_check)

write_calibrated_tree(calibrated_tree, "br_94_calibrated2.tree")
