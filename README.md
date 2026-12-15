# santeria - System for Annotating Node calibraTions in Evolutionary tRees usIng temporAl information

<p align="center">
  <img src="man/figures/santeria-logo.png" alt="santeria logo" width="420">
</p>

`santeria` adds PAML MCMCtree calibration labels to phylogenetic trees from
tabular calibration tables.

The package is designed for workflows where users read their own tree and
calibration table, check the calibrations, add them to the tree, and
write a Newick file with MCMCtree node labels such as:

``` text
'B(4.4, 4.87, 0.025, 1e-300)'
'U(1.25, 0.025)'
'G(104.608, 54.7)'
'S2N(0.474, 0.65, 0.0365, 3400, 0.6502, 0.1375, 11409)'
```

More information about MCMCtree, including fossil calibrations, is
available in the [MCMCtree
documentation](https://github.com/abacus-gene/paml/wiki/MCMCtree).

## Workflow

`santeria` combines an uncalibrated phylogenetic tree with a tabular set
of node calibrations to produce a calibrated tree ready for MCMCtree.

![santeria calibration workflow](man/figures/santeria-package-workflow.png)

## Installation

Install the development version directly from GitHub:

``` r
install.packages("remotes")
remotes::install_github("freitas-lucas/santeria")
library(santeria)
```

## Dependencies

Required to add and write calibrations:

- `ape`
- `castor`

Optional:

- `readxl`, only needed for Excel files (`.xlsx` or `.xls`)

CSV and TSV inputs use base R readers.

## Quick start

Use the included example files:

``` r
library(santeria)
library(ape)
library(readxl)

tree_file <- system.file("extdata", "br_94.tree", package = "santeria")
calibration_file <- system.file("extdata", "br_94_calibrations.xlsx", package = "santeria")

tree <- read.tree(tree_file)
tree <- clean_tree(tree)
calibration_table <- read_xlsx(calibration_file)

check_calibration_table(calibration_table, tree)

calibrated_tree <- add_calibrations_to_tree(tree, calibration_table)
check_root_calibration(calibrated_tree)
write_calibrated_tree(calibrated_tree, "br_94_calibrated.tree")
```

This produces a tree file ready for MCMCtree.

### Command line

For an interactive example in R or RStudio, use `calibrate_trees.R`. To run the
workflow from a terminal, download or clone the repository and use the separate
`calibrate_trees_cli.R` script from the project directory:

``` bash
Rscript calibrate_trees_cli.R inst/extdata/br_94.tree inst/extdata/br_94_calibrations.xlsx br_94_calibrated.tree
```

The calibration table may be an Excel, CSV, or TSV file. The script prints the
table and root diagnostics and writes the output only when both checks pass.

## Worked example

### Tree before calibration

The example starts with an uncalibrated Newick tree containing only the topology
and tip names:

```text
(((((Romario, Bebeto), Viola), ((Mazinho, Zinho), (Dunga, Mauro_Silva))), ((Jorginho, Branco), Cafu)), ((Aldair, Marcio_Santos), Taffarel));
```

### Calibration table

The calibration table is a tab-separated file with one calibration per row:

```tsv
node	species_A	species_B	calibration	tL	tU	pL	pU	p	c	alpha	beta	location	scale	shape	df	p1	loc1	scale1	shape1	loc2	scale2	shape2
14	Taffarel	Romario	B	4.4	4.87		1e-300															
24	Taffarel	Aldair	U		1.25																	
15	Cafu	Romario	L	3.52				0.1	0.5													
16	Dunga	Romario	G							104.608	54.7											
19	Dunga	Zinho	SN									2	1.5	6								
18	Bebeto	Romario	ST									0.4754	0.0632	0.98	22.85							
17	Viola	Romario	S2N													0.474	0.65	0.0365	3400	0.6502	0.1375	11409
```

Download the same data as
[br_94_calibrations.tsv](inst/extdata/br_94_calibrations.tsv).

### Calibrated tree

After running `add_calibrations_to_tree()` and
`write_calibrated_tree()`, the output contains the MCMCtree header and quoted
calibration labels:

```text
13 1
(((((Romario,Bebeto)'ST(0.4754, 0.0632, 0.98, 22.85)',Viola)'S2N(0.474, 0.65, 0.0365, 3400, 0.6502, 0.1375, 11409)',((Mazinho,Zinho),(Dunga,Mauro_Silva))'SN(2, 1.5, 6)')'G(104.608, 54.7)',((Jorginho,Branco),Cafu))'L(3.52, 0.1, 0.5, 0.025)',((Aldair,Marcio_Santos),Taffarel)'U(1.25, 0.025)')'B(4.4, 4.87, 0.025, 1e-300)';
```

## Input formats

`santeria` works with trees that are already loaded as `phylo`
objects. This means the tree input can come from any format that you can
read into R as a `phylo` tree. The calibrated output written by
`write_calibrated_tree()` is a Newick file formatted for MCMCtree.

Common tree inputs:

``` r
library(ape)

# Newick, including .tree, .tre, and .nwk files
tree <- read.tree("br_94.tree")

# Nexus
tree <- read.nexus("br_94.nex")

# Newick text stored directly in R
tree <- read.tree(text = "(((((Romario, Bebeto), Viola), ((Mazinho, Zinho), (Dunga, Mauro_Silva))), ((Jorginho, Branco), Cafu)), ((Aldair, Marcio_Santos), Taffarel));")

tree <- clean_tree(tree)
```

Calibration tables can be read with whichever reader is most
convenient, as long as the resulting object is a `data.frame` or tibble
with the expected columns.

Common table inputs:

``` r
# TSV with base R
calibration_table <- read.delim("br_94_calibrations.tsv", stringsAsFactors = FALSE)

# CSV with base R
calibration_table <- read.csv("br_94_calibrations.csv", stringsAsFactors = FALSE)

# Excel
calibration_table <- readxl::read_xlsx("br_94_calibrations.xlsx")

# TSV/CSV with readr, if you prefer tidyverse readers
calibration_table <- readr::read_tsv("br_94_calibrations.tsv")
calibration_table <- readr::read_csv("br_94_calibrations.csv")
```

After reading the files, the rest of the workflow is the same:

``` r
check_calibration_table(calibration_table, tree)
calibrated_tree <- add_calibrations_to_tree(tree, calibration_table)
check_root_calibration(calibrated_tree)
write_calibrated_tree(calibrated_tree, "br_94_calibrated.tree")
```

## Calibration table

The table can target calibrated nodes directly with `node`, or
indirectly with `species_A` and `species_B`, in which case the MRCA is
used.

Core columns:

| Column | Description |
|----|----|
| `node` | Internal node number in ape numbering. |
| `species_A`, `species_B` | Tip pair used to resolve the MRCA when `node` is absent. |
| `calibration` | Calibration family: `B`, `U`, `L`, `G`, `SN`, `ST`, or `S2N`. |

Supported calibrations:

| Type | MCMCtree label | Required columns | Optional/default columns |
|----|----|----|----|
| `B` | `B(tL, tU, pL, pU)` | `tL`, `tU` | `pL = 0.025`, `pU = 0.025` |
| `U` | `U(tU, pU)` | `tU` | `pU = 0.025` |
| `L` | `L(tL, p, c, pL)` | `tL` | `p = 0.1`, `c = 1`, `pL = 0.025` |
| `G` | `G(alpha, beta)` | `alpha`, `beta` | none |
| `SN` | `SN(location, scale, shape)` | `location`, `scale`, `shape` | none |
| `ST` | `ST(location, scale, shape, df)` | `location`, `scale`, `shape`, `df` | none |
| `S2N` | `S2N(p1, loc1, scale1, shape1, loc2, scale2, shape2)` | `p1`, `loc1`, `scale1`, `shape1`, `loc2`, `scale2`, `shape2` | none |

## Function overview

The main workflow has five functions:

| Function | Role |
|----|----|
| `clean_tree()` | Keep only topology and tip labels, removing support values, branch lengths, annotations, and single-descendant internal nodes. |
| `check_calibration_table()` | Return row-wise diagnostics without stopping at the first problem. |
| `add_calibrations_to_tree()` | Add calibration labels to a `phylo` tree. |
| `check_root_calibration()` | Confirm that the root has a valid MCMCtree calibration after labels are added. |
| `write_calibrated_tree()` | Write the calibrated tree in MCMCtree format; writing stops if the root is not calibrated. |
