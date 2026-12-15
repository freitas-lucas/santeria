is_missing <- function(x) {
  length(x) == 0 || is.null(x) || is.na(x) || identical(x, "")
}

value_or_default <- function(x, default) {
  if (is_missing(x)) default else x
}

as_calib_number <- function(x) {
  if (is_missing(x)) {
    return(NA_real_)
  }
  suppressWarnings(as.numeric(x))
}

format_calib_number <- function(x) {
  if (is_missing(x)) {
    stop("Internal error: cannot format a missing calibration parameter.", call. = FALSE)
  }
  as.character(x)
}

format_calib_call <- function(name, values) {
  paste0("'", name, "(", paste(vapply(values, format_calib_number, character(1)), collapse = ", "), ")'")
}

row_value <- function(row, name) {
  if (name %in% names(row) && !is_missing(row[[name]])) {
    return(row[[name]])
  }
  NA
}

require_params <- function(row, params, distribution, row_number) {
  missing_params <- params[vapply(params, function(param) is_missing(row_value(row, param)), logical(1))]
  if (length(missing_params) > 0) {
    stop(
      "Missing required parameter(s) for calibration ",
      distribution,
      " in row ",
      row_number,
      ": ",
      paste(missing_params, collapse = ", "),
      call. = FALSE
    )
  }
}

required_params_for_calibration <- function(calibration) {
  switch(
    calibration,
    B = c("tL", "tU"),
    U = "tU",
    L = "tL",
    G = c("alpha", "beta"),
    SN = c("location", "scale", "shape"),
    ST = c("location", "scale", "shape", "df"),
    S2N = c("p1", "loc1", "scale1", "shape1", "loc2", "scale2", "shape2"),
    character()
  )
}

validate_probability <- function(value, name) {
  if (is_missing(value)) {
    return(character())
  }
  value <- as_calib_number(value)
  if (is.na(value) || value < 0 || value > 1) {
    return(paste0(name, " must be between 0 and 1."))
  }
  character()
}

validate_positive <- function(value, name) {
  if (is_missing(value)) {
    return(character())
  }
  value <- as_calib_number(value)
  if (is.na(value) || value <= 0) {
    return(paste0(name, " must be > 0."))
  }
  character()
}

check_one_calibration_row <- function(row, row_number, input_tree = NULL) {
  messages <- character()
  node_resolved <- NA_integer_
  calibration_label <- NA_character_
  calibration <- row_value(row, "calibration")

  if (is_missing(calibration)) {
    messages <- c(messages, "Missing calibration type.")
  } else {
    calibration <- toupper(trimws(as.character(calibration)))
    if (!calibration %in% c("B", "U", "L", "G", "SN", "ST", "S2N")) {
      messages <- c(messages, paste0("Unknown calibration type: ", calibration, "."))
    } else {
      required_params <- required_params_for_calibration(calibration)
      missing_params <- required_params[vapply(required_params, function(param) is_missing(row_value(row, param)), logical(1))]
      if (length(missing_params) > 0) {
        messages <- c(messages, paste0("Missing required parameter(s): ", paste(missing_params, collapse = ", "), "."))
      }

      if (calibration == "B") {
        tL <- as_calib_number(row_value(row, "tL"))
        tU <- as_calib_number(row_value(row, "tU"))
        if (!is_missing(tL) && !is_missing(tU) && tL >= tU) {
          messages <- c(messages, "tL must be lower than tU.")
        }
      }

      messages <- c(messages, validate_probability(row_value(row, "pL"), "pL"))
      messages <- c(messages, validate_probability(row_value(row, "pU"), "pU"))
      messages <- c(messages, validate_probability(row_value(row, "p1"), "p1"))
      messages <- c(messages, validate_positive(row_value(row, "tL"), "tL"))
      messages <- c(messages, validate_positive(row_value(row, "tU"), "tU"))
      messages <- c(messages, validate_positive(row_value(row, "p"), "p"))
      messages <- c(messages, validate_positive(row_value(row, "c"), "c"))
      messages <- c(messages, validate_positive(row_value(row, "alpha"), "alpha"))
      messages <- c(messages, validate_positive(row_value(row, "beta"), "beta"))
      messages <- c(messages, validate_positive(row_value(row, "scale"), "scale"))
      messages <- c(messages, validate_positive(row_value(row, "df"), "df"))
      messages <- c(messages, validate_positive(row_value(row, "scale1"), "scale1"))
      messages <- c(messages, validate_positive(row_value(row, "scale2"), "scale2"))

      if (length(messages) == 0) {
        calibration_label <- build_calibration_label(calibration, row, row_number)
      }
    }
  }

  if (!is.null(input_tree)) {
    node <- row_value(row, "node")
    species_a <- row_value(row, "species_A")
    species_b <- row_value(row, "species_B")
    internal_min <- length(input_tree$tip.label) + 1
    internal_max <- length(input_tree$tip.label) + input_tree$Nnode

    if (!is_missing(node)) {
      node_resolved <- suppressWarnings(as.integer(node))
      if (is.na(node_resolved) || node_resolved < internal_min || node_resolved > internal_max) {
        messages <- c(messages, paste0("Invalid internal node: ", node, "."))
      }
    } else if (!is_missing(species_a) && !is_missing(species_b)) {
      missing_tips <- setdiff(c(species_a, species_b), input_tree$tip.label)
      if (length(missing_tips) > 0) {
        messages <- c(messages, paste0("Unknown tip(s): ", paste(missing_tips, collapse = ", "), "."))
      } else {
        node_resolved <- ape::getMRCA(input_tree, c(species_a, species_b))
        if (is_missing(node_resolved)) {
          messages <- c(messages, "Could not resolve MRCA from species_A/species_B.")
        }
      }
    } else {
      messages <- c(messages, "Provide either node or species_A/species_B.")
    }
  }

  list(
    row = row_number,
    status = if (length(messages) == 0) "ok" else "error",
    message = if (length(messages) == 0) "OK" else paste(messages, collapse = " "),
    node_resolved = node_resolved,
    calibration_label = calibration_label
  )
}

build_calibration_label <- function(calibration, row, row_number = NA_integer_) {
  calibration <- toupper(trimws(as.character(calibration)))
  if (is_missing(calibration)) {
    stop("Missing calibration type in row ", row_number, ".", call. = FALSE)
  }

  if (calibration == "B") {
    tL <- row_value(row, "tL")
    tU <- row_value(row, "tU")
    if (is_missing(tL) || is_missing(tU)) {
      stop("B calibration requires tL and tU in row ", row_number, ".", call. = FALSE)
    }
    return(format_calib_call("B", c(tL, tU, value_or_default(row_value(row, "pL"), 0.025), value_or_default(row_value(row, "pU"), 0.025))))
  }

  if (calibration == "U") {
    tU <- row_value(row, "tU")
    if (is_missing(tU)) {
      stop("U calibration requires tU in row ", row_number, ".", call. = FALSE)
    }
    return(format_calib_call("U", c(tU, value_or_default(row_value(row, "pU"), 0.025))))
  }

  if (calibration == "L") {
    tL <- row_value(row, "tL")
    if (is_missing(tL)) {
      stop("L calibration requires tL in row ", row_number, ".", call. = FALSE)
    }
    return(format_calib_call("L", c(tL, value_or_default(row_value(row, "p"), 0.1), value_or_default(row_value(row, "c"), 1), value_or_default(row_value(row, "pL"), 0.025))))
  }

  if (calibration == "G") {
    require_params(row, c("alpha", "beta"), calibration, row_number)
    return(format_calib_call("G", c(row_value(row, "alpha"), row_value(row, "beta"))))
  }

  if (calibration == "SN") {
    require_params(row, c("location", "scale", "shape"), calibration, row_number)
    return(format_calib_call("SN", c(row_value(row, "location"), row_value(row, "scale"), row_value(row, "shape"))))
  }

  if (calibration == "ST") {
    require_params(row, c("location", "scale", "shape", "df"), calibration, row_number)
    return(format_calib_call("ST", c(row_value(row, "location"), row_value(row, "scale"), row_value(row, "shape"), row_value(row, "df"))))
  }

  if (calibration == "S2N") {
    params <- c("p1", "loc1", "scale1", "shape1", "loc2", "scale2", "shape2")
    require_params(row, params, calibration, row_number)
    return(format_calib_call("S2N", vapply(params, function(param) as.character(row_value(row, param)), character(1))))
  }

  stop("Unknown calibration type in row ", row_number, ": ", calibration, call. = FALSE)
}

#' Clean a tree for MCMCtree calibration labels
#'
#' Removes support values, node and branch labels, branch lengths, root-edge
#' information, other optional annotations, and internal nodes with a single
#' descendant. The returned tree contains only its topology and tip labels.
#'
#' @param input_tree An object of class `phylo`.
#' @return A cleaned `phylo` object.
#' @export
clean_tree <- function(input_tree) {
  input_tree <- ape::collapse.singles(input_tree)

  structure(
    list(
      edge = input_tree$edge,
      tip.label = input_tree$tip.label,
      Nnode = input_tree$Nnode
    ),
    class = "phylo"
  )
}

#' Check a calibration table
#'
#' Returns row-wise diagnostics without stopping at the first problem.
#'
#' @param input_calib_table A data frame with calibration definitions.
#' @param input_tree Optional `phylo` tree used to validate nodes, tips, and
#'   duplicated resolved nodes.
#' @return A data frame with `row`, `status`, `message`, `node_resolved`, and
#'   `calibration_label`.
#' @export
check_calibration_table <- function(input_calib_table, input_tree = NULL) {
  calibration_table <- as.data.frame(input_calib_table, stringsAsFactors = FALSE)

  checks <- lapply(seq_len(nrow(calibration_table)), function(i) {
    check_one_calibration_row(calibration_table[i, , drop = FALSE], i, input_tree)
  })

  output <- do.call(rbind, lapply(checks, as.data.frame))
  rownames(output) <- NULL

  if (!is.null(input_tree)) {
    duplicated_nodes <- unique(output$node_resolved[!is.na(output$node_resolved) & duplicated(output$node_resolved)])
    if (length(duplicated_nodes) > 0) {
      for (node in duplicated_nodes) {
        rows <- which(output$node_resolved == node)
        output$status[rows] <- "error"
        output$message[rows] <- paste0(output$message[rows], " Duplicate calibration for node ", node, ".")
      }
    }
  }

  output
}

#' Validate a calibration table
#'
#' Stops with a compact summary if the calibration table contains invalid
#' entries.
#'
#' @param input_calib_table A data frame with calibration definitions.
#' @param input_tree Optional `phylo` tree used to validate nodes, tips, and
#'   duplicated resolved nodes.
#' @return The input table, invisibly, if validation succeeds.
validate_calibration_table <- function(input_calib_table, input_tree = NULL) {
  diagnostics <- check_calibration_table(input_calib_table, input_tree)
  errors <- diagnostics[diagnostics$status != "ok", , drop = FALSE]

  if (nrow(errors) > 0) {
    stop(
      "Invalid calibration table:\n",
      paste0("Row ", errors$row, ": ", errors$message, collapse = "\n"),
      call. = FALSE
    )
  }

  invisible(input_calib_table)
}

#' Process a calibration table
#'
#' Converts tabular calibration definitions into MCMCtree node labels. For
#' `B`, `U`, and `L`, missing optional parameters are filled with PAML defaults.
#' Other calibration families require all their parameters.
#'
#' @param input_calib_table A data frame with calibration definitions.
#' @return The input table with `calibration_label` and `calibration` columns
#'   containing quoted MCMCtree labels.
process_calib_table <- function(input_calib_table) {
  validate_calibration_table(input_calib_table)
  calibration_table <- as.data.frame(input_calib_table, stringsAsFactors = FALSE)
  output <- calibration_table

  output$calibration_label <- vapply(seq_len(nrow(calibration_table)), function(i) {
    row <- calibration_table[i, , drop = FALSE]
    calibration <- row_value(row, "calibration")

    build_calibration_label(calibration, row, row_number = i)
  }, character(1))

  output$calibration <- output$calibration_label
  output
}

resolve_calibration_nodes <- function(input_tree, calibration_table) {
  output <- as.data.frame(calibration_table, stringsAsFactors = FALSE)
  internal_min <- length(input_tree$tip.label) + 1
  internal_max <- length(input_tree$tip.label) + input_tree$Nnode

  output$node <- vapply(seq_len(nrow(output)), function(i) {
    node <- row_value(output[i, , drop = FALSE], "node")
    species_a <- row_value(output[i, , drop = FALSE], "species_A")
    species_b <- row_value(output[i, , drop = FALSE], "species_B")

    if (!is_missing(node)) {
      node <- as.integer(node)
    } else if (!is_missing(species_a) && !is_missing(species_b)) {
      missing_tips <- setdiff(c(species_a, species_b), input_tree$tip.label)
      if (length(missing_tips) > 0) {
        stop("Unknown tip(s) in row ", i, ": ", paste(missing_tips, collapse = ", "), call. = FALSE)
      }
      node <- ape::getMRCA(input_tree, c(species_a, species_b))
    } else {
      stop("Row ", i, " must provide either node or species_A/species_B.", call. = FALSE)
    }

    if (is_missing(node) || node < internal_min || node > internal_max) {
      stop("Invalid internal node in row ", i, ": ", node, call. = FALSE)
    }
    node
  }, integer(1))

  duplicated_nodes <- unique(output$node[duplicated(output$node)])
  if (length(duplicated_nodes) > 0) {
    stop("Duplicate calibration(s) for node(s): ", paste(duplicated_nodes, collapse = ", "), call. = FALSE)
  }

  output
}

add_ancestor_label <- function(input_tree, node, label) {
  idx <- node - length(input_tree$tip.label)

  if (is.null(input_tree$node.label)) {
    input_tree$node.label <- rep("", input_tree$Nnode)
  }

  input_tree$node.label[idx] <- label
  input_tree
}

#' Add calibrations to a tree
#'
#' Calibrations can target nodes directly with a `node` column or indirectly
#' through `species_A` and `species_B`, in which case the MRCA is used.
#'
#' @param input_tree An object of class `phylo`.
#' @param calibration_table A data frame with calibration definitions.
#' @return A calibrated `phylo` object.
#' @export
add_calibrations_to_tree <- function(input_tree, calibration_table) {
  input_tree <- clean_tree(input_tree)

  validate_calibration_table(calibration_table, input_tree)
  calibration_table <- process_calib_table(calibration_table)
  calibration_table <- resolve_calibration_nodes(input_tree, calibration_table)

  for (i in seq_len(nrow(calibration_table))) {
    input_tree <- add_ancestor_label(input_tree, calibration_table$node[[i]], calibration_table$calibration[[i]])
  }

  input_tree
}

#' @rdname add_calibrations_to_tree
add_calibrations_in_tree <- function(input_tree, calibration_table, drop_edge_lengths = TRUE) {
  add_calibrations_to_tree(input_tree, calibration_table)
}

is_mcmctree_calibration_label <- function(label) {
  if (is_missing(label)) {
    return(FALSE)
  }

  label <- sub("^'", "", as.character(label))
  label <- sub("'$", "", label)
  match <- regexec("^(B|U|L|G|SN|ST|S2N)\\((.*)\\)$", label)
  parts <- regmatches(label, match)[[1]]
  if (length(parts) != 3) {
    return(FALSE)
  }

  expected_parameters <- c(B = 4L, U = 2L, L = 4L, G = 2L, SN = 3L, ST = 4L, S2N = 7L)
  parameters <- trimws(strsplit(parts[[3]], ",", fixed = TRUE)[[1]])
  numeric_parameters <- suppressWarnings(as.numeric(parameters))

  length(parameters) == expected_parameters[[parts[[2]]]] &&
    all(nzchar(parameters)) &&
    all(!is.na(numeric_parameters))
}

#' Check whether the root is calibrated
#'
#' Inspects the root node of a `phylo` tree after calibrations have been added.
#' A root is considered calibrated when its node label is a supported MCMCtree
#' calibration (`B`, `U`, `L`, `G`, `SN`, `ST`, or `S2N`).
#'
#' @param input_tree An object of class `phylo`.
#' @return A one-row data frame with `root_node`, `status`, `message`, and
#'   `calibration_label`.
#' @export
check_root_calibration <- function(input_tree) {
  if (!inherits(input_tree, "phylo")) {
    stop("input_tree must be an object of class 'phylo'.", call. = FALSE)
  }

  root_nodes <- setdiff(unique(input_tree$edge[, 1]), unique(input_tree$edge[, 2]))
  if (length(root_nodes) != 1) {
    return(data.frame(
      root_node = NA_integer_,
      status = "error",
      message = "Could not identify a single root node.",
      calibration_label = NA_character_,
      stringsAsFactors = FALSE
    ))
  }

  root_node <- as.integer(root_nodes)
  root_index <- root_node - ape::Ntip(input_tree)
  root_label <- if (
    !is.null(input_tree$node.label) &&
      root_index >= 1 &&
      root_index <= length(input_tree$node.label)
  ) {
    input_tree$node.label[[root_index]]
  } else {
    NA_character_
  }

  calibrated <- is_mcmctree_calibration_label(root_label)

  data.frame(
    root_node = root_node,
    status = if (calibrated) "ok" else "error",
    message = if (calibrated) "Root is calibrated." else "Root node has no valid MCMCtree calibration.",
    calibration_label = if (is_missing(root_label)) NA_character_ else root_label,
    stringsAsFactors = FALSE
  )
}

#' Write a calibrated tree for MCMCtree
#'
#' @param input_tree An object of class `phylo`.
#' @param file Output file path, or `""` to return the string.
#' @param nspecies Number of species to write in the first line.
#' @param ntree Number of trees to write in the first line.
#' @return The written string, invisibly when `file` is supplied.
#' @export
write_calibrated_tree <- function(input_tree, file = "", nspecies = ape::Ntip(input_tree), ntree = 1) {
  root_check <- check_root_calibration(input_tree)
  if (root_check$status != "ok") {
    stop(
      "Cannot write calibrated tree: ",
      root_check$message,
      " Root node: ",
      if (is.na(root_check$root_node)) "unknown" else root_check$root_node,
      ".",
      call. = FALSE
    )
  }

  tree_string <- castor::write_tree(input_tree, quoting = 0)
  output <- paste0(nspecies, " ", ntree, "\n", tree_string)

  if (!identical(file, "")) {
    writeLines(output, con = file)
    return(invisible(output))
  }

  output
}

#' @rdname write_calibrated_tree
write_mcmctree_tree <- function(input_tree, file = "", nspecies = ape::Ntip(input_tree), ntree = 1) {
  write_calibrated_tree(input_tree, file = file, nspecies = nspecies, ntree = ntree)
}

#' Read a calibration table
#'
#' @param path Path to an `.xlsx`, `.csv`, `.tsv`, or `.tab` file.
#' @param sheet Sheet name or number passed to `readxl::read_xlsx()` for Excel
#'   inputs.
#' @param ... Additional arguments passed to the reader.
#' @return A data frame or tibble with calibration definitions.
read_calibration_table <- function(path, sheet = 1, ...) {
  extension <- tolower(tools::file_ext(path))

  if (extension %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Package 'readxl' is required to read Excel calibration tables.", call. = FALSE)
    }
    return(readxl::read_xlsx(path, sheet = sheet, ...))
  }

  if (extension == "csv") {
    return(utils::read.csv(path, stringsAsFactors = FALSE, ...))
  }

  if (extension %in% c("tsv", "tab")) {
    return(utils::read.delim(path, stringsAsFactors = FALSE, ...))
  }

  stop("Unsupported calibration table format: .", extension, call. = FALSE)
}

#' Calibrate a tree file for MCMCtree
#'
#' Reads a tree and a calibration table, validates them, adds MCMCtree labels,
#' and writes the calibrated tree file.
#'
#' @param tree_file Path to a Newick tree readable by `ape::read.tree()`.
#' @param calibration_file Path to an `.xlsx`, `.csv`, or `.tsv` calibration
#'   table.
#' @param output_file Path for the calibrated MCMCtree tree file.
#' @param sheet Sheet name or number for Excel inputs.
#' @param drop_edge_lengths Logical; remove branch lengths before writing.
#' @param ... Additional arguments passed to `read_calibration_table()`.
#' @return Invisibly, a list with the input tree, calibration table, calibrated
#'   tree, diagnostics, and output string.
calibrate_mcmctree <- function(tree_file, calibration_file, output_file, sheet = 1, drop_edge_lengths = TRUE, ...) {
  input_tree <- ape::read.tree(tree_file)
  calibration_table <- read_calibration_table(calibration_file, sheet = sheet, ...)
  diagnostics <- check_calibration_table(calibration_table, input_tree)
  validate_calibration_table(calibration_table, input_tree)
  calibrated_tree <- add_calibrations_to_tree(input_tree, calibration_table)
  output <- write_calibrated_tree(calibrated_tree, output_file)

  invisible(list(
    tree = input_tree,
    calibration_table = calibration_table,
    calibrated_tree = calibrated_tree,
    diagnostics = diagnostics,
    output = output
  ))
}
