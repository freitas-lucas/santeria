test_that("check_calibration_table builds labels with defaults", {
  tbl <- data.frame(
    node = c(13, 14, 15),
    calibration = c("B", "U", "L"),
    tL = c(4.3859514, NA, 3.5722317),
    tU = c(4.6785012, 4.4515845, NA)
  )

  diagnostics <- check_calibration_table(tbl)

  expect_equal(diagnostics$calibration_label, c(
    "'B(4.3859514, 4.6785012, 0.025, 0.025)'",
    "'U(4.4515845, 0.025)'",
    "'L(3.5722317, 0.1, 1, 0.025)'"
  ))
})

test_that("check_calibration_table reports missing parameters for full distributions", {
  missing_beta <- check_calibration_table(data.frame(node = 13, calibration = "G", alpha = 188))
  expect_equal(missing_beta$status, "error")
  expect_match(missing_beta$message, "beta")

  tbl <- data.frame(node = 13, calibration = "S2N", p1 = 0.4, loc1 = 1, scale1 = 2, shape1 = 3, loc2 = 4, scale2 = 5, shape2 = 6)
  expect_equal(check_calibration_table(tbl)$calibration_label, "'S2N(0.4, 1, 2, 3, 4, 5, 6)'")
  expect_match(check_calibration_table(transform(tbl, calibration = "SN2"))$message, "Unknown calibration type")
})

test_that("calibrations can be added by explicit node or MRCA", {
  tree <- ape::read.tree(text = "(Rhincodon_typus,((Polypterus_senegalus,(((Takifugu_rubripes,Danio_rerio),(Lepisosteus_oculatus,Amia_ocellicauda)),(Polyodon_spathula,Acipenser_ruthenus))),(((Homo_sapiens,Gallus_gallus),Xenopus_tropicalis),Latimeria_chalumnae)));")
  tbl <- data.frame(
    node = c(13, NA),
    species_A = c(NA, "Homo_sapiens"),
    species_B = c(NA, "Gallus_gallus"),
    calibration = c("B", "G"),
    tL = c(4.3, NA),
    tU = c(4.6, NA),
    alpha = c(NA, 188),
    beta = c(NA, 2690)
  )

  calibrated <- add_calibrations_to_tree(tree, tbl)
  output <- write_calibrated_tree(calibrated)

  expect_match(output, "^12 1\\n")
  expect_match(output, "'B\\(4.3, 4.6, 0.025, 0.025\\)'")
  expect_match(output, "'G\\(188, 2690\\)'")
})

test_that("check_calibration_table reports validation errors without stopping", {
  tree <- ape::read.tree(text = "(a,(b,c));")
  tbl <- data.frame(
    node = c(4, 99, NA, NA),
    species_A = c(NA, NA, "a", "x"),
    species_B = c(NA, NA, "b", "b"),
    calibration = c("B", "B", "G", "SN"),
    tL = c(2, 3, NA, NA),
    tU = c(1, 4, NA, NA),
    alpha = c(NA, NA, 1, NA),
    beta = c(NA, NA, NA, NA),
    location = c(NA, NA, NA, 1),
    scale = c(NA, NA, NA, -1),
    shape = c(NA, NA, NA, 2)
  )

  diagnostics <- check_calibration_table(tbl, tree)

  expect_equal(nrow(diagnostics), 4)
  expect_true(all(diagnostics$status == "error"))
  expect_match(diagnostics$message[1], "tL must be lower than tU")
  expect_match(diagnostics$message[2], "Invalid internal node")
  expect_match(diagnostics$message[3], "beta")
  expect_match(diagnostics$message[4], "Unknown tip")
})

test_that("U uses pU and numeric parameters may be read as text", {
  tbl <- data.frame(node = "4", calibration = "U", tU = "1.25", pU = "1e-300")

  expect_equal(check_calibration_table(tbl)$calibration_label, "'U(1.25, 1e-300)'")
  expect_equal(check_calibration_table(tbl)$status, "ok")
})

test_that("clean_tree keeps only topology and tip labels", {
  tree <- ape::read.tree(text = "((a:1,(b:2,c:3)node_label:4)root_label);")
  tree$edge.label <- rep("branch", nrow(tree$edge))
  tree$root.edge <- 5
  tree$node.annotation <- rep("node annotation", tree$Nnode)
  tree$edge.annotation <- rep("edge annotation", nrow(tree$edge))

  cleaned <- clean_tree(tree)

  expect_setequal(names(cleaned), c("edge", "tip.label", "Nnode"))
  expect_equal(cleaned$tip.label, tree$tip.label)
  expect_equal(cleaned$Nnode, ape::Ntip(cleaned) - 1L)
  expect_true(ape::is.binary(cleaned))
})

test_that("add_calibrations_to_tree resolves nodes after collapsing single nodes", {
  tree <- ape::read.tree(text = "(((a,b)),c);")
  tbl <- data.frame(
    species_A = "a",
    species_B = "b",
    calibration = "B",
    tL = 1,
    tU = 2
  )

  calibrated <- add_calibrations_to_tree(tree, tbl)

  expect_equal(calibrated$Nnode, ape::Ntip(calibrated) - 1L)
  expect_equal(
    calibrated$node.label[ape::getMRCA(calibrated, c("a", "b")) - ape::Ntip(calibrated)],
    "'B(1, 2, 0.025, 0.025)'"
  )
})

test_that("check_root_calibration identifies a calibrated root", {
  tree <- ape::read.tree(text = "((a,b),c);")
  tbl <- data.frame(
    species_A = "a",
    species_B = "c",
    calibration = "B",
    tL = 1,
    tU = 2
  )

  calibrated <- add_calibrations_to_tree(tree, tbl)
  root_check <- check_root_calibration(calibrated)

  expect_equal(root_check$root_node, ape::Ntip(calibrated) + 1L)
  expect_equal(root_check$status, "ok")
  expect_equal(root_check$message, "Root is calibrated.")
  expect_equal(root_check$calibration_label, "'B(1, 2, 0.025, 0.025)'")
})

test_that("root check and writer reject a tree calibrated only below the root", {
  tree <- ape::read.tree(text = "((a,b),c);")
  tbl <- data.frame(
    species_A = "a",
    species_B = "b",
    calibration = "L",
    tL = 1
  )

  calibrated <- add_calibrations_to_tree(tree, tbl)
  root_check <- check_root_calibration(calibrated)

  expect_equal(root_check$status, "error")
  expect_match(root_check$message, "no valid MCMCtree calibration")
  expect_error(write_calibrated_tree(calibrated), "Cannot write calibrated tree")
})

test_that("a support value at the root is not treated as a calibration", {
  tree <- ape::read.tree(text = "((a,b),c)100;")

  expect_equal(check_root_calibration(tree)$status, "error")
})

test_that("a malformed calibration at the root is rejected", {
  tree <- ape::read.tree(text = "((a,b),c);")
  tree$node.label[1] <- "'B(foo)'"

  expect_equal(check_root_calibration(tree)$status, "error")
})

test_that("br_94 example files validate and include all calibration families", {
  tree_file <- system.file("extdata", "br_94.tree", package = "santeria")
  table_file <- system.file("extdata", "br_94_calibrations.xlsx", package = "santeria")
  tree <- ape::read.tree(tree_file)
  tbl <- readxl::read_xlsx(table_file)

  diagnostics <- check_calibration_table(tbl, tree)
  calibrated <- add_calibrations_to_tree(tree, tbl)
  output <- write_calibrated_tree(calibrated)

  expect_true(all(diagnostics$status == "ok"))
  expect_equal(sort(unique(tbl$calibration)), c("B", "G", "L", "S2N", "SN", "ST", "U"))
  expect_true("'U(1.25, 0.025)'" %in% diagnostics$calibration_label)
  expect_match(output, "'S2N\\(")
  expect_false(grepl("'SN2\\(", output))
})
