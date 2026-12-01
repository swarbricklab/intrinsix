# Tests for incremental calling (pam50_add_samples): reference calls stay fixed,
# new samples are recalled one at a time against the reference.

.load_syn <- function() {
  m <- as.matrix(read.table(test_path("fixtures/synthetic_expr.tsv"),
                            sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))
  sm <- read.table(test_path("fixtures/synthetic_samples.tsv"),
                   sep = "\t", header = TRUE, stringsAsFactors = FALSE)
  list(m = m, sm = sm)
}

.clow_fixture <- function() {
  pm_genes <- rownames(pam50_centroids())
  intr <- intrinsic_genes()$Name
  intr_sub <- unique(c("CLDN3", "CLDN4", "CLDN7",
                       setdiff(intr, c("CLDN3", "CLDN4", "CLDN7"))[1:22]))
  samples <- paste0("S", 1:10)
  clow <- c("S1", "S2", "S3")
  set.seed(11)
  pm <- matrix(round(rnorm(length(pm_genes) * 10), 3), length(pm_genes), 10,
               dimnames = list(pm_genes, samples))
  im <- matrix(round(rnorm(length(intr_sub) * 10, 0, 0.5), 3), length(intr_sub), 10,
               dimnames = list(intr_sub, samples))
  for (g in c("CLDN3", "CLDN4", "CLDN7")) {
    im[g, ] <- ifelse(samples %in% clow, -2, 1) + rnorm(10, 0, 0.02)  # correlated low block
  }
  expr <- rbind(pm, im[!rownames(im) %in% rownames(pm), , drop = FALSE])
  sm <- data.frame(sample = samples,
                   clinical_subtype = rep(c("ERpos_HER2neg", "ERneg_HER2neg"), 5),
                   stringsAsFactors = FALSE)
  list(expr = expr, sm = sm)
}

test_that("reference calls stay fixed and new samples are recalled singly", {
  d <- .load_syn()
  ref_ids <- c("S1", "S2", "S3", "S4"); new_ids <- c("S5", "S6")
  ref_expr <- d$m[, ref_ids]; new_expr <- d$m[, new_ids, drop = FALSE]
  ref_sm <- d$sm[d$sm$sample %in% ref_ids, ]; new_sm <- d$sm[d$sm$sample %in% new_ids, ]

  out <- suppressWarnings(pam50_add_samples(
    ref_expr, ref_sm, new_expr, new_sm,
    subtype_col = "clinical_subtype", id_col = "sample", map_symbols = FALSE))

  expect_equal(nrow(out), 6L)
  expect_equal(out$added, c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))

  # reference calls identical to a reference-only run
  ref_only <- suppressWarnings(pam50_subtype(
    ref_expr, samples = ref_sm, subtype_col = "clinical_subtype",
    id_col = "sample", map_symbols = FALSE))
  expect_identical(as.character(out[ref_ids, "call"]),
                   as.character(ref_only$calls[ref_ids, "Call"]))

  # each new sample equals its own (reference + 1) augmented run
  for (nid in new_ids) {
    aug <- suppressWarnings(pam50_subtype(
      cbind(ref_expr, new_expr[, nid, drop = FALSE]),
      samples = rbind(ref_sm, new_sm[new_sm$sample == nid, ]),
      subtype_col = "clinical_subtype", id_col = "sample", map_symbols = FALSE))
    expect_identical(as.character(out[nid, "call"]),
                     as.character(aug$calls[nid, "Call"]))
  }
})

test_that("claudin_low = TRUE recalls CLOW incrementally with reference fixed", {
  clow <- .clow_fixture(); expr <- clow$expr; sm <- clow$sm

  ref_ids <- paste0("S", 1:7); new_ids <- paste0("S", 8:10)
  out <- suppressWarnings(pam50_add_samples(
    expr[, ref_ids], sm[sm$sample %in% ref_ids, ],
    expr[, new_ids], sm[sm$sample %in% new_ids, ],
    subtype_col = "clinical_subtype", id_col = "sample",
    map_symbols = FALSE, claudin_low = TRUE))

  expect_equal(nrow(out), 10L)
  expect_true("call_clow" %in% colnames(out))
  expect_equal(out$added, c(rep(FALSE, 7), rep(TRUE, 3)))

  # reference CLOW assignments unchanged vs a reference-only clustered run
  ref_only <- suppressWarnings(pam50_subtype(
    expr[, ref_ids], samples = sm[sm$sample %in% ref_ids, ],
    subtype_col = "clinical_subtype", id_col = "sample",
    map_symbols = FALSE, cluster = TRUE))
  expect_identical(as.character(out[ref_ids, "call_clow"]),
                   as.character(ref_only$calls[ref_ids, "Call_CLOW"]))
})

test_that("add output uses the clean schema and keeps the HER2 signature", {
  d <- .load_syn()
  ref_ids <- c("S1", "S2", "S3", "S4"); new_ids <- c("S5", "S6")
  ref_sm <- d$sm[d$sm$sample %in% ref_ids, ]; new_sm <- d$sm[d$sm$sample %in% new_ids, ]
  out <- suppressWarnings(pam50_add_samples(
    d$m[, ref_ids], ref_sm, d$m[, new_ids, drop = FALSE], new_sm,
    subtype_col = "clinical_subtype", id_col = "sample", map_symbols = FALSE))

  expect_identical(colnames(out), c(intrinsix:::.clean_call_cols, "added"))
  expect_false(any(duplicated(colnames(out))))

  # both Her2 columns survive, matching the native classifier output
  ref_only <- suppressWarnings(pam50_subtype(
    d$m[, ref_ids], samples = ref_sm, subtype_col = "clinical_subtype",
    id_col = "sample", map_symbols = FALSE))
  expect_equal(as.numeric(out[ref_ids, "score_her2"]), as.numeric(ref_only$calls[ref_ids, 2]))
  expect_equal(as.numeric(out[ref_ids, "her2_signature"]), as.numeric(ref_only$calls[ref_ids, 14]))
  expect_false(anyNA(out$her2_signature))
})

test_that("reference_calls may be native or clean (pam50_calls.tsv) and give the same result", {
  d <- .load_syn()
  ref_ids <- c("S1", "S2", "S3", "S4"); new_ids <- c("S5", "S6")
  ref_sm <- d$sm[d$sm$sample %in% ref_ids, ]; new_sm <- d$sm[d$sm$sample %in% new_ids, ]
  native <- suppressWarnings(pam50_subtype(
    d$m[, ref_ids], samples = ref_sm, subtype_col = "clinical_subtype",
    id_col = "sample", map_symbols = FALSE))$calls
  # a run-style table: id-keyed, metadata columns before the clean classifier block
  clean <- cbind(data.frame(tissue = rep("t", nrow(native)), row.names = rownames(native)),
                 intrinsix:::.clean_calls(native))
  add <- function(rc) suppressWarnings(pam50_add_samples(
    d$m[, ref_ids], ref_sm, d$m[, new_ids, drop = FALSE], new_sm, reference_calls = rc,
    subtype_col = "clinical_subtype", id_col = "sample", map_symbols = FALSE))
  expect_identical(add(native), add(clean))
  expect_identical(add(native), add(NULL))
})

test_that("unrecognised call layouts and mismatched reference columns are errors", {
  expect_error(intrinsix:::.clean_calls(data.frame(a = 1)), "unrecognised call-table layout")

  clow <- .clow_fixture()
  ref_ids <- paste0("S", 1:7); new_ids <- paste0("S", 8:10)
  # reference calls computed without clustering, but claudin_low = TRUE for the add
  ref_calls <- suppressWarnings(pam50_subtype(
    clow$expr[, ref_ids], samples = clow$sm[clow$sm$sample %in% ref_ids, ],
    subtype_col = "clinical_subtype", id_col = "sample", map_symbols = FALSE))$calls
  expect_error(suppressWarnings(pam50_add_samples(
    clow$expr[, ref_ids], clow$sm[clow$sm$sample %in% ref_ids, ],
    clow$expr[, new_ids], clow$sm[clow$sm$sample %in% new_ids, ],
    reference_calls = ref_calls, subtype_col = "clinical_subtype", id_col = "sample",
    map_symbols = FALSE, claudin_low = TRUE)), "different columns")
})

test_that("the `intrinsix add` CLI runs a config end to end", {
  d <- .load_syn()
  td <- withr::local_tempdir()
  ref_ids <- c("S1", "S2", "S3", "S4"); new_ids <- c("S5", "S6")
  write.table(data.frame(gene = rownames(d$m), d$m[, ref_ids], check.names = FALSE),
              file.path(td, "ref_expr.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(data.frame(gene = rownames(d$m), d$m[, new_ids], check.names = FALSE),
              file.path(td, "new_expr.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(d$sm[d$sm$sample %in% ref_ids, ], file.path(td, "ref_sm.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(d$sm[d$sm$sample %in% new_ids, ], file.path(td, "new_sm.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cfg <- list(
    sample_id_column = "sample", subtype_column = "clinical_subtype", zhao = TRUE,
    classifier = list(calibration = -1, collapse_method = "mean"),
    claudin_low = FALSE, map_symbols = FALSE,
    reference = list(expression = file.path(td, "ref_expr.tsv"),
                     samples = file.path(td, "ref_sm.tsv")),
    new = list(expression = file.path(td, "new_expr.tsv"),
               samples = file.path(td, "new_sm.tsv")),
    outs = list(output = file.path(td, "out", "calls_full.tsv"))
  )
  yaml::write_yaml(cfg, file.path(td, "add.yaml"))

  suppressWarnings(cli(c("add", "--config", file.path(td, "add.yaml"))))

  res <- read.table(file.path(td, "out", "calls_full.tsv"), sep = "\t",
                    header = TRUE, check.names = FALSE)
  expect_equal(nrow(res), 6L)
  expect_true("added" %in% colnames(res))
  expect_equal(sum(res$added), 2L)
  expect_identical(colnames(res), c("sample", intrinsix:::.clean_call_cols, "added"))
})

test_that("pam50_id_col keeps add drift-proof when gene symbols have drifted", {
  skip_if_not_installed("SummarizedExperiment")
  d <- .load_syn()                               # rows are pcrID already
  m <- d$m
  rd <- S4Vectors::DataFrame(
    gene_name = paste0("DRIFT_", seq_len(nrow(m))),  # deliberately non-matching symbols
    pam50_symbol = rownames(m))                       # the stable classifier pcrID
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(expr = m), rowData = rd,
    colData = S4Vectors::DataFrame(d$sm, row.names = d$sm$sample))
  ref_ids <- c("S1", "S2", "S3", "S4"); new_ids <- c("S5", "S6")

  stable <- suppressWarnings(pam50_add_samples(
    se[, ref_ids], NULL, se[, new_ids], NULL,
    subtype_col = "clinical_subtype", id_col = "sample",
    gene_col = "gene_name", pam50_id_col = "pam50_symbol"))

  # identical to feeding the pcrID matrix directly (map_symbols = FALSE)
  pcrid <- suppressWarnings(pam50_add_samples(
    m[, ref_ids], d$sm[d$sm$sample %in% ref_ids, ],
    m[, new_ids], d$sm[d$sm$sample %in% new_ids, ],
    subtype_col = "clinical_subtype", id_col = "sample", map_symbols = FALSE))

  expect_identical(rownames(stable), rownames(pcrid))
  expect_identical(as.character(stable$call), as.character(pcrid$call))
  expect_equal(stable$added, c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))
})

test_that("pam50_add_samples rejects new/reference id collisions", {
  d <- .load_syn()
  expect_error(
    suppressWarnings(pam50_add_samples(
      d$m[, c("S1", "S2")], d$sm[d$sm$sample %in% c("S1", "S2"), ],
      d$m[, "S1", drop = FALSE], d$sm[d$sm$sample == "S1", ],
      subtype_col = "clinical_subtype", id_col = "sample", map_symbols = FALSE)),
    "collide")
})
