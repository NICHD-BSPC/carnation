library(carnation)
library(dplyr)
library(shiny)
library(DESeq2)
library(SummarizedExperiment)
library(ggplot2)
library(ggrepel)
library(plotly)

# Test get_y_init function
test_that("get_y_init calculates correct y-axis limits", {
  # Create test data frame
  df <- data.frame(count = c(10, 20, 30, 40, 50))

  # Test with y_delta = 0.1 and pseudocount = 1
  result <- get_y_init(df, y_delta = 0.1, pseudocount = 1)

  # Expected values:
  # df$count becomes c(11, 21, 31, 41, 51)
  # df.max = 51, df.min = 11
  # max.init = round((1 + 0.1) * 51) = round(56.1) = 56
  # min.init = round((1 - 0.1) * 11) = round(9.9) = 10
  expect_equal(result, c(10, 56))

  # Test with y_delta = 0.2 and pseudocount = 0
  result <- get_y_init(df, y_delta = 0.2, pseudocount = 0)

  # Expected values:
  # df$count remains c(10, 20, 30, 40, 50)
  # df.max = 50, df.min = 10
  # max.init = round((1 + 0.2) * 50) = round(60) = 60
  # min.init = round((1 - 0.2) * 10) = round(8) = 8
  expect_equal(result, c(8, 60))

  # Test with very small values and pseudocount
  df_small <- data.frame(count = c(0.1, 0.2, 0.3))
  result <- get_y_init(df_small, y_delta = 0.1, pseudocount = 0.5)

  # Expected values:
  # df$count becomes c(0.6, 0.7, 0.8)
  # df.max = 0.8, df.min = 0.6
  # max.init = round((1 + 0.1) * 0.8) = round(0.88) = 1
  # min.init = round((1 - 0.1) * 0.6) = round(0.54) = 1
  # But since min.init < 1, it becomes pseudocount*0.1 = 0.5*0.1 = 0.05
  expect_equal(result, c(0.05, 1))
})

test_that("get_y_init throws error for invalid inputs", {
  # Test with missing 'count' column
  df_invalid <- data.frame(values = c(10, 20, 30))
  expect_error(get_y_init(df_invalid, y_delta = 0.1, pseudocount = 1),
               "Column \"count\" not found in data frame")

  # Test with invalid y_delta (negative)
  df_valid <- data.frame(count = c(10, 20, 30))
  expect_error(get_y_init(df_valid, y_delta = -0.1, pseudocount = 1),
               "y_delta must be between 0 and 1")

  # Test with invalid y_delta (greater than 1)
  expect_error(get_y_init(df_valid, y_delta = 1.1, pseudocount = 1),
               "y_delta must be between 0 and 1")
})

# Test add.set.column function
test_that("add.set.column adds set column correctly", {
  # Create a test matrix
  test_df <- data.frame(
    symbol = c("gene1", "gene2", "gene3"),
    set1 = c(1, 0, 0),
    set2 = c(1, 1, 0),
    set3 = c(0, 1, 1)
  )

  result <- add.set.column(test_df)

  # Check that the result has the correct columns
  expect_true("set" %in% colnames(result))
  expect_true("symbol" %in% colnames(result))

  # Check that the set column is at the beginning
  expect_equal(colnames(result)[2], "set")
  expect_equal(colnames(result)[1], "symbol")

  # Check that the set values are assigned correctly
  # The function should group rows with identical patterns
  # and assign them set names like "set01", "set02", etc.
  unique_sets <- unique(result$set)
  expect_true(length(unique_sets) <= 3) # At most 3 unique patterns in our test data

  # Check that rows with the same pattern have the same set value
  pattern1 <- paste(c(1, 1, 0), collapse = " ")
  pattern2 <- paste(c(0, 1, 1), collapse = " ")
  pattern3 <- paste(c(0, 0, 1), collapse = " ")

  # Get rows with each pattern
  rows_pattern1 <- which(apply(test_df[, c("set1", "set2", "set3")], 1, function(x) paste(x, collapse = " ")) == pattern1)
  if (length(rows_pattern1) > 0) {
    set_value <- result$set[rows_pattern1[1]]
    expect_true(all(result$set[rows_pattern1] == set_value))
  }
})

# Test format_genes function
test_that("format_genes formats gene lists correctly", {
  # Test with a single gene
  expect_equal(format_genes("gene1", sep="\\/", genes.per.line=6), "gene1")

  # Test with multiple genes but fewer than genes.per.line
  gene_list <- "gene1/gene2/gene3"
  expected <- "gene1,gene2,gene3"
  expect_equal(format_genes(gene_list, sep="\\/", genes.per.line=6), expected)

  # Test with more genes than genes.per.line
  gene_list <- "gene1/gene2/gene3/gene4/gene5/gene6/gene7/gene8"
  # Expected: first 6 genes in one group, then the rest
  expected <- "gene1,gene2,gene3,gene4,gene5,gene6, gene7,gene8,"
  expect_equal(format_genes(gene_list, sep="\\/", genes.per.line=6), expected)

  # Test with multiple gene lists
  gene_lists <- c(
    "gene1/gene2/gene3",
    "gene4/gene5/gene6/gene7/gene8/gene9/gene10"
  )
  expected <- c(
    "gene1,gene2,gene3",
    "gene4,gene5,gene6,gene7,gene8,gene9, gene10,"
  )
  expect_equal(format_genes(gene_lists, sep="\\/", genes.per.line=6), expected)
})

# Test top.genes function
test_that("top.genes returns correct top genes", {
  # Create a mock DESeq2 results data frame
  res <- data.frame(
    baseMean = 1:10,
    log2FoldChange = c(3, 2.5, 2, 1.5, 1, -1, -1.5, -2, -1.5, -2),
    padj = c(0.001, 0.005, 0.01, 0.02, 0.05, 0.05, 0.02, 0.01, 0.005, 0.001),
    symbol = paste0("gene", 1:10),
    row.names = paste0("ENSG", 1:10)
  )

  # Test with default parameters (by log2FoldChange)
  result <- top.genes(res, fdr.thres=0.05, fc.thres=0, n=4)
  expect_equal(length(result), 4)
  expect_true(all(result %in% paste0("gene", c(1, 2, 8, 10))))

  # Test with by='padj'
  result <- top.genes(res, fdr.thres=0.05, fc.thres=0, n=4, by='padj')
  expect_equal(length(result), 4)
  expect_true(all(result %in% paste0("gene", c(1, 2, 9, 10))))

  # Test with fc.thres > 0
  result <- top.genes(res, fdr.thres=0.05, fc.thres=2, n=4)
  expect_equal(length(result), 4)
  expect_true(all(result %in% paste0("gene", c(1, 2, 8, 10))))

  # Test with n greater than number of DE genes
  result <- top.genes(res, fdr.thres=0.005, fc.thres=0, n=4)
  expect_equal(length(result), 2)
  expect_true(all(result %in% paste0("gene", c(1, 10))))
})

# Test get_project_name_from_path function
test_that("get_project_name_from_path extracts project name correctly", {
  # Test with standard path
  path <- "/path/to/project/test/main.pattern.rds"
  result <- get_project_name_from_path(path, depth=2, end_offset=0, fsep="/")
  expect_equal(result, "project/test")

  # Test with staging directory
  path <- "/path/to/project/dev/test/main.pattern.rds"
  result <- get_project_name_from_path(path, depth=2, end_offset=0, staging_dir="dev", fsep="/")
  expect_equal(result, "project/dev/test")

  # Test with end_offset
  path <- "/path/to/project/test/subdir/main.pattern.rds"
  result <- get_project_name_from_path(path, depth=3, end_offset=1, fsep="/")
  expect_equal(result, "project/test")
})

test_that("pattern validation accepts grouped results and checks explicit sample IDs", {
  pattern <- data.frame(
    genes = c("gene1", "gene2"),
    value = c(1, 2),
    sample = c("001", "001"),
    cluster = c("early", "late")
  )
  sample_ids <- c("001", "002")

  expect_true(is_valid_pattern_obj(pattern, sample_ids = sample_ids))
  expect_true(is_valid_pattern_obj(list(normalized = pattern), sample_ids = sample_ids))

  grouped <- data.frame(
    genes = c("gene1", "gene2"),
    value = c(1, 2),
    merge = c("treated", "control"),
    cluster = c("early", "late")
  )
  expect_true(is_valid_pattern_obj(grouped, sample_ids = sample_ids))
  expect_true(is_valid_pattern_obj(list(normalized = grouped), sample_ids = sample_ids))

  pattern$sample[1] <- " "
  expect_message(
    expect_false(is_valid_pattern_obj(pattern, sample_ids = sample_ids)),
    "nonempty sample IDs"
  )
  pattern$sample[1] <- "003"
  expect_message(
    expect_false(is_valid_pattern_obj(pattern, sample_ids = sample_ids)),
    "unknown sample IDs: 003"
  )
})

test_that("validate_carnation_object validates dds references and labels", {
  dds <- create_mock_dds()
  rld <- DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
  res <- create_mock_results()

  rownames(res) <- rownames(dds)
  res$gene <- rownames(res)

  expect_error(
    validate_carnation_object(
      res_list = list(comp1 = list(res = res, dds = "missing", label = "A vs B")),
      dds_list = list(main = dds),
      rld_list = list(main = rld)
    ),
    "references unknown dds_list entry"
  )

  expect_error(
    validate_carnation_object(
      res_list = list(comp1 = res),
      dds_list = list(main = dds),
      rld_list = list(main = rld),
      labels = list(other = "A vs B")
    ),
    "labels is missing entries for: comp1"
  )

  obj <- validate_carnation_object(
    res_list = list(comp1 = res),
    dds_list = list(main = dds),
    rld_list = list(main = rld),
    labels = list(comp1 = "Custom label")
  )

  expect_equal(obj$labels$comp1, "Custom label")
  expect_equal(obj$dds_mapping$comp1, "main")
})

test_that("validate_carnation_object returns normalized inputs", {
  dds <- create_mock_dds()
  res <- create_mock_results()

  rownames(res) <- rownames(dds)
  res$gene <- rownames(res)
  res$symbol <- NULL

  validated <- validate_carnation_object(
    res_list = list(comp1 = res),
    dds_list = list(main = dds),
    labels = list(comp1 = "Validated label")
  )

  expect_true(all(c("res_list", "dds_list", "labels", "dds_mapping") %in% names(validated)))
  expect_false("rld_list" %in% names(validated))
  expect_equal(validated$res_list$comp1$label, "Validated label")
  expect_true("symbol" %in% colnames(validated$res_list$comp1$res))
  expect_equal(validated$res_list$comp1$dds, "main")
})

test_that("validate_carnation_object normalizes mixed res_list shapes", {
  dds <- create_mock_dds()
  res1 <- create_mock_results()
  res2 <- create_mock_results()

  rownames(res1) <- rownames(dds)
  rownames(res2) <- rownames(dds)
  res1$gene <- rownames(res1)
  res2$gene <- rownames(res2)

  validated <- validate_carnation_object(
    res_list = list(
      comp1 = res1,
      comp2 = list(res = res2, dds = "main", label = "Second")
    ),
    dds_list = list(main = dds),
    labels = list(comp1 = "First", comp2 = "Second override")
  )

  expect_true(all(vapply(validated$res_list,
                         function(x) all(c("res", "dds", "label") %in% names(x)),
                         logical(1))))
  expect_equal(validated$res_list$comp1$label, "First")
  expect_equal(validated$res_list$comp2$label, "Second override")
  expect_equal(validated$res_list$comp1$dds, "main")
  expect_equal(validated$res_list$comp2$dds, "main")
})

test_that("validate_carnation_object validates dds_mapping if res_list has df", {
  dds <- create_mock_dds()
  res1 <- create_mock_results()

  rownames(res1) <- rownames(dds)
  res1$gene <- rownames(res1)

  expect_error(
    validated <- validate_carnation_object(
      res_list = list(
        comp1 = res1
      ),
      dds_list = list(main = dds, main2 = dds),
      labels = list(comp1 = "First")
    ),
    "If res_list is list of data frames and length\\(dds_list\\) > 1, dds_mapping must be specified"
  )

  validated <- validate_carnation_object(
    res_list = list(
      comp1 = res1
    ),
    dds_list = list(main = dds, main2 = dds),
    labels = list(comp1 = "First"),
    dds_mapping = list(comp1 = "main")
  )
  expect_equal(validated$res_list$comp1$dds, "main")
})


test_that("validate_carnation_object validates names and rld compatibility", {
  dds <- create_mock_dds()
  rld <- DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
  res <- create_mock_results()

  rownames(res) <- rownames(dds)
  res$gene <- rownames(res)

  bad_rld <- rld[, -1]

  expect_error(
    validate_carnation_object(
      res_list = structure(list(res), names = "bad name"),
      dds_list = list(main = dds),
      rld_list = list(main = rld)
    ),
    "res_list names cannot contain white-space or commas"
  )

  expect_error(
    validate_carnation_object(
      res_list = list(comp1 = res),
      dds_list = list(main = dds),
      rld_list = list(main = bad_rld)
    ),
    "must have the same sample columns as its dds_list entry"
  )
})

test_that("make_final_object preserves unmapped row names when symbol map is incomplete", {
  dds <- create_mock_dds()
  rld <- DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
  res <- create_mock_results()

  rownames(res) <- rownames(dds)
  res$gene <- rownames(res)
  res$symbol <- NA_character_
  res$symbol[1:10] <- paste0("SYM", 1:10)

  obj <- list(
    res_list = list(comp1 = list(res = res, dds = "main", label = "Comp 1")),
    dds_list = list(main = dds),
    rld_list = list(main = rld)
  )

  final_obj <- make_final_object(obj)

  expect_equal(rownames(final_obj$dds$main)[11:length(rownames(final_obj$dds$main))],
               rownames(dds)[11:length(rownames(dds))])
  expect_equal(rownames(final_obj$rld$main)[11:length(rownames(final_obj$rld$main))],
               rownames(rld)[11:length(rownames(rld))])
})

test_that("validate_carnation_object rejects malformed counts and optional names", {
  dds <- create_mock_dds()
  res <- create_mock_results()

  rownames(res) <- rownames(dds)
  res$gene <- rownames(res)

  bad_counts <- data.frame(gene = rownames(dds))

  expect_error(
    validate_carnation_object(
      res_list = list(comp1 = res),
      dds_list = list(main = bad_counts),
      metadata = data.frame(sample = character())
    ),
    "must contain a gene ID column and at least one sample column"
  )

  expect_error(
    validate_carnation_object(
      res_list = list(comp1 = res),
      dds_list = list(main = dds),
      enrich_list = structure(list(list(changed = list(a = create_mock_enrichment(),
                                                       a = create_mock_enrichment()))),
                              names = "fe1")
    ),
    "contains duplicate pathway names"
  )

  expect_error(
    validate_carnation_object(
      res_list = list(comp1 = res),
      dds_list = structure(list(dds), names = "bad name")
    ),
    "dds_list names cannot contain white-space or commas"
  )
})

test_that("materialize_carnation_object generates missing derived objects", {
  dds <- create_mock_dds()
  res <- create_mock_results()

  rownames(res) <- rownames(dds)
  res$gene <- rownames(res)

  validated <- validate_carnation_object(
    res_list = list(comp1 = res),
    dds_list = list(main = dds)
  )
  materialized <- materialize_carnation_object(validated, cores = 1)

  expect_true("rld_list" %in% names(materialized))
  expect_true(inherits(materialized$rld_list$main, "DESeqTransform"))
})

test_that("set_config updates supported config fields", {
  cfg_out <- tempfile(fileext = ".yaml")

  updated <- set_config(
    config_path = cfg_out,
    de_analysis = list(
      column_names = list(
        padj = c("qvalue", "adj_pval"),
        log2FoldChange = "avg_log2FC"
      )
    ),
    fdr_threshold = 0.05,
    log2fc_threshold = 1.5,
    max_upload_size = 64,
    cores = 3,
    pattern = "carnation"
  )

  expect_equal(updated$ui$de_analysis$filters$fdr_threshold, 0.05)
  expect_equal(updated$ui$de_analysis$filters$log2fc_threshold, 1.5)
  expect_equal(updated$max_upload_size, 64)
  expect_equal(updated$server$cores, 3L)
  expect_equal(updated$server$pattern, "carnation")
  expect_true(all(c("qvalue", "adj_pval") %in%
                    updated$server$de_analysis$column_names$padj))
  expect_true("avg_log2FC" %in%
                updated$server$de_analysis$column_names$log2FoldChange)

  saved <- yaml::read_yaml(cfg_out)
  expect_equal(saved$ui$de_analysis$filters$fdr_threshold, 0.05)
  expect_equal(saved$ui$de_analysis$filters$log2fc_threshold, 1.5)
  expect_equal(saved$max_upload_size, 64)
  expect_equal(saved$server$cores, 3L)
  expect_equal(saved$server$pattern, "carnation")
})

test_that("set_config rejects unsupported or invalid config updates", {
  cfg_out <- tempfile(fileext = ".yaml")

  expect_error(
    set_config(
      config_path = cfg_out,
      de_analysis = list(style = list(global = "body {}"))
    ),
    "`de_analysis` must be a list containing only `column_names`."
  )

  expect_error(
    set_config(
      config_path = cfg_out,
      de_analysis = list(column_names = list(stat = "waldStat"))
    ),
    "Unsupported `de_analysis\\$column_names` entries: stat"
  )

  expect_error(
    set_config(config_path = cfg_out, fdr_threshold = 2),
    "`fdr_threshold` must be a single numeric value between 0 and 1."
  )

  expect_error(
    set_config(config_path = cfg_out, log2fc_threshold = -1),
    "`log2fc_threshold` must be a single non-negative numeric value."
  )

  expect_error(
    set_config(config_path = cfg_out, max_upload_size = 0),
    "`max_upload_size` must be a single positive numeric value."
  )

  expect_error(
    set_config(config_path = cfg_out, cores = 1.5),
    "`cores` must be a single positive integer value."
  )

  expect_error(
    set_config(config_path = cfg_out, pattern = 1),
    "`pattern` must be a single character value."
  )
})

test_that("get_config merges only supported local overrides", {
  cfg_out <- tempfile(fileext = ".yaml")
  init_local_config(cfg_out)

  local_cfg <- yaml::read_yaml(cfg_out)
  local_cfg$ui$de_analysis$filters$fdr_threshold <- 0.2
  local_cfg$style$global <- "body { color: red; }"
  local_cfg$server$de_analysis$column_names$padj <- c("padj", "qvalue")
  local_cfg$server$pattern <- "carnation"
  yaml::write_yaml(local_cfg, cfg_out)

  merged <- get_config(config_path = cfg_out)
  default_cfg <- yaml::read_yaml(system.file("extdata", "config.yaml",
                                             package = "carnation"))

  expect_equal(merged$ui$de_analysis$filters$fdr_threshold, 0.2)
  expect_true("qvalue" %in% merged$server$de_analysis$column_names$padj)
  expect_equal(merged$server$pattern, "carnation")
  expect_equal(merged$style$global, default_cfg$style$global)
})

# Test fromList.with.names function
test_that("fromList.with.names creates correct binary matrix", {
  # Create test list
  test_list <- list(
    set1 = c(gene1 = "Gene1", gene2 = "Gene2", gene3 = "Gene3"),
    set2 = c(gene2 = "Gene2", gene3 = "Gene3", gene4 = "Gene4"),
    set3 = c(gene3 = "Gene3", gene4 = "Gene4", gene5 = "Gene5")
  )

  result <- fromList.with.names(test_list)

  # Check dimensions and column names
  expect_equal(ncol(result), 4)  # 3 sets + symbol column
  expect_equal(nrow(result), 5)  # 5 unique genes
  expect_equal(colnames(result)[2:4], c("set1", "set2", "set3"))

  # Check that the first column is 'symbol'
  expect_equal(colnames(result)[1], "symbol")

  # Check binary values for specific genes
  # gene1 should be in set1 only
  gene1_row <- which(rownames(result) == "gene1")
  expect_equal(as.numeric(result[gene1_row, c("set1", "set2", "set3")]), c(1, 0, 0))

  # gene3 should be in all sets
  gene3_row <- which(rownames(result) == "gene3")
  expect_equal(as.numeric(result[gene3_row, c("set1", "set2", "set3")]), c(1, 1, 1))

  # gene5 should be in set3 only
  gene5_row <- which(rownames(result) == "gene5")
  expect_equal(as.numeric(result[gene5_row, c("set1", "set2", "set3")]), c(0, 0, 1))

  # Check symbol values
  expect_equal(result$symbol[gene1_row], "Gene1")
  expect_equal(result$symbol[gene3_row], "Gene3")
})

# Test PCA plotting function
test_that("plotPCA.san function works correctly", {
  # Create mock data
  mock_dds <- create_mock_dds()
  mock_rld <- varianceStabilizingTransformation(mock_dds, blind=TRUE)

  # Test basic PCA plot generation
  p <- plotPCA.san(mock_rld, intgroup = "condition", pcx = 1, pcy = 2, ntop = 100)

  # Test that a plotly object is returned
  expect_true(heatmaply::is.plotly(p))

  # Test with 3D plot
  p3d <- plotPCA.san(mock_rld, intgroup = "condition", pcx = 1, pcy = 2, pcz = 3, ntop = 100)
  expect_true(heatmaply::is.plotly(p3d))

  # Test with gene loadings
  p_loadings <- plotPCA.san(mock_rld, intgroup = "condition", pcx = 1, pcy = 2,
                           ntop = 100, loadings = TRUE, loadings_ngenes = 5)
  expect_true(heatmaply::is.plotly(p_loadings))
})

# Test plotMA.label function
test_that("plotMA.label creates correct MA plot", {
  # Create mock results data
  mock_res <- create_mock_results(50)

  # Make some genes significantly differentially expressed
  mock_res$padj[1:10] <- 0.001  # Significant genes
  mock_res$log2FoldChange[1:5] <- c(2, 3, -2, -3, 2.5)  # Up and down regulated
  mock_res$log2FoldChange[6:10] <- c(-1.5, 1.8, -2.2, 2.8, -1.2)

  # Test basic MA plot generation
  p <- plotMA.label(mock_res, fdr.thres = 0.01, fc.thres = 0)

  # Test that a ggplot object is returned
  expect_true(is_ggplot(p))

  # Test that the plot has the expected layers
  expect_true(length(p$layers) > 0)

  # Test with custom parameters
  p_custom <- plotMA.label(mock_res, fdr.thres = 0.05, fc.thres = 1,
                          fc.lim = c(-4, 4))
  expect_true(is_ggplot(p_custom))

  # Test with gene labels
  lab_genes <- c("GENE1", "GENE2", "GENE3")
  p_labeled <- plotMA.label(mock_res, fdr.thres = 0.01, fc.thres = 0,
                           lab.genes = lab_genes)
  expect_true(is_ggplot(p_labeled))

  # Test that the plot has more layers when genes are labeled
  expect_true(length(p_labeled$layers) >= length(p$layers))
})

test_that("plotMA.label handles edge cases correctly", {
  # Test with minimal data
  minimal_res <- data.frame(
    baseMean = c(100, 200, 300),
    log2FoldChange = c(1, -1, 0),
    padj = c(0.001, 0.05, 0.5),
    symbol = c("GENE1", "GENE2", "GENE3"),
    row.names = c("gene1", "gene2", "gene3")
  )

  p <- plotMA.label(minimal_res)
  expect_true(is_ggplot(p))

  # Test with missing symbol column
  no_symbol_res <- minimal_res
  no_symbol_res$symbol <- NULL

  p_no_symbol <- plotMA.label(no_symbol_res)
  expect_true(is_ggplot(p_no_symbol))

  # Test with NA values
  na_res <- minimal_res
  na_res$log2FoldChange[1] <- NA
  na_res$padj[2] <- NA

  p_na <- plotMA.label(na_res)
  expect_true(is_ggplot(p_na))
})

test_that("plotMA.label throws errors for invalid inputs", {
  # Test with missing required columns
  invalid_res <- data.frame(
    baseMean = c(100, 200),
    pvalue = c(0.01, 0.05)
  )

  expect_error(plotMA.label(invalid_res),
               'DE analysis results must contain "padj" & "log2FoldChange" columns')

  # Test with missing padj column
  missing_padj <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, -1)
  )

  expect_error(plotMA.label(missing_padj),
               'DE analysis results must contain "padj" & "log2FoldChange" columns')
})

# Test plotMA.label_ly function (interactive plotly version)
test_that("plotMA.label_ly creates correct interactive MA plot", {
  # Create mock results data
  mock_res <- create_mock_results(50)

  # Make some genes significantly differentially expressed
  mock_res$padj[1:10] <- 0.001  # Significant genes
  mock_res$log2FoldChange[1:5] <- c(2, 3, -2, -3, 2.5)  # Up and down regulated
  mock_res$log2FoldChange[6:10] <- c(-1.5, 1.8, -2.2, 2.8, -1.2)

  # Test basic interactive MA plot generation
  p <- plotMA.label_ly(mock_res, fdr.thres = 0.01, fc.thres = 0)

  # Test that a plotly object is returned
  expect_true(heatmaply::is.plotly(p))

  # Test with custom parameters
  p_custom <- plotMA.label_ly(mock_res, fdr.thres = 0.05, fc.thres = 1,
                             fc.lim = c(-4, 4))
  expect_true(heatmaply::is.plotly(p_custom))

  # Test with gene labels
  lab_genes <- c("GENE1", "GENE2", "GENE3")
  p_labeled <- plotMA.label_ly(mock_res, fdr.thres = 0.01, fc.thres = 0,
                              lab.genes = lab_genes)
  expect_true(heatmaply::is.plotly(p_labeled))
})

test_that("plotMA.label_ly handles edge cases correctly", {
  # Test with minimal data
  minimal_res <- data.frame(
    baseMean = c(100, 200, 300),
    log2FoldChange = c(1, -1, 0),
    padj = c(0.001, 0.05, 0.5),
    symbol = c("GENE1", "GENE2", "GENE3"),
    row.names = c("gene1", "gene2", "gene3")
  )

  p <- plotMA.label_ly(minimal_res)
  expect_true(heatmaply::is.plotly(p))

  # Test with missing symbol column
  no_symbol_res <- minimal_res
  no_symbol_res$symbol <- NULL

  p_no_symbol <- plotMA.label_ly(no_symbol_res)
  expect_true(heatmaply::is.plotly(p_no_symbol))

  # Test with NA values
  na_res <- minimal_res
  na_res$log2FoldChange[1] <- NA
  na_res$padj[2] <- NA

  p_na <- plotMA.label_ly(na_res)
  expect_true(heatmaply::is.plotly(p_na))
})

test_that("plotMA.label_ly throws errors for invalid inputs", {
  # Test with missing required columns
  invalid_res <- data.frame(
    baseMean = c(100, 200),
    pvalue = c(0.01, 0.05)
  )

  expect_error(plotMA.label_ly(invalid_res),
               'DE analysis results must contain "padj" & "log2FoldChange" columns')

  # Test with missing log2FoldChange column
  missing_lfc <- data.frame(
    baseMean = c(100, 200),
    padj = c(0.01, 0.05)
  )

  expect_error(plotMA.label_ly(missing_lfc),
               'DE analysis results must contain "padj" & "log2FoldChange" columns')
})

# Test MA plot data processing logic
test_that("MA plot functions process data correctly", {
  # Create test data with known values
  test_res <- data.frame(
    baseMean = c(100, 200, 300, 400, 500),
    log2FoldChange = c(2, -2, 0.5, -0.5, 10),  # Include extreme value
    padj = c(0.001, 0.001, 0.1, 0.1, 0.001),
    symbol = c("UP1", "DOWN1", "NS1", "NS2", "EXTREME"),
    row.names = c("gene1", "gene2", "gene3", "gene4", "gene5")
  )

  # Test that extreme values are handled (should be clipped to fc.lim)
  p_ggplot <- plotMA.label(test_res, fdr.thres = 0.01, fc.thres = 0, fc.lim = c(-5, 5))
  expect_true(is_ggplot(p_ggplot))

  p_plotly <- plotMA.label_ly(test_res, fdr.thres = 0.01, fc.thres = 0, fc.lim = c(-5, 5))
  expect_true(heatmaply::is.plotly(p_plotly))

  # Test with different significance thresholds
  p_strict <- plotMA.label(test_res, fdr.thres = 0.0001, fc.thres = 1)
  expect_true(is_ggplot(p_strict))

  p_lenient <- plotMA.label(test_res, fdr.thres = 0.1, fc.thres = 0)
  expect_true(is_ggplot(p_lenient))
})

# Test symbol column handling
test_that("MA plot functions handle symbol columns correctly", {
  # Test with SYMBOL column (uppercase)
  res_symbol <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.05),
    SYMBOL = c("GENE1", "GENE2"),
    row.names = c("gene1", "gene2")
  )

  p1 <- plotMA.label(res_symbol)
  expect_true(is_ggplot(p1))

  p1_ly <- plotMA.label_ly(res_symbol)
  expect_true(heatmaply::is.plotly(p1_ly))

  # Test with ALIAS column
  res_alias <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.05),
    ALIAS = c("ALIAS1", "ALIAS2"),
    row.names = c("gene1", "gene2")
  )

  p2 <- plotMA.label(res_alias)
  expect_true(is_ggplot(p2))

  p2_ly <- plotMA.label_ly(res_alias)
  expect_true(heatmaply::is.plotly(p2_ly))

  # Test with NA symbols
  res_na_symbol <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.05),
    symbol = c("GENE1", NA),
    row.names = c("gene1", "gene2")
  )

  p3 <- plotMA.label(res_na_symbol)
  expect_true(is_ggplot(p3))

  p3_ly <- plotMA.label_ly(res_na_symbol)
  expect_true(heatmaply::is.plotly(p3_ly))
})

## Volcano module unit tests ###################

# Test plotVolcano.label function
test_that("plotVolcano.label creates correct Volcano plot", {
  # Create mock results data
  mock_res <- create_mock_results(50)

  # Make some genes significantly differentially expressed
  mock_res$padj[1:10] <- 0.001  # Significant genes
  mock_res$log2FoldChange[1:5] <- c(2, 3, -2, -3, 2.5)  # Up and down regulated
  mock_res$log2FoldChange[6:10] <- c(-1.5, 1.8, -2.2, 2.8, -1.2)

  # Test basic Volcano plot generation
  p <- plotVolcano.label(mock_res, fdr.thres = 0.01, fc.thres = 0)

  # Test that a ggplot object is returned
  expect_true(is_ggplot(p))

  # Test that the plot has the expected layers
  expect_true(length(p$layers) > 0)

  # Test with custom parameters
  p_custom <- plotVolcano.label(mock_res, fdr.thres = 0.05, fc.thres = 1,
                                fc.lim = c(-4, 4),
                                y.axis.lim = c(0, 10),
                                color_by = "baseMean", colorscale = "magma",
                                alpha = 0.4)
  expect_true(is_ggplot(p_custom))

  # Test coloring by significance
  p_significance <- plotVolcano.label(mock_res, color_by = "significance")
  expect_true(is_ggplot(p_significance))

  # Test with gene labels
  lab_genes <- c("GENE1", "GENE2", "GENE3")
  p_labeled <- plotVolcano.label(mock_res, fdr.thres = 0.01, fc.thres = 0,
                                 lab.genes = lab_genes)
  expect_true(is_ggplot(p_labeled))

  # Test that the plot has more layers when genes are labeled
  expect_true(length(p_labeled$layers) >= length(p$layers))
})

test_that("plotVolcano.label handles edge cases correctly", {
  # Test with minimal data
  minimal_res <- data.frame(
    baseMean = c(100, 200, 300),
    log2FoldChange = c(1, -1, 0),
    padj = c(0.001, 0.05, 0.5),
    symbol = c("GENE1", "GENE2", "GENE3"),
    row.names = c("gene1", "gene2", "gene3")
  )

  p <- plotVolcano.label(minimal_res, pvalue_padj_switch = "padj")
  expect_true(is_ggplot(p))

  # Test with missing symbol column
  no_symbol_res <- minimal_res
  no_symbol_res$symbol <- NULL

  p_no_symbol <- plotVolcano.label(
    no_symbol_res,
    pvalue_padj_switch = "padj"
  )
  expect_true(is_ggplot(p_no_symbol))

  # Test with NA and infinite -log10 adjusted p-values
  na_res <- minimal_res
  na_res$log2FoldChange[1] <- NA
  na_res$padj[2] <- NA
  na_res$padj[3] <- 0

  p_na <- plotVolcano.label(
    na_res,
    y.axis.lim = c(0, 10),
    pvalue_padj_switch = "padj"
  )
  expect_true(is_ggplot(p_na))
})

test_that("plotVolcano.label throws errors for invalid inputs", {
  # Test with missing required columns
  invalid_res <- data.frame(
    baseMean = c(100, 200),
    pvalue = c(0.01, 0.05)
  )

  expect_error(plotVolcano.label(invalid_res),
               'DE analysis results must contain "padj", "baseMean" & "log2FoldChange" columns')

  # Test with missing padj column
  missing_padj <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, -1)
  )

  expect_error(plotVolcano.label(missing_padj),
               'DE analysis results must contain "padj", "baseMean" & "log2FoldChange" columns')

  # Test with missing baseMean column
  missing_base_mean <- data.frame(
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.05)
  )

  expect_error(plotVolcano.label(missing_base_mean),
               'DE analysis results must contain "padj", "baseMean" & "log2FoldChange" columns')

  # Test with invalid color and alpha parameters
  valid_res <- create_mock_results(10)
  expect_error(plotVolcano.label(valid_res, color_by = "unknown"))
  expect_error(plotVolcano.label(valid_res, alpha = -0.1),
               "between 0 and 1")
})

# Test plotVolcano.label_ly function (interactive plotly version)
test_that("plotVolcano.label_ly creates correct interactive Volcano plot", {
  # Create mock results data
  mock_res <- create_mock_results(50)

  # Make some genes significantly differentially expressed
  mock_res$padj[1:10] <- 0.001  # Significant genes
  mock_res$log2FoldChange[1:5] <- c(2, 3, -2, -3, 2.5)  # Up and down regulated
  mock_res$log2FoldChange[6:10] <- c(-1.5, 1.8, -2.2, 2.8, -1.2)

  # Test basic interactive Volcano plot generation
  p <- plotVolcano.label_ly(mock_res, fdr.thres = 0.01, fc.thres = 0)

  # Test that a plotly object is returned
  expect_true(heatmaply::is.plotly(p))

  # Test with custom parameters
  p_custom <- plotVolcano.label_ly(mock_res, fdr.thres = 0.05, fc.thres = 1,
                                   fc.lim = c(-4, 4),
                                   y.axis.lim = c(0, 10),
                                   color_by = "baseMean", colorscale = "magma",
                                   alpha = 0.4)
  expect_true(heatmaply::is.plotly(p_custom))

  # Test coloring by significance
  p_significance <- plotVolcano.label_ly(mock_res, color_by = "significance")
  expect_true(heatmaply::is.plotly(p_significance))

  # Test with gene labels
  lab_genes <- c("GENE1", "GENE2", "GENE3")
  p_labeled <- plotVolcano.label_ly(mock_res, fdr.thres = 0.01, fc.thres = 0,
                                    lab.genes = lab_genes)
  expect_true(heatmaply::is.plotly(p_labeled))
})

test_that("plotVolcano.label_ly handles edge cases correctly", {
  # Test with minimal data
  minimal_res <- data.frame(
    baseMean = c(100, 200, 300),
    log2FoldChange = c(1, -1, 0),
    padj = c(0.001, 0.05, 0.5),
    symbol = c("GENE1", "GENE2", "GENE3"),
    row.names = c("gene1", "gene2", "gene3")
  )

  p <- plotVolcano.label_ly(minimal_res, pvalue_padj_switch = "padj")
  expect_true(heatmaply::is.plotly(p))

  # Test with missing symbol column
  no_symbol_res <- minimal_res
  no_symbol_res$symbol <- NULL

  p_no_symbol <- plotVolcano.label_ly(
    no_symbol_res,
    pvalue_padj_switch = "padj"
  )
  expect_true(heatmaply::is.plotly(p_no_symbol))

  # Test with NA and infinite -log10 adjusted p-values
  na_res <- minimal_res
  na_res$log2FoldChange[1] <- NA
  na_res$padj[2] <- NA
  na_res$padj[3] <- 0

  p_na <- plotVolcano.label_ly(
    na_res,
    y.axis.lim = c(0, 10),
    pvalue_padj_switch = "padj"
  )
  expect_true(heatmaply::is.plotly(p_na))
})

test_that("plotVolcano.label_ly throws errors for invalid inputs", {
  # Test with missing required columns
  invalid_res <- data.frame(
    baseMean = c(100, 200),
    pvalue = c(0.01, 0.05)
  )

  expect_error(plotVolcano.label_ly(invalid_res),
               'DE analysis results must contain "padj", "baseMean" & "log2FoldChange" columns')

  # Test with missing log2FoldChange column
  missing_lfc <- data.frame(
    baseMean = c(100, 200),
    padj = c(0.01, 0.05)
  )

  expect_error(plotVolcano.label_ly(missing_lfc),
               'DE analysis results must contain "padj", "baseMean" & "log2FoldChange" columns')

  # Test with missing baseMean column
  missing_base_mean <- data.frame(
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.05)
  )

  expect_error(plotVolcano.label_ly(missing_base_mean),
               'DE analysis results must contain "padj", "baseMean" & "log2FoldChange" columns')

  # Test with invalid color and alpha parameters
  valid_res <- create_mock_results(10)
  expect_error(plotVolcano.label_ly(valid_res, color_by = "unknown"))
  expect_error(plotVolcano.label_ly(valid_res, alpha = 1.1),
               "between 0 and 1")
})

test_that("Volcano plot functions display raw and adjusted p-values", {
  test_res <- data.frame(
    baseMean = c(100, 200, 300),
    log2FoldChange = c(1, -1, 0),
    pvalue = c(0.01, 0.1, 0.5),
    padj = c(0.2, 0.01, 0.8),
    symbol = c("GENE1", "GENE2", "GENE3"),
    row.names = c("gene1", "gene2", "gene3")
  )

  raw_plot <- plotVolcano.label(
    test_res,
    y.axis.lim = c(0, 3),
    pvalue_padj_switch = "pvalue"
  )
  adjusted_plot <- plotVolcano.label(
    test_res,
    y.axis.lim = c(0, 3),
    pvalue_padj_switch = "padj"
  )

  expect_equal(raw_plot$data$neg_log_pvalue, -log10(test_res$pvalue))
  expect_equal(adjusted_plot$data$neg_log_pvalue, -log10(test_res$padj))
  expect_equal(raw_plot$labels$y, "-log10 p-value")
  expect_equal(adjusted_plot$labels$y, "-log10 adjusted p-value")

  raw_plotly <- plotly::plotly_build(plotVolcano.label_ly(
    test_res,
    y.axis.lim = c(0, 3),
    pvalue_padj_switch = "pvalue"
  ))
  adjusted_plotly <- plotly::plotly_build(plotVolcano.label_ly(
    test_res,
    y.axis.lim = c(0, 3),
    pvalue_padj_switch = "padj"
  ))

  raw_y_title <- raw_plotly$x$layout$yaxis$title
  adjusted_y_title <- adjusted_plotly$x$layout$yaxis$title
  if (is.list(raw_y_title)) raw_y_title <- raw_y_title$text
  if (is.list(adjusted_y_title)) adjusted_y_title <- adjusted_y_title$text

  expect_equal(as.numeric(raw_plotly$x$data[[1]]$y), -log10(test_res$pvalue))
  expect_equal(
    as.numeric(adjusted_plotly$x$data[[1]]$y),
    -log10(test_res$padj)
  )
  expect_equal(raw_y_title, "-log10 p-value")
  expect_equal(adjusted_y_title, "-log10 adjusted p-value")
})

test_that("Volcano significance remains based on adjusted p-values", {
  test_res <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, 2),
    pvalue = c(0.001, 0.5),
    padj = c(0.2, 0.01),
    row.names = c("gene1", "gene2")
  )

  raw_plot <- plotVolcano.label(
    test_res,
    fdr.thres = 0.05,
    pvalue_padj_switch = "pvalue"
  )
  adjusted_plot <- plotVolcano.label(
    test_res,
    fdr.thres = 0.05,
    pvalue_padj_switch = "padj"
  )

  expected <- c("no", "yes")
  expect_equal(as.character(raw_plot$data$significant), expected)
  expect_equal(as.character(adjusted_plot$data$significant), expected)

  interactive_group_x <- function(value_type) {
    built <- plotly::plotly_build(plotVolcano.label_ly(
      test_res,
      fdr.thres = 0.05,
      color_by = "significance",
      pvalue_padj_switch = value_type
    ))

    vapply(c("no", "yes"), function(group) {
      values <- unlist(lapply(built$x$data, function(trace) {
        if (identical(trace$name, group)) trace$x else NULL
      }))
      values <- as.numeric(values)
      values[is.finite(values)][1]
    }, numeric(1))
  }

  expected_group_x <- c(no = 1, yes = 2)
  expect_equal(interactive_group_x("pvalue"), expected_group_x)
  expect_equal(interactive_group_x("padj"), expected_group_x)
})

test_that("volcanoPlotServer switches between raw and adjusted p-values", {
  obj <- reactiveValues(
    res = list(test = create_mock_results())
  )

  testServer(volcanoPlotServer, args = list(
    id = "test_volcano_toggle",
    obj = obj,
    plot_args = reactive(list(
      fdr.thres = 0.05,
      fc.thres = 1,
      gene.to.plot = character()
    )),
    config = reactiveVal(get_config())
  ), {
    session$setInputs(
      comp_all = "test",
      adjusted_toggle = "pvalue",
      volcano_xmin = -5,
      volcano_xmax = 5,
      volcano_ymin = 0,
      volcano_ymax = 20,
      color_by = "baseMean",
      volcano_alpha = 0.6,
      plot_do = 1
    )
    session$flushReact()
    expect_equal(volcano_plot()$labels$y, "-log10 p-value")

    session$setInputs(adjusted_toggle = "padj", plot_do = 2)
    session$flushReact()
    expect_equal(volcano_plot()$labels$y, "-log10 adjusted p-value")
  })
})

# Test Volcano plot data processing logic
test_that("Volcano plot functions process data correctly", {
  # Create test data with known values
  test_res <- data.frame(
    baseMean = c(100, 200, 300, 400, 500),
    log2FoldChange = c(2, -2, 0.5, -0.5, 10),  # Include extreme value
    padj = c(0.001, 0.001, 0.1, 0.1, 1e-20),  # Include extreme value
    symbol = c("UP1", "DOWN1", "NS1", "NS2", "EXTREME"),
    row.names = c("gene1", "gene2", "gene3", "gene4", "gene5")
  )

  # Test that extreme values are handled (should be clipped to plot limits)
  p_ggplot <- plotVolcano.label(
    test_res,
    fdr.thres = 0.01,
    fc.thres = 0,
    fc.lim = c(-5, 5),
    y.axis.lim = c(0, 5),
    pvalue_padj_switch = "padj"
  )
  expect_true(is_ggplot(p_ggplot))

  p_plotly <- plotVolcano.label_ly(
    test_res,
    fdr.thres = 0.01,
    fc.thres = 0,
    fc.lim = c(-5, 5),
    y.axis.lim = c(0, 5),
    pvalue_padj_switch = "padj"
  )
  expect_true(heatmaply::is.plotly(p_plotly))

  # Test with different significance thresholds
  p_strict <- plotVolcano.label(
    test_res,
    fdr.thres = 0.0001,
    fc.thres = 1,
    pvalue_padj_switch = "padj"
  )
  expect_true(is_ggplot(p_strict))

  p_lenient <- plotVolcano.label(
    test_res,
    fdr.thres = 0.1,
    fc.thres = 0,
    pvalue_padj_switch = "padj"
  )
  expect_true(is_ggplot(p_lenient))
})

# Test symbol column handling
test_that("Volcano plot functions handle symbol columns correctly", {
  # Test with SYMBOL column (uppercase)
  res_symbol <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.05),
    SYMBOL = c("GENE1", "GENE2"),
    row.names = c("gene1", "gene2")
  )

  p1 <- plotVolcano.label(res_symbol, pvalue_padj_switch = "padj")
  expect_true(is_ggplot(p1))

  p1_ly <- plotVolcano.label_ly(res_symbol, pvalue_padj_switch = "padj")
  expect_true(heatmaply::is.plotly(p1_ly))

  # Test with ALIAS column
  res_alias <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.05),
    ALIAS = c("ALIAS1", "ALIAS2"),
    row.names = c("gene1", "gene2")
  )

  p2 <- plotVolcano.label(res_alias, pvalue_padj_switch = "padj")
  expect_true(is_ggplot(p2))

  p2_ly <- plotVolcano.label_ly(res_alias, pvalue_padj_switch = "padj")
  expect_true(heatmaply::is.plotly(p2_ly))

  # Test with NA symbols
  res_na_symbol <- data.frame(
    baseMean = c(100, 200),
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.05),
    symbol = c("GENE1", NA),
    row.names = c("gene1", "gene2")
  )

  p3 <- plotVolcano.label(res_na_symbol, pvalue_padj_switch = "padj")
  expect_true(is_ggplot(p3))

  p3_ly <- plotVolcano.label_ly(res_na_symbol, pvalue_padj_switch = "padj")
  expect_true(heatmaply::is.plotly(p3_ly))
})

# Helper function to create mock gene count data for getcountplot
create_mock_gene_counts <- function(n_samples = 6, genes = c("gene1", "gene2")) {
  # Create sample metadata
  conditions <- factor(rep(c("control", "treatment"), each = n_samples/2))
  batches <- factor(rep(c("A", "B"), times = n_samples/2))
  samples <- paste0("sample", 1:n_samples)

  # Create count data for each gene
  count_data <- lapply(genes, function(gene) {
    data.frame(
      count = rpois(n_samples, lambda = 100) + runif(n_samples, 50, 150),
      gene = gene,
      condition = conditions,
      batch = batches,
      sample = samples,
      stringsAsFactors = FALSE
    )
  })

  # Combine all genes into one data frame
  do.call(rbind, count_data)
}

# Test getcountplot function
test_that("getcountplot creates correct gene count plots", {
  # Create mock gene count data
  mock_counts <- create_mock_gene_counts(n_samples = 6, genes = c("gene1", "gene2"))

  # Test basic plot generation
  p <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene"
  )

  # Test that a ggplot object is returned
  expect_true(is_ggplot(p))

  # Test that the plot has the expected layers
  expect_true(length(p$layers) > 0)

  # Test with custom parameters
  p_custom <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    ymin = 0,
    ymax = 500,
    log = FALSE,
    boxes = FALSE,
    title = "Test Gene Plot"
  )

  expect_true(is_ggplot(p_custom))
  expect_equal(p_custom$labels$title, "Test Gene Plot")
})

test_that("getcountplot handles different plot options correctly", {
  # Create mock data
  mock_counts <- create_mock_gene_counts(n_samples = 8, genes = c("gene1", "gene2", "gene3"))

  # Test with log transformation
  p_log <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    log = TRUE
  )
  expect_true(is_ggplot(p_log))

  # Test without log transformation
  p_linear <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    log = FALSE
  )
  expect_true(is_ggplot(p_linear))

  # Test with boxes disabled
  p_no_boxes <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    boxes = FALSE
  )
  expect_true(is_ggplot(p_no_boxes))

  # Test with legend disabled
  p_no_legend <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    legend = FALSE
  )
  expect_true(is_ggplot(p_no_legend))
})

test_that("getcountplot handles faceting correctly", {
  # Create mock data with batch information for faceting
  mock_counts <- create_mock_gene_counts(n_samples = 8, genes = c("gene1", "gene2"))

  # Test with single facet variable
  p_facet <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    facet = "batch"
  )
  expect_true(is_ggplot(p_facet))

  # Test with multiple facet variables
  p_multi_facet <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    facet = c("batch", "gene"),
    nrow = 2
  )
  expect_true(is_ggplot(p_multi_facet))

  # Test with free y-axis scales
  p_freey <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    facet = "batch",
    freey = TRUE
  )
  expect_true(is_ggplot(p_freey))
})

test_that("getcountplot handles trendlines correctly", {
  # Create mock data
  mock_counts <- create_mock_gene_counts(n_samples = 6, genes = c("gene1", "gene2"))

  # Test with smooth trendline (default)
  p_smooth <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    trendline = "smooth"
  )
  expect_true(is_ggplot(p_smooth))

  # Test with line trendline (median)
  p_line <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    trendline = "line"
  )
  expect_true(is_ggplot(p_line))

  # Test with no trendline
  p_no_trend <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    trendline = "none"
  )
  expect_true(is_ggplot(p_no_trend))
})

test_that("getcountplot handles axis limits and scaling correctly", {
  # Create mock data with known count ranges
  mock_counts <- create_mock_gene_counts(n_samples = 6, genes = c("gene1", "gene2"))

  # Test with custom y-axis limits
  p_limits <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    ymin = 50,
    ymax = 300,
    log = FALSE
  )
  expect_true(is_ggplot(p_limits))

  # Test with log scale and limits
  p_log_limits <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    ymin = 10,
    ymax = 1000,
    log = TRUE
  )
  expect_true(is_ggplot(p_log_limits))

  # Test with custom y-axis label
  p_custom_ylab <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    ylab = "Custom Y Label"
  )
  expect_true(is_ggplot(p_custom_ylab))
  expect_equal(p_custom_ylab$labels$y, "Custom Y Label")
})

test_that("getcountplot handles factor level filtering correctly", {
  # Create mock data with multiple conditions
  mock_counts <- data.frame(
    count = c(100, 120, 110, 200, 220, 210, 150, 160, 140),
    gene = rep(c("gene1", "gene2", "gene3"), each = 3),
    condition = rep(c("control", "treatment", "high_dose"), times = 3),
    sample = paste0("sample", 1:9),
    stringsAsFactors = FALSE
  )

  # Test filtering to specific factor levels
  p_filtered <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),  # Exclude "high_dose"
    color = "gene"
  )
  expect_true(is_ggplot(p_filtered))

  # Test with single factor level
  p_single <- getcountplot(
    df = mock_counts,
    intgroup = "condition",
    factor.levels = c("control"),
    color = "gene"
  )
  expect_true(is_ggplot(p_single))
})

test_that("getcountplot handles edge cases correctly", {
  # Test with minimal data
  minimal_counts <- data.frame(
    count = c(50, 60),
    gene = c("gene1", "gene1"),
    condition = c("control", "treatment"),
    sample = c("sample1", "sample2"),
    stringsAsFactors = FALSE
  )

  p_minimal <- getcountplot(
    df = minimal_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene"
  )
  expect_true(is_ggplot(p_minimal))

  # Test with single gene
  single_gene <- create_mock_gene_counts(n_samples = 4, genes = "gene1")

  p_single_gene <- getcountplot(
    df = single_gene,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene"
  )
  expect_true(is_ggplot(p_single_gene))
})

# Test get_gene_counts function (used to generate data for getcountplot)
test_that("get_gene_counts extracts gene counts correctly", {
  # Create mock DESeq2 data
  mock_dds <- create_mock_dds(n_genes = 10, n_samples = 6)

  # Test basic gene count extraction
  gene_counts <- get_gene_counts(
    dds = mock_dds,
    gene = c("gene1", "gene2"),
    intgroup = "condition",
    norm_method = "libsize"
  )

  # Test that the result is a data frame
  expect_true(is.data.frame(gene_counts))

  # Test that it has the expected columns
  expected_cols <- c("count", "gene", "condition", "sample")
  expect_true(all(expected_cols %in% colnames(gene_counts)))

  # Test that it has the right number of rows (2 genes × 6 samples = 12 rows)
  expect_equal(nrow(gene_counts), 12)

  # Test that gene names are correct
  expect_true(all(c("gene1", "gene2") %in% gene_counts$gene))

  # Test that condition levels are correct
  expect_true(all(c("control", "treatment") %in% gene_counts$condition))
})

test_that("get_gene_counts handles different normalization methods", {
  # Create mock DESeq2 data
  mock_dds <- create_mock_dds(n_genes = 5, n_samples = 4)

  # Test with library size normalization
  counts_libsize <- get_gene_counts(
    dds = mock_dds,
    gene = "gene1",
    intgroup = "condition",
    norm_method = "libsize"
  )
  expect_true(is.data.frame(counts_libsize))
  expect_equal(nrow(counts_libsize), 4)  # 4 samples

  # Test with VST normalization
  counts_vst <- get_gene_counts(
    dds = mock_dds,
    gene = "gene1",
    intgroup = "condition",
    norm_method = "vst"
  )
  expect_true(is.data.frame(counts_vst))
  expect_equal(nrow(counts_vst), 4)  # 4 samples

  # The counts should be different between methods
  expect_false(identical(counts_libsize$count, counts_vst$count))
})

test_that("get_gene_counts handles missing genes gracefully", {
  # Create mock DESeq2 data
  mock_dds <- create_mock_dds(n_genes = 5, n_samples = 4)

  # Test with mix of existing and non-existing genes
  # Should skip non-existing genes and return data for existing ones
  gene_counts <- get_gene_counts(
    dds = mock_dds,
    gene = c("gene1", "nonexistent_gene", "gene2"),
    intgroup = "condition"
  )

  # Should only have data for gene1 and gene2
  expect_true(is.data.frame(gene_counts))
  expect_equal(nrow(gene_counts), 8)  # 2 genes × 4 samples = 8 rows
  expect_true(all(c("gene1", "gene2") %in% gene_counts$gene))
  expect_false("nonexistent_gene" %in% gene_counts$gene)
})

test_that("get_gene_counts validates intgroup parameter", {
  # Create mock DESeq2 data
  mock_dds <- create_mock_dds(n_genes = 3, n_samples = 4)

  # Test with valid intgroup
  expect_silent({
    gene_counts <- get_gene_counts(
      dds = mock_dds,
      gene = "gene1",
      intgroup = "condition"
    )
  })

  # Test with invalid intgroup
  expect_error(
    get_gene_counts(
      dds = mock_dds,
      gene = "gene1",
      intgroup = "nonexistent_column"
    ),
    "all variables in 'intgroup' must be columns of colData"
  )
})

# Integration test: get_gene_counts + getcountplot workflow
test_that("get_gene_counts and getcountplot work together correctly", {
  # Create mock DESeq2 data
  mock_dds <- create_mock_dds(n_genes = 5, n_samples = 6)

  # Extract gene counts using get_gene_counts
  gene_counts <- get_gene_counts(
    dds = mock_dds,
    gene = c("gene1", "gene2", "gene3"),
    intgroup = "condition",
    norm_method = "libsize"
  )

  # Use the extracted counts to create a plot with getcountplot
  p <- getcountplot(
    df = gene_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    ylab = "Normalized counts",
    title = "Gene Expression Plot"
  )

  # Test that the workflow produces a valid plot
  expect_true(is_ggplot(p))
  expect_equal(p$labels$title, "Gene Expression Plot")
  expect_equal(p$labels$y, "Normalized counts")

  # Test that the plot contains data for all 3 genes
  plot_data <- p$data
  expect_true(all(c("gene1", "gene2", "gene3") %in% plot_data$gene))

  # Test that the plot has the expected number of data points
  # 3 genes × 6 samples = 18 data points
  expect_equal(nrow(plot_data), 18)
})

# Test getcountplot with real DESeq2 workflow data
test_that("getcountplot works with DESeq2 transformed data", {
  # Create mock DESeq2 data and transform it
  mock_dds <- create_mock_dds()
  mock_rld <- varianceStabilizingTransformation(mock_dds, blind = TRUE)

  # Extract counts from transformed data
  vst_counts <- get_gene_counts(
    dds = mock_rld,
    gene = c("gene1", "gene2"),
    intgroup = "condition",
    norm_method = "vst"
  )

  # Create plot with VST-transformed data
  p_vst <- getcountplot(
    df = vst_counts,
    intgroup = "condition",
    factor.levels = c("control", "treatment"),
    color = "gene",
    log = FALSE,  # VST data is already log-like transformed
    ylab = "VST-transformed counts"
  )

  expect_true(is_ggplot(p_vst))
  expect_equal(p_vst$labels$y, "VST-transformed counts")
})
