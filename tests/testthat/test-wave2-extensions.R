test_that("load_omics_bundle_manifest loads synthetic and detects SHA-256 tamper", {
  td <- tempfile("bundle-test-")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE))

  rds_file <- file.path(td, "hallmark.rds")
  saveRDS(list(
    TERM2GENE = data.frame(gsid = "H_TEST", gene = c("1", "2"), stringsAsFactors = FALSE),
    TERM2NAME = data.frame(gsid = "H_TEST", name = "H_TEST", stringsAsFactors = FALSE)
  ), rds_file)
  good_sha <- unname(digest::digest(file = rds_file, algo = "sha256"))
  manifest_file <- file.path(td, "bundle_manifest.json")
  jsonlite::write_json(list(
    schema = "omics-bundle-manifest/v1",
    species = "mouse",
    version = "2026.1.Mm",
    collections = list(
      list(name = "hallmark", resource_id = "bundle.msigdb.2026.1.mm.hallmark",
           rds = "hallmark.rds", rds_sha256 = good_sha)
    )
  ), manifest_file, auto_unbox = TRUE)

  loaded <- load_omics_bundle_manifest(manifest_file, verify_sha256 = TRUE)
  expect_equal(names(loaded), "hallmark")
  expect_equal(loaded$hallmark$type, "CUSTOM")
  expect_equal(loaded$hallmark$resource_id, "bundle.msigdb.2026.1.mm.hallmark")
  norm <- normalize_enrichment_collections(loaded)
  expect_equal(names(norm), "hallmark")

  # Tamper check
  jsonlite::write_json(list(
    schema = "omics-bundle-manifest/v1",
    species = "mouse",
    version = "2026.1.Mm",
    collections = list(
      list(name = "hallmark", resource_id = "bundle.msigdb.2026.1.mm.hallmark",
           rds = "hallmark.rds", rds_sha256 = paste0(rep("0", 64), collapse = ""))
    )
  ), manifest_file, auto_unbox = TRUE)
  expect_error(load_omics_bundle_manifest(manifest_file, verify_sha256 = TRUE), "SHA-256 mismatch")
})

test_that("load_omics_bundle_manifest reads real pre-baked mouse bundle when present", {
  mp <- path.expand("~/Data/Sig/releases/bundles/msigdb-2026.1/mm/bundle_manifest.json")
  skip_if_not(file.exists(mp), "Pre-baked mouse MSigDB bundle not present")
  loaded <- load_omics_bundle_manifest(mp, collections = c("hallmark", "go_bp"), verify_sha256 = TRUE)
  expect_setequal(names(loaded), c("hallmark", "go_bp"))
  expect_equal(loaded$go_bp$type, "GO")
  expect_equal(loaded$go_bp$ontology, "BP")
})

test_that("filter_display_gene_labels and DEG multi-contrast plots work cleanly", {
  df <- data.frame(
    gene_symbol = c("TP53", "Gm12345", "1700001K19Rik", "12345", "EGFR", "MYC", "ACTB", "GAPDH"),
    annotation_status = c("mapped", "mapped", "mapped", "mapped", "unmapped", "mapped", "mapped", "mapped"),
    baseMean = c(100, 50, 40, 20, 80, 0, 120, 90),
    lfc_a = c(2.1, 1.5, -1.2, 0.3, 1.8, 2.5, -1.9, 0.2),
    lfc_b = c(1.9, -1.1, 0.2, 0.1, -1.6, 0.4, -1.8, -0.1),
    lfc_c = c(0.5, 0.2, 1.4, -0.3, 0.8, 0.9, -0.5, 1.7),
    padj_a = c(0.001, 0.01, 0.02, 0.5, 0.005, 0.001, 0.002, 0.8),
    padj_b = c(0.002, 0.02, 0.4, 0.6, 0.004, 0.3, 0.001, 0.7),
    stringsAsFactors = FALSE
  )
  keep <- filter_display_gene_labels(df, expr_col = "baseMean")
  expect_equal(df$gene_symbol[keep], c("TP53", "ACTB", "GAPDH"))

  td <- tempfile("deg-plots-")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE))
  p9 <- plot_deg_nine_quadrant(df, "lfc_a", "lfc_b", "padj_a", "padj_b", filename = file.path(td, "q9.pdf"))
  expect_s3_class(p9, "ggplot")
  expect_true(file.exists(file.path(td, "q9.pdf")) && file.info(file.path(td, "q9.pdf"))$size > 1000)

  pp <- plot_deg_3way_polar(df, "lfc_a", "lfc_b", "lfc_c", filename = file.path(td, "polar.pdf"))
  expect_s3_class(pp, "ggplot")
  expect_true(file.exists(file.path(td, "polar.pdf")) && file.info(file.path(td, "polar.pdf"))$size > 1000)
})

test_that("leave_one_sample_out_gsva computes sign stability and renders PDF", {
  set.seed(7)
  mat <- rbind(
    PathA = c(1.2, 1.4, 1.3, 1.1, -0.8, -0.9, -0.7, -1.0),
    PathB = c(0.1, 0.2, 0.0, -0.5, 0.0, 0.1, -0.1, 0.2)
  )
  colnames(mat) <- paste0("S", 1:8)
  grp <- c(rep("Treat", 4), rep("Ctrl", 4))
  lomo <- leave_one_sample_out_gsva(mat, grp, list(c("Treat", "Ctrl")))
  expect_equal(nrow(lomo), 16L)
  expect_true(all(lomo$sign_preserved[lomo$gene_set == "PathA"]))

  td <- tempfile("lomo-test-")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE))
  f <- file.path(td, "lomo.pdf")
  p <- plot_lomo_sensitivity_pdf(lomo, f)
  expect_s3_class(p, "ggplot")
  expect_true(file.exists(f) && file.info(f)$size > 1000)
})
