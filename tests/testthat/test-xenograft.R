source(testthat::test_path("..", "..", "RNAseq_lib", "xenograft_utils.R"))

test_that("specimens are paired by ID, never row position or duplicated animals", {
  x <- data.frame(sample=c("02","01"), animal_id=c("002","001"), condition=c("C","T"))
  expect_equal(xeno_match(x, x[2:1, ])$animal_id, x$animal_id)
  expect_error(xeno_match(x, transform(x, condition=rev(condition))), "condition")
  expect_error(xeno_match(x, x[-1, ]), "sample")
  expect_error(xeno_match(x, transform(x, animal_id="001")), "animal")
  expect_error(xeno_match(x, transform(x, sample="01")), "sample")
  expect_error(xeno_match(x, transform(x, batch="1")), "batch")
})

test_that("one-to-many orthologs, missing estimates and direction are distinct", {
  links <- data.frame(human_id=c("1","2","3","3","4","5","6"),
                      mouse_id=c("a","b","c","d","e","e","f"))
  h <- data.frame(feature_id=as.character(1:6), log2FoldChange_raw=c(-1,2,1,1,1,NA),
                  pvalue=0.02, padj=c(0.03,NA,0.02,0.02,0.02,NA))
  m <- data.frame(feature_id=letters[1:5], log2FoldChange_raw=c(-2,-3,1,1,1),
                  pvalue=0.01, padj=0.01)
  y <- xeno_orthologs(links, h, m[5:1, ])
  expect_equal(y$direction, c("both_down","opposite",rep("not_evaluated",5)))
  expect_equal(y$status, c("ok","ok",rep("non_unique",4),"missing_mouse"))
  expect_true(is.na(y$human_padj[2]))
  expect_error(xeno_orthologs(rbind(links, links[1,]),h,m), "duplicate")
  expect_error(xeno_orthologs(links,rbind(h, h[1,]),m), "duplicate")
})

test_that("species fractions retain the original denominator and QC bins", {
  x <- data.frame(sample="01", input_pairs=100, host=25,graft=50,both=10,
                  neither=5,ambiguous=10,classified_total=100)
  y <- xeno_composition(x, "01")
  expect_equal(y$graft_fraction, .5)
  expect_equal(y$excluded_fraction, .25)
  expect_error(xeno_composition(transform(x, both=11), "01"), "total")
  expect_error(xeno_composition(transform(x, host=-1,graft=76), "01"), "integer")
  expect_error(xeno_composition(x, "1"), "sample")
})

test_that("association is computed after design adjustment on matched VST ranks", {
  design <- cbind(1, rep(0:1,each=4))
  a <- c(1:4,11:14)
  b <- c(4:1,14:11)
  expect_gt(cor(a,b,method="spearman"),0)
  expect_equal(xeno_association(a,b,design)$rho, -1, tolerance=1e-10)
  expect_equal(xeno_association(a,design[,2],design)$status, "constant_after_design")
  expect_equal(xeno_association(a[1:5],b[1:5],design[1:5,])$status, "insufficient_residual_df")
})

test_that("pathway matches are explicit and invalid terms never become negative evidence", {
  h <- data.frame(ID=c("p1","p2"), NES=c(2,3),p.adjust=c(.03,.04), result_status=c("significant","unusable"))
  m <- data.frame(ID=c("q1","q2"), NES=c(-2,1),p.adjust=c(.06,.03))
  links <- data.frame(human_id=c("p1","p2","p3"),mouse_id=c("q1","q2","q3"))
  y <- xeno_effects(links, h,m, "ID","NES")
  expect_equal(y$direction,c("opposite","not_evaluated","not_evaluated"))
  expect_equal(y$status,c("ok","unusable","missing_both"))
  expect_equal(y$mouse_padj[1], .06)
})

test_that("GSEA integration requires the same signed statistic on both sides", {
  base <- tempfile()
  roots <- list(human=file.path(base,"graft"),mouse=file.path(base,"host"))
  write_job <- function(root, rank) {
    path <- file.path(root,"2-GSEA")
    dir.create(path,recursive=TRUE,showWarnings=FALSE)
    write.csv(data.frame(comparison="T_vs_C",collection="Shared",status="completed",
                         terms=1,rank_column=rank),file.path(path,"GSEA_collection_status.csv"),row.names=FALSE)
    write.csv(data.frame(ID="P",NES=1,p.adjust=.1),file.path(path,"GSEA_Shared_T_vs_C.csv"),row.names=FALSE)
  }
  links <- data.frame(human_id="P",mouse_id="P",human_collection="Shared",mouse_collection="Shared")
  write_job(roots$human,"stat")
  write_job(roots$mouse,"log2FoldChange_raw")
  expect_error(xeno_pathways(links,roots,"T_vs_C"),"signed GSEA")
  write_job(roots$mouse,"stat")
  expect_equal(xeno_pathways(links,roots,"T_vs_C")$rank_column,"stat")
  write_job(roots$human,"padj")
  write_job(roots$mouse,"padj")
  expect_error(xeno_pathways(links,roots,"T_vs_C"),"signed GSEA")
})

test_that("animal ID leading zeroes survive metadata import", {
  source(testthat::test_path("..","..","RNAseq_lib","design_utils.R"))
  f <- tempfile(fileext=".tsv")
  writeLines(c("sample\tanimal_id\tcondition","B\t001\tT","A\t01\tC"),f)
  expect_identical(read_sample_metadata(f,c("A","B"))$animal_id,c("01","001"))
})
