# Exploratory post-processing of two independently fitted General runs.
# Identifiers stay strings throughout. No count pooling or cross-species FDR.
xeno_read <- function(path, sep = ",") {
  x <- utils::read.table(path, header = TRUE, sep = sep, quote = '"', comment.char = "",
                         check.names = FALSE, colClasses = "character", na.strings = c("", "NA"),
                         fill = FALSE, row.names = NULL)
  if (anyDuplicated(names(x)) || any(!nzchar(names(x)))) stop("Invalid header in ", path)
  x
}

xeno_ids <- function(x, fields, unique = FALSE) {
  for (key in fields) {
    a <- x[[key]]
    if (is.null(a) || anyNA(a) || any(!nzchar(a) | a != trimws(a)))
      stop("Missing or invalid ", key)
    if (unique && anyDuplicated(a)) stop("duplicate ", key)
  }
}

xeno_align <- function(x, samples) {
  xeno_ids(x, "sample", TRUE)
  if (!setequal(x$sample, samples)) stop("Different sample sets. No specimens can be silently dropped.")
  x[match(samples, x$sample), , drop = FALSE]
}

xeno_match <- function(h, m) {
  if (!nrow(h)) stop("No samples.")
  for (x in list(h,m)) {
    xeno_ids(x, c("sample","animal_id"), TRUE)
    xeno_ids(x, "condition")
  }
  m <- xeno_align(m, h$sample)
  for (key in setdiff(union(names(h),names(m)), c("rrna_percent","duplication_percent"))) {
    if (!identical(h[[key]], m[[key]])) stop("Inconsistent specimen metadata: ", key)
  }
  h[,c("sample","animal_id","condition"),drop=FALSE]
}

xeno_numeric <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & is.na(y))) stop("Invalid numeric field.")
  y
}

xeno_composition <- function(x, samples) {
  x <- xeno_align(x, samples)
  bins <- c("host","graft","both","neither","ambiguous")
  for (k in c("input_pairs", bins, "classified_total")) {
    if (is.null(x[[k]]) || anyNA(x[[k]]) || any(!grepl("^[0-9]+$",x[[k]])))
      stop("Expected nonnegative integer pair counts: ", k)
    x[[k]] <- as.numeric(x[[k]])
    if (any(!is.finite(x[[k]]) | x[[k]] > 2^53)) stop("Invalid pair count.")
  }
  if (any(rowSums(x[bins]) != x$input_pairs | x$classified_total != x$input_pairs |
          x$host <= 0 | x$graft <= 0)) stop("Invalid species totals or empty component.")
  for (k in bins) x[[paste0(k,"_fraction")]] <- x[[k]] / x$input_pairs
  x$excluded_fraction <- (x$both + x$neither + x$ambiguous) / x$input_pairs
  x$log2_graft_host <- log2(x$graft / x$host)
  x
}

# Retain both species' estimands and uncertainty even when only one is testable.
xeno_effects <- function(links, h, m, key="feature_id", metric="log2FoldChange_raw") {
  xeno_ids(links, c("human_id","mouse_id"))
  get_side <- function(tab, ids) {
    xeno_ids(tab, key, TRUE)
    adj <- if (metric == "NES") "p.adjust" else "padj"
    if (!all(c(metric,adj) %in% names(tab))) stop("Missing ",metric," or ",adj)
    ii <- match(ids, tab[[key]])
    score <- xeno_numeric(tab[[metric]][ii])
    q <- xeno_numeric(tab[[adj]][ii])
    if (any(!is.na(q) & (!is.finite(q) | q < 0 | q > 1))) stop("Invalid ", adj)
    ok <- is.finite(score)
    if (metric == "NES") {
      ok <- ok & is.finite(q)
      if ("result_status" %in% names(tab)) ok <- ok & tab$result_status[ii] %in% c("significant","not_significant")
    }
    list(score=score, q=q, missing=is.na(ii), ok=ok)
  }
  a <- get_side(h, links$human_id)
  b <- get_side(m, links$mouse_id)
  links[[paste0("human_",metric)]] <- a$score
  links[[paste0("mouse_",metric)]] <- b$score
  links$human_padj <- a$q
  links$mouse_padj <- b$q
  # Keep native annotations and precision beside the mapped estimates.
  for (col in c("gene_symbol","lfcSE_raw","pvalue","Description","setSize")) {
    if (col %in% names(h)) links[[paste0("human_",col)]] <- h[[col]][match(links$human_id,h[[key]])]
    if (col %in% names(m)) links[[paste0("mouse_",col)]] <- m[[col]][match(links$mouse_id,m[[key]])]
  }
  links$status <- ifelse(a$missing & b$missing, "missing_both",
                   ifelse(a$missing,"missing_human", ifelse(b$missing,"missing_mouse",
                   ifelse(a$ok & b$ok,"ok","unusable"))))
  links$direction <- ifelse(links$status!="ok", "not_evaluated",
                     ifelse(a$score==0 | b$score==0,"zero",
                     ifelse(sign(a$score)!=sign(b$score),"opposite",
                     ifelse(a$score>0,"both_up","both_down"))))
  links
}

xeno_orthologs <- function(links, h, m) {
  if (anyDuplicated(links[c("human_id","mouse_id")])) stop("duplicate ortholog pair")
  out <- xeno_effects(links,h,m)
  repeated <- function(v) duplicated(v) | duplicated(v,fromLast=TRUE)
  many <- repeated(out$human_id) | repeated(out$mouse_id)
  out$status[many] <- "non_unique"
  out$direction[many] <- "not_evaluated"
  out
}

# Descriptive correlation of residualized ranks, conditional on the actual
# model matrix. No ligand-receptor test, pooled P value or causal inference.
xeno_association <- function(a,b,design) {
  q <- qr(design)
  df <- nrow(design) - q$rank
  result <- function(status,rho=NA_real_) data.frame(n_animals=nrow(design), residual_df=df, rho=rho,status=status)
  if (any(!is.finite(c(a,b)))) return(result("missing_expression"))
  if (df < 4L) return(result("insufficient_residual_df"))
  r <- qr.resid(q, cbind(rank(a),rank(b)))
  if (any(apply(r,2,stats::sd) < 1e-8)) return(result("constant_after_design"))
  result("descriptive",stats::cor(r[,1],r[,2]))
}

# Read actual native tables, including empty and unusable GSEA rows.
xeno_pathways <- function(links, roots, comparison) {
  read_term <- function(root, collection) {
    if (!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$",collection)) stop("Unsafe collection name")
    dir <- file.path(root,"2-GSEA")
    jobs <- xeno_read(file.path(dir,"GSEA_collection_status.csv"))
    job <- jobs[jobs$collection == collection & jobs$comparison == comparison,,drop=FALSE]
    if (nrow(job)!=1L || !job$status %in% c("completed","empty")) stop("Missing or failed GSEA collection: ",collection)
    tab <- xeno_read(file.path(dir,paste0("GSEA_",collection,"_",comparison,".csv")))
    if ((job$status=="empty") != (nrow(tab)==0L) || nrow(tab)!=as.numeric(job$terms))
      stop("Inconsistent GSEA term count")
    list(table=tab,rank=job$rank_column)
  }
  keys <- paste(links$human_collection,links$mouse_collection,sep="\t")
  groups <- split(seq_len(nrow(links)),keys)
  answer <- lapply(groups,function(idx) {
    z <- links[idx,,drop=FALSE]
    xeno_ids(z,c("human_id","mouse_id"),TRUE)
    h <- read_term(roots$human,z$human_collection[1])
    m <- read_term(roots$mouse,z$mouse_collection[1])
    if (!identical(h$rank,m$rank) || length(h$rank)!=1L ||
        !h$rank %in% c("stat","log2FoldChange","log2FoldChange_raw","log2FoldChange_shrunken"))
      stop("Require matching signed GSEA rank columns")
    z$rank_column <- h$rank
    xeno_effects(z,h$table,m$table,"ID","NES")
  })
  do.call(rbind,answer)
}

xeno_network <- function(links, roots, samples, design) {
  if (!all(links$ligand_species %in% c("human","mouse"))) stop("Invalid ligand_species")
  if (anyDuplicated(links[c("ligand_species","ligand_id","receptor_id")])) stop("duplicate ligand-receptor pair")
  from_h <- links$ligand_species=="human"
  links$human_id <- ifelse(from_h,links$ligand_id,links$receptor_id)
  links$mouse_id <- ifelse(from_h,links$receptor_id,links$ligand_id)
  links$receptor_species <- ifelse(from_h,"mouse","human")
  # VST on stable feature keys, matched by specimen, no cross-organism pooling.
  read_vst <- function(path,ids) {
    x <- xeno_read(file.path(path,"1-DEG/vsd_feature_matrix.csv"))
    xeno_ids(x,"feature_id",TRUE)
    if (!setequal(names(x),c("feature_id",samples))) stop("VST sample mismatch")
    x <- x[match(ids,x$feature_id),samples,drop=FALSE]
    do.call(cbind,lapply(x,xeno_numeric))
  }
  h <- read_vst(roots$human,links$human_id)
  m <- read_vst(roots$mouse,links$mouse_id)
  a <- do.call(rbind,lapply(seq_len(nrow(h)),function(i) xeno_association(h[i,],m[i,],design)))
  names(a)[names(a)=="status"] <- "association_status"
  cbind(links,a)
}

xeno_scatter <- function(x, metric, heading) {
  ok <- x$status=="ok"
  if (!any(ok)) {
    plot.new()
    title(main=heading,sub="No comparable effects")
    return(invisible(NULL))
  }
  a <- x[[paste0("human_",metric)]][ok]
  b <- x[[paste0("mouse_",metric)]][ok]
  desc <- if (metric=="NES") "NES" else "raw log2 fold change"
  pal <- c(both_up="#BE513E",both_down="#28648D",opposite="#875C9E",zero="#848B92")
  lim <- max(abs(c(a,b)),0.1)*1.08
  plot(a,b,type="n",xlim=c(-lim,lim),ylim=c(-lim,lim),
       xlab=paste("Human graft |",desc),ylab=paste("Mouse host |",desc),
       main=heading,sub=sprintf("%d / %d mapped pairs evaluable. Direction only.",length(a),nrow(x)))
  abline(h=0,v=0,col="#ADB7C2",lty=2)
  points(a,b,pch=16,cex=0.8,col=grDevices::adjustcolor(pal[x$direction[ok]],alpha.f=.65))
  legend("top",inset=c(0,-.095),xpd=NA,legend=c("Both up","Both down","Opposite","Zero"),
         col=pal,pch=16,bty="n",cex=.84,horiz=TRUE)
}

# Input paths come from the paired launcher, which verifies both General
# readiness records and native inventories before and after this stage.
integrate_xenograft <- function(job,outdir) {
  if (dir.exists(outdir) && length(list.files(outdir,all.files=TRUE,no..=TRUE))) stop("Use an empty output directory")
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  save_table <- function(x,name) utils::write.csv(x,file.path(outdir,paste0(name,".csv")),row.names=FALSE,na="")
  roots <- job$runs
  read_both <- function(filename) lapply(roots,function(root) xeno_read(file.path(root,filename)))
  meta <- read_both("0-Config/sample_metadata_used.csv")
  matched <- xeno_match(meta$human,meta$mouse)
  ids <- matched$sample
  dm <- lapply(read_both("0-Config/design_matrix.csv"),xeno_align,samples=ids)
  weights <- read_both("0-Config/contrast_weights.csv")
  if (!identical(unname(as.matrix(dm$human)),unname(as.matrix(dm$mouse)))) stop("Design matrix mismatch")
  if (!identical(names(dm$human),names(dm$mouse)) || !identical(weights$human,weights$mouse))
    stop("Different design coefficients or contrasts")
  design <- do.call(cbind,lapply(dm$human[setdiff(names(dm$human),"sample")],xeno_numeric))
  if (any(!is.finite(design)) || qr(design)$rank != ncol(design)) stop("Invalid design")
  comparisons <- unique(weights$human$comparison)
  if (!setequal(comparisons,unlist(job$comparisons)) ||
      any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$",comparisons))) stop("Unexpected contrast set")
  save_table(weights$human,"contrast_weights")
  for (species in c("human","mouse")) {
    q <- xeno_align(xeno_read(file.path(roots[[species]],"3-Visualization/Sample_QC_metrics.csv")),ids)
    for (key in c("qc_flag","qc_reason","library_size","detected_genes")) matched[[paste0(species,"_",key)]] <- q[[key]]
  }
  save_table(matched,"matched_samples")
  read_map <- function(name,keys) {
    file <- job[[name]]
    if (is.null(file)) return(NULL)
    z <- xeno_read(file,"\t")
    if (!nrow(z)) stop("Empty mapping: ",name)
    xeno_ids(z,keys)
    z[,keys,drop=FALSE]
  }
  orth <- read_map("orthologs",c("human_id","mouse_id"))
  pathways <- read_map("pathways",c("human_collection","human_id","mouse_collection","mouse_id"))
  lr <- read_map("ligand_receptor",c("ligand_species","ligand_id","receptor_id","evidence"))
  grDevices::pdf(file.path(outdir,"overview.pdf"),width=8,height=6,onefile=TRUE)
  on.exit(grDevices::dev.off(),add=TRUE)
  if (!is.null(job$assignment)) {
    a <- xeno_composition(xeno_read(job$assignment,"\t"),ids)
    save_table(cbind(matched[,1:3],a[,setdiff(names(a),"sample")]),"species_composition")
    medians <- stats::aggregate(a[c("graft_fraction","host_fraction","excluded_fraction","log2_graft_host")],
                                list(condition=matched$condition),stats::median)
    medians$n_animals <- as.integer(table(matched$condition)[medians$condition])
    save_table(medians,"composition_group_medians")
    bins <- c("graft","host","both","neither","ambiguous")
    par(mar=c(7,4,4,1))
    barplot(t(as.matrix(a[paste0(bins,"_fraction")])),names.arg=ids,las=2,
            col=c("#246285","#229C8B","#DBB155","#B8BEC5","#925E91"),border=NA,
            ylim=c(0,1.16),ylab="Fraction of all input pairs",main="Read assignment by specimen",
            legend.text=bins,args.legend=list(horiz=TRUE,bty="n",cex=.85))
    par(mar=c(5,4,4,2)+0.1)
  }
  if (!is.null(lr)) {
    lr <- xeno_network(lr,roots,ids,design)
    save_table(lr,"paired_associations")
  }
  summary <- list()
  record <- function(tab,module,metric,comp) {
    use <- tab$status=="ok"
    x <- tab[[paste0("human_",metric)]][use]
    y <- tab[[paste0("mouse_",metric)]][use]
    rho <- if (module!="ligand_receptor" && length(x)>=3 && length(unique(x))>1 && length(unique(y))>1)
      stats::cor(x,y,method="spearman") else NA_real_
    save_table(tab,paste0(module,"_",comp))
    xeno_scatter(tab,metric,paste(comp,"|",switch(module,orthologs="Orthologs",pathways="Pathways",
                                                 ligand_receptor="Ligand-receptor candidates")))
    data.frame(comparison=comp,module=module,requested=nrow(tab),evaluable=sum(use),
      non_unique=sum(tab$status=="non_unique"), missing_or_unusable=sum(!use & tab$status!="non_unique"),
      both_up=sum(tab$direction=="both_up"),both_down=sum(tab$direction=="both_down"),
      opposite=sum(tab$direction=="opposite"),zero=sum(tab$direction=="zero"),
      descriptive_effect_spearman=rho)
  }
  for (comp in comparisons) {
    deg <- read_both(file.path("1-DEG/all_genes",paste0("DESeq2_all_genes_",comp,".csv")))
    if (!is.null(orth)) summary[[length(summary)+1L]] <- record(
      xeno_orthologs(orth,deg$human,deg$mouse),"orthologs","log2FoldChange_raw",comp)
    if (!is.null(pathways)) summary[[length(summary)+1L]] <- record(
      xeno_pathways(pathways,roots,comp),"pathways","NES",comp)
    if (!is.null(lr)) summary[[length(summary)+1L]] <- record(
      xeno_effects(lr,deg$human,deg$mouse),"ligand_receptor","log2FoldChange_raw",comp)
  }
  if (!length(summary)) stop("Specify at least one reviewed cross-species mapping")
  save_table(do.call(rbind,summary),"coverage")
  invisible(matched)
}
