#!/usr/bin/env Rscript
# Invoked by the analysis skill after re-evaluating execute-mode readiness.
# Paths in the spec are relative to that file. Config paths use the run root.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) stop("Expected spec, readiness and run directory.")
spec_path <- normalizePath(args[1],mustWork=TRUE)
spec <- jsonlite::read_json(spec_path, simplifyVector=FALSE)
record <- jsonlite::read_json(args[2], simplifyVector=FALSE)
run <- normalizePath(args[3],mustWork=TRUE)
if (!identical(record$mode,"execute") || !isTRUE(record$verdict$execution_ready) ||
    !identical(record$spec,spec_path)) stop("Expected verified execution readiness.")
backend <- normalizePath(record$backend_root,mustWork=TRUE)
lib <- file.path(backend,"RNAseq_lib")
source(file.path(lib,"general_workflow.R"))
input <- function(key) {
  path <- spec$inputs[[key]]
  if (is.null(path)) return(NULL)
  if (!startsWith(path,"/")) path <- file.path(dirname(spec_path),path)
  normalizePath(path,mustWork=TRUE)
}
same <- function(actual,expected,key) {
  if (!identical(actual,expected)) stop("Locked analysis does not match ",key)
}
wf <- create_general_workflow(input("config"),run,lib)
e <- wf$data
d <- spec$design
w <- spec$workflow
same(e$HANDOFF_FILE,input("handoff"),"inputs.handoff")
if (is.null(e$HANDOFF_FILE)) {
  same(e$INPUT_FILE,input("counts"),"inputs.counts")
  same(e$SAMPLE_METADATA_FILE,input("metadata"),"inputs.metadata")
  same(e$FEATURE_ANNOTATION_FILE,input("features"),"inputs.features")
}
same(e$SPECIES,w$species,"workflow.species")
same(e$FEATURE_ID_TYPE,w$feature_id_type,"workflow.feature_id_type")
same(e$INTERACTION_FACTOR,d$modifier,"design.modifier")
same(e$RUN_INTERACTION_LRT,isTRUE(d$interaction_lrt),"design.interaction_lrt")
same(!is.null(e$PAIR_ID),isTRUE(d$pairing),"design.pairing")
actual <- if (is.null(e$PAIR_ID)) e$DESIGN_FORMULA else update(e$DESIGN_FORMULA,~pair_id+.)
terms_key <- function(x) {
  tt <- terms(x)
  list(intercept=attr(tt,"intercept"),terms=sort(attr(tt,"term.labels")))
}
same(terms_key(actual),terms_key(as.formula(d$formula)),"design.formula")
if (!is.null(d$batch)) same("batch" %in% all.vars(actual),d$batch,"design.batch")
if (identical(spec$experimental_unit,"patient") && is.null(e$HANDOFF_FILE)) {
  meta <- e$read_sample_metadata(e$SAMPLE_METADATA_FILE,sample_id_col=e$SAMPLE_ID_COLUMN,
                                 required_columns=c("condition","patient_id"))
  if (anyDuplicated(meta$patient_id) && !"patient_id" %in% all.vars(actual)) {
    if (is.null(e$PAIR_ID) || !identical(match(meta$pair_id,unique(meta$pair_id)),
                                         match(meta$patient_id,unique(meta$patient_id)))) {
      stop("Repeated patient_id requires patient blocking.")
    }
  }
}
comparison_names <- unname(vapply(e$COMPARISONS,function(x) x[[1]],character(1)))
same(comparison_names,unname(unlist(w$comparison_names)),"workflow.comparison_names")
same(as.character(e$THRESHOLD_GRID$name),unname(unlist(w$threshold_names)),"workflow.threshold_names")
for (cp in e$COMPARISONS) {
  id <- cp[[1]]
  pair <- if (!is.null(d$contrasts)) d$contrasts[[id]] else d$contrast
  same(unname(cp[2:3]),unname(unlist(pair)),paste("contrast direction",id))
  if (!is.null(d$modifier)) {
    weights <- unlist(d$weights[[id]])
    config <- e$INTERACTION_CONTRASTS[[id]]
    if (!setequal(names(weights),names(config)) ||
        !identical(as.numeric(config[names(weights)]),as.numeric(weights))) stop("Interaction weights differ for ",id)
  }
}
modules <- unlist(w$requested_modules)
enabled <- c(ora=e$RUN_ORA,gsea=e$RUN_GSEA,gsva=e$RUN_GSVA,tf=e$RUN_TF_ANALYSIS,
             tme=e$RUN_TME,report=e$GENERATE_HTML_REPORT,`single-genes`=length(e$KEY_GENES)>0)
if (any(enabled != (names(enabled) %in% modules))) stop("Configured modules differ from workflow.requested_modules.")
if ((isTRUE(e$RUN_REVERSAL) || isTRUE(e$RUN_REVERSAL_DPM)) && !"overlap" %in% modules) {
  stop("Declare overlap for reversal analyses.")
}
if (length(e$SAMPLE_EXCLUDE)) stop("Lock a reviewed inclusion set before automated execution.")
if (e$RUN_ORA || e$RUN_GSEA) {
  if (is.null(e$ENRICHMENT_COLLECTIONS) || !setequal(names(e$ENRICHMENT_COLLECTIONS),unlist(w$enrichment_collections))) {
    stop("Declare matching frozen enrichment collections.")
  }
  for (entry in e$ENRICHMENT_COLLECTIONS) {
    ref <- entry$reference
    if (is.character(ref) && !normalizePath(ref,mustWork=TRUE) %in% vapply(names(spec$inputs),input,character(1))) {
      stop("External enrichment references must be hashed in inputs.")
    }
    if (is.null(ref)) stop("Automated enrichment requires frozen references.")
  }
}
e$locked_revision <- record$backend_binding$lock$revision
receipt <- list(schema="general-locked-execution/v1",backend_revision=e$locked_revision,
                lock_sha256=record$backend_binding$lock_hash,spec_hash=record$spec_hash,
                config_sha256=record$input_hashes$config,scientific_certification=FALSE)
jsonlite::write_json(receipt,file.path(run,"0-Config/locked_execution.json"),auto_unbox=TRUE,pretty=TRUE)
run_general_workflow(wf)
print(wf$status)
