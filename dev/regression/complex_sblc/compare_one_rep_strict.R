#!/usr/bin/env Rscript
# Run from the patchASR repository root. Read-only with respect to simulation data.
# Usage: Rscript dev/regression/complex_sblc/compare_one_rep_strict.R /path/to/rep_001 [core|deterministic|bayes]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L) stop("Provide replicate directory and optional mode.")
mode <- if (length(args) == 2L) args[[2L]] else "core"
if (!mode %in% c("core", "deterministic", "bayes")) stop("Unknown mode.")
rep_dir <- normalizePath(args[[1L]], mustWork = TRUE)
required <- file.path(rep_dir, c("tree.nwk", "node_traits.csv", "ase_patched_5methods_with_error.csv"))
stopifnot(all(file.exists(required)), file.exists("DESCRIPTION"), requireNamespace("pkgload", quietly = TRUE))
pkgload::load_all(".", export_all = FALSE, quiet = TRUE)
raw <- ape::read.tree(required[[1L]])
df <- read.csv(required[[2L]], check.names = FALSE, stringsAsFactors = FALSE)
ref <- read.csv(required[[3L]], check.names = FALSE, stringsAsFactors = FALSE)
n <- ape::Ntip(raw)
nn <- raw$Nnode
# These are manuscript regression fixtures, NOT restrictions on the package API.
stopifnot(n == 128L, nn == 127L, ape::is.rooted(raw), ape::is.binary(raw),
          length(raw$node.label) == nn, length(raw$edge.length) == nrow(raw$edge),
          all(is.finite(raw$edge.length)), all(raw$edge.length > 0))
ids <- c(as.character(raw$tip.label), as.character(raw$node.label))
internal_ids <- as.character(raw$node.label)
stopifnot(!anyNA(ids), !anyDuplicated(ids),
          setequal(raw$tip.label, as.character(seq_len(n))),
          setequal(internal_ids, as.character(n + seq_len(nn))),
          all(c("node_id", "trait_value") %in% names(df)),
          nrow(df) == n + nn, !anyDuplicated(df$node_id),
          setequal(as.character(df$node_id), ids),
          "node_id" %in% names(ref), nrow(ref) == nn,
          !anyDuplicated(ref$node_id), setequal(as.character(ref$node_id), internal_ids))
one <- function(tab, name) {
  if (!name %in% names(tab)) stop("Missing metadata column: ", name)
  z <- unique(tab[[name]])
  if (length(z) != 1L || is.na(z) || !nzchar(as.character(z))) stop("Invalid metadata: ", name)
  as.character(z)
}
vertex <- function(x) {
  i <- match(as.character(x), ids)
  if (length(i) != 1L || is.na(i)) stop("Unknown original node label: ", x)
  as.integer(i)
}
scenario <- one(df, "scenario")
stopifnot(scenario %in% c("continuous", "sister", "root"),
          identical(one(ref, "scenario"), scenario),
          identical(one(ref, "jump_multiplier"), one(df, "jump_multiplier")),
          identical(one(ref, "rep_id"), one(df, "replicate_id")))
nodes <- list(I = vertex(one(df,"I")), J = vertex(one(df,"J")), J_prime = vertex(one(df,"J'")))
if (scenario != "root") {
  nodes$H <- vertex(one(df,"H")); nodes$G <- vertex(one(df,"G")); nodes$I_prime <- vertex(one(df,"I'"))
}
shifts <- switch(scenario,
  continuous = data.frame(parent = c(nodes$H, nodes$I), child = c(nodes$I, nodes$J)),
  sister = data.frame(parent = c(nodes$I, nodes$I), child = c(nodes$J, nodes$J_prime)),
  root = data.frame(parent = nodes$I, child = nodes$J))
stopifnot(as.integer(one(df,"n_SBLC")) == nrow(shifts))
edge_key <- function(p, c) paste(p, c, sep = "->")
recorded <- vapply(seq_len(nrow(shifts)), function(i) {
  p <- vertex(one(df, paste0("jump_", i, "_parent")))
  c <- vertex(one(df, paste0("jump_", i, "_child")))
  edge_key(p,c)
}, character(1))
stopifnot(setequal(recorded, edge_key(shifts$parent, shifts$child)),
          all(recorded %in% edge_key(raw$edge[,1],raw$edge[,2])))
tree <- raw
tree$tip.label <- paste0("t_", raw$tip.label)
tree$node.label <- paste0("n_", raw$node.label)
states <- stats::setNames(as.numeric(df$trait_value[match(raw$tip.label, as.character(df$node_id))]), tree$tip.label)
stopifnot(length(states) == n, all(is.finite(states)))
fn <- patchASR::patch_asr_complex
fml <- names(formals(fn))
if (all(c("tree", "states", "shifts", "asr_fun", "scenario") %in% fml)) {
  interface <- "shifts"
  run <- function(backend) fn(tree=tree, states=states, shifts=shifts, asr_fun=backend, scenario=scenario)
} else if (all(c("tree", "states", "nodes", "asr_fun", "scenario") %in% fml)) {
  interface <- "nodes"
  message("DIAGNOSTIC ONLY: nodes API differs from the proposed shifts API; align before release.")
  run <- function(backend) fn(tree=tree, states=states, scenario=scenario, nodes=nodes, asr_fun=backend)
} else stop("Unexpected patch_asr_complex signature: ", paste(fml, collapse=", "))
cat("Replicate:", rep_dir, "\nScenario:", scenario, " k =", one(df,"jump_multiplier"), " API =", interface, "\n")
extract <- function(fit) {
  result <- fit$ancestral_states
  stopifnot(is.data.frame(result), all(c("original_label", "original_node", "estimate") %in% names(result)),
            nrow(result) == nn, !anyDuplicated(result$original_node),
            setequal(result$original_node, n + seq_len(nn)),
            is.numeric(result$estimate), all(is.finite(result$estimate)))
  labels <- sub("^n_", "", as.character(result$original_label))
  stopifnot(!anyNA(labels), !anyDuplicated(labels), setequal(labels, internal_ids),
            identical(labels, ids[result$original_node]))
  stats::setNames(result$estimate, labels)[internal_ids]
}
if (mode == "bayes") {
  stopifnot(requireNamespace("phytools", quietly=TRUE))
  backend <- patchASR::make_asr_phytools_bayes(ngen=1000L, sample_freq=10L, burnin_frac=0.20, seed=123L)
  set.seed(2026L); before <- .Random.seed
  a <- extract(run(backend)); stopifnot(identical(before, .Random.seed))
  b <- extract(run(backend)); stopifnot(identical(before, .Random.seed), identical(a,b))
  cat("PASS: Bayes smoke test, complete estimates, same-seed reproducibility, RNG preserved. Not a convergence test.\n")
} else {
  backends <- list(PIC_style_local=patchASR::asr_ape_pic,
                   ML_global=patchASR::asr_ape_ml_bm,
                   GLS_global=patchASR::asr_ape_gls_bm)
  if (mode == "deterministic") {
    if (!requireNamespace("Rphylopars", quietly=TRUE)) stop("Rphylopars is not installed.")
    backends$Rphylopars_like_global <- patchASR::make_asr_rphylopars_bm(REML=TRUE)
  }
  comparison <- do.call(rbind, lapply(names(backends), function(method) {
    if (!method %in% names(ref)) stop("Missing reference column: ", method)
    old <- as.numeric(ref[[method]][match(internal_ids, as.character(ref$node_id))])
    new <- extract(run(backends[[method]]))
    stopifnot(length(old) == nn, all(is.finite(old)))
    d <- abs(old-new)
    data.frame(scenario=scenario, method=method, n_internal=nn,
               max_abs_diff=max(d), mean_abs_diff=mean(d),
               worst_node=internal_ids[which.max(d)], pass=all(d <= 1e-8))
  }))
  print(comparison, row.names=FALSE)
  if (!all(comparison$pass)) stop("FAILED numerical regression at absolute tolerance 1e-8. Investigate before release.")
  cat("PASS: selected deterministic methods agree at absolute tolerance 1e-8.\n")
}
if (interface != "shifts") message("API alignment is still outstanding; do not interpret this diagnostic pass as release approval.")
