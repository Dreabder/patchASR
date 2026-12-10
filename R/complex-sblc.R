# Three explicit complex-SBLC partition configurations.
# Additive API: does not modify the behavior of patch_asr().

# Resolve the three supported configurations from actual directed shift edges.
# Do not use validate_shifts(): it intentionally rejects these configurations
# for the standard patch_asr() workflow.
complex_nodes_from_shifts <- function(tree, shifts, scenario) {
  if (!is.data.frame(shifts) ||
      !all(c("parent", "child") %in% names(shifts))) {
    stop("`shifts` must be a data frame with parent and child columns.", call. = FALSE)
  }
  expected <- if (scenario == "root") 1L else 2L
  if (nrow(shifts) != expected) {
    stop("Incorrect number of shift edges for ", scenario, ".", call. = FALSE)
  }
  n <- ape::Ntip(tree)
  total <- n + tree$Nnode
  for (field in c("parent", "child")) {
    z <- shifts[[field]]
    if (!is.numeric(z) || !is.null(dim(z)) || any(!is.finite(z)) ||
        any(z != floor(z)) || any(z <= n | z > total)) {
      stop("Shift ", field, " must contain original internal-node numbers.", call. = FALSE)
    }
  }
  p <- as.integer(shifts$parent)
  ch <- as.integer(shifts$child)
  keys <- paste(p, ch, sep = "->")
  if (anyDuplicated(keys)) stop("Duplicate shift edges.", call. = FALSE)
  if (!all(keys %in% paste(tree$edge[, 1L], tree$edge[, 2L], sep = "->"))) {
    stop("Every shift must be an existing directed edge.", call. = FALSE)
  }
  other_child <- function(parent, child) {
    z <- setdiff(tree_children(tree, parent), child)
    if (length(z) != 1L || z <= n) {
      stop("The retained sister reference must be an internal node.", call. = FALSE)
    }
    as.integer(z)
  }
  if (scenario == "continuous") {
    upper <- which(ch %in% p)
    if (length(upper) != 1L || p[3L - upper] != ch[upper]) {
      stop("Continuous shifts must form a directed chain H->I->J.", call. = FALSE)
    }
    H <- p[upper]; I <- ch[upper]; J <- ch[3L - upper]
    Jp <- other_child(I, J)
    ordered <- c(upper, 3L - upper)
  } else if (scenario == "sister") {
    if (p[1L] != p[2L] || !setequal(ch, tree_children(tree, p[1L]))) {
      stop("Sister shifts must be the two child edges of one parent.", call. = FALSE)
    }
    I <- p[1L]; ordered <- order(ch)
    J <- ch[ordered[1L]]; Jp <- ch[ordered[2L]]
    H <- tree_parent(tree, I)
  } else {
    I <- p[1L]; J <- ch[1L]; ordered <- 1L
    if (I != tree_root_node(tree)) {
      stop("Root scenario requires a shift from the original root.", call. = FALSE)
    }
    Jp <- other_child(I, J)
  }
  nodes <- list(I = I, J = J, J_prime = Jp)
  if (scenario != "root") {
    if (is.na(H)) stop("Local configuration requires H and G above I.", call. = FALSE)
    G <- tree_parent(tree, H)
    if (is.na(G)) stop("Local configuration requires H and G above I.", call. = FALSE)
    nodes$H <- H; nodes$G <- G; nodes$I_prime <- other_child(H, I)
  }
  list(nodes = nodes,
       shifts = data.frame(parent = p[ordered], child = ch[ordered]))
}

#' Patch-aware ASR for three complex SBLC configurations
#'
#' Implements the `continuous`, `sister`, and `root` partition and boundary
#' rules from the complex-SBLC research workflow. Each ASR backend receives
#' observed terminal traits only. Simulated internal states are never inputs.
#'
#' @param tree A rooted, fully bifurcating `phylo` tree with positive lengths.
#' @param states Named, finite numeric vector of all observed terminal states.
#' @param shifts Data frame with `parent` and `child` columns containing
#'   actual directed shift edges, identified by original input-tree `ape`
#'   node numbers (not Newick node labels). Both endpoints must be internal.
#' @param asr_fun A backend `function(tree, states)` returning finite named
#'   estimates keyed by the supplied component's internal node labels.
#' @param scenario Required: one of `continuous`, `sister`, or `root`.
#' @details Continuous requires the two edges H->I and I->J; sister requires
#'   both child edges of I; root requires a single edge from the root.
#'   In non-root configurations, I must have a parent H and grandparent G,
#'   and the sister of I must be internal. Every fitted component must
#'   contain at least two tips; individual backends may require more.
#'   Sister child roles J and J_prime are assigned in ascending original
#'   ape node order for reproducible component names. They are symmetric
#'   for the reconstruction rules. Shift detection is not performed.
#' @return An object of class `patch_asr_complex`, including `ancestral_states`,
#'   `boundary_states`, `component_states`, `node_map`, normalized `shifts`,
#'   inferred `nodes`, and `diagnostics`.
#' @export
patch_asr_complex <- function(tree, states, shifts, asr_fun, scenario) {
  if (missing(scenario)) stop("Specify `scenario` explicitly.", call. = FALSE)
  scenario <- match.arg(scenario, c("continuous", "sister", "root"))
  validate_phylo_tree(tree)
  states <- validate_tip_states(tree, states)
  if (!is.function(asr_fun)) {
    stop("`asr_fun` must be a function.", call. = FALSE)
  }
  resolved <- complex_nodes_from_shifts(tree, shifts, scenario)
  nodes <- resolved$nodes
  n_tip <- ape::Ntip(tree)
  n_total <- n_tip + tree$Nnode
  get_node <- function(key) {
    x <- nodes[[key]]
    if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
        !is.finite(x) || x != floor(x) || x <= n_tip || x > n_total) {
      stop("`nodes$", key, "` must be a valid original internal-node number.",
           call. = FALSE)
    }
    as.integer(x)
  }
  I <- get_node("I")
  J <- get_node("J")
  J_prime <- get_node("J_prime")
  if (!setequal(tree_children(tree, I), c(J, J_prime))) {
    stop("`J` and `J_prime` must be the two children of `I`.", call. = FALSE)
  }
  if (scenario == "root") {
    if (I != tree_root_node(tree)) {
      stop("Root scenario requires `I` to be the original root.", call. = FALSE)
    }
    if (any(c("H", "G", "I_prime") %in% names(nodes))) {
      stop("Root scenario must not specify H, G or I_prime.", call. = FALSE)
    }
  } else {
    H <- get_node("H")
    G <- get_node("G")
    I_prime <- get_node("I_prime")
    if (!identical(tree_parent(tree, I), H) ||
        !identical(tree_parent(tree, H), G) ||
        !setequal(tree_children(tree, H), c(I, I_prime))) {
      stop("Expected topology G->H->I->(J,J_prime), H->I_prime.",
           call. = FALSE)
    }
  }

  # Recover original tip sets from topology, without using any truth values.
  tips_below <- function(vertex) {
    vertices <- descendant_nodes_including_self(tree, vertex)
    sort(tree$tip.label[vertices[vertices <= n_tip]])
  }
  j_tips <- tips_below(J)
  jp_tips <- tips_below(J_prime)
  if (scenario == "root") {
    tip_sets <- list(retained = jp_tips, J = j_tips)
    boundary_nodes <- I
  } else {
    tip_sets <- list(upstream = setdiff(tree$tip.label, c(j_tips, jp_tips)),
                     J_sister = jp_tips, J = j_tips)
    boundary_nodes <- c(I, H)
  }
  if (any(lengths(tip_sets) < 2L) ||
      anyDuplicated(unlist(tip_sets, use.names = FALSE)) ||
      !setequal(unlist(tip_sets, use.names = FALSE), tree$tip.label)) {
    stop("Partition must contain disjoint blocks of >=2 tips covering the tree.",
         call. = FALSE)
  }

  # Freeze original biological node identity before any pruning.
  node_map <- freeze_node_identity(tree)$node_map
  parent <- rep(NA_integer_, n_total)
  parent[tree$edge[, 2L]] <- tree$edge[, 1L]
  ancestor_chain <- function(v) {
    path <- integer(0)
    while (!is.na(v)) {
      path <- c(path, v)
      v <- parent[[v]]
    }
    path
  }
  original_lca <- function(labels) {
    tip_vertices <- match(labels, tree$tip.label)
    if (anyNA(tip_vertices)) stop("Component contains unknown tip labels.",
                                  call. = FALSE)
    common <- Reduce(intersect, lapply(tip_vertices, ancestor_chain))
    if (!length(common)) stop("No common ancestor for component.", call. = FALSE)
    depths <- vapply(common, function(v) length(ancestor_chain(v)), integer(1))
    as.integer(common[[which.max(depths)]])
  }
  # Map local internal nodes to ORIGINAL nodes by clades, avoiding the unsafe
  # assumption that pruning preserves ape's integer node numbering.
  block_tips <- function(tr, vertex) {
    n <- ape::Ntip(tr)
    todo <- vertex
    tips <- integer(0)
    while (length(todo)) {
      v <- todo[[1L]]
      todo <- todo[-1L]
      if (v <= n) {
        tips <- c(tips, v)
      } else {
        todo <- c(tr$edge[tr$edge[, 1L] == v, 2L], todo)
      }
    }
    tr$tip.label[tips]
  }
  blocks <- lapply(tip_sets, function(kept) {
    tr <- ape::keep.tip(tree, kept)
    if (!inherits(tr, "phylo") || tr$Nnode != ape::Ntip(tr) - 1L ||
        !ape::is.binary(tr)) {
      stop("A block is not a rooted binary tree.", call. = FALSE)
    }
    local_nodes <- seq.int(ape::Ntip(tr) + 1L,
                           ape::Ntip(tr) + tr$Nnode)
    original_nodes <- vapply(local_nodes, function(v) {
      original_lca(block_tips(tr, v))
    }, integer(1))
    if (anyDuplicated(original_nodes)) {
      stop("Local-to-original internal node mapping is not bijective.",
           call. = FALSE)
    }
    tr$node.label <- paste0("node_", original_nodes)
    list(tree = tr, original_nodes = original_nodes)
  })

  block_ids <- unlist(lapply(blocks, function(b) b$tree$node.label),
                      use.names = FALSE)
  boundary_ids <- paste0("node_", boundary_nodes)
  expected_ids <- node_map$stable_id[node_map$node_type == "internal"]
  if (anyDuplicated(c(block_ids, boundary_ids)) ||
      !setequal(c(block_ids, boundary_ids), expected_ids) ||
      length(c(block_ids, boundary_ids)) != length(expected_ids)) {
    stop("Internal-node partition is incomplete, duplicated or mislabeled.",
         call. = FALSE)
  }
  block_estimates <- lapply(blocks, function(b) {
    run_component_asr(component_tree = b$tree, states = states,
                      asr_fun = asr_fun, requires_asr = TRUE)
  })
  est_of <- function(block_name, original_node) {
    key <- paste0("node_", original_node)
    x <- block_estimates[[block_name]]
    if (is.null(x) || !key %in% names(x)) {
      stop("Missing reference state ", key, " in block ", block_name, ".",
           call. = FALSE)
    }
    unname(x[[key]])
  }
  equations <- list()
  if (scenario != "root") {
    G_hat <- est_of("upstream", G)
    Ip_hat <- est_of("upstream", I_prime)
    d_GH <- tree_edge_length(tree, G, H)
    d_HIp <- tree_edge_length(tree, H, I_prime)
    H_hat <- (d_HIp * G_hat + d_GH * Ip_hat) / (d_GH + d_HIp)
    equations[["H"]] <- data.frame(node = paste0("node_", H),
        rule = "interpolate_G_I_prime", reference_1 = paste0("node_", G),
        reference_2 = paste0("node_", I_prime),
        branch_length_1 = d_GH, branch_length_2 = d_HIp,
        estimate = H_hat, stringsAsFactors = FALSE)
  }
  if (scenario == "sister") {
    I_hat <- H_hat
    rule_I <- "forward_from_H"
    ref_I <- paste0("node_", H)
  } else {
    I_hat <- est_of(if (scenario == "root") "retained" else "J_sister",
                    J_prime)
    rule_I <- "backward_from_J_prime"
    ref_I <- paste0("node_", J_prime)
  }
  equations[["I"]] <- data.frame(node = paste0("node_", I),
      rule = rule_I, reference_1 = ref_I, reference_2 = NA_character_,
      branch_length_1 = NA_real_, branch_length_2 = NA_real_,
      estimate = I_hat, stringsAsFactors = FALSE)
  boundary_diagnostics <- do.call(rbind, equations)
  rownames(boundary_diagnostics) <- NULL
  boundary_values <- stats::setNames(boundary_diagnostics$estimate,
                                      boundary_diagnostics$node)
  # unlist() prefixes names with block names; use c() on the unnamed list.
  component_values <- do.call(c, unname(block_estimates))
  combined <- c(component_values, boundary_values)
  if (anyDuplicated(names(combined)) ||
      !setequal(names(combined), expected_ids) ||
      any(!is.finite(combined))) {
    stop("Combined ancestral states are incomplete or non-finite.",
         call. = FALSE)
  }
  original_internal <- node_map[node_map$node_type == "internal", , drop = FALSE]
  provenance <- c(stats::setNames(rep(names(block_estimates), lengths(block_estimates)),
                                   unlist(lapply(block_estimates, names), use.names = FALSE)),
                  stats::setNames(rep("boundary", length(boundary_values)),
                                   names(boundary_values)))
  result_table <- data.frame(
      node = original_internal$stable_id,
      original_node = original_internal$original_node,
      original_label = original_internal$original_label,
      estimate = as.numeric(combined[original_internal$stable_id]),
      source = ifelse(original_internal$stable_id %in% boundary_ids,
                      "boundary_reconstruction", "component_asr"),
      component = unname(provenance[original_internal$stable_id]),
      stringsAsFactors = FALSE)
  if (anyNA(result_table$component)) {
    stop("Failed to assign component provenance.", call. = FALSE)
  }
  boundary_table <- result_table[result_table$source == "boundary_reconstruction",
                                 , drop = FALSE]
  component_table <- result_table[result_table$source == "component_asr",
                                  , drop = FALSE]
  structure(list(ancestral_states = result_table,
                 boundary_states = boundary_table,
                 component_states = component_table,
                 node_map = node_map,
                 scenario = scenario,
                 nodes = nodes,
                 shifts = resolved$shifts,
                 diagnostics = list(block_tip_counts = lengths(tip_sets),
                                    boundary_rules = boundary_diagnostics)),
            class = "patch_asr_complex")
}

#' @export
print.patch_asr_complex <- function(x, ...) {
  cat("<patch_asr_complex>\n",
      "  Scenario: ", x$scenario, "\n",
      "  Internal nodes: ", nrow(x$ancestral_states), "\n",
      "  Boundary nodes: ", nrow(x$boundary_states), "\n",
      "  Blocks: ", paste(names(x$diagnostics$block_tip_counts),
                           x$diagnostics$block_tip_counts, collapse = ", "),
      "\n", sep = "")
  invisible(x)
}
