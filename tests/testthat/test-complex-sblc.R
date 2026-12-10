# Small synthetic topology tests; not a substitute for legacy numerical regression.
test_that("three complex modes recover every original internal node", {
  tree <- ape::stree(32L, type = "balanced")
  tree$tip.label <- paste0("t", seq_len(ape::Ntip(tree)))
  tree$edge.length <- rep(1, nrow(tree$edge))
  states <- stats::setNames(seq_len(ape::Ntip(tree)), tree$tip.label)
  tips <- ape::Ntip(tree)
  internal <- seq.int(tips + 1L, tips + tree$Nnode)
  root <- setdiff(tree$edge[, 1L], tree$edge[, 2L])
  parent_of <- function(node) {
    ix <- which(tree$edge[, 2L] == node)
    if (length(ix) == 0L) return(NA_integer_)
    as.integer(tree$edge[ix, 1L])
  }
  kids <- function(node) as.integer(tree$edge[tree$edge[, 1L] == node, 2L])
  # Select a local I with a grandparent and two internal children.
  candidates <- Filter(function(I) {
    H <- parent_of(I)
    if (is.na(H)) return(FALSE)
    G <- parent_of(H)
    if (is.na(G)) return(FALSE)
    all(kids(I) > tips) && all(kids(H) > tips)
  }, as.list(internal))
  expect_true(length(candidates) > 0L)
  I <- candidates[[1L]]
  J <- kids(I)[[1L]]
  Jp <- kids(I)[[2L]]
  H <- parent_of(I)
  G <- parent_of(H)
  Ip <- setdiff(kids(H), I)
  nodes_local <- list(I = I, J = J, J_prime = Jp,
                      H = H, G = G, I_prime = Ip)
  root <- unique(root)
  nodes_root <- list(I = root, J = kids(root)[[1L]],
                     J_prime = kids(root)[[2L]])
  for (scenario in c("continuous", "sister", "root")) {
    nodes <- if (scenario == "root") nodes_root else nodes_local
    shifts <- switch(scenario,
      continuous = data.frame(parent = c(H, I), child = c(I, J)),
      sister = data.frame(parent = c(I, I), child = c(J, Jp)),
      root = data.frame(parent = nodes$I, child = nodes$J))
    fit <- patch_asr_complex(tree, states, shifts,
                             asr_fun = asr_ape_pic, scenario = scenario)
    out <- fit$ancestral_states
    expect_equal(nrow(out), tree$Nnode)
    expect_equal(length(unique(out$original_node)), tree$Nnode)
    expect_setequal(out$original_node, internal)
    expect_true(all(is.finite(out$estimate)))
    expect_equal(nrow(fit$boundary_states), if (scenario == "root") 1L else 2L)
    est <- stats::setNames(out$estimate, out$original_node)
    if (scenario == "sister") {
      expect_equal(unname(est[as.character(I)]), unname(est[as.character(H)]))
    }
    if (scenario == "root") {
      expect_equal(unname(est[as.character(root)]),
                   unname(est[as.character(nodes_root$J_prime)]))
    }
  }
})

# Unequal branch lengths and an unbalanced, non-ultrametric tree (9 tips).
complex_fixture <- function() {
  tr <- ape::read.tree(text = "(((a:1,b:2):3,((c:1,d:2):4,(e:2,f:3):5):6):7,(g:3,(h:2,i:4):1):8);")
  id <- function(tips) as.integer(ape::getMRCA(tr, tips))
  G <- tree_root_node(tr)
  H <- id(c("a", "c")); I <- id(c("c", "e"))
  J <- id(c("c", "d")); Jp <- id(c("e", "f")); Ip <- id(c("a", "b"))
  list(tree = tr, states = stats::setNames(seq_along(tr$tip.label), tr$tip.label),
       G = G, H = H, I = I, J = J, Jp = Jp, Ip = Ip,
       shifts = list(continuous = data.frame(parent = c(H,I), child = c(I,J)),
                     sister = data.frame(parent = c(I,I), child = c(J,Jp)),
                     root = data.frame(parent = G, child = H)))
}

# Deterministic test double, not a scientific ASR backend.
complex_test_backend <- function(tree, states) {
  stats::setNames(mean(states) + seq_len(tree$Nnode), tree$node.label)
}

test_that("unequal lengths, non-balanced topology and boundary formulas work", {
  f <- complex_fixture()
  for (s in names(f$shifts)) {
    fit <- patch_asr_complex(f$tree, f$states, f$shifts[[s]],
                            complex_test_backend, s)
    out <- fit$ancestral_states
    value <- function(n) out$estimate[match(n, out$original_node)]
    expect_setequal(out$original_node, ape::Ntip(f$tree) + seq_len(f$tree$Nnode))
    expect_true(all(is.finite(out$estimate)))
    expect_equal(nrow(fit$boundary_states), if (s == "root") 1L else 2L)
    if (s == "root") {
      retained <- setdiff(tree_children(f$tree, f$G), f$H)
      expect_equal(value(f$G), value(retained))
    } else {
      # Independent hand-specified branch lengths: G-H = 7, H-I' = 3.
      expect_false(isTRUE(all.equal(value(f$G), value(f$Ip))))
      expect_equal(value(f$H), (3 * value(f$G) + 7 * value(f$Ip)) / 10)
      expect_equal(value(f$I), if (s == "sister") value(f$H) else value(f$Jp))
      revfit <- patch_asr_complex(f$tree, f$states, f$shifts[[s]][2:1, ],
                                 complex_test_backend, s)
      expect_identical(revfit$ancestral_states, out)
      expect_identical(revfit$shifts, fit$shifts)
    }
  }
})

test_that("components receive only their own tips and preserve within-block distances", {
  f <- complex_fixture()
  original_d <- stats::cophenetic(f$tree)
  seen <- list()
  spy <- function(tree, states) {
    expect_identical(names(states), tree$tip.label)
    expect_equal(states, f$states[tree$tip.label])
    expect_equal(stats::cophenetic(tree), original_d[tree$tip.label, tree$tip.label])
    seen[[length(seen) + 1L]] <<- sort(tree$tip.label)
    complex_test_backend(tree, states)
  }
  fit <- patch_asr_complex(f$tree, f$states, f$shifts$continuous, spy, "continuous")
  expect_equal(seen, list(c("a","b","g","h","i"), c("e","f"), c("c","d")))
  expect_equal(sort(unname(fit$diagnostics$block_tip_counts)), c(2L,2L,5L))
  # Perturb only J observations: no estimates outside J may change.
  changed <- f$states; changed[c("c","d")] <- changed[c("c","d")] + 100
  after <- patch_asr_complex(f$tree, changed, f$shifts$continuous,
                             complex_test_backend, "continuous")
  outside <- fit$ancestral_states$original_node != f$J
  expect_equal(after$ancestral_states$estimate[outside], fit$ancestral_states$estimate[outside])
  expect_equal(after$ancestral_states$estimate[!outside] - fit$ancestral_states$estimate[!outside], 100)
})

test_that("invalid shift specifications fail before ASR", {
  f <- complex_fixture()
  run <- function(shifts, scenario) patch_asr_complex(f$tree, f$states, shifts,
                                                     complex_test_backend, scenario)
  expect_error(run(f$shifts$continuous[1L, ], "continuous"), "number of shift")
  expect_error(run(f$shifts$continuous[c(1L,1L), ], "continuous"), "Duplicate")
  expect_error(run(data.frame(parent=f$G, child=f$J), "root"), "existing directed edge")
  expect_error(run(f$shifts$sister, "continuous"), "directed chain")
  expect_error(run(f$shifts$continuous, "sister"), "two child edges")
  expect_error(run(f$shifts$continuous[2L, ], "root"), "original root")
  expect_error(run(data.frame(parent=f$I, child=1L), "root"), "internal-node")
  expect_error(run(data.frame(parent=f$G, child=NA_integer_), "root"), "internal-node")
  expect_error(run(data.frame(parent=f$G, child=f$H+0.5), "root"), "internal-node")
  expect_error(patch_asr_complex(f$tree, f$states, f$shifts$root, complex_test_backend), "Specify")
})
