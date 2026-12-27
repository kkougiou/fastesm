test_that("ALE quantile ties and stable weighted bin sums match full scans", {
  x <- c(3, 0, 1, 2, 0, 2, 1, 4)
  for (w in list(rep(1 / 8, 8), c(3, 2, 1, 4, 1, 2, 2, 1) / 16,
                 c(1, 1e-18, 1, 1, 1, 1, 1, 1e-18))) {
    for (v in list(x, rep(5, 8))) {
      i <- order(v)
      cw <- cumsum(w[i])
      cw <- cw / cw[length(cw)]
      p <- seq(0, 1, length.out = 9L)
      ids <- vapply(p, function(q) which(cw >= q)[1L], integer(1))
      expect_identical(.fesm_ale_edges(v, w, 8L), unique(v[i][ids]))
    }
    data <- data.frame(x = x, y = rev(x), z = rep(1, length(x)))
    edges <- list(x = 0:4, y = c(0, 2, 4), z = 1)
    for (vars in list("x", "z", c("x", "y"), c("y", "x"), c("z", "x"))) {
      dims <- pmax(1L, lengths(edges[vars]) - 1L)
      bins <- lapply(vars, function(z) pmax(1L, findInterval(data[[z]], edges[[z]], left.open = TRUE)))
      index <- bins[[1L]]
      if (length(vars) == 2L) index <- index + (bins[[2L]] - 1L) * dims[1L]
      expected <- vapply(seq_len(prod(dims)), function(j) sum(w[index == j]), numeric(1))
      got <- .fesm_ale_zero(data, w, edges, vars)
      expect_identical(as.vector(got$bin_weight), expected)
      expect_identical(as.vector(got$bin_count), tabulate(index, nbins = prod(dims)))
      if (length(vars) == 2L) expect_identical(as.vector(got$imputed), expected == 0)
    }
  }
})
