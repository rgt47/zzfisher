## Untrimmed class moves: column-at-a-time network against a
## cell-at-a-time network that merges class lists at partial fills.
## States sorted; no tie multiplicities (every fill is enumerated).
## A node after i rows of the column are placed is
## (sorted new residuals of rows 1..i | old residuals of rows i+1..m).
run <- function(rows, cols) {
  rows <- sort(rows); cols <- sort(cols); m <- length(rows)
  lf <- lfactorial(0:sum(rows))
  ded <- function(e) for (k in ls(e)) {
    z <- e[[k]]; z$q <- unique(round(unlist(z$p), 9)); z$p <- NULL
    e[[k]] <- z
  }
  push <- function(e, v, q) {
    k <- paste(v, collapse = ',')
    z <- e[[k]]
    if (is.null(z)) z <- list(v = v, p = list())
    z$p[[length(z$p) + 1]] <- q
    e[[k]] <- z
  }
  size <- function(e) sum(vapply(ls(e), function(k) length(e[[k]]$q), 1))
  lay <- new.env(); lay[['r']] <- list(v = rows, q = 0)
  out <- NULL
  for (j in seq_len(length(cols) - 2)) {
    cj <- cols[j]
    ## cell at a time; level m - 1 is the child layer
    cur <- lay; arr <- numeric(m - 1); sz <- numeric(m - 1)
    nodes <- numeric(m - 1)
    R <- sum(lay[[ls(lay)[1]]]$v)
    for (i in seq_len(m - 1)) {
      nxt <- new.env()
      for (k in ls(cur)) {
        z <- cur[[k]]; v <- z$v
        left <- cj - (R - sum(v))
        rest <- if (i < m) sum(v[(i + 1):m]) else 0
        for (y in max(0, left - rest):min(v[i], left)) {
          w <- -lf[y + 1]
          if (i == m - 1) {
            yl <- left - y
            nv <- sort(c(v[seq_len(i - 1)], v[i] - y, v[m] - yl))
            w <- w - lf[yl + 1]
          } else {
            nv <- c(sort(c(v[seq_len(i - 1)], v[i] - y)), v[(i + 1):m])
          }
          push(nxt, nv, z$q + w)
          arr[i] <- arr[i] + length(z$q)
        }
      }
      ded(nxt); cur <- nxt
      sz[i] <- size(cur); nodes[i] <- length(ls(cur))
    }
    ## column at a time: every (parent, fill) pair sends the parent's
    ## whole list to the child
    colarr <- 0
    for (k in ls(lay)) {
      z <- lay[[k]]
      nf <- 0
      rec <- function(i, left) {
        if (i == m) { if (left <= z$v[m]) nf <<- nf + 1; return() }
        rest <- sum(z$v[(i + 1):m])
        for (y in max(0, left - rest):min(z$v[i], left)) rec(i + 1, left - y)
      }
      rec(1, cj)
      colarr <- colarr + nf * length(z$q)
    }
    out <- rbind(out, data.frame(layer = j, states = length(ls(lay)),
      classes = size(lay), col_moves = colarr,
      cell_moves_all = sum(arr), cell_moves_skip1 = sum(arr[-1]),
      level_moves = paste(arr, collapse = '/'),
      level_classes = paste(sz, collapse = '/'),
      level_nodes = paste(nodes, collapse = '/')))
    lay <- cur
  }
  out
}
tabs <- list(
  t4x5 = list(c(5, 7, 8, 10), c(4, 5, 6, 7, 8)),
  t5x5 = list(c(3, 4, 5, 6, 7), c(3, 4, 5, 6, 7)),
  t5x6 = list(c(4, 5, 6, 7, 8), c(3, 4, 5, 5, 6, 7)),
  t6x6 = list(c(2, 3, 4, 4, 5, 6), c(2, 3, 4, 4, 5, 6)))
for (nm in names(tabs)) {
  t0 <- proc.time()[['elapsed']]
  r <- run(tabs[[nm]][[1]], tabs[[nm]][[2]])
  cat('\n', nm, ' seconds', proc.time()[['elapsed']] - t0, '\n')
  print(r, row.names = FALSE)
  cat('totals: column', sum(r$col_moves), ' cell (all levels)',
    sum(r$cell_moves_all), ' cell (level 1 fused)',
    sum(r$cell_moves_skip1), '\n')
}
