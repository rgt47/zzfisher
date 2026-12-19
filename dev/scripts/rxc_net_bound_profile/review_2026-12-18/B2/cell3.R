src <- readLines('cellwise.R')
cut <- grep('^tabs <- list', src)
eval(parse(text = src[seq_len(cut - 1)]))
for (tb in list(list(c(6, 9, 12), c(4, 5, 5, 6, 7)),
                list(c(7, 8, 10), c(3, 4, 5, 6, 7)))) {
  r <- run(tb[[1]], tb[[2]])
  print(r[, c('layer', 'states', 'classes', 'col_moves', 'cell_moves_all',
    'cell_moves_skip1', 'level_moves', 'level_nodes')], row.names = FALSE)
}
