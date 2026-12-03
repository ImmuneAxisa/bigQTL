files <- list.files(commandArgs(trailingOnly=TRUE)[[1]], '^round.*parquet$', full.names=TRUE)
results <- lapply(files, function(file) {
  x <- as.data.frame(arrow::read_parquet(file))
  split(x, factor(x$pheno, levels=unique(x$pheno)))
})
bench <- function(f) {
  invisible(f(results[[1]]))
  vapply(results, function(parts) system.time(f(parts))[["elapsed"]], numeric(1))
}
plain <- function(parts) do.call(rbind, parts)
no_names <- function(parts) do.call(rbind, c(unname(parts), list(make.row.names=FALSE)))
columns <- function(parts) {
  out <- lapply(names(parts[[1]]), function(name) unlist(lapply(parts, `[[`, name), use.names=FALSE))
  names(out) <- names(parts[[1]])
  structure(out, class='data.frame', row.names=.set_row_names(sum(vapply(parts,nrow,integer(1)))))
}
for (parts in results) {
  a <- plain(parts); rownames(a) <- NULL
  stopifnot(identical(a, no_names(parts)), identical(a, columns(parts)))
}
for (i in seq_len(3)) print(c(plain=sum(bench(plain)), no_row_names=sum(bench(no_names)), column_concat=sum(bench(columns))))
