files <- list.files("data/raw/github/Karimi-Lab__MDS_MOFA/Data", pattern = "\\.(Rda|rda|RData)$", recursive = TRUE, full.names = TRUE)
for (f in files) {
  cat("=== FILE:", f, "===\n")
  e <- new.env()
  objs <- load(f, envir = e)
  for (nm in objs) {
    obj <- get(nm, envir = e)
    cat("  OBJ:", nm, "| class=", paste(class(obj), collapse = ","), "| dim=", paste(dim(obj), collapse = "x"), "| len=", length(obj), "\n")
    if (is.data.frame(obj) || is.matrix(obj)) {
      cat("  COLS:", paste(colnames(obj), collapse = ", "), "\n")
      if (!is.null(rownames(obj))) cat("  ROWNAMES(head):", paste(head(rownames(obj), 5), collapse = ", "), "\n")
      print(head(obj[, seq_len(min(12, ncol(obj))), drop = FALSE], 3))
    }
  }
}
