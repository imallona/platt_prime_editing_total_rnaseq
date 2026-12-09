read_palette <- function(path) {
  lines <- readLines(path)
  read.delim(text = paste(lines[!startsWith(lines, "#")], collapse = "\n"),
             stringsAsFactors = FALSE)
}

palette_scope <- function(table, scope) {
  rows <- table[table$scope == scope, ]
  if (nrow(rows) == 0) {
    stop("no palette entries for scope ", scope, call. = FALSE)
  }
  setNames(rows$hex, rows$key)
}

palette_fallback <- function(table) {
  unname(palette_scope(table, "unknown")["fallback"])
}
