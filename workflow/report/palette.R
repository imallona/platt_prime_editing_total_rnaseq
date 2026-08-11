# Sourced by every report. `palette_scope("consequence")` returns a named
# character vector ready for scale_*_manual or a pheatmap annotation list.

# Only whole comment lines are dropped; comment.char would also strip the hex
# values, which start with the same character.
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

# Colour for anything the palette does not name.
palette_fallback <- function(table) {
  unname(palette_scope(table, "unknown")["fallback"])
}
