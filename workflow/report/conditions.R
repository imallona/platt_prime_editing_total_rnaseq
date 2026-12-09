residue_of <- function(condition) {
  as.integer(sub("^[A-Za-z](\\d+)[A-Za-z]+$", "\\1",
                 ifelse(grepl("^[A-Za-z]\\d+[A-Za-z]+$", condition),
                        condition, NA_character_)))
}

by_residue <- function(conditions) {
  conditions <- unique(conditions)
  residues <- residue_of(conditions)
  conditions[order(is.na(residues), residues, conditions)]
}
