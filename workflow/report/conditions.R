# Condition naming, shared by the reports that order or place edits by residue.

# K700E to 700, G241ter to 241, A1076V to 1076. An intergenic condition such as
# chr10 does not match and returns NA.
residue_of <- function(condition) {
  as.integer(sub("^[A-Za-z](\\d+)[A-Za-z]+$", "\\1",
                 ifelse(grepl("^[A-Za-z]\\d+[A-Za-z]+$", condition),
                        condition, NA_character_)))
}

# Edits along the protein, N terminus first. Anything without a residue keeps
# its own order after the rest, so a control never silently disappears from a
# panel that orders by this.
by_residue <- function(conditions) {
  conditions <- unique(conditions)
  residues <- residue_of(conditions)
  conditions[order(is.na(residues), residues, conditions)]
}
