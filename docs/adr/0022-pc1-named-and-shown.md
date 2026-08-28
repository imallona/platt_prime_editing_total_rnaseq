# ADR 0022: the PC1 score named as such, and shown

Status: accepted
Date: 2026-08-28

## Context

ADR 0020 added a third figure that removes one axis from both sides of the screen against bulk comparison, and called that axis severity, on the strength of a sign flip and no measurement.

Two things are true of it. Its loadings are signed: the mitochondrial, heat shock, stress and cell cycle programs load positive and the lipid, mesenchymal and stem programs negative, so in the program space it is a contrast between two ends and not a sum of absolute movement. And its scores rank the edits by how much they moved, at Spearman rho 0.88 against the mean absolute program effect, 0.71 against the edgeR gene count at FDR 0.05, and 0.65 against the significant splicing event count, over the 16 edits. G241ter, K700E and A1076V are at the top with 4609, 4642 and 1685 genes called; P363P, I641I and G915R are at the bottom with 0, 60 and 192.

So severity was the wrong kind of name rather than a baseless one. It asserted an interpretation where nothing had been measured, and it was the only thing the reader was given.

The component was reported as one number in a sentence. Nothing showed how much of the matrix it holds, whether the next component is separable from it, or where the edits sit.

## Decision

`pc1_score` in the code and "PC1 score" on the component axes. Where the third figure names what is being removed, call it the edit's overall bulk response, which is what the three correlations above say it ranks. The report carries the first of them inline; the other two are here, since reading them needs the edgeR and rMATS tables the report does not take.

Add the scree and the PC1 against PC2 scatter as one two panel figure, and the loadings as a table. The sign flip stays, since it keeps the axis pointing the same way between runs, and the loadings table is what keeps the contrast visible behind the name.

State that a program clearing the gene set null of ADR 0020 has not been shown to be program specific. A random gene set is scored over the same edits in the same order, so it inherits whatever ordering they carry and cannot answer that question. The partial correlation is what asks it.

## Consequences

The matrix is 16 edits by 15 programs, so the components are fitted with as many dimensions as observations. PC1 holds 42 percent, PC2 and PC3 are 2.4 and 2.2 in eigenvalue and are not separable, so PC2 is not read on its own.

Two figures where ADR 0020 cut to three. The report is a diagnostic and the component was already load bearing in it, so it is shown rather than asserted.
