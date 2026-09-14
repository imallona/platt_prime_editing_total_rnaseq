# ADR 0022: PC1 score

Status: accepted
Date: 2026-08-28

## Context

ADR 0020 added a third figure that removes one axis from both sides of the screen against bulk comparison, and called that axis severity, on a sign flip and no measurement. Its loadings are signed: the mitochondrial, heat shock, stress and cell cycle programs load positive and the lipid, mesenchymal and stem programs negative, so in the program space it is a contrast between two ends. Its scores rank the edits by how much they moved, at Spearman rho 0.88 against the mean absolute program effect, 0.71 against the edgeR gene count at FDR 0.05, and 0.65 against the significant splicing event count, over the 16 edits: G241ter, K700E and A1076V at the top with 4609, 4642 and 1685 genes called, P363P, I641I and G915R at the bottom with 0, 60 and 192. The component was reported as one number in a sentence.

## Decision

`pc1_score` in the code and "PC1 score" on the component axes. Where the third figure names what is removed, call it the edit's overall bulk response; the report carries the first correlation inline, and the other two are here, since reading them needs the edgeR and rMATS tables the report does not take.

Add the scree and the PC1 against PC2 scatter as one two panel figure, and the loadings as a table. The sign flip stays, so the axis points the same way between runs.

State that a program clearing the gene set null of ADR 0020 has not been shown to be program specific: a random gene set is scored over the same edits in the same order, so it inherits whatever ordering they carry. The partial correlation asks that question.

## Consequences

The matrix is 16 edits by 15 programs, so the components are fitted with as many dimensions as observations. PC1 holds 42 percent, PC2 and PC3 are 2.4 and 2.2 in eigenvalue and are not separable, so PC2 is not read on its own.

Two figures where ADR 0020 cut to three.
