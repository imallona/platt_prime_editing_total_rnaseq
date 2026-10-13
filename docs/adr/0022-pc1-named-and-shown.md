# ADR 0022: PC1 score

Status: accepted
Date: 2026-08-28

## Context

The third figure of ADR 0020 removes one axis from both sides of the screen against bulk comparison. ADR 0020 called it severity, on a sign flip and no measurement, and reported it as one number.

- Loadings are signed: the mitochondrial, heat shock, stress and cell cycle programs are positive, the lipid, mesenchymal and stem programs negative.
- Scores rank the 16 edits by size of response: Spearman rho 0.88 against the mean absolute program effect, 0.71 against the edgeR gene count at FDR 0.05, and 0.65 against the significant splicing event count.
- Top: G241ter, K700E and A1076V with 4609, 4642 and 1685 genes called. Bottom: P363P, I641I and G915R with 0, 60 and 192.

## Decision

- `pc1_score` in the code, "PC1 score" on the component axes, and "the edit's overall bulk response" where the third figure names what is removed.
- The report has the first correlation inline. The other two need the edgeR and rMATS tables and are recorded here only.
- The scree and the PC1 against PC2 scatter are one two panel figure. The loadings are a table.
- The sign flip stays, so the axis has the same direction between runs.
- The report states that a program above the gene set null of ADR 0020 has not been shown to be program specific: a random gene set is scored over the same edits in the same order. The partial correlation tests specificity.

## Consequences

- The matrix is 16 edits by 15 programs. PC1 has 42 percent. PC2 and PC3 have eigenvalues 2.4 and 2.2 and are not separable, so PC2 is not read alone.
- Two figures where ADR 0020 cut to three.
