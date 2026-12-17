# Journal-style Figure Guide

The pipeline exports each figure as:

- PNG: 600 dpi
- PDF: vector output

General formatting:

- compact single-figure dimensions
- sans-serif fonts
- 7–9 pt labels/ticks suitable for manuscript resizing
- top/right axes removed where appropriate
- no seaborn dependency
- separate confusion-matrix figures for LR, SVM, and RF

Suggested manuscript use:

- Main ML figure: Fig02 + Fig04 + one relevant confusion matrix or Fig05.
- Supplementary: PCA, all three confusion matrices, permutation test, pre-pathway shortlist.

Do not interpret the visual ranking alone as biological validation.
