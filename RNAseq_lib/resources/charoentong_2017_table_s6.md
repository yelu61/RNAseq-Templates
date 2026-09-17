# Frozen immune signatures: Charoentong et al. 2017, Table S6

- Article: Charoentong et al., *Cell Reports* 18, 248–262 (2017), DOI [10.1016/j.celrep.2016.12.019](https://doi.org/10.1016/j.celrep.2016.12.019).
- Primary source: [publisher Table S6 workbook](https://ars.els-cdn.com/content/image/1-s2.0-S2211124716317090-mmc3.xlsx), Sheet1, title “Table S6. List of Pancancer immune metagenes.”
- Retrieved: 2026-09-17.
- Source workbook SHA256: `c4668ba0eafdbc88853e2f486a5278330cb3175ce4d44753f331a01b744db0c7`.
- Source workbook MD5: `8d2a95c9893f3fb96bfa1c39384dbee9`.
- Frozen TSV SHA256: `122b0ad78857368bae0692a09d5b333621f3db98a00d87e02779c4ef1ca2fe58`.
- Frozen TSV MD5: `530bb02814f4d5ba16f944d024072437`.

The TSV preserves all 782 original gene entries and assignments across 28 immune cell types. The first two workbook rows (title/blank) are omitted; the three column headings become `gene_symbol`, `cell_type`, `immunity`. No genes are added, removed, replaced with modern aliases, or reassigned. The loader only normalizes cell-label whitespace, the original `memeory` spelling, and the two NK label forms for compatibility with existing filenames.

This resource replaces the earlier built-in marker panels, which were not identical to the cited Table S6. Scores produced using those panels require explicit reference identification; changing to the original signature is a change of analysis reference and requires recomputing dependent ssGSEA scores and comparisons. Other deconvolution methods and DESeq2 statistics do not depend on this resource.

Using these signatures with the GSVA ssGSEA implementation is a signature-based exploratory scoring workflow. It does not claim to reproduce every preprocessing, significance test, or biological performance result of the original study. Input gene coverage is reported separately.
