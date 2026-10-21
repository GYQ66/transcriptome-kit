[简体中文](pitfalls.md) | [English](pitfalls.en.md)

# Microarray troubleshooting

## Environment and file acquisition

Use `run_geo.sh` for R discovery and Windows path, COMSPEC, locale and temporary-directory handling. R's temp directory is fixed at startup, so an unsuitable path must be corrected before launching R. A fallback C locale can break non-ASCII paths even when files exist. Explicitly inspect errors and nonzero exits; historical post-write crashes are not proof that a new run succeeded.

Prefer supplied local files. Download timeouts and length mismatches require integrity checks; an incomplete archive is not a valid matrix. GEO platforms may be separate from a series directory, and one series may have multiple GPLs. Verify the selected platform and actual contents rather than trusting a filename.

## Parsing and annotation

GEO quoted headers and values need correct quote handling. Some gzip/encoding combinations can stop reading early; check dimensions and end markers. Local parsing avoids expensive remote platform retrieval when data are already available. GEOquery GPL metadata APIs can change; do not assume `slot(GPL, "accession")` exists.

`Gene Symbol` is not universal: Affymetrix ST annotations may use `gene_assignment`. Empty split values can create NA IDs; test empty/blank mappings explicitly. When collapsing duplicate probes, synchronize IDs and matrix dimensions. Gene symbol `NA` can be mistaken for missing data by generic CSV readers; preserve intended identifiers.

## Expression and differential testing

Automatic log-scale detection is a heuristic. Confirm preprocessing provenance; do not log-transform twice. Duplicate aggregation by largest row mean differs from elementwise maxima. Quantile normalization, cyclic loess and no normalization make different assumptions.

Group alignment is a primary failure point. Verify exact sample IDs, included levels, sample counts, pairing and contrast sign. `make.names` changes spaces/hyphens to legal design names; validate contrasts after that change. `P.Value` and `adj.P.Val` are different quantities. `topTable` ordering does not define the original matrix order.

## Figures and merging

Open a graphics device explicitly for pheatmap and close it after drawing. Row scaling fails for zero standard deviation. Many columns require larger figures or hidden sample labels. Use supported fonts and ASCII figure text with the current PDF workflow.

For merging, inspect input scale, overlap and duplicate sample IDs. Partial PCA can save time compared with full `prcomp`, but RSpectra may drop dimension names; restore and verify them. ComBat preservation uses an intercept-containing group model. A batch perfectly confounded with group cannot be repaired by a cosmetic setting. Retain clinical/sample reports and confirm groups before differential analysis. See [batch correction](merge-batch-correction.en.md).
