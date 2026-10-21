[简体中文](msigdb-collections.md) | [English](msigdb-collections.en.md)

# Bundled MSigDB data and identifiers

The recorded human symbols bundle is MSigDB v2026.1.Hs: H plus C1–C9 `.all` GMT files, 35,361 sets, 43,633 unique genes and 4,113,934 gene entries (about 29 MB). These are bundle metadata, not a claim about future upstream releases.

Collection and source aliases can restrict queries, including H/C2, PATHWAY, GOBP and individual curated resources. Inspect `list` and command help for the actual loaded data. Keep primary versus duplicate set versions distinct; `--keep-dups` requests alternate versions rather than silently merging their memberships.

Do not invent set IDs from a familiar pathway name. Classic KEGG names may be absent from the current bundle, and `REACTOME_GLYCOLYSIS` is not guaranteed to be an available ID. Search by meaningful keywords, inspect returned exact IDs and verify membership before exporting. Related Hallmark, REACTOME, WikiPathways or GO sets can answer different biological questions; report their source instead of presenting them as identical replacements.

GMT rows are tab-delimited: set ID, description/source, then gene symbols. Preserve identifiers, whitespace separation and source descriptions. A file with only a familiar filename is not proof of valid GMT content. When adding/updating data, record the release, collection, identifier namespace and upstream terms; inspect counts and rebuild the index. Fingerprint changes trigger automatic rebuilding; `build` explicitly rebuilds.

The default index is generated in the data directory; a read-only location uses a user cache fallback. `--data-dir`/`MSIGDB_DIR` select another collection and `--db`/`MSIGDB_INDEX` select its index. CSV/GMT exports preserve gene/set identifiers across UI languages. See [selection guide](collection-selection-guide.en.md) before broad searches.
