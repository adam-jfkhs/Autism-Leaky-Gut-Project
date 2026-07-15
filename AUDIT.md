# Code Audit — `claude/autism-gut-permeability-Zudrf`

Audit of the autism/gut-microbiome research framework (~1,575 lines of Python:
`data_acquisition.py`, `analysis.py`, `visualization.py`, `utils.py`).

The code compiles cleanly and the architecture is sound — clean separation of
acquisition/analysis/visualization/utils, and sensible statistical choices
(Mann-Whitney U, Benjamini-Hochberg FDR, PERMANOVA, persistent homology).
The findings below are ordered by severity.

## Correctness bugs

### 1. Genus substring matching produces false taxonomic matches
`utils.py:156`, `analysis.py:141,188`, `visualization.py:224`

Taxa are matched with `genus.lower() in col.lower()`. Because `"bacillus"` is a
substring of `"lactobacillus"`, every *Lactobacillus* column is silently tagged
as a *Bacillus* dopamine producer. This corrupts `differential_abundance`
neurotransmitter roles, `neurotransmitter_producer_summary`,
`get_neurotransmitter_taxa`, and network node coloring — i.e. the project's
central result.

**Fix:** match on the genus token (split the taxonomy string on `;`/`__` and
compare the genus field exactly, or use word-boundary matching).

### 2. `filter_low_abundance` applies a relative-abundance threshold to raw counts
`utils.py:114-125`

The docstring says "mean relative abundance below threshold," but
`mean_abund = otu_table.mean(axis=0)` is computed on the raw (unnormalized)
input, then compared to `min_mean_abundance=1e-4`. On raw count tables this
threshold never fires.

**Fix:** convert to relative abundance before computing the mean, or document
that the input must already be normalized.

### 3. GEO supplementary-file path is wrong for non-6-digit accessions
`data_acquisition.py:166`

`gse_prefix = gse_accession[:6] + "nnn"` only yields the correct GEO directory
for 9-character accessions (6-digit GSE numbers). For `GSE12345` it produces
`GSE123nnn` instead of `GSE12nnn`, causing 404s.

**Fix:** the GEO convention is "replace the last three characters with nnn":
`gse_accession[:-3] + "nnn"`.

### 4. Unguarded `mannwhitneyu` calls can crash the pipeline
`analysis.py:87,200`

`differential_abundance` wraps `mannwhitneyu` in `try/except ValueError`, but
`compare_alpha_diversity` (line 87) and `neurotransmitter_producer_summary`
(line 200) do not. SciPy raises `ValueError` when all values are identical —
easily triggered by a neurotransmitter category whose matched taxa are all zero
across samples — aborting the whole run.

**Fix:** wrap these calls the same way `differential_abundance` does.

## Usability / consistency issues

### 5. README run command doesn't work with the code
`README.md:119` vs `analysis.py:463`

The docs say `python src/analysis.py --input data/ ...`, but `--input` is passed
straight to `load_otu_table` → `pd.read_csv`, which expects a file, not a
directory. `--metadata` is also required but absent from the README example.

**Fix:** either resolve a directory to the OTU/metadata files in the CLI, or
show real file paths (and `--metadata`) in the README.

### 6. `plot_volcano` hard-depends on a `q_value` column
`visualization.py:100`

`differential_abundance` only adds `q_value` when at least one p-value is
non-NaN. On degenerate inputs the column is absent and the volcano plot raises
`KeyError`.

**Fix:** guard with a fallback to `p_value`, mirroring `run_pipeline`.

## Minor / low-risk

- **Non-reproducible PERMANOVA** (`analysis.py:276`): uses `np.random.permutation`
  without a seed, so p-values vary run-to-run. Accept a `random_state`.
- **PERMANOVA is O(n²) per permutation × 999** (`analysis.py:257-266`): fine for
  tens of samples, slow at hundreds. Vectorizing the within-group SS would help.
- **Unused `import networkx as nx`** in `build_cooccurrence_network`
  (`analysis.py:310`).
- **Seaborn `palette=` without `hue=`** (`visualization.py:76-79`) is deprecated
  in seaborn ≥0.14; pass `hue="group", legend=False`.
- **`notebooks/` referenced in README but absent** from the tree.
- **Data-integrity note**: `ASD_ASSOCIATED_TAXA` lists `Lactobacillus` as both
  increased-in-ASD and (in `NEUROTRANSMITTER_PRODUCERS`) a GABA producer; worth
  a comment, since combined with bug #1 it compounds misattribution.

## Bottom line

Structurally solid and readable, but findings **#1 and #2 undermine the core
scientific output** (wrong taxon groupings and an ineffective abundance filter),
and **#3 breaks data downloads** for most real accessions. Treat #1–#4 as
must-fix before running any analysis.
