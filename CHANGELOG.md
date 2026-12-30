# CHANGELOG

We use this CHANGELOG to document breaking changes, new features, bug fixes, and config value changes that may affect both the usage of the workflows and the outputs of the workflows.

## 2027

* TBD: phylogenetic - sequences are now aligned before subsampling, so `subsample`/`custom_subsample` can use [proximal sampling](https://docs.nextstrain.org/en/latest/guides/bioinformatics/proximal-subsampling.html). **This is a breaking change**.
    * The new `filter`/`custom_filter` config section holds the initial filtering applied to all sequences before alignment. It replaces the top-level `exclude` config and the per-sample `exclude`, `exclude_where` and `min_date` entries previously repeated throughout the default subsampling config.
    * `filter_for_f_antibody_escape.min_length` and `.min_coverage` are now single values instead of per-build maps. Some filters were redundant with the new `filter` defaults and have been removed.
    * MAFFT is now only run for `genome` and `G` builds; other gene builds use Nextclade alignment trimmed to CDS.

## 2026

* 1 December 2026: phylogenetic - reference sequences and genome annotations are now sourced from the latest Nextclade datasets (new config `nextclade_dataset`) instead of `config/{a,b}reference.{gbk,fasta}`, which have been removed. Amino acid sequences and mutations are now reconstructed by `augur ancestral` from Nextclade translations; `augur translate` is no longer run. Requires a version of Augur supporting `--nextclade-dataset`. **This is a breaking change**.
    * `config.cds` now lists the CDSs to translate and reconstruct for each build. Genome builds include all CDSs. The new `config.cds_distance_map` sets the CDS used for distance maps.
    * Single-gene builds use a dataset derived from the Nextclade dataset restricted to the CDS region.
    * Node data previously split between `nt_muts.json` and `aa_muts.json` is now in `muts.json`.
    * M2-2 numbering follows the Nextclade annotation (starting at 8199 in RSV-A), shifting RSV-A M2-2 positions by 2 compared to before.

* 15 October 2026: phylogenetic - support use of cached remote inputs
    * See https://github.com/nextstrain/shared/pull/87 for more details.
* 5 October 2026: The `filter` section in phylogenetic workflow configuration has been replaced by `subsample`/`custom_subsample` for subsampling, and `filter_for_f_antibody_escape` for initial quality filtering. **This is a breaking change**.
    * NOTE: The workflow does not yet support proximal samples.
* 11 August 2026: Phylogenetic workflow configuration is now validated against a strict schema. The workflow will error if your configuration has extraneous entries that were previously ignored.
