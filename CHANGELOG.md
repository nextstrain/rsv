# CHANGELOG

We use this CHANGELOG to document breaking changes, new features, bug fixes, and config value changes that may affect both the usage of the workflows and the outputs of the workflows.

## 2026

* 19 December 2026: phylogenetic - the G, F and F-antibody-escape builds now run with a fixed clock rate instead of estimating one, set by the new `config.refine.clock_rates` (per build and subtype, in substitutions per site per year). These builds have too little temporal signal to estimate a rate at the 3y and 6y resolutions: their root-to-tip regressions reached R² of only 0.01-0.55 and returned rates up to an order of magnitude below the all-time estimates. Each build now uses the rate its own all-time build inferred, rounded to two significant digits; both F builds share the mean of their two all-time rates. The genome builds have no entry and keep estimating their rate.

* 1 December 2026: phylogenetic - the timetree and ancestral reconstruction now use TreeTime 1 (`treetime1 timetree` and `treetime1 ancestral`, the Rust port of TreeTime) instead of `augur refine` and `augur ancestral`. `treetime1` must be on the `PATH`. **This is a breaking change**.
    * `config.refine.date_inference` is replaced by `config.refine.confidence` (estimate 90% intervals of node dates; default `false`).
    * `config.ancestral.inference` is replaced by `config.ancestral.method` (`marginal` or `parsimony`; default `marginal`).
    * `refine` writes the fitted substitution model (`--output-model`), and `ancestral` reuses it (`--model-file`) instead of fitting its own.
    * Mutations are reported relative to the Nextclade dataset reference by `scripts/set_root_to_reference.py`, since TreeTime reports them relative to the inferred root.
    * The reference sequence is removed from the realigned G and F alignments, which `augur refine` previously pruned from the tree.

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
