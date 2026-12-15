# gpmapr (development version)

* `trait_correspondence()` and `relink()` warn when two traits share fewer
  than `min_shared_loci` high-confidence loci: their program pairs cannot be
  checked at shared SNPs, so none can be high tier, and few or no links say
  there is little to compare them on, not that they are unrelated.
  `trait_pairs` gains `n_hc_loci_shared`, `frac_loci_shared` and
  `low_overlap`; `print()` marks the pair `[LOW OVERLAP]`, and the
  correspondence report adds a caveat under "Traits compared" and a
  `low_overlap` column in the tier table.
* Two uploaded GWASes compared with each other now have their shared loci
  matched from GPMap's own coloc records first (each upload's rows for the
  other, by study extraction), as an upload and an existing trait already
  were, and by variant and LD only for the rest. GPMap keeps these records in
  both directions since genotype-phenotype-api #115, so the match no longer
  depends on upload order.
* Reports (`create_report()`): tables have cell padding and row rules, so rows
  no longer run together. In a decomposition, the category, tissue and
  pathway enrichment figures are drawn only when two or more programs have
  something to show. A program with no tissue hit lists its leading tissues
  (positive enrichment, nominal p < 0.05, up to three, marked "n.s.") on its
  card, and the tissue figure draws them as hollow points
  (`plot_program_enrichment(p_suggestive = )`). In a correspondence, the
  single-trait matches move under Links ("Links involving single-trait
  programs") with a note on how to read them, and with `include_traits = TRUE`
  each trait's decomposition sits in a collapsed block under "Traits", titled
  by the trait.
* `module_rg()` no longer describes or treats GPMap upload results as being on
  a different allele from GPMap's own traits: GPMap now reports upload
  associations on the same allele as the rest of the map
  (genotype-phenotype-map #181). For a pair with an upload, both effects are
  still read from one upload's coloc table, now because there they sit at the
  same variant; a pair of uploads is read from either upload's table, as
  GPMap compares uploads in both directions (genotype-phenotype-api #115).
* New `decompose_trait()` decomposes a trait's SNPs into overlapping
  biological programs from one call (proxy and duplicate trait removal, EBMF
  fit, confidence tiers and annotation), and `trait_correspondence()` links
  the programs of two or more traits (link tiers, direction, families and
  family enrichment). Both return objects with `print()`, `summary()` and
  `plot()` methods, accessors (`programs()`, `links()`, `families()`,
  `family_loci()`, `annotation()`, `excluded()`) and `program_cards()`;
  `relink()` re-tiers a correspondence at other cutoffs without rescoring.
* The target trait's own row is no longer in the EBMF fit. After orientation
  it is positive at every SNP, so it said nothing about which SNPs belong
  together and pulled the fit towards a global factor (its loading on the
  kept programs was about 0.001). `ebmf_input` is now `x_star` without the
  target row, and the stability refits use it. Programs are oriented so their
  trait loadings agree with the background traits' average oriented z-scores
  at their SNPs (previously the sign of the target's near-zero `L_pm`
  loading). Saved decompositions keep their old fits until refitted.
* `trait_correspondence()` reports two more tests beside the link tiers,
  which never change a tier: `p_phi` / `q_phi`, a permutation test of the
  profile congruence, and a summary-statistic lookup of each program's SNPs in
  the other uploaded GWASes (`lookup_ab_*`, `lookup_ba_*`, and `x$lookup`).
  `links()` and the correspondence report show both.
* The default `phi_high` is now 0.80 (was 0.85, Tucker's "fair similarity"),
  calibrated on replications of the same trait and simulations at the scale
  of uploaded GWAS (supplementary notes in `article/`). `phi_low` stays 0.70.
* New `single_trait_support()` tests whether a single_trait program's
  dominant trait colocalizes with the anchor at more loci than its
  genome-wide number of coloc groups predicts. `decompose_trait()` labels
  every single_trait program `enriched`, `not_enriched` or `untested`
  (`single_trait_support` in `programs()`); the tier is unchanged and the
  reports list the label. `decompose_trait()` gains `coloc_counts`.
* `trait_correspondence()` also scores the single_trait programs against the
  other traits' programs (`single_trait = TRUE`), as a check to use with
  caution: `x$single_trait_pairs` has the same measures and tier rule, BH
  over these pairs alone (loci compared unsigned), the lookup of their SNPs,
  an exact test of the loci both programs claim (`overlap_q`), and the
  `evidence` beyond the profile (`"loci agree"`, `"shared loci"`, `"lookup"`,
  `"loci disagree"`, `"profile only"`). A pair is a caution link when the tier
  rule would link it or when its programs share claimed loci beyond chance.
  Programs carried by another anchor, which phi cannot match, are listed with
  their evidence in `x$single_trait_coanchor`. None of it changes a tier, link
  or family; `links(x, single_trait = TRUE)` lists the caution links and the
  correspondence report has tables of both.
  New `add_single_trait_pairs()` adds them to a saved result without
  rescoring anything else, and `compare_program_pairs_loadings()` gains
  `bridges` (reuse) and `focus_programs` (score only pairs with these
  programs).
* `get_gwas(include_summary_stats = TRUE)` works again: the API now serves the
  summary statistics file itself rather than a link to it. The file is
  downloaded once per session.
* New `create_report()` writes a self-contained HTML report of either result.
* New `gpmap_settings()` holds every analysis setting in one list.
* New `anchor_proxies()` lists an anchor trait's proxy traits from GPMap's
  duplicate and proxy groups; `decompose_trait()` removes them by default.
* New plots: `plot_programs()`, `plot_program_profile()`,
  `plot_similarity_heatmap()`, `plot_program_enrichment()`, `plot_families()`,
  `plot_phi()`, `plot_link()` and `plot_family_loci()`. ggplot2 is now
  imported.

# gpmapr 1.0.0

First CRAN release. Requires version 1.1.0 of the GPMap API.

* An R client for the 'OpenGWAS' Genotype-Phenotype Map API
  (<https://gpmap.opengwas.io>): look up traits, genes, variants and regions
  with their colocalization groups, rare-variant results and associations;
  search the map with `search_gpmap()`; fetch LD proxies, pleiotropy summaries
  and duplicate traits; upload, fetch and delete your own GWAS.
* Requests that hit the API rate limit (HTTP 429) are retried with exponential
  backoff.
* The API version is checked on the first request of a session rather than
  when the package loads, so `library(gpmapr)` needs no network access. If the
  installed gpmapr does not support the API version, the first request stops
  with instructions to update the package.
* API errors and connection failures now give an informative error message.
* New `gpmap_available()` reports whether the API can be reached.
* `search_gpmap()` for a variant now reports a per-row number of colocalizing
  studies and rare results (previously every row showed the first row's
  counts), and gains an `rsq` column with each proxy's r-squared with the
  searched variant. Variant searches no longer download the full list of
  traits and genes.
* Breaking: GWAS upload results (`get_gwas()`, and `trait()` / `traits()` with
  a GUID) have the same tables and column names as other results.
  * One `study_extractions` table holds the upload's study extractions and the
    existing ones it colocalizes with; `upload_study_extractions` is gone.
  * Rows of `study_extractions` and `coloc_groups` have a `source` column
    ("upload" or "existing") and a `gwas_upload_id` (the upload the row comes
    from; `NA` for existing rows). Upload and existing study extractions have
    separate ids, so identify one by `source` and its id together. The
    upload's own rows are `source == "upload" & gwas_upload_id == result$trait$id`.
  * Coloc groups use `study_extraction_id` for both sides, and coloc pairs use
    `study_extraction_a_id` / `study_extraction_b_id` with `source_a` /
    `source_b`, replacing the `upload_*` / `existing_*` id columns.
  * Upload rows are named after their upload (`trait_name`), have `data_type`
    "Phenotype" and no `trait_id` or `study_id`.
* New `compare_upload()` lines up a GWAS upload with another trait (or a
  compared upload): each one's effect in every coloc group they share, and the
  coloc pairs between them.
* Coloc pairs from `gene()`, `genes()`, `variant()` and `get_gwas()` include the
  trait name, data type, tissue and gene of both sides (`trait_name_a`,
  `trait_name_b`, ...), so they no longer need joining to `study_extractions`.
* Breaking: `trait` is now `pipeline_id` (the GPMap pipeline's id for the
  trait, such as its OpenGWAS dataset id) and `category` is now
  `variable_type` (continuous or categorical), in `all_traits()`, `trait()`,
  `traits()` and GWAS uploads.
* Breaking: `$associations` is no longer returned. With
  `include_associations = TRUE`, each study's association at its variant
  (`beta`, `se`, `p`, `eaf`, `imputed`) is added to `coloc_groups`,
  `rare_results` and `study_extractions`. `get_gwas()` now adds them too, as
  `trait(<guid>)` already did, and so does `traits()` for GUIDs.
* Associations of variants a study did not report are placeholders in the
  GPMap (beta 0, se 1, p 1); they are now returned with `beta`, `se`, `p` and
  `eaf` set to `NA`.
* `upload_gwas()` takes `variable_type` in place of `category`, which still
  works but is deprecated.
* `traits()` no longer errors when given a GWAS upload GUID alongside trait ids.
* `ld_proxies()` and `ld_matrix()` gain an `rsq` column. `ld_matrix()` returns
  an empty table when none of the variants are a lead variant and its proxy.
* `genes()` and `traits()` drop empty elements, as `gene()` and `trait()` do,
  and `genes()` no longer returns `tissues`.
* `region()`, `gene()`, `trait()`, `variant()` and their plural forms no longer
  error with `include_associations = TRUE` when the API returns no
  associations.
