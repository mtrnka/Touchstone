# touchstone development version

- Use `reportCrosslinkResults()` to share polishing and ion annotations across
  reporting levels. Optional workers parallelize ion matching and independent
  reports while preserving each level's thresholds and final evidence counts.

- Reuse product-ion matches for repeated ion strings of the same peptide
  length. Reporting recomputes pair counts after filtering without rebuilding
  training weights when Score.Diff is complete.
- Set `workers` in `trainCrosslinkScore()` or `tuneSVM()` to run independent
  fits in parallel from Rscript on Linux or macOS. The default is one.
  Use a fixed seed, allow memory for each worker and limit threaded BLAS
  libraries to one thread per worker.
- Dense binary linear SVMs now predict directly from fitted weights by
  default. Set `fastLinear = FALSE` to reproduce standard prediction,
  including rounding near score ties. Radial prediction is unchanged.

- Reuse group assignments across Score.Diff cutoffs for a given seed and
  report screening progress and elapsed time with `verbose = TRUE`.
- Reduce copying during SVM training, rank residue-pair winners by row index
  and compute target/decoy counts across thresholds in one pass per class.

- Screen training cutoffs through 30 with shared grouped splits and full-input
  URP recovery around the requested FDR. Record fold support, per-split
  and ensemble recovery and ranking in the training object's prefilter component.
  Prefer stable cutoffs within 1% of the best ensemble recovery.
- Default to Score.Diff >= 5 for reporting when ion count columns are missing.
  Explicit polishing policies are unchanged.

# touchstone 0.1.1

- Moved `xml2` to Suggests. Only `readParamsFile()` needs it to read XML.
  If unavailable, the helper returns `NA` with an explanatory message.
  Training and classification are unchanged.

# touchstone 0.1.0

Initial stable release of the binary-crosslink MS2 workflow.

- Added reproducible `trainCrosslinkScore()` model selection with conservative
  linear-SVM defaults, grouped cross-validation, training-only Score.Diff
  prefiltering, dataset-complexity feature profiles, and a three-fit selected
  model score ensemble.
- Added explicit training and result objects with candidate audits,
  score-correlation diagnostics, stable threshold estimation, and retained
  access to fitted alternatives.
- Separated reporting-level preparation, statistical classification, and
  optional evidence polishing for CSM, unique-residue-pair, peptide-pair,
  protein-pair, and module-pair results.
- Added transparent product-ion and ladder polishing audits, classifier-aware
  exports, improved FDR plots, structural reporting, xiView/xiNet output,
  ChimeraX pseudobonds, and optional STRING evidence retrieval.
- Expanded regression tests for FDR calculations, pair construction,
  summarization, input-column normalization, model training, cross-fitting,
  plotting, result preparation, and exports.
- Rebuilt the README around a tested end-to-end rabbit ribosome analysis.
