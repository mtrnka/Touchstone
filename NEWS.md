# touchstone 0.2.1

- Use `assignProteinIDs()` to inspect or refresh `ProteinID.1` and
  `ProteinID.2`. Import assigns these IDs before classification. The
  original accession and protein name columns are preserved.
- Determine intra- and interprotein links by parent accession. Proteins
  with identical descriptions and different accessions are now distinct.
  A target linked to its own decoy is classified as `intraProtein`.
- Use paired Search Compare `Decoy Acc #` fields to distinguish randomized
  sequences in protein and residue pairs. Older exports still use the
  protein name for decoy protein pairs and the raw marker for residues
  when a decoy accession is unavailable.
- Reimport Search Compare exports and retrain to apply the fix to existing
  analyses. Link classes and support counts can change fitted scores and
  reported results.

# touchstone 0.2.0

- Use `reportCrosslinkResults()` to share polishing and ion annotations across
  reporting levels. Workers parallelize ion matching and independent
  reports while preserving each level's thresholds and final evidence counts.

- Reuse product-ion matches for repeated ion strings of the same peptide
  length. Reporting recomputes pair counts after filtering without rebuilding
  training weights when Score.Diff is complete.
- Training, cost tuning and multi-level reporting default to four workers
  in Rscript on Linux and macOS, capped by SGE slots or Slurm CPUs per task.
  Interactive sessions, Windows and unseeded training default to one worker.
  Set `workers = 1` to run serially. Use one BLAS thread per worker.
- Dense binary linear SVMs now predict directly from fitted weights by
  default. Set `fastLinear = FALSE` to reproduce standard prediction,
  including rounding near score ties. Radial prediction is unchanged.

- Reuse group assignments across Score.Diff cutoffs for a given seed and
  report screening progress and elapsed time with `verbose = TRUE`.
- Reduce copying during SVM training, rank residue-pair winners by row index
  and compute target/decoy counts across thresholds in one pass per class.

- Screen Score.Diff training cutoffs through 30 with shared grouped splits.
  Measure full-input URP recovery on a weighted grid centered at the
  requested FDR, spanning one third to three times that rate within (0, 1).
  Record fold support, recovery for each split and ensemble, and rankings
  in the training object's prefilter component.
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
