# GLOWr 0.4.1

This version corrects `compute_pcs_gds()` and repairs the automated check on Ubuntu. No
other function changes, and all other results are those of 0.4.0.

- **Principal components from annotated GDS files.** `compute_pcs_gds()` stopped with the
  message `length(val) > 0L is not TRUE` when it read two or more GDS files that
  `annotate_gds_favor()` had annotated. The function first merges the files of the
  chromosomes, and `SeqArray::seqMerge()` cannot merge the folder that holds the
  annotations. The function now merges the genotypes only, which is all that the principal
  components need. Annotated files give the same principal components as the same files
  without annotations. Results for files that worked before are unchanged.
- **Who is affected.** All earlier versions have this error. In GLOWanalyses it stops the
  part `compute_pcs` of the step `data_prep`, because the default `pc_source: favor` reads
  the annotated files. If you cannot update GLOWr, set `pc_source: gds`, which reads the
  files without annotations.
- **The check installs the suggested packages from the current Bioconductor release.**
  The public check of 0.4.0 passed on macOS and on Windows. On Ubuntu it stopped while
  the suggested packages were installed, before `R CMD check` started. The installer took
  Bioconductor 3.23, the first of the two releases for R 4.6, and built BiocParallel
  1.46.0 from source. That version does not compile against BH 1.93.0, the Boost headers
  that CRAN has carried since December 2026. The check now asks BiocManager for the current
  release for the running version of R, which is 3.24 for R 4.6 and holds BiocParallel
  1.48.1, and installs from that release on all three systems.
- **If BiocParallel does not compile on your machine.** The error is in the file
  `ipcmutex.cpp` and appears when Bioconductor packages are built from source on Linux.
  `BiocManager::install()` uses the current release and is not affected. With R 4.6.2,
  the `pak` installer (0.11.2) takes 3.23 unless the environment variable
  `R_BIOC_VERSION` is set to `3.24`.

# GLOWr 0.4.0

GLOWr now requires GFisher 0.4.0 or later. `DESCRIPTION` states R 4.3.0 or
later, which GFisher already required. An analysis run with the same
arguments as in 0.3.8 can retain different variants, select a different
effect-size model, and return different p-values. To reproduce an earlier
analysis, keep the original package versions, settings, and fitted models.

## Which variants enter a region test?

- The default `ld_threshold` changed from 0.9 to 1 in `filter_variants_ld()`,
  `prepare_glow_input()`, and `glow_region_test()`. This skips pairwise
  pruning by absolute genotype correlation. The separate check for linear
  dependence remains on. To restore the previous pruning rule, set
  `ld_threshold = 0.9` and `remove_lindep = TRUE`.
- To keep all variable columns at this step, set `ld_threshold = 1` and
  `remove_lindep = FALSE`. Constant columns are excluded even for a single
  variant. The defaults for collapsing rare variants are unchanged. Variants
  with minor allele count below 10 form one unit, with summed dosages and
  mean values of B and PI.

## Training and reusing effect-size models

- New B models select a curve within each method by the smallest leave-one-out
  mean squared error of the predicted effect magnitudes (`"LOOCV_MSE"`).
  For the old criterion, set `selection_criterion = "R2"` in `train_B_model()`,
  `get_B()`, or `get_B_advanced()`, or `criterion = "R2"` in `select_best_model()`.
  `get_B_auto()` uses the new criterion. In `get_B_advanced()`,
  `cross_validation = TRUE` now selects `"LOOCV_MSE"`. To request the old
  cross-validation score, use `cross_validation = FALSE` and
  `selection_criterion = "CV_R2"`.
- With `method = "auto"` or `"both"`, each method uses its own eligible rows.
  Each needs at least three usable observations and a finite selection score.
  A single `training_N` can apply to all variants. If both fits succeed, the
  p-value fit is primary because the two methods measure error on different
  scales. Choosing `"R2"` alone does not restore the old comparison between
  methods. Use `method = "beta"` to require direct coefficients in matching
  trait types and units, or `"pvalue"` to require the p-value fit.
- **Supply the target phenotype scale for p-value fits.** For positive minor
  allele frequencies, `predict_B()` now stops if `target_trait` is missing.
  For `"binary"`, pass the case fraction in the analysis sample as
  `target_case_prop`. For `"continuous"`, pass the sample standard deviation
  of the phenotype as one positive number, using `target_sd` by name.
  In `predict_B()`, `get_B()`, `get_B_auto()` and `get_B_advanced()`,
  the former positional argument still binds to `target_SE`. A non-null
  value produces a deprecation warning. Review these calls before rerunning.
  Neither a vector nor a coefficient standard error is appropriate.
  With `B_model`, pass `target_trait` and the corresponding
  `target_sd` or `target_case_prop` to `prepare_glow_input()`.
  `glow_region_test()` obtains them from the null-model sample.
- **Region tests with a p-value fit change.** Through 0.3.8,
  `prepare_glow_input()` and `glow_region_test()` predicted B from a fitted
  model without the target phenotype scale, so a p-value fit entered the
  tests as the standardized magnitude `h` itself. Both functions now convert
  it to the scale of the analysis phenotype: `h / sqrt(p0 * (1 - p0))` for a
  binary trait with case fraction `p0`, and `h` times the sample standard
  deviation for a continuous trait. The optimal weights depend on the size
  of B, so the set-test and omnibus p-values of a scan change even with the
  same saved model. A direct beta fit is used as it is. It must have been
  trained on the trait type of the analysis. `predict_B()` and
  `glow_region_test()` now stop when the two differ, the latter before it
  reads a region. 0.3.8 did not compare them.
- **Saved models retain their primary method.** The file format remains 1.
  Refit to apply the new selection rules. New fitted `lm` objects from
  `train_B_model()` record `B_method` and `training_trait` as attributes.
  For an older `lm` extracted from a p-value fit, specify
  `method = "pvalue_method"` in `predict_B()`. Automatic prediction treats
  an unmarked `lm` as a direct beta fit.
- `training_summary$n_used` counts rows in the primary fit.
  `get_B_diagnostics()` uses that fit for residual diagnostics.
  `compare_B_models()` ranks curves separately by method using the saved
  criterion by default. The new `LOOCV_MSE` column is `NA` for older fits
  without this score. `is_best` identifies the original selection.
  Custom formulas must predict `Y`, `logY`, or `log(Y)` using only
  `X`, `fX`, `logX`, or `logfX`.
- Smaller changes in training and prediction:
  - A custom curve with `log(Y)` on the left side is now back-transformed
    like the built-in `logY` curves. In 0.3.8 its prediction was read as a
    prediction of `Y`, so predictions from a saved model with such a curve
    change.
  - A row with a missing or nonfinite coefficient, p-value, or sample size
    is left out of the method that needs that value and kept for the other
    method. In 0.3.8 a missing p-value stopped the call.
  - `method = "both"` fits the direct beta method alone, with a message,
    when the p-values or sample sizes are missing or fewer than three rows
    are usable for the p-value fit. In 0.3.8 it stopped.
  - With `selection_criterion = "CV_R2"`, training stops when no candidate
    curve has a finite score. In 0.3.8 it warned and selected by R-squared.
  - A vector `target_case_prop` in `predict_B()` must have the length of
    `target_MAF`. In 0.3.8 it had to match the number of positive
    frequencies.
  - For a p-value given as `training_P_mlog10` above 324, the chi-squared
    statistic is now the exact quantile. In 0.3.8 a leading-term formula
    took over above 324 and was 0.5 percent too large there, so the
    training responses of such variants were slightly too large.

## Omnibus p-values and numerical changes

- The new `omnibus_weights` argument in `GLOW_Omni()`, `GLOW_Omni_byP()`,
  `glow_test()`, and `glow_region_test()` controls the final Cauchy
  combination test (CCT). The default `"equal"` gives each of the usual
  13 set tests and `GLOW_SNV_CCT` a weight of 1/14 when all are defined.
  `"equal_bsf_snv"` gives half to the set tests together and half to
  `GLOW_SNV_CCT`. To give the single-variant
  group one quarter, use `c(GLOW_BSF_Omni = 3, GLOW_SNV_CCT = 1)`.
  Choose weights in advance. A named vector or list assigns zero weight
  to omitted components. Use `resolve_omnibus_weights()` to inspect
  the component names and normalized weights.
- Each GLOW CCT now limits its inputs to at most 0.999, where 0.3.8 used
  0.9. The final test divides the single-variant weight equally among tested
  units and uses their two-sided p-values directly. A collapsed group counts
  once. The individual test p-values are reported as computed. For the same
  inputs and weights, the limit of 0.999 never gives a smaller combined
  p-value than the limit of 0.9, and a combined p-value near a genome-wide
  threshold changes little.
- **Expect more `GLOW_Omni` values near one.** A set-test p-value of the
  hybrid approximation can equal one exactly. With the default weights, one
  such component now brings `GLOW_Omni` to about 0.986 unless the other
  components carry strong evidence. Under the limit of 0.9 the same
  component moved the combination far less. In a gene scan of one
  case-control cohort, 15 percent of the genes had at least one such
  component. The large p-values in a QQ plot of `GLOW_Omni` (the points near
  the origin) and its median-based inflation factor are therefore not
  comparable with those of 0.3.8.
- For one unit, `glow_test()` previously returned the single-variant p-value
  without a limit in every row. Its CCT rows now use the limit. A zero
  p-value with positive weight gives a combined p-value of zero.
- `Optimal_Weights_M()` uses factorized solves. For singular or poorly
  conditioned transformed-score covariances, it uses the resolved
  eigenspace. If the modeled shift is incompatible or the numerical rank
  is zero, GLOWr warns and uses equal weights for that scheme. The default
  still clips negative weights after solving.
- **Inputs that now stop.** For a weight covariance with a condition number
  above 1e10, 0.3.8 warned, replaced the matrix with the nearest positive
  definite one (`Matrix::nearPD()`), and inverted that. 0.4.0 does not
  repair the matrix. `Optimal_Weights_M()` stops when a weight covariance
  has a nonfinite entry, is asymmetric beyond rounding, or has a negative
  eigenvalue beyond 1e-10 of its largest absolute eigenvalue. It also stops
  when the solve for the weights of `GLOW_Burden_APR` leaves a relative
  residual above 1e-9. A Burden test stops when the null variance of its
  contrast is nonfinite or negative beyond rounding. `glow_region_test()`
  then returns `status = "error"` with the message and no p-values, and a
  scan lists the region among its errors without a result row. In a gene
  scan of one case-control cohort, none of the 15,505 genes stopped. None
  of the 496,160 tests of these genes on simulated null phenotypes stopped
  either.
- The built-in SKAT weights use exact quadratic moments. Fisher weights
  use a compiled Hermite recurrence. Both calculations compute small mean
  changes directly to reduce cancellation. The default for SKAT and Fisher
  component p-values remains GFisher's hybrid approximation (`"HYB"`),
  which now handles singular positive semidefinite matrices.
- If a Burden contrast has numerically unresolved variance, a mixed omnibus
  test warns and reports `NA` for that row. The combination requires
  positive weight on at least one remaining test. Otherwise it stops.
  A Burden-only test stops. Inspect `omitted_burden` and `weight_diagnostics`
  when present. The final CCT records `omnibus_weights`,
  `effective_omnibus_weights`, `cct_input_cap`, and any exact zero or one
  among positive-weight inputs in `cct_endpoints`. These fields are in the
  omnibus result, in `glow_test()` under `raw$omni`, and in regional
  `evidence` when `return_evidence = TRUE`.

## Signed scores and the STAAR comparison

- `marginal_scan()` and `glow_drilldown_df()` gain the argument
  `score_output`. Their defaults return the columns of 0.3.8. In the scan
  the default is `"ref"`: the scores count REF copies, the dosage that the
  GDS file stores. In the drill-down the default is `"unit"`: one score for
  each tested unit.
- For diploid biallelic variants, `score_output = "minor"` counts the less
  frequent allele in the analysis sample (REF at a tie). The scan requires
  mean imputation in this mode, and it stops at a record that is not
  biallelic, has an unknown allele, or has no called genotype. Its score
  columns then use the raw minor-allele scale.
- In minor-allele output, both functions append `counted`, `other`,
  `counted_frequency`, `flipped_from_ref`, `z_scale`, and standard and
  saddlepoint-adjusted (SPA) scores and p-values
  with `_raw` and `_cal` suffixes. In `marginal_scan()` a multiplier other
  than 1 requires minor-allele output. `glow_drilldown_df()` adds
  `variant_id` and retains the columns describing test units.
  The appended variant scores are missing for removed variants and
  members of collapsed groups. In the drill-down this option needs regional
  evidence written by GLOWr 0.4.0 or later. Evidence written by an earlier
  version supports `"unit"` only.
- `extract_variant_set()` adds a logical vector, `biallelic`. Regional
  evidence records `z_scale`, `b_method`, `target_trait`, the applicable
  target scale for a fitted model, `ld_threshold`, and `remove_lindep`.
  Its `post_filter` table adds `flipped_from_ref` and `counted_frequency`.
- `glow_region_test()` now applies `z_scale` to embedded STAAR scores as
  well as GLOW scores. Use the default `z_scale = 1` for native STAAR.
  Other multipliers require an unrelated binomial or Gaussian GLM.
  Report those results as score-adjusted STAAR. STAAR still uses ordinary
  scores when GLOW uses SPA. The Burden and SKAT statistics, and every
  statistic of a binomial model, are rescaled exactly. With a Gaussian
  model, the ACAT-V statistic of an individual common variant is rescaled
  up to a relative difference of at most the fraction of the residual
  variance that the variant explains.

# GLOWr 0.3.8

- **`annotate_favor()` writes any one-value column of the FAVOR database.** Up to 0.3.7 the
  FAVOR 2.0 route wrote only the 26 fields of the default set that FAVOR 2.0 carries. A request
  for another column was dropped with the line "not in this database", although the database
  carried it. A name outside the default set is now taken as a column of the database and
  written under that name. In FAVOR 2.0 the name is the full name of a column that holds one
  number, one TRUE or FALSE value or one text per variant, for example `dbnsfp.revel`. In
  FAVOR v1 it is a column of the chunk files, as before. A number is written as a number (a
  double, so an integer beyond 2^53 is rounded), a TRUE or FALSE value as 1 or 0, and text as
  text.
- **What is not written.** A column that holds a list per variant is not written, for example
  the AlphaMissense predictions per transcript, and neither is a date, a time or a binary
  column. The three default fields that are rebuilt from
  lists stay as they are: `genehancer`, `genecode_comprehensive_info` and
  `genecode_comprehensive_exonic_info`. Nine names are reserved, because the annotator uses
  them for its own columns: `position`, `ref_vcf`, `alt_vcf`, `VarInfo`, `match_tier`,
  `favor_key`, `rsid_check`, `variant_id` and `rsID`. Every name that begins with a dot is
  reserved too. In a FAVOR v1 column outside the default set, a date or a time is kept as
  text.
- **The entry `"default"` in `features`.** It stands for the default set, so
  `features = c("default", "dbnsfp.revel")` adds one column to it. A name given twice is
  written once.
- **New `favor_fields()`.** It lists the names a database offers: the default names with the
  columns they are read from, and every other column by its own name. Each name has its type,
  whether `annotate_favor()` writes it (`writable`), and the reason when it does not. With
  `names`, it returns one row per distinct name, so a request can be checked before the
  annotation runs. For a name that is not a column of the database, the reason offers the
  nearest names when there are any. With `chr`, it reads the file of that chromosome. The
  listing and `annotate_favor()` resolve a name by the same rules.
- **A name that is not written is reported with its reason.** A default name that the database
  does not carry stays a message, as before, shown when `verbose` is 1 or more. Any other name
  now raises a warning. The warning says whether the name is not a column of the database, a
  list column, or a reserved name. The call still writes the other annotations.
- **Unchanged:** a request made of default names returns the same table and writes the same
  nodes as 0.3.7. One exception concerns a FAVOR 2.0 file that is not the release's own: a
  default field is now written only when the column it is read from occurs once in the file
  and holds one number, one TRUE or FALSE value or one text per variant. Up to 0.3.7 such a
  field was read from the first of two columns of one name, or from a list or a date column.

# GLOWr 0.3.7

- **`train_PI_models()` reads a folder of control CSV files on Windows.** The loader counted the
  rows of each control file with the shell call `wc -l < file`. R on Windows passes a command
  to no shell, so the redirection failed there and the training stopped before any file was
  read. The public check of 0.3.6 on Windows found it, through the test of `control_format`
  that builds its own control files. The count now uses the shell only on a Unix-alike and
  reads the first column of the file elsewhere, or when the shell gives no count. Results on
  Linux and macOS are unchanged: the same rows are counted and sampled as in 0.3.6.

# GLOWr 0.3.6

- **The help of `compute_pcs_gds()` states the LD-pruning threshold as the code applies it.**
  The argument `ld_threshold` was documented as a threshold on the squared correlation, and
  the progress message printed `LD r2 <`. The function prunes with
  `SNPRelate::snpgdsLDpruning(method = "corr")`, whose threshold is on the absolute genotype
  correlation. The help page and the message now say so: the default 0.2 keeps variants whose
  absolute correlation with the variants already kept is at most 0.2. That corresponds to a
  squared correlation of 0.04, so it is stricter than a threshold of 0.2 on the squared
  correlation. The computation and the default are unchanged, so principal components
  computed with earlier versions stay as they are. A new test builds pairs of variants for
  which the two readings keep different numbers of variants and checks the count.
- **Inclusion and exclusion filters given as text match a numeric column.**
  `prepare_B_training_data()` and `prepare_PI_case_data()` compared the values of
  `filter_include` and `filter_exclude` with a column by R's `%in%`. For a numeric column and
  values given as text, R turns the numbers into text first, so `"100000"` (the number
  prints as `1e+05`), `"1e3"` and `"0.50"` matched no row, without a message. Text values
  for a numeric column are now converted to numbers before the comparison, and a value that
  is not a number stops the call with the column named. Text values for a logical column
  (`"true"`, `"false"`) are converted in the same way, where before they matched no row. A
  column of 64-bit integers (class `integer64`, as `data.table::fread()` reads integers
  beyond 32 bits) gets its text values converted by `bit64::as.integer64()`, digit for
  digit, so an identifier beyond 2^53 matches its own row. A value beyond the range of a
  64-bit integer stops the call, and so does such a column when the package `bit64` is not
  installed. Filters given as numbers, and
  filters on text columns, behave as before. The membership tests of a variant filter's
  annotation clauses (a vector of accepted values, and `annotation_predicate("in")` or
  `"not_in"`) follow the same rules.
- **`train_PI_models()` takes the format of the control files.** The new argument
  `control_format` (`"auto"`, `"csv"` or `"gds"`) is passed to `load_control_annotations()`.
  Before, the training always detected the format, and a control folder that holds both
  CSV and GDS files was read as CSV, also when the evaluation was told to read the GDS
  files. The default `"auto"` keeps the earlier behavior.
- **`prepare_PI_case_data()` no longer lists the option `qc_filters$filter_indels`.** The
  option was documented ("remove insertion/deletion variants") and part of the default list,
  and no code applied it, so `filter_indels = TRUE` returned the indels without a message. The
  option is removed from the help page and the default list. `filter_indels = TRUE` now stops
  with a message that says to remove indels from the input before the call. A `FALSE` or
  absent value behaves as before, so existing calls that do not ask for the filter give the
  same result.

# GLOWr 0.3.5

- **The single-variant Manhattan and QQ plots draw at most one point per grid cell.**
  `plot_manhattan()` and `plot_qq()` drew one vector point per variant, so the PDF of a
  two-chromosome WGS scan was 814 MB and a whole genome would have been several gigabytes
  (reported by Alberto Brusati, Landers lab, UMass Chan Medical School). With `thin = TRUE`
  (the default) the points are mapped to a grid over the plot region whose cell is half the
  marker's drawn diameter (`thin_cells_per_inch`, about 57 cells per inch at `cex = 0.5`), and
  one point per cell is drawn, the highest, with every highlighted variant kept. Two points in
  one cell overlap at the marker's size, so at that scale the picture is the full set's (a
  vector PDF enlarged well beyond it shows the thinning), with tens of thousands of points
  however many variants there are. A point outside a cropped axis range is kept and clipped
  as usual, and a logarithmic axis is mapped as the frame is, so neither hides a visible
  point. The QQ band is
  evaluated at every rank among the 200 smallest p-values and at about 2,000 geometrically
  spaced ranks beyond, with the original `n` in the Beta quantiles, instead of at all `2n`
  vertices. The lambda, the expected quantiles, the axes and the colors come from the complete
  input. `thin = FALSE` restores the previous drawing.
- **`compute_ld_scores()` no longer depends on the segment size, and runs on `n_cores`.** The
  lower bound of a segment's read window, `findInterval(pos[s] - window, pos) + 1L`, excluded a
  neighbor exactly `window` bp below the segment's first variant, while the per-target window
  included it, so a variant that opened a segment could lose one neighbor it kept inside a
  segment (on the example GDS, an LD score of 1.000 or 1.280 for the same variant depending
  on `segment`). Both bounds now use `findInterval(..., left.open = TRUE) + 1L`, the inclusive
  form for integer and fractional windows alike, and a test compares the function with a
  direct computation at windows that hit a boundary exactly. At the default 1 Mb window the
  affected neighbors are those exactly 1,000,000 bp from a segment's first variant, so
  existing LD tables change little, but a table computed with this version is the one to
  use. With `n_cores > 1` the segments are split into contiguous blocks that run in forked
  workers, each on its own GDS handle. The table is identical to the serial one. Each worker
  converts its genotypes to double once and standardizes them in place, so it holds one copy
  of the segment-and-flanks matrix (8 bytes per sample per variant) instead of three.
- **`compute_ld_scores()` no longer assumes that the file's storage order is position order.**
  `seqSetFilter()` selects variants without ordering them, so on a GDS whose variants are not
  stored by position (a VCF converted in another order, a merged file) the dosage columns came
  back in storage order while the core columns and the window bounds were in position order,
  and the scores addressed the wrong genotypes (on a three-variant file, 0.285 where the direct
  computation gives 1.103). The columns are now put in position order after the read; a test
  on a file written out of order compares the function with the direct computation.
- **`estimate_inflation_factor()` excludes the MHC whatever the chromosome labels' form.** The
  exclusion compared the scan's labels with `"6"` literally, so a scan of a GDS labeled
  `chr6` kept the MHC variants in the regression. The comparison ignores a `chr` prefix.
- **`glow_preprocessing_defaults()`** returns the LD-pruning threshold, the MAC collapsing
  threshold and the B/PI aggregation method that `prepare_glow_input()`, `glow_region_test()`,
  `filter_variants_ld()` and `collapse_rare_variants()` use when the caller does not set them
  (0.9 on the absolute correlation, 10, "mean", the methods paper's settings). The values are
  unchanged for GLOWr. GLOWpipeline 0.2.3 and GLOWanalyses 0.3.4 read the same function, so
  the three layers can no longer disagree (the GLOWanalyses base configuration carried 0.95
  and 11).
- **`marginal_scan(use_SPA = TRUE)` runs with an intercept-only null model.** The SPA step
  passed a zero-column covariate matrix to `SPAtest::ScoreTest_SPA()`, which failed with
  "subscript out of bounds"; it now passes `cov = NULL`, as SPAtest documents for that case.
- The comments on SPAtest's `Cutoff = "BE"` call it what SPAtest does, the level-specific
  cutoff based on the Berry-Esseen theorem, not "Bonferroni-equivalent". `DESCRIPTION`
  declares `GFisher (>= 0.3.2)`, the first GFisher whose HYB method weights once.

# GLOWr 0.3.4

- **The optimal weights are computed with an accurate quadrature and a longer Hermite
  expansion.** The moments behind `Optimal_Weights_M()` (the `_N` and `_sparse` schemes of
  `GLOW_Fisher` and `GLOW_SKAT`) are one-dimensional integrals of the transformation
  \eqn{g} against the normal density. Up to 0.3.3 they were computed by `integrate()` at its
  default relative tolerance (\eqn{1.2 \times 10^{-4}}), and Mehler's expansion of the
  covariances stopped at order 8. On the alternative scale the Fisher transform is stretched
  to \eqn{g(\mu + s u)} with \eqn{s} up to 8 or more, its order-2 coefficient grows to
  about 100, and the adaptive rule returned it with an error of \eqn{1.7 \times 10^{-2}}
  while reporting \eqn{10^{-3}}; the covariance of a window with near-duplicate variants
  (condition number near \eqn{10^5}) turned that into weights off by 9 percent of the
  largest weight. Reported by Victoria Pan (WPI, 2026-10-29) with a reproducible script. Now
  every integral uses a composite 10-point Gauss-Legendre rule on \eqn{[-12, 12]} with
  panels of width 0.1, cut where the argument of \eqn{g} is zero (the kink of the two-sided
  transforms), the Hermite functions come from their recurrence to order 64
  (`ORD = 1:64`; `hermite()` accepts any positive order), and each distinct (mean, scale)
  pair is integrated once per call. Against a direct integration of every pairwise
  covariance on a 20-variant window with a near-duplicate pair, the weights of the normal
  approximation now agree to \eqn{3 \times 10^{-4}} (`APR_N`) and \eqn{7 \times 10^{-4}}
  (`BE_N`) of the largest weight, the sparse weights to \eqn{10^{-7}} (`APR_sparse`) and
  \eqn{4 \times 10^{-3}} (`BE_sparse`); the order-8 series with accurate coefficients was
  within \eqn{6 \times 10^{-4}} and \eqn{8 \times 10^{-3}} for the two `_N` schemes
  (`tests/testthat/test-optimal-weights-quadrature.R`, with the reference regenerated by
  `tests/slow/optimal-weights-direct-reference.R`). The sparse covariance keeps the exact
  mixture variance on its diagonal, now by the law of total variance with centered
  variances, and the normal covariance keeps the truncated variance, which measured better
  for its weights. The null covariance cached by `CovMT_mix()` is keyed by its numerical
  inputs (the null coefficients, `M` and the orders), so two closures with the same body
  and different captured values no longer share an entry. The function is also faster:
  0.15 s against 0.39 s for 20 variants, 0.71 s against 2.19 s for 100 and 10.3 s against
  25.0 s for 1,000, on one core. What changes for users: the `_N` and `_sparse` weights of
  `GLOW_Fisher`, and through them its optimal-weight p-values and the omnibus columns;
  `GLOW_SKAT`'s weights change only by numerical error (its expansion is exact at order
  two); the equal-weight tests, Burden and the single-variant scan are unchanged. The
  quadrature is validated for the Fisher and polynomial transforms; a custom `g` with a
  kink away from zero, a cusp, a discontinuity or rapid growth needs its own convergence
  check (see `?Optimal_Weights_M`).

- **`glow_region_test(debug_errors = TRUE)` names the failing call and the stack.** When a
  region's test fails, the `message` of its `status = "error"` result carries, after the
  error's own message, the call that signaled it and the names of the functions from
  `glow_region_test()` down to the signal, so the failure can be located without rerunning
  the region. Off by default; results unchanged. Suggested by Alberto Brusati.

# GLOWr 0.3.3

- **The normal approximation of `Optimal_Weights_M()` (the `wts_BE_N` and `wts_APE_N`
  schemes) is computed on the standardized scale.** Under the alternative the Z-scores are
  approximated by \eqn{\tilde{Z} \sim N(MMU, M + MVM)}, whose covariance has a diagonal above
  one. The moment routines are written for a standard scale: `get_r_tilde()` takes the
  standard deviation of each \eqn{\tilde{Z}_i}, and `CovM_gXgY()` applies Mehler's
  expansion, an expansion in a correlation whose entries are bounded by one, which is what
  lets the sum stop at order 8. Up to 0.3.2, as in the legacy code, `Optimal_Weights_M()`
  passed the covariance `M + MVM` into the expansion and its diagonal, a variance, as the
  standard deviation, so the order-8 term grew with the entries of `M + MVM` instead of
  shrinking (on the ALS chromosome 21 windows of the report, up to \eqn{10^{23}} times the
  bound). Reported by Victoria Pan (WPI, 2026-10-23) with a reproducible script. Now
  `Optimal_Weights_M()` writes \eqn{\tilde{Z}_i = MMU_i + s_i U_i} with
  \eqn{s_i = \sqrt{(M + MVM)_{ii}}} and \eqn{U \sim N(0, \mathrm{cov2cor}(M + MVM))},
  `get_r_tilde()` receives \eqn{s_i}, and `CovM_gXgY()` receives the correlation matrix with
  the scales through its new `SD1` and `SD2` arguments (the Hermite coefficients are those of
  \eqn{g(MMU_i + s_i U)}); it refuses a matrix without a unit diagonal. Its identity fast
  path now uses both mean vectors. For \eqn{g(x) = x^2} the result matches the closed forms
  (`tests/testthat/test-optimal-weights-normal-approx.R`). The `_N` weights change wherever
  `MVM` is not zero, that is wherever some `PI` lies strictly between 0 and 1; the `_sparse`
  and Burden weights and every test statistic are unchanged. The p-values of the
  optimal-weight tests also change through GFisher 0.3.2, whose HYB method applied unequal
  weights twice (its NEWS); the equal-weight tests `GLOW_SKAT` and `GLOW_Fisher` are
  unaffected by either.

# GLOWr 0.3.2

- **The promoter masks no longer ask for `GenomeInfoDb`.** Since Bioconductor 3.22 the
  `seqnames()` generic lives in the new `Seqinfo` package, and `GenomicFeatures` and
  `GenomicRanges` no longer install `GenomeInfoDb`. On a current R the two promoter masks
  therefore stopped with "The promoter masks need the GenomeInfoDb package" although
  everything they use was installed, which is how the public check of GLOWpipeline 0.2.1
  failed. The one call now goes through `GenomicRanges::seqnames()`, which both Bioconductor
  generations export, and `GenomeInfoDb` leaves `Suggests`. The masks need `GenomicFeatures`
  and `TxDb.Hsapiens.UCSC.hg38.knownGene` (with their own dependencies) only. No result
  changes.

# GLOWr 0.3.1

- **The GLOW methods paper is published.** Every reference to it (the help pages,
  `citation("GLOWr")` and the README) now cites Zhang, Liu, Landers and Wu (2026), The
  Annals of Applied Statistics 20(3), 2074-2097, doi:10.1214/26-AOAS2223, in place of
  "in revision". Documentation only; no code change.

# GLOWr 0.3.0

- **The gene-centric non-coding masks.** `define_regions_noncoding()` builds, once per
  chromosome and mask, the regions of STAARpipeline's eight gene-centric non-coding masks
  (`upstream`, `downstream`, `UTR`, `promoter_CAGE`, `promoter_DHS`, `enhancer_CAGE`,
  `enhancer_DHS`, `ncRNA`). A region is one gene. Its candidates are the records that the
  annotation links to the gene wherever they lie on the chromosome, stored as a list column
  `variant_rows` of row numbers in the chromosome's variant index.
  `extract_variant_set()` takes such a region in place of its interval lookup, after
  validating the list (unique, increasing, within the index). Everything after the lookup
  is unchanged. `noncoding_filter(mask, filter_spec)` returns the per-set filter (the run's
  filter with no annotation clause), and `noncoding_masks()` the eight names. The masks read
  the aGDS fields `GENCODE.Category`, `GENCODE.Info`, `GeneHancer`, `CAGE` and `DHS` of the
  bundled catalog, which `annotate_favor()` writes by default, in both the FAVOR v1 and the
  FAVOR 2.0 layouts. The gene is read by the meaning of the field: details in parentheses
  are removed, `;` separates the groups of a multi-category record, `,` separates genes,
  `NONE` is a sentinel, and hyphenated names stay whole. A record annotated
  `upstream;downstream` therefore joins both masks, a UTR record naming two genes joins both
  sets, and an ncRNA record with several groups links them all. STAARpipeline's literal
  string rules are available as `rule = "staar"`, and they gave the same candidate sets
  variant for variant on chromosome 22 of the 1000 Genomes Project. The two promoter masks
  keep the records within 3 kb of a transcription start site of
  `TxDb.Hsapiens.UCSC.hg38.knownGene`. That package is now suggested, together with
  `GenomicFeatures`, `GenomicRanges`, `IRanges` and `GenomeInfoDb`.
- **`load_B_model()` checks the file's format, not the package version that saved it.** The
  loader warned whenever the model had been saved by a different GLOWr version, so a valid model
  file produced a warning on every load after the next release. It now compares the envelope's
  `format_version` with the format this version reads (1), warns when the stamp differs, is
  absent or is not a single number, and keeps the saving version in the file's metadata as
  provenance. A model saved by an earlier GLOWr release carries format 1 in its envelope and
  loads without a warning and predicts as before (the model sent to Alberto Brusati on
  2026-09-01, saved by 0.1.0, is one).

# GLOWr 0.2.3

Changes for whole-genome-sequencing scans, after Alberto Brusati's Terra runs of chromosomes
with eleven million variant records. Results are unchanged wherever the previous version
completed.

- **A variant index for region lookup.** `build_variant_index()` reads a GDS file's
  chromosome, position and id vectors once. `extract_variant_set()` and `glow_region_test()`
  take it as `variant_index` and find a region's records by binary search, setting the GDS
  filter by file position, instead of re-reading the chromosome's variant table and matching
  ids for every region. On a chromosome of one million records a 2 kb window cost 0.40 s in
  the lookup before and about 0.02 s after; the saving grows with the chromosome's record
  count. A call without an index builds one for itself and selects exactly as before.
  `count_index_records()` counts the records of an index inside genomic spans.
- **A faster LD step.** `filter_variants_ld()` computes the correlation of its NA-free
  genotype matrix as one BLAS cross-product of the standardized columns instead of
  `cor(use = "pairwise.complete.obs")`, and its greedy prune keeps each variant's count of
  above-threshold partners up to date instead of recomputing the whole threshold mask after
  every removal. The selection rule and the tie-breaking are unchanged, so the kept variants
  are the same. A gene of 2,018 rare SNVs took 169 s in this step before. A matrix with
  missing values keeps the previous path.
- **A linear-dependence step that does not pay for the columns it drops.** After the LD
  prune, `filter_variants_ld()` drops the columns that are exact linear combinations of the
  columns before them. It did this with LINPACK `qr()`, which cycles every dropped column to
  the end of the matrix by shifting the remaining columns, so a gene with far more rare
  variants than samples (14,038 columns, 3,195 kept, at 3,202 samples) spent 367 s there.
  The step is now a blocked in-order Gram-Schmidt with `qr()`'s rule and tolerance (a column
  is dropped when its residual against the kept columns before it is below 1e-07 of its
  norm), in BLAS calls, stopping once the kept count reaches the number of samples carrying a
  variant. The kept columns are the same, checked on every chromosome 22 gene of the 1000
  Genomes cohort; that gene's step takes a few seconds. A matrix with missing values now
  stops with a message, where `qr()` stopped with an opaque one.
- **A fallback where SPA returns no p-value.** `SPAtest::ScoreTest_SPA()` skips a column whose
  `min(sum(g), sum(2 - g))` is below its minimum, a guard written for dosages in [0, 2]. A
  collapsed burden column (the row sum of many ultra-rare variants) with a mean above 1 fails
  it, came back NA, and `glow_test()` stopped on the gene. SPAtest's own computation uses the
  normal approximation for such a column past the guard, so `getZ_marg_score_binary_SPA()` now
  gives it the standard score Z, warns with the count, and returns the count as
  `n_spa_fallback`. This matches the GLOW methodology paper, which applied SPA to the
  non-collapsed variants only.
- **`marginal_scan()` gains `n_cores`** (default 1): the variant chunks are spread over forked
  workers, each with its own GDS handle, and the result table is the same as with one core.
  Not available on Windows.

# GLOWr 0.2.2

- **A quick-start vignette for the FAVOR annotator.** `vignette("favor-annotation-quick-start")`
  walks a new user from when to use `annotate_favor()`, through what to have ready and which
  settings to choose, to what the call returns and how to check it. It points into the full
  vignette for the evidence, the cost table and the matching procedure, which are unchanged.
  Written from user feedback. No code changed.

# GLOWr 0.2.1

- **Missing QC values no longer stop a region.** `SeqArray::seqVCF2GDS()` stores a VCF
  `FILTER` of `"."` (filters not applied) as `NA` in `annotation/filter`. The variant
  filter compared that value with `"PASS"`, obtained `NA`, and the region stopped with
  "missing value where TRUE/FALSE needed". A missing QC value now counts as not
  passing, so such variants are excluded like any other non-passing variant, and
  `?variant_filter` says so. A GDS converted from PLINK carries `PASS` for every
  variant and is unaffected. Reported by Alberto Brusati on an aGDS built from a VCF.
- **PI evaluation.** `evaluate_PI_models()` and `plot_PI_roc()` score tied predictions
  correctly: the AUC is the rank-based statistic with ties at half credit, and the ROC curve
  takes one point per distinct threshold. Before, an ensemble member whose LASSO kept no
  feature (a constant prediction) scored an AUC of 1.0 whenever the cases were listed first,
  which is what the earlier ALS evaluations' "AUC = 1" models were.

# GLOWr 0.2.0

`annotate_favor()` is rewritten around a corrected matching rule and gains a second database
backend. The returned table, the aGDS nodes and the provenance change shape, hence the minor
version. The arguments of 0.1.x keep their names and positions.

- **Corrected variant matching.** Under `match_method = "flexible"` the lookup key of an SNV is
  normalized against FAVOR's reference base, by swapping REF and ALT or complementing both
  alleles. Every input row records its outcome in `match_tier` (`exact`, `swapped`,
  `flipped`, `flipped_swapped`, `position_only`, or a reason: `rsid_conflict`, `unmatched_alt`,
  `unmatched_ref`, `uncovered`, `no_database`, `unsupported_allele`) and the database row it
  used in `favor_key`. The 0.1.x flexible matching had no strand tier: on genotyping-chip data
  half the SNVs fell through to the mean over the three alternative alleles at their position
  and stored a value that belongs to no variant. A matched variant now always carries its own
  row's values. Indels match by the exact key only. The cohort's alleles, genotypes and keys are
  never modified.
- **The rsID as evidence.** For every matched row the input's rsID (the GDS `annotation/id`,
  or an `rsID` column of a data.frame input) is compared with the FAVOR row's rsID and recorded
  in `rsid_check` (`same`, `differs`, `chip_none`, `favor_none`). The new argument
  `rsid_policy` is `"require"` by default: a swapped or flipped match that the rsID does not
  confirm is withheld as `rsid_conflict`, so a rewritten key is accepted only when dbSNP
  confirms it or the input carries no rsID to check. Exact matches are never withheld.
  `"record"` keeps every match and only records the check. The rsID is never used to find a
  row.
- **The annotation catalog.** Three entries of the internal name catalog that maps STAAR-style
  names to aGDS nodes pointed at nodes the annotator does not write. `aPC.Protein` now names
  `apc_protein_function_v3`, `aPC.Conservation` names `apc_conservation_v2` and
  `aPC.LocalDiversity` names `apc_local_nucleotide_diversity_v3`, the versioned nodes the FAVOR
  databases carry.
- **FAVOR 2.0 Parquet backend.** `favor_db_format = "parquet"` (detected under the default
  `"auto"`) reads the FAVOR team's per-chromosome Parquet files directly with the `arrow`
  package (now in Suggests), one row group at a time and only the leaf columns requested. It
  serializes GeneHancer and the GENCODE information fields into the v1 string layout. Both
  backends return identical outcomes for identical content. A field the database lacks is
  skipped with a message. FAVOR 2.0 has no `apc_conservation`,
  `apc_local_nucleotide_diversity`, `apc_local_nucleotide_diversity_v2` or
  `apc_proximity_to_coding`.
- **Position-only keys** (`CHR-POS-NA-NA`) are averaged over the SNV rows at the position only;
  a position with no SNV row is `uncovered`.
- **aGDS nodes and provenance.** The aGDS carries `annotation/info/favor_match_tier` and
  `annotation/info/favor_rsid_check` beside the `FunctionalAnnotation` folder, whose attributes
  record the database format and files (with their SHA-256 when a `SHA256SUMS` file sits
  beside them), the `favor_release` label, the GLOWr version, the matching settings, the rsID
  policy and source, and the counts per outcome and per check. The writers align rows to the
  GDS through `variant.id`.
- **Interface.** New arguments `favor_db_format`, `favor_release` and `rsid_policy`, placed after
  `verbose` so that positional calls written for 0.1.x keep their meaning. GDS input returns
  `variant_id` and `rsID` beside `VarInfo`. A VarInfo position must be a positive integer in
  decimal digits. A fractional or zero position used to be truncated onto another coordinate.
  The CSV backend fetches the rows at the input positions by an xsv join on `position`, or by
  `fread()` with a filter. xsv file paths are shell-quoted.
- **Documentation.** The new vignette `favor-annotation` explains the matching rule, what a tier
  claims, the rsID evidence, position-only keys, the optional PLINK normalization of chip data
  and the measured cost. `inst/scripts/annotate_favor_batch.R` exposes `--favor-db-format`,
  `--favor-release` and `--rsid-policy`.

# GLOWr 0.1.1

- Fixed a multi-chunk bug in `annotate_favor()`'s xsv fast path (exact
  matching): variants falling in the second and later FAVOR chunk files of a
  chromosome silently lost their annotations (the per-chunk left-joins made the
  downstream deduplication keep an empty row instead of the real match). The
  per-chunk joins are now inner joins, and every `xsv` invocation's exit status
  is checked, so a failed join aborts instead of writing a silently
  under-annotated aGDS.
- `annotate_favor()`'s default `features` now covers the full FAVOR Essential DB
  annotation content (30 columns, previously the 20 purely numeric ones), so an
  aGDS built with the defaults carries the categorical features (e.g. GENCODE
  categories) that the built-in coding masks filter on. String features are
  first-class on the R join path: flexible-match aggregation is type-aware
  (numeric features average across matches; character features take the first
  non-empty value), and `na_handling = "zero"` no longer writes `0` into
  character columns.
- New `annotation_predicate()` filter grammar for `variant_filter()`: a clause
  condition may now test `nonempty`/`empty`, `in`/`not_in`, or numeric
  `gt`/`ge`/`lt`/`le` alongside the existing set-membership conditions. Missing
  annotation values never satisfy a positive test.
- `calibrate_pvalues()` gains `inflation_only`: when `TRUE`, a calibration
  factor below 1 is clamped to 1, reproducing the field-standard one-sided
  genomic-control convention (correct inflation, leave deflation alone).
  Default `FALSE` keeps the previous two-sided behavior.
- The compiled code now links BLAS/LAPACK explicitly (`src/Makevars` and
  `src/Makevars.win`); the Rtools toolchain does not auto-link them, so this
  fixes the Windows `R CMD check`.
- Documentation: `PI` is described throughout as the variant-importance score,
  and the methodology reference now cites the GLOW methods paper (Zhang, Liu,
  Landers, and Wu, Annals of Applied Statistics, in revision).

# GLOWr 0.1.0

Initial public release.

- GLOW (inteGrative anaLysis using Optimized Weights) variant-set association tests:
  Burden, SKAT, Fisher-combination, and the Omnibus test that combines them,
  for both continuous and binary phenotypes with covariate adjustment.
- Optimal data-adaptive weighting: estimation of the effect-size model `B` and
  the variant-importance score `PI`, and their combination into per-variant
  weights used by the set-level tests.
- Single-variant (per-variant) score statistics with saddlepoint (SPA)
  calibration for binary traits.
- p-value calibration and genomic-inflation diagnostics, including LD-score
  regression utilities and Cauchy-combination (CCT) aggregation.
- Region definition and variant-set extraction from GDS/aGDS inputs, with FAVOR
  functional-annotation support.
- Built on the GFisher backend for the generalized Fisher-type combination
  p-values.
