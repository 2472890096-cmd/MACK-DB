# Reproduce the paper: CSBJ preparation

This guide starts from the **fixed processed inputs used for the manuscript**, whose cited code baseline is `aa4db9adf1328d33a6c264c305833ef254cddf1d`. The `csbj-reproducibility` branch preserves that history and the subsequent author-approved package manifests. It does not change scientific formulas, thresholds, source identities or expected results.

Two separate routes are provided:

- [PRJEB81106](../examples/real_bioproject/PRJEB81106/README.md): a bundled 33-Run abundance-matrix example. Zi-Pi uses networks; EPI and DKI independently use abundance. Historical full 16-stage execution is documented there. The 9 December check repeats input preparation only, not DKI training or network inference.
- The commands below: paper statistics from saved associations, final candidates, existing network matrices and saved randomization outcomes. Statistical verification is separate from drawing the final figures.

## Current access and validation

The [selected-asset registry](paper/RELEASE_ASSETS.tsv) lists the four exact archive versions, bytes, SHA256, extraction roots and input manifests. All four have [explicit author public-release approval](paper/AUTHOR_RELEASE_AUTHORIZATION_20261127.md), including the selected Figure4 contents. The two older review/legacy alternatives are not selected.

**Current input-access status: PUBLISHED + ANONYMOUS_SHA256_VERIFIED.** All four approved processed-input archives and `SHA256SUMS.txt` are published in [csbj-reproducibility-v1](https://github.com/2472890096-cmd/MACK-DB/releases/tag/csbj-reproducibility-v1). Their public URLs were downloaded without login or saved login cookies, .netrc or proxy credentials and matched the expected byte counts and SHA256 values. The previously accepted statistical results are retained because the input bytes are identical; no statistical analysis, inference, training, simulation or final-figure rendering was repeated in this publication step.

The fixed scientific-code version is [csbj-reproducibility-v1](https://github.com/2472890096-cmd/MACK-DB/releases/tag/csbj-reproducibility-v1), commit `e6e503c7c34e41bf79857719b42c78809fb2e962`. Later link/status-only documentation commits on `csbj-reproducibility` do not move this tag or change its scientific code.

[DATA_PACKAGES](paper/DATA_PACKAGES.md) gives direct download commands; [the dated verification table](paper/CSBJ_VALIDATION_20261209.tsv) preserves local statistics and separately records the four public archive-identity checks. No data DOI is claimed.

## Environment and checked inputs

Run commands from the repository root with an existing Python >=3.11 containing NumPy, pandas, SciPy, Matplotlib, Pillow, openpyxl and statsmodels. Select that interpreter explicitly:

```bash
export MACKDB_PAPER_PYTHON="$(command -v python3)"
"$MACKDB_PAPER_PYTHON" -c 'import sys; assert sys.version_info >= (3,11); import numpy,pandas,scipy,matplotlib,PIL,openpyxl,statsmodels; print(sys.executable,sys.version)'
```

The actual 9 December environment used Python3.13.5, NumPy2.1.3, pandas2.2.3, SciPy1.15.3, openpyxl3.1.5 and statsmodels0.14.4. This is replay-environment evidence, not a complete historical production snapshot. The [Linux environment guide](../environments/portable-matrix/README.md) retains the verified PyPI SciPy installation, R version-object comparisons and fixed fastCCLasso source. No installer is invoked here.

Obtain the four approved archives using the actual access instructions in DATA_PACKAGES. After their compressed SHA256 checks pass, extract them into a **new** data directory using that guide. The layout must be:

```text
data/
  figure2/{species,genus}/{FastSpar,CCLasso}/f2/*.info
  figure2/reference/
  figure3/{final_candidates,r_replacement,scopes,expected}/
  figure4/analysis_inputs/
  figure4/project_inputs/
  figure4/paper_network_comparison.local.json
  paper-inputs/{literature,chen_wallen,rank_reference}/
```

Verify all four designated manifests; each has its own root:

```bash
"$MACKDB_PAPER_PYTHON" tools/verify_paper_inputs.py --manifest analysis/associations/INPUT_DATA_MANIFEST.tsv --root data
"$MACKDB_PAPER_PYTHON" tools/verify_paper_inputs.py --manifest docs/paper/FIGURE3_INPUT_MANIFEST.tsv --root data
"$MACKDB_PAPER_PYTHON" tools/verify_paper_inputs.py --manifest docs/paper/FIGURE4_MINIMAL_V2_INPUT_MANIFEST.tsv --root data
"$MACKDB_PAPER_PYTHON" tools/verify_paper_inputs.py --manifest docs/paper/EXTERNAL_PORTABLE_V2_INPUT_MANIFEST.tsv --root data/paper-inputs
```

Use a new result directory. Existing output directories are rejected by the entries:

```bash
export PAPER_RESULTS=work/csbj
mkdir -p "$PAPER_RESULTS"
```

## Figure 2A-E: environment associations

**Inputs:** 180 `.info` tables, covering45 environments × two levels × two methods, and two frozen checking references. Preserve method-specific `proj_ID`, `proj_corr`, `proj_pv`, `proj_sam`, support counts and signed means. **Entry:** the accepted original producers through the repository-local adapters.

```bash
"$MACKDB_PAPER_PYTHON" analysis/associations/reproduce_environment_statistics.py \
  --species-fastspar data/figure2/species/FastSpar/f2 \
  --genus-fastspar data/figure2/genus/FastSpar/f2 \
  --species-cclasso data/figure2/species/CCLasso/f2 \
  --genus-cclasso data/figure2/genus/CCLasso/f2 \
  --output "$PAPER_RESULTS/figure2-statistics"
"$MACKDB_PAPER_PYTHON" analysis/associations/verify_environment_statistics.py \
  --summary "$PAPER_RESULTS/figure2-statistics/environment_method_summary.tsv" \
  --reference-summary data/figure2/reference/environment_method_summary.tsv \
  --plot-values data/figure2/reference/panel_plot_values.tsv \
  --output "$PAPER_RESULTS/figure2-validation"
```

**Outputs/checks:**90 environment/level summary rows, `global_rank_summary.tsv`, input hashes and `VALIDATION.json`;1260 numeric checks and180 displayed numerical cells. The totals **4,888,973 species** and **1,126,882 genus-group associations** are sums of within-environment method unions over45 environments (**environment–pair records**), not pairs deduplicated across environments.

For2E, use each method's own supporting projects and stored signed `aver_corr`, join common unordered pairs, retain valid zeros and follow the original missing/constant-vector rules. Thirteen unavailable rho cells remain unavailable; no imputation or pre-comparison rounding is added. [Module details](../analysis/associations/README.md) include the separate optional renderer, which requires licensed Arial resources. This task does not regenerate final artwork.

<a id="figure-3-candidate-method-concordance"></a>

## Figure 3A-D: candidate concordance

**Inputs:**six final unified-R candidate tables; accepted61-row DKI identity reference;1,571/1,570/1,568 project scopes and expected aggregate/support records. Successful zero-candidate projects remain in the scopes. Use the final-only entry so the four-project DKI correction is **not applied twice**.

```bash
"$MACKDB_PAPER_PYTHON" analysis/keystone_concordance/from_final_candidates.py \
  --candidates-dir data/figure3/final_candidates \
  --r-candidates data/figure3/r_replacement/FOUR_PROJECT_R_CANDIDATES_FINAL.tsv \
  --scopes-dir data/figure3/scopes --expected-dir data/figure3/expected \
  --output "$PAPER_RESULTS/figure3"
```

**Checks:**all66 aggregate values across three scopes, complete Strict All3 names/support, **25 species and19 genus groups**, and human-gut9 species/8 genus groups. Broad combines method support within an environment; Strict requires the same project/taxon; at-least-two includes All3. Main22 values:

| Panel | Values |
|---|---|
| A Species: Z/E/D only, ZE/ZD/ED only, All3 |4575,3604,4786,879,1141,356,434|
| B Genus groups, same order |2108,1260,1826,330,621,161,273|
| C Broad species >=2 / All3 unique taxa |2491 /416|
| C Broad genus groups |982 /243|
| D Strict species >=2 / All3 unique taxa |970 /25|
| D Strict genus groups |399 /19|

The legacy SVG update chain does not calculate these intersections. Existing SVG, fonts and layout resources are a separate presentation dependency, not a prerequisite for the statistics above.

## Figure 4A-D: saved-network comparisons

Use **minimized v2**, not the original partial review package. Historical inputs retain `Figure7` names. The original149-input review tar omits four frozen identity snapshots; v2 supplies the complete inputs without bypassing SHA/HIST checks.

Use the actual package config:

```bash
module=analysis/paper_network_comparison
cfg=data/figure4/paper_network_comparison.local.json
F4A=data/figure4/analysis_inputs/10_13_group_meeting_followup/01_stage6A_sequential_recovery
"$MACKDB_PAPER_PYTHON" "$module/fixed_order_recovery.py" \
  --pairsets-dir "$F4A/data" \
  --support-lookup "$F4A/data/stage6A_published_pair_support_lookup.tsv" \
  --source-exclusion "$F4A/stage6A_source_exclusion_audit.tsv" \
  --archive "$F4A/stage6A_all_720_orders.tsv" \
  --output "$PAPER_RESULTS/Figure4A"
"$MACKDB_PAPER_PYTHON" "$module/run_original_statistics.py" --mode b --config "$cfg" --output "$PAPER_RESULTS/Figure4B"
"$MACKDB_PAPER_PYTHON" "$module/run_original_statistics.py" --mode c --config "$cfg" --output "$PAPER_RESULTS/Figure4C"
"$MACKDB_PAPER_PYTHON" "$module/run_original_statistics.py" --mode d --config "$cfg" --output "$PAPER_RESULTS/Figure4D"
"$MACKDB_PAPER_PYTHON" "$module/validate_statistics.py" \
  --a "$PAPER_RESULTS/Figure4A" --b "$PAPER_RESULTS/Figure4B" \
  --c "$PAPER_RESULTS/Figure4C" --d "$PAPER_RESULTS/Figure4D" \
  --output "$PAPER_RESULTS/Figure4-validation"
```

The JSON's `base=analysis_inputs` and `project_inputs=project_inputs` resolve relative to the config. `path_rebase` maps historical identity prefixes to those relative roots; the old Dell directories need not exist. The [repository example config](../config/paper_network_comparison.example.json) resolves to the same two extracted directories.

**Checks:**40/40 displayed values;4A fixed Chen,Wallen,Li,Guo,Lacruz-Pleguezuelos,Zhou order and **6,067/11,900**;4B Guo Common **31/130 species,28/101 genus groups**. Keep the public [Figure4B sequencing Run list](../analysis/paper_network_comparison/reference/Figure4B_sequencing_runs.tsv).4B uses five saved subgroup networks, not fresh FastSpar.

Guo MACK-DB filtering is `abs(r)>=0.3 && P<=0.0001`; Wallen matched filtering is `abs(r)>0.2 && P<0.05`, with the separate standard condition `abs(r)>=0.3 && P<=0.0001`. C/D retain their original common-species denominators and production-label genus grouping. [Module instructions](../analysis/paper_network_comparison/README.md) list exact conditions, numerators, denominators and source identities. No new720-order analysis, network fitting or genus redefinition runs here. Final four-panel rendering remains separate.

## Supplementary S1, Table 1 and Table S2

**Inputs:**11 literature sets × two null models ×1000 saved outcomes, with observed summaries, configs and seeds. No new randomization is launched.

```bash
"$MACKDB_PAPER_PYTHON" analysis/paper_support/replay.py nulls \
  --literature-root data/paper-inputs/literature \
  --chen-wallen-root data/paper-inputs/chen_wallen \
  --output "$PAPER_RESULTS/nulls"
```

**Outputs/checks:**22 rebuilt summaries, S1 excess-recovery display values, Table1's11 rows and TableS2's22 rows, seed checks, `CHECKS.tsv` and `RESULT.json`. Preserve sample SD, original quantiles and upper-tail `P=(1+n_ge_observed)/1001`. The nulls CLI regenerates the values used for Table1. A separate read-only DOCX audit on9December compared the actual manuscript's11 rows with88 displayed-precision checks, all passing; that additional manuscript audit is not automatically executed by the nulls CLI, and the DOCX is not bundled. [Detailed replay and seed scope](../analysis/paper_support/README.md) distinguishes stored-outcome summaries from the more demanding original simulation entry.

## Supplementary S2 and Table S4

**Inputs:**source-excluded per-pair support,859 archived comparable-species sets and the original **653,071-pair** human-gut ranking baseline before source exclusion.

```bash
"$MACKDB_PAPER_PYTHON" analysis/paper_support/replay.py support \
  --literature-root data/paper-inputs/literature \
  --rank-reference data/paper-inputs/rank_reference/human_gut.info \
  --output "$PAPER_RESULTS/support"
```

**Checks:**6067 primary/6474 sensitivity pairs; report-count groups5114,749,144,55,5; support medians10,35,117,147,176; count rho0.35635554668211467 and support-proportion rho0.26727784815927857. Preserve the comparable-project denominator, omit16 unavailable tested-set projects, and use original average-tie ranks. No new whole-matrix scan or simulation is implied.

<a id="recorded-validation"></a>

## Scientific, presentation and availability boundaries

[The dated execution table](paper/CSBJ_VALIDATION_20261209.tsv) records actual checks and their scope. Local approved-archive extraction, public download, fresh inference and final artwork are different evidence levels. All four selected packages are now publicly obtainable and anonymous checksum verification succeeded. This establishes public input identity for the previously accepted processed-input statistics; it is not a fresh rerun of statistics from the downloaded files. The fixed scientific-code version is [csbj-reproducibility-v1](https://github.com/2472890096-cmd/MACK-DB/releases/tag/csbj-reproducibility-v1), commit `e6e503c7c34e41bf79857719b42c78809fb2e962`. Later link/status-only documentation commits on `csbj-reproducibility` do not move this tag or change its scientific code.

Figure1 is workflow/site presentation. TableS1 taxonomy decisions and TableS3 curated evidence are documented research outputs, not new experimental validation performed by these commands. The archived §3.4 [live-service evidence](paper/SECTION_3_4_QUERY_EVIDENCE.json) remains dated27November2026: API matching passed then, browser-form completion did not. No production website or database was accessed or changed for this CSBJ replay.
