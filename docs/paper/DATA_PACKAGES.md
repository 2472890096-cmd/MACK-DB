# Paper data packages: CSBJ access and verification

Checked on **9 December 2026**. All four selected packages have explicit [author public-release approval](AUTHOR_RELEASE_AUTHORIZATION_20261127.md). They total **830,741,315 bytes**. No scientific input or compressed archive was changed in this update.

**Current public status: PUBLISHED + ANONYMOUS_SHA256_VERIFIED.** All four approved processed-input archives and `SHA256SUMS.txt` are published in [csbj-reproducibility-v1](https://github.com/2472890096-cmd/MACK-DB/releases/tag/csbj-reproducibility-v1). Their public URLs were downloaded without login or saved login cookies, .netrc or proxy credentials and matched the expected byte counts and SHA256 values. The previously accepted statistical results are retained because the input bytes are identical; no statistical analysis, inference, training, simulation or final-figure rendering was repeated in this publication step.

The fixed scientific-code version is [csbj-reproducibility-v1](https://github.com/2472890096-cmd/MACK-DB/releases/tag/csbj-reproducibility-v1), commit `e6e503c7c34e41bf79857719b42c78809fb2e962`. Later link/status-only documentation commits on `csbj-reproducibility` do not move this tag or change its scientific code.

[RELEASE_ASSETS.tsv](RELEASE_ASSETS.tsv) records the actual direct URLs and SHA checks. [SHA256 checksums](RELEASE_ASSETS_SHA256SUMS.txt) identify unchanged compressed bytes. No data DOI or anonymous reviewer-only link is assigned.

## The four selected versions

| Scope | Selected archive | Bytes | SHA256 |
|---|---|---:|---|
| Figure2 | `Figure2_processed_environment_associations_20261112.tar.gz` | 507859601 | `4093c398bc8ae79cdfdab3e64ebfb19c41a65aff0b093b5ef5ccb3b312fcd0f2` |
| Figure3 | `MACKDB_PAPER_FIGURE3_FINAL_INPUTS_20261112.tar.gz` | 480745 | `075d197b784022235e297e08860b812a42f1343626136660bbf08c575222655e` |
| S1_S2 | `MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_PORTABLE_20261127_v2.tar.gz` | 49157220 | `aa318ab01f8f65240004b8920cd39cada325205c78451031229ca70d4b65f86a` |
| Figure4 | `MACKDB_PAPER_FIGURE4_MINIMIZED_V2_20261127.tar.gz` | 273243749 | `0315306bd0e8ee2d58f9a15bdb6ddfb34c3f231b5fb46aa25ed70421d0cece74` |

Only one package per scope is selected. Archive/file manifests:

| Scope | Verified inputs / regular archive files | Verification manifest | Extraction root |
|---|---:|---|---|
| Figure2 |182 /184|[association manifest](../../analysis/associations/INPUT_DATA_MANIFEST.tsv)|`data`|
| Figure3 |15 /16|[final candidates](FIGURE3_INPUT_MANIFEST.tsv)|`data`|
| Figure4 minimized v2 |158 /159|[v2 manifest](FIGURE4_MINIMAL_V2_INPUT_MANIFEST.tsv)|`data`|
| S1/S2 portable v2 |53 /56|[v2 manifest](EXTERNAL_PORTABLE_V2_INPUT_MANIFEST.tsv)|`data/paper-inputs`|

The six historical archives were found at their recorded server locations. Their compressed bytes/SHA256 matched, and610 required member checks across all six packages matched size/content SHA. The original four archives retain399 logical inputs; this is historical inventory, not proof that the old Figure4 tar was complete for current execution.

## Why the original review alternatives are not published

- `MACKDB_PAPER_FIGURE4_REVIEW_INPUTS_20261112.tar.gz` is276,474,987bytes, SHA256`0e16e76c999841fa082dfe7b14772b869b0b6bf7ec33235782a1e1537ebff46d`. It contains149 review inputs but lacks four historical snapshots needed by frozen identity checks. Use the complete minimized v2 above; do not bypass a guard or substitute a different source SHA.
- `MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_20261112.tar.gz` is49,184,060bytes, SHA256`9264fed4a6408c42d141a5ca3ff46b01bb744768f3850ca5c9dee3d525312d23`. The selected portable v2 preserves scientific numbers, labels, seeds and the original rank-network SHA while normalizing unused provenance paths. Verify it with the v2 manifest, not the old digest list.

Both alternatives remain historical server files. They are not extra Release assets and their original frozen records are preserved in [the historical registry](ARCHIVE_ACCESS_20261127.tsv) and [original per-file manifest](DATA_PACKAGE_MANIFEST.tsv). Current selected-package permission is established by the exact-hash author approval, not inferred from old preparation labels.

## Obtain, check and extract

The following commands download the five actual public attachments without login. Run them from the checkout root in a fresh destination. `curl --disable` ignores curlrc, no authentication/netrc/saved login cookies are supplied, and the inherited proxy route is bypassed. The downloaded checksum file is compared to the protected checkout manifest after sorting; only the four-line order may differ. All four archive hashes are then checked against the protected Git manifest.

```bash
(
  set -eu
  CHECKOUT_ROOT="$PWD"
  mkdir package_downloads
  cd package_downloads
  curl --disable --fail --location --show-error --noproxy '*' \
    --proto '=https' --proto-redir '=https' --connect-timeout 20 --max-time 1800 \
    --output 'Figure2_processed_environment_associations_20261112.tar.gz' 'https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/Figure2_processed_environment_associations_20261112.tar.gz'
  curl --disable --fail --location --show-error --noproxy '*' \
    --proto '=https' --proto-redir '=https' --connect-timeout 20 --max-time 1800 \
    --output 'MACKDB_PAPER_FIGURE3_FINAL_INPUTS_20261112.tar.gz' 'https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/MACKDB_PAPER_FIGURE3_FINAL_INPUTS_20261112.tar.gz'
  curl --disable --fail --location --show-error --noproxy '*' \
    --proto '=https' --proto-redir '=https' --connect-timeout 20 --max-time 1800 \
    --output 'MACKDB_PAPER_FIGURE4_MINIMIZED_V2_20261127.tar.gz' 'https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/MACKDB_PAPER_FIGURE4_MINIMIZED_V2_20261127.tar.gz'
  curl --disable --fail --location --show-error --noproxy '*' \
    --proto '=https' --proto-redir '=https' --connect-timeout 20 --max-time 1800 \
    --output 'MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_PORTABLE_20261127_v2.tar.gz' 'https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_PORTABLE_20261127_v2.tar.gz'
  curl --disable --fail --location --show-error --noproxy '*' \
    --proto '=https' --proto-redir '=https' --connect-timeout 20 --max-time 1800 \
    --output 'SHA256SUMS.txt' 'https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/SHA256SUMS.txt'
  diff -u <(LC_ALL=C sort "$CHECKOUT_ROOT/docs/paper/RELEASE_ASSETS_SHA256SUMS.txt") <(LC_ALL=C sort SHA256SUMS.txt)
  sha256sum -c "$CHECKOUT_ROOT/docs/paper/RELEASE_ASSETS_SHA256SUMS.txt"
)
```

Set `PAPER_PACKAGE_DIR="$PWD/package_downloads"` after this block, then follow extraction below. A repeated run refuses an existing `package_downloads` directory. The full registry includes these exact direct asset URLs:

- [Figure2_processed_environment_associations_20261112.tar.gz](https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/Figure2_processed_environment_associations_20261112.tar.gz) — `4093c398bc8ae79cdfdab3e64ebfb19c41a65aff0b093b5ef5ccb3b312fcd0f2`.
- [MACKDB_PAPER_FIGURE3_FINAL_INPUTS_20261112.tar.gz](https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/MACKDB_PAPER_FIGURE3_FINAL_INPUTS_20261112.tar.gz) — `075d197b784022235e297e08860b812a42f1343626136660bbf08c575222655e`.
- [MACKDB_PAPER_FIGURE4_MINIMIZED_V2_20261127.tar.gz](https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/MACKDB_PAPER_FIGURE4_MINIMIZED_V2_20261127.tar.gz) — `0315306bd0e8ee2d58f9a15bdb6ddfb34c3f231b5fb46aa25ed70421d0cece74`.
- [MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_PORTABLE_20261127_v2.tar.gz](https://github.com/2472890096-cmd/MACK-DB/releases/download/csbj-reproducibility-v1/MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_PORTABLE_20261127_v2.tar.gz) — `aa318ab01f8f65240004b8920cd39cada325205c78451031229ca70d4b65f86a`.

For an authorized local copy, put the four files in `PAPER_PACKAGE_DIR`. In that directory first check their compressed identities:

```bash
: "${PAPER_PACKAGE_DIR:?Set this to the directory containing the four approved archives}"
CHECKOUT_ROOT="$PWD"
(cd "$PAPER_PACKAGE_DIR" && sha256sum -c "$CHECKOUT_ROOT/docs/paper/RELEASE_ASSETS_SHA256SUMS.txt")
```

Run this from the checkout root so `CHECKOUT_ROOT` identifies your own checkout. The commands require no Dell-specific location.

Use a fresh checkout/data destination, not an existing analysis directory. From the repository root:

```bash
(
  set -eu
  test ! -e data
  mkdir -p data/paper-inputs
  tar -xzf "$PAPER_PACKAGE_DIR/Figure2_processed_environment_associations_20261112.tar.gz" -C data
  tar -xzf "$PAPER_PACKAGE_DIR/MACKDB_PAPER_FIGURE3_FINAL_INPUTS_20261112.tar.gz" -C data
  tar -xzf "$PAPER_PACKAGE_DIR/MACKDB_PAPER_FIGURE4_MINIMIZED_V2_20261127.tar.gz" -C data
  tar -xzf "$PAPER_PACKAGE_DIR/MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_PORTABLE_20261127_v2.tar.gz" -C data/paper-inputs
)
```

Then run the four existing input verifiers and statistical entries in [PAPER_REPRODUCTION](../PAPER_REPRODUCTION.md). Their flags are implemented and the accepted scientific sources remain SHA-pinned. Output directories must be new.

## Figure4: complete inputs, privacy minimization and paths

The package has the complete saved networks, common-species/literature sets, nine-source exclusions and four exact provenance snapshots. Its `figure4/paper_network_comparison.local.json` contains relative `analysis_inputs` and `project_inputs` roots. Both this config and [the repository template](../../config/paper_network_comparison.example.json) resolve to `data/figure4/analysis_inputs` and `data/figure4/project_inputs`. `path_rebase` matches frozen source-prefix strings; those directories do not have to exist on the reader's machine. The December statistical run uses the **actual extracted config**, not an external server-only replacement.

Seven sample crosswalks retain the Run/matrix coordinates actually consumed by the original readers. Unused participant/BioSample/clinical fields were removed in v2. Run order and retained values are unchanged. The three workbooks are:

- Guo2023 TableS7, `1-s2.0-S193131282300029X-mmc8.xlsx`: one network worksheet; original bytes retained.
- Wallen2022 `Wallen_supplementary_datasets.xlsx`: only Supplementary Data5/6;3,803,779bytes; SHA256`5d0046d90f5540a045b1cb840c2f3e40ddfdf9523d1b78efb7b095bb92f297e2`. The v2 sheet projection preserves811,116 retained cells and has a declared new identity.
- `Wallen_etal.xlsx`: a derived4,326-record network edge table, not a third participant dataset.

[Third-party acquisition/attribution](THIRD_PARTY_INPUT_ACQUISITION.md) lists article DOIs, supplement names/table positions, upstream attachment links, exact extraction logic and CC BY4.0 evidence. The author has confirmed distribution rights for the selected package, including GTDB metadata and the two named historical source variants. Preserve attribution and transformation notes; do not infer a blanket project software license. Historical pending notes inside unchanged v2 metadata are superseded by the subsequent exact-hash author approval, not silently rewritten.

Finite earlier publisher-download attempts did not obtain valid workbook bytes. That source-download limitation is retained; it is distinct from the completeness of the approved processed package. Raw FASTQ, Sketch, MarkerDB, neural model/predictions, production database backups and credentials do not enter Git history.

## Actual verification scope

[CSBJ_VALIDATION_20261209.tsv](CSBJ_VALIDATION_20261209.tsv) records fresh-directory local replay results, input and output identities and limitations. These checks use existing processed results and saved randomization outcomes; no full-cohort inference, new bootstrap/simulation or new DKI training runs. No final paper artwork is generated in this update. **Both evidence levels are now recorded separately:** prior local statistical PASS and current public archive-download/SHA256 PASS. No new statistical rerun or final artwork is claimed by this publication step.
