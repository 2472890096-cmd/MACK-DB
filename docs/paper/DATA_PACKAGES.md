# Paper input packages and actual access status

Checked on **27 November 2026** against published code commit `aa4db9adf1328d33a6c264c305833ef254cddf1d`.
All four original archives were located and their compressed SHA256 and399 logical input members matched. **No public data-archive URL, anonymous reviewer link or data DOI is currently available. No data upload occurred.** The earlier audit found no configured GigaDB/Zenodo/Figshare/Dataverse target; this follow-up selects GitHub Releases, subject to the remaining authentication step as detailed below. Do not describe a local path as a download link.

The public [code snapshot](https://github.com/2472890096-cmd/MACK-DB/tree/aa4db9adf1328d33a6c264c305833ef254cddf1d) was actually downloaded into an empty directory and passed its integrity guard. This is a **code-download check**, not a download check of the large paper inputs. The bundled33Run example remains separate from these paper-wide archives.

## Selected GitHub Release publication attempt (27 November 2026)

GitHub Releases is now the selected delivery target; the proposed tag is `paper-reproducibility-v1`. It has not been created or reserved. Only one version per paper group is selected: Figure2 original, Figure3 final original, Figure4 minimized v2, and S1/S2 portable v2. See [the four-asset registry](RELEASE_ASSETS.tsv) and [compressed SHA256 checksums](RELEASE_ASSETS_SHA256SUMS.txt). The other two archives remain historical server-side material and are not selected for this release.

All four compressed hashes, sizes and required member paths were checked again against the actual script manifests. Total selected compressed size is830741315bytes (about792.26MiB). The Figure4 package config exists at `figure4/paper_network_comparison.local.json`. Verification roots are `data` for Figures2/3/4 and `data/paper-inputs` for S1/S2. No scientific inputs, algorithms or existing checksums were altered.

Publication is currently **AUTHENTICATION_BLOCKED**, not complete. Server `gh` has no authenticated account; the configured Git credential helper returns no available credentials. A normal fast-forward push of the existing local commit failed with `could not read Username for 'https://github.com': terminal prompts disabled`. The GitHub connector has read-only repository access. Public checks found no tag or published release with this name; an authenticated check must also exclude an existing private draft before creation.

The author has now explicitly approved public release of all four selected packages, including the Figure4 historical source variants, GTDB reference metadata and attributed Guo/Wallen network tables. The [exact-hash authorization record](AUTHOR_RELEASE_AUTHORIZATION_20261127.md) supersedes the earlier selected-package publication holds. The old per-file preparation manifests remain unchanged historical evidence; this approval does not put large inputs into the Git tree, select a project software license or grant rights to unselected archives. Guo/Wallen CC BY4.0 notices and transformation attribution remain required.

No draft was created, no asset was uploaded, and no anonymous download or new download-based statistics was performed in this follow-up. The existing local statistical PASS evidence below is retained and is not relabeled as public-download PASS. Authenticate in the server terminal before proceeding; never place credentials or private reviewer links in this repository.

## Archive identities

The [access registry](ARCHIVE_ACCESS_20261127.tsv) records each archive's version, bytes, SHA, local validation, release boundary and missing download status. Input/regular-member counts distinguish scientific files from packaging metadata. Original four packages have399 logical files and404 regular members, including five internal README/manifest files.

| Archive | Compressed bytes | Logical inputs / regular members | SHA256 |
|---|---:|---:|---|
| `Figure2_processed_environment_associations_20261112.tar.gz` | 507,859,601 | 182/184 | `4093c398bc8ae79cdfdab3e64ebfb19c41a65aff0b093b5ef5ccb3b312fcd0f2` |
| `MACKDB_PAPER_FIGURE3_FINAL_INPUTS_20261112.tar.gz` | 480,745 | 15/16 | `075d197b784022235e297e08860b812a42f1343626136660bbf08c575222655e` |
| `MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_20261112.tar.gz` | 49,184,060 | 53/55 | `9264fed4a6408c42d141a5ca3ff46b01bb744768f3850ca5c9dee3d525312d23` |
| `MACKDB_PAPER_FIGURE4_REVIEW_INPUTS_20261112.tar.gz` | 276,474,987 | 149/149 | `0e16e76c999841fa082dfe7b14772b869b0b6bf7ec33235782a1e1537ebff46d` |
| `MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_PORTABLE_20261127_v2.tar.gz` | 49,157,220 | 53/56 | `aa318ab01f8f65240004b8920cd39cada325205c78451031229ca70d4b65f86a` |
| `MACKDB_PAPER_FIGURE4_MINIMIZED_V2_20261127.tar.gz` | 273,243,749 | 153/159 | `0315306bd0e8ee2d58f9a15bdb6ddfb34c3f231b5fb46aa25ed70421d0cece74` |

All six are **local preparation candidates**, not published downloads. Four original archives remain unchanged. The four selected packages, including both v2 versions, now have explicit author public-release approval; the other two archives remain unselected. No blanket software/data license is inferred. Anonymous reviewer access is also not configured, and private reviewer URLs must never be committed here.

## Complete inputs and minimal versions

- **Figure2:**180 `.info` tables cover45 environments × species/genus × FastSpar/fastCCLasso, plus90-row statistics and120-row display references. All182 logical members matched. Its184 physical files also include README/manifest metadata. No project support vectors were dropped.
- **Figure3:**six FINAL candidate tables, the61-row unified-R DKI identity assertion, fixed1571/1570/1568 scopes and aggregate/support references;15 logical inputs plus one internal manifest. Valid zero-candidate projects stay in the scope lists. The DKI replacement is not reapplied.
- **Original Figure4 review archive:**149 data/provenance inputs. Four historical source snapshots needed by frozen identity checks were missing from that tar; differently hashed portable sources must not impersonate them. The complete local candidate restores exact historical bytes. Two snapshots have exact public fixed-commit identities; the author has now explicitly confirmed publication rights for both older variants within the selected v2 package. They are provenance inputs and are not executed as network producers.
- **Figure4 minimized v2:**153 original/data/provenance inputs plus five metadata files and its manifest. Seven sample crosswalks retain only consumed Run/matrix-coordinate columns; the Wallen workbook retains only Supplementary Data5/6, with811,116 retained cell values checked equal. Eight data files and five companion identity records have explicitly versioned old/new SHA values; original registries are preserved, and the existing HIST/SHA/scientific functions are unchanged. Both full and minimized candidates reproduced40/40 values. The new tar was unpacked into an empty directory and its158 listed members verified.
- **S1/S2 portable v2:**53 inputs plus README, input manifest and transformation record. Only unused provenance path fields in four data files were normalized; the original absolute source manifest was replaced. Scientific names, numbers, seeds and the original653071-pair network SHA are unchanged. Both existing replays passed from an independently extracted v2 archive. All31 output tables have identical records; one diagnostic table has only a set-iteration row-order difference.

## Install and verify when the approved files are supplied

There is currently **no enabled archive-download command**. Once a real approved URL is recorded, download into an empty directory and verify the corresponding compressed SHA above before extracting. HTTP200 alone is insufficient: an HTML challenge is not an Excel/archive input. Do not invent a DOI, URL or publication permission.

For an authorized local copy, set `PAPER_PACKAGE_DIR` to its directory. From the repository root, use a new data destination:

```bash
mkdir -p data/paper-inputs
tar -xzf "$PAPER_PACKAGE_DIR/Figure2_processed_environment_associations_20261112.tar.gz" -C data
tar -xzf "$PAPER_PACKAGE_DIR/MACKDB_PAPER_FIGURE3_FINAL_INPUTS_20261112.tar.gz" -C data
tar -xzf "$PAPER_PACKAGE_DIR/MACKDB_PAPER_FIGURE4_MINIMIZED_V2_20261127.tar.gz" -C data
tar -xzf "$PAPER_PACKAGE_DIR/MACKDB_PAPER_EXTERNAL_NULL_SUPPORT_INPUTS_PORTABLE_20261127_v2.tar.gz" -C data/paper-inputs

"$MACKDB_PAPER_PYTHON" tools/verify_paper_inputs.py --manifest analysis/associations/INPUT_DATA_MANIFEST.tsv --root data
"$MACKDB_PAPER_PYTHON" tools/verify_paper_inputs.py --manifest docs/paper/FIGURE3_INPUT_MANIFEST.tsv --root data
"$MACKDB_PAPER_PYTHON" tools/verify_paper_inputs.py --manifest docs/paper/FIGURE4_MINIMAL_V2_INPUT_MANIFEST.tsv --root data
"$MACKDB_PAPER_PYTHON" tools/verify_paper_inputs.py --manifest docs/paper/EXTERNAL_PORTABLE_V2_INPUT_MANIFEST.tsv --root data/paper-inputs
```

The original S1/S2 archive instead uses [its original manifest](../../analysis/paper_support/INPUT_ARCHIVE_MANIFEST.tsv); never use the original digest list to validate modified v2 provenance bytes. The combined399-file manifest now includes the actual `figure4/` prefix. Its `archive_install_root` distinguishes extraction roots; verify one package with its designated manifest/root, not all packages against an incompatible single root.

For Figure4 v2 the actual portable config is `data/figure4/paper_network_comparison.local.json`. Its `base`, `project_inputs` and rebase values resolve relative to that file. The old frozen path-prefix keys are identity labels, not directories that must exist on the reader's server. [Paper reproduction](../PAPER_REPRODUCTION.md) gives the statistical commands; the package's `RUN_REPRODUCTION.md` supplies its exact configuration. Run only the current repository statistical adapters, not historical source snapshots.

## Third-party inputs and release boundaries

The [acquisition/attribution guide](THIRD_PARTY_INPUT_ACQUISITION.md) records Guo TableS7, Wallen Supplementary Datasets1–11/Data5–6 and the derived Wallen edge table. Primary article notices explicitly identify CC BY4.0; they do not automatically license the whole mixed MACK-DB package. Finite source-file download checks did not obtain verified XLSX bytes (one HTML challenge and one connection failure). Those attachment routes are **DOWNLOAD_NOT_VERIFIED**, not successful fresh downloads. Use the primary article's supplement in a browser and check the exact input identity, or obtain the approved versioned processed package.

The four selected package publication holds have been lifted by the explicit author approval above. GitHub Releases is the chosen target; authenticated write access is the remaining execution prerequisite. A project-wide software license is a separate decision. No raw FASTQ/SRA, Sketch, MarkerDB, neural model/predictions, production database backup or credential is added to GitHub. All new statistical checks were server-local saved-input replays; **public/reviewer download→verification→statistics remains NOT_RUN_NO_ENDPOINT**. No final artwork was regenerated on27November2026.
