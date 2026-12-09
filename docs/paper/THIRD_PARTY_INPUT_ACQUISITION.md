# Figure 4 third-party acquisition, attribution and release limitations

Status: LOCAL_CANDIDATE_VALIDATED; NOT_UPLOADED. This is an acquisition guide, not a claim that the data are already deposited. No DOI or reviewer URL has been assigned.

## Guo et al.: Table S7

Article: Guo et al. (2023), *Deficient butyrate-producing capacity in the gut microbiome is associated with bacterial network disturbances and fatigue symptoms in ME/CFS*, DOI https://doi.org/10.1016/j.chom.2023.01.004. Primary full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC10183837/ . In the primary article's copyright/license panel, the explicit notice identifies an open-access article under the **CC BY license**, linked to **http://creativecommons.org/licenses/by/4.0/** (canonical https://creativecommons.org/licenses/by/4.0/). This journal article is the evidence used here. The different 2021 medRxiv preprint's CC BY-NC-ND notice is not the license used for this supplement. The NIHMS author-manuscript label alone was not treated as permission.

Use the article's Supporting Information **Table S7** (Excel). Official PMC attachment route: https://pmc.ncbi.nlm.nih.gov/articles/instance/10183837/bin/NIHMS1884352-supplement-Table_S7.xlsx . The existing frozen local filename is `1-s2.0-S193131282300029X-mmc8.xlsx`; size 54,773 bytes; SHA256 `8dff5ff4e31ffeb02f3d08cf2aeff80a1217d595520ab8c898c3bbbda1d69edc`.

The workbook has only the network worksheet Table S7; it is not an individual participant workbook. The unchanged scientific reader uses the three Taxa1/Taxa2/Weight blocks for Common, Control and ME/CFS, with headers at row 26 and records from row 27. It yields Common 297 edges/100 taxa, Control 210/99, ME/CFS 223/100. The local candidate retains the original workbook unchanged and includes article attribution.

## Wallen et al.: Supplementary Data 5 and 6

Article: Wallen et al. (2022), *Metagenomics of Parkinson's disease implicates the gut microbiome in multiple disease mechanisms*, DOI https://doi.org/10.1038/s41467-022-34667-x. Primary full text https://pmc.ncbi.nlm.nih.gov/articles/PMC9663292/ . The copyright/license panel explicitly identifies **Creative Commons Attribution 4.0 International**, https://creativecommons.org/licenses/by/4.0/ . Its third-party-material exception still applies to separately credited material; no exception was identified for the network sheets used here.

From the article's supplementary information, obtain **Supplementary Datasets 1–11**, publisher filename `41467_2022_34667_MOESM4_ESM.xlsx`: https://static-content.springer-cdn.com/esm/art%3A10.1038%2Fs41467-022-34667-x/MediaObjects/41467_2022_34667_MOESM4_ESM.xlsx . The complete frozen local workbook `Wallen_supplementary_datasets.xlsx` is 6,999,937 bytes; SHA256 `3045ec9fe1f03b6c8176b09c6b1bfbb398363de150dd535fa4c05e13bed7a5cc`.

Only Supplementary Data5 and Data6 are required by the Figure4B statistical reader. Row 1 is a legend, row 3 is the header; relevant fields include Species1, Species2, absolute correlation, direction, P and the published association category. V2 removes the other nine worksheets and their unused shared strings. It copies retained worksheet numeric XML unchanged; all **811,116 retained cells** were independently checked equal to the original workbook. This avoids distributing unrelated clinical/participant worksheets and preserves the scientific reader's exact values. The new workbook has a new declared SHA and must not be passed off as the old complete workbook.

`Wallen_etal.xlsx` is a local **derived network edge list**, not a third independent publisher workbook: 4,326 pair/group/r/P records, 299,533 bytes, SHA256 `b7d4fc7fb6a105fe382b524b3d30f871e1b77eb80184f77ccbba96b474fe315e`. The original Figure4B producer checks its pair/group/r/P counts against the official Data5/6 and frozen component tables. Both local full and minimized replays passed these unchanged assertions. Its scientific/source fields were retained; it does not contain individual participant rows.

## Actual download verification and reproducible extraction

These source routes were identified from primary articles. A finite direct acquisition check did **not** verify public attachment bytes: Guo's route returned an HTML challenge with HTTP 200 rather than XLSX, and Wallen's CDN route failed to connect. The failed-download evidence is retained in the author audit, outside this code checkout. Therefore source-URL availability is **NOT_VERIFIED**, not PASS. If the primary attachment is downloaded in a browser, verify it before reuse; do not treat an HTML challenge as an Excel file.

The validated candidate contains the necessary network sheets and attribution. The existing repository reader `analysis/paper_network_comparison/run_original_statistics.py --mode b` performs the original extraction, filtering and comparisons; it does not substitute a newly invented analysis. Run it using the package's relative `paper_network_comparison.local.json`, following `RUN_REPRODUCTION.md`. The original full archive and workbooks remain unchanged outside the new versioned candidate.

## Source provenance and current release authority

The old archive omitted four source snapshots required for frozen identity checks. They have been restored in the local candidate with exact expected SHA256. The stage5b2 historical file and genus converter are available byte-for-byte in fixed public Git history; links and hashes appear in `SOURCE_SNAPSHOT_REQUIREMENTS.tsv`. The author explicitly confirmed publication rights for the older `02_harmonize_external_taxonomy.py` and `run_fastspar.sh` snapshots within the selected minimized v2 package on 27 November 2026; see [the exact-package approval](AUTHOR_RELEASE_AUTHORIZATION_20261127.md). They are provenance snapshots, not the executed statistical entry, and must not be replaced by differently hashed portable variants merely to satisfy a check.

The author also approved the selected package's included GTDB metadata and attributed Guo/Wallen inputs. GitHub Releases is the selected target, but authenticated server write access and actual publication/download verification remain incomplete. This specific distribution approval does not select a blanket project software license or remove upstream attribution obligations. Historical package-internal pending notes are retained as frozen provenance and superseded by the dated approval. No archive has been uploaded in this CSBJ preparation yet.
