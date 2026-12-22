# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [6.1.1] - 2026-12-22

## Fixed

- Restored missing descriptions for hybrid MIBiG classes in the SanntiS study summary ([PR #86](https://github.com/EBI-Metagenomics/assembly-analysis-pipeline/pull/86)).

## [6.1.0] - 2026-11-10

### Added

- Publish raw KOfam HMMER hits as `{id}/functional-annotation/kegg/{id}_ko_hits.tblout.gz` and `{id}/functional-annotation/kegg/{id}_ko_hits.domtblout.gz`
- Added the decontamination reference accession to the MultiQC report (PR #68).
- Added a pipeline schema diagram (`schema.png` and `schema.svg`) (PR #69).
- Documented the attributes of the GFF 9th column in `docs/output.md` (PR #71).
- Added the predicted CDS GFF (`proteins_gff`) to the VIRify downstream samplesheet. This samplesheet format requires VIRify > v4.0.0.

### Changed

- Remove per-chunk HMMER comment headers and footers from published KO hit tables, omitting run-specific paths, timestamps and command lines while preserving all hit rows (PR #72).
- Upgraded Genome Properties to version [v2.1.0](https://github.com/EBI-Metagenomics/genome-properties/releases/tag/v2.1.0) (PR #67)
- Published the extracted rRNA sequences in `{id}/rnas/` instead of `{id}/taxonomy/` (PR #67).
- Upgraded run_dbCAN to 5.2.9 and the default `--dbcan_database_version` to `v5-2_9-13-2025`. run_dbCAN now reads compressed inputs (PR #70).
- Set the InterProScan JVM heap to half of the task memory, so the native tools have memory too (PR #70).
- Replaced the two tabix steps of the annotation summary GFF with one `htslib/bgziptabix` step. It writes the `.gff.gz`, `.gzi` and `.csi` files (PR #73).
- Upgraded the combined gene caller. The predicted CDS GFF is now sorted by contig and start position.
- Upgraded mgnify-pipelines-toolkit to 1.5.6 (PR #74).
- Changed the VIRify downstream samplesheet header to `id,assembly,proteins_faa,proteins_gff`.

### Fixed

- Restore KOfam-specific `--cut_ga` threshold reporting. Weak matches below the embedded profile gathering cutoffs no longer contribute to KO counts, contig annotations, KEGG module completeness or DRAM inputs. Published raw KO tables now contain HMMER output after gathering-threshold filtering (PR #72).
- Generate KO summaries from reported domain hits and count unique protein–KO pairs, matching MGnify pipeline-v5's assignment and counting rules. Parse all concatenated tables and gzip members regardless of chunk order; previously only the first nonempty chunk was parsed (PR #72).
- Count distinct proteins per entry in the InterPro and Pfam summaries, matching MGnify pipeline-v5. Previously, each InterProScan match was counted, so a protein with more than one match to the same entry was counted more than once.
- Upgraded SanntiS to [0.9.6](https://github.com/Finn-Lab/SanntiS/releases/tag/0.9.6). In `--is_protein` mode, SanntiS now sorts the CDSs by genomic position before prediction. Previously, it used the order of the proteins in the FASTA file, which could give wrong BGC regions when the file was not in genomic order.
- Fixed the KO, Pfam and CAZy columns of the DRAM-distill input, so DRAM 1.3.5 reads all the annotations:
  - The KOs of a contig are now separated by `,`. Previously, they were separated by `; `, and DRAM read them as one KO.
  - The Pfam accessions now have a placeholder version (`[PF00005.0]`), because the DRAM regex does not match accessions without a version. DRAM removes the version.
  - The CAZy families of all the proteins on a contig are now kept. Previously, each protein replaced the families of the previous protein on the same contig.

## [6.0.5] - 2026-07-27

### Changed

- Increased minimap2 memory for host decontamination to 120GB and set `maxRetries` to 2 for both host and human decontamination minimap2 alignment steps, as the previous bump in [#64](https://github.com/EBI-Metagenomics/assembly-analysis-pipeline/pull/64) was still not enough for some genomes.

## [6.0.3] - 2026-06-26

### Changed

- Increased the runtime and memory minimap2_align uses by default.

## [6.0.2] - 2026-04-24

### Fixed

- Fixed RHEA annotation output to parse `contig_id` values correctly from protein identifiers and standardised the output header and `top_hit` values.

## [6.0.1] - 2026-04-15

### Added

- Added repository instructions for coding agents in `AGENTS.md`.
- Added an `nf-test` covering EggNOG annotation TSV concatenation.

### Changed

- Switched merged EggNOG annotation TSV generation to `csvtk concat` so the combined output keeps a single preserved header and remains compressed as `tsv.gz`.

### Fixed

- Fixed duplicated header rows appearing in concatenated EggNOG annotation TSV outputs.

## [6.0.0] - 2026-03-13

### Added

- First stable release of the MGnify metagenome assembly analysis pipeline.
- Added support for optional FIRE downloads, contig renaming, assembly QC, and optional decontamination before downstream analysis.
- Added RNA detection, combined gene calling, contig taxonomic classification, and per-assembly taxonomy visualisation.
- Added the functional annotation workflow covering InterProScan, EggNOG-mapper, dbCAN, KEGG orthologs, RHEA reactions, GO/GOslim, and Pfam summaries.
- Added pathways and systems analyses with SANNTIS, antiSMASH, KEGG modules, Genome Properties, and DRAM distillation.
- Added consolidated annotation summaries, GFF3 validation, MultiQC reporting, and downstream samplesheet generation.

### Changed

- Promoted the pipeline from the `6.0.0` beta and release-candidate series to the first stable `6.0.0` release.
- Reworked chunking and resource tuning across functional annotation and pathway modules to improve runtime and memory behaviour on large assemblies.
- Updated core tooling and shared modules throughout the release-candidate cycle, including InterProScan, antiSMASH 8, dbCAN/easySubstrate, and the combined gene caller.

### Fixed

- Fixed multiple edge cases in annotation summarisation and GFF generation, including empty-output handling and no-hit cases.
- Fixed downstream workflows to consistently use QC-filtered and decontaminated contigs.
- Fixed reporting and published outputs across MultiQC, downstream samplesheets, and compressed summary files.

[unreleased]: https://github.com/ebi-metagenomics/assembly-analysis-pipeline/compare/v6.1.0...HEAD
[6.1.0]: https://github.com/ebi-metagenomics/assembly-analysis-pipeline/compare/6.0.5...v6.1.0
[6.0.5]: https://github.com/ebi-metagenomics/assembly-analysis-pipeline/compare/v6.0.3...6.0.5
[6.0.3]: https://github.com/ebi-metagenomics/assembly-analysis-pipeline/compare/v6.0.2...v6.0.3
[6.0.2]: https://github.com/ebi-metagenomics/assembly-analysis-pipeline/compare/v6.0.1...v6.0.2
[6.0.1]: https://github.com/ebi-metagenomics/assembly-analysis-pipeline/compare/v6.0.0...060b74274e5a3fcf92fdf76040f95770a5f848c6
[6.0.0]: https://github.com/ebi-metagenomics/assembly-analysis-pipeline/releases/tag/v6.0.0
