# Changelog

All notable changes to edna2obis are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/).
See [docs/RELEASING.md](docs/RELEASING.md) for how releases are made.

## [Unreleased]

### Fixed
- `meta.xml` uses the term URIs registered by GBIF. Before, the IPT could not map `license`, `bibliographicCitation` or most DNA derived columns. `eMoF.csv` is now declared as OBIS's `ExtendedMeasurementOrFact`, so `measurementTypeID` and `measurementUnitID` are mapped. The report warns about columns that won't be published because the extension doesn't have them, such as `verbatimMeasurementType` in the eMoF. (#48)

## [4.1.0] - 2026-12-10

### Added
- WoRMS and GBIF matching remove any single-letter rank prefix followed by two underscores (`k__Fungi` from Greengenes and UNITE, `t__`, ...), not only `d p c o f g s`, and the numbered SILVA prefixes `D_0__`, `D_1__`, ... This covers every taxonomy format OceanDNAExplorer reads.
- [docs/taxonomic-mapping.md](docs/taxonomic-mapping.md) lists the supported taxonomic classifier output formats and how they compare with OceanDNAExplorer's parsing.
- `python main.py --config <file>` (`-c`) runs with any config file, without editing `config.yaml`'s `run_config_path`. `python main.py --help` lists the options.
- `src/taxonomic_alignment/classifier_tokens.py`: presets (`CLASSIFIER_PRESETS`) for the formatting reference databases add to taxonomy ranks, shared by WoRMS and GBIF matching. Add an entry there to handle another reference database.

### Changed
- WoRMS `higherClassification` cache (`worms_higherClassification_cache.pkl`) now lives in `output_dir` (`outputs/` by default) and is shared by all runs, instead of each run's own folder. Existing per-run caches are merged in automatically.

### Fixed
- Event Core: `sampleSizeValue` and `sampleSizeUnit` are now written to each library event instead of the sample event. They are per-library read counts, so samples with several libraries got only the first library's count and the others were lost.
- Event Core: date, coordinates, depth, locality, license and other shared fields are now written to library events as well as sample events. Occurrences link to the library event and GBIF does not copy values from parent events, so those occurrences would have had no date or location there.
- Event Core: a `lib_id` linked to more than one `samp_name` now stops the run with an error naming the affected IDs. Before, one sample was kept and the others were dropped without a message.
- Event Core: a warning now names the columns and example events when occurrence rows for the same sample or library have different values. The first non-blank value is still the one written.
- Event Core errors now stop the run when `split_output_by_short_name` is `false`. Before, they were reported as a `meta.xml` warning and the run finished without a valid archive.
- `dwc_core_type` is back in `config.yaml` and added to both example configs. It was lost in a merge; the default is still `occurrence`.
- WoRMS `higherClassification` lookups could hang for close to an hour per taxon when WoRMS was unresponsive (pyworms waits 300 s and retries 10 times). They now time out after 30 s, retry 3 times, and stop after 10 failures in a row, warning how many taxa were left blank.
- The `higherClassification` cache is saved as lookups complete and when a run is interrupted, so stopped runs keep their progress.
- GBIF matching works with pygbif 0.6.6 and later, which call GBIF's v2 match service. edna2obis now asks it for the GBIF Backbone checklist and converts the response to the v1 layout, so results match older pygbif. The `pygbif<=0.6.5` pin stays for now.
- WoRMS matching now removes SILVA rank prefixes (`d__`, `p__`, ...) before looking names up, as GBIF matching already did. Before, every rank of a SILVA taxonomy string was sent as e.g. `d Bacteria` and nothing matched, so all 16S records became `incertae sedis`.
- WoRMS and GBIF matching remove PR2 organelle suffixes (`:nucl`, `:plas`, `:apic`, `:chrom`, `:mito`) and skip PR2 placeholder ranks (`Cryptophyta_X`, `Dinophyceae_XXX_sp.`), which were sent as names and failed.
- WoRMS and GBIF matching remove SINTAX rank prefixes (`d:Bacteria`, `p:Firmicutes`). SINTAX separates ranks with commas, so these strings need converting to `;` first. `verbatimIdentification` is published unchanged.

## [4.0.1] - 2026-11-24

### Fixed
- WoRMS and GBIF request failures (timeouts, rate limits, or no connection) are retried, then reported as an error. Those names are no longer saved as `incertae sedis` or written into the GBIF match cache, so a later run can try them again. A missing `higherClassification` from a failed lineage request is reported as a warning and is not cached. Empty entries in an older `gbif_matches_cache_v3.pkl` are looked up again.
- GBIF matching failed on every `name_backbone` call with pygbif 0.6.6 or later, because that release moved the call to GBIF's v2 matching service and changed its arguments. `pygbif` is now pinned to `<=0.6.5` in `requirements.txt` and `environment.yml`. Moving the call to the v2 service is the longer-term fix.

## [4.0.0] - 2026-11-16

### Changed
- **Breaking:** renamed directories to drop the version suffix: `src-v3/` → `src/`, `raw-v3/` → `data/example_raw/`, `processed-v3/` → `outputs/`. Update the `raw-v3/` and `processed-v3/` paths in your own config files.
- README restructured around a Quick Start; detailed reference moved to `docs/` (`input-data.md`, `outputs.md`, `taxonomic-mapping.md`, `taxamapper.md`).
- The version is now defined in `src/_version.py` and shown by `python main.py --version`, `python taxamapper.py --version`, the CLI banner and the HTML report.

### Fixed
- README: corrected example config names, eMoF template format (`.tsv`) and required columns, script path, and output file naming.
- `main.py`: eMoF template fallback now points at the bundled `data/example_raw/eMoF_Fields_edna2obis.tsv`.
- Config templates: removed `excel_file` paths that pointed at files not in the repository.
- The final file check no longer alters literal cell text when it rewrites tables.
- Control samples were staying in the abundance table when `samp_name`s are used instead of library IDs.
- Cells are read as `object` instead of string, preserving numbers with leading zeros.

## [3.2.0] - 2026-10-26

### Added
- Event Core output (`dwc_core_type`), including short_name splitting and mixed event/occurrence eMoF linkage.
- Map preview of sample locations in the HTML report.
- HTML report states whether the archive is an Occurrence Core or Event Core.
- Video tutorial link in the README.

### Changed
- Renamed "taxonomic assignment" to "taxonomic mapping" across the repository; `taxa_mapping_INFO_<API>.xlsx` output.
- `meta.xml` is parameterized instead of hard-coding the occurrenceID linkage.
- Cleaner taxamapper CLI output and help text.

### Removed
- `identificationRemarks` from the DNA Derived Extension.

## [3.1.0] - 2026-07-17

### Added
- Bundled example datasets (small and large FAIRe NOAA, generic FAIRe).
- Configurable header rows so input files no longer need to come from FAIReSheets/Tourmaline.
- `venv` + `pip` setup for non-conda users.
- `contacts.yaml` and fuller EML generation, including per-short_name EML.
- WoRMS lineage-consistency heuristic, optional non-marine matches, and unaccepted-match review rows.
- Optional splitting of outputs by `short_name`.

### Changed
- occurrenceIDs include `project_id` and `analysis_run_name` so they are globally unique.
- Much faster eMoF creation; WoRMS worker limit raised from 3 to 10.

### Fixed
- Duplicate warnings/errors in the HTML report, EML scope attribute rejected by IPT, and `selected_match` selection bugs.

## [3.0.0-alpha] - 2025-07-08

First script-based (non-notebook) release with configuration files. Tags `v3.0.1-alpha` and `v3.0.2-alpha` contain README updates only.

## [1.0.0] - 2025-02-18

Notebook-based workflow. See the `legacy-v1` branch.

[Unreleased]: https://github.com/aomlomics/edna2obis/compare/v4.1.0...HEAD
[4.1.0]: https://github.com/aomlomics/edna2obis/compare/v4.0.1...v4.1.0
[4.0.1]: https://github.com/aomlomics/edna2obis/compare/v4.0.0...v4.0.1
[4.0.0]: https://github.com/aomlomics/edna2obis/compare/v3.2.0...v4.0.0
[3.2.0]: https://github.com/aomlomics/edna2obis/compare/v3.1.0...v3.2.0
[3.1.0]: https://github.com/aomlomics/edna2obis/compare/v3.0.2-alpha...v3.1.0
[3.0.0-alpha]: https://github.com/aomlomics/edna2obis/compare/v1.0.0...v3.0.0-alpha
[1.0.0]: https://github.com/aomlomics/edna2obis/releases/tag/v1.0.0
