# Taxonomic mapping

**FAQ: Why “mapping” and not “assignment”?**  
Taxonomic assignment (matching ASVs/OTUs to taxa) happens before edna2obis. Taxonomic mapping to WoRMS (or GBIF) takes those names and maps them to backbone records so the data can be submitted to OBIS/GBIF.

## WoRMS

- Clean `verbatimIdentification`: split by `;`, remove classifier formatting (see [Classifier formatting](#classifier-formatting)), replace `_ - /` with spaces, trim, remove trailing “sp.”/“spp.” and numbers, drop empty/“unassigned”. `verbatimIdentification` itself is published unchanged.
- If it exists as a species by AphiaID in the local reference database file provided (optionally), look up AphiaID directly and fill fields.
- Otherwise, use WoRMS “Match Names”:
  - Start from the most specific level (ex: species) and move broader only if needed.
  - Keep only records with status “accepted” and add every accepted alternative to the review list.
  - Use the most specific level that returns an accepted record for the mapping (ex: favors a genus match over a class match).
- If an assay is set to skip species, drop the last level before searching.
- If nothing accepted, set `scientificName=incertae sedis` and clear ranks.
- A failed request (timeout, rate limit, or no connection) is retried. If it still fails, the run stops with an error. That name is not written as `incertae sedis`.
- If `higherClassification` was requested and that call still fails, the scientific name is kept, the lineage is left blank, and the HTML report shows a warning. The failed lineage is not cached.
- Fill: `scientificName`, `scientificNameID` (LSID), `taxonRank`, ranks (`kingdom … species`), `nameAccordingTo=WoRMS`, plus `cleanedTaxonomy` and `match_type_debug`.
- Endpoints: AphiaID record; Match Names.

## Classifier formatting

Before matching, WoRMS and GBIF both clean each `verbatimIdentification` the same way: the string is split on `;` into ranks, and the formatting that classifiers and reference databases add to each rank is removed. Only the names sent to WoRMS/GBIF change; `verbatimIdentification` is published as written.

### Supported taxonomic classifier output formats

| Reference database / classifier | Example `verbatimIdentification` | What edna2obis removes |
|---|---|---|
| Plain names (DADA2 `assignTaxonomy`, RDP, QIIME2 classifiers or BLAST/VSEARCH consensus with no prefixes, NCBI, MIDORI) | `Bacteria;Proteobacteria;Gammaproteobacteria;Vibrio` | Nothing; used as is. |
| GTDB | `d__Bacteria;p__Proteobacteria;...;s__Vibrio_harveyi` | `d__ p__ c__ o__ f__ g__ s__` rank prefixes. |
| Greengenes, UNITE | `k__Fungi;p__Ascomycota;...;s__Aspergillus_niger` | `k__ p__ c__ o__ f__ g__ s__` rank prefixes. |
| SILVA with QIIME2-style labels | `d__Bacteria;p__Proteobacteria;...` | Rank prefixes, as above. |
| SILVA, numbered levels (older QIIME exports) | `D_0__Bacteria;D_1__Proteobacteria;...` | `D_0__`, `D_1__`, ... prefixes. |
| SINTAX (VSEARCH/USEARCH) | `d:Bacteria;p:Firmicutes;...` | `d: k: p: c: o: f: g: s: t:` prefixes. SINTAX separates ranks with commas, so convert them to `;` before filling in the taxonomy table. |
| PR2 | `Eukaryota;Cryptophyta:nucl;Dinophyceae_XXX_sp.` | `:nucl :plas :apic :chrom :mito` suffixes; placeholder ranks for unnamed levels (`Cryptophyta_X`, `Dinophyceae_XXX`, `Dinophyceae_XXX_sp.`) are skipped. |

Any single letter followed by `__` is accepted as a rank prefix, not only the letters in the table, so other tools that use the `x__Name` style also work. Prefixes are only removed from the start of a rank.

After the prefixes and suffixes are removed, both WoRMS and GBIF matching also:

- Replace `_`, `-` and `/` with spaces: `Escherichia_coli` → `Escherichia coli`, `Clostridium_sensu_stricto` → `Clostridium sensu stricto`.
- Remove `sp.` / `spp.`: `Vibrio sp.` → `Vibrio`.
- Trim whitespace and drop empty ranks and `unassigned` (GBIF also drops `unknown` and `no hit`).
- WoRMS also removes digits from names.

### Adding another format

Add or edit an entry in `CLASSIFIER_PRESETS` in `src/taxonomic_alignment/classifier_tokens.py`. Each entry lists regular expressions for `prefixes`, `suffixes` and `placeholders`. All entries are applied to every rank, so keep patterns specific enough not to match real taxon names. Update the table above when you add one.

## GBIF

- Clean `verbatimIdentification` as above, including [classifier formatting](#classifier-formatting).
- Try the most specific level first; move broader only if needed.
- For each candidate from the initial lookup, confirm against the GBIF backbone to get a confidence score.
- Choose the highest-confidence accepted match by default; optionally choose by lineage `assignment_score` first when `gbif_use_assignment_score_for_selection` is true. Include accepted candidates and unaccepted/synonym review rows in the review list. If none, set `scientificName=incertae sedis`.
- A failed request is retried. If it still fails, the run stops with an error and that name is not written as `incertae sedis`. Failed requests are not written to `gbif_matches_cache_v4.pkl`. Empty entries in an older `gbif_matches_cache_v3.pkl` are looked up again, because those empties used to mix real non-matches with failed requests.
- If `higherClassification` was requested and the parents call still fails, the scientific name is kept, the lineage is left blank, and the run reports a warning. That name is left out of the cache so the next run can try the lineage again.
- If an assay is set to skip species, drop the last level before searching.
- Cache successful lookups, including genuine non-matches, to speed up future runs. Failed requests are not cached.
- Fill: `scientificName`, `taxonID` (e.g., `gbif:<usageKey>`), `taxonRank`, ranks (`kingdom … genus`), `confidence`, optional `higherClassification`, `environment` when available, `nameAccordingTo=GBIF`, plus `cleanedTaxonomy` and `match_type_debug`.
- Endpoints: name_lookup; name_backbone; name_usage parents.

## Settings that affect matching

- `taxonomic_api_source`: `"WoRMS"` or `"GBIF"`
- `assays_to_skip_species_match`: assays where species level is ignored
- Per-assay maximum depth: inferred from your inputs; used for species skipping
- GBIF candidate limit and caching
- `gbif_use_assignment_score_for_selection`: GBIF only. If true, lineage `assignment_score` is used before GBIF confidence when choosing `selected_match`
- `gbif_return_higher_classification`: GBIF only. If true, calls the parents endpoint and includes `higherClassification`
- Local reference database (WoRMS only) for fast AphiaID lookups
- `worms_return_higher_classification`: WoRMS only. If true, looks up each matched taxon's classification and includes `higherClassification` (see below)

### WoRMS `higherClassification` lookups

With `worms_return_higher_classification: true`, edna2obis makes one WoRMS request per unique matched taxon, up to 6 at a time.

- **Cache:** results are saved to `worms_higherClassification_cache.pkl` in your `output_dir` (`outputs/` by default), shared by every run. The cache is written every 50 lookups and again if the run stops, so an interrupted or failed run keeps its progress and a rerun only fetches what is missing. Caches left in a run's own folder by earlier versions are read and merged in.
- **Unresponsive WoRMS:** each request gives up after 30 s without data and is retried 3 times. After 10 failures in a row, edna2obis assumes WoRMS is down and stops making lookups. The run still finishes, with `higherClassification` blank for the taxa it couldn't look up, and a warning in the log says how many. Rerun later to fill them in.

Also writes `taxa_mapping_INFO_<API>.xlsx` (sheet `taxa_mapping_INFO`). One row can appear per candidate match, not only the match used in the occurrence file.

## `taxa_mapping_INFO` columns

**Important column!** `selected_match` is True on the row the pipeline treats as the official mapping for each `verbatimIdentification` (the one reflected in the occurrence file). For `taxamapper.py`-only runs, it is True on the row that *would* be chosen in the full pipeline. When you summarize results, **filter on** `selected_match` **= TRUE**; other mapping rows exist for transparency and QA.

Columns are ordered with `selected_match` immediately after `cleanedTaxonomy` in the `.xlsx` file.

| Column                 | Meaning                                                                                                                                                                                                                               |
| ---------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| verbatimIdentification | Original taxonomic string from your data before matching.                                                                                                                                                                             |
| cleanedTaxonomy        | Normalized / cleaned version of verbatimIdentification (what is actually used for API lookup).                                                                                                                                         |
| selected_match         | **Indicates the taxonomic mapping!** True only on the chosen mapping row for that `verbatimIdentification` (occurrence file in full pipeline; same rule for taxamapper-only output). False on alternate candidate rows kept for review. |
| ambiguous              | WoRMS and GBIF. True when more than one candidate mapping was found for this verbatim string.                                                                                                                                         |
| replaced_unaccepted    | WoRMS and GBIF. True when an unaccepted/synonym name was resolved to an accepted valid name.                                                                                                                                          |
| unaccepted_match       | WoRMS and GBIF. True when the mapping in that row is an unaccepted/synonym name shown for comparison.                                                                                                                                 |
| ranks_matched          | WoRMS and GBIF. Number of taxonomic ranks given in your verbatimIdentification that matched the candidate classification.                                                                                                             |
| ranks_provided         | WoRMS and GBIF. Number of taxonomic ranks given in your verbatimIdentification for that taxonomy.                                                                                                                                     |
| assignment_score       | WoRMS and GBIF. Ratio of ranks_matched / ranks_provided.                                                                                                                                                                              |
| environment            | WoRMS and GBIF habitat labels when available. GBIF habitat values come from GBIF usage data and may be coarser than WoRMS.                                                                                                            |
| scientificName         | Scientific name for this candidate row from the backbone.                                                                                                                                                                             |
| confidence             | GBIF only. Assignment confidence score from 0 to 100.                                                                                                                                                                                 |
| taxonRank              | Rank of scientificName assigned.                                                                                                                                                                                                      |
| scientificNameID       | WoRMS only. LSID for the taxon.                                                                                                                                                                                                       |
| taxonID                | GBIF only. Backbone taxonomic identifier.                                                                                                                                                                                             |
| higherClassification   | WoRMS and optionally GBIF. Pipe-separated lineage. GBIF uses the name_usage parents endpoint when `gbif_return_higher_classification` is true.                                                                                        |
| kingdom                | Darwin Core kingdom.                                                                                                                                                                                                                  |
| phylum                 | Darwin Core phylum.                                                                                                                                                                                                                   |
| class                  | Darwin Core class.                                                                                                                                                                                                                    |
| order                  | Darwin Core order.                                                                                                                                                                                                                    |
| family                 | Darwin Core family.                                                                                                                                                                                                                   |
| genus                  | Darwin Core genus.                                                                                                                                                                                                                    |
| match_type_debug       | Short code for how this row was matched via the API.                                                                                                                                                                                  |
| nameAccordingTo        | Which API you used to assign taxonomy.                                                                                                                                                                                                |
