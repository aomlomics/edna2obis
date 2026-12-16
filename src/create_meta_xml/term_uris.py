"""Term URIs for meta.xml, as registered in GBIF's extension definitions.

GBIF and the IPT recognize a column by its term URI, not by its name, and the terms in one file come from
several vocabularies (Darwin Core, Dublin Core, MIxS, GGBN, MIQE, OBIS). When GBIF publishes a new version
of a definition, update the table from the `name` and `qualName` of each property in its XML file.
"""

DWC_TERMS_NS = "http://rs.tdwg.org/dwc/terms/"

OCCURRENCE_ROW_TYPE = "http://rs.tdwg.org/dwc/terms/Occurrence"
DNA_DERIVED_ROW_TYPE = "http://rs.gbif.org/terms/1.0/DNADerivedData"
EMOF_ROW_TYPE = "http://rs.iobis.org/obis/terms/ExtendedMeasurementOrFact"

# Terms in the Occurrence and Event Cores that are not in the Darwin Core namespace. All others are.
# https://rs.gbif.org/core/dwc_occurrence_2025-07-10.xml
# https://rs.gbif.org/core/dwc_event_2024-02-19.xml
_CORE_TERMS = {
    "type": "http://purl.org/dc/elements/1.1/type",
    "modified": "http://purl.org/dc/terms/modified",
    "language": "http://purl.org/dc/elements/1.1/language",
    "license": "http://purl.org/dc/terms/license",
    "rightsHolder": "http://purl.org/dc/terms/rightsHolder",
    "accessRights": "http://purl.org/dc/terms/accessRights",
    "bibliographicCitation": "http://purl.org/dc/terms/bibliographicCitation",
    "references": "http://purl.org/dc/terms/references",
    "fundingAttribution": "http://rs.tdwg.org/ac/terms/fundingAttribution",
}

# https://rs.gbif.org/extension/gbif/1.0/dna_derived_data_2024-07-11.xml
_DNA_DERIVED_TERMS = {
    "samp_name": "https://w3id.org/mixs/0001107",
    "occurrenceID": "http://rs.tdwg.org/dwc/terms/occurrenceID",
    "project_name": "https://w3id.org/mixs/0000092",
    "experimental_factor": "https://w3id.org/mixs/0000008",
    "samp_taxon_id": "https://w3id.org/mixs/0001320",
    "neg_cont_type": "https://w3id.org/mixs/0001321",
    "pos_cont_type": "https://w3id.org/mixs/0001322",
    "env_broad_scale": "https://w3id.org/mixs/0000012",
    "env_local_scale": "https://w3id.org/mixs/0000013",
    "env_medium": "https://w3id.org/mixs/0000014",
    "subspecf_gen_lin": "https://w3id.org/mixs/0000020",
    "ploidy": "https://w3id.org/mixs/0000021",
    "num_replicons": "https://w3id.org/mixs/0000022",
    "extrachrom_elements": "https://w3id.org/mixs/0000023",
    "estimated_size": "https://w3id.org/mixs/0000024",
    "ref_biomaterial": "https://w3id.org/mixs/0000025",
    "source_mat_id": "https://w3id.org/mixs/0000026",
    "pathogenicity": "https://w3id.org/mixs/0000027",
    "biotic_relationship": "https://w3id.org/mixs/0000028",
    "specific_host": "https://w3id.org/mixs/0000029",
    "host_spec_range": "https://w3id.org/mixs/0000030",
    "host_disease_stat": "https://w3id.org/mixs/0000031",
    "trophic_level": "https://w3id.org/mixs/0000032",
    "propagation": "https://w3id.org/mixs/0000033",
    "encoded_traits": "https://w3id.org/mixs/0000034",
    "rel_to_oxygen": "https://w3id.org/mixs/0000015",
    "isol_growth_condt": "https://w3id.org/mixs/0000003",
    "samp_collec_device": "https://w3id.org/mixs/0000002",
    "samp_collec_method": "https://w3id.org/mixs/0001225",
    "samp_mat_process": "https://w3id.org/mixs/0000016",
    "size_frac": "https://w3id.org/mixs/0000017",
    "samp_size": "https://w3id.org/mixs/0000001",
    "samp_vol_we_dna_ext": "https://w3id.org/mixs/0000111",
    "source_uvig": "https://w3id.org/mixs/0000035",
    "virus_enrich_appr": "https://w3id.org/mixs/0000036",
    "nucl_acid_ext": "https://w3id.org/mixs/0000037",
    "nucl_acid_amp": "https://w3id.org/mixs/0000038",
    "lib_size": "https://w3id.org/mixs/0000039",
    "lib_reads_seqd": "https://w3id.org/mixs/0000040",
    "lib_layout": "https://w3id.org/mixs/0000041",
    "lib_vector": "https://w3id.org/mixs/0000042",
    "lib_screen": "https://w3id.org/mixs/0000043",
    "target_gene": "https://w3id.org/mixs/0000044",
    "target_subfragment": "https://w3id.org/mixs/0000045",
    "pcr_primers": "https://w3id.org/mixs/0000046",
    "mid": "https://w3id.org/mixs/0000047",
    "adapters": "https://w3id.org/mixs/0000048",
    "pcr_cond": "https://w3id.org/mixs/0000049",
    "seq_meth": "https://w3id.org/mixs/0000050",
    "seq_quality_check": "https://w3id.org/mixs/0000051",
    "chimera_check": "https://w3id.org/mixs/0000052",
    "tax_ident": "https://w3id.org/mixs/0000053",
    "assembly_qual": "https://w3id.org/mixs/0000056",
    "assembly_name": "https://w3id.org/mixs/0000057",
    "assembly_software": "https://w3id.org/mixs/0000058",
    "annot": "https://w3id.org/mixs/0000059",
    "number_contig": "https://w3id.org/mixs/0000060",
    "feat_pred": "https://w3id.org/mixs/0000061",
    "ref_db": "https://w3id.org/mixs/0000062",
    "sim_search_meth": "https://w3id.org/mixs/0000063",
    "tax_class": "https://w3id.org/mixs/0000064",
    "_16s_recover": "https://w3id.org/mixs/0000065",
    "_16s_recover_software": "https://w3id.org/mixs/0000066",
    "trnas": "https://w3id.org/mixs/0000067",
    "trna_ext_software": "https://w3id.org/mixs/0000068",
    "compl_score": "https://w3id.org/mixs/0000069",
    "compl_software": "https://w3id.org/mixs/0000070",
    "compl_appr": "https://w3id.org/mixs/0000071",
    "contam_score": "https://w3id.org/mixs/0000072",
    "contam_screen_input": "https://w3id.org/mixs/0000005",
    "contam_screen_param": "https://w3id.org/mixs/0000073",
    "decontam_software": "https://w3id.org/mixs/0000074",
    "sort_tech": "https://w3id.org/mixs/0000075",
    "single_cell_lysis_appr": "https://w3id.org/mixs/0000076",
    "single_cell_lysis_prot": "https://w3id.org/mixs/0000054",
    "wga_amp_appr": "https://w3id.org/mixs/0000055",
    "wga_amp_kit": "https://w3id.org/mixs/0000006",
    "bin_param": "https://w3id.org/mixs/0000077",
    "bin_software": "https://w3id.org/mixs/0000078",
    "reassembly_bin": "https://w3id.org/mixs/0000079",
    "mag_cov_software": "https://w3id.org/mixs/0000080",
    "vir_ident_software": "https://w3id.org/mixs/0000081",
    "pred_genome_type": "https://w3id.org/mixs/0000082",
    "pred_genome_struc": "https://w3id.org/mixs/0000083",
    "detec_type": "https://w3id.org/mixs/0000084",
    "otu_class_appr": "https://w3id.org/mixs/0000085",
    "otu_seq_comp_appr": "https://w3id.org/mixs/0000086",
    "otu_db": "https://w3id.org/mixs/0000087",
    "host_pred_appr": "https://w3id.org/mixs/0000088",
    "host_pred_est_acc": "https://w3id.org/mixs/0000089",
    "url": "https://w3id.org/mixs/0000091",
    "sop": "https://w3id.org/mixs/0000090",
    "pcr_primer_forward": "http://rs.gbif.org/terms/pcr_primer_forward",
    "pcr_primer_reverse": "http://rs.gbif.org/terms/pcr_primer_reverse",
    "pcr_primer_name_forward": "http://rs.gbif.org/terms/pcr_primer_name_forward",
    "pcr_primer_name_reverse": "http://rs.gbif.org/terms/pcr_primer_name_reverse",
    "pcr_primer_reference": "http://rs.gbif.org/terms/pcr_primer_reference",
    "DNA_sequence": "http://rs.gbif.org/terms/dna_sequence",
    "concentration": "http://data.ggbn.org/schemas/ggbn/terms/concentration",
    "concentrationUnit": "http://data.ggbn.org/schemas/ggbn/terms/concentrationUnit",
    "methodDeterminationConcentrationAndRatios": "http://data.ggbn.org/schemas/ggbn/terms/methodDeterminationConcentrationAndRatios",
    "ratioOfAbsorbance260_230": "http://data.ggbn.org/schemas/ggbn/terms/ratioOfAbsorbance260_230",
    "ratioOfAbsorbance260_280": "http://data.ggbn.org/schemas/ggbn/terms/ratioOfAbsorbance260_280",
    "annealingTemp": "http://rs.gbif.org/terms/miqe/annealingTemp",
    "annealingTempUnit": "http://rs.gbif.org/terms/miqe/annealingTempUnit",
    "probeReporter": "http://rs.gbif.org/terms/miqe/probeReporter",
    "probeQuencher": "http://rs.gbif.org/terms/miqe/probeQuencher",
    "ampliconSize": "http://rs.gbif.org/terms/miqe/ampliconSize",
    "thresholdQuantificationCycle": "http://rs.gbif.org/terms/miqe/thresholdQuantificationCycle",
    "baselineValue": "http://rs.gbif.org/terms/miqe/baselineValue",
    "quantificationCycle": "http://rs.gbif.org/terms/miqe/quantificationCycle",
    "automaticThresholdQuantificationCycle": "http://rs.gbif.org/terms/miqe/automaticThresholdQuantificationCycle",
    "automaticBaselineValue": "http://rs.gbif.org/terms/miqe/automaticBaselineValue",
    "contaminationAssessment": "http://rs.gbif.org/terms/miqe/contaminationAssessment",
    "partitionVolume": "http://rs.gbif.org/terms/miqe/partitionVolume",
    "partitionVolumeUnit": "http://rs.gbif.org/terms/miqe/partitionVolumeUnit",
    "estimatedNumberOfCopies": "http://rs.gbif.org/terms/miqe/estimatedNumberOfCopies",
    "amplificationReactionVolume": "http://rs.gbif.org/terms/miqe/amplificationReactionVolume",
    "amplificationReactionVolumeUnit": "http://rs.gbif.org/terms/miqe/amplificationReactionVolumeUnit",
    "pcr_analysis_software": "http://rs.gbif.org/terms/miqe/pcr_analysis_software",
    "experimentalVariance": "http://rs.gbif.org/terms/miqe/experimentalVariance",
    "pcr_primer_lod": "http://rs.gbif.org/terms/miqe/pcr_primer_lod",
    "pcr_primer_loq": "http://rs.gbif.org/terms/miqe/pcr_primer_loq",
    # FAIRe spells samp_collec_device with a "t"
    "samp_collect_device": "https://w3id.org/mixs/0000002",
    # Not in the extension, so the IPT ignores it
    "eventID": DWC_TERMS_NS + "eventID",
}

# https://rs.gbif.org/extension/obis/extended_measurement_or_fact_2023-08-28.xml
_EMOF_TERMS = {
    "measurementID": "http://rs.tdwg.org/dwc/terms/measurementID",
    "occurrenceID": "http://rs.tdwg.org/dwc/terms/occurrenceID",
    "measurementType": "http://rs.tdwg.org/dwc/terms/measurementType",
    "measurementTypeID": "http://rs.iobis.org/obis/terms/measurementTypeID",
    "measurementValue": "http://rs.tdwg.org/dwc/terms/measurementValue",
    "measurementValueID": "http://rs.iobis.org/obis/terms/measurementValueID",
    "measurementAccuracy": "http://rs.tdwg.org/dwc/terms/measurementAccuracy",
    "measurementUnit": "http://rs.tdwg.org/dwc/terms/measurementUnit",
    "measurementUnitID": "http://rs.iobis.org/obis/terms/measurementUnitID",
    "measurementDeterminedDate": "http://rs.tdwg.org/dwc/terms/measurementDeterminedDate",
    "measurementDeterminedBy": "http://rs.tdwg.org/dwc/terms/measurementDeterminedBy",
    "measurementMethod": "http://rs.tdwg.org/dwc/terms/measurementMethod",
    "measurementRemarks": "http://rs.tdwg.org/dwc/terms/measurementRemarks",
    # Not in the extension, so the IPT ignores them (see UNPUBLISHED_COLUMNS)
    "eventID": DWC_TERMS_NS + "eventID",
    "verbatimMeasurementType": DWC_TERMS_NS + "verbatimMeasurementType",
}

# Darwin Core terms that edna2obis writes but the extension doesn't have, so their data is not published.
# eventID is left out because nothing is lost: the core file has it too.
UNPUBLISHED_COLUMNS = {
    EMOF_ROW_TYPE: {"verbatimMeasurementType"},
}

# Lookups ignore case: edna2obis writes DNA_sequence, GBIF registers dna_sequence.
_EXTENSION_TERMS = {
    DNA_DERIVED_ROW_TYPE: {k.lower(): v for k, v in _DNA_DERIVED_TERMS.items()},
    EMOF_ROW_TYPE: {k.lower(): v for k, v in _EMOF_TERMS.items()},
}


def term_uri(column, row_type):
    """Return the URI for a column, or None if the extension has no such term."""
    if row_type in _EXTENSION_TERMS:
        return _EXTENSION_TERMS[row_type].get(column.lower())
    return _CORE_TERMS.get(column, DWC_TERMS_NS + column)
