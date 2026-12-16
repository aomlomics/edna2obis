import csv
import os
from xml.dom import minidom
from xml.etree.ElementTree import Element, SubElement, tostring

from .term_uris import (
    DNA_DERIVED_ROW_TYPE,
    DWC_TERMS_NS,
    EMOF_ROW_TYPE,
    OCCURRENCE_ROW_TYPE,
    UNPUBLISHED_COLUMNS,
    term_uri,
)


_DWC_TEXT_NS = "http://rs.tdwg.org/dwc/text/"
_DWC_TEXT_SCHEMA = "http://rs.tdwg.org/dwc/text/tdwg_dwc_text.xsd"


def _read_csv_header(csv_path):
    with open(csv_path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        for row in reader:
            if row:
                return [c.strip() for c in row]
    return []


def _has_data(csv_path, column):
    """Return True if any row has a value in the column. Stops at the first one."""
    with open(csv_path, "r", encoding="utf-8-sig", newline="") as f:
        return any((row.get(column) or "").strip() for row in csv.DictReader(f))


def _add_fields(parent, header, row_type, csv_path, reporter):
    """Add a <field> for each column. Columns without a registered term are left out, with a warning."""
    filename = os.path.basename(csv_path)
    unknown = []
    for idx, col in enumerate(header):
        uri = term_uri(col, row_type)
        if uri:
            SubElement(parent, "field", {"index": str(idx), "term": uri})
        else:
            unknown.append(col)
    if unknown and reporter:
        reporter.add_warning(
            f"meta.xml: {filename} has columns that are not terms in its GBIF extension, "
            f"so they will not be published: {', '.join(unknown)}"
        )
    unpublished = [c for c in header if c in UNPUBLISHED_COLUMNS.get(row_type, ()) and _has_data(csv_path, c)]
    if unpublished and reporter:
        reporter.add_warning(
            f"meta.xml: {filename} has data in columns that its GBIF extension doesn't have, "
            f"so it will not be published: {', '.join(unpublished)}"
        )


def _write_pretty_xml(elem, out_path):
    xml_str = minidom.parseString(tostring(elem, encoding="utf-8")).toprettyxml(
        indent="    ", encoding="utf-8"
    )
    with open(out_path, "wb") as f:
        f.write(xml_str)


def create_meta_xml(
    output_dir,
    core_filename,
    extension_filenames=None,
    metadata_filename=None,
    reporter=None,
    core_row_type="Occurrence",
    core_id_term="occurrenceID",
):
    """
    Create a Darwin Core Archive meta.xml for the files in output_dir.

    core_row_type / core_id_term parameterize the DwC-A core so the same builder
    can emit either an Occurrence Core (defaults: "Occurrence" / "occurrenceID")
    or an Event Core ("Event" / "eventID"). Defaults reproduce the historical
    Occurrence-Core output exactly. The extension <coreid> links use core_id_term.
    """
    extension_filenames = extension_filenames or []

    core_path = os.path.join(output_dir, core_filename)
    if not os.path.exists(core_path):
        raise FileNotFoundError(f"Core file not found: {core_path}")

    core_header = _read_csv_header(core_path)
    if not core_header:
        raise ValueError(f"Core file has no header row: {core_path}")

    if core_id_term not in core_header:
        raise ValueError(f"Core file missing required '{core_id_term}' column: {core_path}")

    core_id_idx = core_header.index(core_id_term)

    core_row_type_uri = DWC_TERMS_NS + core_row_type
    archive_attrib = {
        "xmlns": _DWC_TEXT_NS,
        "xmlns:xsi": "http://www.w3.org/2001/XMLSchema-instance",
        "xsi:schemaLocation": f"{_DWC_TEXT_NS} {_DWC_TEXT_SCHEMA}",
    }
    if metadata_filename:
        metadata_path = os.path.join(output_dir, metadata_filename)
        if os.path.exists(metadata_path):
            archive_attrib["metadata"] = metadata_filename

    archive = Element("archive", archive_attrib)

    core = SubElement(
        archive,
        "core",
        {
            "encoding": "UTF-8",
            "fieldsTerminatedBy": ",",
            "linesTerminatedBy": "\\n",
            "fieldsEnclosedBy": '"',
            "ignoreHeaderLines": "1",
            "rowType": core_row_type_uri,
        },
    )
    files = SubElement(core, "files")
    SubElement(files, "location").text = core_filename
    SubElement(core, "id", {"index": str(core_id_idx)})

    _add_fields(core, core_header, core_row_type_uri, core_path, reporter)

    for ext_filename in extension_filenames:
        ext_path = os.path.join(output_dir, ext_filename)
        if not os.path.exists(ext_path):
            continue

        ext_header = _read_csv_header(ext_path)
        if not ext_header:
            continue

        if core_id_term not in ext_header:
            continue

        coreid_idx = ext_header.index(core_id_term)

        if ext_filename.lower().startswith("dna_derived_extension"):
            row_type = DNA_DERIVED_ROW_TYPE
        elif ext_filename.lower().startswith("occurrence"):
            # Only reachable in Event Core mode, where the Occurrence Core becomes an extension.
            row_type = OCCURRENCE_ROW_TYPE
        else:
            row_type = EMOF_ROW_TYPE

        ext = SubElement(
            archive,
            "extension",
            {
                "encoding": "UTF-8",
                "fieldsTerminatedBy": ",",
                "linesTerminatedBy": "\\n",
                "fieldsEnclosedBy": '"',
                "ignoreHeaderLines": "1",
                "rowType": row_type,
            },
        )
        ext_files = SubElement(ext, "files")
        SubElement(ext_files, "location").text = ext_filename
        SubElement(ext, "coreid", {"index": str(coreid_idx)})

        _add_fields(ext, ext_header, row_type, ext_path, reporter)

    out_path = os.path.join(output_dir, "meta.xml")
    _write_pretty_xml(archive, out_path)

    if reporter:
        reporter.add_text(f"Created Darwin Core Archive metafile: {out_path}")

    return out_path

