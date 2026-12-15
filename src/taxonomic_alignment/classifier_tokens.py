"""
Classifier formatting removed from each taxonomy rank before names are matched to WoRMS or GBIF.

Each preset describes the formatting one reference database adds to its taxonomy strings, as
regular expressions. All presets are applied. To support another reference database or token,
add or edit an entry in CLASSIFIER_PRESETS; the patterns are compiled when the module is imported.
Only the names sent to WoRMS/GBIF change; verbatimIdentification is published as is.
"""

import re

CLASSIFIER_PRESETS = {
    # Single-letter rank prefixes followed by two underscores, as written by GTDB, Greengenes, UNITE
    # and SILVA with QIIME2-style labels: "d__Bacteria", "k__Fungi", "s__Vibrio_harveyi".
    # Any letter is accepted (the same rule OceanDNAExplorer uses), not only d/p/c/o/f/g/s.
    'GTDB_Greengenes_SILVA': {
        'prefixes': [r'[a-zA-Z]__'],
    },
    # Older SILVA exports from QIIME 1/2 number the levels: "D_0__Bacteria", "D_5__Vibrio"
    'SILVA_numbered': {
        'prefixes': [r'D_\d+__'],
    },
    # SINTAX single-letter rank prefixes: "d:Bacteria", "k:Fungi", "t:" for strain (VSEARCH manual)
    'SINTAX': {
        'prefixes': [r'[dkpcofgst]:'],
    },
    # PR2 organelle suffixes ("Cryptophyta:nucl", PR2 4.14.0 changelog) and placeholder ranks for
    # unnamed levels ("Cryptophyta_X", "Dinophyceae_XXX", "Dinophyceae_XXX_sp.")
    'PR2': {
        'suffixes': [r':nucl', r':plas', r':apic', r':chrom', r':mito'],
        'placeholders': [r'_X+(_sp\.?)?'],
    },
}


def _compile(kind, template):
    patterns = [p for preset in CLASSIFIER_PRESETS.values() for p in preset.get(kind, [])]
    if not patterns:
        return None
    return re.compile(template.format('|'.join(f'(?:{p})' for p in patterns)))


_PREFIX = _compile('prefixes', r'^(?:{})')
_SUFFIX = _compile('suffixes', r'(?:{})$')
_PLACEHOLDER = _compile('placeholders', r'(?:{})$')


def strip_classifier_tokens(name):
    """
    Remove classifier prefixes and suffixes from one taxonomy rank.
    Returns None for a placeholder rank or a rank that is empty once stripped.
    """
    name = str(name).strip()
    if _PREFIX:
        name = _PREFIX.sub('', name)
    if _SUFFIX:
        name = _SUFFIX.sub('', name)
    name = name.strip()
    if not name or (_PLACEHOLDER and _PLACEHOLDER.search(name)):
        return None
    return name
