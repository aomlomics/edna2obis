"""
Classifier formatting removed from each taxonomy rank before names are matched to WoRMS or GBIF.

Each preset describes the formatting one reference database adds to its taxonomy strings, as
regular expressions. All presets are applied. To support another reference database or token,
add or edit an entry in CLASSIFIER_PRESETS; the patterns are compiled when the module is imported.
Only the names sent to WoRMS/GBIF change; verbatimIdentification is published as is.
"""

import re

CLASSIFIER_PRESETS = {
    # SILVA rank prefixes: "d__Bacteria", "p__Proteobacteria"
    'SILVA': {
        'prefixes': [r'[dpcofgs]__'],
    },
    # SINTAX single-letter rank prefixes: "d:Bacteria", "k:Fungi", "t:" for strain (VSEARCH manual)
    'SINTAX': {
        'prefixes': [r'[dkpcofgst]:'],
    },
    # UNITE (QIIME release) rank prefixes: "k__Fungi", "s__Alternaria_planifunda". Its species
    # hypothesis rank ("sh__SH1206915.10FU") is not a name, and "unidentified" marks a missing rank
    # ("f__unidentified"), so both are skipped.
    'UNITE': {
        'prefixes': [r'[kpcofgs]__'],
        'skip_ranks': [r'sh__\S+', r'unidentified'],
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
_SKIP_RANK = _compile('skip_ranks', r'^(?:{})$')


def strip_classifier_tokens(name):
    """
    Remove classifier prefixes and suffixes from one taxonomy rank.
    Returns None for a placeholder or skipped rank, or a rank that is empty once stripped.
    """
    name = str(name).strip()
    if _PREFIX:
        name = _PREFIX.sub('', name)
    if _SUFFIX:
        name = _SUFFIX.sub('', name)
    name = name.strip()
    if not name or (_PLACEHOLDER and _PLACEHOLDER.search(name)) or (_SKIP_RANK and _SKIP_RANK.match(name)):
        return None
    return name
