"""Translate built-in UI text; caller-owned values never enter the catalog."""
import csv
import os
from pathlib import Path
import sys

_language = None
_catalog = None


def language():
    value = _language if _language is not None else os.environ.get('TRANSCRIPTOME_KIT_LANG', 'zh')
    if value not in ('zh', 'en'):
        raise ValueError('TRANSCRIPTOME_KIT_LANG / --lang must be zh or en')
    return value


def configure(argv=None):
    """Accept --lang anywhere, including after a subcommand, without changing data."""
    global _language
    args = list(sys.argv[1:] if argv is None else argv)
    rest = []
    _language = None
    i = 0
    while i < len(args):
        item = args[i]
        if item == '--':
            rest.extend(args[i:])
            break
        if item == '--lang':
            i += 1
            if i == len(args):
                raise ValueError('--lang requires zh or en')
            _language = args[i]
        elif item.startswith('--lang='):
            _language = item.split('=', 1)[1]
        else:
            rest.append(item)
        i += 1
    language()
    return rest


def tr(source):
    global _catalog
    if _catalog is None:
        with (Path(__file__).parent / 'locales/messages.tsv').open(encoding='utf-8', newline='') as handle:
            _catalog = {row['source']: row for row in csv.DictReader(handle, delimiter='\t')}
    row = _catalog.get(source)
    return row[language()] if row else source
