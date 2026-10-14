"""Prepare real pancreas cohorts for pipeline validation, preserving sample audit."""
import argparse
import csv
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'skills/geo-data-guide/scripts'))
from geo_data import read_metadata

COHORTS = ('GSE15471', 'GSE16515', 'GSE62452')
FIELDS = ('sample', 'dataset', 'group', 'subject', 'title', 'age', 'sex',
          'grade', 'stage', 'survival_months', 'survival_status')


def prepare(data, out):
    out.mkdir(parents=True, exist_ok=True)
    all_rows, audit = [], []
    for gse in COHORTS:
        records, _ = read_metadata(data / f'{gse}_series_matrix.txt.gz')
        rows = []
        seen = set()
        for r in records:
            title = r['title']
            if gse == 'GSE15471':
                group = {'normal': 'normal', 'tumor': 'tumor'}[r['sample']]
                patient = r['patient']
                included = not title.endswith('_rep')
                reason = '' if included else 'technical replicate; retain primary array'
            elif gse == 'GSE16515':
                group = {'Normal Tissue in Pancreatic Cancer Sample': 'normal',
                         'Tumor Tissue in Pancreatic Cancer Sample': 'tumor'}[r['tissue']]
                match = re.fullmatch(r'Pancreatic Sample (\d*)-(Tumor|Normal)', title)
                assert match, title
                patient = match[1] or r['geo_accession']
                included, reason = True, ''
            else:
                group = {'Pancreatic tumor': 'tumor', 'adjacent pancreatic non-tumor': 'normal'}[r['tissue']]
                match = re.match(r'^(E\d+)', title)
                patient = f'E{int(match[1][1:])}' if match else r['geo_accession']
                included, reason = True, ''
            row = dict(sample=r['geo_accession'], dataset=gse, group=group,
                       subject=f'{gse}:{patient}', title=title,
                       age=r.get('age', ''), sex=r.get('sex', ''),
                       grade=r.get('grading', ''), stage=r.get('stage', ''),
                       survival_months=r.get('survival_months', ''),
                       survival_status=r.get('survival_status', ''))
            group_included = included and (gse != 'GSE62452' or match is not None)
            audit.append(dict(row, included=included, group_included=group_included,
                              exclusion_reason=reason if included else reason,
                              group_exclusion_reason='' if group_included else (reason or 'patient pairing not explicit in numeric title')))
            if not included:
                continue
            key = (row['subject'], group)
            assert key not in seen, f'duplicate biological observation: {key}'
            seen.add(key)
            # Unknown grade/stage remain missing, never manufacture an ordinal value.
            if row['grade'] == 'Gx': row['grade'] = ''
            if row['stage'] == '>IIB': row['stage'] = ''
            for field in ('survival_months', 'survival_status'):
                if row[field] == '?': row[field] = ''
            rows.append(row)
        all_rows.extend(rows)
        write(out / f'{gse}_clinical.csv', rows, FIELDS)
        group_samples = {r['sample'] for r in audit if r['dataset'] == gse and r['group_included']}
        samples = {r['sample'] for r in rows}
        source = data / f'{gse}-microarray/{gse}.csv'
        with source.open(encoding='utf-8-sig', newline='') as src, (out / f'{gse}.csv').open('w', encoding='utf-8', newline='') as dst, (out / f'tumor_{gse}.csv').open('w', encoding='utf-8', newline='') as td:
            reader, writer = csv.reader(src), csv.writer(dst)
            header = next(reader)
            columns = [0] + [i for i, name in enumerate(header) if name in group_samples]
            tumors = {r['sample'] for r in rows if r['group'] == 'tumor'}
            tcols = [0] + [i for i, name in enumerate(header) if name in tumors]
            assert len(columns)-1 == len(group_samples) and len(tcols)-1 == len(tumors)
            twriter = csv.writer(td)
            twriter.writerow([header[i] for i in tcols])
            writer.writerow([header[i] for i in columns])
            for line in reader:
                writer.writerow([line[i] for i in columns])
                twriter.writerow([line[i] for i in tcols])
        print(gse, len(group_samples), 'group samples,', len(tumors), 'tumors for clinical network')
    assert len({r['sample'] for r in all_rows}) == len(all_rows)
    write(out / 'clinical.csv', all_rows, FIELDS)
    write(out / 'groups.csv', all_rows, ('sample', 'group'))
    write(out / 'sample_audit.csv', audit, (*FIELDS, 'included', 'group_included', 'exclusion_reason', 'group_exclusion_reason'))


def write(path, rows, fields):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--data', type=Path, default=ROOT / '.local/validation-data')
    parser.add_argument('--out', type=Path, default=ROOT / 'test-output/wgcna/cohorts')
    args = parser.parse_args()
    prepare(args.data, args.out)
