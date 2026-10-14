"""Run all real-data merge/network combinations; requires prepared cohorts and R."""
import itertools
import argparse
import json
import os
from pathlib import Path
import subprocess
import shutil
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test-output/wgcna'
COHORTS = ('GSE15471', 'GSE16515', 'GSE62452')


def r_environment():
    env = os.environ.copy()
    prefix = ROOT / '.local/validation-r'
    fallback = prefix / ('Scripts/Rscript.exe' if os.name == 'nt' else 'bin/Rscript')
    rscript = env.get('RSCRIPT') or str(fallback if fallback.exists() else 'Rscript')
    if fallback.exists():
        env['PATH'] = os.pathsep.join(str(prefix / p) for p in ('Library/bin', 'Scripts', 'bin')) + os.pathsep + env['PATH']
        env.setdefault('R_LIBS_USER', str(ROOT / '.local/Rlib'))
    tmp = ROOT / '.local/Rtmp'
    tmp.mkdir(parents=True, exist_ok=True)
    for key in ('TMP', 'TEMP', 'TMPDIR'): env[key] = str(tmp)
    for key in ('LC_ALL', 'LC_CTYPE', 'LC_COLLATE', 'LC_MONETARY', 'LC_TIME', 'LANG'): env.pop(key, None)
    return rscript, env


def invoke(script, options, log):
    rscript, env = r_environment()
    cmd = [rscript, '--vanilla', str(ROOT / script), *(f'--{k}={v}' for k, v in options.items())]
    log.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    print('RUN', log.stem, flush=True)
    with log.open('w', encoding='utf-8') as handle:
        handle.write(json.dumps(cmd, ensure_ascii=False) + '\n'); handle.flush()
        code = subprocess.call(cmd, cwd=ROOT, env=env, stdout=handle, stderr=subprocess.STDOUT)
    print('EXIT', code, 'seconds', round(time.monotonic()-start, 1), log.stem, flush=True)
    return code


def merge(cohorts, key, tumor=False):
    directory = OUT / key
    inputs = [OUT / 'cohorts' / f"{'tumor_' if tumor else ''}{g}.csv" for g in cohorts]
    options = dict(inputs=','.join(map(str, inputs)), names=','.join(cohorts), pre='none', method='combat',
                   combat_mod='none' if tumor else 'group', dir=directory, prefix='merged',
                   density='FALSE', save_txt='FALSE')
    if not tumor: options['group_file'] = OUT / 'cohorts/groups.csv'
    options['clinical_files'] = ','.join(str(OUT / 'cohorts' / f'{g}_clinical.csv') for g in cohorts)
    code = invoke('skills/geo-microarray-analysis/scripts/03_merge_batches.R', options, directory / 'merge.log')
    if code: raise RuntimeError(f'Merge failed; inspect {directory / "merge.log"}')
    return directory


def network(directory, clinical=False):
    options = dict(expr=directory / 'merged_merged.csv', traits=OUT / 'cohorts/clinical.csv',
                   categorical='sex,grade,stage' if clinical else 'group',
                   numeric='age' if clinical else '', adjust='dataset', subject='subject',
                   outdir=directory / 'network', prefix='wgcna', top_genes=3000)
    log = directory / 'network.log'
    code = invoke('skills/wgcna-analysis/scripts/01_wgcna.R', options, log)
    fallback = False
    if code and 'No soft threshold meets' in log.read_text(encoding='utf-8', errors='replace'):
        # This explicitly logged validation choice is not an automatic CLI fallback.
        options['power'] = 12
        fallback = True
        code = invoke('skills/wgcna-analysis/scripts/01_wgcna.R', options, directory / 'network_power12.log')
    if code: raise RuntimeError(f'WGCNA failed; inspect {directory}')
    return fallback


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--controls-only', action='store_true')
    args = parser.parse_args()
    outcomes = json.loads((OUT / 'runs.json').read_text(encoding='utf-8')) if args.controls_only else []
    for cohorts in ([] if args.controls_only else [*itertools.combinations(COHORTS, 2), COHORTS]):
        key = 'merge_' + '_'.join(g[3:] for g in cohorts)
        directory = merge(cohorts, key)
        fallback = network(directory)
        outcomes.append(dict(key=key, cohorts=cohorts, type='group', explicit_power_fallback=fallback))
        (OUT / 'runs.json').write_text(json.dumps(outcomes, indent=2), encoding='utf-8')
    # Protect no varying clinical trait across studies: clinical fields are only in
    # their original cohort. Report this limitation rather than silently invent values.
    if not args.controls_only:
        directory = merge(COHORTS, 'merge_tumors', tumor=True)
        fallback = network(directory, clinical=True)
        outcomes.append(dict(key='merge_tumors', cohorts=COHORTS, type='clinical', explicit_power_fallback=fallback))
        (OUT / 'runs.json').write_text(json.dumps(outcomes, indent=2), encoding='utf-8')
    # Cohort-specific controls distinguish within-study traits from merge artifacts.
    for gse in ('GSE16515', 'GSE62452'):
        directory = OUT / f'clinical_{gse[3:]}'
        directory.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(OUT / 'cohorts' / f'tumor_{gse}.csv', directory / 'merged_merged.csv')
        fallback = network(directory, clinical=True)
        outcomes = [o for o in outcomes if o['key'] != directory.name]
        outcomes.append(dict(key=directory.name, cohorts=[gse], type='clinical_control', explicit_power_fallback=fallback))
        (OUT / 'runs.json').write_text(json.dumps(outcomes, indent=2), encoding='utf-8')
