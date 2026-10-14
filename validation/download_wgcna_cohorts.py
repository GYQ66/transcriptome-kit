"""Download/cache official GEO matrices and SOFT metadata; record exact inputs."""
import hashlib
import json
from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / '.local/validation-data'
DATA.mkdir(parents=True, exist_ok=True)
manifest = []
for gse in ('GSE15471', 'GSE16515', 'GSE62452'):
    for kind, suffix in (('matrix', '_series_matrix.txt.gz'), ('soft', '_family.soft.gz')):
        url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/{kind}/{gse}{suffix}'
        dest = DATA / (gse + suffix)
        if not dest.exists():
            temp = dest.with_suffix('.part')
            try:
                with urllib.request.urlopen(url, timeout=180) as response, temp.open('wb') as output:
                    while chunk := response.read(1024*1024): output.write(chunk)
                temp.replace(dest)
            finally:
                if temp.exists(): temp.unlink()
        with dest.open('rb') as source:
            digest = hashlib.file_digest(source, 'sha256').hexdigest()
        manifest.append(dict(gse=gse, kind=kind, url=url, filename=dest.name,
                             bytes=dest.stat().st_size, sha256=digest))
        print(gse, kind, dest.stat().st_size)
out = ROOT / 'test-output/wgcna'
out.mkdir(parents=True, exist_ok=True)
(out / 'sources.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
