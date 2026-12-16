"""Exercise the actual Bash entrypoints without requiring R packages."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
BASH = shutil.which('bash')
if os.name == 'nt':
    BASH = next((p for p in ('D:/Program Files/Git/bin/bash.exe', 'C:/Program Files/Git/bin/bash.exe') if Path(p).exists()), BASH)


@unittest.skipUnless(BASH, 'Bash is required')
class WrapperTests(unittest.TestCase):
    def invoke(self, wrapper, backslashes=False, extra=()):
        with tempfile.TemporaryDirectory() as td:
            fake = Path(td) / 'Rscript'
            fake.write_text('#!/usr/bin/env bash\nprintf "ARG:%s\\n" "$@"\n', encoding='utf-8')
            fake.chmod(0o755)
            env = dict(os.environ, RSCRIPT=str(fake).replace('\\', '/'))
            path = str(wrapper) if backslashes else wrapper.as_posix()
            return subprocess.run([BASH, path, 'unused.R', *extra], env=env, cwd=td,
                                  capture_output=True, text=True, encoding='utf-8', errors='replace')

    @unittest.skipUnless(os.name == 'nt', 'Windows absolute-path regression')
    def test_windows_absolute_wrapper_from_other_directory(self):
        for wrapper in sorted(ROOT.glob('skills/*/scripts/run*.sh')):
            with self.subTest(wrapper=wrapper.name):
                result = self.invoke(wrapper, backslashes=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn('ARG:unused.R', result.stdout)

    @unittest.skipUnless(os.name == 'nt', 'MSYS path conversion')
    def test_merge_inputs_are_converted(self):
        result = self.invoke(ROOT / 'skills/geo-microarray-analysis/scripts/run_geo.sh',
                             extra=('--inputs=/d/data/a.csv,/d/data/b.csv', '--batch_file=/d/data/batch.csv'))
        self.assertEqual(result.returncode, 0, result.stderr)
        line = next(x for x in result.stdout.splitlines() if x.startswith('ARG:--inputs='))
        self.assertNotIn('/d/data/', line)
        self.assertIn('d:', line.lower())
        bline = next(x for x in result.stdout.splitlines() if x.startswith('ARG:--batch_file='))
        self.assertNotIn('/d/data/', bline)
        self.assertIn('d:', bline.lower())


if __name__ == '__main__':
    unittest.main()
