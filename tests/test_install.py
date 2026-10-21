"""Check a real isolated installation, privacy exclusions, and preservation."""
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('suite_install', ROOT / 'install.py')
installer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(installer)


class InstallTests(unittest.TestCase):
    def setUp(self):
        installer.configure(['--lang=en'])

    def test_complete_install_and_offline_entrypoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            destination = Path(tmp) / 'project with spaces' / '.agents/skills/transcriptome-kit'
            result = subprocess.run([sys.executable, '-X', 'utf8', str(ROOT/'install.py'), '--lang=en', '--project', str(destination.parents[2])],
                                    capture_output=True, text=True, encoding='utf-8')
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn('Installed', result.stdout)
            self.assertTrue((destination/'skills/_lib_r_env.sh').is_file())
            self.assertEqual(len(list((destination/'skills').glob('*/SKILL.md'))), 9)
            self.assertEqual(len(list((destination/'skills/msigdb-pathway-gene-lookup/data').glob('*.gmt'))), 10)
            for wrapper in destination.glob('skills/*/scripts/run*.sh'):
                self.assertTrue((wrapper.parent/'../../_lib_r_env.sh').resolve().is_file())
            self.assertTrue((destination/'docs/CHATGPT.md').is_file())
            self.assertFalse(any(p.name.startswith('.') or p.name == '__pycache__'
                                 for p in destination.rglob('*')))
            self.assertFalse(any(p.suffix.lower() in {'.sqlite3', '.csv', '.rds', '.log', '.gz'}
                                 for p in destination.rglob('*')))
            for relative in installer.source_files(ROOT):
                self.assertEqual((destination/relative).read_bytes(), (ROOT/relative).read_bytes())
            offline = subprocess.run([sys.executable, '-X', 'utf8', str(destination/'skills/geo-data-guide/scripts/geo_data.py'), '--lang=en', '--help'],
                                     cwd=tmp, capture_output=True, text=True, encoding='utf-8')
            self.assertEqual(offline.returncode, 0, offline.stderr)

    def test_existing_destination_is_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            destination = Path(tmp)/'existing'
            destination.mkdir()
            marker = destination/'SKILL.md'
            marker.write_text('local edits', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'already exists'):
                installer.install(ROOT, destination)
            self.assertEqual(marker.read_text(encoding='utf-8'), 'local edits')

    def test_source_recursion_is_rejected(self):
        with self.assertRaisesRegex(ValueError, 'outside'):
            installer.install(ROOT, ROOT/'skills/recursive-install-test')

    def test_partial_install_is_not_exposed(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            destination = Path(tmp)/'new'
            with patch.object(installer.shutil, 'copy2', side_effect=OSError('copy failed')):
                with self.assertRaises(OSError):
                    installer.install(ROOT, destination)
            self.assertFalse(destination.exists())
            self.assertEqual(list(Path(tmp).iterdir()), [])

    def test_default_uses_user_skill_directory(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            with patch.object(installer.Path, 'home', return_value=Path(tmp)), \
                 patch.object(sys, 'argv', ['install.py']):
                installer.main()
            self.assertTrue((Path(tmp)/'.agents/skills/transcriptome-kit/SKILL.md').is_file())


if __name__ == '__main__':
    unittest.main()
