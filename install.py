#!/usr/bin/env python3
"""Install the complete suite without copying local data or overwriting a skill."""
import argparse
import os
from pathlib import Path
import shutil
import tempfile

from pathlib import Path as _I18nPath
import sys as _i18n_sys
_i18n_sys.path.insert(0, str(_I18nPath(__file__).resolve().parent / "skills"))
from _i18n import configure, tr

ROOT_FILES = ('SKILL.md', 'README.md', 'INSTALL.md', 'AGENT.md', 'LICENSE', 'check_env.py', 'install.py')
SOURCE_SUFFIXES = {'.md', '.py', '.r', '.sh', '.json', '.tsv', '.gmt', '.yaml', '.yml'}


def source_files(source):
    files = [source / name for name in ROOT_FILES]
    files += list(source.glob('*.en.md'))
    files += list((source / 'skills').rglob('*'))
    files += list((source / 'docs').rglob('*.md'))
    selected = []
    for path in files:
        relative = path.relative_to(source)
        if any(part.startswith('.') or part == '__pycache__' for part in relative.parts):
            continue
        if path.is_symlink():
            raise ValueError(tr('Source contains a symlink: ') + str(relative))
        if path.is_file() and path.suffix.lower() in SOURCE_SUFFIXES:
            selected.append(relative)
        elif path.name == 'LICENSE' and path.is_file():
            selected.append(relative)
    required = list(ROOT_FILES) + ['skills/_lib_r_env.sh']
    for name in required:
        if Path(name) not in selected:
            raise ValueError(tr('Missing required source file: ') + name)
    return sorted(selected)


def install(source, destination):
    source = source.resolve()
    # Check the link itself too: resolve() hides dangling/existing symlinks.
    if os.path.lexists(str(destination)):
        raise ValueError(tr('Destination already exists; choose an empty destination: ') + str(destination))
    destination = destination.resolve()
    if destination == source or source in destination.parents:
        raise ValueError(tr('Destination must be outside the source directory'))
    files = source_files(source)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.transcriptome-install-', dir=str(destination.parent)) as tmp:
        stage = Path(tmp) / 'transcriptome-kit'
        stage.mkdir()
        for relative in files:
            target = stage / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(str(source / relative), str(target))
        if os.path.lexists(str(destination)):
            raise ValueError(tr('Destination appeared during installation; existing files preserved'))
        stage.rename(destination)
    return len(files)


def main():
    argv = configure()
    parser = argparse.ArgumentParser(description=tr(__doc__))
    target = parser.add_mutually_exclusive_group()
    target.add_argument('--project', type=Path, help=tr('Install under PROJECT/.agents/skills/transcriptome-kit'))
    target.add_argument('--dest', type=Path, help=tr('Exact destination skill folder (must not exist)'))
    args = parser.parse_args(argv)
    destination = args.dest or ((args.project or Path.home()) / '.agents/skills/transcriptome-kit')
    destination = destination.expanduser()
    try:
        count = install(Path(__file__).resolve().parent, destination)
    except (OSError, ValueError) as error:
        parser.exit(1, tr('Installation failed: ') + str(error) + '\n')
    print(tr('Installed {} files in {}').format(count, destination.resolve()))
    print(tr('Open a new Codex turn/session and invoke $transcriptome-kit.'))
    print(tr('Before R analysis: python "{}" --no-download').format(destination.resolve() / 'check_env.py'))


if __name__ == '__main__':
    main()
