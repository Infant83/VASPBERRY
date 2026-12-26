#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Build and verify a reproducible VASPBERRY ZIP for the Codex plugin portal."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import zipfile


ROOT = Path(__file__).resolve().parents[1]
PLUGIN = Path('plugins/vaspberry')
CATALOG = Path('.agents/plugins/marketplace.json')
MANIFEST = '.codex-plugin/plugin.json'
ICON = 'assets/vaspberry.png'
# Review additions explicitly. Never package a working tree recursively.
FILES = (
    MANIFEST, 'LICENSE', 'README.md', ICON,
    'skills/vaspberry/LICENSE',
    'skills/vaspberry/SKILL.md',
    'skills/vaspberry/agents/openai.yaml',
    'skills/vaspberry/references/citations.md',
    'skills/vaspberry/references/reporting.md',
    'skills/vaspberry/references/scientific-validation.md',
    'skills/vaspberry/references/setup.md',
    'skills/vaspberry/scripts/vaspberry_agent.py',
)


def read_source(relative: Path) -> bytes:
    path = ROOT
    for part in relative.parts:
        path /= part
        if path.is_symlink():
            raise ValueError(f'Symlink in package input: {path}')
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Missing or empty file: {path}')
    return path.read_bytes()


def validate(files: dict[str, bytes]) -> str:
    manifest = json.loads(files[MANIFEST])
    catalog = json.loads(read_source(CATALOG))
    entries = [p for p in catalog['plugins'] if p['name'] == 'vaspberry']
    if catalog.get('name') != 'vaspberry' or len(entries) != 1 or entries[0]['source'] != {
        'source': 'local', 'path': f'./{PLUGIN.as_posix()}'
    }:
        raise ValueError('Expected one local vaspberry entry pointing to the plugin')
    if manifest['name'] != 'vaspberry' or manifest['skills'].rstrip('/') != './skills':
        raise ValueError('Unexpected plugin name or skills path')
    if entries[0]['policy']['installation'] != 'AVAILABLE':
        raise ValueError('The repository marketplace must offer the plugin for installation')
    listing = manifest['interface']
    if listing['category'] != entries[0]['category']:
        raise ValueError('Plugin and marketplace categories differ')
    for key, limit in (('displayName', 30), ('shortDescription', 30),
                       ('developerName', 80), ('longDescription', 4000)):
        if not listing[key].strip() or len(listing[key]) > limit:
            raise ValueError(f'Invalid listing field: {key}')
    prompts = listing['defaultPrompt']
    if not isinstance(prompts, list) or len(prompts) > 3 or any(
            not p.strip() or len(p) > 128 or len(p.splitlines()) > 1 for p in prompts):
        raise ValueError('Invalid starter prompts')
    version = manifest['version']
    if not re.fullmatch(r'\d+\.\d+\.\d+(?:-[0-9A-Za-z.-]+)?(?:\+[0-9A-Za-z.-]+)?', version):
        raise ValueError(f'Invalid plugin version: {version!r}')
    skill = files['skills/vaspberry/SKILL.md'].decode().splitlines()
    if not skill or skill[0] != '---' or '---' not in skill[1:] or (
        'name: vaspberry' not in skill[1:skill.index('---', 1)]
    ):
        raise ValueError('Expected vaspberry skill front matter')
    if any(manifest['interface'][key] != f'./{ICON}' for key in ('logo', 'composerIcon')):
        raise ValueError('Plugin icon paths do not match the packaged PNG')
    if not files[ICON].startswith(b'\x89PNG\r\n\x1a\n'):
        raise ValueError('Expected a PNG icon')
    return version


def build(files: dict[str, bytes]) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w') as archive:
        for name, data in sorted(files.items()):
            entry = zipfile.ZipInfo(name)  # Fixed ZIP epoch, independent of checkout time.
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            # This small bundle can stay byte-identical across zlib versions.
            archive.writestr(entry, data, compress_type=zipfile.ZIP_STORED)
    with zipfile.ZipFile(buffer) as archive:
        if archive.testzip() is not None or archive.namelist() != sorted(files):
            raise ValueError('ZIP integrity or file list check failed')
        if any(archive.read(name) != data for name, data in files.items()):
            raise ValueError('ZIP contents differ from source files')
    return buffer.getvalue()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=Path('dist'),
                        help='Destination directory (default: dist)')
    args = parser.parse_args()
    try:
        files = {name: read_source(PLUGIN / name) for name in FILES}
        version = validate(files)
        data = build(files)
        target = args.output_dir.expanduser() / f'vaspberry-codex-{version}-submission.zip'
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.is_symlink():
            raise ValueError(f'Unsafe output symlink: {target}')
        target.write_bytes(data)
        if target.read_bytes() != data:
            raise ValueError(f'Could not verify written archive: {target}')
        print(f'{hashlib.sha256(data).hexdigest()}  {target}')
    except (OSError, KeyError, TypeError, ValueError, zipfile.BadZipFile) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
