"""Validate and unpack local V35 inputs; no network access or input overwrite."""
from pathlib import Path, PurePosixPath
import argparse
import hashlib
import json
import shutil
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent

def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def safe_relative(name):
    rel = PurePosixPath(name)
    if not name or rel.is_absolute() or '..' in rel.parts or '\\' in name or ':' in name:
        raise ValueError(f'Unsafe archive member: {name!r}')
    return rel

def verify_files(root, manifest, exact=False):
    for name, meta in manifest.items():
        path = root.joinpath(*safe_relative(name).parts)
        if not path.is_file() or path.is_symlink():
            raise ValueError(f'Missing or non-regular input: {name}')
        if path.stat().st_size != meta['bytes'] or sha256(path) != meta['sha256']:
            raise ValueError(f'Input checksum mismatch: {name}')
    if exact:
        actual = {p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()}
        if actual != set(manifest):
            raise ValueError('Unexpected data files; use a fresh output directory')

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, default=HERE/'Source_Data')
    args = ap.parse_args()
    manifest = json.loads((HERE/'snapshot_manifest.json').read_text(encoding='utf8'))
    verify_files(HERE, manifest['software_files'])
    meta = manifest['source_archive']
    archive = HERE/meta['path']
    if archive.stat().st_size != meta['bytes'] or sha256(archive) != meta['sha256']:
        raise ValueError('Source archive checksum mismatch')
    target = args.out.resolve()
    if target.exists():
        verify_files(target, manifest['source_files'], exact=True)
        print('PASS: existing data and software verified; nothing overwritten')
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix='.source-data-unpack-', dir=target.parent))
    try:
        with zipfile.ZipFile(archive) as z:
            members = [m for m in z.infolist() if not m.is_dir()]
            prefix = meta['member_prefix']
            names = [m.filename[len(prefix):] for m in members if m.filename.startswith(prefix)]
            if len(names) != len(members) or len(names) != len(set(names)) or set(names) != set(manifest['source_files']):
                raise ValueError('Archive member set mismatch')
            for member, name in zip(members, names):
                rel = safe_relative(name)
                if member.file_size != manifest['source_files'][name]['bytes']:
                    raise ValueError(f'Archive member size mismatch: {name}')
                dest = stage.joinpath(*rel.parts)
                dest.parent.mkdir(parents=True, exist_ok=True)
                with z.open(member) as source, dest.open('xb') as out:
                    shutil.copyfileobj(source, out)
        verify_files(stage, manifest['source_files'], exact=True)
        if target.exists():
            raise FileExistsError('Output appeared during verification; not overwriting')
        stage.rename(target)
    except Exception:
        print(f'Preparation failed; diagnostic staging retained at {stage}')
        raise
    print(f'PASS: {len(manifest["source_files"])} data files and {len(manifest["software_files"])} software files verified')

if __name__ == '__main__':
    main()
