#!/usr/bin/env python3
"""Convert or verify a relative SHA-256 tree manifest."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def convert(source: Path, source_root: Path, output: Path) -> None:
    entries = []
    for line in source.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, absolute = line.split(maxsplit=1)
        path = Path(absolute.strip())
        try:
            relative = path.relative_to(source_root)
        except ValueError as error:
            raise SystemExit(f"manifest path is outside source root: {path}") from error
        entries.append({"path": relative.as_posix(), "sha256": digest.lower()})
    entries.sort(key=lambda item: item["path"])
    output.write_text(
        json.dumps({"schema_version": "lockbox36-staged-tree-v1", "files": entries}, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(f"RELATIVE MANIFEST WRITTEN: {len(entries)} files")


def refresh(source: Path, source_root: Path, additions: list[Path], output: Path) -> None:
    source_text = source.read_text(encoding="utf-8")
    paths = []
    if source_text.lstrip().startswith("{"):
        payload = json.loads(source_text)
        if payload.get("schema_version") != "lockbox36-staged-tree-v1":
            raise SystemExit("unsupported staged-tree manifest")
        paths.extend(source_root / entry["path"] for entry in payload["files"])
    else:
        for line in source_text.splitlines():
            if line.strip():
                _, absolute = line.split(maxsplit=1)
                paths.append(Path(absolute.strip()))
    paths.extend(path if path.is_absolute() else source_root / path for path in additions)
    unique = sorted(set(path.resolve() for path in paths), key=str)
    entries = []
    for path in unique:
        try:
            relative = path.relative_to(source_root.resolve())
        except ValueError as error:
            raise SystemExit(f"manifest path is outside source root: {path}") from error
        if not path.is_file():
            raise SystemExit(f"cannot refresh missing file: {path}")
        entries.append({"path": relative.as_posix(), "sha256": sha256(path)})
    output.write_text(
        json.dumps({"schema_version": "lockbox36-staged-tree-v1", "files": entries}, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(f"REFRESHED RELATIVE MANIFEST: {len(entries)} files")


def verify(manifest: Path, target_root: Path) -> None:
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    if payload.get("schema_version") != "lockbox36-staged-tree-v1":
        raise SystemExit("unsupported staged-tree manifest")
    failures = []
    for entry in payload["files"]:
        path = target_root / entry["path"]
        if not path.is_file():
            failures.append(f"missing:{entry['path']}")
        elif sha256(path) != entry["sha256"]:
            failures.append(f"hash:{entry['path']}")
    if failures:
        raise SystemExit(f"TREE VERIFY FAILED ({len(failures)}): {failures[:5]}")
    print(f"TREE VERIFIED: {len(payload['files'])} files")


def main() -> None:
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)
    convert_parser = subparsers.add_parser("convert")
    convert_parser.add_argument("--source", type=Path, required=True)
    convert_parser.add_argument("--source-root", type=Path, required=True)
    convert_parser.add_argument("--out", type=Path, required=True)
    refresh_parser = subparsers.add_parser("refresh")
    refresh_parser.add_argument("--source", type=Path, required=True)
    refresh_parser.add_argument("--source-root", type=Path, required=True)
    refresh_parser.add_argument("--add", type=Path, action="append", default=[])
    refresh_parser.add_argument("--out", type=Path, required=True)
    verify_parser = subparsers.add_parser("verify")
    verify_parser.add_argument("--manifest", type=Path, required=True)
    verify_parser.add_argument("--target-root", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "convert":
        convert(args.source, args.source_root, args.out)
    elif args.command == "refresh":
        refresh(args.source, args.source_root, args.add, args.out)
    else:
        verify(args.manifest, args.target_root)


if __name__ == "__main__":
    main()
