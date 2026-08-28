#!/usr/bin/env python3
"""Verify deployed model identities without reading model or reference outputs."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_hash(path: Path, expected: str, label: str) -> dict[str, str]:
    if not path.is_file():
        raise SystemExit(f"missing {label}: {path}")
    actual = sha256(path)
    if actual != expected:
        raise SystemExit(f"{label} hash mismatch: expected {expected}, got {actual}")
    return {"path": str(path), "sha256": actual}


def require_patch_applied(repo: Path, patch: Path, label: str) -> None:
    result = subprocess.run(
        ["patch", "--dry-run", "--reverse", "--strip=1", "--input", str(patch)],
        cwd=repo,
        capture_output=True,
        text=True,
    )
    if result.returncode:
        detail = (result.stderr or result.stdout).strip()
        raise SystemExit(f"{label} is not cleanly applied: {detail}")


def bioemu_package_root(env_prefix: Path) -> Path:
    command = [
        str(env_prefix / "bin" / "python"),
        "-c",
        "import pathlib,bioemu; print(pathlib.Path(bioemu.__file__).resolve().parent)",
    ]
    result = subprocess.run(command, check=True, capture_output=True, text=True)
    return Path(result.stdout.strip())


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--contract", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    root = args.root.resolve()
    contract = json.loads(args.contract.read_text(encoding="utf-8"))
    repo_provenance_path = root / "provenance" / "REPOSITORY_ARCHIVE_PROVENANCE_v1.json"
    repo_provenance = json.loads(repo_provenance_path.read_text(encoding="utf-8"))
    if repo_provenance.get("schema_version") != "lockbox36-repository-archive-provenance-v1":
        raise SystemExit("unsupported repository archive provenance")
    runtime = root / "runtime"
    records: dict[str, object] = {
        "schema_version": "lockbox36-runtime-verification-v1",
        "scientific_metrics_computed": False,
        "models": {},
    }

    env_file_names = {
        "confrover": "confrover2",
        "mdgen": "mdgen",
        "biokinema": "biokinema",
        "bioemu": "bioemu",
    }
    asset_paths = {
        "confrover": {
            "checkpoint_sha256": root / "assets" / "confrover" / "confrover_base_20m_v1_0.pt",
        },
        "mdgen": {
            "checkpoint_sha256": root / "assets" / "mdgen" / "atlas.ckpt",
            "repository_patch_sha256": root / "provenance" / "mdgen.patch",
        },
        "biokinema": {
            "checkpoint_sha256": root / "assets" / "biokinema" / "BioKinema_CATH+octapeptide_beta0.25.pt",
            "ccd_components_sha256": root / "assets" / "biokinema" / "ccd_cache" / "components.v20240608.cif",
            "ccd_rdkit_sha256": root / "assets" / "biokinema" / "ccd_cache" / "components.v20240608.cif.rdkit_mol.pkl",
            "seq_to_pdb_index_sha256": root / "assets" / "biokinema" / "ccd_cache" / "seq_to_pdb_index.json",
            "repository_patch_sha256": root / "provenance" / "biokinema.patch",
        },
        "bioemu": {
            "checkpoint_sha256": root / "assets" / "bioemu" / "models--microsoft--bioemu" / "blobs" / "c2fa4e3094d5db1b465024b95d87b976272a2d9b63b7bbb8e97e98a192350fa2",
            "model_config_sha256": root / "assets" / "bioemu" / "models--microsoft--bioemu" / "blobs" / "7986aee6e690217653cc8de82a5054a4c705e279",
        },
    }
    repo_paths = {
        "confrover": runtime / "repos" / "confrover",
        "mdgen": runtime / "repos" / "mdgen",
        "biokinema": runtime / "repos" / "biokinema",
    }
    historical_runner_paths = {
        "confrover": root / "provenance" / "historical_runners" / "confrover.sh",
        "mdgen": root / "provenance" / "historical_runners" / "mdgen.sh",
        "biokinema": root / "provenance" / "historical_runners" / "biokinema.sh",
        "bioemu": root / "provenance" / "historical_runners" / "bioemu.py",
    }

    for model_name, model in contract["models"].items():
        model_record: dict[str, object] = {"assets": {}, "environment": {}}
        provenance_name = env_file_names[model_name]
        for field, suffix in (
            ("conda_explicit_sha256", "conda-explicit.txt"),
            ("pip_freeze_sha256", "pip-freeze.txt"),
        ):
            path = root / "provenance" / f"{provenance_name}.{suffix}"
            model_record["environment"][field] = require_hash(
                path, model["environment"][field], f"{model_name} {field}"
            )
        for field, path in asset_paths[model_name].items():
            model_record["assets"][field] = require_hash(
                path, model["assets"][field], f"{model_name} {field}"
            )
        model_record["historical_runner"] = require_hash(
            historical_runner_paths[model_name],
            model["assets"]["historical_runner_sha256"],
            f"{model_name} historical runner",
        )

        if model_name in repo_paths:
            repo = repo_paths[model_name]
            provenance = repo_provenance["repositories"][model_name]
            if provenance["commit"] != model["repository_commit"]:
                raise SystemExit(f"{model_name} provenance commit does not match frozen contract")
            archive = root / provenance["archive_path"]
            archive_record = require_hash(
                archive, provenance["archive_sha256"], f"{model_name} repository archive"
            )
            model_record["repository"] = {
                "path": str(repo),
                "commit": provenance["commit"],
                "archive": archive_record,
                "uncompressed_tar_sha256": provenance["uncompressed_tar_sha256"],
            }
            if "repository_patch_sha256" in model["assets"]:
                require_patch_applied(repo, asset_paths[model_name]["repository_patch_sha256"], model_name)
        else:
            env_prefix = runtime / "envs" / env_file_names[model_name]
            package_root = bioemu_package_root(env_prefix)
            installed = subprocess.run(
                [str(env_prefix / "bin" / "python"), "-c", "import importlib.metadata as m; print(m.version('bioemu'))"],
                check=True,
                capture_output=True,
                text=True,
            ).stdout.strip()
            if installed != model["package_version"]:
                raise SystemExit(f"BioEmu version mismatch: expected {model['package_version']}, got {installed}")
            ref = (root / "assets" / "bioemu" / "models--microsoft--bioemu" / "refs" / "main").read_text(encoding="utf-8").strip()
            if ref != model["huggingface_repository_commit"]:
                raise SystemExit(f"BioEmu repository ref mismatch: expected {model['huggingface_repository_commit']}, got {ref}")
            model_record["package_version"] = installed
            model_record["huggingface_repository_commit"] = ref
            model_record["package_root"] = str(package_root)
        records["models"][model_name] = model_record

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("RUNTIME VERIFIED: 4 models")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        print(error.stderr or error.stdout or str(error), file=sys.stderr)
        raise SystemExit(error.returncode or 1) from error
