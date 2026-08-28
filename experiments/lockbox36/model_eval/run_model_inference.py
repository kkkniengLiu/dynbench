#!/usr/bin/env python3
"""Run one frozen model/candidate cell without reading reference trajectories."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


def run(command: list[str], *, cwd: Path, env: dict[str, str], log: Path) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("wb") as handle:
        result = subprocess.run(command, cwd=cwd, env=env, stdout=handle, stderr=subprocess.STDOUT)
    if result.returncode:
        raise SystemExit(f"inference failed with exit code {result.returncode}; see {log}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", choices=("confrover", "mdgen", "biokinema", "bioemu"), required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--gpu", required=True)
    parser.add_argument("--contract-root", type=Path, required=True)
    parser.add_argument("--work-root", type=Path, required=True)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--env-prefix", type=Path, required=True)
    parser.add_argument("--assets-root", type=Path, required=True)
    args = parser.parse_args()

    verify = [
        sys.executable,
        str(args.contract_root / "verify_contract.py"),
        "--contract", str(args.contract_root / "MODEL_CONTRACT_v1.json"),
        "--freeze-marker", str(args.contract_root / "MODEL_EVAL_FREEZE_v1.json"),
        "--root", str(args.contract_root),
    ]
    subprocess.run(verify, check=True)
    contract = json.loads((args.contract_root / "MODEL_CONTRACT_v1.json").read_text(encoding="utf-8"))
    inputs = json.loads((args.contract_root / "frozen_inputs" / "input_manifest.json").read_text(encoding="utf-8"))
    item = next((entry for entry in inputs["items"] if entry["candidate_id"] == args.candidate), None)
    if item is None:
        raise SystemExit("candidate is outside the frozen set")
    model_contract = contract["models"][args.model]
    python = args.env_prefix / "bin" / "python"
    if not python.is_file():
        raise SystemExit(f"missing environment Python: {python}")
    output = args.work_root / "outputs" / args.model / args.candidate
    if output.exists() and any(output.iterdir()):
        raise SystemExit(f"refusing to overwrite non-empty output: {output}")
    output.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update({
        "CUDA_VISIBLE_DEVICES": str(args.gpu),
        "PYTHONHASHSEED": str(model_contract.get("seed", model_contract.get("base_seed"))),
        "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
    })
    input_root = args.work_root / "inputs"
    log = args.work_root / "logs" / args.model / f"{args.candidate}.log"

    if args.model == "confrover":
        confrover_cache = args.work_root / "cache" / "confrover" / args.candidate
        command = [
            str(args.env_prefix / "bin" / "confrover"), "generate",
            "--job_config", str(input_root / "confrover" / "jobs" / f"{args.candidate}.json"),
            "--output", str(output),
            "--model", str(args.assets_root / "confrover" / "confrover_base_20m_v1_0.pt"),
            "--seed", str(model_contract["seed"]),
            "--diffusion_steps", str(model_contract["diffusion_steps"]),
            "--num_workers", "1", "--batch_size", "1", "--num_data_workers", "1",
            "--cache_dir", str(args.assets_root / "confrover"),
            "--msa_root", str(confrover_cache / "msa"),
            "--folding_repr", str(confrover_cache / "folding_repr"),
        ]
        run(command, cwd=args.repo, env=env, log=log)
    elif args.model == "mdgen":
        command = [
            str(python), str(args.contract_root / "mdgen_seeded_inference.py"),
            "--seed", str(model_contract["seed"]),
            "--upstream-script", str(args.repo / "sim_inference.py"),
            "--sim_ckpt", str(args.assets_root / "mdgen" / "atlas.ckpt"),
            "--data_dir", str(input_root / "mdgen" / "data"), "--suffix", "_i40",
            "--split", str(input_root / "mdgen" / "split.csv"),
            "--pdb_id", args.candidate,
            "--num_frames", str(model_contract["rollout_block_frames"]),
            "--num_rollouts", str(model_contract["rollout_blocks"]),
            "--xtc", "--out_dir", str(output),
        ]
        run(command, cwd=args.repo, env=env, log=log)
    elif args.model == "biokinema":
        cell_input_root = args.work_root / "preflight_or_cell_inputs" / "biokinema" / args.candidate
        isolated = cell_input_root / args.candidate
        isolated.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(
            input_root / "biokinema" / "init" / args.candidate / "start_00.pdb",
            isolated / "start_00.pdb",
        )
        env.update({
            # The inference data config inherits its MSA cache from
            # BIOKINEMA_ATLAS_ROOT. Keeping this root inside the sealed output
            # makes the exact query-matched A3M available to the verifier.
            "BIOKINEMA_ATLAS_ROOT": str(output / "biokinema_data"),
            "USE_DEEPSPEED_EVO_ATTTENTION": "false",
            "LAYERNORM_TYPE": "fast_layernorm",
            "BIOKINEMA_ROOT": str(args.repo),
        })
        command = [
            "bash", str(args.repo / "experiments" / "kinetics_thermo" / "run_inference.sh"),
            "--checkpoint", str(args.assets_root / "biokinema" / "BioKinema_CATH+octapeptide_beta0.25.pt"),
            "--init_pdb_dir", str(cell_input_root), "--output_dir", str(output),
            "--beta", "0.25", "--n_sample", "5", "--coarse_frame_num", "101",
            "--coarse_interval", "10", "--w_g", "100", "--history_t", "0.0",
            "--n_step", "20", "--n_cycle", "10", "--lambda", "1.75", "--eta", "1.5",
            "--seed", "101", "--gpus", str(args.gpu), "--biokinema_root", str(args.repo),
            "--python", str(python),
        ]
        run(command, cwd=args.repo, env=env, log=log)
    else:
        cache = args.work_root / "cache" / "bioemu"
        (cache / "torch" / "hub" / "checkpoints").mkdir(parents=True, exist_ok=True)
        (cache / "colabfold").mkdir(parents=True, exist_ok=True)
        for name in ("esm2_t33_650M_UR50D.pt", "esm2_t33_650M_UR50D-contact-regression.pt"):
            target = cache / "torch" / "hub" / "checkpoints" / name
            if not target.exists():
                target.symlink_to(args.assets_root / "bioemu" / name)
        params = cache / "colabfold" / "params"
        if not params.exists():
            params.symlink_to(args.assets_root / "bioemu" / "colabfold_params", target_is_directory=True)
        env.update({"TORCH_HOME": str(cache / "torch"), "COLABFOLD_DIR": str(cache / "colabfold")})
        command = [
            str(python), "-m", "bioemu.sample",
            "--sequence", item["model_sequence"], "--num_samples", "250",
            "--output_dir", str(output), "--batch_size_100", "10",
            "--ckpt_path", str(args.assets_root / "bioemu" / "models--microsoft--bioemu" / "blobs" / "c2fa4e3094d5db1b465024b95d87b976272a2d9b63b7bbb8e97e98a192350fa2"),
            "--model_config_path", str(args.assets_root / "bioemu" / "models--microsoft--bioemu" / "blobs" / "7986aee6e690217653cc8de82a5054a4c705e279"),
            "--denoiser_type", "dpm", "--cache_embeds_dir", str(cache / "embeds"),
            "--cache_so3_dir", str(args.assets_root / "bioemu" / "sampling_so3_cache"),
            "--filter_samples", "True", "--base_seed", "101",
        ]
        run(command, cwd=args.work_root, env=env, log=log)

    verify_command = [
        str(python), str(args.contract_root / "verify_technical_output.py"),
        "--model", args.model, "--candidate", args.candidate,
        "--model-length", str(item["model_length"]), "--output", str(output),
        "--model-sequence", item["model_sequence"],
        "--out", str(args.work_root / "technical_manifests" / args.model / f"{args.candidate}.json"),
    ]
    subprocess.run(verify_command, cwd=args.work_root, env=env, check=True)


if __name__ == "__main__":
    main()
