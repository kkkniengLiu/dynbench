#!/usr/bin/env python3
"""Set the frozen RNG seed before executing the upstream MDGen CLI."""

from __future__ import annotations

import argparse
import os
import random
import runpy
import sys
from pathlib import Path

import numpy as np
import torch


def main() -> None:
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--upstream-script", type=Path, required=True)
    known, remaining = parser.parse_known_args()
    random.seed(known.seed)
    np.random.seed(known.seed)
    torch.manual_seed(known.seed)
    torch.cuda.manual_seed_all(known.seed)
    os.environ["PYTHONHASHSEED"] = str(known.seed)
    sys.argv = [str(known.upstream_script), *remaining]
    runpy.run_path(str(known.upstream_script), run_name="__main__")


if __name__ == "__main__":
    main()

