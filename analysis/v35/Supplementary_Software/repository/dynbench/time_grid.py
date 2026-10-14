"""Exact integer-frame views; no interpolation or inferred physical clocks."""
from fractions import Fraction
import numpy as np


def exact_grid_indices(native_dt_ns, target_dt_ns, frames, source_frames):
    """Indices starting at zero, rejecting grids absent from a declared source."""
    for value in (native_dt_ns, target_dt_ns):
        if isinstance(value, bool) or not np.isfinite(value) or value <= 0:
            raise ValueError('Positive finite physical intervals required')
    for value in (frames, source_frames):
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < 1:
            raise ValueError('Positive integer frame counts required')
    ratio = Fraction(str(target_dt_ns)) / Fraction(str(native_dt_ns))
    if ratio.denominator != 1:
        raise ValueError('Target grid is not an integer decimation; interpolation forbidden')
    stride = int(ratio)
    if (frames-1)*stride >= source_frames:
        raise ValueError('Target grid extends beyond available source frames')
    return np.arange(frames, dtype=np.int64)*stride


def mdgen_atlas_first_block(target_dt_ns, frames):
    """Official atlas.ckpt, 400ps grid, first 250 frames ONLY (no seams)."""
    return exact_grid_indices(.4, target_dt_ns, frames, 250)
