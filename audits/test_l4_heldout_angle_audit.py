import numpy as np

from audits.l4_heldout_angle_audit import angles, spearman_rho, wasserstein_1d


def test_angles_returns_right_angles_for_l_shape():
    trajectory = np.array(
        [[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]], dtype=float
    )
    result = angles(trajectory)
    assert result.shape == (1,)
    assert np.isclose(result[0], np.pi / 2)


def test_angles_handles_short_chain():
    assert angles(np.zeros((2, 2, 3))).size == 0


def test_wasserstein_1d_matches_simple_shift():
    assert np.isclose(wasserstein_1d(np.array([0.0, 1.0]), np.array([1.0, 2.0])), 1.0)


def test_spearman_rho_handles_binary_ties():
    assert spearman_rho(np.array([0, 0, 1, 1]), np.array([4, 3, 2, 1])) < 0
