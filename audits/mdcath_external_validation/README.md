# mdCATH external model-level validation

Status: completed external audit for ConfRover only. This is not a second
multi-model leaderboard.

The completed ConfRover mdCATH-82 rollout is scored at its 4-ns interval against a
replicate-referenced temporal ruler. Held-out MD, ConfRover and the i.i.d. floor
have temporal pass fractions 0.997, 0.228 and 0.000 and post-gate rates 1.000,
0.073 and 0.000. Protein-paired differences place ConfRover above the floor by
+0.073 (95% CI, +0.024 to +0.134) and below held-out MD by 0.927
(0.866 to 0.976).

The replicate-reference audit is floor-coupled and does not replace the frozen
ATLAS scorecard. The failed stride-100 generation attempt supplies no result.
`analysis.json` contains the estimates, intervals, input hashes and claim boundary.
