# Diagnosed inspection failure; no scientific rerun

2026-10-07 first software tests: 15 passed. Saved-report inspection stopped on
KeyError('dynbench/protocol.py') before producing any scientific output.
Cause: manifest keys used Windows backslashes while lookup used POSIX slashes.
Fix: normalize manifest path identifiers with Path.as_posix(). No data, rule,
threshold, random seed, metric or confidence interval changes.

Keep execution_receipt.json, tests.log, replay.log and output/input_manifest.json.
Run corrected lightweight inspection in exclusive output_v2 with separate
windows_path_fix_v2_* receipts/logs. This is a documented code repair within
the authorized analysis scope, not restarting a failed scientific simulation.
