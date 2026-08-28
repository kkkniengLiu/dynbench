# Lockbox-36 execution status

Last updated: 2026-08-28 CST

## Final PBC-v2 scoring status

- Broad reference MD: complete and hash-verified, 36 proteins and 108 replicas.
- Deep reference MD: complete and hash-verified, 8 proteins and 24 one-microsecond
  replicas.
- PBC-corrected scoring inputs: complete, 36 Broad proteins, 8 Deep proteins,
  144 model cells, 140 verified model outputs and 4 retained BioKinema technical
  failures.
- Broad PBC-v2 scoring and analysis: PASS, 36/36 reports.
- Deep PBC-v2 scoring and analysis: PASS, 8/8 reports.
- Independent point-estimate and hash verification: PASS.
- Complete frozen-input training-overlap sensitivity: PASS; 9/36 flagged against
  disclosed ATLAS or mdCATH corpora, with the primary paired direction unchanged
  after their removal.
- The pre-PBC scoring matrix is invalidated and must never be used.
- The PBC-v2 result and Extended Data Fig. 6 are integrated in the manuscript
  and Dynbench 1.0.0 evidence release (internal evidence revision v9). The release contains 526 content-addressed files,
  passes ZIP clean-room verification and carries a separate SHA-256 checksum
  sidecar. The historical v8 board remains unchanged inside Dynbench 1.0.0.
- Canonical audit summary:
  `experiments/lockbox36/audits/pbc_v2/PBC_V2_RESULT_AUDIT.md`.

## Frozen experiment

- Candidate selection: 36 proteins.
- Deep subset: 8 proteins.
- Broad queue: 108 independent jobs at 200 ns (21.6 us total).
- Deep queue: 24 extensions from 200 ns to 1 us (19.2 us incremental;
  40.8 us total planned MD including the broad stage).
- Broad queue SHA-256:
  `4716e67a413765c91a6ee82f789afabffdc6b1cbaa10cf4c43dd86bbc5654f15`.
- The frozen candidate list and both queues were not changed during launch.

## Live execution snapshot (2026-08-23 20:53 CST)

- Broad reference MD is complete. Deep reference MD is 13/24 complete, with
  nine replicas active and two queued. The four-GPU shard is 5/6 complete; its
  last replica (`9V62_1`, rep3) is at 996.86 ns. The eight-GPU shard is 8/18
  complete. Its active replicas span 291-888 ns, so the global Deep stage is
  not close to completion despite the four-GPU replica being nearly finished.
- A 38-second live throughput sample places the slowest active Deep replicas at
  roughly 340 ns/day and the fastest at roughly 720 ns/day. Accounting for the
  two queued `9VKD_1` replicas, the current Deep critical-path estimate is
  approximately 45-55 h, followed by cross-host import and hash verification.
- The frozen four-model panel has 61/144 verified cells, three active BioEmu
  cells and zero technical failures. ConfRover is complete at 36/36. At current
  observed per-model throughput, technical model-output generation is expected
  to finish around 2026-08-24 00:00-01:30 CST.

## Frozen four-model evaluation (current)

- A no-reference technical preflight passed for ConfRover, MDGen, BioKinema
  intended-MSA and the unordered BioEmu control. The gate is recorded at
  `/mnt/sdb1/liukaining/lockbox36_model_eval_v1/technical_preflight.complete.json`;
  it contains four verified cells and certifies that no scientific metric was
  computed.
- Model-contract SHA-256:
  `bd8238b3a01ef616ccf317b1d4e5a9e3cef504759018640d07269cf559f0c8cc`.
  The BioKinema preflight used the first lexicographic frozen candidate with a
  query-matched MSA depth of at least two (`11GZ_1`, observed `N_msa=3965`).
- The complete 36-by-4 panel is running on `cylab-4gpu` under
  `/mnt/sdb1/liukaining/lockbox36_model_eval_v1`, using physical GPUs 0, 2 and
  3. Physical GPU 1 remains reserved for the final Deep MD replica.
- Candidate-specific ConfRover MSA and representation caches prevent concurrent
  workers from sharing temporary directories. A ConfRover-only input adapter
  renumbers residues from 1 through L without changing atom order, sequence or
  coordinates. Both repairs passed a second-candidate full-load check before
  the formal three-worker launch. At the 2026-08-23 18:05 CST snapshot, 7 of
  144 cells were verified, three cells were active and no technical failure was
  recorded.
- A read-only five-minute monitor records dispatcher liveness, active cells,
  per-model verified and failed counts, and whether the completion marker is
  present. It does not score outputs or take automatic action.
- Each cell must end with either a verified technical manifest or a retained
  technical-failure record. Model outputs are sealed before any reference MD or
  L2/L3/L4 result is read. The completion gate is `model_panel.complete.json`.

## Eight-GPU recovery and expansion (current)

- The original four-GPU tmux session and dispatcher were absent when checked on
  2026-08-16. Nine of 108 broad replicas had valid completion markers and were
  reverified against their recorded SHA-256 hashes. No Lockbox `mdrun` process
  remained on that host.
- The eight-GPU host (`cylab-8gpu`, `zju109092238`) was confirmed fully idle
  before deployment. Its environment and code remain under `/home/liukaining`;
  all systems, checkpoints and trajectory output are stored under
  `/data/hdd/liukaining/lockbox36_v1` (about 12 TB free at launch). A metadata-only
  symlink at `/home/liukaining/lockbox36_v1` preserves the absolute force-field
  include paths in the frozen topology files.
- A fail-closed execution shard was derived from the unchanged 108-job broad
  queue. It excludes the nine verified completions and contains the remaining
  99 jobs, including three checkpointed `21NH_1` replicas. Source queue SHA-256:
  `4716e67a413765c91a6ee82f789afabffdc6b1cbaa10cf4c43dd86bbc5654f15`;
  shard SHA-256:
  `1db948ce2c4de8cfe4d17b6734521a0bbe6c20e16e9f6d3dad4cb6faa58ba07e`.
- An independent eight-GPU-host preflight passed at 1 ns with 101 coordinate
  frames, mean temperature 300.10 K, mean density 1032.60 kg m^-3 and no
  forbidden log token.
- Broad production is running in tmux session `lockbox36_broad_8gpu` on physical
  GPUs 0-7, one replica per GPU. The first dispatch resumed `21NH_1` replicas
  1-3 and started five new replicas (`22GU_1` replicas 1-3 and `22OC_1`
  replicas 1-2). GROMACS resumed the transferred checkpoints at 160.99, 152.77
  and 155.00 ns, respectively; checkpoint-consistent truncation and `-append`
  prevent duplicate trajectory segments.
- The shard completion gate is
  `runs/broad_8gpu_shard.complete.json`. The deep stage is deliberately not
  chained from this shard; it remains blocked until the original 108 broad jobs
  are consolidated and verified globally.
- Persistent read-only monitoring runs in tmux session
  `lockbox36_monitor_8gpu`. It expects 99 broad completions, stops only at the
  shard completion marker and writes `monitor/latest.json`, `history.jsonl` and
  an `ALERT.json` only on failure conditions. The first production snapshot had
  eight active workers, no bad log token, no alert and about 12.2 TB free.
- Progress at 2026-08-16 12:58 CST: 5/99 jobs in the eight-GPU shard and 14/108
  broad jobs globally were complete. Eight workers remained active. Their
  simulation times were 163.10, 178.89, 193.42, 189.62, 181.05, 159.09,
  26.08 and 28.94 ns. The dispatcher and monitor tmux sessions were alive,
  every GPU was active, no bad log token or alert was present, and `/data/hdd`
  retained about 12 TB free.
- Progress at 2026-08-18 00:55 CST: 40/99 jobs in the eight-GPU execution
  shard and 49/108 broad jobs globally were complete. The global total is the
  sum of 40 shard outputs on `cylab-8gpu` and nine preserved outputs on
  `cylab-4gpu`; the latter are deliberately outside the execution shard and
  are not duplicated under the eight-GPU root. Eight workers remained active,
  one per physical GPU. Their current simulation times ranged from 59.20 to
  156.65 ns. The dispatcher and monitor tmux sessions were alive, the active
  log-tail scan was clean, no alert was present, and `/data/hdd` retained about
  11 TB free. At the observed completion rate, the remaining 59 shard jobs are
  expected to require roughly another 4-6 days, subject to protein-size
  variation.
- Progress at 2026-08-20 02:05 CST: 83/99 jobs in the eight-GPU execution
  shard and 92/108 broad jobs globally were complete. Seven workers were
  active and the deep stage remained at 0/24. The host rebooted at 01:14 CST,
  terminating tmux and all eight MD workers without a simulation-level fatal
  error. Eight shutdown checkpoints were preserved and recorded under
  `recovery/20260820T0155CST/`. Three ordinary checkpoints resumed directly.
  Five shutdown-specific `md_step*.cpt` files were readable for provenance but
  rejected by `mdrun` as truncated; their interrupted production outputs were
  retained under `recovery/20260820T0155CST/interrupted_outputs/`, and those
  five replicas were restarted cleanly from the unchanged NPT endpoint,
  frozen seed and production TPR. A disjoint 14-job recovery queue (SHA-256
  `dbd76f2b77a5af3ceb1ff1e127f286d8c798c343a05151bdb7d9567258b5dc54`)
  excludes the three safely resumed replicas. A fail-closed finalizer waits for
  all 99 shard markers, then re-verifies the original frozen queue before
  creating `broad_8gpu_shard.complete.json`; it does not start the deep stage.
  The read-only monitor was restored, no alert or active-log error remained,
  and `/data/hdd` retained about 9.9 TB free.
- Deep-stage launch is now armed but remains fail-closed. The nine verified
  four-GPU completions (three replicas each for `11GZ_1`, `11WX_1` and
  `12TD_1`, about 27 GB) are being copied into an isolated eight-GPU staging
  directory through a one-purpose credential. Each imported `md.xtc` and
  `md.cpt` is checked against the recorded byte count and SHA-256 before an
  import PASS marker can be written. Staged files are deliberately kept out of
  `runs/` until the 99-job shard marker exists, so the existing shard finalizer
  continues to see exactly its own queue.
- Tmux session `lockbox36_global_deep_gate` waits for both the 99-job shard PASS
  and the nine-replica import PASS. It then atomically integrates the preserved
  outputs, verifies the original frozen broad queue as exactly 108/108, writes
  `runs/broad.complete.json`, revokes the transfer credential and only then
  starts the frozen 24-job deep queue on available GPUs 0-7. It cannot start
  Deep from the shard marker alone. At 02:24 CST the shard remained 83/99 with
  seven active workers; Deep remained 0/24. The earliest expected Deep launch
  is 2026-08-21, with 2026-08-22 as the conservative estimate because the five
  cleanly restarted replicas were only about 6.4-7.3 ns into 200 ns.
- Progress at 2026-08-20 19:50 CST: the eight-GPU shard reached 94/99. The
  isolated four-GPU import independently passed for all nine preserved replicas,
  so effective global broad progress is 103/108 while those imports remain
  outside `runs/`. Exactly five shard trajectories remain active and no shard
  job is waiting: `9WGQ_1` replicas 2-3 and `9XHN_1` replicas 1-3. Their measured
  throughput is about 540-620 ns/day; one is expected to finish in about 1.5 h
  and the other four in about 7.3-8.2 h. There is no monitor alert, the global
  Deep gate is alive, Deep remains 0/24 and `/data/hdd` has about 9.9 TB free.
  With no further interruption, the expected automatic Deep launch window is
  2026-08-21 04:00-04:30 CST, after the shard finalizer, atomic import and exact
  108/108 global verification complete.
- The preceding all-108 Deep launch gate was superseded at 2026-08-20 20:00 CST
  by the recorded scheduling-only amendment
  `DEEP_CONCURRENT_AMENDMENT_20260820.json`. All 24 preselected Deep inputs had
  already completed 200 ns, the Deep subset had been frozen before MD and no
  Deep result had been viewed. Each input was copied into an independent Deep
  root and reverified against its Broad metadata, byte counts and SHA-256. Deep
  therefore cannot mutate the original Broad evidence, while the original
  108/108 Broad finalizer continues unchanged. Candidate identities, seeds,
  target duration, metrics and thresholds were not changed.
- The frozen 24-job Deep queue was partitioned as a disjoint exact union: 18
  jobs on `cylab-8gpu` (queue SHA-256
  `4241d71816c161b4b65cfd2fc684777202c6532e77a23deda92150b78eb456b3`)
  and six jobs (`11WX_1` and `9V62_1`) on `cylab-4gpu` (queue SHA-256
  `9ca8ead3c32aeb7bce566be7856b1d43ddc58d24106fb63ec3587d01276e685a`).
  The original frozen Deep queue SHA-256 remains
  `a4734f898eb23fd05b76168fa98dd2233666b36e79d01c12a8a63029713fd7e6`.
- Concurrent Deep production started on the four-GPU host at about 20:06 CST
  and on the eight-GPU host at about 20:22 CST. At 20:23, four Deep workers were
  active on the four-GPU host, three Deep workers used the previously idle
  eight-GPU cards, and five Broad workers continued on the other cards: all 12
  GPUs were doing real MD work. The eight-GPU Deep dispatcher is allowed to use
  GPUs 0-7 and will fill each card as its final Broad replica exits. Separate
  read-only monitors report no alert. A split finalizer will wait for 18/18 and
  6/6 shard markers, import and hash-verify the six four-GPU results, write a
  global 24/24 Deep marker and revoke the one-purpose transfer credential.

## Remote production

- Host: `cylab-4gpu` (`zju109092237`).
- Root: `/home/liukaining/lockbox36_v1`.
- Code root: `/home/liukaining/Latent_space/experiments/lockbox36`.
- Tmux session: `lockbox36_v1_4gpu`.
- Physical GPU allowlist: 1, 2, 3. GPU 0 is excluded because it contains another
  user's process.
- Resource snapshot (2026-08-13): the two cylab hosts contain 12 physical
  48-GB RTX 4090 GPUs. Lockbox currently uses three GPUs (4-GPU host, IDs 1-3),
  but a newly launched four-GPU training job from another user is sharing all
  four GPUs on that host. The 8-GPU host has two four-GPU BioKinema training
  jobs and no idle GPU. Therefore the current Lockbox allocation is three
  shared GPUs, with zero additional idle GPUs available for safe expansion.
  No other user's process may be stopped. Expansion requires a genuinely idle
  GPU and a disjoint queue allocation to prevent duplicate replicas.
- Deployed archive SHA-256:
  `eacf6178367a76a6b837b7c0ff1c135f41ee701182c3eac04d08bf2161c04bac`.
- System preparation: 36/36 complete.
- Technical preflight: PASS (1 ns, 101 frames, GROMACS 2025.2).
- Broad production: RUNNING. Three of 108 broad replicas are complete
  (`11GZ_1` replicas 1-3). The dispatcher has started `11WX_1` replicas 1-3 on
  the released GPUs.
- Deep production: pending broad completion.
- First completed-trajectory performance: approximately 550 ns/day (8 h 43 min
  for 200 ns). At this rate, the broad stage is approximately 13 days and the
  deep extensions add approximately 12 days; allow 3-4 weeks because system
  sizes vary.
- Storage headroom at the continuation check: 7.1 TB free on `/home`; projected
  campaign output is approximately 0.5-0.7 TB.

## Preparation provenance

Input structures with missing side-chain heavy atoms are repaired with PDBFixer
before topology generation. The repair audit records input/output hashes,
residue and heavy-atom counts, added atom identities, missing-residue segments,
and displacement of observed heavy atoms. Missing residues are never built. All
36 repaired systems passed topology construction and energy minimization.

## Runtime correction

The first launch was stopped during NVT because three independent GROMACS jobs
each pinned their OpenMP threads to CPU cores 0-11. No production MD had begun.
That incomplete attempt is preserved under
`quarantine/pre_pin_contention/`. Production was restarted with `-pin off`, so
the operating system distributes the 36 worker threads across the host CPUs.

## Completion gates

1. `systems/systems.complete.json` - present.
2. `preflight/preflight.complete.json` - present.
3. `runs/broad.complete.json` - absent while broad production is running.
4. `runs/deep.complete.json` - absent until deep extensions finish.

## Read-only monitoring

Persistent watcher: tmux session `lockbox36_monitor`, sampling every 600 s.
It writes `/home/liukaining/lockbox36_v1/monitor/latest.json` and appends
`history.jsonl`. It creates `ALERT.json` only for a missing production session,
absence of both dispatcher and MD workers before broad completion, fatal tokens
in an active MD log, or less than 500 GiB free space. It never restarts or kills
a process (`automatic_action_taken=false`).

```bash
# Current eight-GPU shard
ssh -o BatchMode=yes cylab-8gpu "tmux has-session -t lockbox36_broad_8gpu"
ssh -o BatchMode=yes cylab-8gpu "cat /data/hdd/liukaining/lockbox36_v1/monitor/latest.json"
ssh -o BatchMode=yes cylab-8gpu "test -f /data/hdd/liukaining/lockbox36_v1/monitor/ALERT.json && cat /data/hdd/liukaining/lockbox36_v1/monitor/ALERT.json || echo NO_ALERT"
ssh -o BatchMode=yes cylab-8gpu "ps -u liukaining -o pid=,etime=,cmd= | grep '[g]mx mdrun'"
ssh -o BatchMode=yes cylab-8gpu "nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader"
ssh -o BatchMode=yes cylab-8gpu "find /data/hdd/liukaining/lockbox36_v1/runs -name 'completed_200ns.json' -print"

# Preserved four-GPU outputs
ssh -o BatchMode=yes cylab-4gpu "tmux has-session -t lockbox36_v1_4gpu"
ssh -o BatchMode=yes cylab-4gpu "cat /home/liukaining/lockbox36_v1/monitor/latest.json"
ssh -o BatchMode=yes cylab-4gpu "test -f /home/liukaining/lockbox36_v1/monitor/ALERT.json && cat /home/liukaining/lockbox36_v1/monitor/ALERT.json || echo NO_ALERT"
ssh -o BatchMode=yes cylab-4gpu "ps -u liukaining -o pid=,etime=,cmd= | grep '[g]mx mdrun'"
ssh -o BatchMode=yes cylab-4gpu "nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader"
ssh -o BatchMode=yes cylab-4gpu "find /home/liukaining/lockbox36_v1/runs -name 'completed_200ns.json' -print"
```
