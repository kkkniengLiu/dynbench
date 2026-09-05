# Rate-distortion control v1: preflight NO-GO

The first preflight used independent finite Markov-chain samples at each rate.
Although every transformed transition matrix had exactly the same theoretical
stationary distribution, a 101-frame slow chain did not reproduce that
distribution closely enough in a single trajectory. On the preflight protein,
the empirical state-occupancy total-variation distance was 0.43–0.78 and the
Layer-2 pass fraction moved across rate arms. No full-cohort result or completion
marker was produced from this design.

The design was stopped before interpretation and replaced by v2, which fixes
the exact emitted coordinate multiset within each protein and seed and changes
only its microstate order. The v1 preflight is retained as an implementation
record and must not be used as scientific evidence.

