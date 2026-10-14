# Conditional-support reproduction

Python 3 with numpy and pandas. Unzip Source_Data.zip and Supplementary_Software.zip
into the same directory. From that directory run:

    python Supplementary_Software/conditional_support/reproduce.py --source-data Source_Data --out support_reproduction

The output directory must not already exist. This reconstructs all original and
stratified scores from archived binary contact sequences, checks the 436 original
protein scores, computes all 16 intervals, and runs a separate arithmetic verifier.
No server, GPU, model weights or trajectory inference is needed.

Binary arrays inherit the primary analysis contact selection, physical time and
provenance. Their supplied metadata identifies the parent corrected coordinates.
The count/score checks establish reproducibility, not biological validity or a
causal decomposition. The supplied PLAN fixes the post-hoc analysis definition.
Full source data remain the primary analysis; support strata change the target
event population. The script source hashes match the executed frozen workers.
