# Figure 2 protein-icon provenance

The protein cartoons in Figure 2 are deterministic renderings of a real PDB
structure rather than generated illustrations.

- Protein: `9W18_1` (PDB entry `9W18`, chain A)
- Source: Lockbox-36 frozen input structure
- Representation: 3Dmol.js cartoon rendered from five fixed viewpoints
- Use: schematic protein glyphs only; viewpoints do not encode quantitative
  conformational change or model performance

`render_fig2_pdb_icons.js` regenerates the five transparent PNG strips used by
the editable PowerPoint source. The underlying PDB structure is retained in
`frames/`.

The renderer requires Node.js, Playwright, Chrome and a local 3Dmol.js bundle.
Set `THREEDMOL_JS` to the path of `3Dmol-min.js` when running outside the
manuscript workspace.
