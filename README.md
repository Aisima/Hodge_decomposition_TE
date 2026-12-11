# Detecting the Information Flow in Proteins by Hodge Decomposition

MATLAB code accompanying the manuscript of the same title, applied to KRAS.

The method takes the net transfer-entropy (TE) flux between residues, computed
from a dynamic Gaussian Network Model (dGNM), and splits the directed edge flow
on the residue contact graph into three L²-orthogonal parts using combinatorial
Hodge theory:

```
    f  =  grad(phi)   +   curl*(psi)   +   harmonic
          \_________/     \__________/     \________/
           GRADIENT          CURL           HARMONIC
        source -> sink     local 3-clique   circulation around
        hierarchy          circulation      functional loops / cavities
```

The **gradient** term recovers a scalar potential that ranks every residue on a
global source-to-sink hierarchy; the **curl** term measures local recirculation
on three-residue cliques; the **harmonic** term measures topological circulation
around holes in the contact network. Across the KRAS variants studied, the
gradient term carries the overwhelming majority of the flux, and the recovered
potential is strongly anti-correlated with each residue's net outgoing TE.

## Repository layout

```
src/
  GNM_TE_sidechain.m       Stage 1: dGNM + transfer entropy on a
                           side-chain-centroid contact graph
  hodge_decomposition.m    Stage 2: Hodge decomposition of the TE flux
```

## Requirements

- MATLAB (developed on R2023+; no toolboxes beyond core + Bioinformatics
  Toolbox, which supplies `getpdb`/`pdbread` for structure input).
- Internet access on first run if you use `getpdb` to fetch a structure by PDB
  ID; otherwise point the script at a local `.pdb`/`.cif`.

## Usage

The two scripts run in sequence and communicate through the MATLAB workspace.

**Stage 1 — build the model and the TE flux.** Open
`GNM_TE_sidechain.m`, set the PDB identifier near the top
(the line `STR = getpdb(['6MNX']);` — replace `6MNX` with your structure, or
switch to `pdbread` for a local file), then run it. This constructs the
side-chain-centroid contact graph (default cutoff **7.5 Å**), builds the GNM
Kirchhoff matrix, and computes the pairwise transfer entropy. It leaves in the
workspace, among others:

| variable    | meaning                                              |
|-------------|------------------------------------------------------|
| `TrMut`     | N×N rectified TE matrix, `TrMut(i,j) = T_{i->j}`     |
| `Kirchhoff` | GNM Kirchhoff / contact matrix (off-diag −1 = contact) |
| `X, Y, Z`   | Cα coordinates                                       |
| `atomno`    | number of residues N                                 |
| `pdb_id`    | structure identifier (used for output filenames)     |

**Stage 2 — decompose.** With those variables still in the workspace, run
`src/hodge_decomposition.m`. Key parameters at the top of the file:

- `graph_mode = 'contact'` — edges are the GNM contacts. **Required** for the
  harmonic component and β₁ to be physically meaningful (loops are real
  topological holes). `'tetop'` builds a k-nearest-TE graph instead; it is fine
  for the gradient ranking but suppresses harmonic output automatically.
- `n_perm = 500` — permutations for the gradient-fraction significance test.
- `topN = 10` — number of top source/sink/loop residues listed.
- `write_pml = true` — also emit a PyMOL script coloring residues by potential.

Outputs: a text report (`hodge_<PDB>.txt`), summary figures, and an optional
PyMOL `.pml` script with the per-residue potential written to the B-factor
column.

## Notes on graph construction

The contact graph and the GNM dynamics are built on side-chain centroids: each residue node is the mean coordinate of its side-chain heavy atoms, with a virtual Cβ for glycine and a Cα fallback where no side-chain density is available. Contacts use a 7.5 Å cutoff on these centroids, and the resulting Kirchhoff matrix defines the GNM — so the mode spectrum and the transfer-entropy flux all derive from the side-chain-centroid network. The only quantities that remain Cα-based are the stored 3D node coordinates (X, Y, Z), used downstream for geometric placement, visualization, and region assignment. Because centroids of contacting residues sit closer than their Cα atoms, the 7.5 Å cutoff is shorter than a typical ~8 Å Cα cutoff; retune sc_cutoff if the reported mean contact number drifts far from a Cα-graph reference.

## License

Released under the MIT License (see `LICENSE`).

