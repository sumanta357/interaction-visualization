# Interaction Visualization

A PLIP ligand–protein contact view for a GROMACS trajectory: a 2D interaction diagram with a heat overlay from the MD frames.

- The ligand's 2D chemical structure is at the centre.
- Each contacting residue is a badge around it, joined to the ligand atom (or group centre) it contacts by a line.
- **Heat = share of analysed frames with a contact, shown on the residue.** Badge fill goes from pale yellow (rare) to deep red (every frame), and contour rings around the badge get more numerous and stronger as the residue contact becomes more persistent. The contact line is wider and more solid too.
- A strip under the ring lists each contacted ligand atom with the percentage of analysed frames with a contact. Each residue badge also shows its percentage. 
- Badge ring and line colour show the PLIP type. The badge also shows the residue name and the share of frames with a contact.
- Hover a residue for PLIP type, lowest distance and frame count. Residues inside 6 Å with no PLIP interaction are not drawn.

The app has a bundled 1EVE demo (acetylcholinesterase + donepezil, one frame). Upload a topology and a trajectory to analyse your own system.

## Install

Run these commands inside `interaction_visualization/`:

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

PLIP 3.0.2 needs OpenBabel; the `openbabel` wheel is installed with PLIP on Linux. GROMACS is not needed: MDAnalysis reads the topology and trajectory.

## Run

```bash
.venv/bin/streamlit run app.py --server.port 3003
```

Open `http://localhost:3003`. Behind the Freebuff preview proxy, start it with:

```bash
.venv/bin/streamlit run app.py --server.port 3003 --server.address 0.0.0.0 \
  --server.enableCORS false --server.enableXsrfProtection false
```

Use those two proxy flags only on a trusted local preview. Do not expose that server publicly.

## Use

1. Open the input sidebar if it is collapsed.
2. Upload a topology (`.tpr`, `.gro`, `.pdb`, `.psf`, `.pqr`) and optionally a trajectory (`.xtc`, `.trr`, `.dcd`, `.pdb`, `.gro`).
3. Pick the ligand residue. Candidates are all non-protein, non-water residues, sorted by heavy-atom count.
4. Pick a frame stride and a maximum number of frames.
5. Click **Analyse**. Filter by type, residue, pair occupancy or distance. Use the diagram, heatmap, 3D pocket and frame timeline. Export diagrams as SVG, PNG or PDF and tables as CSV.

On the one-frame demo every contact is 100%, so the heat is uniform. Upload a trajectory to see the heat change between atoms and residues.

The 1EVE demo loads and runs automatically when no files are uploaded.

### Before analysis: periodic boundaries

Make the ligand and protein whole and centre the ligand first. PLIP works on one frame at a time and cannot repair a ligand split across the periodic box. The analysis stops with an error if the ligand looks split (its extent is wider than half the box, or a topology bond is longer than 3 Å).

```bash
gmx trjconv -s topol.tpr -f traj.xtc -o centered.xtc -pbc mol -center
```

## How it works

1. MDAnalysis reads the topology/trajectory and selects frames by stride.
2. For each frame, the app writes a temporary PDB with all protein atoms, the selected ligand and waters near the ligand (within the 6 Å cutoff plus the ligand's own extent, and a small margin).
3. PLIP (`PDBComplex`) analyses that PDB with `BS_DIST = 6.0`. Bulk water is left out only to speed up PLIP; waters near the ligand are kept for water bridges.
4. Residues in the ring come from PLIP's binding site (`bs_res`), so they are exactly the protein residues with an atom inside the 6 Å cutoff.
5. The contact matrix stores the lowest PLIP distance for each (ligand atom/group, residue) pair. Occupancy is the number of analysed frames with any PLIP interaction for that pair divided by the number of analysed frames.
6. For the 2D diagram, OpenBabel reads the first analysed ligand frame and perceives bond orders. RDKit lays the ligand out in 2D and draws it as SVG. Residues with at least one PLIP interaction are placed around the ligand by contact direction, spaced evenly, and linked to the contacted atom.
7. Heat per residue is the share of frames with any contact for that residue. Heat per ligand atom is the share of frames where the atom takes part in any PLIP contact. Hotter residues get a darker badge, stronger ring colour and 1 to 3 contour rings (rare to every frame). Ligand atom heat is listed in a fixed strip under the ring, so dense binding sites stay readable. The SVG has its own heat scale with 0–100% ticks in the top-left corner.

PLIP uses the hydrogens already present when the structure has them. If the input has no hydrogens (for example a crystal PDB), PLIP adds polar hydrogens for its analysis. Adding hydrogens with OpenBabel can be non-deterministic; for repeatable hydrogen-bond results, use your protonated GROMACS topology/trajectory.

### Distance reported for each PLIP interaction type

| PLIP type | Distance used in the heatmap |
| --- | --- |
| Hydrophobic | Protein heavy atom to ligand heavy atom |
| Hydrogen bond | Heavy-atom donor to acceptor (`distance_ad`), not H···A |
| Pi-stacking | Protein ring centroid to ligand ring centroid |
| Pi-cation | Ring centroid to charge centre |
| Salt bridge | Positive charge centre to negative charge centre |
| Halogen bond | Ligand halogen to protein acceptor atom |
| Water bridge | Ligand atom to bridging water oxygen (the ligand–water leg) |
| Metal complex | Metal atom to target atom |

All rows and tables are built from PLIP's Python API (`plip.structure.preparation.PDBComplex`). PLIP version is pinned to 3.0.2.

## Project files

| File | Purpose |
| --- | --- |
| `app.py` | Streamlit app: uploads, ligand/frame controls, heat diagram and tables |
| `analysis.py` | Trajectory reading, per-frame PDB export, PLIP calls and matrices |
| `diagram.py` | PoseView-style 2D SVG interaction diagram with MD heat overlay (RDKit + OpenBabel) |
| `demo/1EVE_donepezil.pdb` | One-frame 1EVE protein chain A + donepezil (E20 2001) demo, from RCSB PDB |
| `tests/test_analysis.py` | PLIP demo check, XTC check, matrix and diagram checks |
| `requirements.txt` | Pinned Python dependencies |

## Python API

```python
from analysis import inspect_trajectory, analyze
from diagram import interaction_diagram

info = inspect_trajectory("topol.tpr", "centered.xtc")
ligand = info.ligands[0]

result = analyze(
    "topol.tpr", "centered.xtc", ligand.index,
    stride=10, max_frames=50, cutoff=6.0,
)
print(result.interactions)
print(result.matrix)       # ligand atom/group x residue, lowest PLIP distance
print(result.occupancy)    # ligand atom/group x residue, fraction of frames
svg = interaction_diagram(result)   # 2D interaction heat diagram, SVG text
```

`ligand.index` is the MDAnalysis residue index (`resindex`), as listed by `inspect_trajectory`.

## Tests

```bash
.venv/bin/pytest -q
```

The tests use the bundled single-frame demo and a two-frame XTC made from it in a temporary folder. They call PLIP and check known 1EVE contacts, the 6 Å cutoff, matrix aggregation, occupancy, XTC reading, the 2D heat diagram and the split-ligand guard.

## Limits

- One ligand residue per run. For multiple copies, choose the residue you want from the ligand list.
- PLIP analyses each selected frame separately. Maximum 500 frames in the UI; the Python API has no fixed limit.
- A larger frame count takes longer. The 26,729-atom example used during development took about 0.6 s per frame.
- Occupancy is the fraction of analysed frames with a contact, not a time-weighted occupancy. With a constant stride and saved frames, the two are the same.
- A ligand split by a periodic boundary stops the run with an error. The rest of the PBC wrapping (protein, water) is not repaired. Whole, centred trajectories are required.
- The demo is a crystal structure, not a simulation trajectory.
- The 2D diagram uses the first analysed ligand frame for bond orders and 2D layout. It draws protein residues only: water molecules are not shown as separate badges, and water bridges appear as a contact on the protein residue. Ligand hydrogens are hidden.
- Residue badges do not follow the exact 3D position; they are spread around the ligand, so the ordering follows the contact direction, not the binding-pocket geometry.
- The heat shows contact frequency across frames, not distance. Distance is in the hover text and the tables.
- The 3D view shows the first selected frame and the unfiltered pocket. Connections indicate proximity only. The timeline includes frames with zero matching interactions.

## Data and hosting

The bundled reference uses [RCSB PDB 1EVE](https://www.rcsb.org/structure/1EVE) protein ATOM records and E20 HETATM records, keeping blank or A alternate locations. Waters and other hetero residues are omitted to match the nine-contact test fixture. Uploads retain nearby waters for water-bridge detection.

Use Python 3.12 on Streamlit Community Cloud with entry point `interaction_visualization/app.py`. Linux dependencies are listed in `packages.txt`. Each upload is limited to 190 MiB. Analysis runs in a separate process. Only the bundled demo is cached across sessions. Each run uses temporary copies of uploaded files. Large jobs can exceed free hosting memory.
