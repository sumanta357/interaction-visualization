# Interaction Visualization

## Home page and accounts

The app opens on a home page with an animated hero, a login form and an account creation form. Accounts and passwords are handled by [Supabase Auth](https://supabase.com/auth); the app calls Supabase's Auth REST API. You must log in before the contact explorer opens, and **Sign out** is at the top of the sidebar.

Set the Supabase project URL and the **anon / publishable** key (never the `service_role` key) as Streamlit secrets or environment variables:

```toml
SUPABASE_URL = "https://your-project.supabase.co"
SUPABASE_ANON_KEY = "your anon key"
```

In Streamlit Community Cloud, add them under **App settings → Secrets**. For a local run, put the same lines in `.streamlit/secrets.toml` or export them in your shell. Without these values the home page shows a setup note and keeps the tool closed.

On Supabase, enable the Email provider (Authentication → Providers). If **Confirm email** is on, a new account must open the link in the confirmation email before the first login. The link returns to the project's Site URL; set that to the app URL. Sign-up passwords need at least 8 characters in this app.

## Explore a trajectory

Use **Trajectory window** to select an inclusive range of analysed frames or **Inspect one frame** for a single sample. The overview shows all unfiltered PLIP records, with the window in teal. The diagram, statistics, contact lifetimes, plots and table exports use the selected samples. The 3D pocket uses the first frame in the window. Saving JSON retains the complete analysis.

The heatmap shows counts per residue or ligand–residue pair over time. The row percentage counts distinct samples with a contact. **Pair occupancy** shows the same percentage as a ligand-site × residue matrix. Frames with no matching contacts remain in the denominator. Filters apply before the occupancy threshold.

The timeline stacks interaction counts by PLIP type and plots the minimum reported distance below. Missing distances leave gaps. XTC, TRR and DCD use increasing reader timestamps in ps or ns. Other inputs, including the illustrative 12-frame PDB, use original frame numbers. Frame numbers reflect stride and the source trajectory. Percentages are sample-weighted.

The contact map shows one line per distinct combination of residue, protein atom set, ligand site and interaction type. Each side label gives the minimum PLIP distance and the percentage of analysed frames containing that contact. Repeated events within one frame count once.

Ligand percentages include any matching interaction at that site. A group such as an aromatic ring gets one marker at its centre. The figure key lists its members. A group member only receives an individual label when it also has a single-atom contact. Ambiguous atom matches are omitted from the drawing with a warning and remain in the table.

The 3D pocket shows the first selected frame. Each dashed line uses the PLIP atom positions or group centres. The label gives the residue, ligand site, PLIP distance in Å and the percentage of selected frames with that contact. Hover a ligand atom to see the percentage of selected frames with any contact at that atom. Hydrogens are hidden in the 3D view. The print figure callouts show the same contact percentages. Water bridges pass through the water oxygen and report the ligand–water distance. Choose **Whole pocket** to label nearby residues or **Hidden** to suppress residue names. Use the separate toggle for ligand names and distances. **Protein style** shows the protein as ball and stick, sticks or lines. **Ligand colors** uses one color or colors each atom by element. **Background** is white or black. **Pocket PDB for PyMOL** downloads the frame, and **PyMOL script (.pml)** adds the selected style, colors and PLIP contact lines. Put both files in one folder and run the PML with File → Run Script in PyMOL.

The camera icon exports the rotated scene at 4500 × 3600 pixels. The publication layout uses a separate fixed orthographic projection with external labels and up to 14 contacts per panel. Download each panel as a 4800-pixel-wide PNG at 600 dpi, SVG or PDF.

The app has a bundled 1EVE demo (acetylcholinesterase + donepezil, 12 frames in three ligand poses, so occupancy varies from 25% to 75%). Upload a topology and a trajectory to analyse your own system.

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
4. Pick a frame stride (in frames, or in ps when the trajectory has a time step) and a maximum number of frames.
5. Click **Analyse**. Filter by type, residue, minimum pair occupancy (10% to 100%) or distance. Use the diagram, heatmap, 3D pocket and frame timeline. Export diagrams as SVG, PNG or PDF and tables as CSV.
6. Use **Save result (JSON)** to download a finished run.

Occupancy is shown to one decimal place in the diagram, heatmap and tables. The minimum occupancy filter compares this same value, so a contact shown as 50% passes "≥ 50%". The **Contact summary** table also gives the longest run of consecutive analysed frames, the number of separate runs, and the first and last frame with each contact.

The 1EVE demo loads and runs automatically when no files are uploaded. Its ligand visits three poses in 12 frames, so pairs show 25%, 50% or 75% occupancy and the heat changes between them.

### Periodic boundaries

The app makes a split ligand whole in each frame: it joins the ligand atoms by minimum image across the box and moves the ligand inside the box by whole box lengths. This keeps the protein geometry unchanged. It expects drug-like ligands smaller than half the box. Other broken molecules (protein or water) are not repaired, so whole, centred trajectories still give the best results.

```bash
gmx trjconv -s topol.tpr -f traj.xtc -o centered.xtc -pbc mol -center
```

## How it works

1. MDAnalysis reads the topology/trajectory and selects frames by stride.
2. For each frame, the app writes a temporary PDB with all protein atoms, the selected ligand and waters near the ligand (within the 6 Å cutoff plus the ligand's own extent, and a small margin).
3. PLIP (`PDBComplex`) analyses that PDB with `BS_DIST = 6.0`. Bulk water is left out only to speed up PLIP; waters near the ligand are kept for water bridges.
4. Nearby residues come from PLIP's binding site (`bs_res`), so they are exactly the protein residues with an atom inside the 6 Å cutoff.
5. The contact matrix stores the lowest PLIP distance for each (ligand atom/group, residue) pair. Occupancy is the number of analysed frames with any PLIP interaction for that pair divided by the number of analysed frames.
6. For the 2D diagram, OpenBabel reads the first analysed ligand frame and perceives bond orders. RDKit lays the ligand out in 2D and draws it as SVG. Each protein contact is linked to its ligand atom or group centre.
7. Frames are analysed in a small pool of worker processes (up to 4, Linux only). Each worker opens its own copy of the input. Results keep frame order.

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
| `app.py` | Streamlit app: login gate, uploads, ligand/frame controls, heat diagram and tables |
| `home.py` | Home page: animated hero, feature cards, login and account creation forms |
| `auth.py` | Supabase Auth calls: sign up, log in, token refresh, sign out |
| `analysis.py` | Trajectory reading, per-frame PDB export, PLIP calls and matrices |
| `diagram.py` | PoseView-style 2D SVG interaction diagram with MD heat overlay (RDKit + OpenBabel) |
| `demo/1EVE_donepezil.pdb` | One-frame 1EVE protein chain A + donepezil (E20 2001) demo, from RCSB PDB. The app builds the 12-frame demo trajectory from it at run time by shifting the ligand along x (0, +5 or +8 Å) |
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
- A larger frame count takes longer. The 26,729-atom example used during development took about 0.6 s per frame. A few worker processes speed up multi-frame runs, at the cost of more memory.
- Occupancy is the fraction of analysed frames with a contact, not a time-weighted occupancy. With a constant stride and saved frames, the two are the same.
- A split ligand is made whole automatically. Other periodic-boundary wrapping (protein, water) is not repaired. Whole, centred trajectories still give the best results.
- Saved results are plain JSON and contain the input summary and the snapshot coordinates. Treat them as you treat your input files.
- The demo is a crystal structure with a moved ligand, not a simulation trajectory.
- The 2D diagram uses the first analysed ligand frame for bond orders and 2D layout. It draws protein residues only: water molecules are not shown as separate badges, and water bridges appear as a contact on the protein residue. Ligand hydrogens are hidden.
- Residue rows follow the ordering of the target sites in 2D. Use the 3D view for spatial context.
- The heat shows contact frequency across frames, not distance. Distance is in the hover text and the tables.
- The 3D view highlights contacts matching the filters. Solid sticks show within-residue proximity only. The timeline includes frames with zero matching interactions.

## Data and hosting

The bundled reference uses [RCSB PDB 1EVE](https://www.rcsb.org/structure/1EVE) protein ATOM records and E20 HETATM records, keeping blank or A alternate locations. Waters and other hetero residues are omitted to match the nine-contact test fixture. Uploads retain nearby waters for water-bridge detection.

Use Python 3.12 on Streamlit Community Cloud with entry point `interaction_visualization/app.py`. Linux dependencies are listed in `packages.txt`. Set `SUPABASE_URL` and `SUPABASE_ANON_KEY` in the app secrets for the login page. Each upload is limited to 190 MiB. Analysis runs in a separate process. Only the bundled demo is cached across sessions. Each run uses temporary copies of uploaded files. Large jobs can exceed free hosting memory.
