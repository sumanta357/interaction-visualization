from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from MDAnalysis.coordinates.XTC import XTCWriter

from analysis import CUTOFF_A, analyze, inspect_trajectory
from diagram import interaction_diagram

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "demo" / "1EVE_donepezil.pdb"


@pytest.fixture(scope="module")
def demo_result():
    info = inspect_trajectory(DEMO)
    ligand = next(c for c in info.ligands if c.resname == "E20")
    return info, analyze(DEMO, None, ligand.index, max_frames=1)


def test_demo_ligand_is_found():
    info = inspect_trajectory(DEMO)
    assert info.n_frames == 1
    assert [(c.resname, c.resid, c.chain) for c in info.ligands] == [("E20", 2001, "A")]


def test_demo_heatmap_values_and_names(demo_result):
    _, result = demo_result
    assert result.frames == 1
    assert result.ligand_label == "E20 2001"
    assert len(result.interactions) == 9
    assert set(result.interactions["type"]) == {"Hydrophobic", "Hydrogen bond", "Pi-stacking", "Pi-cation"}

    assert result.matrix.loc["C12", "PHE 331 (A)"] == pytest.approx(3.52)
    assert result.matrix.loc["C1,C2,C3,C4,C5,C6", "TRP 279 (A)"] == pytest.approx(4.12)
    assert result.matrix.loc["N14", "PHE 330 (A)"] == pytest.approx(4.06)
    assert result.matrix.loc["O24", "PHE 288 (A)"] == pytest.approx(4.0)
    assert result.occupancy.loc["C12", "PHE 331 (A)"] == 1.0

    assert len(result.residue_info) == 24
    assert int(result.residue_info["contacted"].sum()) == 6
    assert bool(result.residue_info.loc["TRP 84 (A)", "contacted"])
    assert not bool(result.residue_info.loc["ASP 72 (A)", "contacted"])

    hbond = result.interactions[result.interactions["type"] == "Hydrogen bond"].iloc[0]
    assert (hbond["residue_atom"], hbond["ligand_atom"]) == ("N", "O24")
    assert hbond["ligand_resname"] == "E20"
    assert hbond["ligand_resid"] == 2001


def test_cutoff_and_matrix_consistency(demo_result):
    _, result = demo_result
    assert (result.residue_frames["min_distance_A"] <= CUTOFF_A + 0.011).all()
    assert (result.interactions["distance_A"] > 0).all()

    for (lig_atom, residue), group in result.interactions.groupby(["ligand_atom", "residue"]):
        assert result.matrix.loc[lig_atom, residue] == pytest.approx(round(group["distance_A"].min(), 2))

    assert set(result.matrix.columns) == set(result.residue_info.index)

    contacted = result.residue_info["contacted"].tolist()
    assert contacted == sorted(contacted, reverse=True)


def test_interaction_diagram(demo_result):
    _, result = demo_result
    assert "E20" in result.ligand_pdb
    svg = interaction_diagram(result)
    assert svg.startswith("<svg") and svg.endswith("</svg>")
    assert "class='bond-" in svg
    assert sum(1 for a in range(28) if f"class='atom-{a}'" in svg) == 4
    import xml.etree.ElementTree as ET
    root = ET.fromstring(svg)
    links = [e.get("data-target") for e in root.iter() if e.get("data-target")]
    sites = [e.get("data-site") for e in root.iter() if e.get("data-site")]
    assert len(links) == 9
    assert set(links) == set(sites) == {"C9","C10","C11","C12","N14","O24","C18","G1","G2"}
    assert "N → O24" in svg and "CE2 → C12" in svg
    assert "C1, C2, C3, C4, C5, C6" in svg
    assert "PHE 331 (A)" in svg and "3.52 Å" in svg
    assert "ligand-contact" not in interaction_diagram(result, show_atoms=False)


def test_filtered_group_occupancy(demo_result):
    from dataclasses import replace
    _, result = demo_result
    ring = result.interactions[result.interactions.type=="Pi-stacking"].iloc[:1]
    svg = interaction_diagram(replace(result, interactions=pd.concat([ring, ring]),frames=2))
    assert svg.count('class="contact-link"') == 1
    assert svg.count('class="ligand-contact"') == 1
    assert '>50%</text>' in svg and '>100%</text>' not in svg


def test_pocket_labels(demo_result):
    from views import pocket_figure
    _, result = demo_result
    labels = {a.text for a in pocket_figure(result,details=False).layout.scene.annotations}
    assert labels == set(result.interactions.residue)
    assert not pocket_figure(result,"Hidden",details=False).layout.scene.annotations
    assert len(pocket_figure(result,"Whole pocket").layout.scene.annotations) >= len(labels)


def test_contact_geometry_and_print(demo_result):
    from dataclasses import replace
    from io import BytesIO
    from PIL import Image
    from pocket_export import contact_rows, print_svg, png_bytes, COLORS
    from views import pocket_figure

    _, result = demo_result
    rows = contact_rows(result)
    assert len(rows) == 9
    for row,path,site in rows:
        assert np.linalg.norm(path[0]-path[1]) == pytest.approx(row.distance_A,abs=.006)
    fig = pocket_figure(result)
    lines = [t for t in fig.data if t.mode=="lines+markers"]
    assert len(lines)==9 and all(t.line.color==COLORS[t.name] for t in lines)
    assert any("O24 · 4.00 Å" in a.text for a in fig.layout.scene.annotations)
    sub = replace(result,interactions=result.interactions[result.interactions.type=="Hydrogen bond"])
    assert contact_rows(sub)[0][2]=="O24"
    svg = print_svg(result,fig,rows)
    assert "O24" in svg and "4.00 Å" in svg and "TRP 279" in svg
    with Image.open(BytesIO(png_bytes(svg))) as img:
        assert img.width==4800 and abs(img.info["dpi"][0]-600)<1


def test_xtc_trajectory_and_occupancy(tmp_path):
    import MDAnalysis as mda

    xtc = tmp_path / "demo.xtc"
    u = mda.Universe(str(DEMO))
    with XTCWriter(str(xtc), n_atoms=len(u.atoms)) as writer:
        writer.write(u.atoms)
        writer.write(u.atoms)

    info = inspect_trajectory(DEMO, xtc)
    assert info.n_frames == 2
    ligand = info.ligands[0]
    result = analyze(DEMO, xtc, ligand.index, stride=1, max_frames=2)
    assert result.frames == 2
    assert len(result.interactions) == 18
    assert set(result.interactions["frame"]) == {0, 1}
    interacting_cells = result.matrix.notna().to_numpy()
    assert np.allclose(result.occupancy.to_numpy()[interacting_cells], 1.0)
    assert np.all(result.occupancy.to_numpy()[~interacting_cells] == 0.0)
    assert result.matrix.loc["C12", "PHE 331 (A)"] == pytest.approx(3.52)


def test_split_ligand_is_rejected(tmp_path):
    import MDAnalysis as mda
    from MDAnalysis.coordinates.PDB import PDBWriter

    u = mda.Universe(str(DEMO))
    u.dimensions = np.array([60, 60, 60, 90, 90, 90], dtype=np.float32)
    ligand = next(r for r in u.residues if r.resname.strip() == "E20")
    pos = ligand.atoms.positions.copy()
    pos[pos[:, 0] > np.median(pos[:, 0]), 0] += 60.0
    ligand.atoms.positions = pos
    split = tmp_path / "split.pdb"
    with PDBWriter(str(split), multiframe=False) as writer:
        writer.write(u.atoms)

    ligand_index = next(c.index for c in inspect_trajectory(split).ligands if c.resname == "E20")
    with pytest.raises(ValueError, match="split across periodic boundaries"):
        analyze(split, None, ligand_index, max_frames=1)


def test_occupancy_minimum_filter():
    from session import filter_contacts
    frames = {r: range(n) for r, n in (("RES 1", 20), ("RES 2", 10), ("RES 3", 6), ("RES 4", 1))}
    df = pd.DataFrame([(r, "C1", f, "Hydrophobic") for r, fs in frames.items() for f in fs],
                      columns=["residue", "ligand_atom", "frame", "type"])
    # Occupancies: 100%, 50%, 30%, 5% (bucket 10%). Threshold means at or above.
    cases = [(None, {"RES 1", "RES 2", "RES 3", "RES 4"}), (100, {"RES 1"}),
             (60, {"RES 1"}), (50, {"RES 1", "RES 2"}),
             (30, {"RES 1", "RES 2", "RES 3"}), (10, {"RES 1", "RES 2", "RES 3", "RES 4"})]
    for minimum, expected in cases:
        assert set(filter_contacts(df, 20, minimum=minimum).residue) == expected


def test_stride_and_invalid_inputs(tmp_path):
    with pytest.raises(ValueError):
        analyze(DEMO, None, 534, stride=0)
    with pytest.raises(ValueError):
        analyze(DEMO, None, 99999)
    with pytest.raises(FileNotFoundError):
        inspect_trajectory(tmp_path / "missing.pdb")
