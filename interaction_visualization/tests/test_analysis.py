from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from MDAnalysis.coordinates.XTC import XTCWriter

from analysis import CUTOFF_A, analyze, inspect_trajectory
from diagram import _heat, interaction_diagram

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
    contacted = int(result.residue_info["contacted"].sum())
    atom_names = {name.strip() for value in result.interactions["ligand_atom"] for name in str(value).split(",") if name.strip()}
    assert svg.count("stroke-dasharray=\"1.5 5.5\"") == contacted
    assert svg.count("<title>") == contacted
    assert "PHE 331A" in svg and "TRP 279A" in svg
    assert "100%" in svg
    assert "Lowest 3.52 Å" in svg and "PHE 331 (A)" in svg
    assert "heat-cloud" not in svg and "heatCloud" not in svg
    assert svg.count('class="heat-label"') == len(atom_names)
    assert svg.count('class="ligand-contact"') == len(atom_names)
    assert 'class="protein-atoms"' in svg and ">N</text>" in svg
    assert "Protein atoms:" in svg
    compact = interaction_diagram(result, show_atoms=False)
    assert "ligand-contact" not in compact and "protein-atoms" not in compact
    assert "Ligand atom heat" in svg and ">C12</text>" in svg
    assert "Contact heat" in svg and 'url(#heatScale)' in svg and ">50%</text>" in svg
    assert svg.count('class="heat-ring"') == contacted * 3
    assert svg.count('stroke-width="2.4"') == contacted
    assert _heat(0.0) == "#fef9c3" and _heat(1.0) == "#8f1d1c"
    assert _heat(0.5) not in {_heat(0.0), _heat(1.0)}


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


def test_stride_and_invalid_inputs(tmp_path):
    with pytest.raises(ValueError):
        analyze(DEMO, None, 534, stride=0)
    with pytest.raises(ValueError):
        analyze(DEMO, None, 99999)
    with pytest.raises(FileNotFoundError):
        inspect_trajectory(tmp_path / "missing.pdb")
