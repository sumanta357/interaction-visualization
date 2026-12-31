from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from MDAnalysis.coordinates.XTC import XTCWriter

from analysis import CUTOFF_A, analyze, inspect_trajectory
from diagram import interaction_diagram
from session import demo_trajectory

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
    try:
        png = png_bytes(svg)
    except OSError:
        pytest.skip("Cairo library is not available for PNG export")
    with Image.open(BytesIO(png)) as img:
        assert img.width==4800 and abs(img.info["dpi"][0]-600)<1


def test_pocket_view_options_and_pymol_export(demo_result):
    from pocket_export import pymol_script
    from views import ELEMENT_COLORS, pocket_figure

    _, result = demo_result
    dark = pocket_figure(result, protein_style="Lines", ligand_colors="By atom (element)", background="Black")
    assert dark.layout.scene.bgcolor == "#000000"
    protein = [t for t in dark.data if t.legendgroup in ("Pocket", "Contacts")]
    assert protein and all(t.mode == "lines" for t in protein)
    ligand = next(t for t in dark.data if t.name == "Ligand" and t.mode == "markers")
    assert len(ligand.marker.color) == len(ligand.x) and len(set(ligand.marker.color)) > 1
    assert ELEMENT_COLORS["O"] in ligand.marker.color and ELEMENT_COLORS["N"] in ligand.marker.color

    sticks = pocket_figure(result, protein_style="Sticks")
    default = pocket_figure(result)
    assert next(t for t in sticks.data if t.legendgroup == "Pocket").line.width > \
        next(t for t in default.data if t.legendgroup == "Pocket").line.width
    assert pocket_figure(result, background="White").layout.scene.bgcolor == "#ffffff"

    script = pymol_script(result, "Lines", "By atom (element)", "Black")
    assert "load pocket-frame-0.pdb" in script and "bg_color black" in script
    assert "show lines, polymer.protein" in script and "color atomic" in script
    assert "distance plip_01," in script and "0x" in script
    assert "show sticks, polymer.protein" in pymol_script(result, "Sticks")
    assert "color orange" in pymol_script(result)


def test_pocket_window_contacts(demo_result):
    from dataclasses import replace
    from pocket_export import contact_rows, shown_distance
    from views import contact_occupancy, pocket_figure

    _, result = demo_result
    # Frame 1 adds a contact that frame 0 does not have.
    extra = result.interactions.iloc[[0]].assign(frame=1, residue="PHE 288 (A)", residue_restype="PHE",
                                                 residue_resnr=288, residue_chain="A",
                                                 residue_atom="CA", ligand_atom="C1", type="Hydrophobic")
    extra.index = [len(result.interactions)]
    paths = dict(result.contact_paths)
    paths[extra.index[0]] = ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0))
    window = replace(result, interactions=pd.concat([result.interactions, extra]), frames=2,
                     frame_ids=[0, 1], contact_paths=paths)
    # The later-frame contact is drawn on the shown frame's atoms, with the window percentage.
    links = contact_rows(window)
    assert len(links) == len(result.interactions) + 1
    pct = contact_occupancy(window.interactions, 2)[0]
    fig = pocket_figure(window, occupancy=contact_occupancy(window.interactions, window.frames))
    row, path, _ = next(l for l in links if l[0].ligand_atom == "C1" and l[0].residue_atom == "CA")
    assert any(a.text.endswith(f"C1 · {shown_distance(path):.2f} Å · 50%") for a in fig.layout.scene.annotations)
    assert any("PHE 288 (A)" in a.text and "O24 · 4.00 Å · 50%" in a.text for a in fig.layout.scene.annotations)
    assert not any(t.text and t.text[0].startswith("Frame ") for t in fig.data if t.mode == "markers" and t.text)
    assert pct[("PHE 288 (A)", extra.iloc[0].type, "C1", "CA")] == 0.5


def test_pocket_occupancy_and_hidden_hydrogens(demo_result):
    from dataclasses import replace
    from views import contact_occupancy, pocket_figure

    _, result = demo_result
    contacts, sites = contact_occupancy(result.interactions, 1)
    assert contacts[("PHE 288 (A)", "Hydrogen bond", "O24", "N")] == 1.0 and sites["O24"] == 1.0

    # Frame 0 has every contact; frame 1 drops O24, so O24 falls to 50% and the rest stay at 100%.
    window = replace(result, interactions=pd.concat(
        [result.interactions, result.interactions[result.interactions.ligand_atom != "O24"].assign(frame=1)],
        ignore_index=True), frame_ids=[0, 1], frames=2)
    fig = pocket_figure(window)
    assert any(a.text.endswith("O24 · 4.00 Å · 50%") for a in fig.layout.scene.annotations)
    assert any(a.text.endswith("C12 · 3.52 Å · 100%") for a in fig.layout.scene.annotations)

    # The static print figure shows the same percentages in its callouts.
    from pocket_export import contact_rows, print_svg
    window_pct, _ = contact_occupancy(window.interactions, 2)
    svg = print_svg(window, pocket_figure(window, details=False), contact_rows(window), window_pct)
    assert "O24  →  N  ·  50%" in svg and svg.count("·  100%") == 8
    ligand = next(t for t in fig.data if t.name == "Ligand" and t.mode == "markers")
    assert any(label.endswith("O24 (O) · 50%") for label in ligand.text)

    # TPR/GRO ligand PDBs can include hydrogens; the 3D view hides them.
    oxygen = next(line for line in result.ligand_pdb.splitlines() if line[12:16].strip() == "O24")
    hydrogen = oxygen[:12] + " H1 " + oxygen[16:30] + f"{float(oxygen[30:38]) + 1.0:8.3f}" + oxygen[38:76] + " H"

    def with_h(pdb):
        lines = pdb.splitlines()
        end = next(i for i, line in enumerate(lines) if line.startswith("END"))
        return "\n".join(lines[:end] + [hydrogen] + lines[end:])

    fig = pocket_figure(replace(result, ligand_pdb=with_h(result.ligand_pdb), snapshot=with_h(result.snapshot)))
    ligand = next(t for t in fig.data if t.name == "Ligand" and t.mode == "markers")
    assert len(ligand.x) == 28 and all("(H)" not in label for label in ligand.text)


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


def test_split_ligand_is_repaired(tmp_path):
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
    result = analyze(split, None, ligand_index, max_frames=1)
    assert result.frames == 1 and len(result.interactions) == 9
    assert result.matrix.loc["C12", "PHE 331 (A)"] == pytest.approx(3.52)


def test_occupancy_minimum_filter():
    from session import filter_contacts
    frames = {r: range(n) for r, n in (("RES 1", 20), ("RES 2", 10), ("RES 3", 6), ("RES 4", 1))}
    df = pd.DataFrame([(r, "C1", f, "Hydrophobic") for r, fs in frames.items() for f in fs],
                      columns=["residue", "ligand_atom", "frame", "type"])
    # Occupancies: 100%, 50%, 30%, 5%, compared with the shown 1-decimal percentage.
    cases = [(None, {"RES 1", "RES 2", "RES 3", "RES 4"}), (100, {"RES 1"}),
             (60, {"RES 1"}), (50, {"RES 1", "RES 2"}),
             (30, {"RES 1", "RES 2", "RES 3"}), (10, {"RES 1", "RES 2", "RES 3"})]
    for minimum, expected in cases:
        assert set(filter_contacts(df, 20, minimum=minimum).residue) == expected
    # 199 of 200 frames is 99.5%: it passes 90% but not 100%.
    edge = pd.DataFrame([("RES 5", "C1", f, "Hydrophobic") for f in range(199)], columns=df.columns)
    assert set(filter_contacts(edge, 200, minimum=90).residue) == {"RES 5"}
    assert filter_contacts(edge, 200, minimum=100).empty


def test_contact_lifetime():
    from analysis import contact_lifetime
    df = pd.DataFrame(
        {"residue": ["A"] * 5 + ["B"] * 3 + ["C"] * 3, "ligand_atom": ["C1"] * 11,
         "frame": [0, 10, 20, 30, 40, 0, 20, 40, 10, 20, 40], "type": ["Hydrophobic"] * 11})
    table = contact_lifetime(df, [0, 10, 20, 30, 40]).set_index("residue")
    assert table.loc["A", ["frames_seen", "longest_run", "runs", "first_frame", "last_frame"]].tolist() == [5, 5, 1, 0, 40]
    # Strided frames are consecutive analysed frames; gaps split runs.
    assert table.loc["B", ["frames_seen", "longest_run", "runs", "first_frame", "last_frame"]].tolist() == [3, 1, 3, 0, 40]
    assert table.loc["C", ["frames_seen", "longest_run", "runs", "first_frame", "last_frame"]].tolist() == [3, 2, 2, 10, 40]


def test_save_load_result(demo_result):
    from analysis import RESULT_VERSION, load_result, save_result

    info, result = demo_result
    ligand_index = next(c.index for c in info.ligands if c.resname == "E20")
    settings = {"ligand_index": ligand_index, "start": 0, "stride": 1, "max_frames": 1}
    loaded, loaded_info, loaded_settings = load_result(save_result(result, info, settings))
    assert loaded_settings == settings and loaded_info == info
    assert loaded.frames == result.frames and loaded.frame_ids == result.frame_ids
    assert loaded.ligand_label == result.ligand_label and loaded.ligand_pdb == result.ligand_pdb
    assert loaded.snapshot == result.snapshot and loaded.contact_paths == result.contact_paths
    pd.testing.assert_frame_equal(loaded.interactions, result.interactions)
    pd.testing.assert_frame_equal(loaded.residue_frames, result.residue_frames)
    pd.testing.assert_frame_equal(loaded.residue_info, result.residue_info)
    pd.testing.assert_frame_equal(loaded.matrix, result.matrix)
    pd.testing.assert_frame_equal(loaded.occupancy, result.occupancy)
    with pytest.raises(ValueError, match="Not a valid saved result"):
        load_result(b"not json")
    with pytest.raises(ValueError, match="unsupported result version"):
        load_result(save_result(result, info, settings).replace(str(RESULT_VERSION).encode(), b"0", 1))


def test_multi_frame_demo_occupancy_and_diagram(tmp_path):
    demo_traj = demo_trajectory(DEMO, tmp_path / "demo12.pdb")
    info = inspect_trajectory(DEMO, demo_traj)
    assert info.n_frames == 12 and info.dt_ps is None
    ligand = next(c for c in info.ligands if c.resname == "E20")
    result = analyze(DEMO, demo_traj, ligand.index, max_frames=12)
    assert result.frames == 12 and len(result.interactions) == 123
    pairs = result.interactions.groupby(["residue", "ligand_atom"]).frame.nunique() * 100 / 12
    assert set(pairs.round(1)) == {25.0, 50.0, 75.0}
    svg = interaction_diagram(result)
    assert ">50%</text>" in svg and ">25%</text>" in svg
    # No contact link is present in every frame, so no contact link shows 100%.
    assert "100.0% ·" not in svg
    assert "50.0% · 6 of 12 frames" in svg and "25.0% · 3 of 12 frames" in svg
    from trajectory import sample_window, raster, occupancy, time_graph, clock
    assert clock(result)[1] == "Frame"
    early = sample_window(result,0,2)
    later = sample_window(result,3,5)
    assert early.frames == 3 and len(early.interactions) == 27
    assert "Frames 0–2" in interaction_diagram(early)
    assert "100.0% · 3 of 3 frames" in interaction_diagram(early)
    assert not early.interactions.residue.equals(later.interactions.residue.reset_index(drop=True))
    assert occupancy(early)[1].loc["C12","PHE 331 (A)"] == 100
    assert raster(result)[1].sum().sum() == 123
    assert time_graph(early)[1]["Interactions"].tolist() == [9,9,9]
    # The 3D view draws every window contact on the first frame's structure, with the window percentage.
    from pocket_export import contact_rows, shown_distance
    from views import contact_occupancy, pocket_figure
    links = contact_rows(result)
    assert len(links) == 31
    for row, path, _ in links:
        assert shown_distance(path) == pytest.approx(np.linalg.norm(path[-1] - path[0]), abs=.006)
        if row.frame == 0:
            assert shown_distance(path) == pytest.approx(row.distance_A, abs=.006)
    fig = pocket_figure(result)
    pct = contact_occupancy(result.interactions, result.frames)[0]
    texts = [a.text for a in fig.layout.scene.annotations]
    assert len(texts) == 31 and any("PHE 288 (A)" in t and "50%" in t for t in texts)
    for row, path, site in links:
        share = f"{pct[(row.residue, row.type, row.ligand_atom, row.residue_atom)]:.0%}"
        assert any(t.endswith(f"{site} · {shown_distance(path):.2f} Å · {share}") for t in texts)
    # One ligand: no pose copies, and a later-frame contact line is longer on the shown frame.
    ligand = next(t for t in fig.data if t.name == "Ligand" and t.mode == "markers")
    assert len(ligand.x) == 28
    assert not any(t.text and t.text[0].startswith("Frame ") for t in fig.data if t.mode == "markers" and t.text)
    gly = next(t for t in texts if "GLY 328 (A)" in t)
    assert gly.endswith("O24 · 8.31 Å · 25%")


def test_time_graph_missing_contacts_and_stride(demo_result):
    from dataclasses import replace
    from trajectory import sample_window, clock, raster, occupancy, time_graph
    _, raw = demo_result
    rows = raw.interactions.iloc[[0,0]].copy()
    timed = replace(raw,frame_ids=[0,5,10],frame_times=(1000,1020,1050),frames=3,interactions=rows)
    axis,unit = clock(timed)
    assert unit=="Time (ns)" and np.allclose(axis,[1,1.02,1.05])
    assert occupancy(timed)[1].iloc[0,0]==33.3
    assert raster(timed,True)[1].iloc[:,1].tolist()==[2,0,0]
    graph,table = time_graph(timed)
    assert table["Interactions"].tolist()==[2,0,0]
    assert pd.isna(table.loc[5,"Minimum distance (Å)"])
    assert list(graph.data[0].x)==list(axis)
    empty = sample_window(timed,5,10)
    assert time_graph(empty)[1]["Interactions"].tolist()==[0,0]
    assert clock(replace(timed,frame_times=(0,0,0)))[1]=="Frame"


def test_multi_frame_diagram_and_parallel(tmp_path):
    import MDAnalysis as mda

    u = mda.Universe(str(DEMO))
    ligand = next(r for r in u.residues if r.resname.strip() == "E20")
    base = ligand.atoms.positions.copy()
    xtc = tmp_path / "three.xtc"
    with XTCWriter(str(xtc), n_atoms=len(u.atoms)) as writer:
        writer.write(u.atoms)
        writer.write(u.atoms)
        ligand.atoms.positions = base + np.array([5.0, 0.0, 0.0], dtype=np.float32)
        writer.write(u.atoms)

    ligand_index = next(c.index for c in inspect_trajectory(DEMO, xtc).ligands if c.resname == "E20")
    sequential = analyze(DEMO, xtc, ligand_index, max_frames=3, workers=1)
    parallel = analyze(DEMO, xtc, ligand_index, max_frames=3)
    assert parallel.frames == 3 and sequential.interactions.equals(parallel.interactions)
    pairs = parallel.interactions.groupby(["residue", "ligand_atom"]).frame.nunique() * 100 / 3
    # PHE 331 C12 appears in the two unchanged frames only: 66.7%, not 100%.
    assert pairs.loc[("PHE 331 (A)", "C12")] == pytest.approx(66.6667, abs=0.01)
    svg = interaction_diagram(parallel)
    assert ">66.7%</text>" in svg and ">33.3%</text>" in svg
    assert "100.0% ·" not in svg
    assert "66.7% · 2 of 3 frames" in svg and "33.3% · 1 of 3 frames" in svg


def test_stride_and_invalid_inputs(tmp_path):
    with pytest.raises(ValueError):
        analyze(DEMO, None, 534, stride=0)
    with pytest.raises(ValueError):
        analyze(DEMO, None, 99999)
    with pytest.raises(FileNotFoundError):
        inspect_trajectory(tmp_path / "missing.pdb")
