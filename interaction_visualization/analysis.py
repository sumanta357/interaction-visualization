from __future__ import annotations

import json
import logging
import math
import os
import re
import tempfile
import warnings
from dataclasses import asdict, dataclass
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.coordinates.PDB import PDBWriter
from MDAnalysis.exceptions import NoDataError

warnings.filterwarnings("ignore", category=UserWarning, module="MDAnalysis")

CUTOFF_A = 6.0
# PLIP keeps waters up to ligand extent + cutoff from the ligand; add a small margin for hydrogens.
WATER_BUFFER_A = 2.5

_RES_KEY = re.compile(r"^(-?\d+)(.*)$")
_NATURAL = re.compile(r"(\d+)")


@dataclass
class LigandCandidate:
    index: int
    resname: str
    resid: int
    chain: str
    heavy_atoms: int

    @property
    def label(self) -> str:
        return f"{self.resname} {self.resid}"


@dataclass
class TrajectoryInfo:
    ligands: list[LigandCandidate]
    n_frames: int
    n_atoms: int
    dt_ps: float | None


@dataclass
class AnalysisResult:
    interactions: pd.DataFrame
    residue_frames: pd.DataFrame
    residue_info: pd.DataFrame
    matrix: pd.DataFrame
    occupancy: pd.DataFrame
    frames: int
    ligand_label: str
    ligand_resname: str
    ligand_resid: int
    ligand_pdb: str
    snapshot: str
    frame_ids: list[int]
    contact_paths: dict


def inspect_trajectory(topology: str | Path, trajectory: str | Path | None = None) -> TrajectoryInfo:
    """Read a topology and optional trajectory, and list possible ligands."""
    u = _universe(topology, trajectory)
    protein = set(u.select_atoms("protein").resindices)
    water = set(u.select_atoms("water").resindices)
    ligands = []
    for res in u.residues:
        if len(res.atoms) == 0 or res.resindex in protein or res.resindex in water:
            continue
        atoms = res.atoms
        heavy = int(sum(1 for a in atoms if _element(a) not in {"H", "D"}))
        ligands.append(
            LigandCandidate(
                index=int(res.resindex),
                resname=str(res.resname).strip(),
                resid=int(res.resid),
                chain=_chain(atoms[0]) or str(atoms[0].segid).strip(),
                heavy_atoms=heavy,
            )
        )
    # Real drug-like ligands first; ions and one-atom residues last.
    ligands.sort(key=lambda c: (-c.heavy_atoms, c.resname, c.resid, c.index))
    # PDB and GRO trajectories carry no real time: MDAnalysis reports a fake 1.0 ps step for them.
    no_time = str(u.trajectory.filename).lower().endswith((".pdb", ".gro"))
    dt = u.trajectory.dt if len(u.trajectory) > 1 and not no_time else None
    return TrajectoryInfo(
        ligands=ligands,
        n_frames=len(u.trajectory),
        n_atoms=len(u.atoms),
        dt_ps=float(dt) if dt is not None and math.isfinite(float(dt)) else None,
    )


def analyze(
    topology: str | Path,
    trajectory: str | Path | None,
    ligand_index: int,
    *,
    stride: int = 1,
    max_frames: int = 20,
    cutoff: float = CUTOFF_A,
    start: int = 0,
    progress=None,
    workers: int | None = None,
) -> AnalysisResult:
    """Run PLIP on selected frames and return interaction tables and heatmap matrices.

    ligand_index is the MDAnalysis residue index (resindex) of the ligand.
    Matrix values are the lowest PLIP-reported distance per residue and ligand atom/group.
    """
    if stride < 1 or max_frames < 1:
        raise ValueError("stride and max_frames must be at least 1")
    if not 0.5 <= cutoff <= 10.0:
        raise ValueError("cutoff must be between 0.5 and 10.0 Angstrom")

    ctx = _prepare(topology, trajectory, ligand_index, cutoff)
    u = ctx["u"]
    if not 0 <= start < len(u.trajectory):
        raise ValueError("Start frame outside trajectory")
    frames = list(range(start, len(u.trajectory), stride))[:max_frames]

    results = {}
    count = _worker_count(len(frames), workers)
    if count > 1:
        # PLIP work is independent per frame. Forked workers open their own file handles.
        with get_context("fork").Pool(count, initializer=_init_frame_worker,
                                     initargs=(str(topology), None if trajectory is None else str(trajectory), ligand_index, cutoff)) as pool:
            for item in pool.imap_unordered(_frame_worker, frames):
                results[item[0]] = item
                if progress:
                    progress(len(results))
    else:
        for frame_no in frames:
            results[frame_no] = _analyse_frame(ctx, frame_no)
            if progress:
                progress(len(results))

    interaction_rows: list[dict] = []
    residue_rows: list[dict] = []
    frame_ids = []
    contact_paths = {}
    ligand_pdb = snapshot = ""
    for index, frame_no in enumerate(frames):
        _, rows, residue_rows_i, ligand_pdb_i, snapshot_i = results[frame_no]
        frame_ids.append(frame_no)
        if index == 0:
            # Saved once for the 2D diagram and the 3D view: only frame 0 is drawn.
            contact_paths = {i: row["path"] for i, row in enumerate(rows)}
            ligand_pdb = ligand_pdb_i
            snapshot = snapshot_i
        interaction_rows.extend(rows)
        residue_rows.extend(residue_rows_i)
    frames_seen = len(frame_ids)
    if frames_seen == 0:
        raise ValueError("No frames were analysed")
    ligand_label, resname, resid = ctx["ligand_label"], ctx["resname"], ctx["resid"]

    interactions = pd.DataFrame(
        interaction_rows,
        columns=[
            "frame", "time_ps", "type", "residue", "residue_atom", "residue_restype",
            "residue_resnr", "residue_chain", "ligand", "ligand_atom", "ligand_resname",
            "ligand_resid", "distance_A",
        ],
    )
    residue_frames = pd.DataFrame(
        residue_rows,
        columns=["frame", "time_ps", "label", "restype", "resnr", "chain", "min_distance_A", "contact"],
    )

    residue_info = _residue_info(residue_frames, frames_seen)
    ligand_atoms = sorted(interactions["ligand_atom"].dropna().unique(), key=_natural_key)
    res_order = list(residue_info.index)

    matrix = pd.DataFrame(np.nan, index=ligand_atoms, columns=res_order, dtype=float)
    occupancy = pd.DataFrame(0.0, index=ligand_atoms, columns=res_order, dtype=float)
    if not interactions.empty:
        grouped = interactions.groupby(["ligand_atom", "residue"])
        for (lig_atom, res_label), group in grouped:
            matrix.loc[lig_atom, res_label] = round(float(group["distance_A"].min()), 2)
            occupancy.loc[lig_atom, res_label] = group["frame"].nunique() / frames_seen

    return AnalysisResult(
        interactions=interactions,
        residue_frames=residue_frames,
        residue_info=residue_info,
        matrix=matrix,
        occupancy=occupancy,
        frames=frames_seen,
        ligand_label=ligand_label,
        ligand_resname=resname,
        ligand_resid=resid,
        ligand_pdb=ligand_pdb,
        snapshot=snapshot,
        frame_ids=frame_ids,
        contact_paths=contact_paths,
    )


_FRAME_CONTEXT = None


def _prepare(topology, trajectory, ligand_index, cutoff):
    """Open the input and set up PLIP for one ligand. Returns the context shared by frame workers."""
    # Imported lazily so inspecting files is fast and the PLIP/OpenBabel stack loads only when needed.
    from plip.basic import config
    from plip.structure.preparation import PDBComplex
    from plip.structure.records import LigandCharge

    logging.getLogger("plip").setLevel(logging.ERROR)
    u = _universe(topology, trajectory)
    if not 0 <= ligand_index < len(u.residues):
        raise ValueError(f"ligand_index {ligand_index} is outside the residue range")
    ligand_res = u.residues[ligand_index]
    lig_atoms = ligand_res.atoms
    if len(lig_atoms) == 0:
        raise ValueError("The selected ligand residue has no atoms")
    protein = u.select_atoms("protein")
    if len(protein) == 0:
        raise ValueError("No protein atoms were found in the topology")
    resname = str(ligand_res.resname).strip()
    resid = int(ligand_res.resid)
    # GROMACS topologies already have hydrogens. PLIP must not add a second set to them.
    has_hydrogens = any(_element(a) in {"H", "D"} for a in protein + lig_atoms)
    config.BS_DIST = float(cutoff)
    config.NOHYDRO = bool(has_hydrogens)
    config.NOFIXFILE = True
    config.MAXTHREADS = 1
    return {
        "u": u, "resname": resname, "resid": resid, "ligand_label": f"{resname} {resid}",
        "ligand_chain": _chain(lig_atoms[0]), "lig_atoms": lig_atoms, "protein": protein,
        "lig_indices": " ".join(map(str, lig_atoms.indices)), "cutoff": cutoff,
        "PDBComplex": PDBComplex, "LigandCharge": LigandCharge,
    }


def _analyse_frame(ctx, frame_no):
    """Run PLIP on one frame. Returns rows, residue rows, ligand PDB and snapshot."""
    u = ctx["u"]
    lig_atoms = ctx["lig_atoms"]
    ts = u.trajectory[frame_no]
    time_ps = _time_ps(ts)
    if _ligand_is_split(lig_atoms, ts.dimensions):
        _repair_ligand_boundary(u, lig_atoms, ts.dimensions)
    with tempfile.TemporaryDirectory(prefix="plip_frame_") as tmp:
        tmp = Path(tmp)
        ligand_pdb_file = tmp / "ligand.pdb"
        with PDBWriter(str(ligand_pdb_file), multiframe=False, bonds=None) as writer:
            writer.write(lig_atoms)
        ligand_pdb = ligand_pdb_file.read_text()
        lig_xyz = lig_atoms.positions
        extent = float(np.linalg.norm(lig_xyz - lig_xyz.mean(axis=0), axis=1).max())
        water_cutoff = ctx["cutoff"] + extent + WATER_BUFFER_A
        waters = u.select_atoms(
            f"water and around {water_cutoff:.1f} (index {ctx['lig_indices']})"
        )
        movable = [ctx["protein"], lig_atoms]
        if len(waters):
            movable.append(waters)
        selection = u.atoms[np.concatenate([group.indices for group in movable])]
        frame_pdb = tmp / "frame.pdb"
        with PDBWriter(str(frame_pdb), multiframe=False, bonds=None) as writer:
            writer.write(selection)
        snapshot = frame_pdb.read_text()

        complex_ = ctx["PDBComplex"]()
        complex_.load_pdb(str(frame_pdb))
        complex_.analyze()
        site = _find_site(complex_.interaction_sets, ctx["resname"], ctx["resid"], ctx["ligand_chain"])
        if site is None:
            sites = ", ".join(complex_.interaction_sets) or "none"
            raise ValueError(
                f"PLIP did not analyse ligand {ctx['ligand_label']}. "
                f"Make sure it is whole and not split by periodic boundaries. PLIP sites: {sites}."
            )
        rows = _extract_interactions(site, ctx["ligand_label"], frame_no, time_ps, ctx["LigandCharge"])
        contacted = {(r["residue_resnr"], r["residue_chain"]) for r in rows}
        residue_rows = [
            {
                "frame": frame_no,
                "time_ps": time_ps,
                "label": _res_label(restype, resnr, chain),
                "restype": restype,
                "resnr": resnr,
                "chain": chain,
                "min_distance_A": round(float(min_dist), 2),
                "contact": (resnr, chain) in contacted,
            }
            for resnr, chain, restype, min_dist in _binding_site_residues(site, ctx["cutoff"])
        ]
    return frame_no, rows, residue_rows, ligand_pdb, snapshot


def _init_frame_worker(topology, trajectory, ligand_index, cutoff):
    global _FRAME_CONTEXT
    _FRAME_CONTEXT = _prepare(topology, trajectory, ligand_index, cutoff)


def _frame_worker(frame_no):
    return _analyse_frame(_FRAME_CONTEXT, frame_no)


def _worker_count(n_frames, workers):
    if workers == 1 or n_frames < 2 or os.name != "posix":
        return 1
    try:
        get_context("fork")
    except ValueError:
        return 1
    return max(1, min(workers or 4, os.cpu_count() or 1, n_frames))


def _universe(topology: str | Path, trajectory: str | Path | None):
    top = Path(topology)
    if not top.is_file():
        raise FileNotFoundError(f"Topology file not found: {top}")
    if trajectory is not None and not Path(trajectory).is_file():
        raise FileNotFoundError(f"Trajectory file not found: {trajectory}")
    try:
        if trajectory is None:
            return mda.Universe(str(top))
        return mda.Universe(str(top), str(trajectory))
    except Exception as exc:
        raise ValueError(f"Could not read the topology/trajectory with MDAnalysis: {exc}") from exc


def _chain(atom) -> str:
    """Chain ID, or an empty string when the file type has no chain information (GRO, for example)."""
    try:
        return str(atom.chainID).strip()
    except NoDataError:
        return ""


def _element(atom) -> str:
    """Upper-case element symbol; fall back to the atom name for GRO-like files without elements."""
    try:
        element = str(atom.element or "").strip().upper()
    except NoDataError:
        element = ""
    if element:
        return element
    name = str(atom.name).lstrip("0123456789")
    return name[:1].upper()


def _ligand_is_split(lig_atoms, box) -> bool:
    """True when the ligand looks torn across a periodic boundary."""
    if lig_atoms.n_atoms < 2:
        return False
    # shortcut: the extent test assumes the ligand is smaller than half the box,
    # true for drug-like ligands; unwrap with make_whole if that ever changes.
    box = None if box is None else np.asarray(box[:3], dtype=float)
    if box is not None and np.all(box > 0) and np.any(np.ptp(lig_atoms.positions, axis=0) > box / 2):
        return True
    # A covalent bond across the box edge is far longer than any real bond.
    try:
        bonds = lig_atoms.bonds
    except NoDataError:
        return False
    return any(np.linalg.norm(a.position - b.position) > 3.0 for a, b in bonds)


def _repair_ligand_boundary(u, lig_atoms, box):
    """Make a split ligand whole by minimum image and move it inside the box.

    All atoms shift by whole box lengths, so the protein geometry does not change.
    The ligand must be smaller than half the box; true for drug-like ligands.
    """
    box = np.asarray(box[:3], dtype=float)
    pos = lig_atoms.positions.astype(float)
    delta = pos - pos[0]
    delta -= box * np.round(delta / box)
    pos = pos[0] + delta
    shift = np.floor(pos.mean(axis=0) / box) * box
    u.atoms.positions = (u.atoms.positions - shift).astype(np.float32)
    lig_atoms.positions = (pos - shift).astype(np.float32)


def _time_ps(ts) -> float | None:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            value = float(ts.time)
        return round(value, 3) if math.isfinite(value) else None
    except Exception:
        return None


def _find_site(interaction_sets: dict, resname: str, resid: int, ligand_chain: str = ""):
    # A PDB can contain the same ligand name and number in different chains.
    # PDBWriter keeps a one-character chain, so use it to choose the right site.
    matches = [
        site for site in interaction_sets.values()
        if str(site.ligand.hetid).strip() == resname and int(site.ligand.position) == resid
    ]
    if len(matches) > 1 and len(ligand_chain) == 1:
        chain_matches = [site for site in matches if str(site.ligand.chain).strip() == ligand_chain]
        if chain_matches:
            return chain_matches[0]
    return matches[0] if matches else None


def _atom_name(atom) -> str:
    try:
        return atom.OBAtom.GetResidue().GetAtomID(atom.OBAtom).strip() or "?"
    except Exception:
        return "?"


def _join_names(names) -> str:
    seen = []
    for name in names:
        name = str(name).strip() or "?"
        if name not in seen:
            seen.append(name)
    return ",".join(seen) if seen else "?"


def _ligand_atom_names(site, atoms, already_original: bool = False) -> list[str]:
    names = []
    bsid = site.ligand.bsid
    for atom in atoms:
        if already_original:
            names.append(_atom_name(atom))
            continue
        try:
            original_idx = site.Mapper.mapid(atom.idx, "ligand", bsid=bsid, to="original")
            original = site.Mapper.id_to_atom(original_idx)
            names.append(_atom_name(original))
        except Exception:
            names.append(_atom_name(atom))
    return names


def _record(
    site, interaction, type_name: str, distance: float, prot_atoms, lig_atoms, ligand_label, frame, time_ps,
    lig_atoms_are_original: bool = False,
    centres=None,
):
    if centres is None:
        centres = [lig_atoms[0].coords, prot_atoms[0].coords]
    return {
        "path": tuple(tuple(map(float, point)) for point in centres),
        "frame": frame,
        "time_ps": time_ps,
        "type": type_name,
        "residue": _res_label(str(interaction.restype).strip(), int(interaction.resnr), str(interaction.reschain).strip()),
        "residue_atom": _join_names(_atom_name(a) for a in prot_atoms),
        "residue_restype": str(interaction.restype).strip(),
        "residue_resnr": int(interaction.resnr),
        "residue_chain": str(interaction.reschain).strip(),
        "ligand": ligand_label,
        "ligand_atom": _join_names(_ligand_atom_names(site, lig_atoms, lig_atoms_are_original)),
        "ligand_resname": str(interaction.restype_l).strip(),
        "ligand_resid": int(interaction.resnr_l),
        "distance_A": round(float(distance), 2),
    }


def _extract_interactions(site, ligand_label: str, frame: int, time_ps, ligand_charge_cls) -> list[dict]:
    rows: list[dict] = []

    # Hydrophobic contacts: protein heavy atom to ligand heavy atom.
    for rec in site.hydrophobic_contacts:
        rows.append(_record(site, rec, "Hydrophobic", rec.distance, [rec.bsatom], [rec.ligatom], ligand_label, frame, time_ps))

    # Hydrogen bonds: use the heavy-atom donor-acceptor distance (not H...A).
    for rec in list(site.hbonds_ldon) + list(site.hbonds_pdon):
        if rec.protisdon:
            prot, lig = [rec.d], [rec.a]
        else:
            prot, lig = [rec.a], [rec.d]
        rows.append(_record(site, rec, "Hydrogen bond", rec.distance_ad, prot, lig, ligand_label, frame, time_ps))

    # Pi-stacking: ring centroid to ring centroid.
    for rec in site.pistacking:
        rows.append(
            _record(
                site, rec, "Pi-stacking", rec.distance, rec.proteinring.orig_atoms, rec.ligandring.orig_atoms,
                ligand_label, frame, time_ps, lig_atoms_are_original=True,
                centres=(rec.ligandring.center, rec.proteinring.center),
            )
        )

    # Pi-cation: ring centroid to charge centre.
    for rec in list(site.pication_laro) + list(site.pication_paro):
        if rec.protcharged:
            prot, lig = rec.charge.atoms, rec.ring.atoms
        else:
            prot, lig = rec.ring.atoms, rec.charge.atoms
        ends = (rec.ring.center, rec.charge.center) if rec.protcharged else (rec.charge.center, rec.ring.center)
        rows.append(_record(site, rec, "Pi-cation", rec.distance, prot, lig, ligand_label, frame, time_ps, centres=ends))

    # Salt bridges: charge centre to charge centre.
    for rec in list(site.saltbridge_lneg) + list(site.saltbridge_pneg):
        if isinstance(rec.positive, ligand_charge_cls):
            lig, prot = rec.positive, rec.negative
        else:
            lig, prot = rec.negative, rec.positive
        rows.append(_record(site, rec, "Salt bridge", rec.distance, prot.atoms, lig.atoms, ligand_label, frame, time_ps, centres=(lig.center, prot.center)))

    # Halogen bonds: protein acceptor atom to ligand halogen atom.
    for rec in site.halogen_bonds:
        rows.append(_record(site, rec, "Halogen bond", rec.distance, [rec.acc.o], [rec.don.x], ligand_label, frame, time_ps))

    # Water bridges: report the ligand-water leg, the distance the ligand actually makes.
    for rec in site.water_bridges:
        if rec.protisdon:  # protein donor -> water -> ligand acceptor
            prot, lig = [rec.d], [rec.a]
            dist = rec.distance_aw
        else:  # ligand donor -> water -> protein acceptor
            prot, lig = [rec.a], [rec.d]
            dist = rec.distance_dw
        rows.append(_record(site, rec, "Water bridge", dist, prot, lig, ligand_label, frame, time_ps,
                            centres=(lig[0].coords, rec.water.coords, prot[0].coords)))

    # Metal complexes: metal atom to target atom.
    for rec in site.metal_complexes:
        # metal is the protein-side atom; target is on the ligand.
        rows.append(_record(site, rec, "Metal complex", rec.distance, [rec.metal], [rec.target.atom], ligand_label, frame, time_ps))

    return rows


def _binding_site_residues(site, cutoff: float):
    """Yield residues with at least one atom within cutoff of the ligand, using PLIP's own map."""
    bs_res = set(site.bindingsite.bs_res)
    out = []
    for key in sorted(bs_res, key=_natural_key):
        match = _RES_KEY.match(key)
        if not match:
            continue
        resnr, chain = int(match.group(1)), match.group(2).strip()
        entry = site.bindingsite.min_dist.get(key)
        if entry is None:
            continue
        min_dist, restype = entry
        if float(min_dist) <= cutoff + 1e-6:
            out.append((resnr, chain, str(restype).strip(), float(min_dist)))
    return out


def _res_label(restype: str, resnr: int, chain: str) -> str:
    chain = chain.strip()
    return f"{restype} {resnr} ({chain})" if chain else f"{restype} {resnr}"


def _residue_info(residue_frames: pd.DataFrame, frames_seen: int) -> pd.DataFrame:
    columns = ["restype", "resnr", "chain", "contacted", "frames_present", "contacted_frames", "min_distance_A"]
    if residue_frames.empty:
        return pd.DataFrame(columns=columns).rename_axis("label")

    grouped = residue_frames.groupby("label", sort=False)
    rows = {}
    for label, group in grouped:
        first = group.iloc[0]
        rows[label] = {
            "restype": first["restype"],
            "resnr": int(first["resnr"]),
            "chain": first["chain"],
            "contacted": bool(group["contact"].any()),
            "frames_present": int(group["frame"].nunique()),
            "contacted_frames": int(group.loc[group["contact"], "frame"].nunique()),
            "min_distance_A": round(float(group["min_distance_A"].min()), 2),
        }
    info = pd.DataFrame.from_dict(rows, orient="index")
    # Interacting residues first, then other nearby residues; each group in chain/number order.
    info["_contact_rank"] = np.where(info["contacted"], 0, 1)
    info["_chain_sort"] = info["chain"].map(_sort_text)
    info["_restype_sort"] = info["restype"].map(_sort_text)
    info = info.sort_values(["_contact_rank", "_chain_sort", "resnr", "_restype_sort"])
    info["frames_present"] = info["frames_present"].astype(int)
    info["contacted_frames"] = info["contacted_frames"].astype(int)
    result = info[columns]
    result.index.name = "label"
    return result


def _sort_text(value) -> str:
    return "".join(f"{int(p):08d}" if p.isdigit() else p.lower() for p in _NATURAL.split(str(value)))


def _natural_key(value):
    return [int(p) if p.isdigit() else p.lower() for p in _NATURAL.split(str(value))]


def contact_lifetime(interactions: pd.DataFrame, frame_ids: list[int]) -> pd.DataFrame:
    """Per residue and ligand pair: frames seen, runs of consecutive analysed frames, first and last frame."""
    columns = ["residue", "ligand_atom", "frames_seen", "longest_run", "runs", "first_frame", "last_frame"]
    if interactions.empty:
        return pd.DataFrame(columns=columns)
    position = {frame: index for index, frame in enumerate(frame_ids)}
    rows = []
    for (residue, ligand_atom), group in interactions.groupby(["residue", "ligand_atom"], sort=False):
        spots = sorted({position[f] for f in group.frame if f in position})
        runs = [1]
        for a, b in zip(spots, spots[1:]):
            if b == a + 1:
                runs[-1] += 1
            else:
                runs.append(1)
        rows.append({
            "residue": residue, "ligand_atom": ligand_atom, "frames_seen": len(spots),
            "longest_run": max(runs), "runs": len(runs),
            "first_frame": frame_ids[spots[0]], "last_frame": frame_ids[spots[-1]],
        })
    return pd.DataFrame(rows, columns=columns)


def compare_runs(current: AnalysisResult, reference: AnalysisResult) -> pd.DataFrame:
    """Pair occupancy of two runs side by side, in percentage points."""
    columns = ["Residue", "Ligand atom / group", "This run (%)", "Kept run (%)", "Change (points)"]

    def occupancy(result):
        if result.interactions.empty:
            return pd.Series(dtype=float)
        pairs = result.interactions.groupby(["residue", "ligand_atom"]).frame.nunique()
        return (pairs * 100 / result.frames).round(1)

    this_run, kept_run = occupancy(current), occupancy(reference)
    if this_run.empty and kept_run.empty:
        return pd.DataFrame(columns=columns)
    table = pd.concat({"This run (%)": this_run, "Kept run (%)": kept_run}, axis=1)
    table["Change (points)"] = (table["This run (%)"] - table["Kept run (%)"]).round(1)
    return table.reset_index().rename(columns={"residue": "Residue", "ligand_atom": "Ligand atom / group"})[columns]


RESULT_VERSION = 1


def save_result(result: AnalysisResult, info: TrajectoryInfo, settings: dict) -> bytes:
    """Serialize a result with its input summary and run settings as JSON bytes."""
    payload = {
        "version": RESULT_VERSION,
        "settings": settings,
        "info": {"ligands": [asdict(c) for c in info.ligands], "n_frames": info.n_frames,
                 "n_atoms": info.n_atoms, "dt_ps": info.dt_ps},
        "result": {
            "interactions": result.interactions.to_dict(orient="records"),
            "interaction_columns": list(result.interactions.columns),
            "residue_frames": result.residue_frames.to_dict(orient="records"),
            "residue_frame_columns": list(result.residue_frames.columns),
            "residue_info": result.residue_info.reset_index().to_dict(orient="records"),
            "residue_info_columns": [result.residue_info.index.name or "label"] + list(result.residue_info.columns),
            "matrix": result.matrix.to_dict(orient="index"),
            "matrix_columns": list(result.matrix.columns),
            "occupancy": result.occupancy.to_dict(orient="index"),
            "occupancy_columns": list(result.occupancy.columns),
            "frames": result.frames,
            "ligand_label": result.ligand_label,
            "ligand_resname": result.ligand_resname,
            "ligand_resid": result.ligand_resid,
            "ligand_pdb": result.ligand_pdb,
            "snapshot": result.snapshot,
            "frame_ids": list(result.frame_ids),
            "contact_paths": {str(k): [list(map(float, p)) for p in v] for k, v in result.contact_paths.items()},
        },
    }
    return json.dumps(payload).encode()


def load_result(data) -> tuple[AnalysisResult, TrajectoryInfo, dict]:
    """Load a result written by save_result. Raises ValueError on bad input."""
    try:
        payload = json.loads(bytes(data).decode())
        if payload.get("version") != RESULT_VERSION:
            raise ValueError("unsupported result version")
        saved, info = payload["result"], payload["info"]

        def frame(records, columns):
            return pd.DataFrame(records, columns=columns)

        residue_columns = saved["residue_info_columns"]
        result = AnalysisResult(
            interactions=frame(saved["interactions"], saved["interaction_columns"]),
            residue_frames=frame(saved["residue_frames"], saved["residue_frame_columns"]),
            residue_info=frame(saved["residue_info"], residue_columns).set_index(residue_columns[0]),
            matrix=pd.DataFrame.from_dict(saved["matrix"], orient="index").reindex(columns=saved["matrix_columns"]),
            occupancy=pd.DataFrame.from_dict(saved["occupancy"], orient="index").reindex(columns=saved["occupancy_columns"]),
            frames=int(saved["frames"]),
            ligand_label=saved["ligand_label"],
            ligand_resname=saved["ligand_resname"],
            ligand_resid=int(saved["ligand_resid"]),
            ligand_pdb=saved["ligand_pdb"],
            snapshot=saved["snapshot"],
            frame_ids=[int(f) for f in saved["frame_ids"]],
            contact_paths={int(k): tuple(tuple(p) for p in v) for k, v in saved["contact_paths"].items()},
        )
        trajectory = TrajectoryInfo(
            ligands=[LigandCandidate(**c) for c in info["ligands"]],
            n_frames=int(info["n_frames"]), n_atoms=int(info["n_atoms"]), dt_ps=info["dt_ps"],
        )
        return result, trajectory, payload["settings"]
    except Exception as exc:
        raise ValueError(f"Not a valid saved result: {exc}") from exc
