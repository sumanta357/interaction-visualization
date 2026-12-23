"""Streamlit UI for the PLIP ligand interaction heatmap."""

from __future__ import annotations

import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

from analysis import CUTOFF_A, AnalysisResult, TrajectoryInfo, analyze, inspect_trajectory
from diagram import TYPE_COLORS, interaction_diagram

ROOT = Path(__file__).resolve().parent
DEMO = ROOT / "demo" / "1EVE_donepezil.pdb"
TOPOLOGY_TYPES = ["tpr", "gro", "pdb", "ent", "psf", "pqr"]
TRAJECTORY_TYPES = ["xtc", "trr", "dcd", "pdb", "gro"]

CSS = """
<style>
:root { --paper:#fbfaf7; --ink:#14212b; --muted:#64748b; --line:#e4e1d8; --soft:#f3f0e8; }
.stApp { background: var(--paper); color: var(--ink); }
[data-testid="stSidebar"] { background: var(--soft); border-right: 1px solid var(--line); }
[data-testid="stSidebar"] > div:first-child { padding-top: 1.5rem; }
[data-testid="stHeader"] { background: transparent; }
.block-container { max-width: 1180px; padding-top: 4.2rem; padding-bottom: 3.5rem; }
h1 { color: var(--ink); font-weight: 680; letter-spacing: -0.035em; padding-bottom: 0.1rem; }
.eyebrow { color: #b45309; font-size: 0.72rem; font-weight: 750; letter-spacing: 0.16em; margin-bottom: 0.35rem; }
.lede { color: var(--muted); font-size: 1.02rem; line-height: 1.55; max-width: 760px; margin: 0 0 1.1rem 0; }
.source-chip { display:inline-block; background:#fff; border:1px solid var(--line); color:#475569;
  border-radius:999px; padding:0.25rem 0.7rem; font-size:0.78rem; font-weight:600; margin-bottom:0.8rem; }
.section-title { font-size:1.15rem; font-weight:680; letter-spacing:-0.015em; margin:0.2rem 0 0.1rem 0; color:var(--ink); }
.section-sub { color:var(--muted); font-size:0.86rem; margin-bottom:0.3rem; }
.legend-row { display:flex; flex-wrap:wrap; gap:1.1rem; align-items:center; color:var(--muted);
  font-size:0.78rem; margin-top:0.5rem; }
.legend-key { color:var(--ink); font-weight:700; }
.legend-swatch { display:inline-block; width:0.7rem; height:0.7rem; border-radius:3px; margin-right:0.35rem; vertical-align:-0.06rem; }
.ring-swatch { display:inline-block; width:0.55rem; height:0.55rem; border-radius:50%; border:2px solid #b45309;
  box-shadow:0 0 0 2px #fff, 0 0 0 3.5px #fb923c; margin:0 0.6rem 0 0.35rem; vertical-align:-0.02rem; }
.side-note { color:var(--muted); font-size:0.76rem; line-height:1.45; }
.plip-credit { color:var(--muted); font-size:0.76rem; margin-top:1.2rem; }
div[data-testid="stMetric"] { background:#fff; border:1px solid var(--line); border-radius:14px; padding:0.8rem 0.95rem; }
div[data-testid="stMetricLabel"] p { font-size:0.75rem; color:var(--muted); }
div[data-testid="stMetricValue"] { font-size:1.55rem; color:var(--ink); }
.stTabs [data-baseweb="tab-list"] { gap: 1.2rem; }
.stTabs [data-baseweb="tab"] { padding-left:0; padding-right:0; }
.stDownloadButton button, .stButton button { border-radius: 10px; }
.diagram-wrap svg { width: 100%; height: auto; max-width: 1000px; display: block; margin: 0 auto; }
.heat-bar { display:inline-block; width:5.5rem; height:0.55rem; border-radius:999px; vertical-align:-0.08rem; margin-right:0.35rem; background:linear-gradient(90deg,#fef9c3,#fde047,#fb923c,#dc4a0f,#8f1d1c); }
</style>
"""


@st.cache_data(show_spinner=False)
def _inspect(topology: str, trajectory: str) -> TrajectoryInfo:
    return inspect_trajectory(topology, trajectory or None)


@st.cache_data(show_spinner=False)
def _analyze(topology: str, trajectory: str, ligand_index: int, stride: int, max_frames: int) -> AnalysisResult:
    return analyze(topology, trajectory or None, ligand_index, stride=stride, max_frames=max_frames)


def _upload_dir() -> Path:
    if "upload_dir" not in st.session_state:
        st.session_state.upload_dir = tempfile.mkdtemp(prefix="interaction_upload_")
    return Path(st.session_state.upload_dir)


def _save_upload(uploaded, directory: Path, kind: str) -> Path:
    target_dir = directory / kind
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / Path(uploaded.name).name
    path.write_bytes(uploaded.getvalue())
    return path


def _summary(result: AnalysisResult) -> pd.DataFrame:
    if result.interactions.empty:
        return pd.DataFrame(columns=["Residue", "Ligand atom / group", "PLIP type(s)", "Lowest distance (Å)", "Occupancy"])
    grouped = result.interactions.groupby(["residue", "ligand_atom"], as_index=False).agg(
        min_distance_A=("distance_A", "min"),
        frames_seen=("frame", "nunique"),
        types=("type", lambda values: ", ".join(dict.fromkeys(values))),
    )
    grouped["Occupancy"] = (grouped["frames_seen"] / result.frames * 100).round(0).astype(int).astype(str) + "%"
    grouped = grouped.sort_values(["min_distance_A", "residue", "ligand_atom"])
    return grouped.rename(columns={"residue": "Residue", "ligand_atom": "Ligand atom / group", "types": "PLIP type(s)", "min_distance_A": "Lowest distance (Å)"})[["Residue", "Ligand atom / group", "PLIP type(s)", "Lowest distance (Å)", "Occupancy"]]


def _all_interactions(result: AnalysisResult) -> pd.DataFrame:
    if result.interactions.empty:
        return pd.DataFrame(columns=["Frame", "Time (ps)", "PLIP type", "Residue", "Residue atom(s)", "Ligand atom / group", "Distance (Å)"])
    table = result.interactions.rename(columns={"frame": "Frame", "time_ps": "Time (ps)", "type": "PLIP type", "residue": "Residue", "residue_atom": "Residue atom(s)", "ligand_atom": "Ligand atom / group", "distance_A": "Distance (Å)"})
    return table[["Frame", "Time (ps)", "PLIP type", "Residue", "Residue atom(s)", "Ligand atom / group", "Distance (Å)"]]


def _residue_table(result: AnalysisResult) -> pd.DataFrame:
    if result.residue_info.empty:
        return pd.DataFrame(columns=["Residue", "Chain", "PLIP contact", "Frames within 6 Å", "Frames with contact", "Closest heavy-atom distance (Å)"])
    table = result.residue_info.reset_index()
    table = table.rename(columns={"label": "Residue", "chain": "Chain", "contacted": "PLIP contact", "frames_present": "Frames within 6 Å", "contacted_frames": "Frames with contact", "min_distance_A": "Closest heavy-atom distance (Å)"})
    return table[["Residue", "Chain", "PLIP contact", "Frames within 6 Å", "Frames with contact", "Closest heavy-atom distance (Å)"]]


st.set_page_config(page_title="Ligand interaction heatmap", page_icon="◎", layout="wide", initial_sidebar_state="collapsed")
st.markdown(CSS, unsafe_allow_html=True)

with st.sidebar:
    st.markdown("### Input")
    st.caption("Upload a GROMACS topology and trajectory, or explore the bundled 1EVE demo.")
    uploaded_topology = st.file_uploader("Topology (TPR, GRO, PDB)", type=TOPOLOGY_TYPES, key="topology_upload", help="TPR is preferred for GROMACS. A topology without a trajectory is read as one frame.")
    uploaded_trajectory = st.file_uploader("Trajectory (XTC, TRR, DCD, PDB, GRO)", type=TRAJECTORY_TYPES, key="trajectory_upload", help="Optional. Leave empty to analyse the coordinates in the topology only.")
    if uploaded_topology is not None and uploaded_topology.size and uploaded_topology.size > 190 * 1024 * 1024:
        st.error("The topology is larger than 190 MB. Use a smaller file or run the Python API directly.")
    st.divider()

    input_error = None
    upload_signature = None
    if uploaded_trajectory is not None and uploaded_topology is None:
        input_error = "Add a topology file to go with the trajectory."
        topology_path = trajectory_path = None
        source_text = "Waiting for a topology"
    elif uploaded_topology is not None:
        signature = (getattr(uploaded_topology, "file_id", uploaded_topology.name), getattr(uploaded_trajectory, "file_id", uploaded_trajectory.name if uploaded_trajectory else None))
        upload_signature = str(signature)
        if st.session_state.get("upload_signature") != upload_signature:
            folder = _upload_dir()
            topology_path = str(_save_upload(uploaded_topology, folder, "topology"))
            trajectory_path = str(_save_upload(uploaded_trajectory, folder, "trajectory")) if uploaded_trajectory is not None else None
            st.session_state["upload_signature"] = upload_signature
            st.session_state["upload_paths"] = (topology_path, trajectory_path)
            st.session_state.pop("result", None)
            st.session_state.pop("result_key", None)
        else:
            topology_path, trajectory_path = st.session_state["upload_paths"]
        source_text = f"Uploaded · {Path(topology_path).name}" + (f" + {Path(trajectory_path).name}" if trajectory_path else "")
    else:
        topology_path = str(DEMO)
        trajectory_path = None
        upload_signature = "demo"
        source_text = "Demo · 1EVE acetylcholinesterase + donepezil (one frame)"
        st.session_state.pop("upload_signature", None)

    info = None
    if input_error is None and topology_path is not None:
        try:
            info = _inspect(topology_path, trajectory_path or "")
        except Exception as exc:
            input_error = str(exc)

    if input_error:
        st.error(input_error)

    ligand = None
    stride = 1
    max_frames = 1
    params = None
    run_clicked = False
    if info is not None:
        if not info.ligands:
            st.error("No ligand residue was found outside protein and water. Check the topology.")
        else:
            st.markdown("### Analysis")
            ligand = st.selectbox("Ligand residue", options=info.ligands, format_func=lambda c: f"{c.label} · {c.heavy_atoms} heavy atoms" + (f" · chain {c.chain}" if c.chain else ""), key=f"ligand_{upload_signature}", help="PLIP analyses this residue as the ligand. Candidates are sorted by heavy-atom count.")
            frame_cap = max(1, info.n_frames)
            stride = int(st.number_input("Frame stride", min_value=1, max_value=frame_cap, value=1, step=1, help="Analyse every Nth frame. Higher values are faster."))
            max_frames = int(st.number_input("Maximum frames", min_value=1, max_value=min(500, frame_cap), value=min(20, frame_cap), step=1, help="PLIP runs once per analysed frame."))
            dt_text = f" · {info.dt_ps:g} ps/frame" if info.dt_ps else ""
            frame_word = "frame" if info.n_frames == 1 else "frames"
            st.caption(f"{info.n_frames:,} {frame_word} · {info.n_atoms:,} atoms{dt_text}")
            run_clicked = st.button("Build interaction map", type="primary", width="stretch")
            params = (topology_path, trajectory_path or "", ligand.index, stride, max_frames)

    st.markdown('<p class="side-note"><b>Before analysis:</b> make the ligand and protein whole and centre the ligand. PLIP cannot repair molecules split across periodic boundaries. For example: <code>gmx trjconv -s topol.tpr -f traj.xtc -o centered.xtc -pbc mol -center</code>.</p>', unsafe_allow_html=True)

error = st.session_state.get("error") if params and st.session_state.get("error_key") == params else None
result = st.session_state.get("result") if params and st.session_state.get("result_key") == params else None
first_demo_view = params is not None and upload_signature == "demo" and not st.session_state.get("demo_auto_ran")
if params is not None and (run_clicked or first_demo_view) and result is None:
    with st.spinner(f"Running PLIP on up to {max_frames} frame(s) …"):
        try:
            result = _analyze(*params)
        except Exception as exc:
            error = str(exc)
            st.session_state["error_key"] = params
            st.session_state["error"] = error
        else:
            st.session_state["result"] = result
            st.session_state["result_key"] = params
            st.session_state.pop("error_key", None)
            st.session_state.pop("error", None)
        finally:
            if first_demo_view:
                st.session_state["demo_auto_ran"] = True

st.markdown('<div class="eyebrow">MD CONTACT MAP · PLIP</div>', unsafe_allow_html=True)
st.title("Ligand interaction map")
st.markdown('<p class="lede">The ligand sits at the centre of a 2D interaction diagram with a colour heat layer from the trajectory. Residue badge fill, heat contour rings and line strength show how often each residue has a PLIP contact across the analysed frames within {CUTOFF_A:g} Å: pale yellow for rare, deep red for every frame. More rings and a darker fill mean a more persistent residue. Percentages are listed per contacted ligand atom under the diagram and on each residue badge. Badge rings and line colour show the PLIP type.</p>', unsafe_allow_html=True)
if info is not None and input_error is None:
    st.markdown(f'<span class="source-chip">{source_text}</span>', unsafe_allow_html=True)

if input_error or info is None or not info.ligands or params is None:
    if not input_error:
        st.info("Load a topology and trajectory in the sidebar to begin.")
    st.stop()

if error:
    st.error(f"Analysis failed: {error}")
    st.stop()

if result is None:
    st.info("Choose a ligand and frame range in the sidebar, then click Build interaction map.")
    st.stop()

contacted_residues = int(result.residue_info["contacted"].sum()) if not result.residue_info.empty else 0
nearby_residues = int(len(result.residue_info))
closest = f"{result.interactions['distance_A'].min():.2f} Å" if not result.interactions.empty else "—"
metric_cols = st.columns(4)
metric_cols[0].metric("Frames", f"{result.frames}")
metric_cols[1].metric(f"Residues ≤ {CUTOFF_A:g} Å", f"{nearby_residues}")
metric_cols[2].metric("PLIP contacts", f"{contacted_residues}")
metric_cols[3].metric("Closest distance", closest)

st.write("")
diagram_svg = None
if result.matrix.empty or result.matrix.isna().all().all():
    st.warning(f"PLIP found no interactions for {result.ligand_label} within {CUTOFF_A:g} Å in the analysed frames. Check that the ligand is whole and inside the binding site, or analyse more frames.")
else:
    diagram_svg = interaction_diagram(result)
    with st.container(border=True):
        st.markdown('<div class="section-title">Ligand interaction heat diagram</div>', unsafe_allow_html=True)
        st.markdown(f'<div class="section-sub">{result.ligand_label} at the centre · {contacted_residues} contacting residues over {result.frames} analysed frame(s) · heat is the share of frames with a contact: residue badge fill, heat contour rings and line strength, darker and more rings as the residue contact gets more frequent · atom percentages are in the strip under the diagram, and each residue badge shows its percentage · badge ring and line colour show the PLIP type · hover a residue for PLIP type and lowest distance</div>', unsafe_allow_html=True)
        st.markdown(f'<div class="diagram-wrap">{diagram_svg}</div>', unsafe_allow_html=True)
        present = [t for t in TYPE_COLORS if t in set(result.interactions["type"])]
        st.markdown('<div class="legend-row"><span class="legend-key">Residue heat</span><span><span class="heat-bar"></span>0% (pale) → 100% (deep red) of frames</span><span><span class="ring-swatch"></span>Contour rings: more rings and a darker colour mean more frames with a contact</span></div>', unsafe_allow_html=True)
        st.markdown('<div class="legend-row"><span class="legend-key">Interaction type</span>' + "".join(f'<span><span class="legend-swatch" style="background:{TYPE_COLORS[t]}"></span>{t}</span>' for t in present) + '<span>Badge ring and line colour show the PLIP type</span></div>', unsafe_allow_html=True)

st.write("")
summary = _summary(result)
all_rows = _all_interactions(result)
residues = _residue_table(result)

tab_summary, tab_all, tab_residues = st.tabs(["Cell summary", "All PLIP interactions", "Residues within 6 Å"])
with tab_summary:
    if summary.empty:
        st.caption("No PLIP interaction was found in the analysed frames.")
    else:
        st.caption("One row per coloured cell. Distance is the minimum over the analysed frames; occupancy is the share of frames with that contact.")
        st.dataframe(summary, hide_index=True, width="stretch", column_config={"Lowest distance (Å)": st.column_config.NumberColumn(format="%.2f")})
with tab_all:
    if all_rows.empty:
        st.caption("No PLIP interaction was found in the analysed frames.")
    else:
        st.caption("Every interaction PLIP reported, frame by frame. Hydrogen-bond distances are heavy-atom donor–acceptor distances; water-bridge distances are ligand–water distances.")
        st.dataframe(all_rows, hide_index=True, width="stretch", column_config={"Distance (Å)": st.column_config.NumberColumn(format="%.2f"), "Time (ps)": st.column_config.NumberColumn(format="%.2f")})
with tab_residues:
    if residues.empty:
        st.caption(f"No protein residue came within {CUTOFF_A:g} Å of the ligand.")
    else:
        st.caption("Residues with at least one atom within 6 Å of the ligand. PLIP contact marks a residue with at least one detected interaction in any frame.")
        st.dataframe(residues, hide_index=True, width="stretch", column_config={"Closest heavy-atom distance (Å)": st.column_config.NumberColumn(format="%.2f")})

download_cols = st.columns(3)
download_cols[0].download_button("Download diagram (SVG)", data=(diagram_svg or interaction_diagram(result)).encode("utf-8"), file_name=f"{result.ligand_resname}_{result.ligand_resid}_interaction_diagram.svg", mime="image/svg+xml", width="stretch", disabled=result.interactions.empty)
download_cols[1].download_button("Download cell summary (CSV)", data=summary.to_csv(index=False).encode("utf-8"), file_name=f"{result.ligand_resname}_{result.ligand_resid}_cell_summary.csv", mime="text/csv", width="stretch")
download_cols[2].download_button("Download all interactions (CSV)", data=all_rows.to_csv(index=False).encode("utf-8"), file_name=f"{result.ligand_resname}_{result.ligand_resid}_plip_interactions.csv", mime="text/csv", width="stretch")

st.markdown('<p class="plip-credit">Interactions and distances are calculated by PLIP 3.0.2 on each selected frame. Residues are included when at least one protein atom is within the 6 Å PLIP binding-site cutoff. A residue may be inside the cutoff and still have no PLIP interaction with a particular ligand atom (grey cell).</p>', unsafe_allow_html=True)
"", "encoding": "utf-8