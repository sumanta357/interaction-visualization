"""Interactive views. All structural data stays inside the Streamlit session."""
from base64 import b64encode
import io

import numpy as np
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from scipy.spatial import cKDTree

from diagram import TYPE_COLORS


def viewport(svg):
    payload = b64encode(svg.encode()).decode()
    html = """<style>
    body{margin:0;font:14px system-ui;color:#123446}
    #view{height:100vh;overflow:hidden;background:white;touch-action:none;cursor:grab}
    img{height:100%;width:100%;object-fit:contain;pointer-events:none}
    nav{position:absolute;right:10px;top:6px;display:flex;gap:4px}
    button{background:white;border:1px solid #cbd9dd;border-radius:6px;padding:7px 11px;
    color:#14495a;font:600 14px system-ui;cursor:pointer}
    button:hover{background:#e1f4ef}
    </style>
    <div id="view"><div id="map" style="height:100%"></div>
    <nav><button aria-label="Zoom out">−</button><button aria-label="Zoom in">+</button>
    <button>Reset</button><button>Fullscreen</button></nav></div>
    <script>
    const v=document.querySelector('#view'), m=document.querySelector('#map');
    m.innerHTML=new TextDecoder().decode(Uint8Array.from(atob('PAYLOAD'), c=>c.charCodeAt(0)));
    m.firstChild.style.cssText='width:100%;height:100%;user-select:none';
    let x=0,y=0,k=1,drag=null;
    function draw(){m.style.transform='translate('+x+'px,'+y+'px) scale('+k+')'}
    function zoom(d){k=Math.min(6,Math.max(.5,k*d));draw()}
    const b=document.querySelectorAll('button');
    b[0].onclick=()=>zoom(.8); b[1].onclick=()=>zoom(1.25);
    b[2].onclick=()=>{x=y=0;k=1;draw()};
    b[3].onclick=()=>document.fullscreenElement?document.exitFullscreen():v.requestFullscreen();
    v.onpointerdown=e=>{if(e.target.closest('nav'))return;
    drag=[e.clientX-x,e.clientY-y];v.setPointerCapture(e.pointerId)};
    v.onpointermove=e=>{if(drag){x=e.clientX-drag[0];y=e.clientY-drag[1];draw()}};
    v.onpointerup=v.onpointercancel=()=>drag=null;
    </script>"""
    st.iframe(html.replace("PAYLOAD", payload), height=585)


def heatmap(rows, frames):
    matrix = rows.groupby(["ligand_atom", "residue"]).frame.nunique().unstack(fill_value=0)
    fig = px.imshow(matrix * 100 / frames, range_color=(0, 100), aspect="auto",
                    labels=dict(x="Residue", y="Ligand atom or group", color="Frames (%)"),
                    color_continuous_scale=["#f4f8f8", "#79c9bf", "#00645f"])
    fig.update_traces(hovertemplate="%{y} · %{x}<br>%{z:.2f}%<extra></extra>")
    st.plotly_chart(fig, width="stretch")


def timeline(result):
    rows = result.interactions
    counts = rows.groupby(["frame", "type"]).size().unstack(fill_value=0)
    counts = counts.reindex(result.frame_ids, fill_value=0)
    fig = px.bar(counts, x=counts.index, y=list(counts), color_discrete_map=TYPE_COLORS,
                 labels={"x": "Frame", "value": "Interactions", "type": "Type"})
    st.plotly_chart(fig, width="stretch")
    st.download_button("Frame counts CSV", counts.rename_axis("Frame").to_csv(), "timeline.csv", "text/csv")


def structure(result):
    import MDAnalysis as mda
    u = mda.Universe(io.StringIO(result.snapshot), format="PDB")
    # Snapshot writer places protein first, then the ligand, then nearby waters.
    start = len(u.select_atoms("protein"))
    n = sum(line.startswith(("ATOM  ", "HETATM")) for line in result.ligand_pdb.splitlines())
    lig = u.atoms[start:start+n]
    protein = u.atoms[:start]
    nearest = cKDTree(lig.positions).query(protein.positions)[0]
    pocket = protein[nearest <= 6].residues.atoms
    fig = go.Figure()
    for group, name, color, size in [(pocket, "Pocket", "#8495aa", 4), (lig, "Ligand", "#00897b", 7)]:
        if not len(group):
            continue
        xyz = group.positions
        pairs = cKDTree(xyz).query_pairs(1.92, output_type="ndarray")
        paths = np.full((len(pairs), 3, 3), np.nan)
        paths[:, :2] = xyz[pairs]
        x, y, z = paths.reshape(-1, 3).T
        fig.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="lines",legendgroup=name,
                      line=dict(color=color,width=size),showlegend=False,hoverinfo="skip"))
        labels = [f"{a.resname} {a.resid} {a.chainID} · {a.name}" for a in group]
        x, y, z = xyz.T
        fig.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="markers",name=name,legendgroup=name,
                      marker=dict(size=size,color=color),text=labels,hovertemplate="%{text}<extra></extra>"))
    axis = dict(visible=False)
    fig.update_layout(scene=dict(aspectmode="data", xaxis=axis,yaxis=axis,zaxis=axis),
                      height=550, margin=dict(l=0,r=0,t=0,b=0))
    st.caption(f"Frame {result.frame_ids[0]} · Full pocket within 6 Å. Lines indicate proximity up to 1.92 Å, not assigned bond orders. Drag to rotate.")
    st.plotly_chart(fig, width="stretch")
