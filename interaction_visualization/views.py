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
    #view{height:100vh;box-sizing:border-box;padding-top:42px;overflow:hidden;background:white;touch-action:none;cursor:grab}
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


def pocket_figure(result, label_mode="Contacting residues", size_px=13):
    import MDAnalysis as mda
    from analysis import _res_label
    from html import escape
    u = mda.Universe(io.StringIO(result.snapshot), format="PDB")
    # Snapshot writer places protein first, then the ligand, then nearby waters.
    start = len(u.select_atoms("protein"))
    n = sum(line.startswith(("ATOM  ", "HETATM")) for line in result.ligand_pdb.splitlines())
    lig = u.atoms[start:start+n]
    protein = u.atoms[:start]
    nearest = cKDTree(lig.positions).query(protein.positions)[0]
    pocket = protein[nearest <= 6].residues.atoms
    fig = go.Figure()
    frame = result.interactions[result.interactions.frame == result.frame_ids[0]]
    contacts = set(frame.residue)
    active, annotations = [], []
    centre = lig.positions.mean(axis=0)
    for res in pocket.residues:
        chain = res.atoms[0].chainID.strip()
        label = _res_label(res.resname, res.resid, chain)
        hit = label in contacts
        if hit:
            active.append(res.resindex)
        if label_mode == "Hidden" or (not hit and label_mode != "Whole pocket"):
            continue
        pos = res.atoms.positions.mean(axis=0)
        delta = pos-centre
        # Leaders are screen offsets anchored to each residue's 3D centroid.
        annotations.append(dict(x=float(pos[0]),y=float(pos[1]),z=float(pos[2]),
            text=escape(label),showarrow=True,arrowhead=0,arrowwidth=1,
            arrowcolor="#839ca9",ax=68 if delta[1] >= delta[0] else -68,
            ay=-30 if 2*delta[2]>delta[0]+delta[1] else 30,bgcolor="#ffffff",borderpad=3,
            bordercolor="#89bcb9" if hit else "#cdd7dd",
            font=dict(size=size_px,color="#064e48" if hit else "#455d71")))
    # Stagger nearby labels on each side of the default orthographic view.
    # Orthographic projection onto the camera's vertical axis is (1,1,-2).
    def projected_y(a):
        return (a["x"]+a["y"]-2*a["z"])*4

    if label_mode == "Contacting residues":
        for side in (-68,68):
            lane = sorted((a for a in annotations if a["ax"]==side),key=projected_y)
            if not lane:
                continue
            ideal = np.array([projected_y(a)+a["ay"] for a in lane])
            gap = np.arange(len(lane))*(size_px+30)
            staggered = np.maximum.accumulate(ideal-gap)+gap
            staggered -= np.mean(staggered-ideal)
            for a, target in zip(lane,staggered):
                a["ay"] = float(target-projected_y(a))
    focus = np.isin(pocket.resindices, active)
    for group, name, color, size in [(pocket[~focus], "Pocket", "#a6b6c6", 3),
                                    (pocket[focus], "Contacts", "#007c74", 5),
                                    (lig, "Ligand", "#de721d", 7)]:
        if not len(group):
            continue
        xyz = group.positions
        pairs = cKDTree(xyz).query_pairs(1.92, output_type="ndarray")
        pairs = pairs[group.resindices[pairs[:,0]] == group.resindices[pairs[:,1]]]
        paths = np.full((len(pairs), 3, 3), np.nan)
        paths[:, :2] = xyz[pairs]
        x, y, z = paths.reshape(-1, 3).T
        fig.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="lines",legendgroup=name,
                      opacity=.3 if name=="Pocket" else 1,
                      line=dict(color=color,width=size),showlegend=False,hoverinfo="skip"))
        labels = [f"{a.resname} {a.resid} {a.chainID} · {a.name}" for a in group]
        x, y, z = xyz.T
        fig.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="markers",name=name,legendgroup=name,
                      opacity=.22 if name=="Pocket" else 1,
                      marker=dict(size=size,color=color),text=labels,hovertemplate="%{text}<extra></extra>"))
    axis = dict(visible=False)
    fig.update_layout(scene=dict(aspectmode="data", xaxis=axis,yaxis=axis,zaxis=axis,
                      annotations=annotations, camera=dict(projection=dict(type="orthographic"))),
                      legend=dict(orientation="h"), height=600, margin=dict(l=0,r=0,t=0,b=0))
    return fig


def structure(result):
    a,b = st.columns([2,1])
    mode = a.selectbox("Residue labels",["Contacting residues","Whole pocket","Hidden"])
    size = b.slider("Residue label size",10,20,13)
    st.caption(f"Frame {result.frame_ids[0]} · Highlighted residues match the active filters in this frame. Drag to rotate.")
    st.plotly_chart(pocket_figure(result,mode,size), width="stretch",
                    config={"toImageButtonOptions":{"scale":3,"filename":"binding-pocket"}})
    st.caption("The pocket spans 6 Å. Lines connect atoms within 1.92 Å in the same residue and do not assign bond orders.")
