"""Interactive views. All structural data stays inside the Streamlit session."""
from base64 import b64encode
from html import escape
import io

import numpy as np
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from scipy.spatial import cKDTree

from diagram import TYPE_COLORS, percent

ELEMENT_COLORS = {"C": "#8a99a6", "N": "#3b5bdb", "O": "#e03131", "S": "#e6b800", "P": "#f76707",
                  "F": "#37b24d", "CL": "#2f9e44", "BR": "#a61e4d", "I": "#7048e8", "H": "#ced4da"}
DEFAULT_ELEMENT = "#868e96"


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


def element_legend(result):
    """Colored element dots for ligand atoms, used when the ligand is colored by atom."""
    elements = []
    for line in result.ligand_pdb.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            element = (line[76:78].strip() or line[12:16].strip().lstrip("0123456789")[:1]).upper()
            if element and element not in ("H", "D") and element not in elements:
                elements.append(element)
    return " &nbsp; ".join(f'<span style="color:{ELEMENT_COLORS.get(e, DEFAULT_ELEMENT)}">●</span> {escape(e)}'
                           for e in elements)


def contact_occupancy(interactions, frames):
    """Fraction of selected frames for each contact and for each ligand atom."""
    contacts, sites = {}, {}
    if frames and not interactions.empty:
        for key, rows in interactions.groupby(["residue", "type", "ligand_atom", "residue_atom"]):
            contacts[key] = rows.frame.nunique() / frames
        split = interactions.assign(atom=interactions.ligand_atom.str.split(",")).explode("atom")
        for atom, rows in split.groupby("atom"):
            sites[atom] = rows.frame.nunique() / frames
    return contacts, sites


def pocket_figure(result, label_mode="Contacting residues", size_px=13, details=True,
                  protein_style="Ball and stick", ligand_colors="Single color", background="White", occupancy=None):
    import MDAnalysis as mda
    from analysis import _element, _res_label
    u = mda.Universe(io.StringIO(result.snapshot), format="PDB")
    # Snapshot writer places protein first, then the ligand, then nearby waters.
    start = len(u.select_atoms("protein"))
    n = sum(line.startswith(("ATOM  ", "HETATM")) for line in result.ligand_pdb.splitlines())

    def heavy(atoms):
        # TPR/GRO inputs carry hydrogens; hide them so H-H pairs and H atoms do not clutter the pocket.
        return atoms[np.array([_element(a) not in {"H", "D"} for a in atoms])]

    lig = heavy(u.atoms[start:start+n])
    protein = heavy(u.atoms[:start])
    from pocket_export import contact_rows, pose_atoms, COLORS
    links = contact_rows(result)
    poses = {f: pose_atoms(result.ligand_poses.get(f, "")) for f in sorted({row.frame for row, _, _ in links} - {result.frame_ids[0]})}
    contacts = {row.residue for row, _, _ in links}
    nearest = cKDTree(lig.positions).query(protein.positions)[0]
    near = set(protein[np.array(nearest <= 6)].resindices)
    keep = near | {r.resindex for r in protein.residues
                   if _res_label(r.resname, r.resid, r.atoms[0].chainID.strip()) in contacts}
    pocket = heavy(protein[np.isin(protein.resindices, list(keep))])
    fig = go.Figure()
    active, annotations = [], []
    contact_pct, site_pct = occupancy or contact_occupancy(result.interactions, result.frames)
    displayed = set()
    for row, path, site in links:
        kind = row.type
        color = COLORS[kind]
        x,y,z = path.T
        distance = f"{row.distance_A:.2f} Å" + (" to water" if kind=="Water bridge" else "")
        pct = contact_pct.get((row.residue, kind, row.ligand_atom, row.residue_atom))
        share = f" · {percent(pct)}" if pct is not None else ""
        tip = escape(f"{row.ligand_atom} ↔ {row.residue} · {row.residue_atom}")
        fig.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="lines+markers",
            name=kind,legendgroup=kind,showlegend=kind not in displayed,
            line=dict(color=color,width=6,dash="dash"),
            marker=dict(size=4,color=color, line=dict(width=1,color="white")),
            hovertemplate=f"{tip}<br>{kind} · {distance}{share}<extra></extra>"))
        displayed.add(kind)
        if details:
            pos = path[:2].mean(axis=0)
            annotations.append(dict(x=float(pos[0]),y=float(pos[1]),z=float(pos[2]),
                text=(f"<b>{escape(row.residue)}</b><br>" if label_mode!="Hidden" else "")
                     + f"{escape(site)} · {distance}{share}",
                showarrow=True,arrowhead=0,arrowwidth=1.4,arrowcolor=color,
                ax=90,ay=0,bgcolor="#ffffff",borderpad=3,bordercolor=color,
                font=dict(size=size_px,color="#132f44")))
    
    centre = np.vstack([lig.positions] + [xyz for _, _, xyz in poses.values() if len(xyz)]).mean(axis=0)
    for res in pocket.residues:
        chain = res.atoms[0].chainID.strip()
        label = _res_label(res.resname, res.resid, chain)
        hit = label in contacts
        if hit:
            active.append(res.resindex)
        if (details and hit) or label_mode == "Hidden" or (not hit and label_mode != "Whole pocket"):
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

    if details:
        for a in annotations[:len(links)]:
            a["ax"] = 90 if a["y"]-centre[1] >= a["x"]-centre[0] else -90
            a["ay"] = -18 if projected_y(a) < (centre[0]+centre[1]-2*centre[2])*4 else 18
    if details or label_mode == "Contacting residues":
        for side in (-90,90,-68,68):
            lane = sorted((a for a in annotations if a["ax"]==side),key=projected_y)
            if not lane:
                continue
            ideal = np.array([projected_y(a)+a["ay"] for a in lane])
            gap = np.arange(len(lane))*(size_px+36)
            staggered = np.maximum.accumulate(ideal-gap)+gap
            staggered -= np.mean(staggered-ideal)
            for a, target in zip(lane,staggered):
                a["ay"] = float(target-projected_y(a))
    focus = np.isin(pocket.resindices, active)
    dark = background == "Black"
    # Ligand poses from the other selected frames, so each contact line sits on its own pose.
    for frame, (names, elements, xyz) in poses.items():
        if not len(xyz):
            continue
        pairs = cKDTree(xyz).query_pairs(1.92, output_type="ndarray")
        if ligand_colors == "By atom (element)":
            segments = {}
            for i, j in pairs:
                a, b = elements[i], elements[j]
                segments.setdefault(a if a != b and a != "C" else b if b != "C" else "C", []).append((i, j))
            for element, bonds in segments.items():
                paths = np.full((len(bonds), 3, 3), np.nan)
                paths[:, :2] = xyz[np.asarray(bonds)]
                x, y, z = paths.reshape(-1, 3).T
                fig.add_trace(go.Scatter3d(x=x, y=y, z=z, mode="lines", legendgroup="Ligand",
                              line=dict(color=ELEMENT_COLORS.get(element, DEFAULT_ELEMENT), width=6),
                              opacity=.6, showlegend=False, hoverinfo="skip"))
            colors = [ELEMENT_COLORS.get(e, DEFAULT_ELEMENT) for e in elements]
        else:
            paths = np.full((len(pairs), 3, 3), np.nan)
            paths[:, :2] = xyz[pairs]
            x, y, z = paths.reshape(-1, 3).T
            fig.add_trace(go.Scatter3d(x=x, y=y, z=z, mode="lines", legendgroup="Ligand",
                          line=dict(color="#de721d", width=6), opacity=.6, showlegend=False, hoverinfo="skip"))
            colors = "#de721d"
        labels = [f"Frame {frame} · {a} ({e})" for a, e in zip(names, elements)]
        x, y, z = xyz.T
        fig.add_trace(go.Scatter3d(x=x, y=y, z=z, mode="markers", legendgroup="Ligand",
                      marker=dict(size=5, color=colors, opacity=.65, line=dict(width=1, color="#000000" if dark else "white")),
                      text=labels, hovertemplate="%{text}<extra></extra>", showlegend=False))
    sticks, lines_only = protein_style == "Sticks", protein_style == "Lines"
    for group, name, color, size in [(pocket[~focus], "Pocket", "#a6b6c6", 3),
                                    (pocket[focus], "Contacts", "#007c74", 5),
                                    (lig, "Ligand", "#de721d", 7)]:
        if not len(group):
            continue
        xyz = group.positions
        pairs = cKDTree(xyz).query_pairs(1.92, output_type="ndarray")
        pairs = pairs[group.resindices[pairs[:,0]] == group.resindices[pairs[:,1]]]
        if name == "Ligand":
            if ligand_colors == "By atom (element)":
                # Color each bond by its hetero atom, or by carbon for a C-C bond.
                segments = {}
                for i, j in pairs:
                    a, b = _element(group[i]), _element(group[j])
                    segments.setdefault(a if a != b and a != "C" else b if b != "C" else "C", []).append((i, j))
                for element, bonds in segments.items():
                    paths = np.full((len(bonds), 3, 3), np.nan)
                    paths[:, :2] = xyz[np.asarray(bonds)]
                    x, y, z = paths.reshape(-1, 3).T
                    fig.add_trace(go.Scatter3d(x=x, y=y, z=z, mode="lines", legendgroup=name,
                                  line=dict(color=ELEMENT_COLORS.get(element, DEFAULT_ELEMENT), width=7),
                                  showlegend=False, hoverinfo="skip"))
                colors = [ELEMENT_COLORS.get(_element(a), DEFAULT_ELEMENT) for a in group]
            else:
                paths = np.full((len(pairs), 3, 3), np.nan)
                paths[:, :2] = xyz[pairs]
                x, y, z = paths.reshape(-1, 3).T
                fig.add_trace(go.Scatter3d(x=x, y=y, z=z, mode="lines", legendgroup=name,
                              line=dict(color=color, width=7), showlegend=False, hoverinfo="skip"))
                colors = color
            labels = [f"{a.resname} {a.resid} {a.chainID} · {a.name} ({_element(a)})"
                      + (f" · {percent(site_pct[a.name])}" if a.name in site_pct else "") for a in group]
            x, y, z = xyz.T
            fig.add_trace(go.Scatter3d(x=x, y=y, z=z, mode="markers", name=name, legendgroup=name,
                          marker=dict(size=7, color=colors, line=dict(width=1, color="#000000" if dark else "white")),
                          text=labels, hovertemplate="%{text}<extra></extra>"))
            continue
        width = size * 2.2 if sticks else max(2, size * 0.6) if lines_only else size
        paths = np.full((len(pairs), 3, 3), np.nan)
        paths[:, :2] = xyz[pairs]
        x, y, z = paths.reshape(-1, 3).T
        fig.add_trace(go.Scatter3d(x=x, y=y, z=z, mode="lines", legendgroup=name,
                      opacity=(.5 if lines_only else .3) if name == "Pocket" else 1,
                      line=dict(color=color, width=width), showlegend=sticks or lines_only, hoverinfo="skip"))
        if sticks or lines_only:
            continue
        labels = [f"{a.resname} {a.resid} {a.chainID} · {a.name}" for a in group]
        x, y, z = xyz.T
        fig.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="markers",name=name,legendgroup=name,
                      opacity=.22 if name=="Pocket" else 1,
                      marker=dict(size=size,color=color),text=labels,hovertemplate="%{text}<extra></extra>"))
    bg = "#000000" if dark else "#ffffff"
    axis = dict(visible=False)
    # Leave room for every staggered label lane; 31 window contacts need a taller scene.
    lane = max((sum(a["ax"] == side for a in annotations) for side in (-90, 90, -68, 68)), default=0)
    height = max(730, 210 + lane * (size_px + 36))
    fig.update_layout(scene=dict(aspectmode="data", xaxis=axis,yaxis=axis,zaxis=axis,
                      annotations=annotations, camera=dict(projection=dict(type="orthographic")), bgcolor=bg),
                      paper_bgcolor=bg, plot_bgcolor=bg, font=dict(color="#e6edf2" if dark else "#14212b"),
                      legend=dict(orientation="h",itemclick=False,itemdoubleclick=False), height=height, margin=dict(l=0,r=0,t=0,b=0))
    return fig


def structure(result, window=None):
    window = result if window is None else window
    occupancy = contact_occupancy(window.interactions, window.frames)
    a,b = st.columns([2,1])
    mode = a.selectbox("Residue labels",["Contacting residues","Whole pocket","Hidden"], key="pocket_labels")
    size = b.slider("Residue label size",10,20,13, key="pocket_label_size")
    c,d,e = st.columns(3)
    protein_style = c.selectbox("Protein style", ["Ball and stick","Sticks","Lines"], key="protein_style")
    ligand_colors = d.selectbox("Ligand colors", ["Single color","By atom (element)"], key="ligand_colors")
    background = e.selectbox("Background", ["White","Black"], key="pocket_background")
    details = st.toggle("Ligand atom names and distances", value=True)
    from pocket_export import contact_rows, print_svg, png_bytes, pymol_script
    links = contact_rows(result)
    frames = window.frames
    poses = sorted({row.frame for row, _, _ in links})
    pose_note = f" · Ligand poses from frames {', '.join(map(str, poses))}" if len(poses) > 1 else ""
    st.caption(f"Frame {result.frame_ids[0]} structure · {len(links)} contacts in {frames} selected frame{'s' if frames != 1 else ''}{pose_note} · Percentages use the selected window. Drag to rotate. Dashed lines are PLIP contacts in the selected window.")
    if ligand_colors == "By atom (element)":
        st.html(element_legend(result))
    if not links:
        st.info("No matching contacts in the selected window. Adjust the filters or choose a new frame window.")
    fig = pocket_figure(result,mode,size,details,protein_style,ligand_colors,background,occupancy)
    st.plotly_chart(fig, width="stretch",key="pocket_plot",
                    config={"toImageButtonOptions":{"format":"png","width":1500,"height":1200,"scale":3,"filename":"binding-pocket"}})
    pdb_base = f"pocket-frame-{result.frame_ids[0]}"
    x, y = st.columns(2)
    x.download_button("Pocket PDB for PyMOL", result.snapshot, pdb_base + ".pdb", "chemical/x-pdb",
                      width="stretch", key="pymol_pdb")
    y.download_button("PyMOL script (.pml)", pymol_script(result, protein_style, ligand_colors, background),
                      pdb_base + ".pml", "text/plain", width="stretch", key="pymol_pml")
    st.caption("PyMOL: put the PDB and PML files in one folder, then run the PML with File → Run Script. "
               "It loads the frame with the chosen protein style, ligand colors and contact lines.")
    if links:
        groups = dict.fromkeys((site,row.ligand_atom) for row,_,site in links if "," in row.ligand_atom)
        if groups:
            st.text("   ·   ".join(f"{site} = {atoms}" for site,atoms in groups))
        if any(row.type == "Water bridge" for row,_,_ in links):
            st.caption("Water bridges show the ligand–water distance.")
        st.subheader("Publication figure")
        st.caption("The print layout uses a fixed orthographic projection of the contacts that match the current filters. For your rotated view, use the camera icon above (4500 × 3600 PNG).")
        base = f"pocket-frame-{result.frame_ids[0]}"
        if len(links)>14:
            pages = (len(links)+13)//14
            page = st.selectbox("Print panel (up to 14 contacts each)",range(1,pages+1))
            links = links[(page-1)*14:page*14]
            base += f"-panel-{page}"
        svg = print_svg(result, pocket_figure(result, mode, size, details, occupancy=occupancy), links, occupancy[0], window.frames)
        st.image(svg,width="stretch")
        a,b,c=st.columns(3)
        b.download_button("Vector SVG",svg.encode(),base+".svg","image/svg+xml",width="stretch",on_click="ignore")
        try:
            from pocket_export import png_bytes
            import cairosvg
            png, pdf = png_bytes(svg), cairosvg.svg2pdf(bytestring=svg.encode())
        except Exception:
            st.warning("PNG and PDF export need the Cairo library. Use the SVG download.")
        else:
            a.download_button("Publication PNG · 4800 px · 600 dpi",png,base+".png","image/png",width="stretch",on_click="ignore")
            c.download_button("Print PDF",pdf,base+".pdf","application/pdf",width="stretch",on_click="ignore")
    st.caption("Solid sticks indicate proximity within 1.92 Å in one residue. They do not assign bond orders.")
