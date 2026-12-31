"""Orthographic projection of first-frame interaction geometry for print."""
from html import escape
import io
import math
import numpy as np
from diagram import TYPE_COLORS, percent

COLORS = {**TYPE_COLORS, "Hydrophobic":"#008368", "Pi-stacking":"#cb5205",
          "Pi-cation":"#853ec7", "Hydrogen bond":"#135de0"}


def contact_rows(result):
    """One link per contact in the window, drawn on the first selected frame's atoms.

    The 3D view, print figure and PyMOL script show one structure: the first selected frame.
    Each line joins the ligand atom or group centre to the protein atom or group centre in that
    snapshot, so the line length is the shown distance. Percentages still use the window.
    """
    groups, links = {}, {}
    # Match the 2D site numbering, including groups present only in later frames.
    for row in result.interactions.itertuples():
        site = row.ligand_atom
        if "," in site:
            site = groups.setdefault(frozenset(site.split(",")), f"G{len(groups)+1}")
        key = (row.residue, row.type, row.ligand_atom, row.residue_atom)
        if key not in links or row.distance_A < links[key][0].distance_A:
            links[key] = (row, site)
    protein, ligand = _frame_atoms(result)
    rows = []
    for row, site in links.values():
        stored = result.contact_paths.get(row.Index)
        path = _shown_path(row, stored, protein, ligand) if stored is not None else None
        if path is not None:
            rows.append((row, path, site))
    return rows


def _frame_atoms(result):
    """First-frame atom positions from the snapshot: ligand by atom name, protein by residue and name."""
    protein, ligand = {}, {}
    for line in result.snapshot.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            key = (line[17:20].strip(), int(line[22:26]), line[21].strip(), line[12:16].strip())
            point = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            if key[:2] == (result.ligand_resname, result.ligand_resid):
                ligand[key[3]] = point
            else:
                protein[key] = point
    return protein, ligand


def _shown_path(row, stored, protein, ligand):
    """Contact path on the shown atoms, or None when an atom is not in the snapshot."""
    def end(table, names, *residue):
        try:
            return np.mean([table[(*residue, name.strip())] if residue else table[name.strip()]
                            for name in names.split(",")], axis=0)
        except KeyError:
            return None
    start = end(ligand, row.ligand_atom)
    stop = end(protein, row.residue_atom, row.residue_restype, row.residue_resnr, row.residue_chain)
    if start is None or stop is None:
        return None
    # A water O can be absent from the shown frame; keep its stored point for the bridge.
    return np.array([start, stored[1], stop] if len(stored) == 3 else [start, stop])


def shown_distance(path):
    """Length of the first leg of a contact path: the whole line, or the ligand–water leg."""
    return float(np.linalg.norm(path[1] - path[0]))


def png_bytes(svg):
    from PIL import Image
    import cairosvg
    with Image.open(io.BytesIO(cairosvg.svg2png(bytestring=svg.encode(), output_width=4800))) as img:
        output = io.BytesIO()
        img.save(output,format="PNG",dpi=(600,600))
        return output.getvalue()


def print_svg(result, fig, links, contact_pct=None, frames=None):
    """Depth-sorted ball and stick drawing, with contact callouts outside the model."""
    # Contact traces (lines+markers) are drawn below from the panel links only.
    traces = [t for t in fig.data if t.legendgroup in ("Contacts","Ligand") and t.mode != "lines+markers"]
    def xyz(t):
        return np.column_stack([t.x,t.y,t.z]).astype(float)
    ligand = xyz(next(t for t in traces if t.name=="Ligand"))
    origin = ligand.mean(axis=0)
    _,_,basis = np.linalg.svd(ligand-origin,full_matrices=True)
    if np.linalg.det(basis)<0:
        basis[-1]*=-1
    # Rotate about the ligand's long axis to keep projected contacts legible.
    def axes(angle):
        c,s=math.cos(angle),math.sin(angle)
        return np.array([[1,0,0],[0,c,-s],[0,s,c]]) @ basis
    def score(rot):
        lengths = [np.linalg.norm((path[1]-path[0]) @ rot[:2].T) for _,path,_ in links]
        return min(lengths)+np.mean(lengths)
    rot = max((axes(a) for a in np.linspace(0,np.pi,36,endpoint=False)),key=score)
    points = np.vstack([xyz(t) for t in traces if t.mode=="markers"]+[p for _,p,_ in links])
    raw = (points-origin) @ rot.T
    shift = (raw.max(0)+raw.min(0))/2
    scale = min(632/max(np.ptp(raw[:,0]),1),523/max(np.ptp(raw[:,1]),1))
    def project(points):
        return ((points-origin) @ rot.T-shift)*scale + [600,395,0]
    groups = dict.fromkeys((site,r.ligand_atom) for r,_,site in links if "," in r.ligand_atom)
    height = 772+24*len(groups)
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="{height}" viewBox="0 0 1200 {height}" font-family="DejaVu Sans, sans-serif"><rect width="100%" height="100%" fill="white"/>']
    def text(x,y,t,size=14,col="#142f45",bold=False,anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{col}" font-weight="{700 if bold else 400}" text-anchor="{anchor}">{escape(str(t))}</text>')
    def line(p,q,c,width,extra=""):
        return f'<line x1="{p[0]:.2f}" y1="{p[1]:.2f}" x2="{q[0]:.2f}" y2="{q[1]:.2f}" stroke="{c}" stroke-width="{width}" stroke-linecap="round" {extra}/>'
    text(30,42,result.ligand_label+"   /   Binding pocket",26,bold=True)
    frames = frames or result.frames
    text(30,72,f"Frame {result.frame_ids[0]} structure    ·    {len(links)} PLIP contacts in {frames} selected frame{'s' if frames != 1 else ''}    ·    Orthographic projection",16)
    text(1168,42,"Ligand",16,"#b64d0a",True,"end")
    text(1168,70,"Contacting residues",16,"#476a81",True,"end")
    svg.append(line((30,93),(1170,93),"#b4c9d2",1))
    layers = []
    for trace in traces:
        coords = project(xyz(trace))
        is_lig = trace.legendgroup=="Ligand"
        base,shine = ("#be510d","#ffac50") if is_lig else ("#7b97aa","#c6d6df")
        if trace.mode=="lines":
            for p,q,_ in coords.reshape(-1,3,3):
                width = 10 if is_lig else 5
                layers.append(((p[2]+q[2])/2,line(p,q,base,width)+line(p,q,shine,width*.5)))
        else:
            radius = 8 if is_lig else 4
            for x,y,z in coords:
                layers.append((z,f'<circle cx="{x}" cy="{y}" r="{radius}" fill="{shine}" stroke="{base}" stroke-width="1.7"/>'))
    svg.extend(shape for _,shape in sorted(layers))
    calls = []
    for row,path,site in links:
        pts = project(path)
        color = COLORS[row.type]
        for a,b in zip(pts,pts[1:]):
            svg.append(line(a,b,"white",6,'opacity=".85"'))
            svg.append(line(a,b,color,3.8,'stroke-dasharray="6 6"'))
        for x,y,_ in pts:
            svg.append(f'<circle cx="{x}" cy="{y}" r="5.3" fill="{color}" stroke="white" stroke-width="1.6"/>')
        calls.append((pts[:2].mean(axis=0),row,site,shown_distance(path)))
    calls.sort(key=lambda c:c[0][0])
    mid=(len(calls)+1)//2
    for side,entries in enumerate([calls[:mid],calls[mid:]]):
        entries.sort(key=lambda c:c[0][1])
        for i,(pos,row,site,length) in enumerate(entries):
            x = 961 if side else 30
            y = 104+(i+.5)*575/len(entries)
            edge = x if side else x+210
            color=COLORS[row.type]
            svg.append(line((edge,y),pos,color,1.2,'opacity=".7"'))
            svg.append(line((edge,y-32),(edge,y+32),color,4))
            text(x+10,y-18,row.residue,17,bold=True)
            text(x+204,y-18,f"{length:.2f} Å",15,color,True,"end")
            text(x+10,y+5,row.type+(" (water leg)" if row.type=="Water bridge" else ""),14,color,True)
            label = site+"  →  "+row.residue_atom.replace(",", " ")
            pct = (contact_pct or {}).get((row.residue, row.type, row.ligand_atom, row.residue_atom))
            if pct is not None:
                label += "  ·  "+percent(pct)
            text(x+10,y+26,label,min(14,288/max(len(label),1)))
    svg.append(line((30,698),(1170,698),"#b4c9d2",1))
    text(30,727,"Ligand site → protein atom(s)    ·    Dashed lines show PLIP contacts in the window. Distances are measured on the shown frame.",15,bold=True)
    text(30,751,"Solid sticks indicate proximity. Group markers indicate centres. Water distances refer to the ligand–water leg.",14)
    for j,(site,atoms) in enumerate(groups):
        text(30,776+24*j,site+"   /   "+atoms.replace(",",", "),14,"#165162",True)
    svg.append("</svg>")
    return "".join(svg)


def pymol_script(result, protein_style="Ball and stick", ligand_colors="Single color", background="White"):
    """PyMOL script that loads the pocket PDB and draws the window contacts."""
    base = f"pocket-frame-{result.frame_ids[0]}"
    chains = {line[21].strip() for line in result.ligand_pdb.splitlines() if line.startswith(("ATOM", "HETATM"))}
    ligand = f'resn "{result.ligand_resname}" and resi {result.ligand_resid}'
    if len(chains) == 1:
        chain = next(iter(chains))
        if chain.isalnum():
            ligand += f" and chain {chain}"
    dark = background == "Black"
    script = [
        f"# Contact atlas export: frame {result.frame_ids[0]}, {result.ligand_label}",
        f"# Put {base}.pdb next to this file, then run it in PyMOL: File > Run Script...",
        f"load {base}.pdb, pocket",
        f"bg_color {'black' if dark else 'white'}",
        "hide everything",
        "show lines, solvent",
    ]
    if protein_style == "Lines":
        script.append("show lines, polymer.protein")
    elif protein_style == "Sticks":
        script.append("show sticks, polymer.protein")
    else:
        script += ["show sticks, polymer.protein", "show spheres, polymer.protein",
                   "set sphere_scale, 0.22, polymer.protein"]
    script += [f"show sticks, ({ligand})", f"show spheres, ({ligand})",
               f"set sphere_scale, 0.28, ({ligand})",
               f"color atomic, ({ligand})" if ligand_colors == "By atom (element)" else f"color orange, ({ligand})"]
    links = contact_rows(result)
    if links:
        script += ["", "# PLIP contacts: dashed lines follow the stored contact paths (Å).",
                   "set dash_width, 3", "set dash_gap, 0.25", "set dash_radius, 0.08",
                   "set label_size, 16", f"set label_color, {'white' if dark else 'black'}"]
    for number, (row, path, site) in enumerate(links, 1):
        label = f"{row.residue} / {row.type} / {shown_distance(path):.2f} A"
        color = COLORS.get(row.type, "#64748b").lstrip("#")
        for leg, (a, b) in enumerate(zip(range(len(path) - 1), range(1, len(path)))):
            obj = f"plip_{number:02d}" if len(path) == 2 else f"plip_{number:02d}_{leg + 1}"
            pa, pb = path[a], path[b]
            script += [
                f"pseudoatom {obj}_a, pos=[{pa[0]:.3f}, {pa[1]:.3f}, {pa[2]:.3f}]",
                f"pseudoatom {obj}_b, pos=[{pb[0]:.3f}, {pb[1]:.3f}, {pb[2]:.3f}]",
                f"distance {obj}, {obj}_a, {obj}_b",
                f"hide everything, {obj}_a or {obj}_b",
                f"color 0x{color}, {obj}",
                f'label {obj}, "{label}"',
            ]
    if links:
        script.append("show labels, plip_*")
    script.append("zoom pocket, 4")
    return "\n".join(script) + "\n"
