"""Orthographic projection of first-frame interaction geometry for print."""
from html import escape
import io
import math
import numpy as np
from diagram import TYPE_COLORS

COLORS = {**TYPE_COLORS, "Hydrophobic":"#008368", "Pi-stacking":"#cb5205",
          "Pi-cation":"#853ec7", "Hydrogen bond":"#135de0"}


def contact_rows(result):
    groups, links = {}, []
    # Match the 2D site numbering, including groups present only in later frames.
    for row in result.interactions.itertuples():
        site = row.ligand_atom
        if "," in site:
            site = groups.setdefault(frozenset(site.split(",")), f"G{len(groups)+1}")
        if row.frame == result.frame_ids[0]:
            path = np.asarray(result.contact_paths[row.Index],dtype=float)
            links.append((row,path,site))
    return links


def png_bytes(svg):
    from PIL import Image
    import cairosvg
    with Image.open(io.BytesIO(cairosvg.svg2png(bytestring=svg.encode(), output_width=4800))) as img:
        output = io.BytesIO()
        img.save(output,format="PNG",dpi=(600,600))
        return output.getvalue()


def print_svg(result, fig, links):
    """Depth-sorted ball and stick drawing, with contact callouts outside the model."""
    traces = [t for t in fig.data if t.legendgroup in ("Contacts","Ligand")]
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
    text(30,72,f"Frame {result.frame_ids[0]}    ·    {len(links)} PLIP contacts    ·    Orthographic projection",16)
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
        calls.append((pts[:2].mean(axis=0),row,site))
    calls.sort(key=lambda c:c[0][0])
    mid=(len(calls)+1)//2
    for side,entries in enumerate([calls[:mid],calls[mid:]]):
        entries.sort(key=lambda c:c[0][1])
        for i,(pos,row,site) in enumerate(entries):
            x = 961 if side else 30
            y = 104+(i+.5)*575/len(entries)
            edge = x if side else x+210
            color=COLORS[row.type]
            svg.append(line((edge,y),pos,color,1.2,'opacity=".7"'))
            svg.append(line((edge,y-32),(edge,y+32),color,4))
            text(x+10,y-18,row.residue,17,bold=True)
            text(x+204,y-18,f"{row.distance_A:.2f} Å",15,color,True,"end")
            text(x+10,y+5,row.type+(" (water leg)" if row.type=="Water bridge" else ""),14,color,True)
            label = site+"  →  "+row.residue_atom.replace(",", " ")
            text(x+10,y+26,label,min(14,288/max(len(label),1)))
    svg.append(line((30,698),(1170,698),"#b4c9d2",1))
    text(30,727,"Ligand site → protein atom(s)    ·    Dashed lines show PLIP contacts. Distances use 3D coordinates.",15,bold=True)
    text(30,751,"Solid sticks indicate proximity. Group markers indicate centres. Water distances refer to the ligand–water leg.",14)
    for j,(site,atoms) in enumerate(groups):
        text(30,776+24*j,site+"   /   "+atoms.replace(",",", "),14,"#165162",True)
    svg.append("</svg>")
    return "".join(svg)
