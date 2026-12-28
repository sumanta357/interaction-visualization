"""2D interaction diagram with an MD heat overlay: ligand structure at the centre, residues around it."""

from __future__ import annotations

import math

from html import escape

import numpy as np

from analysis import AnalysisResult

BG = "#ffffff"
INK = "#14212b"
MUTED = "#64748b"
FONT = "Inter, ui-sans-serif, system-ui, -apple-system, 'Segoe UI', sans-serif"
TYPE_COLORS = {
    "Hydrophobic": "#008675",
    "Hydrogen bond": "#2563eb",
    "Water bridge": "#0ea5e9",
    "Pi-stacking": "#c96600",
    "Pi-cation": "#9333ea",
    "Salt bridge": "#dc2626",
    "Halogen bond": "#0d9488",
    "Metal complex": "#64748b",
}
WIDTH, HEIGHT = 1100, 760
LIG_W, LIG_H = 620, 440
CX, CY = WIDTH / 2, HEIGHT / 2
def percent(value):
    return f"{value*100:.1f}".removesuffix(".0")+"%"


def _curve(start, y, ax, ay, sign, obstacles):
    """Choose a cubic leader that avoids other highlighted atoms and ring centres."""
    t = np.linspace(0, 1, 85)[:, None]
    basis = np.hstack(((1-t)**3, 3*t*(1-t)**2, 3*t*t*(1-t), t**3))
    best = None
    for bend in (0, -35, 35, -70, 70, -115, 115):
        ctrl = [(start,y),(start+sign*65,y),(ax-sign*55,ay+bend),(ax,ay)]
        points = basis @ ctrl
        clearance = min((np.linalg.norm(points-pt,axis=1).min() for pt in obstacles),default=30)
        cost = abs(bend) + 15*max(0,19-clearance)
        if best is None or cost < best[0]:
            best = cost, ctrl, points
    _, ctrl, points = best
    return "M" + " C".join(["%g %g"%ctrl[0], " ".join("%g %g"%p for p in ctrl[1:])]), points


def _atom_labels(atom_xy, atom_heat, bonds, scale, routes, frames=None, counts=None):
    """Attach each occupancy to its exact atom, preferring space clear of bonds."""
    occupied = []
    leaders, labels = [], []
    points = np.array([np.linspace(atom_xy[a], atom_xy[b], 10)
                       for a, b in bonds if a in atom_xy and b in atom_xy]).reshape(-1, 2)
    points = np.vstack([points, *routes])
    font = 13 * scale
    for name, heat in atom_heat.items():
        x, y = atom_xy[name]
        w, h = max(36, font * (0.74 * max(len(name), 5) + .6)), 2.55 * font
        choices = []
        for radius in (32, 41, 52, 65, 80, 100, 125):
            for theta in np.arange(24) * math.pi / 12:
                cx, cy = x + radius * math.cos(theta), y + radius * math.sin(theta)
                if not (245 < cx < WIDTH - 245 and 160 < cy < HEIGHT - 160):
                    continue
                if any(abs(cx-u) < (w+ow)/2+3 and abs(cy-v) < (h+oh)/2+3
                       for u,v,ow,oh in occupied):
                    continue
                delta = np.abs(points - [cx,cy]) - [w/2,h/2]
                clearance = np.max(delta,axis=1).min(initial=15)
                choices.append((radius - 0.5 * clearance + 20 * max(0, 7-clearance),cx,cy))
            if choices and min(choices)[0] < radius:
                break
        _, cx, cy = min(choices, default=(0,x,y-32))
        occupied.append((cx,cy,w,h))
        leaders.append(f'<path d="M{x:.1f} {y:.1f} L{cx:.1f} {cy:.1f}" stroke="#07867c" stroke-width="1.4"/><circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="#07867c"/>')
        labels.append(f'<g class="ligand-contact" data-site="{escape(name)}" transform="translate({cx:.1f},{cy:.1f})" font-family="{FONT}" font-size="{font}" font-weight="700" text-anchor="middle"><title>{escape(name)} · {counts.get(name, 0) if counts else 0} of {frames or 0} frames</title><rect x="{-w/2}" y="{-h/2}" width="{w}" height="{h}" rx="5" fill="#effcf9" stroke="#07867c"/><text y="{-font*.12}" fill="#103748">{escape(name)}</text><text y="{font*.93}" fill="#006258">{percent(heat)}</text></g>')
    return "".join(leaders + labels)


def interaction_diagram(result: AnalysisResult, label_scale=1.0, show_atoms=True) -> str:
    if result.interactions.empty:
        raise ValueError("No PLIP interaction to draw")
    from openbabel import openbabel as ob
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D
    conv = ob.OBConversion()
    conv.SetInAndOutFormats("pdb", "mol")
    obmol = ob.OBMol()
    if not result.ligand_pdb or not conv.ReadString(obmol, result.ligand_pdb):
        raise ValueError("Could not read the ligand structure for the 2D diagram")
    obmol.DeleteHydrogens()
    atom_names = [a.GetResidue().GetAtomID(a).strip() if a.GetResidue() else "" for a in ob.OBMolAtomIter(obmol)]
    mol = Chem.MolFromMolBlock(conv.WriteString(obmol), removeHs=False)
    if mol is None:
        raise ValueError("Could not parse the ligand structure for the 2D diagram")
    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(LIG_W, LIG_H)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 2
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    inner = svg[svg.index("<svg"):]
    inner = inner[inner.index(">") + 1:inner.rindex("</svg>")]
    x0, y0 = (WIDTH - LIG_W) / 2, (HEIGHT - LIG_H) / 2
    atom_xy = {}
    for idx, name in enumerate(atom_names):
        if name and name not in atom_xy:
            point = drawer.GetDrawCoords(idx)
            atom_xy[name] = (x0 + point.x, y0 + point.y)
    frame_count = max(int(result.frames), 1)
    links = []
    groups = {}
    targets = {}
    seen = {}
    unmatched = []
    keys = ["residue", "type", "ligand_atom", "residue_atom"]
    for (res, kind, site, protein), rows in result.interactions.groupby(keys, sort=False):
        names = tuple(dict.fromkeys(a.strip() for a in site.split(",") if a.strip()))
        if not names or any(atom_names.count(a) != 1 for a in names):
            unmatched.append(site)
            continue
        key = names[0] if len(names)==1 else groups.setdefault(tuple(sorted(names,key=atom_names.index)), f"G{len(groups)+1}")
        xy = np.mean([atom_xy[a] for a in names], axis=0)
        targets[key] = tuple(xy)
        seen.setdefault(key,set()).update(rows.frame)
        links.append((xy, res, kind, key, protein, rows.frame.nunique()/frame_count, rows.distance_A.min(), rows.frame.nunique()))
    links.sort(key=lambda r:r[0][0])
    mid = (len(links)+1)//2
    pitch = 100 * max(label_scale,1)
    body = max(490, mid*pitch)
    offset = 90 + body/2 - CY
    footer = 90 + body
    height = footer + 66 + 24*len(groups) + (28 if unmatched else 0)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {height}" width="{WIDTH}" height="{height}" role="img" aria-label="Ligand contact map" font-family="{FONT}">',
             f'<rect width="{WIDTH}" height="{height}" fill="#ffffff"/>']
    def text(x,y,value,size=14,color=INK,weight=500,anchor="start"):
        parts.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{escape(str(value))}</text>')
    def rule(y):
        parts.append(f'<path d="M24 {y} H1076" stroke="#cad7dc"/>')
    text(24,36,result.ligand_label + "   /   Interaction map",23,INK,700)
    from trajectory import scope
    text(24,62,f"{scope(result)}   ·   {frame_count} analysed frame" + ("s" if frame_count!=1 else "") + "   ·   Minimum distance in Å   ·   Occupancy by frame",14,MUTED)
    rule(78)
    paths, markers, routes = [], [], []
    for side, subset in enumerate([links[:mid],links[mid:]]):
        subset.sort(key=lambda r:r[0][1])
        for i,(xy,res,kind,key,protein,heat,distance,seen_frames) in enumerate(subset):
            ax,ay = xy
            ay += offset
            y = 90 + body*(i+.5)/len(subset)
            left = WIDTH-212 if side else 24
            start = left if side else left+188
            color = TYPE_COLORS.get(kind,MUTED)
            sign = -1 if side else 1
            others = [(x,v+offset) for k,(x,v) in targets.items() if k!=key]
            path, route = _curve(start,y,ax,ay,sign,others)
            routes.append(route - [0,offset])
            dash = {"Hydrophobic":"3 5","Pi-stacking":"10 4","Pi-cation":"10 3 2 3","Water bridge":"2 3"}.get(kind,"none")
            paths.append(f'<path class="contact-link" data-target="{escape(key)}" d="{path}" fill="none" stroke="{color}" stroke-width="2.5" stroke-linecap="round" stroke-dasharray="{dash}"><title>{escape(res)} · {escape(protein)} → {escape(key)} · {escape(kind)} · {distance:.2f} Å · {heat:.1%} · {seen_frames} of {frame_count} frames</title></path>')
            markers.append(f'<circle cx="{ax}" cy="{ay}" r="{9 if key in groups.values() else 5}" stroke="{color}" stroke-width="2.4" fill="none"/>')
            parts.append(f'<rect x="{left}" y="{y-41}" width="188" height="82" rx="8" fill="#f5f8fa" stroke="#dae3e9"/><rect x="{start-2}" y="{y-30}" width="4" height="60" rx="2" fill="{color}"/>')
            text(left+10,y-19,res,min(16*label_scale,157/max(len(res),1)),INK,700)
            text(left+177,y-19,percent(heat),14,"#005f59",700,"end")
            text(left+10,y+2,kind,13,INK,600)
            text(left+177,y+2,f"{distance:.2f} Å",13,INK,600,"end")
            if show_atoms:
                detail = protein.replace(",", " ") + " → " + key
                text(left+10,y+24,detail,min(13*label_scale,253/max(len(detail),1)),"#345266",600)
            parts.append(f'<rect x="{left+9}" y="{y+35}" width="{170*heat}" height="3" fill="{color}"/>')
    parts.extend(paths)
    parts.append(f'<g transform="translate({x0},{y0+offset})">{inner}</g>')
    parts.extend(markers)
    if show_atoms and targets:
        bonds = [(atom_names[b.GetBeginAtomIdx()],atom_names[b.GetEndAtomIdx()]) for b in mol.GetBonds()]
        heat = {key:len(ids)/frame_count for key,ids in seen.items()}
        counts = {key:len(ids) for key,ids in seen.items()}
        parts.append(f'<g transform="translate(0,{offset})">' + _atom_labels({**atom_xy,**targets},heat,bonds,label_scale,routes,frame_count,counts) + '</g>')
    rule(footer)
    text(24,footer+25,"Contact bars show pair occupancy. Ligand labels count frames with any contact at that site.",14,INK,600)
    text(24,footer+47,"Protein atoms → ligand site    ·    Circles mark contact positions    ·    PLIP 3.0.2",13,MUTED)
    for i,(members,code) in enumerate(groups.items()):
        text(24,footer+70+i*24,f"{code}   Group centre   /   " + ", ".join(members),14,"#006b64",600)
    if unmatched:
        text(24,height-10,f"{len(unmatched)} contact(s) without a unique atom match omitted. See interaction table.",13,"#ad4312")
    parts.append("</svg>")
    return "".join(parts)
