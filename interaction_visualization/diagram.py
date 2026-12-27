"""2D interaction diagram with an MD heat overlay: ligand structure at the centre, residues around it."""

from __future__ import annotations

import math
from collections import Counter
from html import escape

import numpy as np

from analysis import AnalysisResult, _res_label

BG = "#ffffff"
INK = "#14212b"
MUTED = "#64748b"
FONT = "Inter, ui-sans-serif, system-ui, -apple-system, 'Segoe UI', sans-serif"
TYPE_COLORS = {
    "Hydrophobic": "#16a34a",
    "Hydrogen bond": "#2563eb",
    "Water bridge": "#0ea5e9",
    "Pi-stacking": "#d97706",
    "Pi-cation": "#9333ea",
    "Salt bridge": "#dc2626",
    "Halogen bond": "#0d9488",
    "Metal complex": "#64748b",
}
HEAT_STOPS = [(0.0, "#fef9c3"), (0.3, "#fde047"), (0.55, "#fb923c"), (0.8, "#dc4a0f"), (1.0, "#8f1d1c")]
WIDTH, HEIGHT = 1000, 760
LIG_W, LIG_H = 560, 420
CX, CY = WIDTH / 2, HEIGHT / 2
RX, RY = 450.0, 312.0


def interaction_diagram(result: AnalysisResult, label_scale=1.0) -> str:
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
    atom_frames = {}
    for _, row in result.interactions.iterrows():
        for name in str(row["ligand_atom"]).split(","):
            name = name.strip()
            if name in atom_xy:
                atom_frames.setdefault(name, set()).add(int(row["frame"]))
    groups = []
    for residue, group in result.interactions.groupby("residue", sort=False):
        types = Counter(group["type"])
        dominant = types.most_common(1)[0][0]
        names = {name.strip() for value in group["ligand_atom"] for name in str(value).split(",") if name.strip()}
        points = [atom_xy[name] for name in names if name in atom_xy]
        anchor = (float(np.mean([p[0] for p in points])), float(np.mean([p[1] for p in points]))) if points else (CX, CY)
        first = group.iloc[0]
        groups.append({"restype": str(first["residue_restype"]).strip(), "resnr": int(first["residue_resnr"]), "chain": str(first["residue_chain"]).strip(), "types": list(types), "color": TYPE_COLORS.get(dominant, MUTED), "seen": int(group["frame"].nunique()), "min_dist": float(group["distance_A"].min()), "anchor": anchor})
    n = len(groups)
    groups.sort(key=lambda g: math.atan2(g["anchor"][1] - CY, g["anchor"][0] - CX))
    start = math.atan2(groups[0]["anchor"][1] - CY, groups[0]["anchor"][0] - CX)
    for i, group in enumerate(groups):
        group["theta"] = start + i * 2 * math.pi / n
    diffs = [math.atan2(g["anchor"][1] - CY, g["anchor"][0] - CX) - g["theta"] for g in groups]
    shift = math.atan2(sum(math.sin(d) for d in diffs), sum(math.cos(d) for d in diffs))
    for group in groups:
        group["theta"] += shift
        group["heat"] = group["seen"] / frame_count
    r_badge = float(np.clip(400 / n, 15, 33))
    font1 = float(np.clip(r_badge * 0.38, 7.5, 12.5))
    font2 = float(np.clip(r_badge * 0.30, 6.5, 10.0))
    font1 *= label_scale
    font2 *= label_scale
    stops = "".join(f'<stop offset="{t * 100:.0f}%" stop-color="{c}"/>' for t, c in HEAT_STOPS)
    atom_heat = {name: len(frames) / frame_count for name, frames in atom_frames.items()}
    grid = sorted(atom_heat.items(), key=lambda item: (-item[1], item[0]))
    cols, chip_w, chip_h, gap, strip_y = 7, 128, 24, 8, 754
    rows = max(1, math.ceil(len(grid) / cols))
    total_h = strip_y + rows * (chip_h + 6) + 6
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {total_h}" width="{WIDTH}" height="{total_h}" role="img" aria-label="2D ligand interaction diagram with heat overlay">', "<defs>", f'<linearGradient id="heatScale" x1="0" y1="0" x2="1" y2="0">{stops}</linearGradient>', "</defs>", f'<rect width="{WIDTH}" height="{total_h}" rx="18" fill="{BG}"/>']
    parts.append(f'<g transform="translate({x0:.1f},{y0:.1f})">{inner}</g>')
    parts.append(f'<text x="30" y="21" font-family="{FONT}" font-size="10.5" font-weight="700" fill="{MUTED}">Contact heat · share of frames</text><rect x="30" y="28" width="210" height="8" rx="4" fill="url(#heatScale)"/>')
    for tick in (0, 25, 50, 75, 100):
        tx = 30 + 210 * tick / 100
        parts.append(f'<rect x="{tx - 0.5:.1f}" y="36" width="1" height="5" fill="{MUTED}"/><text x="{tx:.1f}" y="53" text-anchor="{"start" if tick == 0 else "end" if tick == 100 else "middle"}" font-family="{FONT}" font-size="9" font-weight="600" fill="{MUTED}">{tick}%</text>')
    for group in groups:
        bx = CX + RX * math.cos(group["theta"])
        by = CY + RY * math.sin(group["theta"])
        ax, ay = group["anchor"]
        dx, dy = ax - bx, ay - by
        length = math.hypot(dx, dy) or 1.0
        sx = bx + dx / length * (r_badge + 8)
        sy = by + dy / length * (r_badge + 8)
        color = group["color"]
        heat = group["heat"]
        parts.append(f'<line x1="{sx:.1f}" y1="{sy:.1f}" x2="{ax:.1f}" y2="{ay:.1f}" stroke="{color}" stroke-width="{1.6 + 1.8 * heat:.1f}" stroke-linecap="round" opacity="{0.45 + 0.55 * heat:.2f}" stroke-dasharray="1.5 5.5"/>')
        parts.append(f'<circle cx="{ax:.1f}" cy="{ay:.1f}" r="3.2" fill="{color}"/>')
        chain = group["chain"]
        badge_text = f'{group["restype"]} {group["resnr"]}{chain if len(chain) == 1 else ""}'
        percent = f'{heat * 100:.0f}%'
        label = _res_label(group["restype"], group["resnr"], chain)
        title = f'{label} · {", ".join(group["types"])}\nLowest {group["min_dist"]:.2f} Å · {group["seen"]}/{frame_count} frames ({percent})'
        fill = _heat(heat)
        text_color = _text_on(fill)
        parts.append("<g>")
        parts.append(f"<title>{escape(title)}</title>")
        for ring in range(1 + min(2, int(heat * 3))):
            rr = r_badge + 8 + 6.5 * ring
            parts.append(f'<circle class="heat-ring" cx="{bx:.1f}" cy="{by:.1f}" r="{rr:.1f}" fill="none" stroke="{fill}" stroke-width="{3.0 - 0.7 * ring - 0.6 * (1 - heat):.1f}" opacity="{max(0.25, 0.9 - 0.25 * ring - 0.35 * (1 - heat)):.2f}"/>')
        parts.append(f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="{r_badge + 3.5:.1f}" fill="none" stroke="{color}" stroke-width="3.2" stroke-dasharray="4 4"/>')
        parts.append(f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="{r_badge:.1f}" fill="{fill}" stroke="{color}" stroke-width="2.4"/>')
        parts.append(f'<text x="{bx:.1f}" y="{by - 3:.1f}" text-anchor="middle" font-family="{FONT}" font-size="{font1:.1f}" font-weight="700" fill="{text_color}">{escape(badge_text)}</text>')
        parts.append(f'<text x="{bx:.1f}" y="{by + font2 + 3:.1f}" text-anchor="middle" font-family="{FONT}" font-size="{font2:.1f}" font-weight="700" fill="{text_color}">{percent}</text>')
        parts.append("</g>")
    parts.append(f'<text x="30" y="{strip_y - 12}" font-family="{FONT}" font-size="10.5" font-weight="700" fill="{MUTED}">Ligand atom heat · share of frames</text>')
    for i, (name, heat) in enumerate(grid):
        cx0 = 30 + (i % cols) * (chip_w + gap)
        cy0 = strip_y + (i // cols) * (chip_h + 6)
        fill = _heat(heat)
        text_color = _text_on(fill)
        parts.append(f'<g class="heat-label"><rect x="{cx0:.1f}" y="{cy0:.1f}" width="{chip_w}" height="{chip_h}" rx="7" fill="{fill}" stroke="#d6d1c4" stroke-width="1"/><text x="{cx0 + 9:.1f}" y="{cy0 + 16:.1f}" font-family="{FONT}" font-size="10.5" font-weight="750" fill="{text_color}">{escape(name)}</text><text x="{cx0 + chip_w - 9:.1f}" y="{cy0 + 16:.1f}" text-anchor="end" font-family="{FONT}" font-size="10.5" font-weight="750" fill="{text_color}">{heat * 100:.0f}%</text></g>')
    parts.append("</svg>")
    return "".join(parts)


def _heat(value: float) -> str:
    value = min(max(value, 0.0), 1.0)
    for (t0, c0), (t1, c1) in zip(HEAT_STOPS, HEAT_STOPS[1:]):
        if value <= t1:
            f = (value - t0) / (t1 - t0)
            a = (int(c0[i:i + 2], 16) for i in (1, 3, 5))
            b = (int(c1[i:i + 2], 16) for i in (1, 3, 5))
            return "#%02x%02x%02x" % tuple(round(x + (y - x) * f) for x, y in zip(a, b))
    return HEAT_STOPS[-1][1]


def _text_on(color: str) -> str:
    r, g, b = (int(color[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return "#ffffff" if 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.5 else INK
