"""Home page: an editorial intro, the four views and a short guide."""
import streamlit as st

from base64 import b64encode
from pathlib import Path

# Figures drawn from the bundled 1EVE demo (see assets/).
def _figure(name):
    return b64encode((Path(__file__).parent / "assets" / name).read_bytes()).decode()


FIGURE = _figure("1eve-pocket.png")       # PyMOL ray-trace of frame 0
DIAGRAM = _figure("fig-2d-diagram.png")   # 2D contact map
PRINT = _figure("fig-publication.png")    # print layout from the 3D view
HEATMAP = _figure("fig-heatmap.png")      # contact history
TIMELINE = _figure("fig-timeline.png")    # counts and shortest distance

STYLE = """<style>
.ca-sheet{position:relative;isolation:isolate;overflow:hidden;color:#211c16;font-family:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,"Times New Roman",serif;border:1px solid rgba(33,28,22,.2);border-radius:10px;background:#f6f0e3;box-shadow:inset 0 1px 0 rgba(255,255,255,.65),0 22px 44px -34px rgba(50,36,16,.55)}
.ca-sheet::before{content:"";position:absolute;inset:0;z-index:-1;pointer-events:none;background:repeating-linear-gradient(180deg,transparent 0 31px,rgba(33,28,22,.045) 31px 32px)}
.ca-hero{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1.05fr);gap:44px;align-items:center;padding:56px 54px 54px}
.ca-kicker{margin:0 0 22px;display:flex;align-items:center;gap:12px;font:600 .72rem/1 ui-monospace,"SF Mono",Menlo,Consolas,monospace;letter-spacing:.17em;text-transform:uppercase;color:#7a6d5a}
.ca-kicker::before{content:"";width:34px;height:1px;background:#b0492a}
.ca-hero h1{margin:0 0 20px;font-size:clamp(2.3rem,3.9vw,3.6rem);line-height:1.02;letter-spacing:-.025em;font-weight:600;color:#1d1914;text-wrap:balance}
.ca-hero h1 em{font-style:italic;font-weight:500;color:#b0492a}
.ca-lede{margin:0;max-width:46ch;font-size:1.08rem;line-height:1.62;color:#4d4538}
.ca-tools{margin:26px 0 0;font:500 .77rem/1.8 ui-monospace,"SF Mono",Menlo,Consolas,monospace;letter-spacing:.03em;color:#7a6d5a}
.ca-tools b{font-weight:500;color:#b0492a}
.ca-art{margin:0;display:flex;flex-direction:column;gap:14px}
.ca-art img{display:block;width:100%;height:auto;margin:0}
.ca-art figcaption{font:italic 400 .82rem/1.45 "Iowan Old Style",Palatino,Georgia,serif;color:#7a6d5a}
.ca-legend{list-style:none;display:flex;flex-wrap:wrap;gap:8px 18px;margin:0;padding:12px 0 0;border-top:1px solid rgba(33,28,22,.14);font:500 .72rem/1.4 ui-monospace,"SF Mono",Menlo,Consolas,monospace;letter-spacing:.04em;color:#5e5445}
.ca-legend i{display:inline-block;width:9px;height:9px;border-radius:50%;margin-right:7px}
.st-key-home-cta{margin:22px 4px 4px}
.st-key-home-cta button{font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace!important;font-size:.8rem!important;font-weight:600!important;letter-spacing:.09em;text-transform:uppercase;border-radius:4px!important;padding:.72rem 1.5rem!important;background:#1f1b16!important;color:#f6f0e3!important;border:1px solid #1f1b16!important;box-shadow:none!important}
.st-key-home-cta button:hover{background:#b0492a!important;border-color:#b0492a!important;color:#fff!important}
.st-key-home-cta [data-testid="stCaptionContainer"] p{opacity:.68}
.ca-sec{--rule:rgba(128,128,128,.3);display:grid;grid-template-columns:minmax(0,.42fr) minmax(0,1fr);gap:14px 48px;padding:30px 4px 0;margin-top:36px;border-top:1px solid var(--rule);font-family:Inter,ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif}
.ca-eyebrow{margin:0 0 12px;font:600 .69rem/1 ui-monospace,"SF Mono",Menlo,Consolas,monospace;letter-spacing:.17em;text-transform:uppercase;opacity:.55}
.ca-sec h2{margin:0;font-family:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,serif;font-weight:500;font-size:clamp(1.5rem,2.2vw,2rem);line-height:1.12;letter-spacing:-.02em}
.ca-list{list-style:none;margin:0;padding:0}
.ca-row{display:grid;grid-template-columns:42px minmax(0,1fr);gap:6px;padding:16px 0;border-top:1px solid var(--rule)}
.ca-row:first-child{border-top:0;padding-top:2px}
.ca-n{font:500 .76rem/2.1 ui-monospace,"SF Mono",Menlo,Consolas,monospace;opacity:.5}
.ca-row b{display:block;font-size:1rem;font-weight:650;letter-spacing:-.01em;margin-bottom:4px}
.ca-row p{margin:0;font-size:.9rem;line-height:1.6;opacity:.72}
.ca-row em{font-style:normal;font-weight:600;opacity:.95}
.ca-note{grid-column:2;padding:12px 0 2px 16px;border-left:2px solid #b0492a;font-size:.88rem;line-height:1.55;opacity:.8}
.ca-note b{font-weight:650}
.ca-gallery{--rule:rgba(128,128,128,.3);padding:30px 4px 0;margin-top:36px;border-top:1px solid var(--rule);font-family:Inter,ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif}
.ca-gallery-head{display:grid;grid-template-columns:minmax(0,.42fr) minmax(0,1fr);gap:12px 48px;align-items:baseline;margin-bottom:24px}
.ca-gallery-head h2{margin:0;font-family:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,serif;font-weight:500;font-size:clamp(1.5rem,2.2vw,2rem);line-height:1.12;letter-spacing:-.02em}
.ca-gallery-head p{margin:0;font-size:.9rem;line-height:1.6;opacity:.72}
.ca-plates{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:30px}
.ca-plate{margin:0;min-width:0}
.ca-plate.wide{grid-column:1/-1}
.ca-plate img{display:block;width:100%;height:auto;border:1px solid var(--rule);border-radius:4px;background:#fff}
.ca-plate figcaption{margin-top:11px;font:italic 400 .88rem/1.55 "Iowan Old Style",Palatino,Georgia,serif;opacity:.8}
.ca-plate figcaption b{font:600 .68rem/1 ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-style:normal;letter-spacing:.14em;text-transform:uppercase;opacity:.72;margin-right:12px;white-space:nowrap}
@media (max-width:900px){.ca-hero{grid-template-columns:1fr;gap:30px;padding:40px 30px 38px}.ca-art{order:2}.ca-sec,.ca-gallery-head{grid-template-columns:1fr;gap:18px}.ca-note{grid-column:1}.ca-plates{grid-template-columns:1fr}}
@media (max-width:560px){.ca-hero{padding:28px 20px 28px;gap:24px}.ca-hero h1{font-size:2.05rem}.ca-lede{font-size:1rem}.ca-tools{margin-top:18px}.st-key-home-cta{margin:16px 0 2px}.st-key-home-cta button{width:100%}}
</style>"""

HERO = f"""<div class="ca-sheet">
<section class="ca-hero">
<div class="ca-copy">
<p class="ca-kicker">PLIP 3.0.2 · Contact explorer</p>
<h1>See how a ligand <em>holds</em> its protein.</h1>
<p class="ca-lede">Upload one protein structure (PDB) for a single frame, or a GROMACS topology (TPR) and trajectory (XTC) for many frames. PLIP finds the contacts, and every result is a percentage of frames.</p>
<p class="ca-tools">2D map <b>·</b> 3D pocket <b>·</b> Heatmap <b>·</b> Timeline <b>·</b> PyMOL</p>
</div>
<figure class="ca-art">
<img src="data:image/png;base64,{FIGURE}" alt="Ray-traced 3D view of donepezil in the acetylcholinesterase pocket (1EVE). Orange sticks are the ligand, grey sticks are the pocket, and dashed lines are PLIP contacts.">
<figcaption>Fig. 1 — The 1EVE pocket in 3D, ray-traced from frame 0. Orange sticks are the ligand, grey sticks are the pocket. Dashed lines are PLIP contacts. The 3D pocket view in the app draws your own run.</figcaption>
<ul class="ca-legend">
<li><i style="background:#008368"></i>Hydrophobic</li>
<li><i style="background:#135de0"></i>Hydrogen bond</li>
<li><i style="background:#cb5205"></i>Pi-stacking</li>
<li><i style="background:#853ec7"></i>Pi-cation</li>
</ul>
</figure>
</section>
</div>"""

GALLERY = f"""<section class="ca-gallery">
<div class="ca-gallery-head"><div><p class="ca-eyebrow">Figure album</p><h2>One 1EVE run, four more figures.</h2></div>
<p>All four plates are real output from the bundled 1EVE demo: E20 (donepezil) in acetylcholinesterase, 12 frames. Occupancy is the share of frames with a contact, shown in percent.</p></div>
<div class="ca-plates">
<figure class="ca-plate wide">
<img src="data:image/png;base64,{DIAGRAM}" alt="2D contact map of PHE 330 (A) on the 1EVE demo: residue cards show PLIP type, distance and occupancy in percent around the ligand.">
<figcaption><b>Fig. 2</b>2D contact map. Each card gives a residue, a PLIP type, the distance in Å and the share of frames with that contact, in percent. Circles mark the contact sites. This view is filtered to PHE 330 (A).</figcaption>
</figure>
<figure class="ca-plate wide">
<img src="data:image/png;base64,{PRINT}" alt="Publication figure of the 1EVE pocket: frame 0 with PLIP contacts, callouts, distances and occupancy in percent.">
<figcaption><b>Fig. 3</b>Publication figure. The print layout from the 3D pocket view. Frame 0 of the demo with PLIP callouts, distances in Å and occupancy in percent.</figcaption>
</figure>
<figure class="ca-plate">
<img src="data:image/png;base64,{HEATMAP}" alt="Contact history heatmap of the 1EVE demo: one row per residue over frames 0 to 11, with occupancy in percent.">
<figcaption><b>Fig. 4</b>Contact history. One row per residue, one column per frame. Colour shows the contact count in a frame. The percent is the occupancy over all 12 frames.</figcaption>
</figure>
<figure class="ca-plate">
<img src="data:image/png;base64,{TIMELINE}" alt="Timeline of the 1EVE demo: stacked bars of contact counts by type for each frame and the shortest distance line.">
<figcaption><b>Fig. 5</b>Timeline. Stacked bars count contacts by type in each frame. The orange line is the shortest distance in Å.</figcaption>
</figure>
</div>
</section>"""

FEATURES = """<section class="ca-sec">
<div><p class="ca-eyebrow">One run, four views</p><h2>Look at the same contacts four ways.</h2></div>
<ol class="ca-list">
<li class="ca-row"><span class="ca-n">01</span><div><b>2D contact map</b><p>Residues, ligand sites, PLIP distances and occupancy in percent in one view. Hover a contact to see the frames.</p></div></li>
<li class="ca-row"><span class="ca-n">02</span><div><b>3D pocket</b><p>Rotate the binding site, change the protein style, and download a PyMOL scene.</p></div></li>
<li class="ca-row"><span class="ca-n">03</span><div><b>Heatmap and timeline</b><p>See which contacts stay, when they appear, and how the distance changes.</p></div></li>
<li class="ca-row"><span class="ca-n">04</span><div><b>Ready exports</b><p>SVG, PNG, PDF, CSV and JSON. The bundled 1EVE demo opens with no upload.</p></div></li>
</ol>
</section>"""

GUIDE = """<section class="ca-sec">
<div><p class="ca-eyebrow">How to use it</p><h2>Four steps from file to figure.</h2></div>
<ol class="ca-list">
<li class="ca-row"><span class="ca-n">01</span><div><b>Open the explorer</b><p>Click <em>Open the contact explorer</em>. The 1EVE demo loads by itself, so you can look around at once.</p></div></li>
<li class="ca-row"><span class="ca-n">02</span><div><b>Add your files</b><p>For your own system, open the sidebar and upload one protein structure (PDB), or a GROMACS topology (TPR) and trajectory (XTC) for many frames. Pick the ligand residue.</p></div></li>
<li class="ca-row"><span class="ca-n">03</span><div><b>Analyse and explore</b><p>Choose the frames and click <em>Analyse</em>. Every contact shows the share of frames it stays, in percent. Switch between the 2D map, heatmap, 3D pocket and timeline. Filter by type, residue, occupancy or distance.</p></div></li>
<li class="ca-row"><span class="ca-n">04</span><div><b>Save your results</b><p>Download the figure as SVG, PNG or PDF. Save tables as CSV, the full run as JSON, or the 3D pocket as a PyMOL scene.</p></div></li>
</ol>
<p class="ca-note"><b>No account needed.</b> Your files stay in a temporary folder and are removed after the run. Use the <em>← Home</em> button in the sidebar to come back to this page.</p>
</section>"""


def render():
    st.html(STYLE)
    st.html(HERO)
    with st.container(key="home-cta"):
        if st.button("Open the contact explorer  →", key="open_tool", type="primary"):
            st.session_state.page = "explorer"
            st.rerun()
        st.caption("No account needed. The bundled 1EVE demo opens on first load.")
    st.html(GALLERY)
    st.html(FEATURES)
    st.html(GUIDE)
