"""Interactive contact explorer."""
if __name__ == "__main__":
    from dataclasses import replace
    from pathlib import Path
    from tempfile import gettempdir

    import pandas as pd
    import streamlit as st

    from analysis import (AnalysisResult, CUTOFF_A, contact_lifetime, inspect_trajectory,
                          save_result)
    from diagram import TYPE_COLORS, interaction_diagram
    from session import demo_trajectory, filter_contacts, fingerprint, inputs, run
    import home, views, trajectory as graphs

    DEMO = Path(__file__).resolve().parent / "demo" / "1EVE_donepezil.pdb"
    DEMO_TRAJ = Path(gettempdir()) / "1EVE_donepezil_12frames.pdb"
    st.set_page_config(page_title="Contact atlas · PLIP", page_icon="◎", layout="wide",
                       initial_sidebar_state="auto")

    SUMMARY_COLUMNS = ["Residue", "Ligand atom / group", "PLIP type(s)", "Lowest distance (Å)", "Occupancy (%)",
                       "Longest run (frames)", "Separate runs", "First frame", "Last frame"]

    def _summary(result: AnalysisResult) -> pd.DataFrame:
        if result.interactions.empty:
            return pd.DataFrame(columns=SUMMARY_COLUMNS)
        grouped = result.interactions.groupby(["residue", "ligand_atom"], as_index=False).agg(
            min_distance_A=("distance_A", "min"),
            frames_seen=("frame", "nunique"),
            types=("type", lambda values: ", ".join(dict.fromkeys(values))),
        )
        grouped["Occupancy (%)"] = (grouped["frames_seen"] / result.frames * 100).round(1)
        lifetime = contact_lifetime(result.interactions, result.frame_ids)
        grouped = grouped.merge(lifetime, on=["residue", "ligand_atom"], how="left")
        grouped = grouped.sort_values(["min_distance_A", "residue", "ligand_atom"])
        return grouped.rename(columns={
            "residue": "Residue", "ligand_atom": "Ligand atom / group", "types": "PLIP type(s)",
            "min_distance_A": "Lowest distance (Å)", "longest_run": "Longest run (frames)",
            "runs": "Separate runs", "first_frame": "First frame", "last_frame": "Last frame",
        })[SUMMARY_COLUMNS]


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




    st.html("""<style>
    .block-container{padding-top:3.4rem;max-width:1360px}
    [data-testid=stSidebarUserContent]{padding-top:2rem}
    h1,h2,h3{font-family:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,serif!important;letter-spacing:-.02em}
    h1{font-size:2.5rem;line-height:1.08}
    [data-testid=stMetricValue]{font-family:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,serif;font-variant-numeric:tabular-nums;font-weight:600}
    [data-testid=stMetric]{border-left:2px solid #b0492a;padding-left:14px}
    [data-testid=stMetricLabel] p{font-size:.9rem}
    [data-testid=stSidebar] h2{font-size:1.24rem}
    .stButton button,.stDownloadButton button{border-radius:6px}
    </style>""")
    state = st.session_state
    if state.get("page", "home") == "home":
        home.render()
        st.stop()

    with st.sidebar:
        if st.button("← Home", key="go_home", width="stretch"):
            state.page = "home"
            st.rerun()
        st.divider()
        st.header("Input files")
        topology = st.file_uploader("Topology", type=["tpr","gro","pdb","psf","pqr"], key="top", max_upload_size=190)
        trajectory = st.file_uploader("Trajectory · optional", type=["xtc","trr","dcd","pdb","gro"], key="traj", max_upload_size=190)
        st.caption("190 MiB per file. A split ligand is made whole automatically.")
        dark = st.toggle("Dark canvas", value=False)
        st.divider()

    st.title("Ligand interaction map")
    demo = topology is None and trajectory is None
    if demo:
        st.caption("1EVE demo  /  Acetylcholinesterase + donepezil  ·  12 illustrative frames in three poses · No physical time scale.")
    elif not topology:
        st.warning("Add the topology that matches this trajectory.")
        st.stop()
    else:
        st.text("  /  ".join(f.name for f in (topology, trajectory) if f is not None))


    def source():
        from contextlib import nullcontext
        return nullcontext((str(DEMO), str(demo_trajectory(DEMO, DEMO_TRAJ)))) if demo else inputs((topology, trajectory))


    try:
        key = "demo" if demo else (fingerprint(topology), fingerprint(trajectory))
        if key != state.get("source"):
            for name in ("result", "settings", "info", "types", "residues", "occupancy", "distance", "ligand", "start", "end", "stride", "stride_unit", "stride_ps", "limit"):
                state.pop(name, None)
            state.source = key
        if "info" not in state:
            with source() as paths:
                state.info = inspect_trajectory(*paths)
    except Exception as exc:
        st.error(f"Could not load input. {exc}")
        st.stop()

    info = state.info
    if not info.ligands:
        st.warning("No ligand found. Check the topology for a non-protein, non-water residue.")
        st.stop()
    with st.sidebar:
        st.header("Analysis")
        ligand = st.selectbox("Ligand", info.ligands, key="ligand",
            format_func=lambda c: f"{c.label} · {c.chain} · {c.heavy_atoms} heavy atoms")
        last = info.n_frames - 1
        st.caption(f"{info.n_atoms:,} atoms · {info.n_frames:,} frame{'' if info.n_frames==1 else 's'}")
        start, end, stride, limit = 0, last, 1, 1
        if last:
            a, b = st.columns(2)
            start = a.number_input("First frame", 0, last, 0, key="start")
            end = b.number_input("Last frame", start, last, last, key="end")
            step_unit = st.selectbox("Step unit", ["Frames", "Time (ps)"] if info.dt_ps else ["Frames"],
                                     key="stride_unit", label_visibility="collapsed")
            if info.dt_ps and step_unit == "Time (ps)":
                step_ps = st.number_input("Stride (ps)", float(info.dt_ps), float(last * info.dt_ps),
                                          float(info.dt_ps), float(info.dt_ps), key="stride_ps", format="%.3f")
                stride = max(1, int(round(step_ps / info.dt_ps)))
                st.caption(f"= {stride} frame step")
            else:
                stride = st.number_input("Stride", 1, last + 1, 1, key="stride")
            cap = min(500, (end-start)//stride + 1)
            limit = st.number_input("Frame limit", 1, cap, min(cap,20), key="limit")
        clicked = st.button(f"Analyse {limit} frame" + ("s" if limit != 1 else ""),type="primary",width="stretch",key="analyse")
        st.caption("For the full interface theme, open Settings → Theme in the app menu.")
    params = dict(ligand_index=ligand.index, start=start, stride=stride, max_frames=limit)
    stale = "result" in state and not getattr(state.result, "frame_times", ())
    if stale or state.get("settings") != params:
        state.pop("result",None)
    @st.cache_data(show_spinner="Loading the 1EVE demo…", max_entries=1)
    def demo_analysis(options, schema_version):
        """Cache the demo with its PLIP contact coordinates."""
        # Cached calls must never mutate a Streamlit element from the caller.
        return run((str(DEMO), str(demo_trajectory(DEMO, DEMO_TRAJ))), options, lambda done, seconds: None)

    if clicked or (demo and "result" not in state):
        state.pop("result",None)
        bar = None if demo else st.progress(0)
        def update(done, seconds):
            bar.progress(done / limit, text=f"Analysing frame {min(done+1, limit)} of {limit} · {seconds:.1f} s elapsed")
        try:
            with source() as paths:
                state.result = demo_analysis(params, "demo-frames-v3") if demo else run(paths, params, update)
            state.settings = params
            for k in ("types","residues","occupancy","distance","single_frame","frame_window","one_frame","pocket_slice"):
                state.pop(k,None)
        except Exception as exc:
            st.error(f"Analysis failed. {exc}")
            st.stop()
        finally:
            if bar is not None:
                bar.empty()
    if "result" not in state:
        st.info("The 3D view now needs contact coordinates. Click Analyse again to refresh your results."
                if stale else "Select a ligand and click Analyse in the sidebar.")
        st.stop()

    raw = state.result
    window = graphs.selector(raw)
    df = raw.interactions
    if not df.empty:
        with st.expander("Filter contacts"):
            a,b = st.columns(2)
            types = a.multiselect("Interaction type", sorted(df.type.unique()),key="types")
            residues = b.multiselect("Residue", sorted(df.residue.unique()),key="residues")
            minimum = a.selectbox("Minimum pair occupancy (%)",[None]+list(range(10,101,10)),key="occupancy",
                format_func=lambda v: "All" if v is None else f"≥ {v}%")
            maximum = b.number_input("Maximum distance (Å)",0.0,value=float(df.distance_A.max()),step=.1,format="%.3f",key="distance")
            st.caption("Occupancy counts distinct frames with that contact after the type, residue and distance filters. Shows contacts at or above the minimum.")
            df = filter_contacts(window.interactions,window.frames,types,residues,maximum,minimum)
    result = replace(window,interactions=df)
    for col,(title,value) in zip(st.columns(4),[
            ("Frames",window.frames),("Contacting residues",df.residue.nunique()),
            ("Interactions",len(df)),("Shortest distance",f"{df.distance_A.min():.2f} Å" if len(df) else "—")]):
        col.metric(title,value)
    mode = st.segmented_control("View",["Diagram","Heatmap","3D pocket","Timeline"],default="Diagram",label_visibility="collapsed") or "Diagram"
    if mode == "3D pocket":
        if window.frame_ids[0] != raw.frame_ids[0]:
            # The full analysis only retains one structure. Never overlay later
            # interaction coordinates on an earlier snapshot.
            anchor = window.frame_ids[0]
            if state.get("pocket_slice", (None,))[0] != anchor:
                with st.spinner(f"Loading structure for frame {anchor}…"), source() as paths:
                    try:
                        snap = run(paths,dict(params,start=anchor,max_frames=1),lambda *_:None)
                    except Exception as exc:
                        st.error(f"Could not load the selected structure. {exc}")
                        st.stop()
                state.pocket_slice = (anchor,snap)
            snap = state.pocket_slice[1]
            first = df[df.frame==anchor]
            cols = ["type","residue","residue_atom","ligand_atom","distance_A"]
            keep = pd.MultiIndex.from_frame(snap.interactions[cols]).isin(pd.MultiIndex.from_frame(first[cols]))
            pocket = replace(snap,interactions=snap.interactions[keep])
        else:
            pocket = result
        views.structure(pocket, result)
    elif mode == "Timeline":
        graphs.plot(result,mode)
    elif df.empty:
        st.info("No matching interactions. Clear the filters or choose different frames.")
    elif mode == "Heatmap":
        graphs.plot(result,mode)
    else:
        with st.container(border=True):
            a,b = st.columns([3,1])
            a.subheader(f"{raw.ligand_label} · {ligand.chain} · {graphs.scope(result)}")
            a.caption("Each line connects a residue atom or group to a ligand site. G labels mark group centres. Drag to pan.")
            scale = b.slider("Label size (%)",80,125,100,5)
            labels = st.toggle("Show atom labels and site occupancy", value=True)

            st.html(" &nbsp; &nbsp; ".join(f'<span style="color:{color}">●</span> {name}' for name,color in TYPE_COLORS.items() if name in set(df.type)))
            try:
                svg = interaction_diagram(result,scale / 100,labels)
                if dark:
                    svg = svg.replace('fill="#ffffff"','fill="#142739"').replace("#64748b","#acc3ce").replace("#000000","#eaf5f8").replace('fill="#14212b"','fill="#edf7fa"').replace("#f5f8fa","#213b4a").replace("#345266","#d0e4ec").replace("#005f59","#8ce2d5").replace("#006b64","#8ce2d5")
                views.viewport(svg)
            except Exception as exc:
                st.warning(f"Diagram unavailable. {exc}")
            else:
                fmt = st.radio("Image format",["SVG","PNG","PDF"],horizontal=True)
                data = svg.encode()
                if fmt != "SVG":
                    try:
                        import cairosvg
                        data = (cairosvg.svg2png(bytestring=data,scale=3) if fmt=="PNG" else cairosvg.svg2pdf(bytestring=data))
                    except Exception:
                        st.warning(f"{fmt} export needs the Cairo library. Use SVG, or install Cairo.")
                        data = None
                if data is not None:
                    st.download_button(f"Download {fmt}",data,"contacts."+fmt.lower(),{"PNG":"image/png","SVG":"image/svg+xml","PDF":"application/pdf"}[fmt])

    st.subheader("Interaction data")
    table = st.radio("Table",["Contact summary","Interactions","Nearby residues"],horizontal=True,label_visibility="collapsed")
    if table=="Nearby residues":
        st.caption(f"All residues within {CUTOFF_A:g} Å in the selected window, before filtering.")
        rows = _residue_table(window)
    elif table=="Contact summary":
        rows = _summary(result)
    else:
        rows = _all_interactions(result)
    search = st.text_input("Search rows",placeholder="Residue, atom, interaction…")
    if search:
        rows = rows[rows.astype(str).apply(lambda col:col.str.contains(search,case=False,regex=False)).any(axis=1)]
    st.dataframe(rows,hide_index=True,width="stretch")
    d1, d2 = st.columns(2)
    d1.download_button("Download table CSV",rows.to_csv(index=False),table.lower().replace(" ","_")+".csv","text/csv")
    d2.download_button("Save full analysis (JSON)",save_result(raw, info, params),"contact_result.json","application/json")
    st.caption(f"PLIP 3.0.2 · {CUTOFF_A:g} Å binding-site cutoff · Water bridges report ligand–water distance.")
