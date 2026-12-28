"""Sample-aware plots. A row of the clock exists even for a contact-free frame."""
from dataclasses import replace
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

from analysis import _residue_info
from diagram import TYPE_COLORS


def sample_window(raw, first, last):
    i, j = raw.frame_ids.index(first), raw.frame_ids.index(last)+1
    if i >= j:
        raise ValueError("Frame range is reversed")
    ids = raw.frame_ids[i:j]
    near = raw.residue_frames[raw.residue_frames.frame.isin(ids)]
    return replace(raw, frame_ids=ids, frame_times=raw.frame_times[i:j], frames=len(ids),
                   interactions=raw.interactions[raw.interactions.frame.isin(ids)],
                   residue_frames=near, residue_info=_residue_info(near,len(ids)))


def clock(result):
    stamps = np.array(result.frame_times,dtype=float)
    if len(stamps)==result.frames and np.isfinite(stamps).all() and (np.diff(stamps)>0).all():
        if np.max(abs(stamps)) >= 1000:
            return stamps/1000, "Time (ns)"
        return stamps, "Time (ps)"
    return np.asarray(result.frame_ids), "Frame"


def scope(result):
    x,unit = clock(result)
    label = f"Frames {result.frame_ids[0]}–{result.frame_ids[-1]}" if result.frames>1 else f"Frame {result.frame_ids[0]}"
    if unit!="Frame":
        label += f" · {x[0]:.7g}–{x[-1]:.7g} {unit[6:-1]}" if result.frames>1 else f" · {x[0]:.7g} {unit[6:-1]}"
    return label


def selector(raw):
    if raw.frames==1:
        st.caption(scope(raw)+" · Single snapshot")
        return raw
    x,unit = clock(raw)
    labels = dict(zip(raw.frame_ids,x))
    def fmt(f):
        return str(f) if unit=="Frame" else f"{f} · {labels[f]:.7g} {unit[6:-1]}"
    if st.toggle("Inspect one frame",key="one_frame"):
        start = stop = st.select_slider("Frame",options=raw.frame_ids,format_func=fmt,key="single_frame")
    else:
        start,stop = st.select_slider("Trajectory window",options=raw.frame_ids,
            value=(raw.frame_ids[0],raw.frame_ids[-1]),format_func=fmt,key="frame_window")
    result = sample_window(raw,start,stop)
    totals = raw.interactions.groupby("frame").size().reindex(raw.frame_ids,fill_value=0)
    colors = ["#11978b" if start <= f <= stop else "#9baebd" for f in raw.frame_ids]
    fig = go.Figure(go.Bar(x=x,y=totals,customdata=raw.frame_ids,marker_color=colors,
        hovertemplate="Frame %{customdata}<br>%{y} interactions before filters<extra></extra>"))
    fig.update_layout(height=135,margin=dict(t=6,l=8,r=8,b=4),bargap=.12,
                      yaxis_title="All contacts",xaxis_title=unit,showlegend=False)
    if unit=="Frame" and raw.frames<=18:
        fig.update_xaxes(tickvals=x)
    st.plotly_chart(fig,width="stretch",config={"displayModeBar":False},key="window_context")
    st.caption(f"{scope(result)} · {result.frames} of {raw.frames} sampled frames · Occupancy includes frames without contacts.")
    return result


def counts(result):
    df = result.interactions
    idx = pd.Index(result.frame_ids,name="Frame")
    table = pd.DataFrame(index=idx)
    if len(result.frame_times)==result.frames and any(v is not None for v in result.frame_times):
        table["Time (ps)"] = result.frame_times
    table["Interactions"] = df.groupby("frame").size().reindex(idx,fill_value=0)
    table["Residues"] = df.groupby("frame").residue.nunique().reindex(idx,fill_value=0)
    table["Minimum distance (Å)"] = df.groupby("frame").distance_A.min().reindex(idx)
    for kind,rows in df.groupby("type"):
        table[kind] = rows.groupby("frame").size().reindex(idx,fill_value=0)
    return table


def time_graph(result):
    table = counts(result)
    x,unit = clock(result)
    fig = make_subplots(rows=2,cols=1,shared_xaxes=True,vertical_spacing=.11,row_heights=[.60,.4])
    for kind in sorted(result.interactions.type.unique()):
        fig.add_trace(go.Bar(x=x,y=table[kind],name=kind,marker_color=TYPE_COLORS.get(kind,"#66788a"),
            customdata=result.frame_ids,hovertemplate="Frame %{customdata} · "+kind+" · %{y}<extra></extra>"),1,1)
    fig.add_trace(go.Scatter(x=x,y=table["Interactions"],name="Total",mode="lines+markers",
        line=dict(color="#7691ab",width=2),customdata=result.frame_ids,
        hovertemplate="Frame %{customdata} · %{y} interactions<extra></extra>"),1,1)
    fig.add_trace(go.Scatter(x=x,y=table["Minimum distance (Å)"],name="Minimum distance",
        connectgaps=False,mode="lines+markers",line=dict(color="#d97636",width=2.5),
        customdata=result.frame_ids,hovertemplate="Frame %{customdata} · %{y:.2f} Å<extra></extra>"),2,1)
    fig.update_yaxes(title="Interactions",rangemode="tozero",row=1,col=1)
    fig.update_yaxes(title="Minimum (Å)",row=2,col=1)
    fig.update_xaxes(title=unit,row=2,col=1)
    if unit=="Frame":
        fig.update_xaxes(tickformat="d",dtick=1 if result.frame_ids[-1]-result.frame_ids[0]<15 else None)
    fig.update_layout(title="Contact counts and shortest distance · "+scope(result),
        height=535,legend=dict(orientation="h",y=-.15),barmode="stack",hovermode="x unified",
        margin=dict(l=20,r=20,t=65,b=45))
    return fig,table


def raster(result, by_pair=False):
    df=result.interactions.copy()
    df["site"]=df.residue+(" · "+df.ligand_atom if by_pair else "")
    grouped=df.groupby(["site","frame"],sort=False)
    matrix=grouped.size().unstack(fill_value=0).reindex(columns=result.frame_ids,fill_value=0)
    rank=(matrix>0).sum(axis=1).sort_values(ascending=False,kind="stable")
    matrix=matrix.loc[rank.index]
    info=grouped.agg(distance=("distance_A","min"),types=("type",lambda a:", ".join(sorted(set(a)))))
    text=np.full(matrix.shape,"No matching contact",dtype=object)
    for (site,frame),row in info.iterrows():
        text[matrix.index.get_loc(site),matrix.columns.get_loc(frame)]=f"{row.types}<br>Minimum {row.distance:.2f} Å"
    x,unit=clock(result)
    labels=[f"{name}  ·  {n/result.frames:.1%}" for name,n in rank.items()]
    fig=go.Figure(go.Heatmap(x=x,y=labels,z=matrix.to_numpy(),text=text,
        customdata=np.tile(result.frame_ids,(len(labels),1)),zmin=0,zmax=max(1,int(matrix.values.max())),
        colorscale=["#e9eff2","#73c8be","#16797e","#073953"],xgap=1 if result.frames<125 else 0,ygap=2,
        colorbar=dict(title="Count",dtick=1),
        hovertemplate="%{y}<br>Frame %{customdata} · "+unit+" %{x}<br>%{z} interactions<br>%{text}<extra></extra>"))
    fig.update_layout(title="Contact history · "+scope(result),xaxis_title=unit,
        yaxis=dict(autorange="reversed",automargin=True),height=max(370,min(1500,160+29*len(labels))),
        margin=dict(l=12,r=16,t=65,b=45))
    if unit=="Frame" and result.frames<=18:
        fig.update_xaxes(tickvals=x)
    data=matrix.T.rename_axis(index="Frame",columns="Site")
    if unit!="Frame":
        data.insert(0,unit,x)
    return fig,data


def occupancy(result):
    df=result.interactions
    matrix=df.groupby(["ligand_atom","residue"]).frame.nunique().unstack(fill_value=0)
    percent=(100*matrix/result.frames).round(1)
    fig=go.Figure(go.Heatmap(z=percent.values,x=matrix.columns,y=matrix.index,customdata=matrix.values,
        zmin=0,zmax=100,colorscale=["#eef3f4","#69c8ba","#005759"],colorbar=dict(title="Frames (%)"),
        xgap=2,ygap=2,hovertemplate="%{y} · %{x}<br>%{customdata} of "+str(result.frames)+" frames · %{z:.1f}%<extra></extra>"))
    fig.update_layout(title="Pair occupancy · "+scope(result),yaxis_title="Ligand site",xaxis_title="Residue",
                      height=max(400,min(1450,200+26*len(matrix))))
    return fig,percent


def plot(result,view):
    if view=="Timeline":
        fig,data=time_graph(result)
        st.caption("Bars count PLIP interactions by type. Gaps in the distance trace indicate no matching contact.")
    else:
        metric=st.selectbox("Heatmap",["Residues over time","Ligand–residue pairs over time","Pair occupancy (%)"],key="heatmap_kind")
        if metric=="Pair occupancy (%)":
            fig,data=occupancy(result)
            st.caption("Each cell counts distinct sampled frames containing the pair, divided by the window size.")
        else:
            fig,data=raster(result,metric.startswith("Ligand"))
            st.caption("Columns are sampled frames. Colour shows interaction count. Row percentages show the share of frames with a contact.")
    name=f"{view.lower()}-{result.frame_ids[0]}-{result.frame_ids[-1]}"
    st.plotly_chart(fig,width="stretch",config={"toImageButtonOptions":{"filename":name,"scale":3}})
    st.download_button("Download graph data (CSV)",data.to_csv(),name+".csv","text/csv",on_click="ignore")
