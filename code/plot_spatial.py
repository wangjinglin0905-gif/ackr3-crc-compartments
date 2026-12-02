"""Check result arithmetic and build the spatial evidence figure."""
import itertools
import json
import math
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "S2_Data"
FIGURES = ROOT / "Figures"


def draw_maps(axes):
    from PIL import Image
    from matplotlib.lines import Line2D
    img = np.asarray(Image.open(RESULTS / "selected_he.png").convert("RGB"))
    z = pd.read_csv(RESULTS / "selected_spots.csv")
    scale = json.loads((RESULTS / "selected_scale.json").read_text())
    assert z.x_hires.between(0,img.shape[1]).all() and z.y_hires.between(0,img.shape[0]).all()
    tissue = z[z.in_tissue.eq(1)]
    xmin,xmax = max(0,tissue.x_hires.min()-45), min(img.shape[1],tissue.x_hires.max()+45)
    ymin,ymax = max(0,tissue.y_hires.min()-45), min(img.shape[0],tissue.y_hires.max()+45)
    measured = z[z.in_primary_region]
    titles = ["a  H&E", "b  Pathology regions", "c  Observed ACKR3"]
    pal = ["#137269","#CA720B","#667078","#9A1863"]
    for i,ax in enumerate(axes):
        ax.imshow(img,alpha=1 if i==0 else .21,interpolation="antialiased")
        ax.set(xlim=(xmin,xmax),ylim=(ymax,ymin))
        ax.set_title(titles[i],loc="left")
        ax.set_axis_off()
        if i==0:
            length=1000*scale["spot_diameter_fullres"]*scale["tissue_hires_scalef"]/55.
            x=xmin+.05*(xmax-xmin); y=ymax-.075*(ymax-ymin)
            ax.plot([x,x+length],[y,y],lw=2,color="black")
            ax.text(x,y-.048*(ymax-ymin),"1 mm",fontsize=8,va="bottom",
                    bbox=dict(facecolor="white",edgecolor="none",pad=.4))
        else:
            items = [(measured.coarse_label.eq("stroma"),pal[0],"Stroma"),(measured.coarse_label.eq("tumor"),pal[1],"Tumor")] if i==1 else [(measured.ACKR3.eq(0),pal[2],"0 UMI"),(measured.ACKR3.gt(0),pal[3],"≥1 UMI")]
            handles=[]
            for mask,color,label in items:
                d=measured[mask]
                ax.scatter(d.x_hires,d.y_hires,s=8,c=color,linewidths=0,rasterized=True)
                handles.append(Line2D([],[],marker="o",linestyle="none",color=color,label=label,markersize=5))
            ax.legend(handles=handles,ncol=2,loc="upper center",bbox_to_anchor=(.5,-.015),frameon=False,fontsize=8,handlelength=.7,columnspacing=.8)

def graph():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.right": False,
                         "axes.spines.top": False, "svg.fonttype": "none", "pdf.fonttype": 42,
                         "axes.titleweight": "bold", "axes.titlesize": 10})
    FIGURES.mkdir(exist_ok=True)
    hd = pd.read_csv(RESULTS / "HD_compartments.csv")
    p2 = pd.read_csv(RESULTS / "HD_P2_pathology_regions.csv").set_index("domain")
    pats = pd.read_csv(RESULTS / "visium_patient_effects.csv").query("analysis == 'main'")
    sections = pd.read_csv(RESULTS / "visium_section_effects.csv").query("analysis == 'main' and eligible")
    main = pd.read_csv(RESULTS / "visium_summary.csv").query("analysis == 'main'")
    colors = {"Tumor": "#636A73", "Fibroblast": "#297B69", "Endothelial": "#345EA8"}
    fig = plt.figure(figsize=(7.5,8.5),layout="constrained")
    grid = fig.add_gridspec(3,1,height_ratios=[1.03,1,1.2])
    mapgrid = grid[0].subgridspec(1,3)
    maps = [fig.add_subplot(mapgrid[0,i]) for i in range(3)]
    draw_maps(maps)
    axes = np.array([[fig.add_subplot(s[0,j]) for j in range(2)] for s in [grid[i].subgridspec(1,2) for i in [1,2]]])
    ax = axes[0, 0]
    labels = ["Tumor", "Fibroblast", "Endothelial"]
    for j, s in enumerate(["P1CRC", "P2CRC", "P5CRC"]):
        y = hd.loc[hd["sample"].eq(s)].set_index("label").loc[labels, "pooled_cp10k"]
        ax.plot(np.arange(3) + (j - 1) * .09, y, color=["#6f757a", "#473076", "#9C6A29"][j],
                marker=["o", "s", "^"][j], linewidth=1.0, ms=4, label=s.replace("CRC", ""))
    ax.set_xticks(range(3), labels)
    ax.set(ylim=(0, 2.38), ylabel="ACKR3 per 10,000 UMIs", title="d   Visium HD regions")
    ax.legend(loc="upper left", frameon=False, ncols=3, fontsize=8)
    ax = axes[0, 1]
    domains = ["Non-neoplastic Epithelium", "Neoplasm", "Smooth Muscle", "Connective Tissue", "Vessel", "Veins"]
    display = ["Non-neoplastic epithelium", "Neoplasm", "Smooth muscle", "Connective tissue", "Vessel", "Veins"]
    ax.barh(range(len(domains)), p2.loc[domains, "ACKR3_CP10K"],
            color=["#989DA3", colors["Tumor"], "#989DA3", colors["Fibroblast"],
                   colors["Endothelial"], "#627AAB"], height=.65)
    ax.set_yticks(range(len(domains)), display)
    ax.invert_yaxis()
    ax.set(xlabel="ACKR3 per 10,000 UMIs", xlim=(0, 2.74), title="e   P2 histology regions")
    for ax, col, label, subtitle in [
        (axes[1, 0], "ackr3_cp10k", "Stroma − tumor (ACKR3 per 10,000 UMIs)", "f   Independent Visium cohort"),
        (axes[1, 1], "expected_pct_500", "Stroma − tumor (percentage points)",
         "g   Detection at 500 UMIs")]:
        order = list(pats.patient)
        ax.axvline(0, color="#989DA3", ls="--", lw=.8)
        for i, patient in enumerate(order):
            pts = sections.loc[sections.patient.eq(patient), col].to_numpy()
            mean = pats.loc[pats.patient.eq(patient), col].item()
            ax.plot([min(pts), max(pts)], [i, i], color="#9CABA7", linewidth=1.1)
            ax.scatter(pts, [i, i], edgecolor="#297B69", facecolor="white", s=28, zorder=3)
            ax.scatter(mean, i, color="#176250", marker="D", s=22, zorder=4)
        vals = main.loc[main.measure.eq(col)].iloc[0]
        ax.errorbar(vals["mean"], len(order), xerr=[[vals["mean"]-vals.ci_low],
                   [vals.ci_high-vals["mean"]]], color="#293039", marker="D", ms=4, capsize=3)
        ax.set_yticks(range(len(order)+1), order + ["Mean (95% CI)"])
        ax.invert_yaxis()
        ax.set(xlabel=label, title=subtitle)
    for fmt in ("png","tiff"):
        options = {"pil_kwargs":{"compression":"tiff_lzw"}} if fmt == "tiff" else {}
        fig.savefig(FIGURES / ("Fig2."+fmt), dpi=400 if fmt=="tiff" else 240, facecolor="white", **options)
    plt.close(fig)

if __name__ == "__main__":
    graph()

