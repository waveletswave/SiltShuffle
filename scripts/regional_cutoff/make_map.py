"""Map width-sensitive North Inlet banks with a regional overview and native detail plate."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
import numpy as np

from bank_roles import classify_banks, merged_paths, prepare_network
from region_dem import (prepare_dem, MISSING_COLOR, MISSING_HATCH, LOW_SUPPORT_COLOR,
                        RELIEF_CMAP, RELIEF_NORM)
from ridge_stats import measure_sample, summarize_sample, RIDGE

TITLE = "North_Inlet_regional_3m_4m_5m"
INK = "#19323a"
TEXT = "#44595d"
FOCAL = (668785.90, 3687181.48)
PRIMARY = {4: ("3 m only", "#cc4a15"), 6: ("3 and 4 m only", "#086eb0"),
           7: ("All three cutoffs", "#4c5759"), 0: ("None of the three", "#9d9794")}
EXTRAS = {1: ("5 m only", "#8142a6"), 2: ("4 m only", "#327844"),
          3: ("4 and 5 m only", "#aa3182"), 5: ("3 and 5 m only", "#765127")}
STYLES = {**PRIMARY, **EXTRAS}
plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "pdf.compression": 6,
                     "image.composite_image": False, "path.simplify": False})


def csv_table(path, rows):
    with path.open("w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def text(fig, x, y, value, size=11, color=TEXT, bold=False, **kwargs):
    return fig.text(x, y, value, fontsize=size, color=color, va="top",
                    fontweight="bold" if bold else "normal", **kwargs)


def map_contents(ax, dem, paths, rows, native):
    dem.draw(ax, native=native)
    x0, y0, x1, y1 = dem.bounds
    ax.set(xlim=(x0, x1), ylim=(y0, y1), aspect="equal", xticks=[], yticks=[])
    for edge in ax.spines.values():
        edge.set_color("#c2cbca")
        edge.set_linewidth(.65)
    ax.apply_aspect()
    map_points = ax.get_position().width * ax.figure.get_figwidth() * 72
    points_per_m = map_points / (x1 - x0)
    # Hairline detail widths are specified in world metres: adjacent banks remain separable.
    for code in (0, 7, 6, 4, 1, 2, 3, 5):
        if code not in paths:
            continue
        label, color = STYLES[code]
        if native:
            lw = points_per_m * ({0: .55, 7: .55}.get(code, .85))
            dash = (0, (3.3, 2.3)) if code == 0 else "solid"
        else:
            lw = {0: .33, 7: .32}.get(code, .91)
            dash = (0, (2, 1.5)) if code == 0 else "solid"
        lc = LineCollection(paths[code], colors=color, linewidths=lw, linestyles=dash,
                            capstyle="butt", joinstyle="round", rasterized=False, zorder=3 + (code not in (0, 7)))
        ax.add_collection(lc)
    if not native:
        ridges = [r for r in rows if r["morphology"] == RIDGE]
        ax.scatter([r["easting_m"] for r in ridges], [r["northing_m"] for r in ridges],
                   marker="o", s=21, facecolors="none", edgecolors="#1d2228", lw=.85, zorder=7)
        ax.annotate("C", FOCAL, xytext=(-19, 11), textcoords="offset points", fontsize=9,
                    fontweight="bold", color=INK, ha="center", va="center", zorder=9,
                    bbox=dict(boxstyle="round,pad=.18", facecolor="white", edgecolor="#627578", lw=.5),
                    arrowprops=dict(arrowstyle="-", color=INK, linewidth=.9))
    effect = [patheffects.withStroke(linewidth=2.5, foreground="#ffffff")]
    sx, sy = x0+.052*(x1-x0), y0+.040*(y1-y0)
    ax.plot([sx, sx+1000], [sy, sy], color=INK, lw=1.6, solid_capstyle="butt", zorder=8, path_effects=effect)
    ax.text(sx, sy+.009*(y1-y0), "1 km", va="bottom", color=INK, fontsize=9, weight="bold", zorder=8, path_effects=effect)
    ax.text(.947,.967,"N ↑", transform=ax.transAxes, ha="right", va="top", fontsize=10.5,
            color=INK, weight="bold", zorder=8, path_effects=effect)


def overview(dem, paths, rows, stats, lengths):
    fig = plt.figure(figsize=(12, 11.7), facecolor="white")
    text(fig,.046,.967,"Which creek banks change when the width cutoff increases?",22.5,INK,True)
    text(fig,.047,.918,"North Inlet, South Carolina    /    3, 4 and 5 m cutoffs    /    South excluded",13)
    ax = fig.add_axes([.043, .078, .513, .796])
    map_contents(ax, dem, paths, rows, False)

    left = .594
    text(fig,left,.859,"Candidate supply banks",16,INK,True)
    text(fig,left,.824,"Cutoffs that retain each bank",11.2)
    text(fig,.948,.824,"Length",11.2,ha="right")
    codes = [c for c in STYLES if c in paths]
    y = .779
    for c in codes:
        label, color = STYLES[c]
        fig.add_artist(plt.Line2D([left,left+.039],[y-.006,y-.006],transform=fig.transFigure,
                                 color=color,lw=2.2,linestyle="--" if c==0 else "-"))
        text(fig,left+.052,y+.001,label,12.3,INK)
        text(fig,.948,y+.001,f"{lengths[c]/1000:.2f} km",11.6,color,ha="right")
        y -= .032

    text(fig,left,y-.010,"Platform relief",15,INK,True)
    cbax = fig.add_axes([left+.007,y-.065,.284,.013])
    fig.colorbar(plt.cm.ScalarMappable(cmap=RELIEF_CMAP,norm=RELIEF_NORM),
                 cax=cbax,orientation="horizontal",ticks=[-.45,0,.45],extend="both")
    cbax.tick_params(labelsize=8,length=2,pad=2)
    text(fig,left,y-.087,"Elevation relative to a 40.5 m local mean (DEM units)",9.2)
    for yy, label, color, edge, hatch in [
        (y-.123,"No valid DEM on mapped platform",MISSING_COLOR,MISSING_HATCH,"////"),
        (y-.153,"Elevation present; insufficient relief support",LOW_SUPPORT_COLOR,"#a59374",None),
    ]:
        fig.add_artist(Rectangle((left,yy-.010),.023,.015,transform=fig.transFigure,
                                 facecolor=color,edgecolor=edge,linewidth=.55,hatch=hatch))
        text(fig,left+.035,yy+.007,label,10.4)
    text(fig,left,y-.192,f"Valid elevation covers {dem.coverage_percent:.1f}% of the mapped\nplatform. Banks are colored within 0.75 m of a\nvalid elevation cell center.",10.4,linespacing=1.4)

    text(fig,left,.332,"Banks with a candidate ridge",15,INK,True)
    text(fig,left,.297,"Of 25 sampled reaches in areas C and N, both\nterrain readings identified a ridge at 7.",10.9,linespacing=1.38)
    text(fig,left,.244,"Cutoff",9.4,TEXT,True)
    text(fig,left+.112,.244,"At least half the bank retained",9.4,TEXT,True)
    for w,yy in [(3,.213),(4,.177),(5,.141)]:
        n,k = stats[w]
        text(fig,left,yy,f"{w} m",12,INK,True)
        for j in range(k):
            marker = plt.Line2D([left+.124+j*.019],[yy-.006],marker="o",ms=6.5,
                                markerfacecolor=INK if j<n else "white",markeredgecolor=INK,
                                markeredgewidth=.7,ls="none",transform=fig.transFigure)
            fig.add_artist(marker)
        text(fig,left+.271,yy,f"{n} / {k}",12,INK,True)
    text(fig,left,.090,"Open circles on the map locate the 7 ridges.\nC marks the separate 4.75 m example.",9.6,linespacing=1.35)
    text(fig,.047,.044,"Each cutoff retains banks within 0.5 m of its exterior-connected water edge.  •  UTM 17N  •  The PDF detail page preserves the native 0.5 m DEM.",9.1)
    return fig


def detail(dem, paths, rows):
    fig = plt.figure(figsize=(15,23),facecolor="white")
    text(fig,.057,.974,"North Inlet  /  Regional bank detail",24,INK,True)
    text(fig,.058,.950,"0.5 m DEM pixels and vector shorelines   •   Zoom to inspect individual banks   •   South excluded",13)
    ax = fig.add_axes([.049,.051,.903,.871])
    map_contents(ax,dem,paths,rows,True)
    handles = [plt.Line2D([],[],color=STYLES[c][1], lw=2,
                          ls="--" if c==0 else "-",label=STYLES[c][0]) for c in STYLES if c in paths]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.051,.937), ncol=len(handles),
               fontsize=11.0, frameon=False, borderaxespad=0)
    text(fig,.056,.030,"Eligibility is evaluated on the full tidal-creek network before the map is clipped to the northern study area.",11)
    return fig


def run(repo, out):
    out.mkdir(parents=True, exist_ok=True)
    print("Reading the regional footprint and the three complete networks ...", flush=True)
    original, scenarios = prepare_network(repo)
    dem = prepare_dem(repo, original)
    print("Classifying original banks and checking adjacent DEM coverage ...", flush=True)
    segments, codes = classify_banks(repo, original, scenarios, dem.bounds)
    valid = dem.supported(segments.mean(axis=1), band=1)
    lengths = np.linalg.norm(segments[:,1]-segments[:,0], axis=1)
    totals = np.bincount(codes, weights=lengths, minlength=8)
    covered = np.bincount(codes[valid], weights=lengths[valid], minlength=8)
    groups = merged_paths(segments[valid],codes[valid])
    for c, paths in groups.items():
        drawn = sum(np.linalg.norm(np.diff(p,axis=0),axis=1).sum() for p in paths)
        if abs(drawn-covered[c]) > .001:
            raise ValueError(f"Vector line lengths changed during export for class {c}")
    if not np.isclose(totals.sum(), lengths.sum(),rtol=1e-10):
        raise ValueError("Class lengths do not sum to original shoreline length.")
    table = [dict(code=c, kept_3m=int(bool(c&4)), kept_4m=int(bool(c&2)), kept_5m=int(bool(c&1)),
                  dem_supported_m=round(covered[c],6), outside_dem_support_m=round(totals[c]-covered[c],6))
             for c in range(8)]
    csv_table(out/"bank_lengths.csv",table)
    print("Checking the previously classified C/N banks ...", flush=True)
    rows = measure_sample(repo,original,scenarios)
    stats = summarize_sample(rows)
    csv_table(out/"sampled_banks.csv",rows)
    print("Rendering the overview and native-resolution PDF detail ...", flush=True)
    csv_table(out/"coverage.csv", [dict(north_platform_m2=dem.north_footprint.area, valid_elevation_cells=dem.elevation_cells,
                                        valid_relief_cells=dem.relief_cells, elevation_coverage_percent=dem.coverage_percent)])
    fig = overview(dem, groups, rows, stats, covered)
    fig.savefig(out/(TITLE+".png"),dpi=320,facecolor="white")
    with PdfPages(out/(TITLE+".pdf"),metadata={"Title":"North Inlet shoreline sensitivity to 3, 4 and 5 m cutoffs",
                  "CreationDate":None,"ModDate":None}) as pdf:
        pdf.savefig(fig)
        plt.close(fig)
        detail_fig = detail(dem,groups,rows)
        pdf.savefig(detail_fig)
        plt.close(detail_fig)
    print(f"Coverage {dem.coverage_percent:.3f}% | elevation cells {dem.elevation_cells:,} | relief cells {dem.relief_cells:,}",flush=True)
    print("Ridge banks with ≥50% retained: " + ", ".join(f"{w} m = {n}/{k}" for w,(n,k) in stats.items()),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args = parser.parse_args()
    run(args.repo.resolve(),args.out.resolve())
