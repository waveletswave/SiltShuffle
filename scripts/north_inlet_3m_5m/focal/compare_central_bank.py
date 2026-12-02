"""Draw the same North Inlet bank under the 3 and 5 m rules.

python compare_central_bank.py --repo /path/to/SiltShuffle --out .
Uses the repository's Stage 03 morphology and its archived 5 m result.
"""
import argparse
import ast
import csv
import sqlite3
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.windows import from_bounds
import shapely
from shapely.geometry import LineString, Point, box
from shapely.ops import nearest_points, substring

WATER, FILL = "#c6e0e8", "#eed0dc"
KEPT, REMOVED, INK = "#006959", "#96265c", "#172f39"
VIEW = box(668752, 3687156, 668816, 3687208)
TOL = .5
RELIEF = LinearSegmentedColormap.from_list("platform", ["#537b91", "#afc6cc", "#f5f3e9", "#e8c177", "#b77524"])
NORM = Normalize(-.45, .45)


def load(path, layer):
    with sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True) as db:
        col, srid = db.execute("SELECT column_name,srs_id FROM gpkg_geometry_columns WHERE table_name=?", (layer,)).fetchone()
        if srid != 32617:
            raise ValueError(f"Unexpected CRS in {layer}: {srid}")
        blobs = db.execute(f'SELECT "{col}" FROM "{layer}"').fetchall()
    return shapely.union_all([shapely.from_wkb(b[8 + [0, 32, 48, 48, 64][b[3] >> 1 & 7]:]) for b, in blobs])


def profiles(repo):
    tree = ast.parse((repo / "scripts/plot_levee_dem.py").read_text())
    reaches = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                   and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "REACHES")
    return np.array(next(s for s in reaches if np.hypot(s[3][0]-668785.90, s[3][1]-3687181.48) < .02))


def bank_arcs(platform, site):
    lines = [LineString(p.exterior.coords) for p in shapely.get_parts(platform)]
    local = platform.boundary.intersection(VIEW.buffer(35))
    points = [Point(x,y) for x,y,_,_ in site]
    opposite = []
    for p,(x,y,dx,dy) in zip(points,site):
        ray = LineString([(x-.05*dx,y-.05*dy), (x-35*dx,y-35*dy)])
        opposite.append(nearest_points(p, local.intersection(ray))[1])
    arcs = []
    for pts in (points, opposite):
        ring = min(lines, key=lambda l:l.distance(pts[3]))
        if any(ring.distance(p) > .00001 for p in pts):
            raise ValueError("Seven stations do not lie on a common bank.")
        arc = substring(ring, ring.project(pts[0]), ring.project(pts[-1]))
        if arc.length > 50:
            raise ValueError("Unexpected measured bank arc.")
        arcs.append(arc)
    return arcs


def add_lines(ax, geom, color, width, style="solid"):
    if geom.is_empty:
        return
    parts = shapely.get_parts(geom)
    ax.add_collection(LineCollection([np.asarray(l.coords) for l in parts if l.geom_type == "LineString"],
                                     colors=color, linewidths=width, linestyles=style, zorder=4))


def main(repo, out):
    sys.path.insert(0, str(repo / "SiltShuffle_stage03"))
    from width_pruning import clean_footprint, width_prune
    original = load(repo / "results/01_geometry_review/derived_geometry.gpkg","full_union")
    w3 = width_prune(clean_footprint(original),3,fill_factor=3).platform
    w5 = load(repo / "results/03_width_vs_order_20261120/stage03_network_definition.gpkg","pruned_platform_w5m")
    site = profiles(repo)
    arcs = bank_arcs(original,site)
    left,bottom,right,top = VIEW.bounds
    extent = (left,right,bottom,top)
    with rasterio.open(repo / "results/regional_levees/north_inlet_platform_relief.tif") as ds:
        if ds.crs.to_epsg() != 32617 or ds.res != (.5,.5):
            raise ValueError("Expected native 0.5 m UTM zone 17N relief.")
        win = from_bounds(*VIEW.bounds,ds.transform)
        relief = ds.read(2,window=win,masked=True)
        tr = ds.window_transform(win)
    def grid(geom):
        return rasterize([(geom,1)],out_shape=relief.shape,transform=tr,dtype="uint8") if not geom.is_empty else np.zeros(relief.shape,dtype="uint8")
    old = original.intersection(VIEW)
    bank = original.boundary.intersection(VIEW)
    land = grid(old)
    fig = plt.figure(figsize=(13,7.35),facecolor="white")
    fig.text(.048,.932,"The 3 m rule retains both banks and the 5 m rule removes them",
             fontsize=22,weight="bold",color=INK)
    fig.text(.049,.882,"North Inlet  /  Test area C     •     Raised bank at the 4.75 m mapped cross-section",fontsize=12.5,color="#4d656b")
    stroke = [patheffects.withStroke(linewidth=2.8,foreground="white")]
    bank_lengths = []
    for width, scenario, x0 in ((3,w3,.048),(5,w5,.519)):
        ax = fig.add_axes([x0,.259,.432,.525])
        ax.set_title(f"{width} m threshold",loc="left",fontsize=16,fontweight="bold",color=INK,pad=8)
        ax.imshow(land,extent=extent,origin="upper",cmap=ListedColormap([WATER,"#dddcd4"]),vmin=0,vmax=1,interpolation="nearest")
        ax.imshow(relief,extent=extent,origin="upper",cmap=RELIEF,norm=NORM,interpolation="nearest")
        fill = grid(scenario.intersection(VIEW).difference(old))
        ax.imshow(np.ma.masked_where(fill==0,fill),extent=extent,origin="upper",cmap=ListedColormap([FILL]),interpolation="nearest",vmin=0,vmax=1)
        near = scenario.boundary.intersection(VIEW.buffer(2)).buffer(TOL)
        add_lines(ax,bank.intersection(near),KEPT,.95)
        add_lines(ax,bank.difference(near),REMOVED,1.0,(0,(3,1.8)))
        retained = []
        for arc in arcs:
            kept = arc.intersection(near)
            retained.append(kept.length)
            add_lines(ax,kept,KEPT,2.2)
            add_lines(ax,arc.difference(near),REMOVED,2.1,(0,(3,1.7)))
        for j,(x,y,dx,dy) in enumerate(site):
            ax.plot([x,x+20*dx],[y,y+20*dy],color=INK,lw=1.15 if j==3 else .8,zorder=5,
                    path_effects=[patheffects.withStroke(linewidth=1.5,foreground="white")])
            ax.plot(x,y,"o",ms=3.15,mec=INK,mfc="white",mew=.75,zorder=6)
        x,y,dx,dy=site[3]
        # Original 0.5 m-grid mapped width at the central station.
        dscols,dsrows=(~tr)*(x-np.arange(.5,25,.5)*dx, y-np.arange(.5,25,.5)*dy)
        width_grid=.5*(1+np.flatnonzero(land[np.floor(dsrows).astype(int), np.floor(dscols).astype(int)])[0])-.25
        if not np.isclose(width_grid, 4.75):
            raise ValueError(f"Unexpected grid-based central cross-section width: {width_grid} m")
        bank_lengths.append(dict(width_m=width, central_gap_m=width_grid,
                                 ridge_total_m=arcs[0].length, ridge_retained_m=retained[0],
                                 opposite_total_m=arcs[1].length, opposite_retained_m=retained[1]))
        ax.plot([x,x-width_grid*dx],[y,y-width_grid*dy],color=INK,lw=2,ls=":",zorder=8,path_effects=stroke)
        ax.annotate(f"{width_grid:.2f} m",xy=(x-.62*width_grid*dx,y-.62*width_grid*dy),xytext=(668798.3,3687174),
                    fontsize=11,weight="bold",color=INK,zorder=8,bbox=dict(boxstyle="round,pad=.22",fc="white",ec="none",alpha=.94),
                    arrowprops=dict(arrowstyle="-",lw=.9,color=INK))
        ax.plot([left+3,left+13],[bottom+3,bottom+3],color=INK,lw=2.2,zorder=9,path_effects=stroke,solid_capstyle="butt")
        ax.text(left+8,bottom+4.1,"10 m",ha="center",fontsize=9,color=INK,weight="bold",path_effects=stroke)
        ax.text(right-2,top-2,"N ↑",va="top",ha="right",fontsize=10,color=INK,weight="bold",path_effects=stroke)
        ax.set(xlim=(left,right),ylim=(bottom,top),aspect="equal",xticks=[],yticks=[])
        for spine in ax.spines.values(): spine.set_color("#98a7aa")
        fig.text(x0+.216,.205,f"Raised bank  {retained[0]:.1f} / {arcs[0].length:.1f} m     •     Opposite bank  {retained[1]:.2f} / {arcs[1].length:.2f} m",
                 ha="center",fontsize=11.3,weight="bold",color=KEPT if width==3 else REMOVED)
    fig.legend(handles=[Line2D([],[],lw=2,color=KEPT,label="Retained original bank"),
        Line2D([],[],lw=2,color=REMOVED,ls="--",label="Removed original bank"),
        Line2D([],[],lw=1,color=INK,marker="o",mfc="white",ms=4,label="Inland DEM profile"),
        Patch(fc=WATER,label="Mapped creek"),Patch(fc=FILL,label="Filled creek")],
        ncol=3,bbox_to_anchor=(.043,.166),loc="upper left",frameon=False,fontsize=10,columnspacing=1.5)
    cax=fig.add_axes([.711,.140,.23,.015])
    fig.colorbar(plt.cm.ScalarMappable(cmap=RELIEF,norm=NORM),cax=cax,orientation="horizontal",ticks=[-.45,0,.45],extend="both")
    cax.tick_params(labelsize=8,length=2)
    cax.set_xlabel("Platform relief (native DEM units)",fontsize=9,labelpad=3)
    fig.text(.05,.046,"Bold shoreline segments span the first and last transects. Lengths give retained / mapped shoreline. Bank matching tolerance is 0.5 m.",
             color="#4d656b",fontsize=9.6)
    out.mkdir(parents=True,exist_ok=True)
    with (out / "central_bank_lengths.csv").open("w", newline="") as table:
        writer = csv.DictWriter(table, fieldnames=list(bank_lengths[0]))
        writer.writeheader()
        writer.writerows(bank_lengths)
    fig.savefig(out/"C_central_bank_3m_vs_5m.png",dpi=210,facecolor="white")
    plt.close(fig)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--out",type=Path,default=Path("."))
    args = p.parse_args()
    main(args.repo,args.out)
