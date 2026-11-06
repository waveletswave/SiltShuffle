"""Inspection figures; no geometry simplification or source mutations."""
from pathlib import Path
import json
import numpy as np
import shapely
import rasterio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch,Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator


def polygons(g):
    if g.is_empty:return []
    if g.geom_type=='Polygon':return [g]
    return [p for c in getattr(g,'geoms',[]) for p in polygons(c)]


def patch_geometry(ax,g,face,edge='#253c3b',lw=.3,origin=(665000,3680000),scale=1000,alpha=1):
    for poly in polygons(shapely.orient_polygons(g,exterior_cw=False)):
        vertices=[]; codes=[]
        for ring in [poly.exterior,*poly.interiors]:
            xy=(np.asarray(ring.coords)[:,:2]-np.asarray(origin))/scale
            vertices.extend(xy)
            codes.extend([MPath.MOVETO]+[MPath.LINETO]*(len(xy)-2)+[MPath.CLOSEPOLY])
        ax.add_patch(PathPatch(MPath(vertices,codes),facecolor=face,edgecolor=edge,lw=lw,alpha=alpha))


def style(ax,bounds,origin=(665000,3680000),scale=1000,pad=.04):
    x0,y0,x1,y1=bounds; dx=x1-x0;dy=y1-y0
    ax.set_xlim((x0-pad*dx-origin[0])/scale,(x1+pad*dx-origin[0])/scale)
    ax.set_ylim((y0-pad*dy-origin[1])/scale,(y1+pad*dy-origin[1])/scale)
    ax.set_aspect('equal');ax.set_axisbelow(True);ax.grid(alpha=.18)
    ax.xaxis.set_major_locator(MaxNLocator(4));ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.set_xlabel('Easting offset (km)' if scale==1000 else 'Easting offset (m)')
    ax.set_ylabel('Northing offset (km)' if scale==1000 else 'Northing offset (m)')


def save(fig,out,name):
    fig.savefig(out/(name+'.png'),dpi=200,bbox_inches='tight')
    fig.savefig(out/(name+'.pdf'),bbox_inches='tight')
    plt.close(fig)


def make_figures(out,full,small,pilot,lines,metrics):
    out=Path(out)
    pilot_fid=json.loads((out/'pilot_selection.json').read_text())['source_fid_zero_based']
    distance_limit=5*np.ceil(max(m['max_sampled_m'] for m in metrics if m['max_sampled_m'] is not None)*1.05/5)
    plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],
                         'font.size':10,'mathtext.fontset':'cm','pdf.fonttype':42,'axes.titlepad':11})
    removed=full.difference(small)
    fig,axes=plt.subplots(1,3,figsize=(12,8.5))
    fig.subplots_adjust(left=.07,right=.985,top=.84,bottom=.20,wspace=.32)
    patch_geometry(axes[0],full,'#b5d9d2')
    rects=[]
    for fid,g in lines:
        if g.is_closed and len(g.coords)==5 and shapely.Polygon(g).equals(shapely.Polygon(g).envelope) and shapely.Polygon(g).contains(full) and g.disjoint(full):
            xy=(np.asarray(g.coords)-np.array([665000,3680000]))/1000
            axes[0].plot(xy[:,0],xy[:,1],color='#b44c32',ls='--',lw=1.2)
            rects.append(g)
    allbounds=shapely.union_all([full,*rects]).bounds
    style(axes[0],allbounds)
    axes[0].set_title(f'a  Full mapped footprint\n{full.area/1e6:.3f} km$^2$')
    patch_geometry(axes[1],full,'#e4e5e5',edge='none')
    patch_geometry(axes[1],small,'#86bcb0')
    patch_geometry(axes[1],removed,'#df9156',edge='#b16c38',lw=.25)
    style(axes[1],allbounds)
    axes[1].set_title(f'b  Small compared with Full\n{removed.area/1e6:.3f} km$^2$ omitted ({100*removed.area/full.area:.2f}%)')
    x0,y0,x1,y1=pilot.bounds
    local=(x0-380,y0-380,x1+380,y1+380)
    patch_geometry(axes[2],full,'#d8e3df',edge='#7b918b',lw=.35)
    patch_geometry(axes[2],pilot,'#8869ab',edge='#563779',lw=.9)
    style(axes[2],local)
    axes[2].set_anchor('N')
    axes[2].set_title(f'c  Candidate pilot\n{pilot.area/1e6:.5f} km$^2$; source FID {pilot_fid}')
    # Same highlighted locator on overview panels; no crop is used as the analysis domain.
    centre=(np.array(pilot.centroid.coords[0])-np.array([665000,3680000]))/1000
    for ax in axes[:2]: ax.plot(*centre,marker='o',mfc='none',mec='#6c3f96',ms=9,mew=1.2)
    fig.suptitle('Mapped geometry and version differences',fontsize=16,y=.975)
    fig.legend(handles=[Patch(facecolor='#b5d9d2',label='Full mapped footprint'),Line2D([0],[0],color='#b44c32',ls='--',label='External rectangular frame'),Patch(facecolor='#86bcb0',label='Retained in Small'),Patch(facecolor='#df9156',label='Present only in Full'),Patch(facecolor='#8869ab',label='Candidate pilot')],loc='lower center',bbox_to_anchor=(.5,.075),ncol=3,fontsize=9,frameon=False)
    fig.text(.5,.022,'EPSG:32617 | Coordinate origin: E 665,000 m, N 3,680,000 m\nMapped boundaries have not yet been classified as tidal channel banks.',fontsize=9,ha='center',va='bottom')
    save(fig,out,'geometry_versions')

    fig,axes=plt.subplots(1,2,figsize=(11,5.7),layout='constrained',gridspec_kw={'width_ratios':[1.1,1]})
    default=min(metrics,key=lambda m:abs(m['resolution_m']-1))
    with rasterio.open(out/default['output_file']) as ds:
        values=ds.read(1,masked=True)
        xmin,ymin,xmax,ymax=ds.bounds
    origin=(np.floor(pilot.bounds[0]/100)*100,np.floor(pilot.bounds[1]/100)*100)
    im=axes[0].imshow(values,extent=(xmin-origin[0],xmax-origin[0],ymin-origin[1],ymax-origin[1]),origin='upper',vmin=0,vmax=distance_limit,cmap='viridis',interpolation='nearest')
    patch_geometry(axes[0],pilot,'none',edge='#333333',lw=.6,origin=origin,scale=1)
    style(axes[0],pilot.bounds,origin=origin,scale=1,pad=.025)
    axes[0].set_facecolor('#ededed')
    axes[0].set_title(f'a  Distance to mapped boundary\n{default["resolution_m"]:g} m sampling grid')
    fig.colorbar(im,ax=axes[0],label='Euclidean distance (m)',shrink=.78,pad=.02)
    colors=['#181818','#3a97b0','#e39948','#865fa7']
    for m,c in zip(metrics,colors):
        with rasterio.open(out/m['output_file']) as ds:v=ds.read(1,masked=True).compressed()
        v=np.sort(v); ranks=np.linspace(0,len(v)-1,min(len(v),1500)).astype(int)
        axes[1].plot(v[ranks],(ranks+1)/len(v),label=f'{m["resolution_m"]:g} m grid',color=c,lw=1.3,alpha=.9)
    axes[1].set_xlabel('Distance to mapped boundary (m)');axes[1].set_ylabel('Fraction of sampled area within distance')
    axes[1].set_xlim(0,distance_limit);axes[1].set_ylim(0,1);axes[1].grid(alpha=.2);axes[1].legend(loc='lower right',frameon=False)
    axes[1].set_title('b  Resolution comparison\nSame vector boundary at every resolution')
    fine=min(metrics,key=lambda m:m['resolution_m'])
    axes[1].text(.05,.9,f'{fine["resolution_m"]:g} m grid\nMean: {fine["mean_m"]:.2f} m\nP90: {fine["p90_m"]:.2f} m\nSample max: {fine["max_sampled_m"]:.2f} m',transform=axes[1].transAxes,ha='left',va='top',fontsize=10)
    fig.suptitle('Pilot boundary-distance diagnostic',fontsize=16)
    fig.supxlabel(f'Source FID {pilot_fid} | UTM coordinate origin for map: E {origin[0]:,.0f} m, N {origin[1]:,.0f} m\nThese are geometric distances, not yet verified channel distances or sediment-supply predictions.',fontsize=9)
    save(fig,out,'pilot_boundary_distance')
