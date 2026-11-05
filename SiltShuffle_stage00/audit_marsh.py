#!/usr/bin/env python3
"""SiltShuffle Stage 00: read-only geospatial intake; no domain/model inference."""
from __future__ import annotations
import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
import platform
from pathlib import Path
import sys
from datetime import datetime, timezone
import zipfile

try:
    import numpy as np
    import rasterio
    from rasterio.windows import Window
    from rasterio.enums import Resampling
    from pyproj import CRS, Transformer
    from shapely.geometry import Polygon
    from shapely.ops import transform as transform_geometry
    from vector_audit import audit_vector
except ImportError as exc:
    raise SystemExit(f"Missing dependency: {exc}. Run: python -m pip install -r requirements.txt")

VERSION = '0.1.0'
RASTER_SUFFIXES = {'.tif', '.tiff'}
SKIP_DIRS = {'.git', '.venv', 'venv', '__pycache__', 'node_modules', 'results', 'outputs', 'SiltShuffle_stage00'}


def clean(obj):
    """Emit standards-compliant JSON (no NaN or Infinity)."""
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, np.generic):
        return clean(obj.item())
    if isinstance(obj, float) and not math.isfinite(obj):
        return str(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def inventory(root, output, hash_all):
    rows = []
    for p in sorted(root.rglob('*')):
        rel = p.relative_to(root)
        if any(part in SKIP_DIRS or part.startswith('.') for part in rel.parts):
            continue
        if p.is_symlink() or not p.is_file() or output == p or output in p.parents:
            continue
        stat = p.stat()
        small_metadata = stat.st_size <= 2_000_000 and p.suffix.lower() in {'.xml','.prj','.cpg','.txt','.md','.dbf','.shx'}
        hashed = hash_all or small_metadata
        rows.append({'path':rel.as_posix(), 'bytes':stat.st_size,
                     'modified_utc':datetime.fromtimestamp(stat.st_mtime, timezone.utc).isoformat(),
                     'sha256':sha256(p) if hashed else None,
                     'hash_status':'computed' if hashed else 'not_requested_use_--sha256'})
    return rows


def sample_windows(width, height, size=64, grid=5):
    """Non-overlapping, spatially distributed native-resolution windows."""
    w, h = min(size, width), min(size, height)
    nx, ny = min(grid, max(1, width // w)), min(grid, max(1, height // h))
    xs = np.unique(np.rint(np.linspace(0, width-w, nx)).astype(int))
    ys = np.unique(np.rint(np.linspace(0, height-h, ny)).astype(int))
    return [Window(int(x), int(y), w, h) for y in ys for x in xs]


def all_windows(width, height, size=1024):
    for y in range(0, height, size):
        for x in range(0, width, size):
            yield Window(x, y, min(size,width-x), min(size,height-y))


def summarize_array(array, scale, offset):
    data = np.asarray(array.data, dtype='float64')
    good = ~np.ma.getmaskarray(array) & np.isfinite(data)
    v = data[good]
    result = {'sampled_pixels':int(data.size), 'sample_valid_pixels':int(v.size),
              'sample_valid_fraction':float(v.size/data.size),
              'sample_zero_pixels':int(np.count_nonzero(v == 0)),
              'sample_negative_pixels':int(np.count_nonzero(v < 0))}
    if v.size:
        result.update({'raw_sample_min':float(v.min()), 'raw_sample_max':float(v.max()),
                       'raw_sample_mean':float(v.mean()),
                       'raw_sample_quantiles':dict(zip(['p02','p25','p50','p75','p98'], np.quantile(v,[.02,.25,.5,.75,.98]).tolist())),
                       'scaled_sample_min':float(min(v.min()*scale+offset,v.max()*scale+offset)),
                       'scaled_sample_max':float(max(v.min()*scale+offset,v.max()*scale+offset)),
                       'scaled_sample_mean':float(v.mean()*scale+offset)})
    return result


def exact_stats(src, band, scale, offset):
    count = zeros = negatives = 0
    total = 0.0
    low, high = math.inf, -math.inf
    for w in all_windows(src.width, src.height):
        a = src.read(band, window=w, masked=True).astype('float64')
        d = np.asarray(a.data)
        v = d[~np.ma.getmaskarray(a) & np.isfinite(d)]
        if not v.size:
            continue
        count += v.size
        zeros += int(np.count_nonzero(v == 0))
        negatives += int(np.count_nonzero(v < 0))
        total += float(v.sum(dtype=np.float64))
        low, high = min(low,float(v.min())), max(high,float(v.max()))
    ans = {'full_valid_pixels':int(count), 'full_valid_fraction':count/(src.width*src.height),
           'full_zero_pixels':zeros, 'full_negative_pixels':negatives,
           'raw_full_min':low if count else None, 'raw_full_max':high if count else None,
           'raw_full_mean':total/count if count else None,
           'scaled_full_mean':total/count*scale+offset if count else None}
    return ans


def crs_record(crs):
    if not crs:
        return {'crs':None, 'crs_wkt':None, 'epsg':None, 'axis_units':[], 'pixel_area_factor_m2':None}
    c = CRS.from_user_input(crs)
    axes = [{'name':a.name, 'unit':a.unit_name, 'to_SI':a.unit_conversion_factor} for a in c.axis_info]
    factor = None
    if c.is_projected and len(axes) >= 2 and all(
        a['unit'] and a['unit'].lower() not in {'unknown','degree','radian'}
        and math.isfinite(a['to_SI']) and a['to_SI'] > 0 for a in axes[:2]
    ):
        factor = axes[0]['to_SI'] * axes[1]['to_SI']
    return {'crs':c.to_string(), 'crs_wkt':c.to_wkt(), 'epsg':c.to_epsg(),
            'axis_units':axes, 'pixel_area_factor_m2':factor}


def raster_audit(path, root, full):
    with rasterio.open(path) as src:
        t = src.transform
        rec = {'path':path.relative_to(root).as_posix(), 'driver':src.driver,
               'width':src.width, 'height':src.height, 'count':src.count,
               'bounds':list(src.bounds), 'transform':list(t)[:6], 'resolution':list(src.res),
               'dtypes':list(src.dtypes), 'nodata':list(src.nodatavals),
               'block_shapes':src.block_shapes, 'tags':src.tags(), 'files_used_by_driver':src.files,
               'tag_namespaces':{ns:src.tags(ns=ns) for ns in src.tag_namespaces() if ns not in {'DERIVED_SUBDATASETS'}},
               'warnings':[], 'bands':[]}
        rec.update(crs_record(src.crs))
        if src.crs is None:
            rec['warnings'].append('Missing CRS; cannot locate or co-register.')
        elif not CRS.from_user_input(src.crs).is_projected:
            rec['warnings'].append('Non-projected CRS; no metric pixel area or distance is inferred.')
        if any(v is None for v in src.nodatavals):
            rec['warnings'].append('One or more bands lack a NoData value; inspect mask flags and data provenance.')
        if t.b or t.d:
            rec['warnings'].append('Rotated/sheared grid; preview uses the full affine transform.')
        factor = rec['pixel_area_factor_m2']
        pixel_area = abs(t.a*t.e-t.b*t.d)*factor if factor else None
        rec['projected_pixel_area_m2'] = pixel_area
        wins = sample_windows(src.width,src.height)
        rec['sampling'] = {'method':'native-resolution distributed windows; descriptive, not random',
                           'windows_xywh':[list(w.flatten()) for w in wins],
                           'overview_use':'none for statistics; overviews may be used for display'}
        for b in src.indexes:
            arrays = [src.read(b,window=w,masked=True).reshape(-1) for w in wins]
            arr = np.ma.concatenate(arrays)
            scale, offset = float(src.scales[b-1]), float(src.offsets[b-1])
            band = {'band':b, 'description':src.descriptions[b-1], 'unit':src.units[b-1],
                    'scale':scale, 'offset':offset, 'tags':src.tags(b),
                    'mask_flags':[v.name for v in src.mask_flag_enums[b-1]],
                    'colorinterp':src.colorinterp[b-1].name, 'overviews':src.overviews(b)}
            band.update(summarize_array(arr,scale,offset))
            if full:
                band.update(exact_stats(src,b,scale,offset))
            frac = band.get('full_valid_fraction',band['sample_valid_fraction'])
            band['valid_area_is_exact_pixel_count'] = bool(full)
            band['projected_valid_area_m2' if full else 'sample_estimated_projected_valid_area_m2'] = frac*src.width*src.height*pixel_area if pixel_area else None
            rec['bands'].append(band)
        return rec


def alignment(records):
    ref = next((r for r in records if Path(r['path']).name.lower() == 'wv2_agb_wdrvi_masked.tif'),None)
    if not ref:
        return {'reference':None,'comparisons':[]}
    from affine import Affine, TransformNotInvertibleError
    a = Affine(*ref['transform'])
    comparisons = []
    for r in records:
        same_crs = bool(ref['crs_wkt'] and r['crs_wkt'] and CRS.from_wkt(ref['crs_wkt']).equals(CRS.from_wkt(r['crs_wkt'])))
        t = Affine(*r['transform'])
        same_basis = np.allclose([a.a,a.b,a.d,a.e],[t.a,t.b,t.d,t.e],rtol=0,atol=1e-8)
        try:
            col,row = (~a)*(t.c,t.f) if same_crs else (None,None)
            aligned = same_crs and same_basis and np.allclose([col,row],np.rint([col,row]),rtol=0,atol=1e-6)
        except (ValueError, ZeroDivisionError, TransformNotInvertibleError):
            col = row = None
            aligned = False
        comparisons.append({'path':r['path'],'same_crs':same_crs,
                            'same_pixel_basis':bool(same_basis),'origin_offset_reference_pixels':[col,row],
                            'same_grid_lattice':bool(aligned),
                            'identical_extent_and_grid':bool(aligned and r['width']==ref['width'] and r['height']==ref['height'] and np.allclose(list(a)[:6],list(t)[:6],rtol=0,atol=1e-8))})
    return {'reference':ref['path'],'comparisons':comparisons,
            'note':'Aligned lattices may have different extents and valid masks; this is not a valid-overlap test.'}


def xy_lines(geom):
    if geom.geom_type == 'Polygon':
        yield np.asarray(geom.exterior.coords)
        for ring in geom.interiors:
            yield np.asarray(ring.coords)
    elif geom.geom_type in {'LineString','LinearRing'}:
        yield np.asarray(geom.coords)
    elif hasattr(geom,'geoms'):
        for g in geom.geoms:
            yield from xy_lines(g)


def make_plots(root,out,rasters,vectors,geometries,errors,label):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator
    title_prefix = (label + " | ") if label else ""
    plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],
                         'mathtext.fontset':'cm','font.size':9,'pdf.fonttype':42})
    located = [r for r in rasters if r.get('crs_wkt')]
    n = len(vectors) + 1
    fig,axes = plt.subplots(math.ceil(n/2),2,figsize=(12,4.0*math.ceil(n/2)),squeeze=False,constrained_layout=True)
    for ax in axes.flat:
        ax.set_xlabel('Longitude (degrees)'); ax.set_ylabel('Latitude (degrees)')
        ax.grid(alpha=.2); ax.ticklabel_format(useOffset=False,style='plain')
    panels = [(None,axes.flat[0])] + list(zip(vectors,list(axes.flat)[1:]))
    colors = {'AGB':'#bb5a24','Masked mosaic':'#358c9a','Other raster':'#a9acb1'}
    for v,ax in panels:
        for r in located:
            try:
                from affine import Affine
                t=Affine(*r['transform']); w,h=r['width'],r['height']
                coords=[]
                for start,end in [((0,0),(w,0)),((w,0),(w,h)),((w,h),(0,h)),((0,h),(0,0))]:
                    for f in np.linspace(0,1,21):
                        coords.append(t*(start[0]+f*(end[0]-start[0]),start[1]+f*(end[1]-start[1])))
                trans=Transformer.from_crs(r['crs_wkt'],'EPSG:4326',always_xy=True)
                poly=transform_geometry(trans.transform,Polygon(coords))
                name=r['path'].lower()
                group='AGB' if 'agb' in name else 'Masked mosaic' if 'mosaic_masked' in name else 'Other raster'
                for line in xy_lines(poly):
                    ax.plot(line[:,0],line[:,1],color=colors[group],lw=.6,alpha=.55)
            except Exception as exc:
                errors.append({'stage':'coverage_raster_plot','path':r['path'],'error':str(exc)})
        if v and v.get('crs_wkt'):
            try:
                trans=Transformer.from_crs(v['crs_wkt'],'EPSG:4326',always_xy=True)
                for g in geometries.get(v['path'],[]):
                    for line in xy_lines(transform_geometry(trans.transform,g)):
                        ax.plot(line[:,0],line[:,1],color='#302a65',lw=.45)
            except Exception as exc:
                errors.append({'stage':'coverage_vector_plot','path':v['path'],'error':str(exc)})
        ax.set_title(Path(v['path']).name if v else 'Raster extents (bounding footprints only)')
        if v and not v.get('crs_wkt'):
            ax.text(.5,.5,'Vector not located: missing CRS',transform=ax.transAxes,ha='center')
        lo,hi=ax.get_ylim(); c=math.cos(math.radians((lo+hi)/2))
        if c > .01:
            ax.set_aspect(1/c)
    for ax in list(axes.flat)[n:]: ax.set_visible(False)
    axes.flat[0].legend(handles=[Line2D([0],[0],color=c,label=k) for k,c in colors.items()],fontsize=8)
    fig.suptitle(title_prefix+'Stage 00 coverage check\nNo platform or channel meaning assigned')
    fig.savefig(out/'coverage_overview.png',dpi=180); plt.close(fig)
    targets=[r for r in rasters if 'agb' in r['path'].lower() or 'mosaic_masked' in r['path'].lower()]
    if not targets:
        return
    fig,axes=plt.subplots(math.ceil(len(targets)/2),2,figsize=(12,4.5*math.ceil(len(targets)/2)),squeeze=False,constrained_layout=True)
    for r,ax in zip(targets,axes.flat):
        with rasterio.open(root/r['path']) as src:
            ratio=min(1,800/max(src.width,src.height)); h=max(1,round(src.height*ratio)); w=max(1,round(src.width*ratio))
            arr=src.read(1,out_shape=(h,w),masked=True,resampling=Resampling.nearest).astype('float64')
            arr=np.ma.masked_invalid(arr*src.scales[0]+src.offsets[0])
            t=src.transform*src.transform.scale(src.width/w,src.height/h)
            xx,yy=np.meshgrid(np.arange(w+1),np.arange(h+1))
            x=t.a*xx+t.b*yy+t.c; y=t.d*xx+t.e*yy+t.f
            v=arr.compressed()
            if v.size:
                low,high=np.quantile(v,[.02,.98])
                if low == high:
                    low,high=float(v.min()),float(v.max())
                if low == high: high=low+1
                im=ax.pcolormesh(x,y,arr,shading='flat',cmap='viridis',vmin=low,vmax=high,rasterized=True)
                fig.colorbar(im,ax=ax,label=src.units[0] or 'Scaled values; units unconfirmed',shrink=.75)
            else:
                ax.text(.5,.5,'No finite valid pixels in preview',transform=ax.transAxes,ha='center')
            ax.set_facecolor('#e6e6e6'); ax.set_aspect('equal'); ax.ticklabel_format(useOffset=False,style='plain')
            ax.set_title(Path(r['path']).stem+'\nBand 1; individual 2-98% display limits',fontsize=9)
            ax.set_xlabel('Native CRS x'); ax.set_ylabel('Native CRS y')
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    for ax in list(axes.flat)[len(targets):]: ax.set_visible(False)
    fig.suptitle(title_prefix+'Product previews | Gray = masked/invalid; valid zeros retained\nDisplay only: overview/resampling artifacts are possible')
    fig.savefig(out/'product_previews.png',dpi=180); plt.close(fig)


def write_csv(path,rows):
    if not rows:
        path.write_text('',encoding='utf-8'); return
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for row in rows:
            w.writerow({k:json.dumps(clean(v),ensure_ascii=False) if isinstance(v,(dict,list,tuple)) else v for k,v in row.items()})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path.cwd(),help='Existing SiltShuffle data directory')
    parser.add_argument('--out',type=Path,help='NEW output directory; default results/00_audit_UTC_TIMESTAMP')
    parser.add_argument('--full-stats',action='store_true',help='Scan all native raster pixels for exact valid counts, min, max and mean')
    parser.add_argument('--sha256',action='store_true',help='Hash all input files; may be slow for large TIFFs')
    parser.add_argument('--no-plots',action='store_true')
    parser.add_argument('--label',default='',help='Optional figure prefix, e.g. SYNTHETIC TEST DATA')
    args=parser.parse_args(); root=args.root.expanduser().resolve()
    if not root.is_dir(): parser.error(f'Input directory does not exist: {root}')
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out=args.out.expanduser().resolve() if args.out else root/'results'/('00_audit_'+stamp)
    if out.exists(): parser.error('Output directory already exists. Use a new path to preserve previous results.')
    out.mkdir(parents=True)
    files=inventory(root,out,args.sha256)
    rasters=[]; vectors=[]; geometries={}; errors=[]
    for entry in files:
        p=root/entry['path']
        if p.suffix.lower() not in RASTER_SUFFIXES|{'.shp'}: continue
        print(f"Reading {entry['path']}",flush=True)
        try:
            if p.suffix.lower() in RASTER_SUFFIXES:
                rasters.append(raster_audit(p,root,args.full_stats))
            else:
                rec,geoms=audit_vector(p,root); vectors.append(rec); geometries[rec['path']]=geoms
        except Exception as exc:
            errors.append({'stage':'read','path':entry['path'],'error':f'{type(exc).__name__}: {exc}'})
    if not rasters and not vectors:
        errors.append({'stage':'inventory','error':'No readable TIFF or SHP datasets found; check --root.'})
    names={e['path'].lower() for e in files}
    orphans=[e['path'] for e in files if Path(e['path']).suffix.lower() in {'.dbf','.shx','.prj'} and str(Path(e['path']).with_suffix('.shp')).lower() not in names]
    metadata=[]
    for e in files:
        p=root/e['path']
        if p.suffix.lower() in {'.xml','.prj','.cpg','.txt','.md'}:
            with p.open('r',encoding='utf-8',errors='replace') as f: content=f.read(100_001)
            metadata.append({'path':e['path'],'text':content[:100_000],'truncated':len(content)>100_000})
    if not args.no_plots:
        try: make_plots(root,out,rasters,vectors,geometries,errors,args.label)
        except Exception as exc: errors.append({'stage':'plots','error':f'{type(exc).__name__}: {exc}'})
    env={'python':sys.version,'platform':platform.platform(), 'packages':{p:importlib.metadata.version(p) for p in ['numpy','rasterio','fiona','shapely','pyproj','matplotlib']},'GDAL':rasterio.__gdal_version__}
    data={'audit_version':VERSION,'created_utc':datetime.now(timezone.utc).isoformat(),
          'root':str(root),'output':str(out),'options':vars(args),'environment':env,
          'script_sha256':{p.name:sha256(p) for p in [Path(__file__),Path(__file__).with_name('vector_audit.py')]},
          'inventory':files,'rasters':rasters,'vectors':vectors,'alignment_to_AGB':alignment(rasters),
          'orphan_sidecars':orphans,'metadata_text':metadata,'errors':errors,
          'interpretation':['Geometry semantics, platform domain, product units and study site require review.',
          'Quick-mode valid areas/ranges are sample estimates, not exact counts or uncertainty bounds.',
          'Valid zeros are retained; declared NoData and masks are honored. Undocumented sentinels require provenance.',
          'No channels, domain masks, distances, concentration, biomass units or tidal datum are inferred.']}
    (out/'audit.json').write_text(json.dumps(clean(data),indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    write_csv(out/'inventory.csv',files)
    write_csv(out/'raster_summary.csv',[{'path':r['path'],'crs':r['crs'],'width':r['width'],'height':r['height'],'resolution':r['resolution'],'nodata':r['nodata'][b['band']-1],**b} for r in rasters for b in r['bands']])
    write_csv(out/'vector_summary.csv',vectors)
    lines=['SiltShuffle Stage 00 audit',f'Created UTC: {data["created_utc"]}',f'Input: {root}',
           f'Primary rasters read: {len(rasters)}',f'Shapefile datasets read: {len(vectors)}',f'Read/plot errors: {len(errors)}',
           'Statistics: '+('native full scan plus window sample quantiles' if args.full_stats else 'distributed native windows; approximate descriptive coverage'),
           'Source data opened read-only. No geometry repair or raster rewrite performed.',
           '\nReview first: coverage_overview.png, product_previews.png, audit.json.',
           '\nUnresolved before Stage 01:',
           '1. Are line features channel centerlines, banks, or marsh perimeter?',
           '2. Which polygons represent physical platforms, and what do holes represent?',
           '3. Does mapped channel coverage extend beyond the proposed reporting boundary?',
           '4. Confirm AGB units, scale/offset, acquisition dates and retrieval method.',
           '5. Confirm species product meanings, units, valid masks and sum constraints.',
           '6. Confirm study site from coordinates; filenames alone do not verify it.',
           '7. No DEM is required for geometry; elevation-controlled vegetation analysis remains conditional.',
           '\nOrphan sidecars (not automatically errors):',*orphans,'\nRead/plot errors:',*[json.dumps(e) for e in errors]]
    (out/'report.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    bundle=out/'audit_return.zip'
    with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.is_file() and p != bundle: z.write(p,p.name)
    print(f'\nFinished. Return this report bundle:\n{bundle}\nErrors: {len(errors)}')
    return 2 if errors else 0

if __name__=='__main__':
    sys.exit(main())
