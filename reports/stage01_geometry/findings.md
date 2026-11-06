# Stage 01 geometry comparison and boundary-distance pilot

Real vector data have now been inspected and processed. This stage establishes
which mapped footprints differ, repairs invalid geometries on derived copies,
and demonstrates distance calculations on one stable small component. The
interpretation of every mapped edge as a tidal-channel bank remains unresolved.

## Main findings

| Source polygon version | Source features | Invalid before repair | Repaired union area km² | Union polygon parts |
| --- | ---: | ---: | ---: | ---: |
| marshAreaPolygon | 257 | 21 | 30.677244 | 191 |
| marshAreaPolygonSmall | 235 | 15 | 24.148039 | 186 |
| marshAreaPolygonMerge | 1 | 1 | 30.677244 | 191 |
| marshAreaPolygonMergeSmaller | 1 | 1 | 30.677244 | 191 |

These are mapped-polygon areas, not yet validated physical analysis domains.
The two Merge .shp files are byte-identical. Their names therefore do not
identify distinct geometries in this delivery. The repaired merged footprints
agree with the repaired full footprint within coordinate-roundoff effects
(the directional overlay difference is about 9e-6 m²).

Small is a subset of Full: it omits 6.529206 km², or 21.2835%, and adds no area.
The difference is concentrated in the south, with additional omissions
elsewhere. This is a domain change, not simply a cleaner version of identical
coverage. The rationale for those edits is not established by the metadata.

## What repair changed

All saved repaired geometries are valid. The linework and structure methods
produce zero per-feature symmetric-difference area for these inputs. The
largest numeric area change in any repaired feature is below 6e-8 m².
Those comparisons do not make the invalid source's numeric area a reliable
reference in general; here they show that the repairs do not add measurable
mapped area at the working scale.

Ring representation changes substantially: full-source feature-level hole
count changes from 12 to 72, and Small changes from 11 to 54. After unioning
adjacent features, the corresponding hole counts are 12 and 11. These are
topological representation counts, not observations of new ponds or channels.
No lower-dimensional remnants were produced in this dataset. Union polygon
parts are geometric components, not confirmed hydrologic units.

Stage 00 excluded invalid features from its metric sums, so those earlier
sums were incomplete. In particular, its zero area for a merged dataset meant
that its sole invalid feature had been excluded, not that the mapped area
was zero. The present table measures the repaired union of all supplied
polygonal features.

## What the line file represents

The line layer has 781 features. Its only closed feature, zero-based FID 763,
is a five-vertex axis-aligned rectangle surrounding and disjoint from the full
polygon footprint. This external frame has a perimeter of 46.196 km; the
raw line sum is 705.122 km. It is flagged and excluded from the no-frame
diagnostic, while the original file remains unchanged.

Without the frame, unique noded line length is 658.925 km. At 1 mm diagnostic
precision, 99.2178% of this line length coincides with the repaired full
polygon boundary. Tests at 1 cm and 10 cm give the same overall conclusion.
Metadata also records FeatureToPolygon from marshAreaLine to marshAreaPolygon,
dated 16 January 2024.

Together, the overlap and lineage show that this is principally polygon
boundary linework. It cannot be treated as an independently mapped channel
centerline network, and its length cannot define the centerline drainage
density required for matched parallel-channel controls. Geometry alone does
not distinguish tidal banks, upland margins, pond edges and closure segments.
Precision-grid operations were used for diagnostics only; saved repaired
geometry and the distance calculation use unsnapped vector coordinates.

## Pilot selection and measured distances

The selected component is full-source FID 69 (zero-based; not the Id attribute),
with vector area 96,969.848 m², approximately 9.697 hectares. It is valid without
repair, corresponds to a standalone full-union Polygon, and has no detected
intersection with other repaired source features. It lies approximately
2,392 m from the full footprint's bounding rectangle. It matches Small FID 48
exactly; merged-version coordinates differ by only about 3.8e-9 m in Hausdorff
distance. Repaired-part indices are recorded separately in pilot_selection.json
because unioning can reorder parts.

This is a computational test candidate, not a representative sample of NIWB
or a confirmed complete physical basin. Distance means Euclidean distance
from an interior sample point to the nearest segment of this polygon's mapped
boundary. It is not yet verified distance to a tidal-channel bank.

| Grid m | Centre-sampled area m² | Area error % | Mean distance m | Sampled maximum m | Support components 4 / 8 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5 | 96,963.75 | -0.00629 | 25.1413 | 79.9492 | 1 / 1 |
| 1 | 96,926 | -0.04522 | 25.1510 | 79.8462 | 1 / 1 |
| 2 | 97,024 | 0.05584 | 25.1257 | 79.5904 | 1 / 1 |
| 5 | 96,925 | -0.04625 | 25.1494 | 79.8462 | 2 / 1 |

At 0.5 m, the median distance is 21.1742 m and the 90th percentile is 54.3061 m.
The maximum is over sampled pixel centres, not the exact continuous-domain
maximum. Mean distances vary by approximately 0.0254 m across these grids.
Stable summaries for this small candidate do not establish convergence of
network-wide or sediment-model results.

The second component at 5 m under four-neighbour connectivity is one isolated
25 m² pixel. This is a discretization sensitivity, not evidence of physical
fragmentation. These connectivity checks refer to the pilot support mask,
not to low-supply patches; no q threshold has been applied.

## Reproducibility and remaining work

Nine focused synthetic tests passed. All original input-file SHA-256 checksums
were unchanged after the run. Saved GeoPackage geometries were checked for
validity; GeoTIFF CRS, metre units, NoData, valid counts and stored-value means
were checked against the summaries. The two figures were visually inspected.

Generated spatial files are in results/01_geometry_review after unpacking the
delivery. This report folder contains the smaller tables, provenance and
inspection figures suitable for a later Git commit. The source datasets
remain external inputs; Stage 00 files are unchanged.

The next scientific step is to verify the selected component's boundary roles
using source documentation or an independent suitable basemap, then define
which edges are sediment sources and which are divides or non-tidal margins.
Only after that decision should d be interpreted as channel distance and S(d)
and q be computed. Geometry can advance without a DEM; elevation-controlled
vegetation associations remain conditional. AGB and species grids still need
alignment before any pixelwise vegetation comparison.

## Implementation references

- https://shapely.readthedocs.io/en/stable/reference/shapely.make_valid.html
- https://shapely.readthedocs.io/en/stable/strtree.html
