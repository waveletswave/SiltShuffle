# Stage 00 data audit findings

The first real-data audit completed successfully on 5 November 2026. It read
41 TIFF datasets and five shapefile datasets without read or plot errors.
This checkpoint records data intake and unresolved issues before geometry
repair or distance calculations.

## Confirmed metadata

All 41 rasters have 0.5 m pixels and a CRS equivalent to EPSG:32617
(WGS 84 / UTM zone 17N). All five shapefiles also report EPSG:32617.
The four masked class mosaics share dimensions of 12,327 × 26,890 pixels.
AGB has dimensions of 12,327 × 28,644 pixels and extends farther south.
The 41 TIFF files total 14,873,844,539 bytes; tiles and mosaics represent related
products, not 41 independent observations.

## Polygon validity

| Dataset | Features | Invalid features |
| --- | ---: | ---: |
| marshAreaLine | 781 | 0 |
| marshAreaPolygon | 257 | 21 |
| marshAreaPolygonMerge | 1 | 1 |
| marshAreaPolygonMergeSmaller | 1 | 1 |
| marshAreaPolygonSmall | 235 | 15 |

Reported invalidity examples are ring self-intersections. Each merged file
contains a single MultiPolygon with 191 parts and 11 holes. Because the entire
feature is invalid, the audit excludes it from metric sums: the reported zero
area is a placeholder sum with zero measured valid features, not zero marsh
area. Other polygon area sums omit invalid features and must not be used as
complete platform areas. No repairs were performed.

The orphan `marshAreaPolygon_.dbf` is recorded separately; the five listed SHP
basenames each have SHP, SHX, DBF and PRJ sidecars.

## Line meaning

Embedded metadata records FeatureToPolygon from `marshAreaLine` to
`marshAreaPolygon` on 16 January 2024. The overview also shows a rectangular
outer line. These observations support examining boundary/closure content
before assigning a channel role; they do not establish the meaning of every
line. The summed line length of approximately 705 km is not an accepted
channel-centerline length and cannot yet define drainage density.

## Raster alignment

The four masked mosaics share one grid but do not align to the AGB pixel
lattice. Their upper-left origin is approximately 0.271777 m east and
0.356008 m north of the AGB upper-left origin. In AGB pixel coordinates this
is +0.543554 columns and -0.712016 rows. This describes a grid-origin
difference, not an independently measured geolocation error. Later pixelwise
comparisons need an explicit target grid, suitable resampling and a common
valid-data mask. Reprojection has not yet been performed.

## Product interpretation and sampling

AGB and masked class products have no band units in the inspected metadata;
scale is 1 and offset is 0. Class samples are within 0–1, consistent with but
not sufficient to verify fractional-cover definitions. AGB units, acquisition
provenance and retrieval validation still need confirmation.

The run used 25 distributed 64 × 64 native-resolution sample windows per band,
not full pixel statistics. Sample means, ranges and area estimates must not
be treated as exact site-wide summaries. Values already stored in TIFF tags
are retained as source metadata, not independently validated full statistics.

The Shapely deprecation messages concern the transform API used for plotting.
They did not stop this run; read/plot errors are zero. Source-code modernization
can be recorded in a later commit without changing this baseline.

## Next step

Inspect the source linework and polygon variants, identify artificial closure
edges and actual channel banks, then assess geometry repair on derived copies
with area/topology comparisons. Select one defensible complete pilot platform
before calculating distances. Do not use all polygon boundaries or the
biomass-valid mask automatically as the channel/domain definition.

The PNGs are inspection plots with independent display limits. They are not
publication figures or evidence that the physical domain has been validated.
