# Estimating basin length L for exponential sediment decay on marsh platforms

A/P_w, the platform area per unit length of supply bank, is a defensible network estimate of the basin length L in the decay law of [Duran Vinent et al. 2021](https://doi.org/10.1016/j.oneear.2021.02.013). It follows that law's derivation more closely than the field shortcuts used by its authors and by [Lester et al. 2025](https://doi.org/10.31223/x5pf4m). Its weakness is the one [Marani et al. 2003](https://doi.org/10.1029/2001wr001051) found for Hortonian measures in general: an areal average hides the branching, meandering and basin shape that set real overmarsh flow paths.

## Length scales in each source

| Source | Decay length | Meaning of L | How L is obtained |
|---|---|---|---|
| [Fagherazzi et al. 2013](https://doi.org/10.1186/2192-1709-2-3) | U h / w_s (from their Eq. 5) | none | flow velocity U and depth h over the marsh, settling velocity w_s |
| [Duran Vinent et al. 2021](https://doi.org/10.1016/j.oneear.2021.02.013) | b L Δz / (T w_f), b ≈ 1.5 | channel bank to watershed divide; Δz is the tidal range | field data sets: the maximum distance to a channel reported in each; model: a strip between two channels |
| [Lester et al. 2025](https://doi.org/10.31223/x5pf4m) (preprint) | β L δ / (T w_s), β ≈ 3, δ = Δz/2 | channel to basin divide, midway between two channels | one value per site, from channel spacing on published maps, or else the maximum distance reported (about 20 to 350 m) |
| [Marani et al. 2003](https://doi.org/10.1029/2001wr001051); [D'Alpaos et al. 2007](https://doi.org/10.1029/2006jf000537) | no closed form | flow-path length ℓ from each point to its channel; ℓ_max from channel to divide | steepest-descent paths on the Poisson free-surface field of [Rinaldo et al. 1999](https://doi.org/10.1029/1999wr900237) (not read in full) |
| This poster | L_j = A_j / P_w,j | platform area served per unit supply bank | mapped network: 82 m for the whole marsh, 102 m and 61 m in Locations 1 and 2 |

The Fagherazzi decay length contains no basin length. Concentration falls as exp(−w_s x / (U h)) with distance x from the creek bank or marsh edge, so the scale comes from local flow rather than from the network.

## Why A/P_w suits the Duran Vinent law

Duran Vinent et al. obtain L by imposing zero flux at the watershed divide, which makes the tidal discharge per unit bank width scale as Δz L / T; the decay length then scales with that discharge divided by the settling velocity. The water crossing a unit length of bank each tide fills the platform area that drains to it, so for an arbitrary planform the natural generalization of L is drained area per unit bank length, and A/P_w is the network average of exactly that. For parallel channels it equals the channel-to-divide distance, 1/(2D) with D the Hortonian drainage density. Marani et al. give the mean unchanneled length of an idealized rectangular basin with a central channel as 1/(4D), so this distance is twice that mean. The field shortcuts in both papers, the farthest sampled distance or the channel spacing read off a map, estimate the same quantity from a single transect or map reading. Our values fall inside the 20 to 350 m range of the Lester et al. sites.

## Where it falls short

Across Venice Lagoon watersheds, Marani et al. found Hortonian drainage density nearly constant while the mean unchanneled length computed along hydrodynamic flow paths was poorly related to it, and they proposed the flow-path measure instead. D'Alpaos et al. model deposition along such paths, plot it against ℓ/ℓ_max, and note that deposition cannot be treated as a function of distance from the creek alone. Our straight-line distance d and box-average L inherit both limits. The estimator also sets the size of the within-box spread. Taking L as a far-field distance, as the field shortcuts do, would roughly double it (the 90th percentile of d is 2.2 L in Location 1 and 1.8 L in Location 2) and would shrink C75/C25 from 9.2 and 7.4 to about 2.8 and 3.

## Recommendation

Keep A/P_w on the poster as the network estimate of the Duran Vinent L, state its parallel-channel equivalence, and name flow-path lengths and ℓ/ℓ_max as the next step.

Coverage: Except D'Alpaos et al. 2007, read from the PDF supplied, the papers came to me as an automatic summary of their full text rather than the text itself, and the Lester et al. supplementary tables were partly garbled in that summary, so check exact values against the papers before reusing them. Rinaldo et al. 1999 was not read.
