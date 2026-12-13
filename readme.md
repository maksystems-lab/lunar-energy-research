# Spatial Analysis of Solar Visibility and Permanently Shadowed Regions at the Lunar South Pole

**Author:** Mohsin Akram Khan  
**Affiliation:** B.Tech Energy Engineering, IIT Delhi Abu Dhabi  
**Status:** Independent preliminary research project, December 2026

## Research Objective

To investigate the spatial distribution, scarcity and fragmentation of highly illuminated regions at the lunar south pole and assess their potential relevance to solar powered surface operations.

## Datasets

The study uses two publicly available NASA Lunar Reconnaissance Orbiter LOLA products:

- AVGVISIB_85S_060M_201608.tiff
- LPSR_85S_060M_201608.tiff

Data source: https://pgda.gsfc.nasa.gov/products/69

Both datasets have a nominal spatial resolution of 60 m and a lunar polar stereographic projection.

Solar visibility represents the proportion of simulated timesteps during which any portion of the solar disc is visible from a given location.

## Methodology

1. Inspection of raster metadata, scaling factors, missing values and coordinate reference systems.
2. Validation of spatial alignment between both raster products.
3. Geographical masking to restrict the analysis to 85°S through 90°S.
4. Statistical and percentile analysis of solar visibility.
5. Quantification of permanently shadowed regions.
6. Threshold analysis for highly illuminated terrain.
7. Connected component analysis using eight neighbour connectivity.
8. Extraction of candidate region coordinates and projected areas.
9. Geographical comparison with previously published lunar illumination studies.

The analysis was implemented using Python, NumPy, Rasterio, Matplotlib, SciPy and PyProj.

## Results

| Parameter | Result |
|---|---:|
| Valid illumination pixels | 20,085,968 |
| Mean solar visibility | 20.5236% |
| Median solar visibility | 20.972% |
| Maximum solar visibility | 88.444% |
| Standard deviation | 14.3246 percentage points |
| 95th percentile | 42.988% |
| 99th percentile | 47.240% |
| Permanent shadow fraction | 11.028% |
| Projected PSR area | 7,974.324 km² |
| Connected regions above 70% visibility | 95 |
| Largest connected region | 39,600 m² |

### High Visibility Thresholds

| Threshold | Pixels | Projected area |
|---|---:|---:|
| Above 50% | 50,384 | 181.3824 km² |
| Above 60% | 1,479 | 5.3244 km² |
| Above 70% | 231 | 0.8316 km² |
| Above 80% | 19 | 0.0684 km² |
| Above 90% | 0 | 0 km² |

Only approximately 0.00115% of valid polar cap pixels exceeded 70% solar visibility. The 231 favourable pixels formed 95 connected regions, of which 45 consisted of isolated pixels.

The maximum solar visibility of 88.444% occurred at approximately 89.4749°S, 222.5569°E.

### Generated Figures

**Solar visibility distribution**

![Solar visibility](outputs/01_illumination_map.png)

**Permanently shadowed regions**

![Permanent shadow](outputs/02_permanent_shadow_map.png)

**Illumination histogram**

![Histogram](outputs/03_illumination_histogram.png)

**Highly illuminated locations**

![Candidate locations](outputs/05_high_visibility_locations.png)

**Comparison with published candidate locations**

![Literature comparison](outputs/06_literature_comparison.png)

## Literature Comparison

Three candidate locations were compared with locations reported by Gläser et al. (2018) near Shackleton crater and Connecting Ridge.

The calculated geographical separations were 21.51 m, 34.96 m and 22.48 m.

These results support the geographical consistency of the analysis, although differences in spatial resolution, modelling assumptions and shared LOLA data provenance prevent this comparison from constituting fully independent validation.

## Limitations

The analysis uses existing modelled illumination products and does not independently simulate solar illumination.

Five undocumented PSR class values were excluded from permanent shadow classification. An additional 44,754 pixels had zero decoded solar visibility outside classified permanent shadow regions. The cause of this discrepancy has not been established.

Solar visibility does not directly measure irradiance, electrical power generation or continuous darkness duration.

The calculated areas represent projected pixel areas. Terrain slope, surface roughness, accessibility, equipment elevation and landing safety were not evaluated.

The candidate regions therefore represent preliminary spatial screening rather than verified infrastructure or landing sites.

## Reproducing the Analysis

Download the two input datasets from the NASA source listed above and place them in the directory specified in analysis.py.

Install the dependencies:

`python -m pip install -r requirements.txt`

Run:

`python analysis.py`

The generated figures and candidate region data are saved in the outputs directory.

## References

1. NASA Goddard Space Flight Center. Lunar Polar Illumination Products. https://pgda.gsfc.nasa.gov/products/69

2. Mazarico et al. (2011). Illumination conditions of the lunar polar regions using LOLA topography. Icarus. https://doi.org/10.1016/j.icarus.2010.10.030

3. Gläser et al. (2018). Illumination conditions at the lunar poles: Implications for future exploration. Planetary and Space Science. https://doi.org/10.1016/j.pss.2017.07.006

## Research Status

Preliminary undergraduate research. Not peer reviewed.