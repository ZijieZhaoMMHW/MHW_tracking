# Heatwave Tracking and Normalizing

[**ExtremeTracker**](https://github.com/ZijieZhaoMMHW/ExtremeTracker) brings the surface tracking and spatial normalization methods in this repository to both MATLAB and Julia. It also tracks subsurface marine heatwaves on regular grids and the native ECCO grid. [Explore the worked examples](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Examples).

This package provides methods to track and normalize heatwave (HW) objects. It enables the identification, tracking, and unification of extreme events across spatial and temporal scales.
By mapping multiscale HW events into a unified structural framework, this method allows direct comparison of event dynamics.
Its applications are not limited to HWs and MHWs, but can also be extended to other extremes such as precipitation and drought.

## Tracking - `mhwtrack.m`  
The tracking method to identify and track spatially contiguous extremes that allows nonuniform lon-lat grids.
```
%Example
tracks = mhwtrack(hw_ts, lon_used, lat_used, nums);
```
Here, `lon_used` and `lat_used` are 1D vectors representing the longitudes and latitudes of the input data, respectively. `hw_ts` is a 3D binary field [lon, lat, time], where a value of 1 indicates the presence of a temperature extreme event and 0 indicates its absence. `nums` defines the minimum number of pixels required for a detected object. The output `tracks` contains the spatiotemporal trajectories of tracks.

## Normalizing - `spn.m`  
Analyzing track entities as sequences of moving objects from a composite perspective is substantially more challenging than interpreting fixed-grid outputs, as each event exhibits distinct spatiotemporal dynamics, with evolving shapes, sizes, and durations. To overcome this issue, we develop a normalization method that scales the entities in space and time so that they can be more directly compared. To compare the spatiotemporal evolution of individual tracks, we normalize their shapes to fit within a unit circle (radius = 1) and standardize their durations from t=0 (onset) to t=1 (end). Specifically, we first compute the centroid of each track at every time step and identify the maximum distance (r) from these centroids to their outermost boundaries over the event's entire lifespan. Subsequently, we reposition each object by translating all grid points so that the centroid aligns with the origin, and scale spatial dimensions uniformly by a factor 1/r to constrain the maximum radius within unity. For atmospheric heatwaves, the temperature field can cover both land and ocean.
```
%Example
[radius_s,sst_sp,sst_spn_full,x_full,y_full]=spn(tracks,lon_used,lat_used,data_anom,1);
``` 

Examples of an output  
![HW Morphological](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/main/mhwvsmhw_dist7.gif)

## Smoothing
Spatial incoherence is commonly observed in extreme events identified from raw data. Therefore, spatial smoothing is typically applied to refine connected extreme objects in 2D maps. This step helps regularize object shapes while removing fragmented small-scale features, making subsequent tracking more meaningful and practically applicable. An example of this process at a given spatial scale can be found in this [example](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/main/example_used.m).

![HW Morphological](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/main/KNN_test.png)

## Examples

- [January 2013 Australian heatwave](examples/AustraliaHW) — visualize the daily HW and normalize the temperature anomalies within 2R using `spn.m`.
- [Two Tasman Sea marine heatwaves](examples/TasmanSea) — plot the daily objects and their spatial distributions.
- [Tracking and normalizing marine heatwaves](example.md) — work through the original example.

[![January 2013 Australian heatwave in geographical and event-centred coordinates](examples/AustraliaHW/figures/australia_hw.png)](examples/AustraliaHW)

## Quirks
Based on my current experiences, some quirks can happen during trackings.

1. Even after spatial smoothing, some patches smaller than the smoothing scale can still show up. The `nums` parameter lets you set the minimum number of connected grid cells a patch needs before it can be tracked. For example, [Sun et al. (2023)](https://doi.org/10.1016/j.pocean.2022.102947) used 5° KNN smoothing on a 0.25° grid and then dropped patches with fewer than 441 connected grid cells, or `(5 / 0.25 + 1)²`. You can see the cutoff in [their code](https://github.com/cindyisok/MHWTracking/blob/60781455b95a2f5b2ff7d816682861db37a51cf9/code/conn.m#L7-L16).

   This matters because 441 cells on a regular latitude–longitude grid cover more ocean near the equator than at higher latitudes. So near the equator, a patch has to be physically larger to make the cut. That’s worth keeping in mind when looking at the large equatorial events in [Sun et al. (2023)](https://doi.org/10.1016/j.pocean.2022.102947) and [Zhang et al. (2026)](https://doi.org/10.1038/s41612-026-01592-5), alongside differences in local ocean dynamics.

   A similar issue could come up in dynamic perspective. [Zhao et al. (2026)](https://doi.org/10.1038/s41598-026-40354-4) found that advection dominates at many individual grid cells, yet they counted fewer advection-driven events than surface-heat-flux-driven events. As advection tends to produce smaller, more isolated patches, a size cutoff could leave quite a few of them out of the track count, reducing the amount of adv-track.
   
2. With the current merging rule, two events can sometimes stay in contact for a while before the algorithm suddenly treats them as a single event. I’m still exploring better ways to handle these cases.
