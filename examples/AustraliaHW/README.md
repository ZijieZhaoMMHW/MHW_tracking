# The January 2013 Australian heatwave

Here we use an atmospheric heatwave (HW) over Australia to show how the daily HW object and its surroundings evolve. The event lasted 13 days, from 4 to 16 January 2013. It reached its maximum daily area-integrated intensity on 7 January, three days before the midpoint of its lifetime.

![Onset, peak and end of the Australian heatwave above their normalized fields](figures/australia_hw.png)

The black outline on each map shows the tracked HW. The dot marks its daily centroid and the white line follows the centroid from onset. The lower panels show the same daily temperature anomalies in a moving coordinate system. North is up and east is to the right. Both rows use the same colour scale.

## Run the example

Open [example_australia.m](example_australia.m) and click **Run**, or run the following from the toolbox root.

```matlab
run(fullfile('examples','AustraliaHW','example_australia.m'))
```

The script writes the maps and the animation to `figures`. Set `make_gif=false` to draw only the maps. The example was tested in MATLAB R2020a. It adds coastlines when the MATLAB file `coastlines.mat` is available.

## From a geographical field to 2R

For each day, we calculate the distances from the HW centroid to the grid cells in the HW. The largest distance over the entire event defines R (1,988 km). We keep R fixed while the centre moves. The inner circle marks R and the outer circle marks 2R. The inner circle contains the daily HW but its boundary need not follow the HW outline.

```matlab
addpath(fullfile('codes'))
load(fullfile('examples','AustraliaHW','australia_2013.mat'))
[radius_s,t2m_sp,t2m_spn_full,x_full,y_full]=spn(tracks,lon_used,lat_used,...
    data_anom,1,2,50,'none',223);

% Temperature anomalies halfway through the HW, in units of R
pcolor(2*x_full,2*y_full,t2m_spn_full(:,:,3,1))
shading interp
axis equal tight
colorbar
```

- `1` keeps the environment around the HW. `2` sets the outer radius to 2R.
- `50` gives 50 radial and 50 angular samples. The returned coordinates lie on a unit disk.
- `'none'` turns off extrapolation. The optional last input adds 223 km of source data for interpolation at the rim. The output still ends at 2R. Omitting it preserves the original behaviour.
- `t2m_sp{1}` contains all 13 daily fields. `t2m_spn_full` samples the normalized lifetime at 0, 0.25, 0.5, 0.75 and 1. For this HW the peak is the second of these five stages.

![Day-by-day geographical and normalized temperature anomalies](figures/australia_hw.gif)

## Data

[The example file](australia_2013.mat) contains track 13047 from the 1982–2022 global HW catalogue and a regional subset of daily mean 2-m air temperature anomalies from [ERA5](https://doi.org/10.24381/cds.adbb2d47). The daily means use UTC days. Anomalies are relative to the 1982–2014 seasonal climatology. The input is a processed example. Contains modified Copernicus Climate Change Service information.

The track was identified globally. Here `tracks.xloc` and `tracks.yloc` index the cropped 1° longitude and latitude vectors. `tracks.day` counts from 1 January 1982, with day 1 on that date. The first slice of `data_anom` is the first day of this track. The dimensions are longitude × latitude × day. `area_used` gives grid-cell area in km².
