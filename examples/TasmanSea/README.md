# Visualizing two Tasman Sea marine heatwaves

How does a marine heatwave (MHW) change from day to day, and where does it spend most of its lifetime? Here we use the 2015/16 and 2017/18 Tasman Sea MHWs to illustrate how to plot the daily objects and their spatial distributions from the output of `mhwtrack.m`.

## Run the example

Open [example_tasman.m](example_tasman.m) in MATLAB and click **Run**, or run the following from the toolbox root.

```matlab
run(fullfile('examples','TasmanSea','example_tasman.m'))
```

This example was run in MATLAB R2020a. The maps use the land mask supplied with the data and standard MATLAB graphics. No additional mapping package is needed.

The script reads [tasman_tracks.mat](tasman_tracks.mat) and writes the maps and animations to `figures`. Set `make_gif=false` for the maps only, or try `step=5` to animate every fifth day. These settings only affect the GIFs. All days contribute to the maps.

## From a track to a daily object

The file contains two precomputed tracks on a 0.25° NOAA OISST grid around Australia. Their IDs refer to the original regional catalogue. The two entries in `tracks` use the same fields as the toolbox output.

| Entry | Track | First day | Last day | Duration |
| --- | ---: | --- | --- | ---: |
| `tracks(1)` | 817 | 3 Oct 2015 | 19 May 2016 | 230 days |
| `tracks(2)` | 877 | 14 Nov 2017 | 10 Apr 2018 | 148 days |

For each day, `xloc` and `yloc` provide paired longitude and latitude indices. For example, to plot the 2015/16 event on the day it reached its largest area, run the following in this directory.

```matlab
load('tasman_tracks.mat')
k=1;
date_used=datenum(1982,1,1)+tracks(k).day-1;
i=find(date_used==datenum(2016,1,8));

label_here=false(length(lon_used),length(lat_used));
ind=sub2ind(size(label_here),double(tracks(k).xloc{i}),double(tracks(k).yloc{i}));
label_here(ind)=true;

figure
imagesc(lon_used,lat_used,label_here')
axis xy
xlabel('Longitude (°E)')
ylabel('Latitude (°N)')
title(datestr(date_used(i),'dd mmm yyyy'))
```

The first dimension is longitude. The indices in `tracks(k).day` are counted from 1 January 1982, while `i` counts days from the start of the event. Transpose the daily mask before plotting it. Keep all the grid cells assigned to the track, including any disconnected patches.

## Where did each event persist?

![Occupancy and mean SST anomaly for the two events](figures/tasman_maps.png)

The upper maps give the percentage of the event lifetime spent at each grid cell. For example, a cell occupied for 115 days during the 230-day event has an occupancy of 50%. The lower maps show the mean SST anomaly at each cell over its occupied days. White indicates ocean outside the track, and dark grey indicates land or missing SST.

```matlab
% label_used is a logical array of size [longitude,latitude,event day].
count=sum(label_used,3);
occupancy_here=100*count/size(label_used,3);
occupancy_here(count==0)=NaN;
```

## How did each event evolve?

### 2015/16 Tasman Sea MHW

![Daily objects and area of track 817](figures/track817.gif)

### 2017/18 Tasman Sea MHW

![Daily objects and area of track 877](figures/track877.gif)

Each frame shows one day. Colours show the SST anomaly inside the daily object. Light grey marks the rest of the lifetime footprint. The dot follows the daily area, calculated by summing spherical grid-cell areas across the object. Try pausing the animations at the maximum area of each track. On 8 January 2016 (day 98), the first event covers 4.60 million km² and extends west of Australia. On 8 December 2017 (day 25), the second covers 6.07 million km². Compare those frames with the occupancy maps to see which parts of each footprint persist.

Both examples use the full regional grid (80–180°E, 60–20°S), so the area curve includes extensions beyond the Tasman Sea. The 2017/18 track reaches the eastern and southern grid boundaries.

## Using your own tracks

For occupancy and area, use `day`, `xloc`, `yloc` and the corresponding grid. Set `date_start` to day 1 of the original time series. For the anomaly maps, `sst_anom{k}{i}` contains one value for each pair of indices on day `i` of track `k`. To extract these from a daily SST anomaly array on the same grid, use the original day index.

```matlab
sst_anom=cell(1,length(tracks));
for k=1:length(tracks)
    sst_anom{k}=cell(length(tracks(k).day),1);
    for i=1:length(tracks(k).day)
        sst_here=data_anom(:,:,tracks(k).day(i));
        ind=sub2ind(size(sst_here),double(tracks(k).xloc{i}),double(tracks(k).yloc{i}));
        sst_anom{k}{i}=sst_here(ind);
    end
end
```

The supplied anomalies use the 1982–2005 mean for each calendar day from NOAA OISST v2.1. A tracked object can include cells with weak or negative local anomalies. The static maps use 0.5 °C bins from −2 to 4 °C. The GIF colour scale saturates below −2 and above 6 °C. The example assumes an ascending, regular latitude–longitude grid, daily records and finite anomalies in the occupied cells. Edit the map ticks, event names and area limits for a different region.

