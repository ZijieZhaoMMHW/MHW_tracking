%% Visualize the 2015/16 and 2017/18 Tasman Sea MHWs
% Run this script from any folder. Set make_gif to false for the maps only.
folder=fileparts(mfilename('fullpath'));
load(fullfile(folder,'tasman_tracks.mat'),'tracks','track_id','lon_used','lat_used','land','sst_anom');
out=fullfile(folder,'figures');
if ~exist(out,'dir')
    mkdir(out)
end
make_gif=true;
step=1;                    % Plot every day. Try 5 for a quick preview.
delay=0.10;                % Seconds per frame
date_start=datenum(1982,1,1);
event={'2015/16 Tasman Sea MHW','2017/18 Tasman Sea MHW'};

%% Reconstruct the daily objects from the output of mhwtrack.m
% The first dimension is longitude. A grid cell is counted once per day.
nx=length(lon_used);
ny=length(lat_used);
dlon=lon_used(2)-lon_used(1);
dlat=lat_used(2)-lat_used(1);
lat=lat_used(:)';
area_lat=6371^2*deg2rad(dlon)*(sind(lat+dlat/2)-sind(lat-dlat/2));
area_grid=repmat(area_lat,nx,1);                          % km^2

for k=1:length(tracks)
    xloc=tracks(k).xloc;
    yloc=tracks(k).yloc;
    ts=tracks(k).day;
    date_used{k}=date_start+ts(:)-1;
    label_used=false(nx,ny,length(ts));
    sst_sum=zeros(nx,ny);
    area_used{k}=zeros(length(ts),1);

    for i=1:length(ts)
        ind=sub2ind([nx,ny],double(xloc{i}),double(yloc{i}));
        label_here=false(nx,ny);
        label_here(ind)=true;
        label_used(:,:,i)=label_here;
        area_used{k}(i)=sum(area_grid(label_here));
        % SST values are stored in the same order as xloc and yloc.
        sst_sum(ind)=sst_sum(ind)+double(sst_anom{k}{i});
    end

    count=sum(label_used,3);
    occupancy{k}=100*count/length(ts);
    occupancy{k}(count==0)=NaN;
    count(count==0)=NaN;
    sst_mean{k}=sst_sum./count;                            % Occupied days only
    [~,peak]=max(area_used{k});
    fprintf('Track %d, %d days. Maximum area %.3f million km^2 on %s\n',...
        track_id(k),length(ts),area_used{k}(peak)/1e6,datestr(date_used{k}(peak),'yyyy-mm-dd'))
end

%% Spatial distribution of the two MHWs
% Both columns use the same grid and the same colour limits.
occ_map=[206 231 239;146 205 212;67 176 179;25 145 158;...
         21 113 142;20 83 119;20 57 91;15 34 64]/255;
sst_map=[53 98 151;151 199 222;255 237 179;254 198 112;...
         248 149 70;227 88 46;187 39 39;118 15 40]/255;
sst_lim=[-2 6];
% Half-degree bins resolve small differences between the occupied-day means.
mean_map=[45 96 151;90 150 190;151 198 216;212 232 235;...
          255 243 195;254 218 143;254 181 91;247 142 61;...
          233 97 43;206 54 39;164 26 44;102 13 42]/255;
f=figure('Color','w','Position',[60 50 1320 950],'PaperPositionMode','auto');
for k=1:2
    left=.06+(k-1)*.485;
    ax=axes('Parent',f,'Position',[left .615 .431 .305]);
    draw_map(ax,lon_used,lat_used,land,occupancy{k},occ_map,[0 100]);
    title(ax,{event{k},[datestr(date_used{k}(1),'dd mmm yyyy'),'  -  ',...
        datestr(date_used{k}(end),'dd mmm yyyy')]},'FontSize',16)
    if k==2
        map_bar(ax,[.29 .555 .46 .018],0:25:100,'Occupancy (%)')
    end
    ax=axes('Parent',f,'Position',[left .152 .431 .305]);
    draw_map(ax,lon_used,lat_used,land,sst_mean{k},mean_map,[-2 4]);
    if k==2
        map_bar(ax,[.29 .092 .46 .018],-2:1:4,'Mean SST anomaly on occupied days (^{\circ}C)')
    end
end
print(f,fullfile(out,'tasman_maps.png'),'-dpng','-r180','-painters')
savefig(f,fullfile(out,'tasman_maps.fig'))

%% Make a GIF for each MHW
% Grey shows the lifetime footprint. Colours show today's SST anomaly.
if make_gif
    for k=1:2
        filename=fullfile(out,sprintf('track%d.gif',track_id(k)));
        nt=length(date_used{k});
        f_gif=figure('Color','w','Visible','off','Units','inches',...
            'Position',[1 1 9 7.3],'PaperPositionMode','auto');
        ax=axes('Parent',f_gif,'Position',[.085 .385 .89 .555]);
        background=nan(nx,ny);
        background(isfinite(occupancy{k}))=-Inf;
        h=draw_map(ax,lon_used,lat_used,land,background,sst_map,sst_lim);
        map_bar(ax,[.275 .313 .51 .02],-2:1:6,'Daily SST anomaly (^{\circ}C)')
        heading=title(ax,event{k},'FontSize',15);

        % Keep the area scale fixed so the two events can be compared.
        ax_area=axes('Parent',f_gif,'Position',[.085 .08 .89 .125]);
        a=area_used{k}/1e6;
        plot(ax_area,1:nt,a,'Color',[.13 .34 .47],'LineWidth',1.6)
        hold(ax_area,'on')
        marker=plot(ax_area,1,a(1),'o','MarkerSize',8,'MarkerFaceColor',[.78 .20 .10],...
            'MarkerEdgeColor','w');
        set(ax_area,'XLim',[1 nt],'YLim',[0 7],'YTick',[0 3 6],...
            'XTick',[1 round(nt/2) nt],'FontSize',12,'LineWidth',1.2,'Box','off')
        xlabel(ax_area,'Event day')
        ylabel(ax_area,{'Area','(10^6 km^2)'},'FontSize',11)
        frames=unique([1:step:nt nt]);
        for i=frames
            if mod(i,50)==0
                fprintf('Track %d, frame %d of %d\n',track_id(k),i,nt)
            end
            ind=sub2ind([nx,ny],double(tracks(k).xloc{i}),double(tracks(k).yloc{i}));
            sst_here=background;
            sst_here(ind)=double(sst_anom{k}{i});
            set(h,'CData',map_rgb(sst_here,land,sst_map,sst_lim))
            set(heading,'String',sprintf('%s    |    %s    |    Day %d of %d',...
                event{k},datestr(date_used{k}(i),'dd mmm yyyy'),i,nt))
            set(marker,'XData',i,'YData',a(i))
            im=print(f_gif,'-RGBImage','-painters','-r100');
            [I,map]=rgb2ind(im,256,'nodither');
            if i==1
                imwrite(I,map,filename,'gif','LoopCount',inf,'DelayTime',delay);
            else
                imwrite(I,map,filename,'gif','WriteMode','append','DelayTime',delay);
            end
        end
        close(f_gif)
    end
end

%% Local plotting functions
function h=draw_map(ax,lon,lat,land,data,cmap,limits)
% Transpose the lon x lat field for display with north at the top.
h=image(ax,lon,lat,map_rgb(data,land,cmap,limits));
axis(ax,'tight')
set(ax,'YDir','normal','XTick',80:20:180,'YTick',-60:10:-20,...
    'XTickLabel',{'80°E','100°E','120°E','140°E','160°E','180°E'},...
    'YTickLabel',{'60°S','50°S','40°S','30°S','20°S'},...
    'FontSize',12,'LineWidth',1.3,'Layer','top','Box','on')
daspect(ax,[1 cosd(mean(lat)) 1])
colormap(ax,cmap)
caxis(ax,limits)
end

function rgb=map_rgb(data,land,cmap,limits)
% Last three colours are ocean, land and the footprint outside today's object.
n=size(cmap,1);
index=1+floor(n*(data-limits(1))/diff(limits));
index=min(n,max(1,index));
index(isnan(data))=n+1;
index(land)=n+2;
index(data==-Inf)=n+3;
colors=[cmap;1 1 1;.19 .24 .28;.84 .88 .90];
rgb=reshape(colors(index',:),size(data,2),size(data,1),3);
end

function map_bar(ax,position,ticks,label)
old_position=ax.Position;
cb=colorbar(ax,'southoutside');
cb.Position=position;
ax.Position=old_position;
cb.Ticks=ticks;
cb.FontSize=12;
cb.Label.String=label;
cb.Label.FontSize=13;
end

