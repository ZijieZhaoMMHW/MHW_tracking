%% January 2013 Australian heatwave
folder=fileparts(mfilename('fullpath'));
addpath(fullfile(folder,'..','..','codes'),'-begin')
load(fullfile(folder,'australia_2013.mat'),'tracks','track_id','lon_used','lat_used','area_used','data_anom')
out=fullfile(folder,'figures');
if ~exist(out,'dir')
    mkdir(out)
end
make_gif=true;
date_used=datenum(1982,1,1)+double(tracks.day(:))-1;
nt=length(date_used);
coast=[];
if exist('coastlines.mat','file')
    coast=load('coastlines.mat','coastlon','coastlat');
end

%% Reconstruct the daily HW and find the day of peak area-integrated intensity
hw_ts=false(size(data_anom));
int_here=zeros(nt,1);
center_here=zeros(nt,2);
for i=1:nt
    x=double(tracks.xloc{i});
    y=double(tracks.yloc{i});
    ind=sub2ind(size(area_used),x,y);
    mask=false(size(area_used));
    mask(ind)=true;
    hw_ts(:,:,i)=mask;
    temp_here=double(data_anom(:,:,i));
    int_here(i)=sum(temp_here(ind).*area_used(ind));
    center_here(i,:)=[mean(lon_used(x)) mean(lat_used(y))];
end
[~,peak]=max(int_here);
fprintf('Track %d, %d days. Peak on %s.\n',track_id,nt,datestr(date_used(peak),'dd mmm yyyy'))

%% Normalize the HW with its surrounding environment
% R is fixed throughout the event. The outer ring is at 2R.
% The extra 223 km supplies source points for interpolation at the rim.
[radius_s,t2m_sp,t2m_spn_full,x_full,y_full]=spn(tracks,lon_used,lat_used,...
    data_anom,1,2,50,'none',223);
fprintf('R = %.1f km. The normalized field extends to %.1f km.\n',radius_s,2*radius_s)
t_used=0:.25:1;
% t2m_sp{1} contains all 13 days. t2m_spn_full contains five stages.
% The day of maximum area-integrated intensity can differ from t = 0.5.

%% Onset, peak and termination
map_here=[34 68 128;53 118 173;107 177 204;185 222 226;...
    248 246 226;254 213 139;248 156 83;230 93 55;183 43 45;119 18 44;72 10 44]/255;
map_here=interp1(linspace(-8,12,11),map_here,linspace(-8,12,100));
stage={'Onset','Peak','End'};
idx=[1 peak nt];
f=figure('Color','w','Position',[50 50 1320 765]);
for k=1:3
    i=idx(k);
    left=.055+(k-1)*.319;
    ax=axes('Parent',f,'Position',[left .558 .293 .359]);
    plot_hw(ax,lon_used,lat_used,data_anom(:,:,i),hw_ts(:,:,i),coast,center_here(1:i,:),map_here)
    title(ax,[stage{k} '   |   ' datestr(date_used(i),'dd mmm yyyy')],'FontSize',17)
    ax=axes('Parent',f,'Position',[left .136 .293 .37]);
    plot_cell(ax,x_full,y_full,t2m_sp{1}(:,:,i),map_here)
    title(ax,sprintf('t = %g',(i-1)/(nt-1)),'FontSize',15)
end
cb=colorbar(ax,'Location','southoutside','Position',[.236 .083 .569 .021]);
cb.Ticks=-8:2:12;
cb.FontSize=13;
cb.Label.String='Daily mean 2-m air temperature anomaly (^{\circ}C)';
cb.Label.FontSize=14;
exportgraphics(f,fullfile(out,'australia_hw.png'),'Resolution',175);

%% Daily evolution
if make_gif
    file=fullfile(out,'australia_hw.gif');
    tmp=[tempname '.png'];
    f=figure('Color','w','Position',[50 50 1040 485]);
    for i=1:nt
        clf(f)
        ax=axes('Parent',f,'Position',[.06 .225 .475 .655]);
        plot_hw(ax,lon_used,lat_used,data_anom(:,:,i),hw_ts(:,:,i),coast,center_here(1:i,:),map_here)
        title(ax,['Australian HW   |   ' datestr(date_used(i),'dd mmm yyyy')],'FontSize',17)
        ax=axes('Parent',f,'Position',[.557 .19 .39 .722]);
        plot_cell(ax,x_full,y_full,t2m_sp{1}(:,:,i),map_here)
        title(ax,sprintf('Day %02d of %02d     t = %.2f',i,nt,(i-1)/(nt-1)),'FontSize',16)
        cb=colorbar(ax,'Location','southoutside','Position',[.218 .12 .59 .03]);
        cb.Ticks=-8:2:12;
        cb.FontSize=13;
        cb.Label.String='Daily mean 2-m air temperature anomaly (^{\circ}C)';
        cb.Label.FontSize=14;
        exportgraphics(f,tmp,'Resolution',105);
        [im,cm]=rgb2ind(imread(tmp),256);
        delay=.30+.55*ismember(i,idx);
        if i==1
            imwrite(im,cm,file,'gif','LoopCount',Inf,'DelayTime',delay)
        else
            imwrite(im,cm,file,'gif','WriteMode','append','DelayTime',delay)
        end
    end
    delete(tmp)
    close(f)
end

function plot_hw(ax,lon,lat,data,mask,coast,center,cm)
imagesc(ax,lon,lat,data')
axis(ax,'xy')
hold(ax,'on')
if ~isempty(coast)
    plot(ax,coast.coastlon,coast.coastlat,'Color',[.24 .24 .24],'LineWidth',1.1)
end
contour(ax,lon,lat,double(mask'),[.5 .5],'k','LineWidth',2)
plot(ax,center(:,1),center(:,2),'w-','LineWidth',2)
plot(ax,center(end,1),center(end,2),'wo','MarkerFaceColor','k','MarkerSize',8,'LineWidth',1.5)
axis(ax,[106 162 -47 -7])
set(ax,'XTick',110:20:150,'XTickLabel',{'110°E','130°E','150°E'},...
    'YTick',-40:10:-10,'YTickLabel',{'40°S','30°S','20°S','10°S'},...
    'LineWidth',1.1,'FontSize',12,'Layer','top','Box','on')
colormap(ax,cm)
caxis(ax,[-8 12])
end

function plot_cell(ax,x,y,z,cm)
% The toolbox returns a unit disk. Express both axes in units of R.
surface(ax,2*x,2*y,zeros(size(x)),z,'FaceColor','interp','EdgeColor','none')
view(ax,2)
hold(ax,'on')
theta=linspace(0,2*pi,361);
for r=1:2
    plot(ax,r*sin(theta),r*cos(theta),'k','LineWidth',1.5)
end
axis(ax,'equal')
axis(ax,[-2.04 2.04 -2.04 2.04])
axis(ax,'off')
colormap(ax,cm)
caxis(ax,[-8 12])
end
