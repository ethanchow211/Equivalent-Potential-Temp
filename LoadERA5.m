clear
close all

cd /media/ethanchow/'Seagate Desktop Drive'/ERA5/
lat_global =ncread('era5_precip_1997.nc','latitude');
lon_global = ncread('era5_precip_1997.nc','longitude');
lonmin = 275;lonmax =295;
latmin = 30; latmax = 50;
lon_ind = find(lon_global >= lonmin & lon_global <= lonmax);
lat_ind = find(lat_global >= latmin & lat_global <= latmax);
lat=(lat_global(lat_ind));
lon=(lon_global(lon_ind));
[LAT,LON]=meshgrid(lat,lon);
clear lon_global lat_global
%%
cd /media/ethanchow/'Seagate Desktop Drive'/ERA5/temperature/
hourlytemp=[];
for i=1997:2024
t2m=ncread(sprintf('era5_temperature_%d.nc',i),'t2m', ...
    [lon_ind(1) lat_ind(1) 1], [length(lon_ind) length(lat_ind) Inf]);
hourlytemp=cat(3,hourlytemp,t2m);
clear t2m
end
six_hr_temp=zeros(size(hourlytemp,1), size(hourlytemp,2), size(hourlytemp,3)/6);
for i=1:size(six_hr_temp,3)
    six_hr_temp(:,:,i)=hourlytemp(:,:,(i-1)*6+1);
end
clear hourlytemp
%%
cd /mnt/WD_Elements/ERA5/dewpoint/
hourlydew=[];
for i=1997:2024
d2m=ncread(sprintf('era5_dewpoint_%d.nc',i),'d2m', ...
    [lon_ind(1) lat_ind(1) 1], [length(lon_ind) length(lat_ind) Inf]);
hourlydew=cat(3,hourlydew,d2m);
clear d2m
end
six_hr_dew=zeros(size(hourlydew,1), size(hourlydew,2), size(hourlydew,3)/6);
for i=1:size(six_hr_dew,3)
    six_hr_dew(:,:,i)=hourlydew(:,:,(i-1)*6+1);
end
clear hourlydew

cd /mnt/WD_Elements/ERA5/pressure/
hourlypres_Pa=[];
for i=1997:2024
sp=ncread(sprintf('era5_pressure_%d.nc',i),'sp', ...
    [lon_ind(1) lat_ind(1) 1], [length(lon_ind) length(lat_ind) Inf]);
hourlypres_Pa=cat(3,hourlypres_Pa,sp);
clear sp
end
six_hr_pres=zeros(size(hourlypres_Pa,1), size(hourlypres_Pa,2), size(hourlypres_Pa,3)/6);
for i=1:size(six_hr_pres,3)
    six_hr_pres(:,:,i)=hourlypres_Pa(:,:,(i-1)*6+1)/100;
end
clear hourlypres_Pa
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/
thetaE=theta_e(six_hr_dew,six_hr_temp,six_hr_pres);
thetaE_avg=mean(thetaE,3,'omitnan');
clear six_hr_pres six_hr_temp six_hr_dew
%% Pr



cd /media/ethanchow/'Seagate Desktop Drive'/ERA5/
hourlypr=[];
for i=1997:2024
tp=ncread(sprintf('era5_precip_%d.nc',i),'tp', ...
    [lon_ind(1) lat_ind(1) 1], [length(lon_ind) length(lat_ind) Inf]);
hourlypr=cat(3,hourlypr,tp);
clear tp
end

pr=zeros(size(hourlypr,1), size(hourlypr,2), size(hourlypr,3)/24);
for i=1:size(pr,3)
pr(:,:,i)=sum(hourlypr(:,:,(i-1)*24 + 1 : i*24),3);
end
clear hourlypr
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/



% ly_ind= [4617, 4618, 4619, 4620, 10461, 10462, 10463, 10464, ...
%  16305, 16306, 16307, 16308, 22149, 22150, 22151, 22152, ...
%  27993, 27994, 27995, 27996, 33837, 33838, 33839, 33840, ...
%  39681, 39682, 39683, 39684];
% IA_mean=zeros(size(LAT,1),size(LAT,2),366*4);%1464
% theta_E_no_ly=theta_E;theta_E_no_ly(:,:,ly_ind)=[];
% 
% for k = size(IA_mean,3)-4
%             IA_mean(:,:,k)=mean(theta_E_no_ly(:,:,k:1460:40880),3);
% end
% IA_mean(:,:,1461:1464)=mean(cat(4,IA_mean(:,:,233:236),IA_mean(:,:,237:240)),4);
% 
% %%
% theta_e_precursor=zeros(size(extremedays,1),size(extremedays,2),size(extremedays,3),12);
% 
% for k=1:size(extremedays,3)
%     for l =1:12
%         theta_e_precursor(:,:,k,l)=theta_E((extremedays(:,:,k)-1) * 4 + 1 - l);
%         divisionCount(extremedays,365)
%         %theta_e_anom(:,:,k,l)=theta_e_precursor-IA_mean
%     end
% 
% end
% comp_mean(mean(theta_e_precursor,3,'omitnan'));


%% R99
R99=prctile(pr,99,3);
extremedays=NaN(size(pr,1), size(pr,2), floor(size(pr,3)*0.01));
for i = 1:length(lon)
    for j = 1:length(lat)
        if R99(i,j)==0
            continue
        elseif length(find(pr(i,j,:)>=R99(i,j)))-floor(size(pr,3)*0.01)>0
            a=find(pr(i,j,:)==R99(i,j));
            pr(i,j,a(1:length(a)-1))=NaN;
            extremedays(i,j,:)=find(pr(i,j,:)>=R99(i,j));
        else
    extremedays(i,j,:)=find(pr(i,j,:)>=R99(i,j));
        end
    end
end
feb29_idx = [4617,4618,4619,4620,10461,10462,10463,10464,16305,...
    16306,16307,16308,22149,22150,22151,22152,27993,27994,27995,...
    27996,33837,33838,33839,33840,39681,39682,39683,39684];
thetaE_no_ly=thetaE;thetaE_no_ly(:,:,feb29_idx)=[];
IA_mean = zeros(length(lon), length(lat), 1460);
for i=1:1460
IA_mean(:,:,i)=mean(thetaE_no_ly(:,:,i:1460:40880),3);
end
IA_mean(:,:,1461:1464)=(IA_mean(:,:,233:236)+IA_mean(:,:,237:240)) /2;
thetaE_precursor=NaN(size(LAT,1), size(LAT,2), size(extremedays,3), 13);
thetaE_anom=NaN(size(LAT,1), size(LAT,2), size(extremedays,3), 13);
for i = 1:size(extremedays,3)
    for ii = 1:length(lon)
        for jj = 1:length(lat)
            if isnan(thetaE_avg(ii,jj))
                continue
            end
            day_idx = extremedays(ii,jj,i);
            if isnan(day_idx)
                continue
            end
            t_end = (day_idx - 1) * 4 + 1;
            t_start = t_end - 12;
            if t_start < 1
                continue
            end
           thetaE_precursor(ii,jj,i,1:13)=thetaE(ii,jj,t_start:t_end);
            for lag = 1:13
                t_orig = t_start + lag - 1;
                if ismember(t_orig, feb29_idx)
                    feb29_slot = mod(t_orig - feb29_idx(1), 4) + 1;
                    thetaE_anom(ii,jj,i,lag) = thetaE_precursor(ii,jj,i,lag) - IA_mean(ii,jj,1460 + feb29_slot);
                else
                    n_feb29_ts_before = sum(feb29_idx < t_orig);
                    t_noleap = t_orig - n_feb29_ts_before;
                    doy_6h = mod(t_noleap - 1, 1460) + 1;
                    thetaE_anom(ii,jj,i,lag) = thetaE_precursor(ii,jj,i,lag) - IA_mean(ii,jj,doy_6h);
                end
            end
        end
    end
end


%% mountains
cd /home/ethanchow/Desktop/'matlab files'/'GMBA Mountains'/'GMBA Mountains'/GMBA_Inventory_v2.0_standard_300/
gmba = shaperead('GMBA_Inventory_v2.0_standard_300.shp','UseGeoCoords',true);
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/
isApp = contains({gmba.MapName}, 'Appalachian Mountains', 'IgnoreCase', true);
appalachian = gmba(isApp);

isApp = contains({gmba.MapName}, 'Adirondack', 'IgnoreCase', true);
adirondack = gmba(isApp);

%% plotting
minlon=-84.9375;maxlon=-67.0625;
minlat=30.0625;maxlat=49.9375;
anom_mean = squeeze(mean(thetaE_anom, 3, 'omitnan'));
lag_labels = {'72h','66h','60h','54h','48h','42h','36h','30h','24h','18h','12h','6h','0h'};
plot_times = [1,3,5,7,9,10,11,12,13];
clim_val = 13.5916;



figure
set(gcf, 'Units', 'inches', 'Position', [1 1 7.5 10])  

t = tiledlayout(3,3,'TileSpacing','compact','Padding','loose');

for i = 1:length(plot_times)
    nexttile
    if mod(i,3)==0
axesm('MapProjection', 'mercator', ...
      'MapLatLimit', [minlat maxlat], ...
      'MapLonLimit', [minlon maxlon], ...
      'Frame', 'on', ...
      'FFaceColor', 'none', ...
      'FEdgeColor', 'none', ...
      'Grid', 'on',...
      'GColor', [0.5 0.5 0.5], ...
      'GLineWidth', 0.5, ...
      'MLineLocation', 5, ...      
      'PLineLocation', 5)
    tightmap
    pcolorm(LAT, LON, squeeze(anom_mean(:,:,plot_times(i))))
    colorbar
    title(lag_labels{plot_times(i)},"FontSize",16)
    clim([-clim_val clim_val])
    cb=colorbar;cb.Label.String='K';cb.FontSize=14;
    hold on


    elseif mod(i,3)==1
        axesm('MapProjection', 'mercator', ...
            'MapLatLimit', [minlat maxlat], ...
            'MapLonLimit', [minlon maxlon], ...
            'Frame', 'on', ...
            'FFaceColor', 'none', ...
            'FEdgeColor', 'none', ...
            'Grid', 'on',...
            'GColor', [0.5 0.5 0.5], ... 
            'GLineWidth', 0.5, ...
            'MLineLocation', 5, ...      
            'PLineLocation', 5, ...
            'ParallelLabel', 'on', ... 
            'PLabelLocation', 5, ...    
            'PLabelRound', 0, ... ...   
            'PLabelMeridian', minlon, ...   
            'FontSize', 13)
        tightmap
        pcolorm(LAT, LON, squeeze(anom_mean(:,:,plot_times(i))))
        title(lag_labels{plot_times(i)},"FontSize",16)
        clim([-clim_val clim_val])
        hold on

    

    else
        axesm('MapProjection', 'mercator', ...
            'MapLatLimit', [minlat maxlat], ...
            'MapLonLimit', [minlon maxlon], ...
            'Frame', 'on', ...
            'FFaceColor', 'none', ...
            'FEdgeColor', 'none', ...
            'Grid', 'on',...
            'GColor', [0.5 0.5 0.5], ... 
            'GLineWidth', 0.5, ...
            'MLineLocation', 5, ...    
            'PLineLocation', 5)
        tightmap
        pcolorm(LAT, LON, squeeze(anom_mean(:,:,plot_times(i))))
        title(lag_labels{plot_times(i)},"FontSize",16)
        hold on
        clim([-clim_val clim_val])

           
    end
   
    if i>6
        axesm('MapProjection', 'mercator', ...
            'MapLatLimit', [minlat maxlat], ...
            'MapLonLimit', [minlon maxlon], ...
            'Frame', 'on', ...
            'FFaceColor', 'none', ...
            'FEdgeColor', 'none', ...
            'Grid', 'on',...
            'GColor', [0.5 0.5 0.5], ...
            'GLineWidth', 0.5, ...
            'MLineLocation', 5, ...      
            'PLineLocation', 5, ...
            'MeridianLabel', 'on', ... 
            'MLabelLocation', 10, ...    
            'MLabelRound', 0, ... ...   
            'MLabelParallel', 30, ...   
            'FontSize', 13)
        tightmap
        pcolorm(LAT, LON, squeeze(anom_mean(:,:,plot_times(i))))
        title(lag_labels{plot_times(i)},"FontSize",16)
        clim([-clim_val clim_val])
        hold on
    end


    for k = 1:length(appalachian)
        h = plotm(appalachian(k).Lat, appalachian(k).Lon, ...
            'Color', [0 0 0], ...
            'LineWidth', 1);
        h.Color(4) = 0.2;
    end

    for k = 1:length(adirondack)
        h = plotm(adirondack(k).Lat, adirondack(k).Lon, ...
            'Color', [0 0 0], ...
            'LineWidth', 1);
        h.Color(4) = 0.2;
    end
    V=shaperead('landareas.shp', 'UseGeoCoords', true);
    geoshow(V, 'facealpha',0);
    hold off
end

title(t, 'ERA5 \theta_e Anomaly Before R99 Events','FontSize',20)
print -dpng 'SpatialThetaEAnomaly.png'
%%
anom_mean = squeeze(mean(thetaE_anom, 3, 'omitnan'));
anom_spatial_mean = squeeze(mean(mean(anom_mean, 1, 'omitnan'), 2, 'omitnan'));
lag_axis = 0:6:72;

figure
 
subplot(2,1,1)
precursor_mean = squeeze(mean(mean(mean(thetaE_precursor, 3, 'omitnan'), 1, 'omitnan'), 2, 'omitnan'));
plot(lag_axis, fliplr(precursor_mean'), 'b-', 'LineWidth', 2)
xlabel('Hours Before Event', 'FontSize', 14)
ylabel('\theta_e (K)', 'FontSize', 14)
title('ERA5 Spatial Mean \theta_e Before R99 Events')
grid on; set(gca, 'XDir', 'reverse')
xlim([0 72])
ylim([290 330])
ax = gca; ax.FontSize = 16;

subplot(2,1,2)
plot(lag_axis, fliplr(anom_spatial_mean'), 'r-', 'LineWidth', 2)
yline(0, 'k--')
xlabel('Hours Before Event', 'FontSize', 14)
ylabel('\theta_e Anomaly (K)', 'FontSize', 14)
title('ERA5 Spatial Mean \theta_e Anomaly Before R99 Events')
grid on; set(gca, 'XDir', 'reverse')
xlim([0 72])
ylim([0 10])
ax = gca; ax.FontSize = 16;

print -dpng 'RegionalMeanThetaEAnom.png'