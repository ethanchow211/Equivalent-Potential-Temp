function plotAT(LAT,LON,p,cb_lim)
figure('Renderer','painters','Position',[10 10 1080 900],'color','w');
states = shaperead('/home/ethanchow/shapefiles/us_states/tl_2023_us_state.shp', 'UseGeoCoords', true);
east_coast_fips = {'09','10','11','12','13','18','21','23','24','25','26','33','34','36','37','39','42','44','45','47','50','51','54'};
mask = ismember({states.STATEFP}, east_coast_fips);
states = states(mask);
ax = axesm('MapProjection', 'eqdcylin', ...
    'MapLatLimit', [min(min(LAT))-0.1 max(max(LAT))+0.1], ...
    'MapLonLimit', [min(min(LON))-0.1 max(max(LON))+0.1]);
geoshow('landareas.shp', 'FaceColor', [0.8 0.8 0.8])
gridm off
plabel on
mlabel on
setm(ax, 'MLineLocation', 20, ...
          'PLineLocation', 5, ...
          'MLabelLocation', 20, ...
          'PLabelLocation', 5, ...
          'GLineStyle', '-', ...
          'GLineWidth', 0.5, ...
          'GColor', [0.6 0.6 0.6], ...
          'Grid', 'on'); 
setm(ax,'mlabelparallel','south')
setm(gca, 'FontSize',16);
setm(ax,'PLabelMeridian','west')
setm(gca, 'FontSize',16);
pcolorm(LAT,LON,p)
V = shaperead('landareas.shp', 'UseGeoCoords', true);
geoshow(V, 'facealpha', 0);

title('title','FontSize',18,'Color','k');
cb = colorbar;
clim(cb_lim)
cb.Label.String = '';
set(gcf, 'Color', 'w'); 

% Set colormap BEFORE drawing borders
if cb_lim(2)-abs(cb_lim(1))==0
    colormap(flipud(polarmap))
else
    colormap("parula");
end

% Draw state borders LAST after colormap is set
% Replace the border-drawing loop with this
hold on
for k = 1:numel(states)
    lat_k = states(k).Lat;
    lon_k = states(k).Lon;
    % Convert -180..180 to 0..360 if your LON data uses that convention
    lon_k(lon_k < 0) = lon_k(lon_k < 0) + 360;
    
    breaks = [0, find(isnan(lat_k)), numel(lat_k)+1];
    for j = 1:numel(breaks)-1
        idx = breaks(j)+1 : breaks(j+1)-1;
        if numel(idx) > 1
            plotm(lat_k(idx), lon_k(idx), 'k-', 'LineWidth', 0.8);
        end
    end
end
hold off

framem off