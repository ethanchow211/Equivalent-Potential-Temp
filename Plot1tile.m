      
load ERA5ThetaE.mat
R99=R99*39.3701;
cd /home/ethanchow/Desktop/'matlab files'/'GMBA Mountains'/'GMBA Mountains'/GMBA_Inventory_v2.0_standard_300/
gmba = shaperead('GMBA_Inventory_v2.0_standard_300.shp','UseGeoCoords',true);
isApp = contains({gmba.MapName}, 'Appalachian Mountains', 'IgnoreCase', true);
appalachian = gmba(isApp);

isApp = contains({gmba.MapName}, 'Adirondack', 'IgnoreCase', true);
adirondack = gmba(isApp);
minlon=-84.9375;maxlon=-67.0625;
minlat=30.0625;maxlat=49.9375;


figure
set(gcf, 'Units', 'inches', 'Position', [1 1 7.5 10])  

axesm('MapProjection', 'mercator', ...
            'MapLatLimit', [minlat maxlat], ...
            'MapLonLimit', [minlon maxlon], ...
            'Frame', 'on', ...
            'FFaceColor', 'none', ...
            'FEdgeColor', 'none', ...
            'Grid', 'on',...
            'GColor', [0.5 0.5 0.5], ... % gray color
            'GLineWidth', 0.5, ...
            'MLineLocation', 5, ...      % meridian lines every 5 deg
            'PLineLocation', 5, ...
            'ParallelLabel', 'on', ... 
            'PLabelLocation', 5, ...    
            'PLabelRound', 0, ... ...   
            'PLabelMeridian', minlon, ...
            'MeridianLabel', 'on', ... 
            'MLabelLocation', 10, ...    
            'MLabelRound', 0, ... ...   
            'MLabelParallel', 30,...   
            'FontSize', 13)
        tightmap

pcolorm(LAT,LON,R99)


cb=colorbar;cb.FontSize=14;

    for k = 1:length(appalachian)
        h = plotm(appalachian(k).Lat, appalachian(k).Lon, ...
            'Color', [0 0 0], ...
            'LineWidth', 1);
        h.Color(4) = 0.3;
    end

    for k = 1:length(adirondack)
        h = plotm(adirondack(k).Lat, adirondack(k).Lon, ...
            'Color', [0 0 0], ...
            'LineWidth', 1);
        h.Color(4) = 0.3;
    end

V=shaperead('landareas.shp', 'UseGeoCoords', true);
    geoshow(V, 'facealpha',0);
   
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Obs/
hold on
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Obs/

MWOBS = [44.2705 -71.30346];
load MWOBS.mat R99_threshold
scatterm(MWOBS(1), MWOBS(2), 30, R99_threshold, 'filled', 'MarkerEdgeColor', 'k')
textm(MWOBS(1), MWOBS(2), 'MWOBS', 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')

AVL = [35.4362 -82.54182];
load AVL.mat R99_threshold
scatterm(AVL(1), AVL(2), 30, R99_threshold, 'filled', 'MarkerEdgeColor', 'k')
textm(AVL(1), AVL(2), 'AVL', 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')

ROA = [37.3255 -79.97541];
load ROA.mat R99_threshold
scatterm(ROA(1), ROA(2), 30, R99_threshold, 'filled', 'MarkerEdgeColor', 'k')
textm(ROA(1), ROA(2), 'ROA', 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')

HTS = [38.3667 -82.5578828];
load HTS.mat R99_threshold
scatterm(HTS(1), HTS(2), 30, R99_threshold, 'filled', 'MarkerEdgeColor', 'k')
textm(HTS(1), HTS(2), 'HTS', 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')

ABE = [40.6518 -75.4408394];
load ABE.mat R99_threshold
scatterm(ABE(1), ABE(2), 30, R99_threshold, 'filled', 'MarkerEdgeColor', 'k')
textm(ABE(1), ABE(2), 'ABE', 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')

BDL = [41.9386 -72.6832173];
load BDL.mat R99_threshold
scatterm(BDL(1), BDL(2), 30, R99_threshold, 'filled', 'MarkerEdgeColor', 'k')
textm(BDL(1), BDL(2), 'BDL', 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')

CAR = [46.8715 -68.0179624];
load CAR.mat R99_threshold
scatterm(CAR(1), CAR(2), 30, R99_threshold, 'filled', 'MarkerEdgeColor', 'k')
textm(CAR(1), CAR(2), 'CAR', 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')

BGR = [44.8074 -68.8284193];
load BGR.mat R99_threshold
scatterm(BGR(1), BGR(2), 30, R99_threshold, 'filled', 'MarkerEdgeColor', 'k')
textm(BGR(1), BGR(2), 'BGR', 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')