%% extract_6hourly_GHCNh.m
%
% Loops through GHCNh hourly station CSV files and, for each calendar
% day, pulls out:
%   INSTANTANEOUS values (observation closest to 00Z/06Z/12Z/18Z):
%     - temperature              (deg C, column "temperature")
%     - station_level_pressure   (hPa,   column "station_level_pressure")
%     - relative_humidity        (%,     column "relative_humidity")
%   ACCUMULATED value (summed over the trailing 6-hour window):
%     - precipitation            (mm,    column "precipitation")
%       accumulated over (targetHour-6h, targetHour], e.g. the "06Z"
%       precip total covers the window from 00Z (exclusive) to 06Z.
%
% NOTE ON HUMIDITY VARIABLE:
%   This script uses RELATIVE HUMIDITY ("relative_humidity" column),
%   NOT dewpoint. GHCNh trimmed files in this set do not contain a
%   dewpoint column, so RH is pulled directly. If you have dewpoint
%   data instead, swap the variable name below (search for HUMIDITY_VAR).
%
% NOTE ON PRECIP ACCUMULATION:
%   GHCNh reports precipitation as the amount accumulated since the
%   previous hourly report (i.e. each row's "precipitation" value is
%   that hour's total). This script SUMS the hourly values that fall
%   inside each trailing 6-hour window to get 6-hourly accumulation.
%   Missing hourly reports inside a window are NOT treated as zero;
%   they are skipped when summing, and the count of missing hours in
%   that window is reported in "precip_n_missing_hrs" so you can judge
%   completeness. If more than MAX_MISSING_HRS hourly reports are
%   missing from a 6-hr window, the accumulated total is set to NaN
%   instead of a (likely low-biased) partial sum.
%
% Expected CSV header (must match, order doesn't matter):
%   STATION, Station_name, DATE, LATITUDE, LONGITUDE, ELEVATION,
%   temperature, station_level_pressure, precipitation,
%   relative_humidity, wet_bulb_temperature
%
% DATE format: yyyy-MM-dd'T'HH:mm:ss
%
% Output: one combined table (allResults) and one CSV per station,
% plus a single combined CSV with all 65 stations.

clear; clc;

dataFolder   = '/home/ethanchow/Downloads/ghcnh_good/';   % folder containing the station CSVs
filePattern  = 'GHCNh_*_trimmed.csv';      % pattern matching all 65 station files
outputFolder = '/mnt/WD_Elements/thetaE_Obs/';   % where results get written
targetHours  = [1 7 13 19];                % local/UTC hours of interest
toleranceHrs = 1;                          % max allowed distance (hrs) from target
                                            % (3 hrs = half the 6-hr spacing;
                                            %  beyond this, no "closest" ob is used)
HUMIDITY_VAR = 'relative_humidity';        % <-- humidity variable actually used
MAX_MISSING_HRS = 5;                       % max missing hourly reports allowed
                                            % inside a 6-hr precip window before
                                            % the accumulated total is set to NaN
                                            % (0 = require all 6 hours present)
% -------------------------------------------------

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

fprintf('Humidity variable used in this run: %s (NOT dewpoint)\n', HUMIDITY_VAR);
fprintf('Precipitation output: 6-hourly ACCUMULATION (sum of hourly reports)\n');
fprintf('  in the window (target-6h, target]. Windows with more than %d\n', MAX_MISSING_HRS);
fprintf('  missing hourly reports are set to NaN rather than partial-summed.\n');

fileList = dir(fullfile(dataFolder, filePattern));
nStations = numel(fileList);
fprintf('Found %d station file(s) matching "%s" in %s\n', ...
    nStations, filePattern, dataFolder);

if nStations == 0
    error('No files found. Check dataFolder/filePattern settings.');
end

% Preallocate a cell array to collect each station's result table
allTables = cell(nStations, 1);

%% ---------------- MAIN LOOP OVER STATIONS ----------------
for s = 1:nStations

    fname = fullfile(fileList(s).folder, fileList(s).name);
    fprintf('[%d/%d] Processing %s ...\n', s, nStations, fileList(s).name);

    % ---- Read the CSV robustly ----
    opts = detectImportOptions(fname, 'TextType', 'string');
    opts = setvartype(opts, 'STATION', 'string');
    opts = setvartype(opts, 'Station_name', 'string');
    % Force DATE to be read as text first; we convert manually below to
    % avoid locale/format autodetection issues
    opts = setvartype(opts, 'DATE', 'string');

    % Force known numeric columns to double explicitly. Per-file
    % autodetection can misfire (e.g. a column that's entirely blank in
    % one station's file gets guessed as text/cell instead of double),
    % which later breaks isnan()/arithmetic. Only set types for columns
    % that actually exist in this file.
    numericVars = {'LATITUDE', 'LONGITUDE', 'ELEVATION', 'temperature', ...
        'station_level_pressure', 'precipitation', 'relative_humidity', ...
        'wet_bulb_temperature'};
    presentNumericVars = intersect(numericVars, opts.VariableNames);
    opts = setvartype(opts, presentNumericVars, 'double');
    % Treat any non-numeric-looking text (blank, "M", etc.) as missing
    % rather than throwing an import error
    opts = setvaropts(opts, presentNumericVars, 'TreatAsMissing', {'', 'NA', 'M'});

    T = readtable(fname, opts);

    % Belt-and-suspenders: if any of these columns still didn't come in
    % as numeric (e.g. unexpected stray characters), coerce them now.
    for v = 1:numel(presentNumericVars)
        vn = presentNumericVars{v};
        if ~isnumeric(T.(vn))
            T.(vn) = str2double(string(T.(vn)));
        end
    end

    % Convert DATE strings to datetime
    T.DATE = datetime(T.DATE, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss');

    % Make sure required columns exist
    reqVars = {'temperature', 'station_level_pressure', HUMIDITY_VAR, 'precipitation'};
    for v = 1:numel(reqVars)
        if ~ismember(reqVars{v}, T.Properties.VariableNames)
            error('Column "%s" not found in %s', reqVars{v}, fileList(s).name);
        end
    end

    % Sort by time and drop any rows with missing/duplicate timestamps
    T = sortrows(T, 'DATE');
    [~, uniqueIdx] = unique(T.DATE);
    T = T(uniqueIdx, :);

    if isempty(T)
        warning('  %s has no valid rows after cleaning, skipping.', fileList(s).name);
        continue;
    end

    stationID   = T.STATION(1);
    stationName = T.Station_name(1);

    % ---- Build list of target datetimes (every day x every target hour) ----
    daysList = unique(dateshift(T.DATE, 'start', 'day'));
    [dayGrid, hourGrid] = ndgrid(daysList, targetHours);
    targetTimes = dayGrid(:) + hours(hourGrid(:));   % Nx1 vector of targets

    % ---- Nearest-neighbor lookup of actual observation time ----
    serialObs    = datenum(T.DATE);          %#ok<DATNM> serial times of obs
    serialTarget = datenum(targetTimes);     %#ok<DATNM>

    % nearest index into T for each target time
    nearestIdx = interp1(serialObs, (1:numel(serialObs))', serialTarget, ...
        'nearest', 'extrap');
    nearestIdx = round(nearestIdx);

    actualTime = T.DATE(nearestIdx);
    hoursOff   = abs(hours(actualTime - targetTimes));

    % Enforce tolerance: anything farther than toleranceHrs from the
    % target is treated as "no observation available"
    withinTol = hoursOff <= toleranceHrs;

    temperature = T.temperature(nearestIdx);
    pressure    = T.station_level_pressure(nearestIdx);
    humidity    = T.(HUMIDITY_VAR)(nearestIdx);

    temperature(~withinTol) = NaN;
    pressure(~withinTol)    = NaN;
    humidity(~withinTol)    = NaN;
    actualTimeOut = actualTime;
    actualTimeOut(~withinTol) = NaT;

    % ---- 6-HOUR TRAILING PRECIPITATION ACCUMULATION ----
    % For each target time, sum all hourly precip reports that fall in
    % (target-6h, target]. Implemented via cumulative sums + "previous
    % observation at or before time t" lookups so it stays vectorized
    % (avoids an O(targets x obs) loop on files with 200k+ rows).
    N = numel(serialObs);
    idxAll = (1:N)';

    precipRaw    = T.precipitation;
    precipFilled = precipRaw;
    precipFilled(isnan(precipFilled)) = 0;
    presentFlag  = double(~isnan(precipRaw));

    cumPrecip  = [0; cumsum(precipFilled)];   % cumPrecip(i+1) = sum of obs 1..i
    cumPresent = [0; cumsum(presentFlag)];    % running count of non-missing obs

    serialWindowEnd   = serialTarget;                          % target time
    serialWindowStart = datenum(targetTimes - hours(6));       %#ok<DATNM>

    idxEnd   = interp1(serialObs, idxAll, serialWindowEnd,   'previous');
    idxStart = interp1(serialObs, idxAll, serialWindowStart, 'previous');
    idxEnd(isnan(idxEnd))     = 0;   % target before first available obs
    idxStart(isnan(idxStart)) = 0;   % window start before first available obs

    precipAccum    = cumPrecip(idxEnd + 1)  - cumPrecip(idxStart + 1);
    precipNPresent = cumPresent(idxEnd + 1) - cumPresent(idxStart + 1);
    precipNMissing = max(0, 6 - precipNPresent);

    % Too much missing data in the window -> don't report a low-biased
    % partial sum, report NaN instead
    precipAccum(precipNMissing > MAX_MISSING_HRS) = NaN;

    % ---- Assemble per-station result table ----
    stationResult = table( ...
        repmat(stationID, numel(targetTimes), 1), ...
        repmat(stationName, numel(targetTimes), 1), ...
        dayGrid(:), ...
        hourGrid(:), ...
        targetTimes, ...
        actualTimeOut, ...
        hoursOff, ...
        temperature, ...
        pressure, ...
        humidity, ...
        precipAccum, ...
        precipNPresent, ...
        precipNMissing, ...
        'VariableNames', { ...
            'STATION', 'Station_name', 'Date', 'TargetHourUTC', ...
            'TargetDateTime', 'ActualDateTime', 'HoursFromTarget', ...
            'temperature', 'station_level_pressure', HUMIDITY_VAR, ...
            'precip_6hr_accum', 'precip_n_hrs_present', 'precip_n_hrs_missing'});

    allTables{s} = stationResult;

    % Write per-station CSV
    outName = fullfile(outputFolder, ...
        sprintf('%s_6hourly.csv', matlab.lang.makeValidName(stationID)));
    writetable(stationResult, outName);
end

%% ---------------- COMBINE AND SAVE ALL STATIONS ----------------
allTables = allTables(~cellfun(@isempty, allTables));
allResults = vertcat(allTables{:});

combinedOut = fullfile(outputFolder, 'ALL_STATIONS_6hourly.csv');
writetable(allResults, combinedOut);

fprintf('\nDone. Processed %d station(s).\n', numel(allTables));
fprintf('Per-station files and combined file written to: %s\n', outputFolder);
fprintf('Humidity variable used: %s (relative humidity, not dewpoint)\n', HUMIDITY_VAR);
