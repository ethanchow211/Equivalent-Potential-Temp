%% extract_station_coordinates.m
%
% Loops through a folder of station CSV files (e.g. GHCNh_*.csv,
% USW*_6hourly.csv, etc.) and extracts each station's identifying
% info and coordinates (LATITUDE, LONGITUDE, ELEVATION) into a single
% summary table.
%
% Expects each CSV to have a header row containing at least these
% columns (case-insensitive, order doesn't matter):
%   STATION, Station_name, LATITUDE, LONGITUDE, ELEVATION
%
% Coordinates are assumed constant within a file, so only the first
% valid row is used per file.
%
% Output: a table "stationTable" with one row per file, plus a CSV
% written to disk.

clear; clc;

%% ---- USER SETTINGS ----
dataFolder = "/home/ethanchow/Downloads/ghcnh_good/";                       % folder containing the CSVs
filePattern = "*.csv";                     % pattern to match station files
outputFile = "station_coordinates.csv";    % where to save the summary table

%% ---- FIND FILES ----
fileList = dir(fullfile(dataFolder, filePattern));

if isempty(fileList)
    error("No CSV files found in folder: %s", dataFolder);
end

nFiles = numel(fileList);
fprintf("Found %d CSV file(s) in '%s'.\n", nFiles, dataFolder);

%% ---- PREALLOCATE RESULTS ----
station     = strings(nFiles, 1);
stationName = strings(nFiles, 1);
latitude    = nan(nFiles, 1);
longitude   = nan(nFiles, 1);
elevation   = nan(nFiles, 1);
sourceFile  = strings(nFiles, 1);
validRow    = false(nFiles, 1);

%% ---- LOOP THROUGH FILES ----
for i = 1:nFiles
    thisFile = fullfile(fileList(i).folder, fileList(i).name);
    sourceFile(i) = fileList(i).name;

    try
        % Read only the header first to confirm required columns exist
        opts = detectImportOptions(thisFile);
        varNames = opts.VariableNames;

        % Case-insensitive column matching
        reqCols = ["STATION", "Station_name", "LATITUDE", "LONGITUDE", "ELEVATION"];
        colIdx = zeros(1, numel(reqCols));
        for c = 1:numel(reqCols)
            match = find(strcmpi(varNames, reqCols(c)), 1);
            if ~isempty(match)
                colIdx(c) = match;
            end
        end

        if any(colIdx == 0)
            missing = reqCols(colIdx == 0);
            warning("File '%s' is missing column(s): %s. Skipping.", ...
                fileList(i).name, strjoin(missing, ", "));
            continue
        end

        % Read the actual data
        T = readtable(thisFile, opts);

        stationCol   = string(T.(varNames{colIdx(1)}));
        nameCol      = string(T.(varNames{colIdx(2)}));
        latCol       = T.(varNames{colIdx(3)});
        lonCol       = T.(varNames{colIdx(4)});
        elevCol      = T.(varNames{colIdx(5)});

        % Find first row with valid (non-NaN) coordinates
        validIdx = find(~isnan(latCol) & ~isnan(lonCol), 1);

        if isempty(validIdx)
            warning("File '%s' has no valid LATITUDE/LONGITUDE values. Skipping.", ...
                fileList(i).name);
            continue
        end

        station(i)     = stationCol(validIdx);
        stationName(i) = nameCol(validIdx);
        latitude(i)    = latCol(validIdx);
        longitude(i)   = lonCol(validIdx);
        elevation(i)   = elevCol(validIdx);
        validRow(i)    = true;

        fprintf("  [%d/%d] %s (%s): lat=%.4f, lon=%.4f, elev=%.1f\n", ...
            i, nFiles, station(i), stationName(i), latitude(i), longitude(i), elevation(i));

    catch ME
        warning("Failed to process '%s': %s", fileList(i).name, ME.message);
    end
end

%% ---- BUILD SUMMARY TABLE ----
stationTable = table(station, stationName, latitude, longitude, elevation, sourceFile);
stationTable = stationTable(validRow, :);   % drop failed/skipped files

% Remove duplicate stations (in case multiple files exist per station)
[~, uniqueIdx] = unique(stationTable.station, "stable");
stationTable = stationTable(uniqueIdx, :);

%% ---- DISPLAY & SAVE ----
disp(stationTable);

writetable(stationTable, outputFile);
fprintf("\nSaved %d station(s) to '%s'.\n", height(stationTable), outputFile);
