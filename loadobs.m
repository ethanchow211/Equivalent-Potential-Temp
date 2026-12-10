function [LWEpr1hr_full,dewptK6hr,tempK6hr,plev6hr, yr6, mon6, DAY6, hr6,t_hourly_full]=loadobs(file1,file2,file3)


temp1hr  = cat(1,file1.HourlyDryBulbTemperature,   file2.HourlyDryBulbTemperature,   file3.HourlyDryBulbTemperature);
dewpt1hr = cat(1,file1.HourlyDewPointTemperature,   file2.HourlyDewPointTemperature,   file3.HourlyDewPointTemperature);
LWEpr1hr = cat(1,file1.HourlyPrecipitation,         file2.HourlyPrecipitation,         file3.HourlyPrecipitation);
hur1hr   = cat(1,file1.HourlyRelativeHumidity,      file2.HourlyRelativeHumidity,      file3.HourlyRelativeHumidity);
plev1hr  = cat(1,file1.HourlyStationPressure,       file2.HourlyStationPressure,       file3.HourlyStationPressure);
REPORT_TYPE = cat(1, file1.REPORT_TYPE, file2.REPORT_TYPE, file3.REPORT_TYPE);

DATE = cat(1, file1.DATE, file2.DATE, file3.DATE);
clear file1 file2 file3

t_obs = datenum(DATE);

% --- Step 1: Deduplicate by rounding to nearest minute and keeping first ---
t_rounded = round(t_obs * 1440) / 1440;  % round to nearest minute
[~, keep_idx] = unique(t_rounded, 'first');
t_obs    = t_obs(keep_idx);
temp1hr  = temp1hr(keep_idx);
dewpt1hr = dewpt1hr(keep_idx);
LWEpr1hr = LWEpr1hr(keep_idx);
hur1hr   = hur1hr(keep_idx);
plev1hr  = plev1hr(keep_idx);
REPORT_TYPE = REPORT_TYPE(keep_idx);  
FM15_mask       = strcmp(strtrim(REPORT_TYPE), 'FM-15');

% --- Step 2: Build synoptic target grid ---
synoptic_offsets = [1, 7, 13, 19] / 24;
d_start  = floor(t_obs(1));
d_end    = floor(t_obs(end));
t_days   = (d_start : 1 : d_end)';
t_synoptic = sort(reshape(t_days + synoptic_offsets, [], 1));

% Trim targets outside obs record by more than 3hrs
t_synoptic(t_synoptic < t_obs(1)   - 3/24) = [];
t_synoptic(t_synoptic > t_obs(end) + 3/24) = [];

% --- Step 3: For each target, find nearest obs within ±3hrs ---
ind     = nan(length(t_synoptic), 1);
dt_best = inf(length(t_synoptic), 1);

for k = 1:length(t_synoptic)
    % Only search obs within a ±3hr window for speed
    window = find(t_obs >= t_synoptic(k) - 3/24 & ...
                  t_obs <= t_synoptic(k) + 3/24);
    if isempty(window), continue; end
    [dt, loc] = min(abs(t_obs(window) - t_synoptic(k)));
    ind(k)     = window(loc);
    dt_best(k) = dt;
end

% --- Step 4: Resolve any remaining duplicate obs assignments ---
% (same obs grabbed by two targets — assign to the closer target)
[sorted_ind, order] = sort(ind);
dup_mask = [false; diff(sorted_ind) == 0];
dup_vals = unique(sorted_ind(dup_mask));
for k = 1:length(dup_vals)
    slots = order(sorted_ind == dup_vals(k));  % which synoptic slots share this obs
    [~, best] = min(dt_best(slots));
    remove = slots; remove(best) = [];
    ind(remove)     = NaN;
    dt_best(remove) = NaN;
end

missing = isnan(ind);


ind(missing)        = [];
t_synoptic(missing) = [];

temp6hr  = temp1hr(ind);
dewpt6hr = dewpt1hr(ind);
LWEpr6hr = LWEpr1hr(ind);
hur6hr   = hur1hr(ind);
plev6hr  = plev1hr(ind) * 33.8639;%Conversion to mb
t_hourly_full   = t_obs(FM15_mask);
LWEpr1hr_full   = LWEpr1hr(FM15_mask);

synoptic_dt = datetime(t_synoptic, 'ConvertFrom', 'datenum');
hr6  = hour(synoptic_dt);
DAY6 = day(synoptic_dt);
mon6 = month(synoptic_dt);
yr6  = year(synoptic_dt);
clear k t_obs t_rounded keep_idx synoptic_offsets d_start d_end t_days t_synoptic ind dt_best window dt loc sorted_ind order dup_mask dup_vals slots best remove missing synoptic_dt temp1hr dewpt1hr LWEpr1hr hur1hr plev1hr DATE
tempK6hr=(temp6hr-32) *(5/9) +273.15;
dewptK6hr=(dewpt6hr-32) *(5/9) +273.15;
