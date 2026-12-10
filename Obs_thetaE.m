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

synoptic_dt = datetime(t_synoptic, 'ConvertFrom', 'datenum');
hr6  = hour(synoptic_dt);
DAY6 = day(synoptic_dt);
mon6 = month(synoptic_dt);
yr6  = year(synoptic_dt);
clear k t_obs t_rounded keep_idx synoptic_offsets d_start d_end t_days t_synoptic ind dt_best window dt loc sorted_ind order dup_mask dup_vals slots best remove missing synoptic_dt temp1hr dewpt1hr LWEpr1hr hur1hr plev1hr DATE
tempK6hr=(temp6hr-32) *(5/9) +273.15;
dewptK6hr=(dewpt6hr-32) *(5/9) +273.15;
theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,'omitnan');

[clim_mean, clim_SE, clim_n, clim_std] = stdEr(theta_E, yr6, mon6, DAY6, hr6);

synoptic_hrs = [1, 7, 13, 19];
n_hrs = length(synoptic_hrs);
n_doy = 366;
doys_all = day(datetime(yr6, mon6, DAY6), 'dayofyear');
%% plots

figure('Position',[100 100 1200 800]);
hr_labels = {'1:00','7:00','13:00','19:00'};

% SE 
subplot(2,1,1)
plot(1:n_doy, clim_SE)
legend(hr_labels, 'Location','best')
xlabel('Day of Year')
ylabel('Standard Error (K)')
title('\theta_e Climatological Mean SE')
grid on

SE_ratio = clim_SE ./ clim_std;
%  SE/σ ratio
subplot(2,1,2)
plot(1:n_doy, SE_ratio)
legend(hr_labels, 'Location','best')
xlabel('Day of Year')
ylabel('SE / \sigma')
title('SE Relative to Interannual \sigma')
grid on

%% theta e anomaly


% Leap Year Fix
doy_feb28 = day(datetime(2001, 2, 28), 'dayofyear');  % 59
doy_mar1  = day(datetime(2001, 3,  1), 'dayofyear');  % 60
doy_feb29 = 366;

for h = 1:n_hrs
    clim_mean(doy_feb29, h) = mean([clim_mean(doy_feb28, h), clim_mean(doy_mar1, h)]);
end

clim_ref = NaN(size(theta_E));

for i = 1:length(theta_E)
    this_doy = doys_all(i);
    if mon6(i) == 2 && DAY6(i) == 29
        this_doy = doy_feb29;
    end
    this_h = find(synoptic_hrs == hr6(i));
    if ~isempty(this_h)
        clim_ref(i) = clim_mean(this_doy, this_h);
    end
end

theta_E_anom = theta_E - clim_ref;

fprintf('theta_E_anom computed. NaNs: %d / %d\n', sum(isnan(theta_E_anom)), length(theta_E_anom));

%% R99

% --- Step 1: Compute daily precipitation totals from 6-hourly data ---
unique_days = unique(datenum(yr6, mon6, DAY6));
n_days      = length(unique_days);

daily_precip = NaN(n_days, 1);
daily_dates  = NaN(n_days, 1);

for d = 1:n_days
    day_mask         = datenum(yr6, mon6, DAY6) == unique_days(d);
    daily_precip(d)  = nansum(LWEpr6hr(day_mask));  % sum all 6-hrly obs for that day
    daily_dates(d)   = unique_days(d);
end

fprintf('Daily precip computed: %d days\n', n_days);

% --- Step 2: Compute R99 threshold (all days including zero precip) ---
R99_threshold = prctile(daily_precip, 99);
fprintf('R99 threshold (all days): %.2f inches\n', R99_threshold);

% --- Step 3: Identify extreme event days ---
extreme_mask = daily_precip >= R99_threshold;
extreme_days = daily_dates(extreme_mask);
n_events     = length(extreme_days);

fprintf('Extreme precipitation events (R99): %d\n', n_events);

% --- Step 4: Extract θe and θe anomaly for 72hrs before each event ---
% 72 hours = 12 synoptic steps at 6-hourly resolution
n_steps   = 12;   % 72hr / 6hr
lag_hours = (0:n_steps) * 6;   % 0, 6, 12, ... 72 hrs before event
% lag_hours(1)=0 is event onset, lag_hours(end)=72 is furthest precursor

% Preallocate: rows = events, cols = lag steps (0 to -72hr)
theta_E_precursor      = NaN(n_events, n_steps + 1);
theta_E_anom_precursor = NaN(n_events, n_steps + 1);
event_dates_out        = NaN(n_events, 1);

% Convert 6-hourly timestamps to datenum for matching
t6_datenum = datenum(yr6, mon6, DAY6) + hr6/24;

for e = 1:n_events
    event_onset = extreme_days(e);
    event_dates_out(e) = event_onset;

    for s = 0:n_steps
        target_time = event_onset - lag_hours(s+1) / 24;

        dt       = abs(t6_datenum - target_time);
        [min_dt, idx] = min(dt);

        if min_dt <= 3/24 
            theta_E_precursor(e, s+1)      = theta_E(idx);
            theta_E_anom_precursor(e, s+1) = theta_E_anom(idx);
        end
    end
end

fprintf('Precursor matrix size: %d events × %d time steps\n', ...
    n_events, n_steps + 1);

composite_mean=mean(theta_E_precursor,1,'omitnan');   % mean across events
composite_anom=mean(theta_E_anom_precursor, 1,'omitnan');   % mean anomaly across events
composite_std=std(theta_E_anom_precursor,  0, 1,'omitnan');
composite_SE=composite_std / sqrt(n_events);
lag_axis=fliplr(lag_hours);   % 72 to 0 hrs 

%% plot

figure('Position', [100 100 1000 700]);

%Panel 1: Raw θe
subplot(2,1,1)
fill([lag_axis, fliplr(lag_axis)], ...
     [fliplr(composite_mean - composite_SE), composite_mean + composite_SE], ...
     [0.7 0.85 1], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on
plot(lag_axis, fliplr(composite_mean), 'b-', 'LineWidth', 2)
xlabel('Hours Before Event','FontSize',14)
ylabel('\theta_e (K)','FontSize',14)
title('AVL \theta_e Before R99 Events')
grid on; set(gca, 'XDir', 'reverse')
xlim([0 72])
ax = gca;
ax.FontSize = 16; 

% Panel 2: θe anomaly
subplot(2,1,2)
fill([lag_axis, fliplr(lag_axis)], ...
     [fliplr(composite_anom - composite_SE), composite_anom + composite_SE], ...
     [1 0.75 0.75], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on
plot(lag_axis, fliplr(composite_anom), 'r-', 'LineWidth', 2)
yline(0, 'k--')
xlabel('Hours Before Event','FontSize',14)
ylabel('\theta_e Anomaly (K)','FontSize',14)

title('\theta_e Anomaly Before R99 Events')
grid on; set(gca, 'XDir', 'reverse')
xlim([0 72])
ax = gca;
ax.FontSize = 16; 


%% table

fprintf('\n--- Composite θe Anomaly at Key Lead Times ---\n');
fprintf('%-12s %-15s %-10s\n', 'Lead Time', 'Mean Anom (K)', 'SE (K)');
key_lags = [72 48 24 12 6 0];
for kl = key_lags
    idx = find(lag_hours == kl);
    fprintf('-%2dhr:       %+.2f K          ±%.2f K\n', ...
        kl, composite_anom(idx), composite_SE(idx));
end