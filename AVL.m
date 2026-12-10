clear; %close all
cd /mnt/WD_Elements/thetaE_Obs/
file1=readtable("AVL_1997-2005.csv");
file2=readtable("AVL_2006-2014.csv");
file3=readtable("AVL_2015-2024.csv");

temp1hr= cat(1,file1.HourlyDryBulbTemperature,file2.HourlyDryBulbTemperature,   file3.HourlyDryBulbTemperature);
dewpt1hr= cat(1,file1.HourlyDewPointTemperature, file2.HourlyDewPointTemperature,   file3.HourlyDewPointTemperature);
LWEpr1hr= cat(1,file1.HourlyPrecipitation, file2.HourlyPrecipitation,         file3.HourlyPrecipitation);
hur1hr = cat(1,file1.HourlyRelativeHumidity, file2.HourlyRelativeHumidity,      file3.HourlyRelativeHumidity);
plev1hr= cat(1,file1.HourlyStationPressure, file2.HourlyStationPressure,       file3.HourlyStationPressure);

REPORT_TYPE = cat(1, file1.REPORT_TYPE, file2.REPORT_TYPE, file3.REPORT_TYPE);



DATE = cat(1, file1.DATE, file2.DATE, file3.DATE);
clear file1 file2 file3
LWEpr1hr(isnan(LWEpr1hr)) = 0;
t_obs = datenum(DATE);             
t_obs_utc = datenum(DATE + hours(5));  


t_rounded = round(t_obs * 1440) / 1440; 
[~, keep_idx] = unique(t_rounded, 'first');
t_obs = t_obs(keep_idx);
t_obs_utc = t_obs_utc(keep_idx);     
temp1hr = temp1hr(keep_idx);
dewpt1hr = dewpt1hr(keep_idx);
LWEpr1hr = LWEpr1hr(keep_idx);
hur1hr= hur1hr(keep_idx);
plev1hr= plev1hr(keep_idx);
REPORT_TYPE = REPORT_TYPE(keep_idx);  

FM15_mask= strcmp(strtrim(REPORT_TYPE), 'FM-15');
synoptic_offsets = [1, 7, 13, 19] / 24;  

d_start  = floor(t_obs_utc(1));
d_end = floor(t_obs_utc(end));
t_days= (d_start : 1 : d_end)';
t_synoptic = sort(reshape(t_days + synoptic_offsets, [], 1));

t_synoptic(t_synoptic < t_obs_utc(1) - 3/24) = [];
t_synoptic(t_synoptic > t_obs_utc(end) + 3/24) = [];

ind = nan(length(t_synoptic), 1);
dt_best = inf(length(t_synoptic), 1);

for k = 1:length(t_synoptic)
    window = find(t_obs_utc >= t_synoptic(k) - 3/24 & ...
                  t_obs_utc <= t_synoptic(k) + 3/24);
    if isempty(window), continue; end
    [dt, loc] = min(abs(t_obs_utc(window) - t_synoptic(k)));
    ind(k) = window(loc);
    dt_best(k) = dt;
end

[sorted_ind, order] = sort(ind);
dup_mask = [false; diff(sorted_ind) == 0];
dup_vals = unique(sorted_ind(dup_mask));
for k = 1:length(dup_vals)
    slots = order(sorted_ind == dup_vals(k));  
    [~, best] = min(dt_best(slots));
    remove = slots; remove(best) = [];
    ind(remove) = NaN;
    dt_best(remove) = NaN;
end

missing = isnan(ind);


ind(missing) = [];
t_synoptic(missing) = [];

temp6hr = temp1hr(ind);
dewpt6hr = dewpt1hr(ind);
LWEpr6hr = LWEpr1hr(ind);
hur6hr = hur1hr(ind);
plev6hr  = plev1hr(ind) * 33.8639;%Conversion to mb

synoptic_dt = datetime(t_synoptic, 'ConvertFrom', 'datenum');
hr6 = hour(synoptic_dt);
DAY6 = day(synoptic_dt);
mon6 = month(synoptic_dt);
yr6  = year(synoptic_dt);


t_hourly_full = t_obs(FM15_mask);
LWEpr1hr_full = LWEpr1hr(FM15_mask);

clear REPORT_TYPE FM15_mask

 

clear k t_obs t_rounded keep_idx synoptic_offsets d_start d_end t_days t_synoptic ind dt_best window dt loc sorted_ind order dup_mask dup_vals slots best remove missing synoptic_dt temp1hr dewpt1hr LWEpr1hr hur1hr plev1hr DATE
tempK6hr=(temp6hr-32) *(5/9) +273.15;
dewptK6hr=(dewpt6hr-32) *(5/9) +273.15;
theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,'omitnan');

[theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
    stdEr(theta_E, yr6, mon6, DAY6, hr6);



%% R99

unique_days = unique(floor(t_hourly_full));
n_days = length(unique_days);

daily_precip = NaN(n_days, 1);
daily_dates = unique_days;

for d = 1:n_days
    day_mask = floor(t_hourly_full) == unique_days(d);
    daily_precip(d) = nansum(LWEpr1hr_full(day_mask));
end

fprintf('Daily precip computed: %d days\n', n_days);

R99_threshold = prctile(daily_precip, 99);
fprintf('R99 threshold (all days): %.2f inches\n', R99_threshold);



%%
extreme_mask = daily_precip >= R99_threshold;
extreme_days = daily_dates(extreme_mask);
n_events     = length(extreme_days);



n_steps   = 12;  
lag_hours = (0:n_steps) * 6; 

theta_E_precursor= NaN(n_events, n_steps + 1);
theta_E_anom_precursor = NaN(n_events, n_steps + 1);
event_dates_out = NaN(n_events, 1);

t6_datenum = datenum(yr6, mon6, DAY6) + hr6/24;

for e = 1:n_events
    event_onset     = extreme_days(e) + 5/24; 
    event_dates_out(e) = extreme_days(e);    

    for s = 0:n_steps
        target_time = event_onset - lag_hours(s+1) / 24;
        dt          = abs(t6_datenum - target_time);
        [min_dt, idx] = min(dt);
        if min_dt <= 3/24
            theta_E_precursor(e, s+1)      = theta_E(idx);
            theta_E_anom_precursor(e, s+1) = theta_E_anom(idx);
        end
    end
end



composite_mean=mean(theta_E_precursor,1,'omitnan');   
composite_anom=mean(theta_E_anom_precursor, 1,'omitnan');   
composite_std=std(theta_E_anom_precursor,  0, 1,'omitnan');
composite_SE=composite_std / sqrt(n_events);
lag_axis=fliplr(lag_hours);    



fprintf('n_events = %d\n', n_events);
fprintf('R99_threshold = %.4f\n', R99_threshold);
fprintf('First 5 event dates: %s\n', mat2str(datestr(extreme_days(1:5))));
fprintf('composite_mean(lag=0,24,48,72) = %.2f, %.2f, %.2f, %.2f\n', composite_mean([1,5,9,13]));
fprintf('composite_anom(lag=0,24,48,72) = %.2f, %.2f, %.2f, %.2f\n', composite_anom([1,5,9,13]));
fprintf('clim_mean at doy=200,hr=13:00 = %.2f (n=%d)\n', clim_mean(200,3), clim_n(200,3));




%% plot

figure('Position', [100 100 1000 700]);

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
ylim([290 330])
ax = gca;
ax.FontSize = 16; 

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
ylim([0 10])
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