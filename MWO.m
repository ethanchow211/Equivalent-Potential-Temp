clear; close all
cd /mnt/WD_Elements/thetaE_Obs/
data = readtable("MWOBS_SUMT_b16_synoptics.csv");


synoptic_dt = datetime(data.date, 'InputFormat', 'yyyy-MM-dd HH:mm:ss');


yr_mask= year(synoptic_dt) >= 1997 & year(synoptic_dt) <= 2024;
data= data(yr_mask, :);
synoptic_dt= synoptic_dt(yr_mask);



temp6hr= data.dry_bulb;
dewpt6hr= data.dewpoint;
LWEpr6hr= data.precipitation;
hur6hr = data.relative_humidity;
plev6hr= data.pressure_mb;

hr6= hour(synoptic_dt);
DAY6= day(synoptic_dt);
mon6= month(synoptic_dt);
yr6= year(synoptic_dt);

LWEpr6hr(isnan(LWEpr6hr)) = 0;

bad_plev = plev6hr == 0 | plev6hr < 500 | isnan(plev6hr);plev6hr(bad_plev)  = NaN;
temp6hr(bad_plev)= NaN;
dewpt6hr(bad_plev) = NaN;

tempK6hr = (temp6hr  - 32) * (5/9) + 273.15;
dewptK6hr = (dewpt6hr - 32) * (5/9) + 273.15;
theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,"all");

years_all= unique(yr6);
n_years = length(years_all);
doys_all= day(datetime(yr6, mon6, DAY6), 'dayofyear');
synoptic_hrs = [1, 7, 13, 19];
n_hrs = length(synoptic_hrs);
n_doy= 366;

clim_mean = NaN(n_doy, n_hrs);
clim_SE= NaN(n_doy, n_hrs);
clim_n = NaN(n_doy, n_hrs);
clim_std= NaN(n_doy, n_hrs);

for d = 1:n_doy
    for h = 1:n_hrs
        slot_mask = (doys_all == d) & (hr6 == synoptic_hrs(h));
        vals = theta_E(slot_mask);
        vals = vals(~isnan(vals));
        n    = length(vals);
        if n < 2, continue; end
        clim_n(d,h)    = n;
        clim_mean(d,h) = mean(vals);
        clim_std(d,h)  = std(vals);
        clim_SE(d,h)   = std(vals) / sqrt(n);
    end
end

figure('Position',[100 100 1200 800]);
hr_labels = {'1:00','7:00','13:00','19:00'};

% SE 
%subplot(2,1,1)
plot(1:n_doy, clim_SE)
legend(hr_labels, 'Location','best')
xlabel('Day of Year')
ylabel('Standard Error (K)')
title('MWOBS \theta_e Interannual Mean SE')
grid on
ax = gca; ax.FontSize = 16;
% SE_ratio = clim_SE ./ clim_std;
% %  SE/σ ratio
% subplot(2,1,2)
% plot(1:n_doy, clim_std)
% legend(hr_labels, 'Location','best')
% xlabel('Day of Year')
% ylabel('\sigma')
% title('MWOBS \theta_e Interannual Mean \sigma')
% grid on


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



unique_days  = unique(datenum(yr6, mon6, DAY6));
n_days       = length(unique_days);
daily_precip = NaN(n_days, 1);
daily_dates  = NaN(n_days, 1);

for d = 1:n_days
    day_mask        = datenum(yr6, mon6, DAY6) == unique_days(d);
    daily_precip(d) = nansum(LWEpr6hr(day_mask));
    daily_dates(d)  = unique_days(d);
end


R99_threshold = prctile(daily_precip, 99);

extreme_mask = daily_precip >= R99_threshold;
extreme_days = daily_dates(extreme_mask);
n_events     = length(extreme_days);


%% === θe PRECURSOR EXTRACTION ===

n_steps   = 12;
lag_hours = (0:n_steps) * 6;

theta_E_precursor      = NaN(n_events, n_steps + 1);
theta_E_anom_precursor = NaN(n_events, n_steps + 1);
event_dates_out        = NaN(n_events, 1);

t6_datenum = datenum(yr6, mon6, DAY6) + hr6/24;

for e = 1:n_events
    event_onset        = extreme_days(e);
    event_dates_out(e) = event_onset;

    for s = 0:n_steps
        target_time       = event_onset - lag_hours(s+1) / 24;
        dt                = abs(t6_datenum - target_time);
        [min_dt, idx]     = min(dt);
        if min_dt <= 3/24
            theta_E_precursor(e, s+1)      = theta_E(idx);
            theta_E_anom_precursor(e, s+1) = theta_E_anom(idx);
        end
    end
end

fprintf('Precursor matrix size: %d events × %d time steps\n', n_events, n_steps + 1);

composite_mean = mean(theta_E_precursor,      1, 'omitnan');
composite_anom = mean(theta_E_anom_precursor, 1, 'omitnan');
composite_std  = std(theta_E_anom_precursor,  0, 1, 'omitnan');
composite_SE   = composite_std / sqrt(n_events);
lag_axis       = fliplr(lag_hours);   % 72 to 0

%% plotting

figure('Position', [100 100 1000 700]);


subplot(2,1,1)
fill([lag_axis, fliplr(lag_axis)], ...
     [fliplr(composite_mean - composite_SE), composite_mean + composite_SE], ...
     [0.7 0.85 1], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on
plot(lag_axis, fliplr(composite_mean), 'b-', 'LineWidth', 2)
xlabel('Hours Before Event', 'FontSize', 14)
ylabel('\theta_e (K)', 'FontSize', 14)
title('MWOBS \theta_e Before R99 Events')
grid on; set(gca, 'XDir', 'reverse')
xlim([0 72])
ylim([290 330])
ax = gca; ax.FontSize = 16;


subplot(2,1,2)
fill([lag_axis, fliplr(lag_axis)], ...
     [fliplr(composite_anom - composite_SE), composite_anom + composite_SE], ...
     [1 0.75 0.75], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on
plot(lag_axis, fliplr(composite_anom), 'r-', 'LineWidth', 2)
yline(0, 'k--')
xlabel('Hours Before Event', 'FontSize', 14)
ylabel('\theta_e Anomaly (K)', 'FontSize', 14)
title('\theta_e Anomaly Before R99 Events')
grid on; set(gca, 'XDir', 'reverse')
xlim([0 72])
ylim([0 10])
ax = gca; ax.FontSize = 16;
% 
% %% === SUMMARY TABLE ===
% 
% fprintf('\n--- Composite θe Anomaly at Key Lead Times ---\n');
% fprintf('%-12s %-15s %-10s\n', 'Lead Time', 'Mean Anom', 'SE');
% key_lags = [72 48 24 12 6 0];
% for kl = key_lags
%     idx = find(lag_hours == kl);
%     fprintf('-%2dhr:       %+.2f K          ±%.2f K\n', ...
%         kl, composite_anom(idx), composite_SE(idx));
% end