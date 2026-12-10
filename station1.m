cd /mnt/WD_Elements/thetaE_Obs/
clear
close all
station="USW00003812";
    synoptic_hrs = [1, 7, 13, 19];

data=readtable('USW00003812_6hourly.csv');
dt = datetime(data.TargetDateTime);
hr6  = hour(dt);
DAY6 = day(dt);
mon6 = month(dt);
yr6  = year(dt);
doy=cat(2,yr6,mon6,DAY6);
temp=data.temperature;
pres=data.station_level_pressure;
RH=data.relative_humidity;
precip=data.precip_6hr_accum;
alpha= (17.625*temp) ./ (243.04+temp) + log (RH/100);
dewpt=(243.04 *alpha) ./(17.625-alpha);
clear RH alpha data
temp=temp+273.15;
dewpt=dewpt+273.15;
thetaE=theta_e(dewpt,temp,pres);
clear dewpt temp pres
thetaE_avg=mean(thetaE,'omitnan');
day_ind=zeros(length(precip)/4 , 4);
cd /home/ethanchow/Downloads/ghcnd_precip/
pr_data=readtable("USW00003812_daily_precip.csv");

pr = pr_data.prcp_mm;
pr_dates = datetime(pr_data.date);   
R99_threshold = prctile(pr, 99);
extreme_mask = pr >= R99_threshold;
event_dates = datenum(pr_dates(extreme_mask));  
n_events = numel(event_dates);
   

t6_datenum = datenum(yr6, mon6, DAY6) + hr6/24;
n_steps=12;
lag_hours = (0:n_steps) * 6;     
thetaE_precursor  = NaN(n_events, n_steps + 1);
thetaE_anom_precursor = NaN(n_events, n_steps + 1);




n_hrs= numel(synoptic_hrs);
n_doy= 366;
doys_all = day(datetime(yr6, mon6, DAY6), 'dayofyear');
[clim_mean, clim_SE, clim_n, clim_std] = SE(thetaE, yr6, mon6, DAY6, hr6,synoptic_hrs);

    % Leap day 
doy_feb28 = day(datetime(2001, 2, 28), 'dayofyear');  % 59
doy_mar1  = day(datetime(2001,  3,  1), 'dayofyear'); % 60
doy_feb29 = 366;

for h = 1:n_hrs
   clim_mean(doy_feb29, h) = mean([clim_mean(doy_feb28, h), ...
   clim_mean(doy_mar1,  h)]);
end

clim_ref = NaN(size(thetaE));

for i = 1:numel(thetaE)
      this_doy = doys_all(i);
    if mon6(i) == 2 && DAY6(i) == 29
            this_doy = doy_feb29;
    end
      this_h = find(synoptic_hrs == hr6(i), 1);
    if ~isempty(this_h)
          clim_ref(i) = clim_mean(this_doy, this_h);
    end
   
end
    thetaE_anom = thetaE - clim_ref;


    % % SE plots 
    % hr_labels = {'1:00','7:00','13:00','19:00'};
    % %SE_ratio  = clim_SE ./ clim_std;
    % 
    % figure('Position', [100 100 1200 800]);
    % 
    % subplot(2,1,1)
    % plot(1:n_doy, clim_SE)
    % legend(hr_labels, 'Location', 'best')
    % xlabel('Day of Year')
    % ylabel('Standard Error (K)')
    % title('\thetaE Interannual Mean SE')
    % grid on
    % 
    % subplot(2,1,2)
    % plot(1:n_doy, clim_std)
    % legend(hr_labels, 'Location', 'best')
    % xlabel('Day of Year')
    % ylabel('\sigma')
    % title('Interannual \thetaE \sigma')
    % grid on







    


for e = 1:n_events
    for s = 1:n_steps+1
            target_time = event_dates(e) - lag_hours(s) / 24;
            [min_dt, idx] = min(abs(t6_datenum - target_time));
        if min_dt <= 3/24
           thetaE_precursor(e, s) = thetaE(idx);
           thetaE_anom_precursor(e, s) = thetaE_anom(idx);
        end
    end
end
    

    % Composites 
composite_mean= mean(thetaE_precursor, 1, 'omitnan');
composite_anom= mean(thetaE_anom_precursor,1, 'omitnan');
composite_std = std(thetaE_anom_precursor,0, 1, 'omitnan');
composite_SE = composite_std / sqrt(n_events);
lag_axis  = fliplr(lag_hours);  

    % plots 
figure('Position', [100 100 1000 700]);


subplot(2,1,1)
fill([lag_axis, fliplr(lag_axis)], ...
[fliplr(composite_mean - composite_SE), composite_mean + composite_SE], ...
[0.7 0.85 1], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on
 plot(lag_axis, fliplr(composite_mean), 'b-', 'LineWidth', 2)
xlabel('Hours Before Event', 'FontSize', 14)
ylabel('\thetaE (K)', 'FontSize', 14)
 title(station+ ' \thetaE Before R99 Events')
 grid on; set(gca, 'XDir', 'reverse', 'FontSize', 16)
xlim([0 72])
ylim([290 330])

subplot(2,1,2)
 fill([lag_axis, fliplr(lag_axis)], ...
 [fliplr(composite_anom - composite_SE), composite_anom + composite_SE], ...
 [1 0.75 0.75], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on
 plot(lag_axis, fliplr(composite_anom), 'r-', 'LineWidth', 2)
yline(0, 'k--')
xlabel('Hours Before Event', 'FontSize', 14)
ylabel('\thetaE Anomaly (K)', 'FontSize', 14)
title('\thetaE Anomaly Before R99 Events')
grid on; set(gca, 'XDir', 'reverse', 'FontSize', 16)
xlim([0 72])
 ylim([0 10])

    % --- Summary table ---
fprintf('\n--- Composite thetaE Anomaly at Key Lead Times ---\n');
fprintf('%-12s %-15s %-10s\n', 'Lead Time', 'Mean Anom (K)', 'SE (K)');
for kl = [72 48 24 12 6 0]
    idx = find(lag_hours == kl, 1);
    fprintf('-%2dhr:       %+.2f K          ±%.2f K\n', ...
    kl, composite_anom(idx), composite_SE(idx));
end
function [clim_mean, clim_SE, clim_n, clim_std] = SE(thetaE, yr6, mon6, DAY6, hr6,synoptic_hrs)

n_hrs = length(synoptic_hrs);
n_doy = 366;
doys_all = day(datetime(yr6, mon6, DAY6), 'dayofyear');  % 1–365/366
clim_mean = NaN(n_doy, n_hrs);
clim_SE = NaN(n_doy, n_hrs);
clim_n = NaN(n_doy, n_hrs);
clim_std = NaN(n_doy, n_hrs);

for d = 1:n_doy
    for h = 1:n_hrs
        slot_mask = (doys_all == d) & (hr6 == synoptic_hrs(h));
        vals = thetaE(slot_mask);
        vals = vals(~isnan(vals));
       n = numel(vals);

    if n < 2, continue; end

      clim_n(d,h)= n;
      clim_mean(d,h)= mean(vals);
      clim_std(d,h)= std(vals);
      clim_SE(d,h)= clim_std(d,h) / sqrt(n);
    end
end
end