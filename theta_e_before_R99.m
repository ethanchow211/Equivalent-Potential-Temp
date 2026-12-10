function [composite_mean, composite_anom, composite_SE, lag_axis, ...
          event_dates, theta_E_precursor, theta_E_anom_precursor, ...
          R99_threshold, n_events] = ...
    theta_e_before_R99(theta_E, theta_E_anom, LWEpr1hr_full, yr6, mon6, DAY6, hr6,station,t_hourly_full)

    n_steps  = 12;                       % 72 hr / 6 hr = 12 steps
    lag_hours = (0:n_steps) * 6;         % 0,6,12,...,72 (col 1 = event onset)

    %  Daily precipitation totals 
    unique_days = unique(floor(t_hourly_full));
n_days      = length(unique_days);

daily_precip = NaN(n_days, 1);
daily_dates  = unique_days;

for d = 1:n_days
    day_mask        = floor(t_hourly_full) == unique_days(d);
    daily_precip(d) = nansum(LWEpr1hr_full(day_mask));
end


% --- Step 2: Compute R99 threshold (all days including zero precip) ---
R99_threshold = prctile(daily_precip, 99);



    extreme_mask = daily_precip >= R99_threshold;
    event_dates  = unique_days(extreme_mask);
    n_events     = numel(event_dates);
   

    %  Precursor matrix extraction 
    t6_datenum = datenum(yr6, mon6, DAY6) + hr6/24;

    theta_E_precursor      = NaN(n_events, n_steps + 1);
    theta_E_anom_precursor = NaN(n_events, n_steps + 1);

    for e = 1:n_events
        for s = 0:n_steps
            target_time   = event_dates(e) - lag_hours(s+1) / 24;
            [min_dt, idx] = min(abs(t6_datenum - target_time));
            if min_dt <= 3/24
                theta_E_precursor(e, s+1)      = theta_E(idx);
                theta_E_anom_precursor(e, s+1) = theta_E_anom(idx);
            end
        end
    end
    

    % Composites 
    composite_mean = mean(theta_E_precursor,      1, 'omitnan');
    composite_anom = mean(theta_E_anom_precursor, 1, 'omitnan');
    composite_std  = std(theta_E_anom_precursor,  0, 1, 'omitnan');
    composite_SE   = composite_std / sqrt(n_events);
    lag_axis       = fliplr(lag_hours);  

    % Composite plots 
    figure('Position', [100 100 1000 700]);

    subplot(2,1,1)
    fill([lag_axis, fliplr(lag_axis)], ...
         [fliplr(composite_mean - composite_SE), composite_mean + composite_SE], ...
         [0.7 0.85 1], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on
    plot(lag_axis, fliplr(composite_mean), 'b-', 'LineWidth', 2)
    xlabel('Hours Before Event', 'FontSize', 14)
    ylabel('\theta_e (K)', 'FontSize', 14)
    title(station+ ' \theta_e Before R99 Events')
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
    ylabel('\theta_e Anomaly (K)', 'FontSize', 14)
    title('\theta_e Anomaly Before R99 Events')
    grid on; set(gca, 'XDir', 'reverse', 'FontSize', 16)
    xlim([0 72])
    ylim([-3 10])

    % % --- Summary table ---
    % fprintf('\n--- Composite theta_E Anomaly at Key Lead Times ---\n');
    % fprintf('%-12s %-15s %-10s\n', 'Lead Time', 'Mean Anom (K)', 'SE (K)');
    % for kl = [72 48 24 12 6 0]
    %     idx = find(lag_hours == kl, 1);
    %     fprintf('-%2dhr:       %+.2f K          ±%.2f K\n', ...
    %         kl, composite_anom(idx), composite_SE(idx));
    % end
end