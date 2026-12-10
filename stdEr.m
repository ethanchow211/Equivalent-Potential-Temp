function [theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
    stdEr(theta_E, yr6, mon6, DAY6, hr6)


    synoptic_hrs = [1, 7, 13, 19];
    n_hrs        = numel(synoptic_hrs);
    n_doy        = 366;

    doys_all = day(datetime(yr6, mon6, DAY6), 'dayofyear');

% AVL script — right after computing clim_mean/clim_n
slot_mask = (doys_all==200) & (hr6==13);
fprintf('AVL yrs/vals at doy200,hr13: %s\n', mat2str([yr6(slot_mask), theta_E(slot_mask)]));

    [clim_mean, clim_SE, clim_n, clim_std] = SE(theta_E, yr6, mon6, DAY6, hr6);

    % Leap day 
    doy_feb28 = day(datetime(2001, 2, 28), 'dayofyear');  % 59
    doy_mar1  = day(datetime(2001,  3,  1), 'dayofyear'); % 60
    doy_feb29 = 366;

    for h = 1:n_hrs
        clim_mean(doy_feb29, h) = mean([clim_mean(doy_feb28, h), ...
         clim_mean(doy_mar1,  h)]);
    end

    clim_ref = NaN(size(theta_E));

    for i = 1:numel(theta_E)
        this_doy = doys_all(i);
        if mon6(i) == 2 && DAY6(i) == 29
            this_doy = doy_feb29;
        end
        this_h = find(synoptic_hrs == hr6(i), 1);
        if ~isempty(this_h)
            clim_ref(i) = clim_mean(this_doy, this_h);
        end
    end

    theta_E_anom = theta_E - clim_ref;


    % SE plots 
    hr_labels = {'1:00','7:00','13:00','19:00'};
    %SE_ratio  = clim_SE ./ clim_std;

    figure('Position', [100 100 1200 800]);

    subplot(2,1,1)
    plot(1:n_doy, clim_SE)
    legend(hr_labels, 'Location', 'best')
    xlabel('Day of Year')
    ylabel('Standard Error (K)')
    title('\theta_e Interannual Mean SE')
    grid on

    subplot(2,1,2)
    plot(1:n_doy, clim_std)
    legend(hr_labels, 'Location', 'best')
    xlabel('Day of Year')
    ylabel('\sigma')
    title('Interannual \theta_e \sigma')
    grid on




    function [clim_mean, clim_SE, clim_n, clim_std] = SE(theta_E, yr6, mon6, DAY6, hr6)

    synoptic_hrs = [1, 7, 13, 19];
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
            vals = theta_E(slot_mask);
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
end