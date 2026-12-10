clear; close all
cd /mnt/WD_Elements/thetaE_Obs/
station="ABE";
file1=readtable("ABE_1997-2005.csv");
file2=readtable("ABE_2006-2014.csv");
file3=readtable("ABE_2015-2024.csv");

[LWEpr1hr_full,dewptK6hr,tempK6hr,plev6hr, yr6, mon6, DAY6, hr6,t_hourly_full]=loadobs(file1,file2,file3);

theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,'omitnan');
[theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
    stdEr(theta_E, yr6, mon6, DAY6, hr6);

[composite_mean, composite_anom, composite_SE, lag_axis, ...
          event_dates, theta_E_precursor, theta_E_anom_precursor, ...
          R99_threshold, n_events] = ...
    theta_e_before_R99(theta_E, theta_E_anom, LWEpr1hr_full, yr6, mon6, DAY6, hr6,station,t_hourly_full);
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Plots/
print -dpng 'ABE-ThetaE.png'
pause(0.5)
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Obs/
save ABE.mat theta_E_anom_precursor theta_E_precursor R99_threshold
%%
clear
    % fprintf('\n--- Composite theta_E Anomaly at Key Lead Times ---\n');
    % fprintf('%-12s %-15s %-10s\n', 'Lead Time', 'Mean Anom (K)', 'SE (K)');
    % for kl = [72 48 24 12 6 0]
    %     idx = find(lag_hours == kl, 1);
    %     fprintf('-%2dhr:       %+.2f K          ±%.2f K\n', ...
    %         kl, composite_anom(idx), composite_SE(idx));
    % end


cd /mnt/WD_Elements/thetaE_Obs/
station="BDL";
file1=readtable("BDL_1997-2005.csv");
file2=readtable("BDL_2006-2014.csv");
file3=readtable("BDL_2015-2024.csv");

[LWEpr1hr_full,dewptK6hr,tempK6hr,plev6hr, yr6, mon6, DAY6, hr6,t_hourly_full]=loadobs(file1,file2,file3);

theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,'omitnan');
[theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
    stdEr(theta_E, yr6, mon6, DAY6, hr6);

[composite_mean, composite_anom, composite_SE, lag_axis, ...
          event_dates, theta_E_precursor, theta_E_anom_precursor, ...
          R99_threshold, n_events] = ...
    theta_e_before_R99(theta_E,theta_E_anom,LWEpr1hr_full,yr6,mon6,DAY6,hr6,station, t_hourly_full);
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Plots/
print -dpng 'BDL-ThetaE.png'
pause(0.5)
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Obs/
save BDL.mat theta_E_anom_precursor theta_E_precursor R99_threshold


clear



cd /mnt/WD_Elements/thetaE_Obs/
station="BGR";
file1=readtable("BGR_1997-2005.csv");
file2=readtable("BGR_2006-2014.csv");
file3=readtable("BGR_2015-2024.csv");

[LWEpr1hr_full,dewptK6hr,tempK6hr,plev6hr, yr6, mon6, DAY6, hr6,t_hourly_full]=loadobs(file1,file2,file3);

theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,'omitnan');
[theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
    stdEr(theta_E, yr6, mon6, DAY6, hr6);

[composite_mean, composite_anom, composite_SE, lag_axis, ...
          event_dates, theta_E_precursor, theta_E_anom_precursor, ...
          R99_threshold, n_events] = ...
    theta_e_before_R99(theta_E,theta_E_anom,LWEpr1hr_full,yr6,mon6,DAY6,hr6,station, t_hourly_full);
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Plots/
print -dpng 'BGR-ThetaE.png'
pause(0.5)
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Obs/
save BGR.mat theta_E_anom_precursor theta_E_precursor R99_threshold
clear




cd /mnt/WD_Elements/thetaE_Obs/
station="CAR";
file1=readtable("CAR_1997-2005.csv");
file2=readtable("CAR_2006-2014.csv");
file3=readtable("CAR_2015-2024.csv");

[LWEpr1hr_full,dewptK6hr,tempK6hr,plev6hr, yr6, mon6, DAY6, hr6,t_hourly_full]=loadobs(file1,file2,file3);

theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,'omitnan');
[theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
    stdEr(theta_E, yr6, mon6, DAY6, hr6);

[composite_mean, composite_anom, composite_SE, lag_axis, ...
          event_dates, theta_E_precursor, theta_E_anom_precursor, ...
          R99_threshold, n_events] = ...
    theta_e_before_R99(theta_E,theta_E_anom,LWEpr1hr_full,yr6,mon6,DAY6,hr6,station, t_hourly_full);
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Plots/
print -dpng 'CAR-ThetaE.png'
pause(0.5)
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Obs/
save CAR.mat theta_E_anom_precursor theta_E_precursor R99_threshold
clear


%%
cd /mnt/WD_Elements/thetaE_Obs/
station="HTS";
file1=readtable("HTS_1997-2005.csv");
file2=readtable("HTS_2006-2014.csv");
file3=readtable("HTS_2015-2024.csv");

[LWEpr1hr_full,dewptK6hr,tempK6hr,plev6hr, yr6, mon6, DAY6, hr6,t_hourly_full]=loadobs(file1,file2,file3);

theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,'omitnan');
[theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
    stdEr(theta_E, yr6, mon6, DAY6, hr6);

[composite_mean, composite_anom, composite_SE, lag_axis, ...
          event_dates, theta_E_precursor, theta_E_anom_precursor, ...
          R99_threshold, n_events] = ...
    theta_e_before_R99(theta_E,theta_E_anom,LWEpr1hr_full,yr6,mon6,DAY6,hr6,station, t_hourly_full);
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Plots/
print -dpng 'HTS-ThetaE.png'
pause(0.5)
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Obs/
save HTS.mat theta_E_anom_precursor theta_E_precursor R99_threshold
clear




cd /mnt/WD_Elements/thetaE_Obs/
station="ROA";
file1=readtable("ROA_1997-2005.csv");
file2=readtable("ROA_2006-2014.csv");
file3=readtable("ROA_2015-2024.csv");

[LWEpr1hr_full,dewptK6hr,tempK6hr,plev6hr, yr6, mon6, DAY6, hr6,t_hourly_full]=loadobs(file1,file2,file3);

theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
theta_Eavg=mean(theta_E,'omitnan');
[theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
    stdEr(theta_E, yr6, mon6, DAY6, hr6);

[composite_mean, composite_anom, composite_SE, lag_axis, ...
          event_dates, theta_E_precursor, theta_E_anom_precursor, ...
          R99_threshold, n_events] = ...
    theta_e_before_R99(theta_E,theta_E_anom,LWEpr1hr_full,yr6,mon6,DAY6,hr6,station, t_hourly_full);
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Plots/
print -dpng 'ROA-ThetaE.png'
cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Obs/
save ROA.mat theta_E_anom_precursor theta_E_precursor R99_threshold
pause(0.5)
clear




% Station TRI is missing surface pressure for 1997-2014, use SLP or omit?

% cd /mnt/WD_Elements/thetaE_Obs/
% station="TRI";
% file1=readtable("TRI_1997-2005.csv");
% file2=readtable("TRI_2006-2014.csv");
% file3=readtable("TRI_2015-2024.csv");
% 
% [LWEpr6hr,dewptK6hr,tempK6hr,plev6hr, yr6, mon6, DAY6, hr6,t_hourly_full]=loadobs(file1,file2,file3);
% 
% theta_E=theta_e(dewptK6hr,tempK6hr,plev6hr);
% theta_Eavg=mean(theta_E,'omitnan');
% [theta_E_anom, clim_mean, clim_SE, clim_n, clim_std] = ...
%     stdEr(theta_E, yr6, mon6, DAY6, hr6);
% 
% [composite_mean, composite_anom, composite_SE, lag_axis, ...
%           event_dates, theta_E_precursor, theta_E_anom_precursor, ...
%           R99_threshold, n_events] = ...
%     theta_e_before_R99(theta_E,theta_E_anom,LWEpr6hr,yr6,mon6,DAY6,hr6,station, t_hourly_full);
% cd /home/ethanchow/Desktop/'matlab files'/EquivalentPotentialTemp/Plots/
% print -dpng 'TRI-ThetaE.png'
% pause(0.5)
% clear