%load radar 
close all
clear
cd /home/ethanchow/Downloads/
load mrms_nh_daily.mat
[LAT,LON]=meshgrid(lat,lon);
MWOBS_coords= [44.2705 -71.30346];

%nearest gridpt
lat_dist=abs(MWOBS_coords(1)-lat);
lon_dist=abs(MWOBS_coords(2)-lon);
[~,nearest_lat_ind]=min(lat_dist);
[~,nearest_lon_ind]=min(lon_dist);
nearest_point=[nearest_lat_ind nearest_lon_ind];
clear nearest_lon_ind nearest_lat_ind lat_dist lon_dist

%storms above 10mm
extreme_mask=daily_total_mm(:,nearest_point(1), nearest_point(2))>=20;
num_events=nnz(extreme_mask);





