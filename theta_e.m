function theta_E=theta_e(dewpoint_6hr_KELVIN, temp_6hr_KELVIN,station_pressure_6hr_mb)
TL=1./( (1./(dewpoint_6hr_KELVIN-56)) + (log(temp_6hr_KELVIN./dewpoint_6hr_KELVIN)./800)) +56;
e=6.11*exp((17.27*(dewpoint_6hr_KELVIN-273.15)) ./ (dewpoint_6hr_KELVIN-35.85)); 
r=0.622*(e./(station_pressure_6hr_mb-e));
theta_DL=temp_6hr_KELVIN .* ((1000./(station_pressure_6hr_mb-e)).^0.2854) .* ((temp_6hr_KELVIN./TL).^(0.28*r));
theta_E=theta_DL.*exp( ((3036./TL)-1.78) .* r .* (1+ 0.448*r));

end