clear; close all
data=readtable("1980-1999_MWOBS_synoptic_data_B16.csv");
temp6hr=data.dry_bulb;
snow6hr=data.snow_fall;
dewpt6hr=data.dewpoint;
LWEpr6hr=data.precipitation;
hur6hr=data.relative_humidity;
plev6hr=data.pressure_mb;
DAY=day(data.date);mon=month(data.date);yr=year(data.date);
dewpt=zeros(size(DAY,1)/4,1);
LWEpr=zeros(size(DAY,1)/4,1);
snow=zeros(size(DAY,1)/4,1);
temp=zeros(size(DAY,1)/4,1);
hur=zeros(size(DAY,1)/4,1);
plev=zeros(size(DAY,1)/4,1);
for i =1:size(dewpt6hr,1) / 4 %Daily Averages
    dewpt(i)=mean(dewpt6hr (((i-1)*4)+1 : (i*4) ),'omitnan' );
    LWEpr(i)=mean(LWEpr6hr (((i-1)*4)+1 : (i*4) ) );
    temp(i)=mean(temp6hr (((i-1)*4)+1 : (i*4) ),'omitnan' );
    snow(i)=mean(snow6hr (((i-1)*4)+1 : (i*4) ) );
    hur(i)=mean(hur6hr (((i-1)*4)+1 : (i*4) ) );
    plev(i)=mean(plev6hr (((i-1)*4)+1 : (i*4) ),'omitnan');
end
LWEpr(isnan(LWEpr))=0;
snow(isnan(snow))=0;
tempK=(temp-32) *(5/9) +273.15;
dewptK=(dewpt-32) *(5/9) +273.15;

tempK6hr=(temp6hr-32) *(5/9) +273.15;
dewptK6hr=(dewpt6hr-32) *(5/9) +273.15;



TL=1./( (1./(dewptK6hr-56)) + (log(tempK6hr./dewptK6hr)./800)) +56;
e=6.11*exp((17.27*(dewptK6hr-273.15)) ./ (dewptK6hr-35.85)); 
r=0.622*(e./(plev6hr-e));
theta_DL=tempK6hr .* ((1000./(plev6hr-e)).^0.2854) .* ((tempK6hr./TL).^(0.28*r));
theta_E=theta_DL.*exp( ((3036./TL)-1.78) .* r .* (1+ 0.448*r)) -273.15;
theta_Eavg=mean(theta_E,'omitnan');
clear snow6hr temp6hr dewpt6hr LWEpr6hr hur6hr
dpr=sort(LWEpr,'descend');
event_num(1)=ceil(length(dpr)*0.01);
event_num(2)=ceil(length(dpr)*0.1);
R99(1:event_num(1))= dpr(1:event_num(1));
R90(1:event_num(2))= dpr(1:event_num(2));
extremeday99 = zeros([event_num(1),1]);
extremeday90 = zeros([event_num(2),1]);
g=1;
while g<=size(extremeday99,1)
    if R99(g)==0
        g=g+1;
        continue
    else
        dayind=find(LWEpr(:)==R99(g));
        extremeday99(g:g+length(dayind)-1)=dayind;
        g=g+length(dayind);
    end
end
g=1;
while g<=size(extremeday90,1)
    if R90(g)==0
        g=g+1;
        continue
    else
        dayind=find(LWEpr(:)==R90(g));
        extremeday90(g:g+length(dayind)-1)=dayind;
        g=g+length(dayind);
    end
end

exday99_before=zeros(size(extremeday99,1),13);
for i = 0:12
    exday99_before(:,i+1) = extremeday99*4 - (12-i);
end


theta_Ebefore=theta_E(exday99_before);theta_Ebeforeavg=mean(theta_Ebefore,1);
t=flip(0:6:72);
load theta_E_daysbefore.mat daysbeforeplot2
plot(t,theta_Ebeforeavg);hold on
tday=flip(0:24:72);
plot(tday,daysbeforeplot2)
legend('6 Hourly θ_e','Daily Average θ_e')
xlabel('Hours Before Event')
ylabel('Equivalent Potential Temperature')
title('Equivalent Potential Temperatue Before Extreme Precip Event (R99)')





dsnow=sort(snow,'descend');
event_num(1)=ceil(length(dsnow)*0.01);
event_num(2)=ceil(length(dsnow)*0.1);
R99snow(1:event_num(1))= dsnow(1:event_num(1));
R90snow(1:event_num(2))= dsnow(1:event_num(2));
extremesnowday99 = zeros([event_num(1),1]);
extremesnowday90 = zeros([event_num(2),1]);
g=1;
while g<=size(extremesnowday99,1)
    if R99snow(g)==0
        g=g+1;
        continue
    else
        dayind=find(snow(:)==R99snow(g));
        extremesnowday99(g:g+length(dayind)-1)=dayind;
        g=g+length(dayind);
    end
end
g=1;
while g<=size(extremesnowday90,1)
    if R90snow(g)==0
        g=g+1;
        continue
    else
        dayind=find(snow(:)==R90snow(g));
        extremesnowday90(g:g+length(dayind)-1)=dayind;
        g=g+length(dayind);
    end
end
exdaysnow99_before=zeros(size(extremesnowday99,1),13);
for i = 0:12
    exdaysnow99_before(:,i+1) = extremesnowday99*4 - (12-i);
end
theta_Ebeforesnow=theta_E(exdaysnow99_before);theta_Ebeforeavgsnow=mean(theta_Ebeforesnow,1,'omitnan');

load theta_E_daysbefore.mat daysbeforeplot2snow
figure
plot(t,theta_Ebeforeavgsnow);hold on

plot(tday,daysbeforeplot2snow)
legend('6 Hourly θ_e','Daily Average θ_e')
xlabel('Hours Before Event')
ylabel('Equivalent Potential Temperature')
title('Equivalent Potential Temperatue Before Extreme Snow Event (R99)')