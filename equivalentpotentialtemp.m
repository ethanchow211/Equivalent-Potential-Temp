clear;close all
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

TL=1./( (1./(dewptK-56)) + (log(tempK./dewptK)./800)) +56;
e=6.11*exp((17.27*(tempK-273.15)) ./ (tempK-35.85)); 
r=0.622*(e./(plev-e));
theta_DL=tempK .* ((1000./(plev-e)).^0.2854) .* ((tempK./TL).^(0.28*r));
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
exday90_min3=extremeday90-3;
exday90_min2=extremeday90-2;
exday90_min1=extremeday90-1;
exday99_min3=extremeday99-3;
exday99_min2=extremeday99-2;
exday99_min1=extremeday99-1;

thetaE_dayof90=theta_E(extremeday99);thetaE_dayof90avg=mean(thetaE_dayof90,'omitnan');
thetaE_dayof99=theta_E(extremeday99);thetaE_dayof99avg=mean(thetaE_dayof99,'omitnan');
        
thetaE1day90=theta_E(exday90_min1);thetaE1day90avg=mean(thetaE1day90,'omitnan');
thetaE2day90=theta_E(exday90_min2);thetaE2day90avg=mean(thetaE2day90,'omitnan');
thetaE3day90=theta_E(exday90_min3);thetaE3day90avg=mean(thetaE3day90,'omitnan');
thetaE1day99=theta_E(exday99_min1);thetaE1day99avg=mean(thetaE1day99,'omitnan');
thetaE2day99=theta_E(exday99_min2);thetaE2day99avg=mean(thetaE2day99,'omitnan');
thetaE3day99=theta_E(exday99_min3);thetaE3day99avg=mean(thetaE3day99,'omitnan');

thetaE1day90dif=thetaE1day90avg- theta_Eavg;
thetaE2day90dif=thetaE2day90avg- theta_Eavg;
thetaE3day90dif=thetaE3day90avg- theta_Eavg;
thetaE1day99dif=thetaE1day99avg- theta_Eavg;
thetaE2day99dif=thetaE2day99avg- theta_Eavg;
thetaE3day99dif=thetaE3day99avg- theta_Eavg;

day1percentdif99=thetaE1day99dif/theta_Eavg *100;
day2percentdif99=thetaE2day99dif/theta_Eavg *100;
day3percentdif99=thetaE3day99dif/theta_Eavg *100;
day1percentdif90=thetaE1day90dif/theta_Eavg *100;
day2percentdif90=thetaE2day90dif/theta_Eavg *100;
day3percentdif90=thetaE3day90dif/theta_Eavg *100;

t=flip(0:3);
daysbeforeplot=[thetaE3day90avg,thetaE2day90avg,thetaE1day90avg,thetaE_dayof90avg];
daysbeforeplot2=[thetaE3day99avg,thetaE2day99avg,thetaE1day99avg,thetaE_dayof99avg];
plot(t,daysbeforeplot,'b');hold on
plot(t,daysbeforeplot2,'r')
legend('R90','R99')
xlabel('Number of Days Before Extreme Event')
ylabel('Equivalent Potential Temperature')

title('Equivalent Potential Temperature Before Extreme Precip Events')
print -dpng 'thetaE_before_extreme_precip.png'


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
exday90_min3=extremesnowday90-3;
exday90_min2=extremesnowday90-2;
exday90_min1=extremesnowday90-1;
exday99_min3=extremesnowday99-3;
exday99_min2=extremesnowday99-2;
exday99_min1=extremesnowday99-1;

thetaE_dayof90snow=theta_E(extremesnowday99);thetaE_dayof90avg=mean(thetaE_dayof90snow,'omitnan');
thetaE_dayof99snow=theta_E(extremesnowday99);thetaE_dayof99avg=mean(thetaE_dayof99snow,'omitnan');
        
thetaE1day90snow=theta_E(exday90_min1);thetaE1day90avg=mean(thetaE1day90snow,'omitnan');
thetaE2day90snow=theta_E(exday90_min2);thetaE2day90avg=mean(thetaE2day90snow,'omitnan');
thetaE3day90snow=theta_E(exday90_min3);thetaE3day90avg=mean(thetaE3day90snow,'omitnan');
thetaE1day99snow=theta_E(exday99_min1);thetaE1day99avg=mean(thetaE1day99snow,'omitnan');
thetaE2day99snow=theta_E(exday99_min2);thetaE2day99avg=mean(thetaE2day99snow,'omitnan');
thetaE3day99snow=theta_E(exday99_min3);thetaE3day99avg=mean(thetaE3day99snow,'omitnan');

thetaE1day90difsnow=thetaE1day90avg- theta_Eavg;
thetaE2day90difsnow=thetaE2day90avg- theta_Eavg;
thetaE3day90difsnow=thetaE3day90avg- theta_Eavg;
thetaE1day99difsnow=thetaE1day99avg- theta_Eavg;
thetaE2day99difsnow=thetaE2day99avg- theta_Eavg;
thetaE3day99difsnow=thetaE3day99avg- theta_Eavg;

day1percentdif99snow=thetaE1day99difsnow/theta_Eavg *100;
day2percentdif99snow=thetaE2day99difsnow/theta_Eavg *100;
day3percentdif99snow=thetaE3day99difsnow/theta_Eavg *100;
day1percentdif90snow=thetaE1day90difsnow/theta_Eavg *100;
day2percentdif90snow=thetaE2day90dif/theta_Eavg *100;
day3percentdif90snow=thetaE3day90difsnow/theta_Eavg *100;
daysbeforeplotsnow=[thetaE3day90avg,thetaE2day90avg,thetaE1day90avg,thetaE_dayof90avg];
daysbeforeplot2snow=[thetaE3day99avg,thetaE2day99avg,thetaE1day99avg,thetaE_dayof99avg];
save('theta_E_daysbefore.mat', 'daysbeforeplot2',"daysbeforeplot2snow")

figure
plot(t,daysbeforeplotsnow,'b');hold on
plot(t,daysbeforeplot2snow,'r')
legend('R90snow','R99snow')
xlabel('Number of Days Before Extreme Event')
ylabel('Equivalent Potential Temperature')

title('Equivalent Potential Temperature Before Extreme Snow Events')
print -dpng 'thetaE_before_extreme_snow.png'
