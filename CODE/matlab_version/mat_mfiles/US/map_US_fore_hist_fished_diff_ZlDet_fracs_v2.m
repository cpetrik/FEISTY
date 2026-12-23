% Visualize difference between
% ESM2M Hindcast of 1951-2000 
% and Forecast of 2051-2100

clear 
close all

cpath = '/Users/cpetrik/Petrik Lab Group Dropbox/Colleen Petrik/Princeton/FEISTY_other/grid_cobalt/';
bpath = '/Users/cpetrik/Petrik Lab Group Dropbox/Colleen Petrik/Princeton/FEISTY_other/cobalt_data/';

% colors
cmB=cbrewer('seq','Blues',10,'PCHIP');
cmR=cbrewer('seq','Reds',10,'PCHIP');
cmG=cbrewer('seq','Greens',10,'PCHIP');

cmPBG=cbrewer('seq','PuBuGn',10,'PCHIP');

%% Hindcast grid
load([cpath 'hindcast_gridspec.mat'],'geolon_t','geolat_t'); %geolon_t,geolat_t
grid = csvread([cpath 'grid_csv.csv']); %grid
%load([cpath 'hindcast_gridspec.mat']);
ID = grid(:,1);

load coastlines;                     %decent looking coastlines

%% FEISTY Output
% /Users/cpetrik/Petrik Lab Group Dropbox/Colleen Petrik/Princeton/FEISTY/CODE/Data/
% Dc_enc70-b200_m4-b175-k086_c20-b250_D075_J100_A050_Sm025_nmort1_BE08_noCC_RE00100
cfile = 'Dc_enc70-b200_m4-b175-k086_c20-b250_D075_J100_A050_Sm025_nmort1_BE08_noCC_RE00100';
fpath=['/Users/cpetrik/Petrik Lab Group Dropbox/Colleen Petrik/Princeton/FEISTY/CODE/Data/' cfile '/'];

% cfile = 'Dc_enc70-b200_m4-b175-k086_c20-b250_D075_J100_A050_Sm025_nmort1_BE08_noCC_RE00100';
% fpath=['/Volumes/GFDL/NC/Matlab_new_size/' cfile '/'];
% pp = ['/Users/cpetrik/Dropbox/Princeton/FEISTY/CODE/Figs/PNG/Matlab_New_sizes/' cfile '/US/'];

pp = ['/Users/cpetrik/Petrik Lab Group Dropbox/Colleen Petrik/Princeton/FEISTY/CODE/Figs/Matlab_New_sizes/' cfile '/US/'];

harv = 'All_fish03';
tharv = 'Harvest all fish 0.3 yr^-^1';

% Hindcast
load([fpath 'Means_Historic_' harv '_' cfile '.mat'],...
    'sf_mean50','sp_mean50','sd_mean50',...
    'mf_mean50','mp_mean50','md_mean50',...
    'lp_mean50','ld_mean50','b_mean50');

[hi,hj]=size(geolon_t);
Hsf=NaN*ones(hi,hj);
Hsp=NaN*ones(hi,hj);
Hsd=NaN*ones(hi,hj);
Hmf=NaN*ones(hi,hj);
Hmp=NaN*ones(hi,hj);
Hmd=NaN*ones(hi,hj);
Hlp=NaN*ones(hi,hj);
Hld=NaN*ones(hi,hj);
Hb =NaN*ones(hi,hj);
Hsf(grid(:,1))=sf_mean50;
Hsp(grid(:,1))=sp_mean50;
Hsd(grid(:,1))=sd_mean50;
Hmf(grid(:,1))=mf_mean50;
Hmp(grid(:,1))=mp_mean50;
Hmd(grid(:,1))=md_mean50;
Hlp(grid(:,1))=lp_mean50;
Hld(grid(:,1))=ld_mean50;
Hb(grid(:,1)) =b_mean50;

clear sf_mean50 sp_mean50 sd_mean50 mf_mean50 mp_mean50 md_mean50 lp_mean50 ld_mean50 b_mean50

% Forecast
load([fpath 'Means_fore_',harv,'_' cfile '.mat'],...
    'sf_mean50','sp_mean50','sd_mean50',...
    'mf_mean50','mp_mean50','md_mean50',...
    'lp_mean50','ld_mean50','b_mean50');

[ni,nj]=size(geolon_t);
Csf=NaN*ones(ni,nj);
Csp=NaN*ones(ni,nj);
Csd=NaN*ones(ni,nj);
Cmf=NaN*ones(ni,nj);
Cmp=NaN*ones(ni,nj);
Cmd=NaN*ones(ni,nj);
Clp=NaN*ones(ni,nj);
Cld=NaN*ones(ni,nj);
Cb =NaN*ones(ni,nj);
Csf(ID)=sf_mean50;
Csp(ID)=sp_mean50;
Csd(ID)=sd_mean50;
Cmf(ID)=mf_mean50;
Cmp(ID)=mp_mean50;
Cmd(ID)=md_mean50;
Clp(ID)=lp_mean50;
Cld(ID)=ld_mean50;
Cb(ID) =b_mean50;

clear sf_mean50 sp_mean50 sd_mean50 mf_mean50 mp_mean50 md_mean50 lp_mean50 ld_mean50 b_mean50

cF = Csf+Cmf;
cP = Csp+Cmp+Clp;
cD = Csd+Cmd+Cld;
cS = Csp+Csf+Csd;
cM = Cmp+Cmf+Cmd;
cL = Clp+Cld;

hF = Hsf+Hmf;
hP = Hsp+Hmp+Hlp;
hD = Hsd+Hmd+Hld;
hS = Hsp+Hsf+Hsd;
hM = Hmp+Hmf+Hmd;
hL = Hlp+Hld;

%% plot info
plotminlat=10; %Set these bounds for your data
plotmaxlat=70;
plotminlon=-180;
plotmaxlon=-50;
latlim=[plotminlat plotmaxlat];
lonlim=[plotminlon plotmaxlon]; %[-255 -60] = Pac

%%
cAll = cF+cP+cD;
cFracF = cF ./ (cAll);
cFracP = cP ./ (cAll);
cFracD = cD ./ (cAll);
cFracL = cL ./ (cL+cM);
cFracM = cM ./ (cM+cL);

hAll = hF+hP+hD;
hFracF = hF ./ (hAll);
hFracP = hP ./ (hAll);
hFracD = hD ./ (hAll);
hFracL = hL ./ (hL+hM);
hFracM = hM ./ (hM+hL);

pdiffL = (cL-hL) ./ hL;
pdiffM = (cM-hM) ./ hM;
pdiffF = (cF-hF) ./ hF;
pdiffP = (cP-hP) ./ hP;
pdiffD = (cD-hD) ./ hD;
pdiffAll = (cAll-hAll) ./ hAll;

pdiffFf = (cFracF-hFracF) ./ hFracF;
pdiffPf = (cFracP-hFracP) ./ hFracP;
pdiffDf = (cFracD-hFracD) ./ hFracD;
pdiffLf = (cFracL-hFracL) ./ hFracL;
pdiffMf = (cFracM-hFracM) ./ hFracM;

diffFf = (cFracF-hFracF);
diffPf = (cFracP-hFracP);
diffDf = (cFracD-hFracD);
diffLf = (cFracL-hFracL);
diffMf = (cFracM-hFracM);

pdiffF(hF(:)<1e-6) = zeros;
pdiffP(hP(:)<1e-6) = zeros;
pdiffD(hD(:)<1e-6) = zeros;
pdiffM(hM(:)<1e-6) = zeros;
pdiffL(hL(:)<1e-6) = zeros;
pdiffAll(hAll(:)<1e-6) = zeros;

diffFf(hF(:)<1e-6) = zeros;
diffPf(hP(:)<1e-6) = zeros;
diffDf(hD(:)<1e-6) = zeros;
diffB(Hb(:)<1e-6) = zeros;
diffAll(hAll(:)<1e-6) = zeros;

%% Maps

% Individual F/All
figure(1)
subplot('Position',[0 0.53 0.47 0.47])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,hFracF)
colormap(cmR)
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([0 1]);
colorbar
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Hindcast F / All');

subplot('Position',[0.0 0.03 0.47 0.47])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,diffFf)
cmocean('balance')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([-0.5 0.5]);
colorbar
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Forecast - Hindcast F / All');
print('-dpng',[pp 'Hist_Fore_',harv,'_US_Fdiff.png'])


figure(2)
% Individ P/All
subplot('Position',[0 0.53 0.47 0.47])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,hFracP)
colormap(cmB)
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([0 1]);
colorbar
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Hindcast P / All');

subplot('Position',[0.0 0.03 0.47 0.47])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,diffPf)
cmocean('balance')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([-0.5 0.5]);
colorbar
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Forecast - Hindcast P / All');
print('-dpng',[pp 'Hist_Fore_',harv,'_US_Pdiff.png'])

%% Individual D/All
figure(3)
subplot('Position',[0 0.53 0.5 0.5])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,hFracD)
colormap(cmG)
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([0 1]);
colorbar
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Hindcast D / All');

subplot('Position',[0.0 0.03 0.5 0.5])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,diffDf)
cmocean('balance')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([-0.5 0.5]);
colorbar
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Forecast - Hindcast D / All');
print('-dpng',[pp 'Hist_Fore_',harv,'_US_Ddiff.png'])


figure(4)
% Individ L/All
subplot('Position',[0 0.53 0.5 0.5])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,hFracL)
colormap(cmPBG)
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([0 1]);
colorbar
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Hindcast L / All');

subplot('Position',[0.0 0.03 0.5 0.5])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,diffLf)
cmocean('balance')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([-0.5 0.5]);
colorbar
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Forecast - Hindcast L / All');
print('-dpng',[pp 'Hist_Fore_',harv,'_US_Ldiff.png'])


%% Percent Change in each 
figure(5)
% Forage
subplot('Position',[0 0.5 0.5 0.5])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,100*pdiffF)
cmocean('balance')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([-100 100]);
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Forage % Change');

% Dem
subplot('Position',[0.0 0.0 0.5 0.5])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1) %,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,100*pdiffD)
cmocean('balance')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([-100 100]);
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Demersal % Change');

% Lg Pel
subplot('Position',[0.5 0.5 0.5 0.5])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(geolat_t,geolon_t,100*pdiffP)
cmocean('balance')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([-100 100]);
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('Large Pelagic % Change')

% All fishes
subplot('Position',[0.5 0.0 0.5 0.5])
axesm ('Mercator','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(geolat_t,geolon_t,100*pdiffAll)
cmocean('balance')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
clim([-100 100]);
colorbar('Position',[0.5 0.25 0.0255 0.5],'orientation','vertical')
set(gcf,'renderer','painters')
set(gca,'XColor','none','YColor','none')
title('All Fishes % Change')
print('-dpng',[pp 'Hist_Fore_',harv,'_US_pdiff_types.png'])



