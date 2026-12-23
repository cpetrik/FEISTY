% CESM FOSI output 

clear 
close all

%% Paths

fpath='/Volumes/petrik-lab/Feisty/GCM_Data/GISS/VolMIP/';
pp = '/Users/cpetrik/Dropbox/Princeton/FEISTY/CODE/Figs/VolMIP/';

load([fpath 'giss_10yr_FEISTY_forcing.mat']);

load([fpath 'giss_10yr_gridspec.mat']);

%%
[LAT,LON] = meshgrid(lat,lon);


%% means
cTp = mean(ptemp_upper200m_avg,3,'omitnan');
cTb = mean(ptemp_bottom,3,'omitnan');
cD = mean(poc_mgcm3_bottom,3,'omitnan');
cZ = mean(biomass_Zmeso_intrg200m,3,'omitnan');

%%
clatlim=[-90 90];
clonlim=[-180 180];

figure(2)
subplot('Position',[0 0.51 0.5 0.5])
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,cTp)
cmocean('thermal')
clim([0 35])
colorbar('Position',[0.05 0.56 0.4 0.03],'orientation','horizontal')
title('Tp')
% load coast;                     
% h=patchm(lat+0.5,long+0.5,'w','FaceColor',[0.75 0.75 0.75]);

subplot('Position',[0 0 0.5 0.5])
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,cTb)
cmocean('thermal')
clim([0 35])
colorbar('Position',[0.05 0.05 0.4 0.03],'orientation','horizontal')
title('Tb')

subplot('Position',[0.5 0.51 0.5 0.5])
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,log10(cZ))
cmocean('tempo')
clim([0 4])
colorbar('Position',[0.55 0.56 0.4 0.03],'orientation','horizontal')
title('log_1_0 Zmeso (mgC m^-^2)')

subplot('Position',[0.5 0 0.5 0.5])
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,log10(cD))
cmocean('tempo')
clim([0 2])
colorbar('Position',[0.55 0.05 0.4 0.03],'orientation','horizontal')
title('log_1_0 Det (mgC m^-^3)')
print('-dpng',[pp 'Map_giss_10yr_mean_forcings.png'])

%% convert units to gWW
% 1e-3g per mg, 9gC per WW
cZww = cZ * 1e-3 * 9;
cDww = cD * 1e-3 * 9;

%%
figure(3)
subplot('Position',[0 0.51 0.5 0.5])
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,cTp)
cmocean('thermal')
clim([0 35])
colorbar('Position',[0.05 0.56 0.4 0.03],'orientation','horizontal')
title('Tp')
% load coast;                     
% h=patchm(lat+0.5,long+0.5,'w','FaceColor',[0.75 0.75 0.75]);

subplot('Position',[0 0 0.5 0.5])
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,cTb)
cmocean('thermal')
clim([0 35])
colorbar('Position',[0.05 0.05 0.4 0.03],'orientation','horizontal')
title('Tb')

subplot('Position',[0.5 0.51 0.5 0.5])
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,log10(cZww))
cmocean('tempo')
clim([0 2])
colorbar('Position',[0.55 0.56 0.4 0.03],'orientation','horizontal')
title('log_1_0 Zmeso (gWW m^-^2)')

subplot('Position',[0.5 0 0.5 0.5])
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,log10(cDww))
cmocean('tempo')
clim([-2.5 1.5])
colorbar('Position',[0.55 0.05 0.4 0.03],'orientation','horizontal')
title('log_1_0 Det (gWW m^-^3)')
print('-dpng',[pp 'Map_giss_10yr_mean_forcings_gWW.png'])

%% if bottom grid cell is 10m thick
cDwwm2 = cDww * 10;

figure(4)
axesm ('Robinson','MapLatLimit',clatlim,'MapLonLimit',clonlim,'frame','on',...
    'Grid','off','FLineWidth',1)
surfm(LAT,LON,log10(cDwwm2))
cmocean('tempo')
clim([-2.5 1.5])
colorbar('Position',[0.55 0.05 0.4 0.03],'orientation','horizontal')
title('log_1_0 Det (gWW m^-^2)')

% Looks more like CESM-WACCM results