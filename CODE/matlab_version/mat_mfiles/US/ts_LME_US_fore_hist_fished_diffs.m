% Visualize difference between
% ESM2M Hindcast of 1951-2000 
% and Forecast of 2051-2100

clear 
close all

%%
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

load([cpath 'lme_mask_esm2m.mat']);
tlme = lme_mask_esm2m';

load coastlines;                     %decent looking coastlines

%% Just US LMEs
usid = [1;2;3;5;6;7;10;54;55;65];
lid = [];

vlme = tlme(ID);

for i=1:length(usid)
   %id = find(tlme==i);
   id = find(vlme==i);
   lid = [lid;id];
end

%%
% test = zeros(size(geolon_t));
% test(lid) = ones;
% figure
% pcolor(test); shading flat; colorbar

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
%load([fpath 'Time_Means_Historic_Forecast_All_fish03_Dc_enc70-b200_m4-b175-k086_c20-b250_D075_J100_A050_Sm025_nmort1_BE08_noCC_RE00100.mat']);
%load([fpath 'LME_hist_All_fish03_Dc_enc70-b200_m4-b175-k086_c20-b250_D075_J100_A050_Sm025_nmort1_BE08_noCC_RE00100.mat']);
load([fpath 'Means_Historic_' harv '_' cfile '.mat'],'y',...
    'mf_tyc','mp_tyc','md_tyc','lp_tyc','ld_tyc','units_catch','units_yield');

HF = mf_tyc;
HP = mp_tyc + lp_tyc;
HD = md_tyc + ld_tyc;
histY = y;

clear mf_tyc mp_tyc md_tyc lp_tyc ld_tyc y

%%
% Forecast
load([fpath 'Means_fore_' harv '_' cfile '.mat'],...
    'mf_tyc','mp_tyc','md_tyc','lp_tyc','ld_tyc','units_catch','units_yield');

FF = mf_tyc;
FP = mp_tyc + lp_tyc;
FD = md_tyc + ld_tyc;

clear mf_tyc mp_tyc md_tyc lp_tyc ld_tyc 

%% Combine and extract LMEs
yr = 1861:2100;

FC = [HF FF];
PC = [HP FP];
DC = [HD FD];

area = grid(:,5); 
alme = area(lid);

FC = FC(lid,:) .* alme;
PC = PC(lid,:) .* alme;
DC = DC(lid,:) .* alme;

FC = sum(FC,1,'omitnan');
PC = sum(PC,1,'omitnan');
DC = sum(DC,1,'omitnan');
AC = FC + PC + DC;

%% Time series
figure(2)
plot(yr,FC,'r','LineWidth',2); hold on;
plot(yr,PC,'b','LineWidth',2); hold on;
plot(yr,DC,'color',[0 0.7 0.5],'LineWidth',2); hold on;
xlim([1900 2100])
ylabel('gWW')
title('Catch in US LMEs')
print('-dpng',[pp 'Hist_Fore_',harv,'_ts_US_LME_catch.png'])

%%
pdF = 100* (FC-FC(40)) / FC(40);
pdP = 100* (PC-PC(40)) / PC(40);
pdD = 100* (DC-DC(40)) / DC(40);

figure(2)
plot(yr,pdF,'r','LineWidth',2); hold on;
plot(yr,pdP,'b','LineWidth',2); hold on;
plot(yr,pdD,'color',[0 0.7 0.5],'LineWidth',2); hold on;
xlim([1900 2100])
title('% Catch change in US LMEs relative to 1900')
fontsize(16,"points")
print('-dpng',[pp 'Hist_Fore_',harv,'_ts_US_LME_pdiff.png'])


