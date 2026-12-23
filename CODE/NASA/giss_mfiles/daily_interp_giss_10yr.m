% Make mat files of interpolated time series from NASA GISS
% VolMIP outputs from Natassa 10/24/24

clear 
close all

fpath='/Volumes/petrik-lab/Feisty/GCM_Data/GISS/VolMIP/';

%% Inputs
load([fpath 'giss_10yr_FEISTY_forcing.mat'])
load([fpath 'giss_10yr_gridspec.mat'])

%% zeros
biomass_Zmeso_intrg200m(biomass_Zmeso_intrg200m<0) = 0.0;
poc_mgcm3_bottom(poc_mgcm3_bottom<0) = 0.0;

%% Units
%poc conc: mgC/m^3  (not flux - per time)
%zoo:mgC/m^2 
%tp: degC
%tb: degC

% From mgC m-2 to g(WW) m-2
% 1e-3 g in 1 mg
% 9 gWW in 1 g
% * 1e-3 * 9;

% From mgC m-3 to g(WW) m-2 d-1
% 1e-3 g in 1 mg
% 9 gWW in 1 g
% assume grid cell thickness of 10 m
% assume already per day
% * 1e-3 * 9 * 10;

%%
[ni,nj,nt] = size(ptemp_bottom);
mos = nt;
mstart = 1:12:mos;
mend = 12:12:mos;
nyrs = mos/12;
yrs = 1:nyrs;

Tdays=1:365;
Time=Tdays(15:30:end);

%% test that all same orientation
test1 = squeeze(double(ptemp_upper200m_avg(:,:,20)));
test2 = squeeze(double(ptemp_bottom(:,:,20)));
test3 = squeeze(double(biomass_Zmeso_intrg200m(:,:,20)));
test5 = squeeze(double(poc_mgcm3_bottom(:,:,20)));

pp = '/Users/cpetrik/Dropbox/Princeton/FEISTY/CODE/Figs/VolMIP/';

figure
subplot(2,3,1)
pcolor(test1)
shading flat
subplot(2,3,2)
pcolor(test2)
shading flat
subplot(2,3,3)
pcolor(test5)
shading flat
subplot(2,3,4)
pcolor(test3)
shading flat
print('-dpng',[pp 'nasa_giss_test.png'])

%% water cells
Tb  = ptemp_bottom(:,:,1);
WID = find(~isnan(Tb));   % spatial index of water cells
NID = length(WID); 

%%
for y = 1:nyrs
    yr = yrs(y)
    
    Tp  = (ptemp_upper200m_avg(:,:,mstart(y):mend(y)));
    Tb  = (ptemp_bottom(:,:,mstart(y):mend(y)));
    Zm  = (biomass_Zmeso_intrg200m(:,:,mstart(y):mend(y)));
    det = (poc_mgcm3_bottom(:,:,mstart(y):mend(y)));
    
    % setup FEISTY data files
    D_Tp  = nan*zeros(NID,365);
    D_Tb  = nan*zeros(NID,365);
    D_Zm  = nan*zeros(NID,365);
    D_det = nan*zeros(NID,365);
    
    %% interpolate to daily resolution
    for j = 1:NID
        % indexes
        [m,n] = ind2sub([ni,nj],WID(j)); % spatial index of water cell
        
        % pelagic temperature (in Celcius)
        Y = squeeze(Tp(m,n,:));
        yi = interp1(Time, Y, Tdays,'linear','extrap');
        D_Tp(j,:) = yi;
        
        % bottom temperature (in Celcius)
        Y = squeeze(Tb(m,n,:));
        yi = interp1(Time, Y, Tdays,'linear','extrap');
        D_Tb(j,:) = yi;
        
        % meso zoo: mgC m-2 to g(WW) m-2
        Y = squeeze(Zm(m,n,:));
        yi = interp1(Time, Y, Tdays,'linear','extrap');
        D_Zm(j,:) = yi * 1e-3 * 9;
        
        % detritus conc at benthos: mgC m-3 to g(WW) m-2 d-1
        Y = squeeze(det(m,n,:));
        yi = interp1(Time, Y, Tdays,'linear','extrap');
        D_det(j,:) = yi * 1e-3 * 9 * 10;
        
    end
    
    % Negative biomass or mortality loss from interp
    D_Zm(D_Zm<0) = 0.0;
    D_det(D_det<0) = 0.0;
    
    D_Zm(isnan(D_Zm)) = 0.0;
    D_det(isnan(D_det)) = 0.0;
    
    ESM.Tp = D_Tp;
    ESM.Tb = D_Tb;
    ESM.Zm = D_Zm;
    ESM.det = D_det;
    
    % save
    save([fpath 'Data_nasa_giss_daily_',num2str(yr),'.mat'], 'ESM');
    
    
end


%% Grid data
[LAT,LON] = meshgrid(lat,lon);

GRD.ID = WID;
GRD.NID = NID;
GRD.Lat = (LAT(WID));
GRD.Lon = (LON(WID));
GRD.depth = (depthbottom(WID));

save([fpath 'Data_grid_nasa_giss.mat'], 'GRD');