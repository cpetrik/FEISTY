% Visualize output of FEISTY Climatology globally
% 150 years, monthly means saved
% Transfer efficiency ("effective") 
% Use BE*det
% Save for FishMIP analysis

clear 
close all

%%
Pdrpbx = '/Users/cpetrik/Petrik Lab Group Dropbox/Colleen Petrik/Princeton/';
Pdir = '/Volumes/petrik-lab/Feisty/GCM_Data/ESM26_hist/';
cpath = [Pdrpbx 'FEISTY_other/grid_cobalt/'];
pp = [Pdrpbx 'FEISTY/CODE/Figs/Matlab_New_sizes/'];

load([Pdir 'ESM26_1deg_5yr_clim_191_195_gridspec.mat']);

% POEM
%new_size/Dc_enc70-b200_m4-b175-k086_c20-b250_D075_J100_A050_Sm025_nmort1_BE08_noCC_RE00100/Climatology
cfile = 'Dc_enc70-b200_m4-b175-k086_c20-b250_D075_J100_A050_Sm025_nmort1_BE08_noCC_RE00100';
BE = 0.075;
harv = 'All_fish03';
tharv = 'Harvest all fish 0.3 yr^-^1';
fpath=['/Volumes/petrik-lab/Feisty/NC/Matlab_new_size/' cfile '/Climatology/'];
ppath = [pp cfile '/Climatol/'];
if (~isdir(ppath))
    mkdir(ppath)
end
%load([fpath 'Means_bio_prod_fish_Climatol_' harv '_' cfile '.mat']);
load([fpath 'Means_Climatol_' harv '_' cfile '.mat'],...
    'sf_mprod','sp_mprod','sd_mprod','mf_mprod','mp_mprod','md_mprod',...
    'lp_mprod','ld_mprod');


%% Zoop and det and npp
gpath='/Volumes/petrik-lab/Feisty/GCM_DATA/ESM26_hist/';
load([gpath 'clim_det_biom_Dmeans_Ytot.mat'])
load([gpath 'clim_npp_Dmeans_Ytot.mat'])

%ESM2.6 in mg C m-2 or mg C m-2 d-1
%from mg C m-2 to g(WW) m-2
% 1e-3 g C in 1 mg C
% 1 g dry W in 9 g wet W (Pauly & Christiansen)

mmz_mean = mz_mean_clim * 1e-3 * 9.0;
mlz_mean = lz_mean_clim * 1e-3 * 9.0;
mmz_loss = mzloss_mean_clim * 1e-3 * 9.0;
mlz_loss = lzloss_mean_clim * 1e-3 * 9.0;

tmz_mean = mz_tot_clim * 1e-3 * 9.0;
tlz_mean = lz_tot_clim * 1e-3 * 9.0;
tmz_loss = mzl_tot_clim * 1e-3 * 9.0;
tlz_loss = lzl_tot_clim * 1e-3 * 9.0;

mdet = det_mean_clim* 1e-3 * 9.0;
tdet = det_tot_clim* 1e-3 * 9.0;

mnpp = npp_mean_clim* 1e-3 * 9.0;
tnpp = npp_tot_clim* 1e-3 * 9.0;

%% plot info
load coastlines;                     %decent looking coastlines

[ni,nj]=size(lon);
plotminlat=-90; %Set these bounds for your data
plotmaxlat=90;
plotminlon=-280;
plotmaxlon=80;
latlim=[plotminlat plotmaxlat];
lonlim=[plotminlon plotmaxlon]; %[-255 -60] = Pac

land=-999*ones(ni,nj);
land(ID)=NaN*ones(size(ID));

geolat_t=lat;
geolon_t=lon;

Psf=NaN*ones(ni,nj);
Psp=NaN*ones(ni,nj);
Psd=NaN*ones(ni,nj);
Pmf=NaN*ones(ni,nj);
Pmp=NaN*ones(ni,nj);
Pmd=NaN*ones(ni,nj);
Plp=NaN*ones(ni,nj);
Pld=NaN*ones(ni,nj);

Psf(ID)=sf_mprod;
Psp(ID)=sp_mprod;
Psd(ID)=sd_mprod;
Pmf(ID)=mf_mprod;
Pmp(ID)=mp_mprod;
Pmd(ID)=md_mprod;
Plp(ID)=lp_mprod;
Pld(ID)=ld_mprod;

Psf(Psf(:)<0) = 0;
Psp(Psp(:)<0) = 0;
Psd(Psd(:)<0) = 0;
Pmf(Pmf(:)<0) = 0;
Pmp(Pmp(:)<0) = 0;
Pmd(Pmd(:)<0) = 0;
Plp(Plp(:)<0) = 0;
Pld(Pld(:)<0) = 0;

All = Psp+Psf+Psd+Pmp+Pmf+Pmd+Plp+Pld;
AllF = Psf+Pmf;
AllP = Psp+Pmp+Plp;
AllD = Psd+Pmd+Pld;
AllS = Psp+Psf+Psd;
AllM = Pmp+Pmf+Pmd;
AllL = Plp+Pld;

%% Effective TEs
% With BE*det instead of Bent
TEeffM = AllM./(BE*mdet + mmz_loss + mlz_loss); 
%TEeff_L = production_L/NPP
TEeff_ATL = AllL./mnpp;
TEeff_ATL(TEeff_ATL==-Inf) = NaN;
TEeff_ATL(TEeff_ATL==Inf) = NaN;
TEeff_ATL(TEeff_ATL<0) = NaN;
%TEeff_LTL = (production_benthic_invert+mesozoo_prod_to_fish)/NPP
TEeff_LTL = (BE*mdet + mmz_loss + mlz_loss)./mnpp;
TEeff_LTL(TEeff_LTL==-Inf) = NaN;
TEeff_LTL(TEeff_LTL==Inf) = NaN;
TEeff_LTL(TEeff_LTL<0) = NaN;
%TEeff_HTL = production_L/(production_benthic_invert+mesozoo_prod_to_fish)
TEeff_HTL = AllL./(BE*mdet + mmz_loss + mlz_loss); 
TEeff_HTL(TEeff_HTL<0) = NaN;

TEM = real(TEeffM.^(1/2));
TEATL = real(TEeff_ATL.^(1/4));
TELTL = real(TEeff_LTL.^(1/1.3333));
TEHTL = real(TEeff_HTL.^(1/3));

q(:,1) = [0.01 0.05 0.25 0.5 0.75 0.95 0.99]';
q(:,2) = quantile((TEeff_LTL(:)),[0.01 0.05 0.25 0.5 0.75 0.95 0.99])';
q(:,3) = quantile((TEeff_HTL(:)),[0.01 0.05 0.25 0.5 0.75 0.95 0.99]);
q(:,4) = quantile((TEeff_ATL(:)),[0.01 0.05 0.25 0.5 0.75 0.95 0.99]);
q(:,5) = quantile((TELTL(:)),[0.01 0.05 0.25 0.5 0.75 0.95 0.99]);
q(:,6) = quantile((TEHTL(:)),[0.01 0.05 0.25 0.5 0.75 0.95 0.99]);
q(:,7) = quantile((TEATL(:)),[0.01 0.05 0.25 0.5 0.75 0.95 0.99]);


Q = array2table(q,'VariableNames',{'Quantile','TEeff_LTL','TEeff_HTL',...
    'TEeff_ATL','TE_LTL','TE_HTL','TE_ATL'});

%% save
writetable(Q,[fpath 'fishmip_TEeff_quant_Climatol_All_fish03_' cfile '.csv'],'Delimiter',',');

save([fpath 'fishmip_TEeffDet_Climatol_All_fish03_' cfile '.mat'],'TEeffM',...
    'Pmf','Pmp','Pmd','Plp','Pld','mmz_loss','mlz_loss','mnpp',...
    'TEeff_ATL','TEeff_LTL','TEeff_HTL');

%% Figures

% All 4 on subplots
%Detritus----------------------
figure(2)
subplot('Position',[0 0.53 0.5 0.5])
%LTL
axesm ('Robinson','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,log10(TEeff_LTL))
cmocean('matter')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
caxis([-2 -0.5]);
colorbar('Position',[0.025 0.555 0.45 0.05],'orientation','horizontal')                   
set(gcf,'renderer','painters')
title('log10 TEeff LTL')
text(-2.75,1.25,'A')

%HTL
subplot('Position',[0.5 0.53 0.5 0.5])
axesm ('Robinson','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,log10(TEeff_HTL))
cmocean('matter')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
caxis([-3.5 -1]);
colorbar('Position',[0.525 0.555 0.45 0.05],'orientation','horizontal')                   
set(gcf,'renderer','painters')
title('log10 TEeff HTL')
text(-2.75,1.25,'B')

%ATL
subplot('Position',[0.25 0.025 0.5 0.5])
axesm ('Robinson','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,log10(TEeff_ATL))
cmocean('matter')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
caxis([-5.5 -1.5]);
colorbar('Position',[0.275 0.05 0.45 0.05],'orientation','horizontal')                   
set(gcf,'renderer','painters')
title('log10 TEeff ATL')
text(-2.75,1.25,'C')
%stamp([harv '_' cfile])
print('-dpng',[ppath 'fishmip_Climatol_' harv '_global_DeffTEs_subplot.png'])

%% All 3 converted on subplots
%Detritus----------------------
figure(3)
subplot('Position',[0 0.53 0.5 0.5])
%LTL
axesm ('Robinson','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,(TELTL))
cmocean('matter')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
caxis([0.05 0.25]);
colorbar('Position',[0.025 0.555 0.45 0.05],'orientation','horizontal')                   
set(gcf,'renderer','painters')
title('A. TE LTL')

%ATL
subplot('Position',[0.25 0.025 0.5 0.5])
axesm ('Robinson','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,TEATL)
cmocean('matter')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
caxis([0.05 0.3]);
colorbar('Position',[0.275 0.05 0.45 0.05],'orientation','horizontal')                   
set(gcf,'renderer','painters')
title('C. TE ATL')

subplot('Position',[0.5 0.53 0.5 0.5])
%HTL
axesm ('Robinson','MapLatLimit',latlim,'MapLonLimit',lonlim,'frame','on',...
    'Grid','off','FLineWidth',1,'origin',[0 -100 0])
surfm(geolat_t,geolon_t,TEHTL)
cmocean('matter')
h=patchm(coastlat+0.5,coastlon+0.5,'w','FaceColor',[0.75 0.75 0.75]);
caxis([0.05 0.4]);
colorbar('Position',[0.525 0.555 0.45 0.05],'orientation','horizontal')                   
set(gcf,'renderer','painters')
title('B. TE HTL')
%stamp([harv '_' cfile])
print('-dpng',[ppath 'fishmip_Climatol_' harv '_global_DTEs_subplot.png'])



%% netcdf write
% nans to a negative number
TEeff_ATL(isnan(TEeff_ATL)) = 1.0e-20;
TEeff_HTL(isnan(TEeff_HTL)) = 1.0e-20;

%% Setup netcdf path to store to
fname1 = 'feisty_esm2.6_climatology_';
fname3 = '.nc';

file_atl = [fpath fname1 'TEeff_ATL' fname3];
file_htl = [fpath fname1 'TEeff_HTL' fname3];

%%

%Use Netcdf4 classic
cmode = netcdf.getConstant('NETCDF4');
cmode = bitor(cmode,netcdf.getConstant('CLASSIC_MODEL'));

%% ATL 
ncidFB = netcdf.create(file_atl,cmode);

lon_dim = netcdf.defDim(ncidFB,'nlon',nj);
lat_dim = netcdf.defDim(ncidFB,'nlat',ni);

vidlon = netcdf.defVar(ncidFB,'lon','NC_DOUBLE',[lat_dim,lon_dim]);
netcdf.putAtt(ncidFB,vidlon,'long_name','longitude');
netcdf.putAtt(ncidFB,vidlon,'standard_name','longitude');
netcdf.putAtt(ncidFB,vidlon,'axis','X');

vidlat = netcdf.defVar(ncidFB,'lat','NC_DOUBLE',[lat_dim,lon_dim]);
netcdf.putAtt(ncidFB,vidlat,'long_name','latitude');
netcdf.putAtt(ncidFB,vidlat,'standard_name','latitude');
netcdf.putAtt(ncidFB,vidlat,'axis','Y');

vidbioFB = netcdf.defVar(ncidFB,'TEeff_ATL','NC_FLOAT',[lat_dim,lon_dim]);
netcdf.putAtt(ncidFB,vidbioFB,'long_name','Effective TE All trophic levels');
netcdf.putAtt(ncidFB,vidbioFB,'units','--' );
netcdf.defVarFill(ncidFB,vidbioFB,false,1.00e-20);
netcdf.putAtt(ncidFB,vidbioFB,'missing value',1.00e-20);

varid = netcdf.getConstant('GLOBAL');
netcdf.putAtt(ncidFB,varid,'creation_date',datestr(now));
netcdf.putAtt(ncidFB,varid,'_FillValue',1.00e-20);
netcdf.putAtt(ncidFB,varid,'contact','C. Petrik <cpetrik@ucsd.edu>');
netcdf.putAtt(ncidFB,varid,'institution','UCSD');

netcdf.endDef(ncidFB);

%tfb = single(tfb);
netcdf.putVar(ncidFB,vidlat,lat);
netcdf.putVar(ncidFB,vidlon,lon);
netcdf.putVar(ncidFB,vidbioFB,TEeff_ATL);

netcdf.close(ncidFB);

%%
ncdisp(file_atl)

%% HTL
ncidPB = netcdf.create(file_htl,cmode);

lon_dim = netcdf.defDim(ncidPB,'nlon',nj);
lat_dim = netcdf.defDim(ncidPB,'nlat',ni);

vidlon = netcdf.defVar(ncidPB,'lon','NC_DOUBLE',[lat_dim,lon_dim]);
netcdf.putAtt(ncidPB,vidlon,'long_name','longitude');
netcdf.putAtt(ncidPB,vidlon,'standard_name','longitude');
netcdf.putAtt(ncidPB,vidlon,'axis','X');

vidlat = netcdf.defVar(ncidPB,'lat','NC_DOUBLE',[lat_dim,lon_dim]);
netcdf.putAtt(ncidPB,vidlat,'long_name','latitude');
netcdf.putAtt(ncidPB,vidlat,'standard_name','latitude');
netcdf.putAtt(ncidPB,vidlat,'axis','Y');

vidbioPB = netcdf.defVar(ncidPB,'TEeff_HTL','NC_FLOAT',[lat_dim,lon_dim]);
netcdf.putAtt(ncidPB,vidbioPB,'long_name','Effective TE High trophic levels');
netcdf.putAtt(ncidPB,vidbioPB,'units','--' );
netcdf.defVarFill(ncidPB,vidbioPB,false,1.00e-20);
netcdf.putAtt(ncidPB,vidbioPB,'missing value',1.00e-20);

varid = netcdf.getConstant('GLOBAL');
netcdf.putAtt(ncidPB,varid,'creation_date',datestr(now));
netcdf.putAtt(ncidPB,varid,'_FillValue',1.00e-20);
netcdf.putAtt(ncidPB,varid,'contact','C. Petrik <cpetrik@ucsd.edu>');
netcdf.putAtt(ncidPB,varid,'institution','UCSD');

netcdf.endDef(ncidPB);

%tpb = single(tpb);
netcdf.putVar(ncidPB,vidlat,lat);
netcdf.putVar(ncidPB,vidlon,lon);
netcdf.putVar(ncidPB,vidbioPB,TEeff_HTL);

netcdf.close(ncidPB);

