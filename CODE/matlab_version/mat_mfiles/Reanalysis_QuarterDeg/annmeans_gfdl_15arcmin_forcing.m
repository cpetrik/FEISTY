% Hindcast global on 1/4 degree grid
% 50 years

clear 
close all

%%
% cpath='/Volumes/petrik-lab/Feisty/GCM_Data/MOM6-COBALTv2_reanalysis/';
% rpath = '/Volumes/petrik-lab/Feisty/Fish-MIP/Phase3/QuarterDeg/';

cpath='/project/Feisty/GCM_Data/MOM6-COBALTv2_reanalysis/';
rpath = '/project/Feisty/Fish-MIP/Phase3/QuarterDeg/';

load([rpath 'gridspec_gfdl-mom6-cobalt2_obsclim_deptho_15arcmin.mat']);
load([cpath 'Data_grid_gfdl-mom6-cobalt2_obsclim_deptho_15arcmin.mat'],'GRD');

%% Zoop and det and npp
load([rpath 'gfdl-mom6-cobalt2_obsclim_expc-bot_15arcmin_global_monthly_1961_2010.mat'])
load([cpath '19590101-20101231.ocean_cobalt_tracers_int100_FishMIP_remapped.mat'])
load([cpath '19590101-20101231.ocean_cobalt_fluxes_int_FishMIP_CP_remapped.mat'])

%'19590101-20101231.ocean_cobalt_fluxes_int %units = 'molN/m2/s'
%'19610101-20101231.ocean_cobalt_tracers_int %units = 'gC/m2'

%% NPP still in netcdf
% ncdisp([rpath 'gfdl-mom6-cobalt2_obsclim_intpp_15arcmin_global_monthly_1961_2010.nc'])
% npp_long_name  = 'Primary Organic Carbon Production by All Types of Phytoplankton';
% npp_units     = 'mol m-2 s-1';
% 
% %%
% ncid = netcdf.open([rpath 'gfdl-mom6-cobalt2_obsclim_intpp_15arcmin_global_monthly_1961_2010.nc'],'NC_NOWRITE');
% 
% [ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
% 
% for i = 1:(nvars)
%     varname = netcdf.inqVar(ncid, i-1);
%     eval([ varname ' = netcdf.getVar(ncid,i-1);']);
%     eval([ varname '(' varname ' == 1.000000020040877e+20) = NaN;']);
% end
% 
% %% save npp
% save([rpath 'gfdl-mom6-cobalt2_obsclim_intpp_15arcmin_global_monthly_1961_2010.mat'],...
%     'intpp','npp_long_name','npp_units','-v7.3')

%%
load([rpath 'gfdl-mom6-cobalt2_obsclim_intpp_15arcmin_global_monthly_1961_2010.mat'])
yrs=1961:2010;

%% reshape and extract all
[ni,nj,nt] = size(intpp);
npp = reshape(intpp,ni*nj,nt);
det = reshape(det_btm,ni*nj,nt);
mz = reshape(nmdz_100,ni*nj,nt);
lz = reshape(nlgz_100,ni*nj,nt);
mz_hp = reshape(hploss_nmdz_100,ni*nj,nt);
lz_hp = reshape(hploss_nlgz_100,ni*nj,nt);

%% Units
%FishMIP in mol C m-2 s-1
% 12.01g in 1 mol
% 1 g dry W in 9 g wet W (Pauly & Christiansen)

det = det(GRD.ID,:) * 12.01 * 9.0 *60*60*24;
npp = npp(GRD.ID,:) * 12.01 * 9.0 *60*60*24;

%COBALTv2 in gC m-2
% 1 g dry W in 9 g wet W (Pauly & Christiansen)
mz = mz(GRD.ID,:) * 9.0;
lz = lz(GRD.ID,:) * 9.0;

%COBALTv2 in mol N m-2 s-1
% 106:16 molC:molN (Redfield)
% 12.01g in 1 mol
% 1 g dry W in 9 g wet W (Pauly & Christiansen)
mz_hp = mz_hp(GRD.ID,:) * (106/16)* 12.01 * 9.0 *60*60*24;
lz_hp = lz_hp(GRD.ID,:) * (106/16)* 12.01 * 9.0 *60*60*24;

%% Annual means
nyr = nt/12;
st=1:12:length(time);
en=12:12:length(time);

for n=1:length(st)
    % mean 
    det_amean(:,n)=mean(det(:,st(n):en(n)),2,'omitnan');
    npp_amean(:,n)=mean(npp(:,st(n):en(n)),2,'omitnan');
    mz_amean(:,n)=mean(mz(:,st(n):en(n)),2,'omitnan');
    lz_amean(:,n)=mean(lz(:,st(n):en(n)),2,'omitnan');
    mz_hp_amean(:,n)=mean(mz_hp(:,st(n):en(n)),2,'omitnan');
    lz_hp_amean(:,n)=mean(lz_hp(:,st(n):en(n)),2,'omitnan');

end

%% save
save([cpath 'ocean_cobalt_annmeans_1961-2010.mat'],...
    'det_amean','npp_amean','mz_amean','lz_amean',...
    'mz_hp_amean','lz_hp_amean','yrs');

%%

