% FEISTY output at all locations

clear 
close all

%%
cfile = 'Dc_enc70-b200_m4-b175-k086_c20-b250_D075_J100_A050_Sm025_nmort1_BE08_noCC_RE00100';

%fpath=['/Volumes/petrik-lab/Feisty/NC/Matlab_new_size/' cfile '/QuarterDeg/'];
fpath=['/project/Feisty/NC/Matlab_new_size/' cfile '/QuarterDeg/'];

mod = 'Hindcast_All_fish03_prod_';

%% SP
ncid = netcdf.open([fpath mod 'sml_p.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);

%%
[ni,nt] = size(prod);

SP.prod = prod;
clear biomass prod

%% SF
ncid = netcdf.open([fpath mod 'sml_f.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);

SF.prod = prod;
clear biomass prod

% SD
ncid = netcdf.open([fpath mod 'sml_d.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);

SD.prod = prod;
clear biomass prod

% MP
ncid = netcdf.open([fpath mod 'med_p.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);

MP.prod = prod;
clear biomass prod

% MF
ncid = netcdf.open([fpath mod 'med_f.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);

MF.prod = prod;
clear biomass prod

% MD
ncid = netcdf.open([fpath mod 'med_d.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);

MD.prod = prod;
clear biomass prod

% LP
ncid = netcdf.open([fpath mod 'lrg_p.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);

LP.prod = prod;
clear biomass prod

% LD
ncid = netcdf.open([fpath mod 'lrg_d.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);

LD.prod = prod;
clear biomass prod

% Benthic material
ncid = netcdf.open([fpath mod 'bent.nc'],'NC_NOWRITE');
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);
for i = 1:nvars
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 99999) = NaN;']);
end
netcdf.close(ncid);


%% Take means for visualization

%Time
sp_tprod = mean(SP.prod,1,'omitnan');
sf_tprod = mean(SF.prod,1,'omitnan');
sd_tprod = mean(SD.prod,1,'omitnan');
mp_tprod = mean(MP.prod,1,'omitnan');
mf_tprod = mean(MF.prod,1,'omitnan');
md_tprod = mean(MD.prod,1,'omitnan');
lp_tprod = mean(LP.prod,1,'omitnan');
ld_tprod = mean(LD.prod,1,'omitnan');

%% Space
sp_sprod = mean(SP.prod,2,'omitnan');
sf_sprod = mean(SF.prod,2,'omitnan');
sd_sprod = mean(SD.prod,2,'omitnan');
mp_sprod = mean(MP.prod,2,'omitnan');
mf_sprod = mean(MF.prod,2,'omitnan');
md_sprod = mean(MD.prod,2,'omitnan');
lp_sprod = mean(LP.prod,2,'omitnan');
ld_sprod = mean(LD.prod,2,'omitnan');

%% Annual means
nyr = nt/12;
st=1:12:length(time);
en=12:12:length(time);

for n=1:length(st)
    % mean prod
    sp_aprod(:,n)=mean(SP.prod(:,st(n):en(n)),2,'omitnan');
    sf_aprod(:,n)=mean(SF.prod(:,st(n):en(n)),2,'omitnan');
    sd_aprod(:,n)=mean(SD.prod(:,st(n):en(n)),2,'omitnan');
    mp_aprod(:,n)=mean(MP.prod(:,st(n):en(n)),2,'omitnan');
    mf_aprod(:,n)=mean(MF.prod(:,st(n):en(n)),2,'omitnan');
    md_aprod(:,n)=mean(MD.prod(:,st(n):en(n)),2,'omitnan');
    lp_aprod(:,n)=mean(LP.prod(:,st(n):en(n)),2,'omitnan');
    ld_aprod(:,n)=mean(LD.prod(:,st(n):en(n)),2,'omitnan');

end

%%
save([fpath 'Time_Means_' mod cfile '.mat'],'time',...
    'sf_tprod','sp_tprod','sd_tprod',...
    'mf_tprod','mp_tprod','md_tprod',...
    'lp_tprod','ld_tprod','-append')

save([fpath 'Space_Means_' mod cfile '.mat'],'time',...
    'sf_sprod','sp_sprod','sd_sprod',...
    'mf_sprod','mp_sprod','md_sprod',...
    'lp_sprod','ld_sprod',...
    '-append')

save([fpath 'Annual_Means_' mod cfile '.mat'],'time',...
    'sf_aprod','sp_aprod','sd_aprod',...
    'mf_aprod','mp_aprod','md_aprod',...
    'lp_aprod','ld_aprod',...
    '-append')

%%
mo = time/12;
figure
plot(mo,log10(lp_tprod),'b'); hold on;
plot(mo,log10(mf_tprod),'r'); hold on;
plot(mo,log10(ld_tprod),'k'); hold on;

