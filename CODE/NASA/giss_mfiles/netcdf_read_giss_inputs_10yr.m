% Read NASA GISS output netcdfs

clear
close all

fpath='/Volumes/petrik-lab/Feisty/GCM_Data/GISS/VolMIP/';

%%
% In the datafile Data2Coleen.nc I have included the following variables
% double ptemp_upper200m_avg(year, mon, lat, lon) ;   average ocean potential temperature in Celsius upper 200m
% double ptemp_bottom(year, mon, lat, lon) ;        ocean potential temperature in Celsiums at the bottom of each lat,lon grid cell
% double poc_mgcm3_bottom(year, mon, lat, lon) ;  ocean particulate organic carbon in miligram carbon per m3 at the bottom of each lat,lon grid cell
% double biomass_Diat_intrg200m(year, mon, lat, lon) ;  diatoms biomass vertically integrated down to 200m in units milligram carbon per m^2
% double biomass_Chlo_intrg200m(year, mon, lat, lon) ; chlorophytes biomass vertically integrated down to 200m in units milligram carbon per m^2
% double biomass_Cyan_intrg200m(year, mon, lat, lon) ; cyanobacteria biomass vertically integrated down to 200m in units milligram carbon per m^2
% double biomass_Cocc_intrg200m(year, mon, lat, lon) ; coccolithophores biomass vertically integrated down to 200m in units milligram carbon per m^2
% double biomass_Herb_intrg200m(year, mon, lat, lon) ;   herbivores biomass vertically integrated down to 200m in units milligram carbon per m^2

ncdisp([fpath 'Data2Colleen.nc'])

%%
% Dimensions:
    % lon  = 288
    % lat  = 180
    % mon  = 12
    % year = 10
% Variables:
% lon
% Size:       288x1
% Dimensions: lon
% Datatype:   double

% lat
% Size:       180x1
% Dimensions: lat
% Datatype:   double

% mon
% Size:       12x1
% Dimensions: mon
% Datatype:   double

% year
% Size:       10x1
% Dimensions: year
% Datatype:   double

% ptemp_upper200m_avg
% Size:       288x180x12x10
% Dimensions: lon,lat,mon,year
% Datatype:   double
ptemp_upper200m_long_name = 'average ocean potential temperature in Celsius upper 200m';


% ptemp_bottom
% Size:       288x180x12x10
% Dimensions: lon,lat,mon,year
% Datatype:   double
% double ptemp_bottom(year, mon, lat, lon) ;        
ptemp_bottom_long_name = 'ocean potential temperature in Celsiums at the bottom of each lat,lon grid cell';

% poc_mgcm3_bottom
% Size:       288x180x12x10
% Dimensions: lon,lat,mon,year
% Datatype:   double
poc_long_name = 'ocean particulate organic carbon in miligram carbon per m3 at the bottom of each lat,lon grid cell';


% biomass_Diat_intrg200m
% Size:       288x180x12x10
% Dimensions: lon,lat,mon,year
% Datatype:   double
Diat_long_name = 'diatoms biomass vertically integrated down to 200m in units milligram carbon per m^2';


% biomass_Chlo_intrg200m
% Size:       288x180x12x10
% Dimensions: lon,lat,mon,year
% Datatype:   double
Chlo_long_name = 'chlorophytes biomass vertically integrated down to 200m in units milligram carbon per m^2';


% biomass_Cyan_intrg200m
% Size:       288x180x12x10
% Dimensions: lon,lat,mon,year
% Datatype:   double
Cyan_long_name = 'cyanobacteria biomass vertically integrated down to 200m in units milligram carbon per m^2';


% biomass_Cocc_intrg200m
% Size:       288x180x12x10
% Dimensions: lon,lat,mon,year
% Datatype:   double
Cocc_long_name = 'coccolithophores biomass vertically integrated down to 200m in units milligram carbon per m^2';


% biomass_Herb_intrg200m
% Size:       288x180x12x10
% Dimensions: lon,lat,mon,year
% Datatype:   double
Herb_long_name = 'herbivores biomass vertically integrated down to 200m in units milligram carbon per m^2';

ptemp_units = 'degrees Celcius';
plankton_units = 'mgC per m^2';
poc_units = 'mgC per m3';

%%
ncdisp([fpath 'Data2Colleen2.nc']) %depth

%%
% depthbottom
% Size:       288x180
% Dimensions: lon,lat
% Datatype:   double

%%
ncid = netcdf.open([fpath 'Data2Colleen.nc'],'NC_NOWRITE');

[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);

for i = 1:(nvars)
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 1.000000020040877e+20) = NaN;']);
end
netcdf.close(ncid);

%%
ncid = netcdf.open([fpath 'Data2Colleen2.nc'],'NC_NOWRITE');

[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);

for i = 1:(nvars)
    varname = netcdf.inqVar(ncid, i-1);
    eval([ varname ' = netcdf.getVar(ncid,i-1);']);
    eval([ varname '(' varname ' == 1.000000020040877e+20) = NaN;']);
end
netcdf.close(ncid);

%% Rearrange
% test = ones(3,3,12,10);
% for m=1:12
%     for y=1:10
%     test(:,:,m,y) = m*y;
%     end
% end
% test2=reshape(test,3,3,12*10,1);

[ni,nj,nm,ny] = size(ptemp_upper200m_avg);
ptemp_upper200m_avg = reshape(ptemp_upper200m_avg,ni,nj,nm*ny);

% mpt=mean(ptemp_upper200m_avg,1,'omitnan');
% mpt=mean(mpt,2,'omitnan');
% mpt=squeeze(mpt);
% plot(mpt)

ptemp_bottom = reshape(ptemp_bottom,ni,nj,nm*ny);
poc_mgcm3_bottom = reshape(poc_mgcm3_bottom,ni,nj,nm*ny);
biomass_Chlo_intrg200m = reshape(biomass_Chlo_intrg200m,ni,nj,nm*ny);
biomass_Cocc_intrg200m = reshape(biomass_Cocc_intrg200m,ni,nj,nm*ny);
biomass_Cyan_intrg200m = reshape(biomass_Cyan_intrg200m,ni,nj,nm*ny);
biomass_Diat_intrg200m = reshape(biomass_Diat_intrg200m,ni,nj,nm*ny);
biomass_Herb_intrg200m = reshape(biomass_Herb_intrg200m,ni,nj,nm*ny);

%% L frac
tot_phy = (biomass_Diat_intrg200m+biomass_Chlo_intrg200m+biomass_Cocc_intrg200m+biomass_Cyan_intrg200m);
Lfrac = biomass_Diat_intrg200m ./ (tot_phy+eps);
biomass_Zmeso_intrg200m = Lfrac .* biomass_Herb_intrg200m;

%%
save([fpath 'giss_10yr_FEISTY_forcing.mat'],'biomass_Diat_intrg200m',...
    'biomass_Chlo_intrg200m','biomass_Cocc_intrg200m','biomass_Cyan_intrg200m',...
    'biomass_Herb_intrg200m','biomass_Zmeso_intrg200m','poc_mgcm3_bottom',...
    'ptemp_bottom','ptemp_upper200m_avg','ptemp_units','plankton_units','poc_units',...
    'Lfrac','tot_phy');

save([fpath 'giss_10yr_gridspec.mat'],'lat','lon','depthbottom');
