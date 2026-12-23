% Read CMIP6 netcdfs
% CESM Hist
% TB
% Compare CESM CMIP6 from FishMIP/WG2300, CH SRM, KR SRM
% See if same ensmeble member

clear 
close all

fpath='/Volumes/petrik-lab/Feisty/Fish-MIP/CMIP6/CESM2-WACCM/hist/';
cpath='/Volumes/petrik-lab/Feisty/Fish-MIP/SRM/CESM2-WACCM6-SAI/hist_CH/';
kpath='/Volumes/petrik-lab/Feisty/Fish-MIP/SRM/CESM2-WACCM6-SAI/historical/';

%% WG2300
ncdisp([fpath 'cesm2-waccm_r1i1p1f1_historical_tob_60arcmin_global_monthly_1850_2014.nc'])
% Global Attributes:
% CDI                      = 'Climate Data Interface version 2.4.2 (https://mpimet.mpg.de/cdi)'
% Conventions              = 'CF-1.7 CMIP-6.2'
% source                   = 'CESM2 (2017): atmosphere: CAM6 (0.9x1.25 finite volume grid; 288 x 192 longitude/latitude; 70 levels; top level 4.5e-6 mb); ocean: POP2 (320x384 longitude/latitude; 60 levels; top grid cell 0-10 m); sea_ice: CICE5.1 (same grid as ocean); land: CLM5 0.9x1.25 finite volume grid; 288 x 192 longitude/latitude; 70 levels; top level 4.5e-6 mb); aerosol: MAM4 (0.9x1.25 finite volume grid; 288 x 192 longitude/latitude; 70 levels; top level 4.5e-6 mb); atmosChem: WACCM (0.9x1.25 finite volume grid; 288 x 192 longitude/latitude; 70 levels; top level 4.5e-6 mb; landIce: CISM2.1; ocnBgchem: MARBL (320x384 longitude/latitude; 60 levels; top grid cell 0-10 m)'
% institution              = 'National Center for Atmospheric Research, Climate and Global Dynamics Laboratory, 1850 Table Mesa Drive, Boulder, CO 80305, USA'
% activity_id              = 'CMIP'
% branch_method            = 'standard'
% branch_time_in_child     = 674885
% branch_time_in_parent    = 20075
% case_id                  = '4'
% cesm_casename            = 'b.e21.BWHIST.f09_g17.CMIP6-historical-WACCM.001'
% contact                  = 'cesm_cmip6@ucar.edu'
% creation_date            = '2019-07-29T14:19:00Z'
% data_specs_version       = '01.00.31'
% experiment               = 'all-forcing simulation of the recent past'
% experiment_id            = 'historical'
% external_variables       = 'areacello'
% frequency                = 'mon'
% further_info_url         = 'https://furtherinfo.es-doc.org/CMIP6.NCAR.CESM2-WACCM.historical.none.r1i1p1f1'
% grid                     = 'native gx1v7 displaced pole grid (384x320 latxlon)'
% grid_label               = 'gn'
% institution_id           = 'NCAR'
% license                  = 'CMIP6 model data produced by <The National Center for Atmospheric Research> is licensed under a Creative Commons Attribution-[]ShareAlike 4.0 International License (https://creativecommons.org/licenses/). Consult https://pcmdi.llnl.gov/CMIP6/TermsOfUse for terms of use governing CMIP6 output, including citation requirements and proper acknowledgment. Further information about this data, including some limitations, can be found via the further_info_url (recorded as a global attribute in this file)[]. The data producers and data providers make no warranty, either express or implied, including, but not limited to, warranties of merchantability and fitness for a particular purpose. All liabilities arising from the supply of the information (including any liability arising in negligence) are excluded to the fullest extent permitted by law.'
% mip_era                  = 'CMIP6'
% model_doi_url            = 'https://doi.org/10.5065/D67H1H0V'
% nominal_resolution       = '100 km'
% parent_activity_id       = 'CMIP'
% parent_experiment_id     = 'piControl'
% parent_mip_era           = 'CMIP6'
% parent_source_id         = 'CESM2-WACCM'
% parent_time_units        = 'days since 0001-01-01 00:00:00'
% parent_variant_label     = 'r1i1p1f1'
% product                  = 'model-output'
% realm                    = 'ocean'
% source_id                = 'CESM2-WACCM'
% source_type              = 'AOGCM BGC CHEM AER'
% sub_experiment           = 'none'
% sub_experiment_id        = 'none'
% table_id                 = 'Omon'
% tracking_id              = 'hdl:21.14100/b1e9e4f1-a64e-4fdb-9acd-22c7b664a8b7'
% variable_id              = 'tob'
% variant_info             = 'CMIP6 CESM2 hindcast (1850-2014) with high-top atmosphere (WACCM6) with interactive chemistry (TSMLT1), interactive land (CLM5), coupled ocean (POP2) with biogeochemistry (MARBL), interactive sea ice (CICE5.1), and non-evolving land ice (CISM2.1)'
% variant_label            = 'r1i1p1f1'
% cdo_openmp_thread_number = 4
% isimip_id                = 'ce1074f8-a743-495f-be76-f25db50c6770'
% Dimensions:
% time = 1980  (UNLIMITED)
% lon  = 360
% lat  = 180


%% Cheryl
ncdisp([cpath 'CESM2-WACCM_hist_002_tob_60arcmin_global_monthly_1850_2014.nc'])

% Global Attributes:
% CDI         = 'Climate Data Interface version 2.2.4 (https://mpimet.mpg.de/cdi)'
% Conventions = 'CF-1.6'
% history     = 'Mon Aug 26 19:21:03 2024: cdo -O selname,tob,time,lat,lon b_e21_BWHIST_f09_g17_CMIP6-historical-WACCM_002_pop_h_tob_185001-201412.nc fixed_b_e21_BWHIST_f09_g17_CMIP6-historical-WACCM_002_pop_h_tob_185001-201412.nc'
% CDO         = 'Climate Data Operators version 2.2.2 (https://mpimet.mpg.de/cdo)'
% Dimensions:
% time = 1980  (UNLIMITED)
% lon  = 360
% lat  = 180

% NOT the same as WG2300

%% Kelsey 1
ncdisp([kpath 'cesm2-waccm6_historical_001_tob_onedeg_global_monthly_1850_2014.nc'])

% Global Attributes:
% Conventions   = 'CF-1.8'
% title         = 'FishMIP forcing: tob, CESM2-WACCM6 historical (WACCM) member 001'
% source_id     = 'cesm2-waccm6'
% experiment_id = 'historical'
% variant_label = '001'
% history       = 'tob derived from CESM TEMP; unit-converted, conservatively regridded from POP gx1v7 to a regular 1 degree grid using ESMF first-order conservative weights'
% grid          = 'regular 1x1 degree, 360x180, cell centres on half degrees'
% grid_label    = 'onedeg'
% Dimensions:
% lat  = 180
% lon  = 360
% time = 1980

% YES the same as WG2300

%% Kelsey 2
ncdisp([kpath 'cesm2-waccm6_historical_002_tob_onedeg_global_monthly_1850_2014.nc'])

% Global Attributes:
% Conventions   = 'CF-1.8'
% title         = 'FishMIP forcing: tob, CESM2-WACCM6 historical (WACCM) member 002'
% source_id     = 'cesm2-waccm6'
% experiment_id = 'historical'
% variant_label = '002'
% history       = 'tob derived from CESM TEMP; unit-converted, conservatively regridded from POP gx1v7 to a regular 1 degree grid using ESMF first-order conservative weights'
% grid          = 'regular 1x1 degree, 360x180, cell centres on half degrees'
% grid_label    = 'onedeg'
% Dimensions:
% lat  = 180
% lon  = 360
% time = 1980

% YES the same as Cheryl 002?

%% 
ncid = netcdf.open([fpath 'cesm2-waccm_r1i1p1f1_historical_tob_60arcmin_global_monthly_1850_2014.nc'],'NC_NOWRITE');

[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncid);

% Get all other vars 1st
for n = 1:(nvars)
    varname = netcdf.inqVar(ncid, n-1);
    eval([ varname ' = netcdf.getVar(ncid,n-1);']);
    eval([ varname '(' varname ' == 1.000000020040877e+20) = NaN;']);
end
netcdf.close(ncid);
tob(tob >= 1.00e+20) = NaN;

