# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from Emissions_base import Emissions, my_Dataset
from tm5_utils import redistrib_flux
import numpy as np
import calendar, h5py, os
from datetime import datetime

class CH4_Emission_Components(Emissions):

    def __init__(self, *args, **kwargs):
        super(CH4_Emission_Components, self).__init__(*args, **kwargs)

    def Read_LPJ_EOSIM_file(self, start_time, region, file_name):
        with my_Dataset(file_name, 'r') as fid:
            emis = fid.variables['dch4e'][start_time.day-1] # nlat x nlon, kg ch4/m^2/day
        # # debug
        # dS = self.dS_m2[emis.shape]
        # print('Total from %s = %.3f'%(file_name, (emis*dS).sum() * 365.25 * 1.0E-9))
        # # end debug
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis.filled(0.0), False) # now in kg CH4/grid cell/day
        # # debug
        # print('Total after regridding = %.3f'%(return_arr.sum()*365.25*1.0E-9))
        # # end debug
        return return_arr/86400.0 # kg CH4/grid cell/s

    def Read_LPJ_EOSIM(self, start_time, region):
        lpj_variant = self.rcf.get('CH4.LPJ-EOSIM.variant')
        lpj_filename_pattern = self.rcf.get('CH4.LPJ-EOSIM.pattern.%s'%lpj_variant)
        lpj_filename = start_time.strftime(lpj_filename_pattern)
        return self.Read_LPJ_EOSIM_file(start_time, region, lpj_filename)

    def Read_GFED5_daily(self, start_time, region):
        gfed_file_pattern = self.rcf.get('GFED5.daily.file_pattern')
        gfed_file = start_time.strftime(gfed_file_pattern)
        with Dataset(gfed_file, 'r') as fid:
            emis = fid.variables['CH4'][start_time.day-1] # nlat x nlon, g CH4/m^2/day

        emis = emis * 1.0E-3 / 86400.0 # kg CH4/m^2/s
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # now in kg/grid cell/sec

        return return_arr

    def Read_GFED41s_climatology(self, start_time, region):
        gfed_clim_pattern = self.rcf.get('GFED41s.CH4.climatological.emissions')
        file_name = start_time.strftime(gfed_clim_pattern)
        with my_Dataset(file_name, 'r') as fid:
            emis = fid.variables['emis'][:] * 1.0E-3/86400.0 # kg/m^2/s

        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # now in kg/grid cell/sec

        return return_arr

    def Read_GFED41s_daily(self, start_time, region):
        if not 'gfed4_emis_factors' in dir(self):
            self.gfed4_emis_factors = {}
        if not 'gfed4_cur_ym' in dir(self):
            self.gfed4_cur_ym = None

        if len(self.gfed4_emis_factors.keys()) == 0:
            file_name = self.rcf.get('GFED41s.emission_factors')
            subs_types = [s.strip() for s in self.rcf.get('GFED41s.subs_types').split()]
            self.parseGFED4EmisFactors(file_name, subs_types, tracer='CH4') # grams tracer/Kg dry matter

        total_emis = 0.0
        gfed_file = start_time.strftime(self.rcf.get('GFED41s.dry_matter.file'))
        with h5py.File(gfed_file, 'r') as fid:
            dm_var = start_time.strftime('/emissions/%m/DM')
            day_frac_var = start_time.strftime('/emissions/%m/daily_fraction/day_%-d')
            for source in self.gfed4_emis_factors.keys():
                part_var = os.path.join(start_time.strftime('/emissions/%m/partitioning'), 'DM_%s'%source)
                for vname in [dm_var, day_frac_var, part_var]:
                    try:
                        _ = fid[vname][:]
                    except:
                        raise RuntimeError('%s does not exist'%vname)
                source_contrib = fid[dm_var][:] * fid[day_frac_var][:] * fid[part_var][:] * self.gfed4_emis_factors[source]
                # gCH4/m^2/day = Kg DM/m^2/month  frac. on this day      frac. from source   g CH4/Kg DM
                total_emis = total_emis + source_contrib

        total_emis = total_emis/86400.0/1000.0 # Kg CH4/m^2/sec
        # GFED grid cells start at the north pole, so flip
        total_emis = np.flipud(total_emis)

        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in Kg tracer/grid cell/sec
        return return_arr

    def Read_EDGAR_2024_annual(self, start_time, region, category):
        if 'edgar_2024_annual' not in dir(self):
            self.edgar_2024_annual = {}
        if region not in self.edgar_2024_annual:
            self.edgar_2024_annual[region] = {}
        if category not in self.edgar_2024_annual[region]:
            self.edgar_2024_annual[region][category] = {'emis': None, 'cur_year': None}

        if start_time.year != self.edgar_2024_annual[region][category]['cur_year']:
            edgar_annual_folder = self.rcf.get('EDGAR.2024.annual.folder')
            edgar_pattern = os.path.join(edgar_annual_folder, category, 'EDGAR_2024_GHG_CH4_%%Y_%s_flx.nc'%category)
            edgar_file = start_time.strftime(edgar_pattern)
            try:
                with my_Dataset(edgar_file, 'r') as fid:
                    emis = fid.variables['fluxes'][:] # kg CH4/m^2/s
            except OSError:
                emis = np.zeros((360,720), np.float64)

            nlat, nlon = emis.shape
            ip_lats = np.linspace(-90., 90., nlat+1)
            ip_lons = np.linspace(-180., 180., nlon+1)
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            emis = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # now in kg CH4/grid cell/sec

            self.edgar_2024_annual[region][category]['emis'] = emis
            self.edgar_2024_annual[region][category]['cur_year'] = start_time.year

        return self.edgar_2024_annual[region][category]['emis']

    def Read_EDGAR_2024_monthly(self, start_time, region, var_name):
        if 'edgar_2024_monthly' not in dir(self):
            self.edgar_2024_monthly = {}
        if region not in self.edgar_2024_monthly:
            self.edgar_2024_monthly[region] = {}
        if var_name not in self.edgar_2024_monthly[region]:
            self.edgar_2024_monthly[region][var_name] = {'emis': None, 'cur_month': None}

        if datetime(start_time.year, start_time.month, 1) != self.edgar_2024_monthly[region][var_name]['cur_month']:
            edgar_file_pattern = self.rcf.get('EDGAR.2024.monthly.file_pattern')
            edgar_file = start_time.strftime(edgar_file_pattern)
            # print('Reading %s'%edgar_file)
            with my_Dataset(edgar_file, 'r') as fid:
                emis = fid.variables[var_name][0] # kg CH4/m^2/s

            nlat, nlon = emis.shape
            ip_lats = np.linspace(-90., 90., nlat+1)
            ip_lons = np.linspace(-180., 180., nlon+1)
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            emis = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # now in Kg CH4/grid cell/sec

            self.edgar_2024_monthly[region][var_name]['emis'] = emis
            self.edgar_2024_monthly[region][var_name]['cur_month'] = datetime(start_time.year, start_time.month, 1)

        return self.edgar_2024_monthly[region][var_name]['emis']
