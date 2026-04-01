#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os.path, subprocess, h5py

import numpy as np
from Utilities import checkDir
from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta
from calendar import monthrange, isleap
from collections import defaultdict
from contextlib import contextmanager
from tm5_utils import redistrib_flux

from Emissions_base import Emissions
from helper_functions import my_Dataset, Global_Geometry

# Optional module
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm
from helper_functions import tqdm_cols

@contextmanager
def nested_break():
    class NestedBreakException(Exception):
        pass
    try:
        yield NestedBreakException
    except NestedBreakException:
        pass

class CO2_Emission_Components(Emissions):
    """
    This class basically provides a bunch of routines to read CO2 emissions from different sources, such as Ivar's
    SiB-CASA GFED4, CT2013, etc. Previously all these routines used to be part of the CO2_Emissions class, but I realized
    that due to many tracer combinations needing these routines (radio_co2, CO2, COCO2), there was a lot of replication
    going on. So I've separated these routines from the emission assembler classes.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_Emission_Components, self).__init__(*args, **kwargs)
        # CT output is separated into weekly folders, which makes it a pain to look up output from a certain date/time.
        # We can pre-construct a map from date to folder once to make this simpler.
        self.CT_folder_by_date = None
        self.daily_factors = None
        self.weekly_factors = None
        self.ct2016_cur_year = {}
        self.kaushik_fluxes = {}
        self.output_dir = os.path.dirname(self.emission_file_name)
        self.additional_vars = {}

    def PartitionDatesToCTFolders(self):
        self.CT_folder_by_date = {}
        self.carbontracker_root_folder = self.rcf.get('carbontracker.output.root.folder') # e.g., /scratch3/BMC/co2/andy/ct15/eic/b4w4oifmf/output
        start_date = datetime.strptime(self.rcf.get('carbontracker.output.start.date'), '%Y-%m-%d') # e.g., 2000-01-01
        end_date = datetime.strptime(self.rcf.get('carbontracker.output.end.date'), '%Y-%m-%d') # e.g., 2015-01-31
        cur_date = start_date
        folder_date = start_date
        while cur_date < end_date:
            if cur_date - folder_date >= timedelta(days=7):
                folder_date += timedelta(days=7)
            self.CT_folder_by_date[cur_date] = folder_date
            cur_date += timedelta(days=1)

    def createMonthlyFluxFiles_from_3hourly(self, start_year=2000, end_year=2012):
        """
        John Miller has three hourly flux files in /scratch2/portfolios/BMC/co2/john/ct13_c14basev7c/eic-b2oifmf/output/fluxes.
        From those, we need to create monthly fluxes (with daily resolution) in
        /scratch1/portfolios/BMC/co2/Sourish.Basu/tm5_inputs/fluxes/CO2/Miller/ct13_c14basev7c.
        """
        miller_flux_ip_dir = self.rcf.get('emissions.miller.input.dir')
        miller_flux_op_dir = self.rcf.get('emissions.miller.output.dir')
        miller_op_file_basename = self.rcf.get('emissions.miller.output.basename') # should be 'fossil_fluxes_1x1.nc' for fossil fluxes
        miller_flux_categories = self.rcf.get('emissions.miller.input.categories').split() # should be 'fossil_flux_imp fossil_flux_b fossil_flux_c' for fossil fuel
        try:
            miller_flux_op_var_names = self.rcf.get('emissions.miller.output.categories').split() # should be 'flux_a flux_b flux_c' for fossil fuel
        except KeyError:
            miller_flux_op_var_names = miller_flux_categories

        miller_flux_cat_names = [] # Array of descriptive names, such as "ODIAC", "FFDAS", "SiB CASA", etc.
        num_categ = len(miller_flux_categories)
        for i_categ in range(1,num_categ+1):
            categ_name = self.rcf.get('emissions.miller.input.category.%02i.name'%i_categ)
            miller_flux_cat_names.append(categ_name)

        # now loop over the months
        for year in range(start_year, end_year+1):
            for month in range(1,13):
                op_filename = os.path.join(miller_flux_op_dir, "%04i"%year, "%02i"%month, miller_op_file_basename)
                checkDir(op_filename)

                with my_Dataset(op_filename, 'w') as op_fid:
                    op_fid.createDimension('date_components', 6)
                    op_fid.createDimension('lon', 360)
                    op_fid.createDimension('lat', 180)
                    num_days = monthrange(year, month)[1]
                    op_fid.createDimension('days', num_days)
                    time_start = [datetime(year,month,i) for i in range(1,num_days+1)]
                    time_end = [d+timedelta(days=1) for d in time_start]
                    time_start = np.array([d.timetuple()[:6] for d in time_start], np.int16)
                    time_end = np.array([d.timetuple()[:6] for d in time_end], np.int16)
                    v = op_fid.createVariable('time_start', np.int16, ('days', 'date_components'))
                    v[:] = time_start
                    v = op_fid.createVariable('time_end', np.int16, ('days', 'date_components'))
                    v[:] = time_end
                    # create an empty array to store the daily flux
                    flux_array = np.zeros((num_categ,num_days,180,360), np.float64)
                    for i_day in range(num_days):
                        day = i_day + 1
                        junk_date = datetime(year, month, day)
                        # Within this date, there are eight different files
                        for i_hour in range(8):
                            ts = junk_date + timedelta(hours=3*i_hour)
                            te = ts + timedelta(hours=3)
                            ip_filename = os.path.join(miller_flux_ip_dir, 'flux1x1_%s_%s.nc'%(ts.strftime("%Y%m%d%H"), te.strftime("%Y%m%d%H")))
                            print('%04i/%02i day %2i step %1i :: %s  -- %s'%(year, month, day, i_hour+1, ts.strftime("%Y-%m-%d %H:%M:%S"), te.strftime("%Y-%m-%d %H:%M:%S")))
                            with my_Dataset(ip_filename, 'r') as ip_fid:
                                for i_categ in range(num_categ):
                                    var_name = miller_flux_categories[i_categ]
                                    flux_array[i_categ, i_day] += ip_fid.variables[var_name][0]
                        # Divide by eight, since we added eight rates
                        flux_array[:,i_day] = flux_array[:,i_day]/8.0

                    monthly_avg_flux = np.average(flux_array, axis=1) # Now in mol C/m^2/sec over the entire month

                    for i_categ, (var_name, var_desc) in enumerate(zip(miller_flux_op_var_names, miller_flux_cat_names)):
                        v = op_fid.createVariable(var_name, np.float64, ('days', 'lat', 'lon'))
                        v[:] = flux_array[i_categ]
                        v.unit = 'mol C/m^2/sec'
                        v.comment = var_desc
                        flux_tot = self.molar_masses['CO2'] * 1.0E-3 * sum(86400.0 * num_days * monthly_avg_flux[i_categ] * self.dS_m2[(180,360)]) * 1.0E-12
                        v.monthly_total = '%.3f Pg CO2'%flux_tot

                    del flux_array

                print("Wrote flux for %s"%junk_date.strftime("%b %Y"))

    def createMonthlyFluxFiles_from_daily(self, start_year=2000, end_year=2012):
        """
        John Miller has three hourly flux files in daily files in /scratch2/portfolios/BMC/co2/john/ct13_c14basev7c/eic-b2oifmf/output/fluxes/daily_timestepped
        From those, we need to create monthly fluxes (with daily resolution) in
        /scratch1/portfolios/BMC/co2/Sourish.Basu/tm5_inputs/fluxes/CO2/Miller/ct13_c14basev7c.
        """
        # miller_flux_ip_dir = self.rcf.get('emissions.miller.input.dir')
        miller_flux_ip_file_pattern = self.rcf.get('emission.miller.input.file.pattern')
        # miller_flux_op_dir = self.rcf.get('emissions.miller.output.dir')
        # miller_op_file_basename = self.rcf.get('emissions.miller.output.basename') # should be 'fossil_fluxes_1x1.nc' for fossil fluxes
        miller_flux_op_file_pattern = self.rcf.get('emissions.miller.file.pattern')
        miller_flux_categories = self.rcf.get('emissions.miller.input.categories').split() # should be 'fossil_flux_imp fossil_flux_b fossil_flux_c' for fossil fuel
        try:
            miller_flux_op_var_names = self.rcf.get('emissions.miller.output.categories').split() # should be 'flux_a flux_b flux_c' for fossil fuel
        except KeyError:
            miller_flux_op_var_names = miller_flux_categories

        miller_flux_cat_names = [] # Array of descriptive names, such as "ODIAC", "FFDAS", "SiB CASA", etc.
        num_categ = len(miller_flux_categories)
        for i_categ in range(1,num_categ+1):
            categ_name = self.rcf.get('emissions.miller.input.category.%02i.name'%i_categ)
            miller_flux_cat_names.append(categ_name)

        # now loop over the months
        num_months = 12*(end_year-start_year+1)
        with tqdm(total=num_months, desc='Averaging FF CO2 emissions', ncols=tqdm_cols) as pbar:

            for year in range(start_year, end_year+1):
                for month in range(1,13):
                    op_filename = datetime(year, month, 1).strftime(miller_flux_op_file_pattern)
                    checkDir(op_filename)

                    with my_Dataset(op_filename, 'w') as op_fid:
                        op_fid.createDimension('date_components', 6)
                        op_fid.createDimension('lon', 360)
                        op_fid.createDimension('lat', 180)
                        num_days = monthrange(year, month)[1]
                        op_fid.createDimension('days', num_days)
                        time_start = [datetime(year,month,i) for i in range(1,num_days+1)]
                        time_end = [d+timedelta(days=1) for d in time_start]
                        time_start = np.array([d.timetuple()[:6] for d in time_start], np.int16)
                        time_end = np.array([d.timetuple()[:6] for d in time_end], np.int16)
                        v = op_fid.createVariable('time_start', np.int16, ('days', 'date_components'))
                        v[:] = time_start
                        v = op_fid.createVariable('time_end', np.int16, ('days', 'date_components'))
                        v[:] = time_end
                        # create an empty array to store the daily flux
                        flux_array = np.zeros((num_categ,num_days,180,360), np.float64)
                        for i_day in range(num_days):
                            day = i_day + 1
                            junk_date = datetime(year, month, day)
                            # Within this date, there are eight time step in one file
                            ip_filename = junk_date.strftime(miller_flux_ip_file_pattern)
                            with my_Dataset(ip_filename, 'r') as ip_fid:
                                for i_categ in range(num_categ):
                                    var_name = miller_flux_categories[i_categ]
                                    flux_array[i_categ, i_day] = ip_fid.variables[var_name][:].mean(axis=0) # compute daily mean

                        monthly_avg_flux = np.average(flux_array, axis=1) # Now in mol C/m^2/sec over the entire month

                        for i_categ, (var_name, var_desc) in enumerate(zip(miller_flux_op_var_names, miller_flux_cat_names)):
                            v = op_fid.createVariable(var_name, np.float64, ('days', 'lat', 'lon'))
                            v[:] = flux_array[i_categ]
                            v.unit = 'mol C/m^2/sec'
                            v.comment = var_desc
                            flux_tot = self.molar_masses['CO2'] * 1.0E-3 * np.sum(86400.0 * num_days * monthly_avg_flux[i_categ] * self.dS_m2[(180,360)]) * 1.0E-12
                            v.monthly_total = '%.3f Pg CO2'%flux_tot

                        del flux_array

                    pbar.update()

    def read_kaushik_flux(self, filename_pattern, var_name, start_time, end_time, **kwargs):
        # read the fluxes Aleya passed me as part of the 13CO2 modeling project
        if start_time + timedelta(hours=3) == end_time: # read just one step, in which case it's better to read the whole file at once
            if var_name not in self.kaushik_fluxes:
                self.kaushik_fluxes[var_name] = {'time': None, 'data': None}
            if start_time.date() != self.kaushik_fluxes[var_name]['time']:
                file_name = start_time.strftime(filename_pattern)
                with my_Dataset(file_name, 'r') as fid:
                    self.kaushik_fluxes[var_name]['data'] = fid.variables[var_name][:] # either mol/m^2/s, or ratio
                    self.kaushik_fluxes[var_name]['time'] = start_time.date()

            t_idx = start_time.hour//3
            total_flux = self.kaushik_fluxes[var_name]['data'][t_idx]

        else:
            total_flux = 0.0
            n_day = 0.0
            cur_time = start_time
            while cur_time < end_time: # files are daily
                file_name = cur_time.strftime(filename_pattern)
                with my_Dataset(file_name, 'r') as fid:
                    total_flux = total_flux + fid.variables[var_name][:].mean(axis=0) # mol/m^2/s, daily average

                n_day += 1.0
                cur_time += timedelta(days=1)
            total_flux = total_flux/n_day

        if 'region' in kwargs:
            nlat, nlon = total_flux.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = self.lat_grid[kwargs['region']]
            op_lons = self.lon_grid[kwargs['region']]
            total_flux = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_flux,False) # mol/grid cell/s

        return total_flux

    def Kaushik_SiB4_NEE(self, start_time, region):
        file_pattern = self.rcf.get('co2.kaushik.file_pattern')
        total_flux = self.read_kaushik_flux(file_pattern, 'I2b', start_time, start_time+timedelta(hours=3), region=region) # mol C/grid cell/s
        total_flux = total_flux * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/grid cell/s
        return total_flux

    def Kaushik_SiB4_Fire(self, start_time, region):
        file_pattern = self.rcf.get('co2.kaushik.file_pattern')
        # I7b does not exist before 2003
        if start_time.year < 2003:
            total_flux = self.read_kaushik_flux(file_pattern, 'I7a', start_time, start_time+timedelta(hours=3), region=region) # mol C/grid cell/s
        else:
            total_flux = self.read_kaushik_flux(file_pattern, 'I7b', start_time, start_time+timedelta(hours=3), region=region) # mol C/grid cell/s
        total_flux = total_flux * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/grid cell/s
        return total_flux

    def Kaushik_CT2019B_Oce(self, start_time, region):
        file_pattern = self.rcf.get('co2.kaushik.file_pattern')
        total_flux = self.read_kaushik_flux(file_pattern, 'Fnetoce', start_time, start_time+timedelta(hours=3), region=region) # mol C/grid cell/s
        total_flux = total_flux * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/grid cell/s
        return total_flux

    def Kaushik_CT2019B_Fossil(self, start_time, region):
        file_pattern = self.rcf.get('co2.kaushik.file_pattern')
        total_flux = self.read_kaushik_flux(file_pattern, 'Ffossil', start_time, start_time+timedelta(hours=3), region=region) # mol C/grid cell/s
        total_flux = total_flux * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/grid cell/s
        return total_flux

    def read_lpj_variable(self, file_name, var_name, start_time, end_time, **kwargs):
        # file_name points to an LPJ output file that contains the entire record
        with my_Dataset(file_name, 'r') as fid:
            # first, get the time resolution of the variable on file
            time_unit = getattr(fid.variables['time'], 'units').split()[0] # could be 'years', 'months' or 'days'
            # now get the different time periods to read in
            time_split = self.makeOverlap(start_time, end_time, time_unit)
            if time_unit.startswith('day'):
                times_to_read = [datetime(*p) for p in time_split.keys()]
            elif time_unit.startswith('month'):
                times_to_read = [datetime(p[0], p[1], 1) for p in time_split.keys()]
            elif time_unit.startswith('year'):
                times_to_read = [datetime(p, 1, 1) for p in time_split.keys()]
            # get the time origin used in the file
            time_origin = datetime.strptime(getattr(fid.variables['time'], 'units').split()[2], '%Y-%m-%d')
            # translate the time coordinate in the file to a list of datetime objects
            dt_dict = {time_unit: 1}
            file_times = [time_origin + i*relativedelta(**dt_dict) for i in fid.variables['time'][:]]
            # raise an error if we're requesting times that are beyond what is in the file
            if max(file_times) < max(times_to_read):
                raise ValueError('Max time in file %s is %s, max time requested is %s'%(file_name,
                    max(file_times).strftime('%Y-%m-%d'), max(times_to_read).strftime('%Y-%m-%d')))
            if min(file_times) > min(times_to_read):
                raise ValueError('Min time in file %s is %s, min time requested is %s'%(file_name,
                    min(file_times).strftime('%Y-%m-%d'), min(times_to_read).strftime('%Y-%m-%d')))
            # find the time indices that need to be read
            time_indices = [file_times.index(t) for t in times_to_read]
            # now construct the total flux or stored carbon or whatever
            total_qty = 0.0
            for it, coeff, ft in zip(time_indices, time_split.values(), times_to_read):
                var_value = fid.variables[var_name][it]
                # Brenden's files have both a mask/fill_value specified, *and* NaN pixels
                var_value.mask = np.logical_or(var_value.mask, np.isnan(var_value.data))
                # sometimes Brenden puts fluxes in 'per month', which needs to be converted to 'per day'
                var_unit = getattr(fid.variables[var_name], 'units')
                if var_unit.endswith('month-1'):
                    # convert from per month to per day
                    days_in_month = monthrange(ft.year, ft.month)[1]
                    var_value = var_value/days_in_month
                total_qty = total_qty + coeff*var_value

        # do we need to coarsen to a region?
        if 'region' in kwargs:
            # first fill in the masked values
            total_qty = total_qty.filled(fill_value=0.0)
            nlat, nlon = total_qty.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = self.lat_grid[kwargs['region']]
            op_lons = self.lon_grid[kwargs['region']]
            total_qty = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_qty,False) # per grid cell now, not m^-2

        return total_qty # for fluxes, this will be 'per day'

    def LPJWSL_NEE(self, start_time, region):
        if 'lpj_nee' not in dir(self):
            self.lpj_nee = {}
        if region not in self.lpj_nee:
            self.lpj_nee[region] = {'time': None, 'data': None}
        # LPJ NEE is monthly
        time_key = (start_time.year, start_time.month)

        if time_key != self.lpj_nee[region]['time']:
            t1 = datetime(start_time.year, start_time.month, 1)
            t2 = t1 + relativedelta(months=1)
            reco_file    = self.rcf.get('lpjwsl.reco.file')
            gpp_file     = self.rcf.get('lpjwsl.gpp.file')
            harvest_file = self.rcf.get('lpjwsl.harvest.file')
            gpp     = self.read_lpj_variable(gpp_file, 'gpp', t1, t2, region=region)          # Kg C/cell/day
            reco    = self.read_lpj_variable(reco_file, 'reco', t1, t2, region=region)        # Kg C/cell/day
            harvest = self.read_lpj_variable(harvest_file, 'fHarvest', t1, t2, region=region) # Kg C/cell/day
            nee = reco+harvest-gpp # Kg C/cell/day
            # convert units
            nee = (self.molar_masses['CO2']/self.molar_masses['C']) * nee / 86400.0 # Kg CO2/grid cell/sec
            self.lpj_nee[region]['data'] = nee
            self.lpj_nee[region]['time'] = time_key

        return self.lpj_nee[region]['data']

    def LPJWSL_Fire(self, start_time, region):
        if 'lpj_fire' not in dir(self):
            self.lpj_fire = {}
        if region not in self.lpj_fire:
            self.lpj_fire[region] = {'time': None, 'data': None}
        # LPJ fire is monthly
        time_key = (start_time.year, start_time.month)

        if time_key != self.lpj_fire[region]['time']:
            t1 = datetime(start_time.year, start_time.month, 1)
            t2 = t1 + relativedelta(months=1)
            fire_file = self.rcf.get('lpjwsl.fire.monthly.file')
            fire_flux = self.read_lpj_variable(fire_file, 'fFire', t1, t2, region=region) # Kg C/cell/day
            # convert units
            fire_flux = (self.molar_masses['CO2']/self.molar_masses['C']) * fire_flux / 86400.0 # Kg CO2/grid cell/sec
            self.lpj_fire[region]['data'] = fire_flux
            self.lpj_fire[region]['time'] = time_key

        return self.lpj_fire[region]['data']

    def readMillerFlux(self, start_time, region, var_name):
        # Read John Miller's flux output. For the biosphere and ocean, this will be optimized fluxes.
        dir_name = self.rcf.get('emissions.miller.input.dir')
        end_time = start_time + timedelta(hours=3)
        file_name = os.path.join(dir_name, 'flux1x1_%s_%s.nc'%(start_time.strftime("%Y%m%d%H"), end_time.strftime("%Y%m%d%H")))
        with my_Dataset(file_name, 'r') as fid:
            emis = fid.variables[var_name][0] # moles C/m^2/sec
        emis = emis * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/m^2/sec

        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]

        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # in Kg CO2/gridbox/sec
        return return_arr

    def readMillerFlux_oce(self, start_time, region):
        return self.readMillerFlux(start_time, region, 'ocn_flux_opt')

    def readMillerFlux_bio(self, start_time, region):
        return self.readMillerFlux(start_time, region, 'bio_flux_opt') + self.readMillerFlux(start_time, region, 'fire_flux_imp')

    def readBioFlux_SiBCASA(self, start_time, region):
        # Read Ivar's SiB-CASA files for flux
        # The files do not have an extra day in February for leap years, so if start_time is Feb 29 in some leap
        # year, read the flux for Feb 28 by setting back start_time by one day.
        if isleap(start_time.year) and start_time.month == 2 and start_time.day == 29:
            start_time = start_time - timedelta(days=1)

        sibcasa_dir = self.rcf.get('emission.CO2_nat.sibcasa.dir')
        file_name = os.path.join(sibcasa_dir, start_time.strftime("biofireparams_sibcasa_ei_%Y%m.nc"))
        orig_date = datetime(start_time.year, start_time.month, 1, 0, 0, 0)
        if file_name != self.current_files['bio']:
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['bio'] = fid.variables['nep'][:]
                self.current_dates['bio'] = [orig_date + timedelta(hours=3*i) for i in fid.variables['time'][:]]
            self.current_files['bio'] = file_name
        # find the index of the time dimension which would yield start_time
        time_in_month = start_time - orig_date
        cat_granularity_sec = self.rcf.get('%s.%s.source.resolution.temporal'%(self.tracer, 'terrestrial flux'), 'int')
        # cat_granularity = timedelta(seconds=cat_granularity_sec)
        idx = int(time_in_month.total_seconds())//cat_granularity_sec
        if start_time != self.current_dates['bio'][idx]:
            sys.stderr.write('Index inside month does not match date/time\n')
            raise
        # Emission is in moles CO2/m^2/sec, convert to Kg CO2/gridbox/sec
        emis = self.molar_masses['CO2'] * 1.0E-3 * self.current_emis['bio'][idx] # Kg CO2/m^2/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec
        return return_arr

    def readGrossFlux_SibCASA(self, start_time, end_time, region):
        """
        Reads the GPP or RH from Ivar's SiB-CASA monthly files, for use as a proxy for NEE error later
        """
        var_name = self.rcf.get('emission.CO2_nat.error.proxy') # should be GPP or resp
        err_factor = self.rcf.get('emission.CO2_nat.error.proxy.factor', 'float')

        # what are the year/month tuples within this time window?
        time_windows = []
        cur_date = start_time
        t1 = start_time
        while cur_date < end_time:
            if cur_date.month != t1.month: # has crossed over a month boundary
                t2 = cur_date
                time_windows.append((t1,t2))
                t1 = t2
            cur_date += timedelta(days=1)
        time_windows.append((t1, end_time))
        # I already know that the emission is on a 180x360 grid, at 3 hourly resolution
        total_emis = np.zeros((180,360), np.float64)
        total_time = 0.0
        dt_per_step = 180.0 * 60.0 # number of seconds in 3 hours
        sibcasa_dir = self.rcf.get('emission.CO2_nat.sibcasa.dir')

        for t1, t2 in time_windows:
            file_name = os.path.join(sibcasa_dir, t1.strftime("biofireparams_sibcasa_ei_%Y%m.nc"))
            orig_date = datetime(t1.year, t1.month, 1, 0, 0, 0)

            with my_Dataset(file_name, 'r') as fid:
                all_dates = [orig_date + timedelta(hours=3*i+1.5) for i in fid.variables['time'][:]]
                valid_idx = np.array([i for i,d in enumerate(all_dates) if t1 < d < t2])
                # If (t1, t2) contains Feb 29 on a leap year, we need to repeat Feb 28, because SiB CASA does not have leap years.
                if isleap(t1.year) and t1 <= datetime(t1.year, 2, 29) and t2 > datetime(t1.year, 2, 29):
                    # Find the indices which fall inside Feb 28
                    extra_idx = np.array([i for i,d in enumerate(all_dates) if datetime(t1.year, 2, 28) < d < datetime(t1.year, 2, 29)])
                    valid_idx = np.concatenate((valid_idx, extra_idx)).astype(np.int32) # concatenate returns float if one array is size zero

                gross_flux = np.sum(dt_per_step * fid.variables[var_name][:][valid_idx], axis=0) # in mol C/m^2
            total_emis += self.molar_masses['CO2'] * 1.0E-3 * gross_flux # in Kg CO2/m^2
            total_time += (t2-t1).total_seconds()

        # Coarsen for the region
        ip_lats = np.linspace(-90., 90., 181)
        ip_lons = np.linspace(-180., 180., 361)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_emis,False) # in Kg CO2/gridbox
        return err_factor * np.abs(return_arr/total_time) # in Kg CO2/gridbox/sec

    def readFireFlux_GFED4(self, start_time, region):
        # Read Ivar's GFED4 flux
        # The files do not have an extra day in February for leap years, so if start_time is Feb 29 in some leap
        # year, read the flux for Feb 28 by setting back start_time by one day.
        if isleap(start_time.year) and start_time.month == 2 and start_time.day == 29:
            start_time = start_time - timedelta(days=1)

        sibcasa_dir = self.rcf.get('emission.CO2_nat.sibcasa.dir')
        file_name = os.path.join(sibcasa_dir, start_time.strftime("biofireparams_sibcasa_ei_%Y%m.nc"))
        orig_date = datetime(start_time.year, start_time.month, 1, 0, 0, 0)
        if file_name != self.current_files['fire']:
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['fire'] = fid.variables['bb'][:]
                self.current_dates['fire'] = [orig_date + timedelta(hours=3*i) for i in fid.variables['time'][:]]
            self.current_files['fire'] = file_name
        # find the index of the time dimension which would yield start_time
        time_in_month = start_time - orig_date
        cat_granularity_sec = self.rcf.get('%s.%s.source.resolution.temporal'%(self.tracer, 'terrestrial flux'), 'int')
        # cat_granularity = timedelta(seconds=cat_granularity_sec)
        idx = int(time_in_month.total_seconds())//cat_granularity_sec
        if start_time != self.current_dates['fire'][idx]:
            sys.stderr.write('Index inside month does not match date/time\n')
            raise
        # Emission is in moles CO2/m^2/sec, convert to Kg CO2/gridbox/sec
        emis = self.molar_masses['CO2'] * 1.0E-3 * self.current_emis['fire'][idx] # Kg CO2/m^2/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec
        return return_arr

    def readFireFlux_Schoemann(self, start_time, region, fire_filename):
        # Read GFAS or FINN CO2 flux regridded by Eva Schoemann
        if not 'eschoema_emis' in dir(self):
            self.eschoema_emis = {}

        base_name = os.path.basename(fire_filename)
        if not base_name in self.eschoema_emis:
            with my_Dataset(fire_filename, 'r') as fid:
                self.eschoema_emis[base_name] = {
                    'emis': fid.variables['fire'][:],
                    'origin': datetime.strptime(getattr(fid.variables['time'], 'units'), 'days since %Y-%m-%d %H:%M:%S.0'),
                    'first index': fid.variables['time'][0], # time index of first element
                    }

        dt = start_time - self.eschoema_emis[base_name]['origin']
        time_index = dt.days - self.eschoema_emis[base_name]['first index']

        emis = self.eschoema_emis[base_name]['emis'][time_index] # kg CO2/m^2/s
        nlat, nlon = emis.shape
        emis = np.roll(emis, nlon//2, axis=1)
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec
        return return_arr

    def readFireFlux_FINN_ES(self, start_time, region):
        finn_filename = self.rcf.get('emission.CO2.FINN.file')
        return self.readFireFlux_Schoemann(start_time, region, finn_filename)

    def readFireFlux_GFAS_ES(self, start_time, region):
        gfas_filename = self.rcf.get('emission.CO2.GFAS.file')
        return self.readFireFlux_Schoemann(start_time, region, gfas_filename)

    def readFireFlux_GFED41s_daily(self, start_time, region):
        if not 'gfed4_emis_factors' in dir(self):
            self.gfed4_emis_factors = {}
        if not 'gfed4_cur_ym' in dir(self):
            self.gfed4_cur_ym = None

        if len(self.gfed4_emis_factors.keys()) == 0:
            file_name = self.rcf.get('GFED41s.emission_factors')
            subs_types = [s.strip() for s in self.rcf.get('GFED41s.subs_types').split()]
            self.parseGFED4EmisFactors(file_name, subs_types) # grams tracer/Kg dry matter

        total_emis = 0.0
        gfed_file = start_time.strftime(self.rcf.get('GFED41s.dry_matter.file'))
        with h5py.File(gfed_file, 'r') as fid:
            dm_var = start_time.strftime('/emissions/%m/DM')
            day_frac_var = start_time.strftime('/emissions/%m/daily_fraction/day_%-d')
            for source in self.gfed4_emis_factors.keys():
                part_var = os.path.join(start_time.strftime('/emissions/%m/partitioning'), 'DM_%s'%source)
                source_contrib = fid[dm_var][:] * fid[day_frac_var][:] * fid[part_var][:] * self.gfed4_emis_factors[source]
                # gCO2/m^2/day = Kg DM/m^2/month  frac. on this day      frac. from source   g CO2/Kg DM
                total_emis = total_emis + source_contrib

        total_emis = total_emis/86400.0/1000.0 # Kg CO2/m^2/sec
        # GFED grid cells start at the north pole, so flip
        total_emis = np.flipud(total_emis)

        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in Kg CO2/grid cell/sec
        return return_arr

    def readOceFlux(self, start_time, region):
        granularity = timedelta(seconds = self.rcf.get('CO2.oceanic flux.source.resolution.temporal', 'int'))
        consolidated_dir = self.rcf.get('consolidated.flux.output.dir')
        consolidated_oce_dir = self.rcf.get('consolidated.oce.flux.dir', default=consolidated_dir)
        file_name = os.path.join(consolidated_oce_dir, start_time.strftime("flux_%Y%m.nc"))
        if file_name != self.current_files['ocean']:
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['ocean'] = fid.variables['ocn_flux_opt'][:]
                self.current_dates['ocean'] = [datetime(*d) for d in fid.variables['date_components'][:]]
            self.current_files['ocean'] = file_name
        # find the index of the time dimension which would yield start_time
        time_in_month = start_time - datetime(start_time.year, start_time.month, 1, 0, 0, 0)
        idx = int(time_in_month/granularity)
        if start_time + granularity/2 != self.current_dates['ocean'][idx]:
            raise RuntimeError('Index inside month does not match date/time')
        emis = self.molar_masses['CO2'] * 1.0E-3 * self.current_emis['ocean'][idx] # Kg CO2/m^2/sec
        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec
        return return_arr

    def MiCASA_flux_3hourly(self, start_time, region, var_name):
        if 'micasa_cur_day' not in dir(self):
            self.micasa_cur_day = {}

        if var_name not in self.micasa_cur_day:
            self.micasa_cur_day[var_name] = {'day': None, 'flux': None}

        today = start_time.date()
        if today != self.micasa_cur_day[var_name]['day']:
            file_name = start_time.strftime(self.rcf.get('MiCASA.CO2.3hourly.pattern'))
            with my_Dataset(file_name, 'r') as fid:
                flux = (self.molar_masses['CO2']/self.molar_masses['C']) * fid.variables[var_name][:] # time x lat x lon, kg CO2/m^2/s
            self.micasa_cur_day[var_name] = {'day': today, 'flux': flux}

        ntime, nlat, nlon = self.micasa_cur_day[var_name]['flux'].shape
        minutes_per_day = (24*60)//ntime
        itime = (start_time.hour*60+start_time.minute)//minutes_per_day

        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(
            ip_lats,ip_lons,op_lats,op_lons,
            self.micasa_cur_day[var_name]['flux'][itime],False) # in Kg CO2/gridbox/sec

        return return_arr

    def MiCASA_flux_aggregate_daily(self, start_time, end_time, region, var_name):
        # if there is one file per day, return the aggregate flux between start_time and end_time
        daily_file_pattern = self.rcf.get('MiCASA.CO2.daily.pattern')
        cur_time = start_time
        num_day = 0
        flux = 0.0
        while cur_time < end_time:
            file_name = cur_time.strftime(daily_file_pattern)
            with my_Dataset(file_name, 'r') as fid:
                flux += (self.molar_masses['CO2']/self.molar_masses['C']) * fid.variables[var_name][:].mean(axis=0) # kg CO2/m^2/s
            num_day += 1
            cur_time += timedelta(days=1)
        flux = flux/num_day # in kg CO2/m^2/s

        nlat,nlon = flux.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def MiCASA_FluxSum(self, start_time, end_time, region):
        err_var = self.rcf.get('CO2.NEE.error.proxy')
        err_scale = self.rcf.get('CO2.NEE.error.proxy.factor', 'float')
        return err_scale * np.abs(self.MiCASA_flux_aggregate_daily(start_time, end_time, region, err_var))

    def MiCASA_NEE(self, start_time, region):
        return self.MiCASA_flux_3hourly(start_time, region, 'NEE')

    def MiCASA_burn(self, start_time, end_time, region):
        fire = self.MiCASA_flux_aggregate_daily(start_time, end_time, region, 'FIRE')
        fuel = self.MiCASA_flux_aggregate_daily(start_time, end_time, region, 'FUEL')
        return fire+fuel

    def LoFi_flux_3hourly(self, start_time, region, var_name):
        if 'lofi_cur_month' not in dir(self):
            self.lofi_cur_month = {}

        if var_name not in self.lofi_cur_month:
            self.lofi_cur_month[var_name] = {'month': None, 'flux': None}

        ym_tuple = (start_time.year, start_time.month)
        if ym_tuple != self.lofi_cur_month[var_name]['month']:
            file_name = start_time.strftime(self.rcf.get('emission.CO2.LoFi.3hourly.flux.pattern'))
            with my_Dataset(file_name, 'r') as fid:
                flux = 1.0E3 * fid.variables[var_name][:]/12.0 # ndays x nlat x nlon, in moles C/m^2/s
            # Since this flux is on the annoying MERRA grid, we need to create a new array where at least the
            # longitudes begin and end on the international date line.
            nhours, nlat, nlon = flux.shape
            self.lofi_cur_month[var_name]['flux'] = np.zeros((nhours, nlat, nlon+1), flux.dtype)
            self.lofi_cur_month[var_name]['flux'][:,:,:nlon] = flux
            self.lofi_cur_month[var_name]['flux'][:,:,nlon] = flux[:,:,0] # the flux to the west of the ILD, half a pixel wide
            del flux
            self.lofi_cur_month[var_name]['month'] = ym_tuple

        seconds_in_month = int((start_time - datetime(start_time.year, start_time.month, 1)).total_seconds())
        ihour = seconds_in_month//10800
        input_flux = self.lofi_cur_month[var_name]['flux'][ihour] * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/m^2/s
        nlat, nlon = input_flux.shape

        dlat = 180.0/(nlat-1) # in the bulk of the grid
        dlon = 360.0/(nlon-1) # in the bulk of the grid
        ip_lats = np.zeros(nlat+1, dtype=np.float64)
        ip_lons = np.zeros(nlon+1, dtype=np.float64)
        ip_lats[1:nlat] = np.linspace(-90.0+dlat/2., 90.0-dlat/2., nlat-1)
        ip_lats[0] = -90.0
        ip_lats[nlat] = 90.0
        ip_lons[1:nlon] = np.linspace(-180.0+dlon/2., 180.0-dlon/2., nlon-1)
        ip_lons[0] = -180.0
        ip_lons[nlon] = 180.0
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_fluxes(ip_lats,ip_lons,op_lats,op_lons,input_flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def LoFi_flux_daily(self, start_time, region, var_name):
        if 'lofi_cur_year' not in dir(self):
            self.lofi_cur_year = {}

        if var_name not in self.lofi_cur_year:
            self.lofi_cur_year[var_name] = {'year': None, 'flux': None}

        if start_time.year != self.lofi_cur_year[var_name]['year']:
            file_name = start_time.strftime(self.rcf.get('emission.CO2.LoFi.daily.flux.pattern'))
            with my_Dataset(file_name, 'r') as fid:
                flux = 1.0E3 * fid.variables[var_name][:]/12.0 # ndays x nlat x nlon, in moles C/m^2/s
            # Since this flux is on the annoying MERRA grid, we need to create a new array where at least the
            # longitudes begin and end on the international date line.
            ndays, nlat, nlon = flux.shape
            self.lofi_cur_year[var_name]['flux'] = np.zeros((ndays, nlat, nlon+1), flux.dtype)
            self.lofi_cur_year[var_name]['flux'][:,:,:nlon] = flux
            self.lofi_cur_year[var_name]['flux'][:,:,nlon] = flux[:,:,0] # the flux to the west of the ILD, half a pixel wide
            del flux
            self.lofi_cur_year[var_name]['year'] = start_time.year

        iday = start_time.timetuple().tm_yday - 1
        input_flux = self.lofi_cur_year[var_name]['flux'][iday] * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/m^2/s
        nlat, nlon = input_flux.shape

        dlat = 180.0/(nlat-1) # in the bulk of the grid
        dlon = 360.0/(nlon-1) # in the bulk of the grid
        ip_lats = np.zeros(nlat+1, dtype=np.float64)
        ip_lons = np.zeros(nlon+1, dtype=np.float64)
        ip_lats[1:nlat] = np.linspace(-90.0+dlat/2., 90.0-dlat/2., nlat-1)
        ip_lats[0] = -90.0
        ip_lats[nlat] = 90.0
        ip_lons[1:nlon] = np.linspace(-180.0+dlon/2., 180.0-dlon/2., nlon-1)
        ip_lons[0] = -180.0
        ip_lons[nlon] = 180.0
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_fluxes(ip_lats,ip_lons,op_lats,op_lons,input_flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def LoFi_ocean(self, start_time, region):
        return self.LoFi_flux_daily(start_time, region, 'emco2ocn')

    def LoFi_fossil(self, start_time, region):
        return self.LoFi_flux_daily(start_time, region, 'emco2ff')

    def LoFi_fire(self, start_time, region):
        return self.LoFi_flux_daily(start_time, region, 'emco2bb')

    def LoFi_NEE_3hourly(self, start_time, region):
        return self.LoFi_flux_3hourly(start_time, region, 'emco2nep')

    def LoFi_flux_aggregate_daily(self, start_time, end_time, region):
        var_name = self.rcf.get('CO2.NEE.error.variable')
        err_scale = self.rcf.get('CO2.NEE.error.scale', 'float')

        cur_date = start_time
        flux_err = 0.0
        num_days = 0.0
        while cur_date < end_time:
            flux_err += self.LoFi_flux_daily(cur_date, region, var_name)
            num_days += 1.0
            cur_date += timedelta(days=1)

        flux_err = err_scale*flux_err/num_days
        return flux_err

    def Read_LoFI_clim_scaling(self):
        self.lofi_clim_scaling_dict = {}

        if self.rcf.get('LoFI.CO2.climatology.year_specific.scaling', 'bool', default=True):
            file_name = self.rcf.get('LoFI.CO2.climatology.year_scaling.file')
            with my_Dataset(file_name, 'r') as fid:
                for y,s in zip(fid.variables['year'][:], fid.variables['sink_scaling'][:]):
                    self.lofi_clim_scaling_dict[int(y)] = s

        else:
            for year in range(1900,2100):
                self.lofi_clim_scaling_dict[year] = 1.0

    def LoFI_climatology_hourly(self, start_time, region, var_name, daily_avg=False):
        if 'lofi_cur_day' not in dir(self):
            self.lofi_cur_day = {}

        if var_name not in self.lofi_cur_day:
            self.lofi_cur_day[var_name] = {'day': None, 'flux': None}

        if 'lofi_clim_scaling_dict' not in dir(self):
            self.Read_LoFI_clim_scaling()

        if start_time.timetuple().tm_yday != self.lofi_cur_day[var_name]['day']:
            file_pattern = self.rcf.get('LoFI.CO2.climatology.hourly.file')
            file_name = start_time.strftime(file_pattern)
            with my_Dataset(file_name, 'r') as fid:
                flux = (self.molar_masses['CO2'] * 1.0E-3*1000.0/12.) * fid.variables[var_name][:] # kg CO2/m^2/s
            # add the extra longitude strip
            nsteps, nlat, nlon = flux.shape
            self.lofi_cur_day[var_name]['flux'] = np.zeros((nsteps, nlat, nlon+1), flux.dtype)
            self.lofi_cur_day[var_name]['flux'][:,:,:nlon] = flux
            self.lofi_cur_day[var_name]['flux'][:,:,nlon] = flux[:,:,0] # the flux to the west of the ILD, half a pixel wide
            del flux
            self.lofi_cur_day[var_name]['day'] = start_time.timetuple().tm_yday

        if daily_avg:
            flux = self.lofi_clim_scaling_dict[start_time.year] * self.lofi_cur_day[var_name]['flux'].mean(axis=0)
        else:
            nsteps = self.lofi_cur_day[var_name]['flux'].shape[0]
            minutes_per_step = 1440//nsteps
            minutes_in_day = start_time.hour*60 + start_time.minute
            time_index = minutes_in_day//minutes_per_step
            flux = self.lofi_clim_scaling_dict[start_time.year] * self.lofi_cur_day[var_name]['flux'][time_index]

        nlat, nlon = flux.shape

        dlat = 180.0/(nlat-1) # in the bulk of the grid
        dlon = 360.0/(nlon-1) # in the bulk of the grid
        ip_lats = np.zeros(nlat+1, dtype=np.float64)
        ip_lons = np.zeros(nlon+1, dtype=np.float64)
        ip_lats[1:nlat] = np.linspace(-90.0+dlat/2., 90.0-dlat/2., nlat-1)
        ip_lats[0] = -90.0
        ip_lats[nlat] = 90.0
        ip_lons[1:nlon] = np.linspace(-180.0+dlon/2., 180.0-dlon/2., nlon-1)
        ip_lons[0] = -180.0
        ip_lons[nlon] = 180.0
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_fluxes(ip_lats,ip_lons,op_lats,op_lons,flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def LoFI_climatology_daily(self, start_time, end_time, region, var_name):
        if 'lofi_clim_scaling_dict' not in dir(self):
            self.Read_LoFI_clim_scaling()

        file_pattern = self.rcf.get('LoFI.CO2.climatology.daily.file')

        total_flux = 0.0
        num_days = 0.0
        cur_date = start_time
        while cur_date < end_time:
            file_name = cur_date.strftime(file_pattern)
            with my_Dataset(file_name, 'r') as fid:
                total_flux += self.lofi_clim_scaling_dict[cur_date.year] * fid.variables[var_name][:]
            num_days += 1.0
            cur_date += timedelta(days=1)

        total_flux = total_flux/num_days
        total_flux = (self.molar_masses['CO2'] * 1.0E-3*1000.0) * (total_flux/12.) # kg CO2/m^2/s

        nlat, nlon = total_flux.shape
        flux = np.zeros((nlat, nlon+1), np.float64)
        flux[:,:nlon] = total_flux
        flux[:,nlon] = total_flux[:,0]

        dlat = 180.0/(nlat-1) # in the bulk of the grid
        dlon = 360.0/nlon # in the bulk of the grid
        ip_lats = np.zeros(nlat+1, dtype=np.float64)
        ip_lons = np.zeros(nlon+2, dtype=np.float64)
        ip_lats[1:nlat] = np.linspace(-90.0+dlat/2., 90.0-dlat/2., nlat-1)
        ip_lats[0] = -90.0
        ip_lats[nlat] = 90.0
        ip_lons[1:nlon+1] = np.linspace(-180.0+dlon/2., 180.0-dlon/2., nlon)
        ip_lons[0] = -180.0
        ip_lons[nlon+1] = 180.0
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_fluxes(ip_lats,ip_lons,op_lats,op_lons,flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def LoFI_clim_ocean(self, start_time, region):
        return self.LoFI_climatology_daily(start_time, start_time+timedelta(days=1), region, 'emco2ocn')

    def LoFI_clim_NEE(self, start_time, region):
        return self.LoFI_climatology_hourly(start_time, region, 'emco2nep')

    def LoFI_clim_BB(self, start_time, region):
        return self.LoFI_climatology_daily(start_time, start_time+timedelta(days=1), region, 'emco2bb')

    def LoFI_clim_grossflux(self, start_time, end_time, region):
        var_name = self.rcf.get('CO2.NEE.error.proxy')
        if not var_name in ['emco2gpp', 'emco2hr']:
            raise RuntimeError('Proxy variable must be one of emco2gpp or emco2hr')

        if var_name == 'emco2hr':
            gross_flux = self.LoFI_climatology_daily(start_time, end_time, region, var_name)
        elif var_name == 'emco2gpp':
            gross_flux = 0.0
            num_days = 0.0
            cur_date = start_time
            while cur_date < end_time:
                gross_flux += self.LoFI_climatology_hourly(cur_date, region, var_name, daily_avg=True)
                num_days += 1.0
                cur_date += timedelta(days=1)
            gross_flux = gross_flux/num_days

        scale = self.rcf.get('CO2.NEE.error.proxy.factor', 'float')
        return scale * np.abs(gross_flux)

    def AOML_ocean(self, start_time, end_time, region):
        # monthly fluxes in annual files
        ovlap_dict = self.makeOverlap(start_time, end_time, 'month')
        aoml_file_pattern = self.rcf.get('CO2.AOML.file_pattern')

        mean_flux = 0.0
        for (year,month), frac in ovlap_dict.items():
            jd = datetime(year,month,1)
            file_name = jd.strftime(aoml_file_pattern)
            with my_Dataset(file_name, 'r') as fid:
                flux = fid.variables['exchange'][month-1] # nlat x nlon, kg C/m^2/s
            mean_flux = mean_flux + (self.molar_masses['CO2']/self.molar_masses['C']) * frac*flux # convert to kg CO2

        # mean_flux is in kg CO2/m^2/s, perfect!
        nlat, nlon = mean_flux.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,mean_flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def Read_CT2016_prior(self, start_time, region, variant):
        # CT2016 priors, and most CT priors at this point, come in one single file per variant. E.g., for CT2016, the SiB CASA GFED4 variant is
        # called CT2016.prior_b4_3hrly.nc, with 47488 time steps, and a single variable called 'b4' with the flux. To save time repeatedly
        # opening and closing, we will read one year at a time from that file.
        if variant not in self.ct2016_cur_year:
            self.ct2016_cur_year[variant] = {'year': None, 'flux': None}

        if start_time.year != self.ct2016_cur_year[variant]['year']:
            dir_name = self.rcf.get('carbontracker.prior.folder')
            file_name = os.path.join(dir_name, 'CT2016.prior_%s_3hrly.nc'%variant)
            # file starts from 2000-01-01, in 3-hourly increments
            num_days_elapsed = (datetime(start_time.year,1,1) - datetime(2000,1,1)).days
            time_index_start = num_days_elapsed * 8
            num_days_in_year = 365 + int(isleap(start_time.year))
            time_index_end = time_index_start + 8*num_days_in_year
            with my_Dataset(file_name, 'r') as fid:
                self.ct2016_cur_year[variant]['flux'] = fid.variables[variant][time_index_start:time_index_end] # mol C/m^2/s
            self.ct2016_cur_year[variant]['year'] = start_time.year

        seconds_elapsed = (start_time - datetime(start_time.year,1,1)).total_seconds()
        time_index = int(seconds_elapsed)//10800
        input_flux = self.ct2016_cur_year[variant]['flux'][time_index] * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/m^2/sec
        nlat, nlon = input_flux.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,input_flux,False) # in Kg CO2/gridbox/sec
        return return_arr

    def Read_CT_2016_flux_oce(self, start_time, region):
        return self.Read_CT2016_prior(start_time, region, self.rcf.get('carbontracker.prior.ocean.variant'))

    def Read_CT_2016_flux_bio(self, start_time, region):
        return self.Read_CT2016_prior(start_time, region, self.rcf.get('carbontracker.prior.land.variant'))

    def Read_CT_2016_flux_fire(self, start_time, region):
        return self.Read_CT2016_prior(start_time, region, self.rcf.get('carbontracker.prior.fire.variant'))

    def Read_CT_2016_flux_fossil(self, start_time, region):
        return self.Read_CT2016_prior(start_time, region, self.rcf.get('carbontracker.prior.fossil.variant'))

    def Read_CT_Poste_Flux(self, start_time, region, var_name, **kwargs):
        ct_file_patt = self.rcf.get('carbontracker.output.file.pattern')
        file_name = start_time.strftime(ct_file_patt)

        # There are eight steps in a day, which index to read?
        it = start_time.hour//3

        with my_Dataset(file_name, 'r') as fid:
            emis = fid.variables[var_name][it] # mol/m^2/s

        if 'add_var' in kwargs:
            add_var_name = kwargs['add_var']
            if add_var_name not in self.additional_vars:
                self.additional_vars[add_var_name] = {'fname': None, 'emis': None}
            file_name = start_time.strftime(self.rcf.get('carbontracker.addition.file.pattern'))
            if file_name != self.additional_vars[add_var_name]['fname']:
                with my_Dataset(file_name, 'r') as fid:
                    self.additional_vars[add_var_name]['emis'] = fid.variables[add_var_name][:] # mol/m^2/s, sums up to 1 TgC/year globally
                self.additional_vars[add_var_name]['fname'] = file_name
            emis = emis + kwargs['TgC'] * self.additional_vars[add_var_name]['emis']

        emis = emis * self.molar_masses['CO2'] * 1.0E-3 # Kg CO2/m^2/sec
        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec
        return return_arr

    def ReadCTFlux_oce(self, start_time, region):
        try:
            add_tgc = self.rcf.get('CO2.oceanic flux.add_to_total', 'float')
            add_var = self.rcf.get('CO2.oceanic flux.multiplier_var')
            return self.Read_CT_Poste_Flux(start_time, region, 'ocn_flux_opt', add_var=add_var, TgC=add_tgc)
        except KeyError:
            return self.Read_CT_Poste_Flux(start_time, region, 'ocn_flux_opt')

    def ReadCTFlux_bio(self, start_time, region):
        try:
            add_tgc = self.rcf.get('CO2.biosphere flux.add_to_total', 'float')
            add_var = self.rcf.get('CO2.biosphere flux.multiplier_var')
            return self.Read_CT_Poste_Flux(start_time, region, 'bio_flux_opt', add_var=add_var, TgC=add_tgc)
        except KeyError:
            return self.Read_CT_Poste_Flux(start_time, region, 'bio_flux_opt')

    def ReadCTFlux_fossil(self, start_time, region):
        try:
            add_tgc = self.rcf.get('CO2.fossil fuel.add_to_total', 'float')
            add_var = self.rcf.get('CO2.fossil fuel.multiplier_var')
            return self.Read_CT_Poste_Flux(start_time, region, 'fossil_flux_imp', add_var=add_var, TgC=add_tgc)
        except KeyError:
            return self.Read_CT_Poste_Flux(start_time, region, 'fossil_flux_imp')

    def ReadCTFlux_fire(self, start_time, region):
        try:
            add_tgc = self.rcf.get('CO2.fire flux.add_to_total', 'float')
            add_var = self.rcf.get('CO2.fire flux.multiplier_var')
            return self.Read_CT_Poste_Flux(start_time, region, 'fire_flux_imp', add_var=add_var, TgC=add_tgc)
        except KeyError:
            return self.Read_CT_Poste_Flux(start_time, region, 'fire_flux_imp')

    def readBioFlux_CASA(self, start_time, region):
        consolidated_dir = self.rcf.get('consolidated.flux.output.dir')
        consolidated_bio_dir = self.rcf.get('consolidated.bio.flux.dir', default=consolidated_dir)
        file_name = os.path.join(consolidated_bio_dir, start_time.strftime("flux_%Y%m.nc"))
        if file_name != self.current_files['bio']:
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['bio'] = fid.variables['bio_flux_opt'][:]
                self.current_dates['bio'] = [datetime(*d) for d in fid.variables['date_components'][:]]
            self.current_files['bio'] = file_name
        # find the index of the time dimension which would yield start_time
        time_in_month = start_time - datetime(start_time.year, start_time.month, 1, 0, 0, 0)
        idx = int(time_in_month/self.granularity)
        if start_time + self.granularity/2 != self.current_dates['bio'][idx]:
            sys.stderr.write('Index inside month does not match date/time\n')
            raise
        emis = self.molar_masses['CO2'] * 1.0E-3 * self.current_emis['bio'][idx] # Kg CO2/m^2/sec
        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec
        return return_arr

    def ReadGrossFlux_GFED_CMS_Ott(self, start_time, end_time, region):
        # Reads the NPP or RH from Lesley Ott's GFED_CMS
        var_name = self.rcf.get('CO2.terrestrial flux.error.proxy') # should be NPP or RH
        err_factor = self.rcf.get('CO2.terrestrial flux.error.proxy.factor', 'float')
        file_pattern = self.rcf.get('CO2.CASA.gross_flux.pattern')

        # what are the year/month tuples within this time window?
        time_windows = []
        cur_date = start_time
        t1 = start_time
        while cur_date < end_time:
            if cur_date.month != t1.month: # has crossed over a month boundary
                t2 = cur_date
                time_windows.append((t1,t2))
                t1 = t2
            cur_date += timedelta(days=1)
        time_windows.append((t1, end_time))

        # the emissions are on a 0.5x0.5 grid, in monthly time steps
        total_flux = np.zeros((360, 720), np.float64)
        for t1, t2 in time_windows:
            file_name = t1.strftime(file_pattern)
            with my_Dataset(file_name, 'r') as fid:
                flux = fid.variables[var_name][t1.month-1] # Kg C/m^2/mon
            num_days_in_month = monthrange(t1.year, t1.month)[1]
            num_overlapping_days = (t2-t1).total_seconds()/86400.0
            flux_this_month = flux * num_overlapping_days/num_days_in_month # KgC/m^2/period
            total_flux = total_flux + flux_this_month

        # now total_flux has the flux between start_time and end_time in KgC/period
        total_flux = (self.molar_masses['CO2']/self.molar_masses['C']) * total_flux / (end_time-start_time).total_seconds() # Kg CO2/m^2/sec
        nlat, nlon = total_flux.shape
        # Coarsen for the region
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_flux,False) # in Kg CO2/gridbox
        return err_factor * np.abs(return_arr) # in Kg CO2/gridbox/sec

    def readGrossFlux_CASA(self, start_time, end_time, region):
        """
        Reads the GPP or RH from CASA monthly files, for use as a proxy for NEE error later
        """
        var_name = self.rcf.get('emission.CO2_nat.error.proxy') # should be be GPP or resp
        err_factor = self.rcf.get('emission.CO2_nat.error.proxy.factor', 'float')
        bio_flux_input_dir = self.rcf.get('emission.CO2_nat.bio.input.dir')
        bio_flux_input_file = self.rcf.get('emission.CO2_nat.bio.input.file')
        bio_file_pattern = os.path.join(bio_flux_input_dir, bio_flux_input_file)
        # what are the year/month tuples within this time window?
        time_windows = []
        cur_date = start_time
        t1 = start_time
        while cur_date < end_time:
            if cur_date.month != t1.month: # has crossed over a month boundary
                t2 = cur_date
                time_windows.append((t1,t2))
                t1 = t2
            cur_date += timedelta(days=1)
        time_windows.append((t1, end_time))
        # I already know that the emission is on a 180x360 grid, at 90 minute resolution
        total_emis = np.zeros((180,360), np.float64)
        total_time = 0.0
        dt_per_step = 90.0 * 60.0 # number of seconds in 90 minutes
        for t1, t2 in time_windows:
            file_name = t1.strftime(bio_file_pattern)
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                all_dates = [datetime(*d) for d in fid.variables['date_components'][:]]
                valid_idx = np.array([i for i,d in enumerate(all_dates) if t1 < d < t2])
                gross_flux = np.sum(dt_per_step * fid.variables[var_name][:][valid_idx], axis=0) # in mol C/m^2
            total_emis += self.molar_masses['CO2'] * 1.0E-3 * gross_flux # in Kg CO2/m^2
            total_time += (t2-t1).total_seconds()
        # Coarsen for the region
        ip_lats = np.linspace(-90., 90., 181)
        ip_lons = np.linspace(-180., 180., 361)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_emis,False) # in Kg CO2/gridbox
        return err_factor * np.abs(return_arr/total_time) # in Kg CO2/gridbox/sec

    def readFireFlux_GFED3(self, start_time, region):
        # GFED3.1 fire fluxes are given in 3-hour windows, and our granularity is also 3 hours,
        # so let's cut the charade of taking time intervals, splicing, etc.
        monthly_file = os.path.join(self.fire_flux_input_dir, start_time.strftime(self.fire_file_monthly))
        daily_file   = os.path.join(self.fire_flux_input_dir, start_time.strftime(self.fire_file_daily))
        hourly_file  = os.path.join(self.fire_flux_input_dir, start_time.strftime(self.fire_file_hourly))
        if monthly_file != self.current_files['fire']['monthly']:
            self.current_emis['fire']['monthly'] = np.flipud(np.loadtxt(monthly_file))/1000.0 # Kg CO2/m^2/month
            self.current_files['fire']['monthly'] = monthly_file
        if daily_file != self.current_files['fire']['daily']:
            with my_Dataset(daily_file, 'r') as fid:
                self.current_emis['fire']['daily'] = fid.variables['Fraction_of_Emissions'][:]
            self.current_files['fire']['daily'] = daily_file
        if hourly_file != self.current_files['fire']['hourly']:
            with my_Dataset(hourly_file, 'r') as fid:
                self.current_emis['fire']['hourly'] = fid.variables['Fraction_of_Emissions'][:]
            self.current_files['fire']['hourly'] = hourly_file
        # what is the time index within the day?
        day_idx = int((start_time - datetime(start_time.year, start_time.month, start_time.day))/self.granularity)
        fire_flux = self.current_emis['fire']['monthly'] * self.current_emis['fire']['daily'] \
            * self.current_emis['fire']['hourly'][day_idx] # Kg CO2/m^2/3 hours
        fire_flux /= self.secs_per_granule # Kg CO2/m^2/sec
        # now coarsen over regions
        nlat, nlon = fire_flux.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,fire_flux,False) # in Kg CO2/gridbox/sec
        return return_arr

    def readFireFlux_CT2013(self, start_time, region):
        """
        CT2013 uses GFED 3.1 fires. However, it uses the GFED model on CASA carbon pools. Which means that even though the
        burnt areas are going to be identical with the official GFED 3.1 release, the actual CO2 emissions might be
        different. This routine reads GFED 3.1 fire fluxes "as interpreted by CASA GFED". Note that CASA GFED only gives
        monthly fires, so there is no need to read in daily and three-hourly factors.
        """
        consolidated_dir = self.rcf.get('consolidated.flux.output.dir')
        consolidated_fire_dir = self.rcf.get('consolidated.fire.flux.dir', default=consolidated_dir)
        file_name = os.path.join(consolidated_fire_dir, start_time.strftime("flux_%Y%m.nc"))
        if file_name != self.current_files['fire']['monthly']:
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['fire']['monthly'] = fid.variables['fire_flux_imp'][:]
                self.current_dates['fire']['monthly'] = [datetime(*d) for d in fid.variables['date_components'][:]]
            self.current_files['fire']['monthly'] = file_name
        # find the index of the time dimension which would yield start_time
        time_in_month = start_time - datetime(start_time.year, start_time.month, 1, 0, 0, 0)
        idx = int(time_in_month/self.granularity)
        if start_time + self.granularity/2 != self.current_dates['fire']['monthly'][idx]:
            raise RuntimeError('Index inside month does not match date/time')
        emis = self.molar_masses['CO2'] * 1.0E-3 * self.current_emis['fire']['monthly'][idx] # Kg CO2/m^2/sec
        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec
        return return_arr

    def readFossil_regridded(self, file_name, start_time, region):
        """
        SB has regridded several fossil fuel inventories in a standard format, to create daily files with hourly resolution.
        So far the inventories thus created are ODIAC and FFDAS. This is a common routine to read those emissions. So far
        readFossil_regridded_ODIAC and readFossil_regridded_FFDAS are the two routines which call this routine. In the future,
        we might convert more inventories to the standard format and use this routine.
        """
        if file_name != self.current_files['fossil']:
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['fossil'] = fid.variables['emission'][:]
            self.current_files['fossil'] = file_name

        emis = self.current_emis['fossil'][start_time.hour]/86400.0 * (self.molar_masses['CO2'] * 1.0E-3/12.) # Kg CO2/m^2/sec
        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec

        return return_arr

    def readFossil_regridded_interval(self, fname_pattern, start_time, end_time, region):
        # Reads the same files as readFossil_regridded, but returns the mean emission over an interval
        overlap_dict = self.makeOverlap(start_time, end_time, 'day')
        total_flux = 0.0
        for ym_tuple, factor in overlap_dict.items():
            jd = datetime(ym_tuple[0], ym_tuple[1], ym_tuple[2])
            file_name = jd.strftime(fname_pattern)
            with my_Dataset(file_name, 'r') as fid:
                emis = fid.variables['emission'][:].mean(axis=0) # gC/m^2/day, daily mean
            total_flux = total_flux + factor*emis # gC/m^2/day

        total_flux = (self.molar_masses['CO2']/self.molar_masses['C']) * total_flux * 1.0e-3/86400.0 # kg CO2/m^2/s

        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = total_flux.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def readFossil_regridded_ODIAC(self, start_time, region, **kwargs):
        file_patt = self.rcf.get('emission.CO2.regridded.odiac.patt')
        if 'end_time' in kwargs:
            return self.readFossil_regridded_interval(file_patt, start_time, kwargs['end_time'], region)
        else:
            file_name = start_time.strftime(file_patt)
            return self.readFossil_regridded(file_name, start_time, region)

    def readFossil_regridded_FFDAS(self, start_time, region, **kwargs):
        file_patt = self.rcf.get('emission.CO2.regridded.ffdas.patt')
        if 'end_time' in kwargs:
            return self.readFossil_regridded_interval(file_patt, start_time, kwargs['end_time'], region)
        else:
            file_name = start_time.strftime(file_patt)
            return self.readFossil_regridded(file_name, start_time, region)

    def get_FF_flux_spread(self, start_time, end_time, region):
        fossil_spread_prefactor = self.rcf.get('emission.CO2_ff.interprior.spread', 'float', default=1.0)
        fossil_spread_conserve_total = self.rcf.get('emission.CO2_ff.error.keep_total', 'bool', default=True)

        flux_routines = self.rcf.get('emission.CO2_ff.interprior.routines').split()
        n_flux = len(flux_routines)
        # create the output array, of dimension n_flux x nlat x nlon
        nlat = self.lat_grid[region].shape[0] - 1
        nlon = self.lon_grid[region].shape[0] - 1
        flux_arr = np.zeros((n_flux, nlat, nlon), np.float64)

        for i, flux_routine in enumerate(flux_routines):
            flux_func = getattr(self, flux_routine)
            flux_arr[i] = flux_func(start_time, region, end_time=end_time) # all routines that get called must accept end_time as a keyword argument only

        # flux_arr is now in kg CO2/grid cell/sec for all the routines
        if fossil_spread_conserve_total:
            # flux_arr contains multiple fossil fuel fluxes over (start_time, end_time), in Kg CO2/gridbox.
            # We should make sure that the totals for all the fluxes are the same over the domain.
            total_flux_indiv = flux_arr.sum(axis=1).sum(axis=1) # Kg CO2/second
            total_flux_avg = total_flux_indiv.mean()
            for i in range(n_flux):
                scale = total_flux_avg/total_flux_indiv[i]
                flux_arr[i] = scale * flux_arr[i]

        flux_sigma = fossil_spread_prefactor * np.ptp(flux_arr, axis=0)

        return flux_sigma

    def readFossil_CT(self, start_time, region):
        fossil_src_granularity = self.rcf.get('CO2.fossil fuel.source.resolution.temporal', 'int')
        fossil_src_granularity = timedelta(seconds=fossil_src_granularity)
        # on Theia, self.consolidated_dir is /scratch3/BMC/co2/Sourish.Basu/tm5_inputs/fluxes/CO2/CT2013/unopt/ei-b3oifmu
        consolidated_dir = self.rcf.get('consolidated.flux.output.dir')
        consolidated_fos_dir = self.rcf.get('consolidated.fos.flux.dir', default=consolidated_dir)
        file_name = os.path.join(consolidated_fos_dir, start_time.strftime("flux_%Y%m.nc"))
        daily_cycle = self.rcf.get('%.fossil fuel.dailycycle'%self.tracer, 'bool', default=False)

        if file_name != self.current_files['fossil']:
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['fossil'] = fid.variables['fossil_flux_imp'][:]
                self.current_dates['fossil'] = [datetime(*d) for d in fid.variables['date_components'][:]]
            self.current_files['fossil'] = file_name
        # find the index of the time dimension which would yield start_time
        time_in_month = start_time - datetime(start_time.year, start_time.month, 1, 0, 0, 0)
        idx = int(time_in_month/fossil_src_granularity)
        if start_time + fossil_src_granularity/2 != self.current_dates['fossil'][idx]:
            sys.stderr.write('Index inside month does not match date/time\n')
            raise
        emis = self.molar_masses['CO2'] * 1.0E-3 * self.current_emis['fossil'][idx] # Kg CO2/m^2/sec
        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec

        if daily_cycle:
            if self.daily_factor is None:
                self.readFFScaling()

            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])) / fossil_src_granularity )
            if self.apply_weekly_fac:
                day_idx = start_time.timetuple().tm_wday
                return_arr = return_arr * self.daily_factors[region][hr_idx] * self.weekly_factors[region][day_idx]
            else:
                return_arr = return_arr * self.daily_factors[region][hr_idx]

        return return_arr

    def readFossil_Miller(self, start_time, region):
        fossil_fuel_dir = self.rcf.get('emissions.miller.output.dir')
        fossil_fuel_var = self.rcf.get('emissions.miller.fossil.var_name')
        fossil_src_granularity = self.rcf.get('CO2.fossil fuel.source.resolution.temporal', 'int')
        fossil_src_granularity = timedelta(seconds=fossil_src_granularity)
        daily_cycle = self.rcf.get('%.fossil fuel.dailycycle'%self.tracer, 'bool', default=False)

        # On zeus, fossil_fuel_dir is /scratch1/portfolios/BMC/co2/Sourish.Basu/tm5_inputs/fluxes/CO2/Miller/ct13_c14basev7c
        file_name = os.path.join(fossil_fuel_dir, start_time.strftime('%Y/%m/fossil_fluxes_1x1.nc'))
        if file_name != self.current_files['fossil']:
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['fossil'] = fid.variables[fossil_fuel_var][:]
            self.current_files['fossil'] = file_name
        # Which day does this start_time correspond to?
        i_day = start_time.day - 1
        emis = self.molar_masses['CO2'] * 1.0E-3 * self.current_emis['fossil'][i_day] # Kg CO2/m^2/sec
        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec

        if daily_cycle:
            if self.daily_factor is None:
                self.readFFScaling()

            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])) / fossil_src_granularity )
            if self.apply_weekly_fac:
                day_idx = start_time.timetuple().tm_wday
                return_arr = return_arr * self.daily_factors[region][hr_idx] * self.weekly_factors[region][day_idx]
            else:
                return_arr = return_arr * self.daily_factors[region][hr_idx]

        return return_arr

    def ReadFossilSpread_annual_av(self, start_time, end_time, region):
        file_patt = self.rcf.get('emissions.miller.annual.file.pattern')
        fossil_spread_prefactor = self.rcf.get('emission.CO2_ff.interprior.spread', 'float')
        # create the output array, of dimension 3 x nlat x nlon
        nlat = self.lat_grid[region].shape[0] - 1
        nlon = self.lon_grid[region].shape[0] - 1
        flux_arr = np.zeros((3, nlat, nlon), np.float64)
        # fluxes are stored in one file per year
        sec_per_day = 86400.0
        cur_date = start_time
        current_file = None
        while cur_date < end_time:
            file_name = cur_date.strftime(file_patt)
            if file_name != current_file:
                with my_Dataset(file_name, 'r') as fid:
                    flux_a = fid.variables['fossil_flux_imp'][0]
                    flux_b = fid.variables['fossil_flux_b'][0]
                    flux_c = fid.variables['fossil_flux_c'][0]

                nlat, nlon = flux_a.shape
                ip_lats = np.linspace(-90.,90.,nlat+1)
                ip_lons = np.linspace(-180.,180.,nlon+1)
                op_lats = self.lat_grid[region]
                op_lons = self.lon_grid[region]
                flux_a = self.molar_masses['CO2'] * 1.0E-3 * redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,flux_a,False) # in Kg CO2/gridbox/sec
                flux_b = self.molar_masses['CO2'] * 1.0E-3 * redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,flux_b,False) # in Kg CO2/gridbox/sec
                flux_c = self.molar_masses['CO2'] * 1.0E-3 * redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,flux_c,False) # in Kg CO2/gridbox/sec

                current_file = file_name

            flux_arr[0] += (flux_a * sec_per_day)
            flux_arr[1] += (flux_b * sec_per_day)
            flux_arr[2] += (flux_c * sec_per_day)

            cur_date += timedelta(days=1)

        # flux_arr contains the three fossil fuel fluxes over (start_time, end_time), in Kg CO2/gridbox. We should make sure that the totals
        # for flux_a, flux_b and flux_c are the same over the domain.
        total_flux_indiv = flux_arr.sum(axis=1).sum(axis=1)
        total_flux_avg = total_flux_indiv.mean()
        for i in range(3):
            scale = total_flux_avg/total_flux_indiv[i]
            flux_arr[i] = scale * flux_arr[i]

        # convert to Kg CO2/gridbox/sec
        total_seconds = (end_time-start_time).total_seconds()
        flux_arr = flux_arr/total_seconds # now in Kg CO2/gridbox/sec
        flux_sigma = fossil_spread_prefactor * np.ptp(flux_arr, axis=0)
        del flux_arr
        return flux_sigma

    def readFossilSpread(self, start_time, end_time, region):
        """
        For a given zoom region, read the spread in fossil fuel fluxes between Miller FF, Odiac, and Miller FF with
        Vulcan pattern. This will serve as a proxy for grid-scale FF flux error.
        """
        emis_miller_file_pattern = self.rcf.get('emissions.miller.file.pattern')
        input_dir = self.rcf.get('emissions.miller.output.dir') # this is where the monthly fluxes are
        fossil_spread_prefactor = self.rcf.get('emission.CO2_ff.interprior.spread', 'float', default=1.0)
        fossil_spread_conserve_total = self.rcf.get('emission.CO2_ff.error.keep_total', 'bool', default=True)

        # create the output array, of dimension 3 x nlat x nlon
        nlat = self.lat_grid[region].shape[0] - 1
        nlon = self.lon_grid[region].shape[0] - 1
        flux_arr = np.zeros((3, nlat, nlon), np.float64)

        # Fluxes are stored in one file per month, with one flux array per day. So if we want, say, the flux between March 26th and April 3rd,
        # we will need to read day indices 25, 26, 27, 28, 29 and 30 from the March file, and day indices 0 and 1 from the April file. Here we
        # calculate that list of indices for each year and month required to give us the total flux between start_time and end_time.
        year_month_dict = defaultdict(list)
        cur_date = start_time
        while cur_date < end_time:
            year, month = cur_date.year, cur_date.month
            year_month_dict[(year,month)].append(cur_date.day-1)
            cur_date += timedelta(days=1)

        sec_per_day = 86400.0
        for (year,month), indices in year_month_dict.items():
            # From the above example, if year and month refers to March, then indices is [25,26,27,28,29,30]
            file_name = datetime(year, month, 1).strftime(emis_miller_file_pattern)
            # file_name = os.path.join(input_dir, "%04i"%year, "%02i"%month, "fossil_fluxes_1x1.nc")
            if not os.path.exists(file_name):
                raise RuntimeError('%s does not exist'%file_name)

            with my_Dataset(file_name, 'r') as fid:
                nlat = len(fid.dimensions['lat'])
                nlon = len(fid.dimensions['lon'])
                flux_a = fid.variables['flux_a'][:] # all fluxes in mol C/m^2/sec
                flux_b = fid.variables['flux_b'][:] # all fluxes in mol C/m^2/sec
                flux_c = fid.variables['flux_c'][:] # all fluxes in mol C/m^2/sec

            # calculate total flux over the overlap period between this month and (start_time, end_time)
            tot_flux_overlap = np.zeros((3, nlat, nlon), np.float64) # in mol C/m^2, globally
            for i in indices:
                tot_flux_overlap[0] += (flux_a[i] * sec_per_day)
                tot_flux_overlap[1] += (flux_b[i] * sec_per_day)
                tot_flux_overlap[2] += (flux_c[i] * sec_per_day)

            tot_flux_overlap = self.molar_masses['CO2'] * 1.0E-3 * tot_flux_overlap # now in Kg CO2/m^2
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            for i in range(3):
                temp_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,tot_flux_overlap[i],False) # in Kg CO2/gridbox
                flux_arr[i] += temp_arr

            del flux_a, flux_b, flux_c, tot_flux_overlap, temp_arr

        if fossil_spread_conserve_total:
            # flux_arr contains the three fossil fuel fluxes over (start_time, end_time), in Kg CO2/gridbox. We should make sure that the totals
            # for flux_a, flux_b and flux_c are the same over the domain.
            total_flux_indiv = flux_arr.sum(axis=1).sum(axis=1)
            total_flux_avg = total_flux_indiv.mean()
            for i in range(3):
                scale = total_flux_avg/total_flux_indiv[i]
                flux_arr[i] = scale * flux_arr[i]

        # convert to Kg CO2/gridbox/sec
        total_seconds = (end_time-start_time).total_seconds()
        flux_arr = flux_arr/total_seconds
        flux_sigma = fossil_spread_prefactor * np.ptp(flux_arr, axis=0)
        del flux_arr

        return flux_sigma

    def readFFScaling(self):
        fossil_src_granularity = self.rcf.get('CO2.fossil fuel.source.resolution.temporal', 'int') # seconds
        fossil_src_granularity = timedelta(seconds=fossil_src_granularity)
        daily_scale_file = self.rcf.get('CO2_ff.daily.scaling.factor')
        weekly_scale_file = self.rcf.get('CO2_ff.weekly.scaling.factor')

        with my_Dataset(daily_scale_file, 'r') as fid:
            daily_factors = fid.variables['diurnal_scale_factors'][:]
        with my_Dataset(weekly_scale_file, 'r') as fid:
            weekly_factors = fid.variables['weekly_scale_factors'][:]

        # need to coarsen them down to zoom regions, first the daily factors
        nlat, nlon, nhours = daily_factors.shape
        src_lat_grid = np.linspace(-90., 90., nlat+1)
        src_lon_grid = np.linspace(-180., 180., nlon+1)
        dlat_src = 180.0/nlat
        dlon_src = 360.0/nlon
        self.daily_factors = {}
        for region in self.zoom_regions_names:
            dlat_dst = (self.zoom_info[region]['yend']-self.zoom_info[region]['ybeg'])/self.zoom_info[region]['jm']
            dlon_dst = (self.zoom_info[region]['xend']-self.zoom_info[region]['xbeg'])/self.zoom_info[region]['im']
            lat_mul = int(dlat_dst/dlat_src)
            lon_mul = int(dlon_dst/dlon_src)
            i_beg = src_lon_grid.searchsorted(self.zoom_info[region]['xbeg'])
            i_end = src_lon_grid.searchsorted(self.zoom_info[region]['xend'])
            j_beg = src_lat_grid.searchsorted(self.zoom_info[region]['ybeg'])
            j_end = src_lat_grid.searchsorted(self.zoom_info[region]['yend'])
            daily_fac_subarr = daily_factors[j_beg:j_end, i_beg:i_end, :]
            daily_fac_reg = np.zeros((nhours, self.zoom_info[region]['jm'], self.zoom_info[region]['im']), np.float64)
            for hr in range(nhours):
                for j in range(self.zoom_info[region]['jm']):
                    for i in range(self.zoom_info[region]['im']):
                        daily_fac_reg[hr,j,i] = \
                            np.sum(daily_fac_subarr[j*lat_mul:(j+1)*lat_mul,i*lon_mul:(i+1)*lon_mul,hr])
            # The daily factors are still over 24 hours, need to reduce them to fossil_src_granularity
            daily_fac_res = timedelta(hours=24)/nhours
            hr_mul = int(fossil_src_granularity/daily_fac_res)
            num_steps_per_day = int(timedelta(hours=24)/fossil_src_granularity)
            self.daily_factors[region] = np.zeros((num_steps_per_day,daily_fac_reg.shape[1],daily_fac_reg.shape[2]), np.float64)
            for hr in range(num_steps_per_day):
                self.daily_factors[region][hr,:,:] = np.sum(daily_fac_reg[hr*hr_mul:(hr+1)*hr_mul,:,:], axis=0)
            # Now normalize so that if the emission at each time step is the same, the factors are all one
            sum_of_factors = np.sum(self.daily_factors[region], axis=0)
            for hr in range(num_steps_per_day):
                self.daily_factors[region][hr,:,:] = num_steps_per_day * self.daily_factors[region][hr,:,:]/sum_of_factors
        # now the weekly factors
        # WARNING : Ray Nassar told me that the time dimension of the weekly scaling factors does not reflect
        # WARNING : the UTC weekday. So, the first temporal element for each pixel is the scaling to be applied
        # WARNING : on Monday for that pixel. Currently, I am checking the day of week of the UTC date, and
        # WARNING : applying the scaling factor for that day. This needs to be changed. But there is no simple
        # WARNING : way of doing that. The problem is that when it's 00:30 UTC Monday, over N America the scaling
        # WARNING : factor for Sunday should be applied. However, when it's 22:00 UTC Monday, over N America the
        # WARNING : scaling factor for Monday should be applied. So there needs to be one scaling factor array
        # WARNING : per time step within a day. This is too much effort for something that Ray says doesn't matter
        # WARNING : very much, i.e., the day of week variation is much smaller than the hour of day variation.
        # WARNING : So for now, I'll just not use the day of week scaling.
        nlat, nlon, ndays = weekly_factors.shape
        src_lat_grid = np.linspace(-90., 90., nlat+1)
        src_lon_grid = np.linspace(-180., 180., nlon+1)
        dlat_src = 180.0/nlat
        dlon_src = 360.0/nlon
        self.weekly_factors = {}
        for region in self.zoom_regions_names:
            dlat_dst = (self.zoom_info[region]['yend']-self.zoom_info[region]['ybeg'])/self.zoom_info[region]['jm']
            dlon_dst = (self.zoom_info[region]['xend']-self.zoom_info[region]['xbeg'])/self.zoom_info[region]['im']
            lat_mul = int(dlat_dst/dlat_src)
            lon_mul = int(dlon_dst/dlon_src)
            i_beg = src_lon_grid.searchsorted(self.zoom_info[region]['xbeg'])
            i_end = src_lon_grid.searchsorted(self.zoom_info[region]['xend'])
            j_beg = src_lat_grid.searchsorted(self.zoom_info[region]['ybeg'])
            j_end = src_lat_grid.searchsorted(self.zoom_info[region]['yend'])
            weekly_fac_subarr = weekly_factors[j_beg:j_end, i_beg:i_end, :]
            weekly_fac_reg = np.zeros((ndays, self.zoom_info[region]['jm'], self.zoom_info[region]['im']), np.float64)
            # Both Ray Nassar and Python consider Monday to be the first day of the week, thank God!
            for day in range(ndays):
                for j in range(self.zoom_info[region]['jm']):
                    for i in range(self.zoom_info[region]['im']):
                        weekly_fac_reg[day,j,i] = \
                            np.sum(weekly_fac_subarr[j*lat_mul:(j+1)*lat_mul,i*lon_mul:(i+1)*lon_mul,day])
            self.weekly_factors[region] = weekly_fac_reg
            # Now normalize so that if the emission in each day of week is the same, the factors are all one
            sum_of_factors = np.sum(self.weekly_factors[region], axis=0)
            for day in range(ndays):
                self.weekly_factors[region][day,:,:] = ndays * self.weekly_factors[region][day,:,:]/sum_of_factors

    def read_JunjieLiu_flux_over_interval(self, start_time, end_time, region, file_pattern, source_res, unc=False):
        # first, calculate temporal overlap of the different source periods with the specified time period
        overlap_dict = self.makeOverlap(start_time, end_time, source_res) # source_res can be 'month' or 'day'
        total_flux = 0.0
        for ym_tuple, factor in overlap_dict.items():
            if source_res == 'month':
                jd = datetime(ym_tuple[0], ym_tuple[1], 1)
            elif source_res == 'day':
                jd = datetime(ym_tuple[0], ym_tuple[1], ym_tuple[2])
            file_name = jd.strftime(file_pattern)

            with my_Dataset(file_name, 'r') as fid:
                emis = np.squeeze(fid.variables['CO2_Flux'][:])
                if unc:
                    unc_fac = fid.variables['Uncertainty'][:]
                    total_flux = total_flux + (factor*unc_fac*emis)**2
                else:
                    total_flux = total_flux + factor*emis # kg C/km^2/s
        if unc:
            total_flux = np.sqrt(total_flux)

        total_flux = (self.molar_masses['CO2']/self.molar_masses['C']) * total_flux * 1.0e-6 # kg CO2/m^2/s

        nlat, nlon = total_flux.shape
        flux = np.zeros((nlat, nlon+1), np.float64) # need to repeat one column
        flux[:,:nlon] = total_flux
        flux[:,nlon] = total_flux[:,0]

        geom = Global_Geometry(nlat, nlon, 'geos')
        ip_lats = geom['lat_edges']
        ip_lons = np.zeros(nlon+2, dtype=np.float64)
        ip_lons[:nlon+1] = geom['lon_edges']
        ip_lons[nlon+1] = 180.0
        ip_lons[0] = -180.0
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]

        return_arr = redistrib_flux.regrid_fluxes(ip_lats,ip_lons,op_lats,op_lons,flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def read_JunjieLiu_Rh(self, start_time, end_time, region, file_name):
        # Calculate Rh (heterotrophic respiration) from files provided by Junjie
        overlap_dict = self.makeOverlap(start_time, end_time, 'month') # source_res can be 'month' or 'day'
        total_flux = 0.0
        with my_Dataset(file_name, 'r') as fid:
            for ym_tuple, factor in overlap_dict.items():
                # print('%04i-%02i contributes %.3f to %s-%s'%(ym_tuple[0], ym_tuple[1], factor, start_time.strftime('%Y-%m-%d'), end_time.strftime('%Y-%m-%d')))
                time_index = (ym_tuple[0]-1901)*12 + ym_tuple[1] - 1
                gpp = np.ma.masked_outside(-fid.variables['gpp'][time_index], -900.0, 900.0) # so far in kg C/m^2/sec
                gpp = gpp.filled(0.0)
                nbe = np.ma.masked_outside(-fid.variables['nbp'][time_index], -900.0, 900.0) # so far in kg C/m^2/sec
                nbe = nbe.filled(0.0)
                resp_hetero = nbe - 0.5*gpp # assuming resp_auto = 0.5*gpp
                total_flux = total_flux + factor * resp_hetero

        total_flux = (self.molar_masses['CO2']/self.molar_masses['C']) * total_flux # kg CO2/m^2/s
        total_flux = np.abs(total_flux)

        nlat, nlon = total_flux.shape
        flux = np.zeros((nlat, nlon+1), np.float64) # need to repeat one column
        flux[:,:nlon] = total_flux
        flux[:,nlon] = total_flux[:,0]

        geom = Global_Geometry(nlat, nlon, 'geos')
        ip_lats = geom['lat_edges']
        ip_lons = np.zeros(nlon+2, dtype=np.float64)
        ip_lons[:nlon+1] = geom['lon_edges']
        ip_lons[nlon+1] = 180.0
        ip_lons[0] = -180.0
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]

        return_arr = redistrib_flux.regrid_fluxes(ip_lats,ip_lons,op_lats,op_lons,flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def read_JunjieLiu_flux_instantaneous(self, start_time, region, lowfreq_file_pattern, highfreq_file_pattern=None):
        lowfreq_file = start_time.strftime(lowfreq_file_pattern)
        if not 'jliu_lowfreq_file' in dir(self):
            self.jliu_lowfreq_file = None
        if not lowfreq_file == self.jliu_lowfreq_file:
            with my_Dataset(lowfreq_file, 'r') as fid:
                self.jliu_lowfreq_flux = (self.molar_masses['CO2']/self.molar_masses['C']) * 1.0e-6 * np.squeeze(fid.variables['CO2_Flux'][:]) # kg CO2/m^2/s
            self.jliu_lowfreq_file = lowfreq_file

        total_flux = self.jliu_lowfreq_flux

        if highfreq_file_pattern is not None:
            highfreq_file = start_time.strftime(highfreq_file_pattern)
            if not 'jliu_highfreq_file' in dir(self):
                self.jliu_highfreq_file = None
            if not highfreq_file == self.jliu_highfreq_file:
                with my_Dataset(highfreq_file, 'r') as fid:
                    self.jliu_highfreq_flux = (self.molar_masses['CO2']/self.molar_masses['C']) * 1.0e-6 * fid.variables['CO2_Flux'][:] # kg C/m^2/s
                self.jliu_highfreq_file = highfreq_file

            nsteps_per_day = self.jliu_highfreq_flux.shape[0]
            dt_file = int(timedelta(days=1).total_seconds())//nsteps_per_day
            secs_elapsed = start_time.hour*3600 + start_time.minute*60 + start_time.second
            itime = secs_elapsed//dt_file
            total_flux = total_flux + self.jliu_highfreq_flux[itime]

        nlat, nlon = total_flux.shape
        flux = np.zeros((nlat, nlon+1), np.float64) # need to repeat one column
        flux[:,:nlon] = total_flux
        flux[:,nlon] = total_flux[:,0]

        geom = Global_Geometry(nlat, nlon, 'geos')
        ip_lats = geom['lat_edges']
        ip_lons = np.zeros(nlon+2, dtype=np.float64)
        ip_lons[:nlon+1] = geom['lon_edges']
        ip_lons[nlon+1] = 180.0
        ip_lons[0] = -180.0
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]

        return_arr = redistrib_flux.regrid_fluxes(ip_lats,ip_lons,op_lats,op_lons,flux,False) # in Kg CO2/gridbox/sec

        return return_arr

    def JunjieLiu_Ocean(self, start_time, region):
        ocean_daily_file_pattern = self.rcf.get('CO2.oceanic flux.daily file.pattern')
        return self.read_JunjieLiu_flux_instantaneous(start_time, region, ocean_daily_file_pattern)

    def JunjieLiu_Ocean_err(self, start_time, end_time, region):
        ocean_monthly_file_pattern = self.rcf.get('CO2.oceanic flux.monthly file.pattern')
        return self.read_JunjieLiu_flux_over_interval(start_time, end_time, region, ocean_monthly_file_pattern, 'month', unc=True)

    def JunjieLiu_NBE(self, start_time, region):
        lowfreq_file_pattern = self.rcf.get('CO2.terrestrial flux.monthly file.pattern')
        highfreq_file_pattern = self.rcf.get('CO2.terrestrial flux.three hourly file.pattern')
        return self.read_JunjieLiu_flux_instantaneous(start_time, region, lowfreq_file_pattern, highfreq_file_pattern)

    def JunjieLiu_NBE_err(self, start_time, end_time, region):
        land_monthly_file_pattern = self.rcf.get('CO2.terrestrial flux.monthly file.pattern')
        return self.read_JunjieLiu_flux_over_interval(start_time, end_time, region, land_monthly_file_pattern, 'month', unc=True)

    def Junjie_NBE_error_from_Rh(self, start_time, end_time, region):
        tbm_file = self.rcf.get('CO2.trendy.regrided.file')
        rh_factor = self.rcf.get('CO2.NBE.error.Rh.factor', 'float')
        return rh_factor * self.read_JunjieLiu_Rh(start_time, end_time, region, tbm_file)

    def Read_CT_fossil_Miller(self, start_time, region, **kwargs):
        # kwargs may have 'end_time', in which case we will need to provide the mean flux between start_time and end_time.
        # this is for reading FF fluxes from /work/noaa/co2/input/FF/Miller. Andy makes these files from emissions that John gives him.
        miller_file_pattern = self.rcf.get('CO2.CT.fossil.Miller.pattern')
        if 'end_time' in kwargs:
            # need to return the emission over a time interval
            overlap_dict = self.makeOverlap(start_time, kwargs['end_time'], 'month') # source_res can be 'month' or 'day'
            total_flux = 0.0
            for ym_tuple, factor in overlap_dict.items():
                jd = datetime(ym_tuple[0], ym_tuple[1], 1)
                file_name = jd.strftime(miller_file_pattern)

                with my_Dataset(file_name, 'r') as fid:
                    emis = np.squeeze(fid.variables['fossil_imp'][:]) # mol C/m^2/s
                total_flux = total_flux + factor*emis # mol C/m^2/s

        else:
            file_name = start_time.strftime(miller_file_pattern)
            if file_name != self.current_files['fossil']:
                with my_Dataset(file_name, 'r') as fid:
                    self.current_emis['fossil'] = np.squeeze(fid.variables['fossil_imp'][:]) # mol C/m^2/s
                self.current_files['fossil'] = file_name

            total_flux = np.zeros_like(self.current_emis['fossil'])
            total_flux[:] = self.current_emis['fossil']

        total_flux = self.molar_masses['CO2'] * total_flux * 1.0e-3 # kg CO2/m^2/s

        # now convert to Kg CO2/gridbox/sec for this region
        nlat, nlon = total_flux.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_flux,False) # in Kg CO2/gridbox/sec

        # Do we apply the TIMES emission factors?
        if self.rcf.get('%s.fossil fuel.dailycycle'%self.tracer, 'bool') and ('end_time' not in kwargs):
            granularity_sec = self.rcf.get('%s.fossil fuel.source.resolution.temporal'%self.tracer, 'int')
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() ) // granularity_sec

            apply_weekly_fac = self.rcf.get('CO2_ff.emission.weeklycycle', 'bool', default=False)
            if apply_weekly_fac:
                day_idx = start_time.timetuple().tm_wday
                return_arr = return_arr * self.daily_factors[region][hr_idx] * self.weekly_factors[region][day_idx]
            else:
                return_arr = return_arr * self.daily_factors[region][hr_idx]

        return return_arr

class CO2_Emissions(CO2_Emission_Components):
    """
    This class assembles the biospheric and oceanic fluxes that go into making CO2_nat. The biospheric fluxes
    come from CASA GFED 3.1, and the fire fluxes from GFED 3.1, by default.
    """
    def __init__(self, StartTime, EndTime, subdir_tag=''):
        super(CO2_Emissions, self).__init__(StartTime, EndTime, subdir_tag)
        self.tracer = 'CO2'
        # Some variables to prevent reading in the same file over and over
        self.current_files = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}, 'fossil': None}
        self.current_emis = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}, 'fossil': None}
        self.current_dates = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}, 'fossil': None}

    def consolidateFluxFiles(self, start_year=2000, end_year=2012):
        """
        Andy has supplied three hourly flux files, such as
        $SCRATCH/tm5_inputs/emissions_CO2/CT2013/unopt/ei-b3oifmu/2012/11/flux1x1_201211122100_201211130000.nc
        and reading them while assembling fluxes is very slow (think of the number of files that need to be
        opened and closed). So this routine assembles all those three hourly flux files into monthly flux files
        using ncrcat. The idea is to generate a list of relevant files in the correct order and feed them to
        ncrcat with an output file name.

        The following months have problems that Andy talked about:

        09/2003
        10/2003
        11/2003
        12/2003
        01/2004

        Update 14/07/2014: He has fixed those problems, and I have updated my links and consolidated those months.
        """
        for year in range(start_year, end_year+1):
            for month in range(1,13):
                self.consolidateMonth(year, month)

    def consolidateMonth(self, year, month):
        # Helper function to consolidateFluxFiles
        dst_dir = self.rcf.get('consolidated.flux.output.dir')
        fmt = '%Y%m%d%H%M'
        dt = timedelta(hours=3)
        num_days = monthrange(year, month)[1]
        file_list = []
        for day in range(1, num_days+1):
            for hr in range(8):
                cur_date = datetime(year, month, day) + hr*dt
                next_date = cur_date + dt
                src_dir = cur_date.strftime(self.ocean_flux_input_dir)
                file_name = '_'.join(['flux1x1', cur_date.strftime(fmt), next_date.strftime(fmt)+'.nc'])
                file_name = os.path.join(src_dir, file_name)
                if not os.path.exists(file_name):
                    sys.stderr.write('File %s does not exist\n'%os.path.basename(file_name))
                    return
                file_list.append(file_name)
        dst_file = os.path.join(dst_dir, 'flux_%04i%02i.nc'%(year, month))
        if os.path.exists(dst_file):
            os.remove(dst_file)
        sbp_comm = ['ncrcat', '-h'] + file_list + [dst_file]
        print('Merging %04i/%02i'%(year, month))
        subprocess.check_call(sbp_comm)

    def readBioFireFlux(self, start_time, region):
        bio_flux_routine = getattr(self, self.rcf.get('%s.biosphere flux.routine'%self.tracer))
        bio_arr = bio_flux_routine(start_time, region)

        fire_flux_routine = getattr(self, self.rcf.get('%s.fire flux.routine'%self.tracer))
        fire_arr = fire_flux_routine(start_time, region)

        return bio_arr+fire_arr

class CO2_daynight(CO2_Emissions, Emissions):
    """
    The fact that the "true" daily cycle is usually different from the prior daily cycle has been bothering me for a while.
    One idea is to optimize respiration and photosynthesis separately, and impose the daily cycle as a set of scaling factors
    on the respective average fluxes. So we will now have four categories of CO2 fluxes, oceanic, terrestrial respiration (which
    should include fires), terrestrial productivity, and fossil fuels.
    """
    def __init__(self, StartTime, EndTime):
        Emissions.__init__(self, StartTime, EndTime)
        self.tracer = 'CO2'

        self.bio_flux_input_dir = self.rcf.get('emission.CO2_nat.bio.input.dir')
        self.bio_flux_input_file = self.rcf.get('emission.CO2_nat.bio.input.file')
        self.bio_file_pattern = os.path.join(self.bio_flux_input_dir, self.bio_flux_input_file)

        # The following block is only relevant for reading the gross biosphere flux, in case we
        # use CASA GFED 3.1 as our prior. For SibCASA, self.sibcasa_dir is used.
        self.prior_flux_input_dir = self.rcf.get('emission.CO2_nat.prior.input.dir')
        self.prior_flux_input_file = self.rcf.get('emission.CO2_nat.prior.input.file')

        self.fire_flux_input_dir = self.rcf.get('emission.CO2_nat.fire.input.dir')
        self.fire_file_monthly = self.rcf.get('emission.CO2_nat.fire.monthly.file')
        self.fire_file_daily = self.rcf.get('emission.CO2_nat.fire.daily.file')
        self.fire_file_hourly = self.rcf.get('emission.CO2_nat.fire.hourly.file')

        self.ocean_flux_input_dir = self.rcf.get('emission.CO2_nat.ocean.input.dir')
        self.fossil_flux_input_dir = self.rcf.get('emission.CO2_ff.fossil.input.dir')

        self.granularity = timedelta(hours=3)
        self.fossil_src_granularity = timedelta(hours=3)
        self.secs_per_granule = self.granularity.total_seconds()
        self.bio_src_granularity = timedelta(minutes=90)

        self.consolidated_dir = self.rcf.get('consolidated.flux.output.dir')
        self.sibcasa_dir = self.rcf.get('emission.CO2_nat.sibcasa.dir')
        self.output_dir = os.path.dirname(self.emission_file_name)

        # Some variables to prevent reading in the same file over and over
        self.current_files = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}, 'fossil': None}
        self.current_emis = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}, 'fossil': None}
        self.current_dates = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}, 'fossil': None}

        # We always apply Ray Nassar's daily scaling factors, but perhaps not the weekly ones
        self.apply_weekly_fac = self.rcf.get('CO2_ff.emission.weeklycycle', 'bool', default=False)
        self.readFFScaling()

        # After a certain year, the CT2013 fluxes do not exist any more, and we need to read in climatologically extended fluxes
        self.last_valid_ct13_year = 2012

class ExtendEmissions(Emissions):
    """
    Getting prior fluxes for recent years is a pain. CT2013 fluxes go till the end of 2012, while SiB-CASA goes till July
    2012. So we need to climatologically extend them to 2013 and 2014. For fossil fuel and oceanic fluxes, we will linearly
    extrapolate data from ten years (2003 to 2012). For fire and biosphere, we will take the average of the previous ten years.
    """
    def __init__(self, StartTime, EndTime):
        Emissions.__init__(self, StartTime, EndTime)
        # Which folder are the monthly flux files in?
        self.input_folder = self.rcf.get('flux.extrapolate.input.dir')
        self.output_folder = os.path.join(self.input_folder, 'extended')
        self.flux_file = self.rcf.get('flux.extrapolate.input.file')
        # Which variables should be linearly extrapolated?
        self.extrapolate_vars = self.rcf.get('flux.extrapolate.vars').split()
        self.average_vars = self.rcf.get('flux.average.vars').split()
        start_year = self.rcf.get('flux.existing.year.start', 'int')
        end_year = self.rcf.get('flux.existing.year.end', 'int')
        self.prev_years = np.arange(start_year, end_year+1)
        self.future_years = [int(y) for y in self.rcf.get('flux.extend.years').split()]
        # Are the fluxes three hourly or every 90 minutes?
        self.steps_per_day = self.rcf.get('flux.steps.per.day', 'int')
        self.flux_time_step = timedelta(hours=24)/self.steps_per_day

    def writeTotalFlux(self, file_name, var_name):
        with my_Dataset(file_name, 'a') as fid:
            tot_var_name = 'total_%s'%var_name
            if not tot_var_name in fid.variables:
                emis = fid.variables[var_name][:]
                n_time, n_lat, n_lon = emis.shape

                out_var = np.zeros(n_time, np.float64)
                for i_time in range(n_time):
                    out_var[i_time] = np.average(emis[i_time], weights=self.dS_m2[(n_lat, n_lon)])

                dim_name = fid.variables[var_name].dimensions[0]
                v = fid.createVariable(tot_var_name, np.float64, (dim_name,))
                v[:] = out_var
                v.units = fid.variables[var_name].units
                v.long_name = 'Global average %s'%var_name

    def loadMonth(self, month):
        """
        Load the fluxes for a given month for all previous years. February will pose a special challenge. In this routine,
        we will ignore Feb 29 fluxes, should they exist for any of the previous years. When we write the output file, we
        will replicate Feb 28 fluxes on Feb 29, if required.
        """
        # First, get the shape
        junk_dt = datetime(self.prev_years[0], month, 1)
        sample_filename = os.path.join(self.input_folder, junk_dt.strftime(self.flux_file))
        # The first year with existing flux could be a leap year, so get the number of days from a fixed non-leap year
        n_days = monthrange(1999,month)[1]

        with my_Dataset(sample_filename, 'r') as fid:
            try:
                n_lat = len(fid.dimensions['lat'])
                n_lon = len(fid.dimensions['lon'])
            except:
                n_lat = len(fid.dimensions['latitude'])
                n_lon = len(fid.dimensions['longitude'])
            n_tim = n_days * self.steps_per_day

        ret_dict = dict.fromkeys(self.extrapolate_vars + self.average_vars)

        num_prev_years = len(self.prev_years)
        for var_name in ret_dict.keys():
            ret_dict[var_name] = np.zeros((num_prev_years, n_tim, n_lat, n_lon), np.float64)

        # Now read all the previous years, one by one
        for i, year in enumerate(self.prev_years):
            junk_dt = datetime(year, month, 1)
            input_filename = os.path.join(self.input_folder, junk_dt.strftime(self.flux_file))
            with my_Dataset(input_filename, 'r') as fid:
                for var_name in ret_dict.keys():
                    ret_dict[var_name][i] = fid.variables[var_name][:n_tim,:,:]

            for var_name in ret_dict.keys():
                self.writeTotalFlux(input_filename, var_name)

        # Return those values
        return ret_dict

    def extrapolateMonth(self, month):
        """
        Create the fluxes for a given month for the next self.num_future_years years
        """
        ret_dict = dict.fromkeys(self.extrapolate_vars + self.average_vars)
        # First read the fluxes for the previous years
        data_dict = self.loadMonth(month)

        # Now create the extrapolated fluxes
        future_years = np.array([y-self.prev_years[0]+1 for y in self.future_years])
        for var_name in self.extrapolate_vars:
            ret_dict[var_name] = redistrib_flux.extrapolate3D(data_dict[var_name], future_years)

        for var_name in self.average_vars:
            ret_dict[var_name] = np.average(data_dict[var_name], axis=0)
        # Save some memory
        del data_dict
        return ret_dict

    def writeNewMonth(self, month):
        """
        Write out the new (extrapolated) fluxes to a file
        """
        # Only read input files for months which need extrapolation
        needs_extrap = False
        for year in self.future_years:
            junk_dt = datetime(year, month, 1)
            output_file = os.path.join(self.output_folder, junk_dt.strftime(self.flux_file))
            if not os.path.exists(output_file):
                needs_extrap = True

        if not needs_extrap:
            return

        data_dict = self.extrapolateMonth(month)
        for i_year, year in enumerate(self.future_years):
            junk_dt = datetime(year, month, 1)
            output_file = os.path.join(self.output_folder, junk_dt.strftime(self.flux_file))
            checkDir(output_file)

            # Do not overwrite existing files. This is needed because for some flux products, part years exist. E.g.,
            # SiB-CASA exists for Jan and Feb 2015, but not for the rest of the year.
            if os.path.exists(output_file):
                continue

            with my_Dataset(output_file, 'w') as fid:
                self.make_dimensions(fid)
                self.write_latlon(fid)
                self.write_datetimes(fid, year, month)

                # Special treatment for leap years. For Feb, always write the first 28 days. If required, write the 29th day.
                n_days = monthrange(1999, month)[1]
                n_time = n_days * self.steps_per_day

                for var_name in self.extrapolate_vars:
                    v = fid.createVariable(var_name, np.float64, ('date', 'lat', 'lon'))
                    v[:n_time] = data_dict[var_name][i_year]
                    if isleap(year) and month == 2:
                        v[n_time:] = data_dict[var_name][i_year][-self.steps_per_day:,:,:]
                    v.units = "mol m-2 s-1"
                    v.comment = 'Linear extrapolation of fluxes from years %i-%i'%(self.prev_years[0], self.prev_years[-1])

                for var_name in self.average_vars:
                    v = fid.createVariable(var_name, np.float64, ('date', 'lat', 'lon'))
                    v[:n_time] = data_dict[var_name]
                    if isleap(year) and month == 2:
                        v[n_time:] = data_dict[var_name][-self.steps_per_day:,:,:]
                    v.units = "mol m-2 s-1"
                    v.comment = 'Climatological average of fluxes from years %i-%i'%(self.prev_years[0], self.prev_years[-1])

                self.write_attributes(fid)

            for var_name in self.average_vars + self.extrapolate_vars:
                self.writeTotalFlux(output_file, var_name)

            print(junk_dt.strftime("Flux for %b %Y written"))

    def __call__(self):
        for month in range(1, 13):
            self.writeNewMonth(month)

    def make_dimensions(self, fid):
        fid.createDimension('lon', 360)
        fid.createDimension('lat', 180)
        fid.createDimension('date', 0)
        fid.createDimension('date_components', 6)

    def write_latlon(self, fid):
        v = fid.createVariable('lon', np.float64, ('lon',))
        v[:] = np.linspace(-179.5, 179.5, 360)
        v.units = "degrees_east"
        v.actual_range = np.array([-180., 180.])

        v = fid.createVariable('lat', np.float64, ('lat',))
        v[:] = np.linspace(-89.5, 89.5, 180)
        v.units = "degrees_north"
        v.actual_range = np.array([-90., 90.])

    def write_datetimes(self, fid, year, month):
        # First create the datetime objects
        num_days = monthrange(year, month)[1]
        num_time = num_days * self.steps_per_day
        all_datetimes = [datetime(year,month,1) + self.flux_time_step/2 + i*self.flux_time_step for i in range(num_time)]

        days_since = [d-datetime(2000,1,1) for d in all_datetimes]
        days_since = np.array([d.total_seconds()/86400.0 for d in days_since], np.float64)
        v = fid.createVariable('date', np.float64, ('date',))
        v[:] = days_since
        v.units = "days since 2000-01-01 00:00:00 UTC"

        decimal_date = self.decimal_date(all_datetimes)
        v = fid.createVariable('decimal_date', np.float64, ('date',))
        v[:] = decimal_date
        v.units = "years"

        date_comps = np.array([d.timetuple()[:6] for d in all_datetimes], np.int32)
        v = fid.createVariable('date_components', np.int32, ('date', 'date_components'))
        v[:] = date_comps
        v.units = "NA"
        v.comment = "Calendar date components as integers.  Times and dates are UTC."
        v.order = "year, month, day, hour, minute, second"

        # SiB-CASA GFED4 files have a variable called 'time' which goes from 1 to the total number of timesteps in the file
        v = fid.createVariable('time', np.int16, ('date',))
        v[:] = np.arange(num_time, dtype=np.int16)
        v.units = "Time step of %i seconds"%(timedelta(hours=24)/self.steps_per_day).total_seconds()

    def decimal_date(self, datetime_array):
        # Given a datetime array, convert it into an array of floating point years
        ret_arr = np.zeros(len(datetime_array), np.float64)
        for i, d in enumerate(datetime_array):
            num_seconds_in_year = 86400.0 * (365.0 + isleap(d.year))
            dt = d - datetime(d.year, 1, 1, 0, 0, 0)
            num_seconds = dt.seconds + 86400.0 * dt.days
            ret_arr[i] = float(d.year) + num_seconds/num_seconds_in_year
        return ret_arr

    def write_attributes(self, fid):
        fid.Notes = 'This file contains fluxes extrapolated from years %i-%i'%(self.prev_years[0], self.prev_years[-1])
        fid.email = 'Sourish.Basu@noaa.gov'
        fid.institution = "NOAA Earth System Research Laboratory"

class ReadFLT:
    """
    This is not a class to read and/or assemble emissions. This is a helper class to read/convert CABLE NEE
    estimates, which are in ArcGIS flt/hdr format. The code has been adapted from
    http://pydoc.net/Python/PyTOPKAPI/0.2.0/pytopkapi.arcfltgrid/
    """
    def __init__(self):
        self.dlat = 0.05
        self.dlon = 0.05
        self.rcf = rc.RcFile(os.environ['pyshell.rc'])
        self.CABLE_dir = self.rcf.get('emission.CO2.CABLE.dir')
        # filenames are YYYY/mth_FCNEP_YYYYMMMXX.(flt,hdr), where XX = # of days in month
        self.dS = None
        self.start_year = 1911
        self.end_year = 2011

    def createAreaGrid(self, lat_specs, lon_specs):
        """
        Returns the area of a rectangular lat/lon grid in square meters. 'lat_specs' is a tuple
        (lat_beg, lat_end, lat_divs) and 'lon_end' is a similar tuple for longitudes.
        """
        lat_beg, lat_end, lats = lat_specs
        lon_beg, lon_end, lons = lon_specs
        EarthRad = 6.371e6 # meters
        dLon = (np.pi/180.) * (lon_end-lon_beg)/lons
        dS = np.zeros((lats+1, lons), np.float64)
        Lats = (np.pi/180.) * np.linspace(lat_beg, lat_end, lats+1)
        for i, lat in enumerate(Lats):
            dS[i] = EarthRad * EarthRad * dLon * np.sin(lat)
        dS = np.diff(dS, axis=0)
        return dS

    def read_bin(self, fname):
        """
        Read data from a ArcGIS binary file into an array. Read the data from a binary file created by ArcGIS into
        a Numpy array. The file is expected to be in binary format with floating point precision. e.g. ".flt" extension.
        """

        with open(fname, "rb") as f:
            data = fromstring(f.read(), 'f')

        return data

    def read(self, bingrid_name):
        """
        Read the data field and headers from an ArcGIS binary grid. This function reads the header and data from the
        ArcGIS binary data files produced by the "Raster to Float" tool in ArcGIS 9.1
        """

        if bingrid_name[-4:] == '.flt':
            hdr_name = bingrid_name[:-4]
            bin_name = bingrid_name
        else:
            hdr_name = bingrid_name
            bin_name = bingrid_name + '.flt'

        li_headers = self.read_headers(hdr_name)

        rows = li_headers['nrows']
        cols = li_headers['ncols']

        a = self.read_bin(bin_name)

        if (li_headers['byteorder'].lower() == 'lsbfirst' and sys.byteorder == 'big') or \
            (li_headers['byteorder'].lower() == 'msbfirst' and sys.byteorder == 'little'):
                a = a.byteswap()

        a = a.reshape(rows, cols)

        a = np.ma.masked_values(a, li_headers['nodata_value'])

        return a, li_headers

    def read_headers(self, bingrid_name):
        """
        Read the ascii headers of the ArcGIS binary grid file. The headers have the following format:

        ncols         62
        nrows         121
        xllcorner     -288595.47161281
        yllcorner     -3158065.5722693
        cellsize      1000
        nodata_value  -9999
        byteorder     LSBFIRST
        """

        hdr_name = bingrid_name + '.hdr'
        with open(hdr_name,'r') as f:
            tab_read=f.readlines()

        li_headers={}
        i=-1
        for line in tab_read:
            i=i+1
            donnees=line.split()
            if i in [0,1]:
                li_headers[donnees[0].strip()] = int(donnees[1])
            elif i in [2,3,4,5]:
                li_headers[donnees[0].strip()] = float(donnees[1])
            else:
                li_headers[donnees[0].strip()] = donnees[1].strip()

        return li_headers

    def total(self, year, month):
        num_days = monthrange(year, month)[1]
        file_base = os.path.join(self.CABLE_dir, "%4.4i"%year, "mth_FCNEP_%4.4i%2.2i%2.2i"%(year, month, num_days))
        data, header = self.read(file_base)
        if self.dS == None:
            lat_beg = header['xllcorner']
            lon_beg = header['yllcorner']
            lats = header['nrows']
            lons = header['ncols']
            lat_end = lat_beg + self.dlat * lats
            lon_end = lon_beg + self.dlon * lons
            dS = self.createAreaGrid((lat_beg,lat_end,lats), (lon_beg,lon_end,lons))
            self.dS = np.ma.masked_array(dS, mask=data.mask)
        # unit of 'data' is gC/m^2/day, we need to convert to TgC/month
        per_grid = num_days * data * self.dS # now in gC/cell/month
        return per_grid.sum() * 1.0E-12

    def extract_monthly_totals(self, outfile):
        date_array = []
        emis_array = []
        for year in range(self.start_year, self.end_year+1):
            print('Calculating year %i totals... '%year, end=' ')
            for month in range(1,13):
                em = self.total(year,month)
                date_array.append([year,month,1])
                emis_array.append(em)
            print('done')
        if os.path.exists(outfile):
            os.remove(outfile)
        n_obs = len(emis_array)
        date_array = np.array(date_array, np.int16)
        emis_array = np.array(emis_array, np.float64)
        with my_Dataset(outfile, 'w') as fid:
            fid.createDimension('n_month', n_obs)
            fid.createDimension('n_date', 3)
            var = fid.createVariable('date', np.int16, ('n_month', 'n_date'))
            var[:] = date_array
            var = fid.createVariable('emis', np.float64, ('n_month',))
            var[:] = emis_array
            var.unit = 'TgC/month'
