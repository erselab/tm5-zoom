#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from helper_functions import my_Dataset
from tm5_utils import redistrib_flux
import numpy as np
import os
from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta

from Emissions_base import Emissions # this is to keep PyShell.py happy
from Emissions_CO2 import CO2_Emission_Components

class CO2_Zero(CO2_Emission_Components):

    def __init__(self, *args, **kwargs):
        super(CO2_Zero, self).__init__(*args, **kwargs)
        self.tracer = 'bg'

class CO2C13_Zero(CO2_Emission_Components):

    def __init__(self, *args, **kwargs):
        super(CO2C13_Zero, self).__init__(*args, **kwargs)
        self.tracer = 'bg13'

class CO2_NEE(CO2_Emission_Components):

    def __init__(self, *args, **kwargs):
        super(CO2_NEE, self).__init__(*args, **kwargs)
        self.tracer = 'nee'

    def total_flux_lpjwsl(self, start_time, end_time, region):
        # read the entire land C flux, from NBP or NBE
        if 'nbp' not in dir(self):
            self.nbp = {}
        if region not in self.nbp:
            self.nbp[region] = {'time': None, 'data': None}
        time_key = (start_time.year, start_time.month, end_time.year, end_time.month)

        if time_key != self.nbp[region]['time']:
            nbp13_file = self.rcf.get('lpjwsl.nbp13.file')
            nbp13 = self.read_lpj_variable(nbp13_file, 'nbp_13C', start_time, end_time, region=region) # Kg C/cell/day
            nbp_file = self.rcf.get('lpjwsl.nbp.file')
            nbp = self.read_lpj_variable(nbp_file, 'nbp', start_time, end_time, region=region) # Kg/cell/day

            nbp12 = nbp - nbp13
            # convert to moles
            nbp12 = nbp12/12.0
            nbp13 = nbp13/13.0
            nbp = nbp12+nbp13 # moles
            nbp = (self.molar_masses['CO2']/86400.0) * nbp # Kg CO2/cell/sec
            self.nbp[region]['data'] = -nbp # actually NBE
            self.nbp[region]['time'] = time_key

        return self.nbp[region]['data']

class CO2_Oce(CO2_Emission_Components):

    def __init__(self, *args, **kwargs):
        super(CO2_Oce, self).__init__(*args, **kwargs)
        self.tracer = 'oce'

class CO2_Fire(CO2_Emission_Components):

    def __init__(self, *args, **kwargs):
        super(CO2_Fire, self).__init__(*args, **kwargs)
        self.tracer = 'fire'

class CO2_Fos(CO2_Emission_Components):

    def __init__(self, *args, **kwargs):
        super(CO2_Fos, self).__init__(*args, **kwargs)
        self.tracer = 'fos'

class CO2C13_Emissions(CO2_Emission_Components):

    def __init__(self, *args, **kwargs):
        super(CO2C13_Emissions, self).__init__(*args, **kwargs)
        self.output_dir = os.path.dirname(self.emission_file_name)
        self.r_std = self.rcf.get('r_std.c13o2.to.c12o2', 'float')
        self.R_fire = {}
        self.alpha_ab = {}
        self.tdiseq = {}
        self.read_atmos_delta()

    def read_atmos_delta(self):
        atmos_delta_file = self.rcf.get('co2c13.atmos.delta.timeseries')
        with open(atmos_delta_file, 'r') as fid:
            all_lines = fid.readlines()
        self.atmos_delta = {}
        for line in all_lines:
            atoms = line.strip().split()
            self.atmos_delta[int(atoms[0])] = float(atoms[1])

    def Ra_alpha_ab_lpjwsl(self, start_time, end_time, region):
        # Calculate Ra * alpha_ab = GPP_13/GPP_12 for a period. We will do this by calculating GPP_13 and GPP_12
        # separately by summing each day over a period, then taking the ratio.
        all_times = []
        cur_time = start_time
        while cur_time < end_time:
            all_times.append(cur_time)
            cur_time += timedelta(days=1)

        if 'gpp12' not in dir(self):
            self.gpp12 = {}
            self.gpp13 = {}

        if region not in self.gpp12:
            self.gpp12[region] = {'time': None, 'data': None}
            self.gpp13[region] = {'time': None, 'data': None}

        total_moles_12 = 0.0
        total_moles_13 = 0.0
        mean_Ra = 0.0

        for t in all_times:
            time_key = (t.year, t.month)
            if time_key != self.gpp12[region]['time']:
                t1 = datetime(t.year, t.month, 1)
                t2 = t1 + relativedelta(months=1)

                gpp_file = self.rcf.get('lpjwsl.gpp.file')
                gpp13_file = self.rcf.get('lpjwsl.gpp13.file')
                gpp_tot = self.read_lpj_variable(gpp_file, 'gpp', t1, t2, region=region) # Kg C/cell/day
                gpp_13 = self.read_lpj_variable(gpp13_file, 'gpp_13C', t1, t2, region=region) # Kg C/cell/day

                gpp_12 = gpp_tot - gpp_13
                self.gpp13[region]['data'] = gpp_13 / 13.0 # Kmol/cell/day
                self.gpp12[region]['data'] = gpp_12 / 12.0 # Kmol/cell/day

                self.gpp12[region]['time'] = time_key
                self.gpp13[region]['time'] = time_key

            total_moles_12 += self.gpp12[region]['data'] # Kmol/cell for this day
            total_moles_13 += self.gpp13[region]['data'] # Kmol/cell for this day

            atmos_delta = self.atmos_delta[t.year]/1000.0 # without the per mille
            R_a = self.r_std * (atmos_delta + 1.0)
            mean_Ra += R_a

        total_moles_12 = total_moles_12/len(all_times) # Kmol/cell/day
        total_moles_13 = total_moles_13/len(all_times) # Kmol/cell/day
        mean_Ra = mean_Ra/len(all_times)

        # What is the threshold of moles_12 below which we set alpha_ab to 1?
        moles_12_thresh = 1.0E-6 * total_moles_12.mean()

        ret_arr = np.where(total_moles_12 >= moles_12_thresh, total_moles_13/total_moles_12, mean_Ra)
        # this is GPP_13/GPP_12 = alpha_ab * R_a

        return ret_arr

class CO2C13_NEE(CO2C13_Emissions):

    def __init__(self, *args, **kwargs):
        super(CO2C13_NEE, self).__init__(*args, **kwargs)
        self.tracer = 'nee13'

    def total_c13_flux_lpjwsl(self, start_time, end_time, region):
        # read the entire land c13 flux, from NBP or NBE
        if 'nbp13' not in dir(self):
            self.nbp13 = {}
        if region not in self.nbp13:
            self.nbp13[region] = {'time': None, 'data': None}
        time_key = (start_time.year, start_time.month, end_time.year, end_time.month)

        if time_key != self.nbp13[region]['time']:
            nbp13_file = self.rcf.get('lpjwsl.nbp13.file')
            nbp13 = self.read_lpj_variable(nbp13_file, 'nbp_13C', start_time, end_time, region=region) # Kg C/cell/day
            self.nbp13[region]['data'] = -nbp13/86400.0 # actually NBE, convert from per day to per second
            self.nbp13[region]['time'] = time_key

        return (self.molar_masses['C13O2']/13.0) * self.nbp13[region]['data']

    def nee_flux_lpjwsl(self, start_time, region):
        # The NEE part of the C13 flux is NEE * (alpha_ab * R_a)/(1 + alpha_ab * R_a)
        # In LPJ-WSL, alpha_ab is monthly, so it will be calculated and stored once a month
        if region not in self.alpha_ab:
            self.alpha_ab[region] = {'time': None, 'data': None}
        time_key = (start_time.year, start_time.month)

        if time_key != self.alpha_ab[region]['time']:
            t1 = datetime(start_time.year, start_time.month, 1)
            t2 = t1 + relativedelta(months=1)
            gpp_file = self.rcf.get('lpjwsl.gpp.file')
            gpp13_file = self.rcf.get('lpjwsl.gpp13.file')
            gpp_tot = self.read_lpj_variable(gpp_file, 'gpp', t1, t2) # Kg C/m^2/day
            gpp_13 = self.read_lpj_variable(gpp13_file, 'gpp_13C', t1, t2) # Kg C/m^2/day
            # now construct alpha_ab
            gpp_12 = gpp_tot - gpp_13
            moles_13 = gpp_13 / 13.0 # Kmol C/m^2/day
            moles_12 = gpp_12 / 12.0 # Kmol C/m^2/day
            # What is the threshold of moles_12 below which we set alpha_ab to zero?
            moles_12_thresh = 1.0E-6 * moles_12.mean()
            # Now fill the invalid pixels with zeros, in order to coarsen to this region
            moles_12 = moles_12.filled(fill_value=0.0)
            moles_13 = moles_13.filled(fill_value=0.0)
            # Now coarsen to this region
            nlat, nlon = moles_12.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            moles_12 = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,moles_12,True) # Kmol/m^2/day
            moles_13 = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,moles_13,True) # Kmol/m^2/day
            # When we calculate alpha_ab * Ra from moles_13/moles_12, there will be grid cells where moles_12 will be
            # really small. We will fill those in with just Ra, i.e., alpha_ab = 1
            atmos_delta = self.atmos_delta[start_time.year]/1000.0 # without the per mille
            R_a = self.r_std * (atmos_delta + 1.0)
            self.alpha_ab[region]['data'] = np.where(moles_12 >= moles_12_thresh, moles_13/moles_12, R_a) # this is GPP_13/GPP_12 = alpha_ab * R_a
            self.alpha_ab[region]['time'] = time_key

        alpha_ab_Ra = self.alpha_ab[region]['data'] # this is not really alpha_ab, see above

        # Now call whichever method is used to fill in CO2 NEE
        co2_nee_method = self.rcf.get('nee.total flux.routine')
        co2_nee_method = getattr(self, co2_nee_method) # get method from string
        co2_flux = co2_nee_method(start_time, region) / self.molar_masses['CO2'] # convert from Kg CO2 to Kmol CO2

        # Now calculate NEE * (alpha_ab * R_a)/(1 + alpha_ab * R_a) and return
        return self.molar_masses['C13O2'] * co2_flux * alpha_ab_Ra / (1.0 + alpha_ab_Ra) # Kg 13CO2/grid cell/sec

    def nee13_flux_lpjwsl(self, start_time, region):
        if 'nee13' not in dir(self):
            self.nee13 = {}
        if region not in self.nee13:
            self.nee13[region] = {'time': None, 'data': None}
        time_key = (start_time.year, start_time.month)

        if time_key != self.nee13[region]['time']:
            t1 = datetime(start_time.year, start_time.month, 1)
            t2 = t1 + relativedelta(months=1)
            gpp13_file = self.rcf.get('lpjwsl.gpp13.file')
            reco13_file = self.rcf.get('lpjwsl.reco13.file')
            harvest13_file = self.rcf.get('lpjwsl.harvest13.file')
            gpp_13 = self.read_lpj_variable(gpp13_file, 'gpp_13C', t1, t2, region=region) # Kg C/cell/day
            reco_13 = self.read_lpj_variable(reco13_file, 'reco_13C', t1, t2, region=region) # Kg C/cell/day
            harvest_13 = self.read_lpj_variable(harvest13_file, 'fHarvest_13C', t1, t2, region=region) # Kg C/cell/day
            self.nee13[region]['data'] = reco_13+harvest_13-gpp_13
            self.nee13[region]['time'] = time_key

        return self.nee13[region]['data']

    def nee_flux_kaushik(self, start_time, region):
        file_pattern = self.rcf.get('co2c13.kaushik.file_pattern')
        nee = self.read_kaushik_flux(file_pattern, 'I2b', start_time, start_time+timedelta(hours=3)) # mol C/m^2/s
        alpha_ab = self.read_kaushik_flux(file_pattern, 'I3', start_time, start_time+timedelta(hours=3))
        delta = self.atmos_delta[start_time.year]/1000.0
        R_a = self.r_std * (delta+1.0)
        total_flux = nee * alpha_ab * R_a / (1.0 + alpha_ab * R_a) # mol 13C/m^2/s

        nlat, nlon = total_flux.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        total_flux = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_flux,False) # mol 13C/grid cell/s

        total_flux = total_flux * self.molar_masses['C13O2'] * 1.0E-3 # Kg 13CO2/grid cell/s
        return total_flux

    def Ra_alpha_ab_kaushik(self, start_time, end_time, region):
        # Calculate Ra * alpha_ab = GPP_13/GPP_12 for a period. Aleya's files give me 3-hourly alpha_ab, and
        # GPP_tot. For each time step, I will read alpha_ab = I3 and multiply by R_a to get GPP_13/GPP_12. Ideally,
        # I should aggregate this by weighing with GPP_12. However, I only have GPP_tot, so that's what I'll use.
        file_pattern = self.rcf.get('co2c13.kaushik.file_pattern')
        # make a list of days, since Aleya's files are daily
        all_times = []
        cur_time = start_time
        while cur_time < end_time:
            all_times.append(cur_time)
            cur_time += timedelta(days=1)

        Ra_alpha_ab_accum = 0.0
        gpp_accum = 0.0

        for t in all_times:
            file_name = t.strftime(file_pattern)
            atmos_delta = self.atmos_delta[t.year]/1000.0
            R_a = self.r_std * (atmos_delta+1)
            with my_Dataset(file_name, 'r') as fid:
                alpha_ab = fid.variables['I3'][:] # time x lat x lon
                gpp_tot = fid.variables['Fgpp_SiB4'][:] # time x lat x lon
                alpha_ab_Ra = alpha_ab * R_a

                Ra_alpha_ab_accum += np.sum(alpha_ab_Ra*gpp_tot, axis=0)
                gpp_accum += np.sum(gpp_tot, axis=0)

        # fill with zeros, because the regridding routine can't handle masked arrays
        Ra_alpha_ab_accum = Ra_alpha_ab_accum.filled(fill_value=0.0)
        gpp_accum = gpp_accum.filled(fill_value=0.0)
        # coarsen to region
        nlat, nlon = gpp_accum.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        Ra_alpha_ab_accum = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,Ra_alpha_ab_accum,True)
        gpp_accum = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,gpp_accum,True)

        # now divide by gpp_accum, taking care not to divide by zero
        gpp_thresh = 1.0E-6 * np.percentile(gpp_accum, 50.0)
        gpp_accum = np.ma.masked_less(gpp_accum, gpp_thresh)
        Ra_alpha_ab = Ra_alpha_ab_accum/gpp_accum

        return Ra_alpha_ab

class CO2C13_Oce(CO2C13_Emissions):

    def __init__(self, *args, **kwargs):
        super(CO2C13_Oce, self).__init__(*args, **kwargs)
        self.tracer = 'oce13'

    def ocean_flux_const(self, start_time, region):
        # The oceanic net flux term is F_oce*alpha_ao*Ra/(1+alpha_ao*Ra)
        alpha_ao = self.rcf.get('co2c13.alpha_ao', 'float')
        atmos_delta = self.atmos_delta[start_time.year]/1000.0 # without the per mille
        R_a = self.r_std * (atmos_delta + 1.0)
        oce_multiplier = alpha_ao*R_a/(1.0+alpha_ao*R_a)
        oce_multiplier = oce_multiplier * np.ones((self.zoom_info[region]['jm'], self.zoom_info[region]['im']), dtype=np.float64)
        # Now get the net oceanic CO2 flux
        co2_oce_method = self.rcf.get('oce.total flux.routine')
        co2_oce_method = getattr(self, co2_oce_method) # get method from string
        co2_flux = co2_oce_method(start_time, region) / self.molar_masses['CO2'] # convert from Kg CO2 to Kmol CO2
        return co2_flux * oce_multiplier * self.molar_masses['C13O2'] # convert from Kmol 13CO2 to Kg 13CO2

class CO2C13_Fire(CO2C13_Emissions):

    def __init__(self, *args, **kwargs):
        super(CO2C13_Fire, self).__init__(*args, **kwargs)
        self.tracer = 'fire13'

    def fire13_flux_lpjwsl(self, start_time, region):
        if 'fire13' not in dir(self):
            self.fire13 = {}
        if region not in self.fire13:
            self.fire13[region] = {'time': None, 'data': None}
        time_key = (start_time.year, start_time.month)

        if time_key != self.fire13[region]['time']:
            t1 = datetime(start_time.year, start_time.month, 1)
            t2 = t1 + relativedelta(months=1)
            fire13_file = self.rcf.get('lpjwsl.fire13.monthly.file')
            fire_13 = self.read_lpj_variable(fire13_file, 'fFire_13C', t1, t2, region=region) # Kg C/cell/day
            self.fire13[region]['data'] = fire_13
            self.fire13[region]['time'] = time_key

        return self.fire13[region]['data']

    def fire_flux_lpjwsl(self, start_time, region):
        if region not in self.R_fire:
            self.R_fire[region] = {'year': None, 'data': None}
        year = start_time.year

        if year != self.R_fire[region]['year']:
            # Brenden initially recommended I use cVeg, now he suggests I use fFire because that's what is actually burning
            fire_file = self.rcf.get('lpjwsl.fire.file')
            fire13_file = self.rcf.get('lpjwsl.fire13.file')
            # fire emissions are annual in LPJ-WSL
            flux_tot = self.read_lpj_variable(fire_file, 'fFire', datetime(year,1,1), datetime(year+1,1,1)) # g/m^2/s
            flux_13 = self.read_lpj_variable(fire13_file, 'fFire_13C', datetime(year,1,1), datetime(year+1,1,1)) # g/m^2/s
            # Now construct R_fire
            flux_12 = flux_tot - flux_13
            moles_13 = flux_13 / 13.0 # mol/m^2/s
            moles_12 = flux_12 / 12.0 # mol/m^2/s
            moles_tot = moles_12 + moles_13 # mol/m^2/s
            # What is the threshold moles_tot below which we "fill" in with the default R_fire? Calculate this before zero-filling.
            moles_tot_thresh = 1.0E-6 * moles_tot.mean() # mol/m^2
            # Now fill the invalid pixels with zeros, in order to coarsen to this region
            moles_tot = moles_tot.filled(fill_value=0.0)
            moles_13 = moles_13.filled(fill_value=0.0)
            # Now coarsen to this region
            nlat, nlon = moles_tot.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            moles_tot = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,moles_tot,True) # mol/m^2/s
            moles_13 = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,moles_13,True) # mol/m^2/s
            # And what is the default R_fire?
            atmos_delta = self.atmos_delta[start_time.year] # per mille
            fire_delta = (atmos_delta - 16.0)/1000.0 # without the per mille
            R_fire_default = self.r_std * (fire_delta+1.0)/(1.0 + self.r_std*(fire_delta+1.0))
            # Now construct an R_fire array for this region and year
            self.R_fire[region]['data'] = np.where(moles_tot >= moles_tot_thresh, moles_13/moles_tot, R_fire_default)
            self.R_fire[region]['year'] = year

        R_fire = self.R_fire[region]['data'] # this is the molar ratio of 13C:C

        # Now call whichever method is used to fill in CO2 fire flux
        co2_fire_method = self.rcf.get('fire.total flux.routine')
        co2_fire_method = getattr(self, co2_fire_method) # get method from string
        co2_flux = co2_fire_method(start_time, region) / self.molar_masses['CO2'] # convert from Kg CO2 to Kmol CO2

        return (R_fire*co2_flux) * self.molar_masses['C13O2'] # convert from Kmol 13CO2 to Kg 13CO2

    def fire_flux_kaushik(self, start_time, region):
        file_pattern = self.rcf.get('co2c13.kaushik.file_pattern')
        if start_time.year < 2003:
            fire_flux = self.read_kaushik_flux(file_pattern, 'I7a', start_time, start_time+timedelta(hours=3)) # mol C/m^2/s
        else:
            fire_flux = self.read_kaushik_flux(file_pattern, 'I7b', start_time, start_time+timedelta(hours=3)) # mol C/m^2/s
        r_prime = self.read_kaushik_flux(file_pattern, 'I6', start_time, start_time+timedelta(hours=3)) # (13C:C) ratio
        total_flux = fire_flux * r_prime # mol 13C/m^2/s

        nlat, nlon = total_flux.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        total_flux = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,total_flux,False) # mol 13C/grid cell/s

        total_flux = total_flux * self.molar_masses['C13O2'] * 1.0E-3 # Kg 13CO2/grid cell/s
        return total_flux

class CO2C13_Fos(CO2C13_Emissions):

    def __init__(self, *args, **kwargs):
        super(CO2C13_Fos, self).__init__(*args, **kwargs)
        self.tracer = 'fos13'

    def fossil_flux_const(self, start_time, region):
        delta_fos = self.rcf.get('co2c13.fossil fuel.delta', 'float')/1000.0 # get rid of per mille
        R_fos = self.r_std * (delta_fos+1.0)/(1.0 + self.r_std*(delta_fos+1.0)) # this is mol 13C/mol C
        # # Now call whichever method is being called to fill CO2 fossil fluxes, then multiply that by R_fos
        co2_fossil_method = self.rcf.get('fos.total flux.routine')
        co2_fossil_method = getattr(self, co2_fossil_method) # get method from string
        co2_flux = co2_fossil_method(start_time, region) / self.molar_masses['CO2'] # convert from Kg CO2 to Kmol CO2
        return (R_fos*co2_flux) * self.molar_masses['C13O2'] # convert from Kmol 13CO2 to Kg 13CO2

    def fossil_flux_kaushik(self, start_time, region):
        file_pattern = self.rcf.get('co2c13.kaushik.file_pattern')
        total_flux = self.read_kaushik_flux(file_pattern, 'I1', start_time, start_time+timedelta(hours=3), region=region) # mol 13C/grid cell/s
        total_flux = total_flux * self.molar_masses['C13O2'] * 1.0E-3 # Kg 13CO2/grid cell/s
        return total_flux

class CO2C13_tdiseq(CO2C13_Emissions):

    def __init__(self, *args, **kwargs):
        super(CO2C13_tdiseq, self).__init__(*args, **kwargs)
        self.tracer = 'tdiseq'

    def land_diseq_lpjwsl(self, start_time, end_time, region):
        # We need alpha_ab here as well, but this one is the average alpha_ab over an interval. In fact, we are not
        # calculating alpha_ab, but alpha_ab*R_a, with the assumption that the R_a is the same as what was used
        # to force LPJ. So we need to read GPP as well.
        if region not in self.tdiseq:
            self.tdiseq[region] = {'time': None, 'data': None}
        time_key = (start_time.year, start_time.month, end_time.year, end_time.month)

        if time_key != self.tdiseq[region]['time']:
            # first get alpha_ab * Ra
            alpha_ab_Ra = self.Ra_alpha_ab_lpjwsl(start_time, end_time, region)
            # now get reco13
            reco13_file = self.rcf.get('lpjwsl.reco13.file')
            reco_13  = self.read_lpj_variable(reco13_file, 'reco_13C', start_time, end_time, region=region) # Kg/cell/day
            # and reco
            reco_file   = self.rcf.get('lpjwsl.reco.file')
            reco_tot = self.read_lpj_variable(reco_file, 'reco', start_time, end_time, region=region) # Kg/cell/day
            # convert to moles
            reco_12 = reco_tot - reco_13
            reco_13_mol = reco_13 / 13.0 # Kmol/cell/day
            reco_12_mol = reco_12 / 12.0 # Kmol/cell/day
            reco_tot_mol = reco_12_mol + reco_13_mol # Kmol/cell/day
            diseq_flux = reco_13_mol - reco_tot_mol * alpha_ab_Ra/(1.0+alpha_ab_Ra) # Kmol/grid cell/day
            diseq_flux = self.molar_masses['C13O2'] * diseq_flux / 86400.0 # Kg 13CO2/cell/sec

            self.tdiseq[region]['data'] = diseq_flux
            self.tdiseq[region]['time'] = time_key

        return self.tdiseq[region]['data']

    def land_diseq_kaushik(self, start_time, end_time, region):
        file_pattern = self.rcf.get('co2c13.kaushik.file_pattern') # daily files
        total_flux = self.read_kaushik_flux(file_pattern, 'biodis', start_time, end_time, region=region) # mol 13C/grid cell/s
        total_flux = total_flux * self.molar_masses['C13O2'] * 1.0E-3 # Kg 13CO2/grid cell/s
        return total_flux

class CO2C13_odiseq(CO2C13_Emissions):

    def __init__(self, *args, **kwargs):
        super(CO2C13_odiseq, self).__init__(*args, **kwargs)
        self.tracer = 'odiseq'

    def ocean_diseq_kaushik(self, start_time, end_time, region):
        # Read the ocean disequilibrium fluxes calculated by Aleya Kaushik and John Miller
        file_pattern = self.rcf.get('co2c13.kaushik.file_pattern') # these are daily files
        total_flux = self.read_kaushik_flux(file_pattern, 'I9', start_time, end_time, region=region) # mol 13C/grid cell/s
        total_flux = total_flux * self.molar_masses['C13O2'] * 1.0E-3 # Kg 13CO2/grid cell/s
        return total_flux
