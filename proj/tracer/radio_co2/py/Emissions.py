#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os.path, subprocess, calendar

import numpy as np
from scipy import interpolate
from Utilities import checkDir
from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta
from scipy import io
from contextlib import contextmanager
from tm5_utils import redistrib_flux

from Emissions_base import Emissions
from Emissions_CO2 import CO2_Emission_Components
from helper_functions import my_Dataset

@contextmanager
def nested_break():
    class NestedBreakException(Exception):
        pass
    try:
        yield NestedBreakException
    except NestedBreakException:
        pass

"""
John Miller's 14CO2 fluxes have 12 tracers. The reason is that individual categories for him are different
tracers. However, during an inversion we need to compare the signal from one tracer to one measurement, in
which case one tracer should be, e.g., 14CO2 or CO2, not just the nuclear production of 14CO2. Each tracer
shall have the following categories:

14CO2
=====
Cosmogenic production (3D), Ocean disequilibrium flux (2D), Terrestrial disequilibrium (2D), Nuclear reactors (2D)

12CO2
=====
Terrestrial biosphere, ocean, fires, fossil fuel.
The fossil fuel component can come from one of three sources, "norm", ODIAC, "norm"+Vulcan
"""

class CO2_radio(Emissions):
    """
    This class assembles the emission of C\Delta from different categories, which are cosmogenic (3D),
    nuclear production (2D), and land and ocean disequilibrium (2D).
    """
    def __init__(self, *args, **kwargs):
        super(CO2_radio, self).__init__(*args, **kwargs)
        self.tracer = 'C_D14C'
        self.r_std = 1.176E-12
        self.del_13c = -0.008
        self.frac_factor = (0.975/(self.del_13c+1.))**2
        self.read_atmos_delta_13c()

    def read_atmos_delta_13c(self):
        atmos_delta_file = self.rcf.get('co2c13.atmos.del.timeseries.annual')
        with open(atmos_delta_file, 'r') as fid:
            all_lines = fid.readlines()
        self.atmos_delta_13c = {}
        for line in all_lines:
            atoms = line.strip().split()
            self.atmos_delta_13c[int(atoms[0])] = float(atoms[1])

    def oldOceDis(self, ts, te):
        # The ocean disequilibrium flux is given by John's files in Kg 14CO2/month, whereas we want them in
        # Kg of some artificial tracer per second. This part will return the total amount of the artificial
        # tracer in Kg/sec between ts and te. To convert from Kg 14CO2 to Kg 12CO2 permil, we multiply by
        # (44/46) * (1000/r_std).
        ym_dict = self.makeOverlap(ts, te, 'month')
        # ym_dict = self.monthCoverage(ts,te)
        ret_arr = None
        for (y,m), f in ym_dict.items():
            junk_date = datetime(y,m,1)
            file_name = os.path.join(self.radio_co2_folder, junk_date.strftime(self.oce_dis_pattern))
            var_name = "mom_ocediseq2013_%i"%junk_date.month
            with my_Dataset(file_name, 'r') as fid:
                emis = fid.variables[var_name][:] # nlat x nlon, Kg 14CO2/cell/month, for this month
            if ret_arr == None:
                ret_arr = np.zeros_like(emis)
            ret_arr = ret_arr + f * emis * (44./46.) * (self.frac_factor/self.r_std) # not permil
        dt = (te-ts).total_seconds()
        # ret_arr is now in Kg 12CO2 permil/cell, without the factor of 1000
        return ret_arr/dt

    def newOceDis(self, ts, te):
        # John has made some new ocean fluxes, which include high frequency variations due to the wind field.
        # They are stored in monthly files, with unit moles 14C/m^2/sec. We want them in Kg C\Delta/sec between
        # ts and te. To convert from moles 14C to Kg C\Delta, we multiply by 0.044*frac_factor/r_std.
        oce_dis_pattern = self.rcf.get('C_D14C.emission.ocedis.pattern')
        ym_dict = self.makeOverlap(ts, te, 'month')
        # ym_dict = self.monthCoverage(ts,te)
        ret_arr = np.zeros((180,360), np.float64)
        for (y,m), f in ym_dict.items():
            seconds_in_month = 86400.0 * calendar.monthrange(y,m)[1]
            junk_date = datetime(y,m,1)
            file_name = junk_date.strftime(oce_dis_pattern)
            with my_Dataset(file_name, 'r') as fid:
                for i in range(1,9):
                    var_name = 'ocean_disequilibrium_a%1i'%i
                    emis = fid.variables[var_name][0] # mol14C m-2 s-1
                    emis = f * seconds_in_month * emis # mol14C/m^2 over the overlap between (ts,te) and this month
                    ret_arr = ret_arr + emis
        # ret_arr is in mol14C/m^2 over the entire period (ts, te)
        total_seconds = (te-ts).total_seconds()
        ret_arr = (0.044*self.frac_factor/self.r_std) * ret_arr/total_seconds # Kg C\Delta/m^2/second
        return ret_arr * self.dS_m2[(180,360)]

    def BasuOceDis(self, ts, te, *args):
        # return np.zeros((180,360), dtype=np.float64) # hack
        # This is supposed to read fluxes created by me in
        # /scratch3/BMC/co2/Sourish.Basu/var4d/co2c14/ct_nam/ei/tropo25/make_fluxes/output/2000010100-2015010100/flux
        # which are in micromoles of 14CO2/m^2/sec
        ret_arr = np.zeros((180,360), np.float64)
        if not (np.all(np.array(ts.timetuple()[3:6]) == 0) and np.all(np.array(te.timetuple()[3:6]) == 0)):
            raise RuntimeError('Both ts and te must be on UTC day boundaries, instead they are %s and %s'%(ts.strftime('%c'), te.strftime('%c')))
        file_patt = self.rcf.get('C_D14C.emission.ocedis.file_pattern')
        tracer_num = self.rcf.get('C_D14C.emission.ocedis.tracer_num', 'int')
        cur_date = ts
        ndays = 0
        while cur_date < te:
            file_name = cur_date.strftime(file_patt)
            with my_Dataset(file_name, 'r') as fid:
                emis = fid.variables['emission'][tracer_num] # times x lat x lon, micromoles/m^2/sec
            emis = 1.0E-6 * emis.mean(axis=0) # lat x lon, moles/m^2/sec
            ret_arr = ret_arr + (0.044*self.frac_factor/self.r_std) * emis # Kg C\Delta/m^2/sec
            ndays = ndays + 1
            cur_date += timedelta(days=1)
        ret_arr = ret_arr/ndays # Kg C\Delta/m^2/sec

        nlat, nlon = ret_arr.shape
        if len(args) > 0:
            region = args[0]
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            ret_arr_percell = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, ret_arr, False) # kg/gridbox/sec
        else:
            ret_arr_percell = ret_arr * self.dS_m2[(nlat,nlon)] # kg C\Delta/grid cell/sec

        return ret_arr_percell

    def bioDis_MultiModel(self, ts, te, region):
        """
        I have reformatted output from CASA, LPJ-WSL and LPJ-GUESS into a consistent file format so that I can
        easily switch between them. The output is in gC‰/m²/day, and the variable is always called "data".
        """
        # since all diseq fluxes are stored monthly, need to calculate the contribution from different months
        ym_dict = self.makeOverlap(ts, te, 'month') # keys are (year,month) tuples, values are fractions that add up to 1
        emis = 0.0
        biodis_file = self.rcf.get('C_D14C.emission.biodis.file')
        biodis_scale = self.rcf.get('c14.biodis.scale', 'float', default=1.0)
        with my_Dataset(biodis_file, 'r') as fid:
            years = fid.variables['year'][:]
            for (y,m),f in ym_dict.items():
                if y < years.min() or y > years.max():
                    raise RuntimeError('Emissions for year %i not found in %s'%(y, biodis_file))
                year_idx = np.argmin(np.abs(y-years))
                emis = emis + f*fid.variables['data'][year_idx,m-1] # gC ‰/m²/day

        emis = emis * biodis_scale/86400.0 # gC ‰/m²/sec
        emis = 1.0E-6 * (self.molar_masses['CO2']/self.molar_masses['C']) * emis # kg CO2/m^2/sec (i.e., without the factor of 1000‰)

        # coarsen to zoom
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        ret_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # kg/gridbox/sec

        return ret_arr

    def bioDis(self, ts, te, *args):
        """
        The terrestrial disequilibrium flux is given by John's files in Kg 14CO2/month, whereas we want them in
        Kg of some artificial tracer per second. This part will return the total amount of the artificial
        tracer in Kg/sec between ts and te. To convert from Kg 14CO2 to Kg 12CO2 permil, we multiply by
        (44/46) * (frac_factor/r_std). There is no factor of 1000 because in our model Delta is a pure number
        without that factor of 1000. Also, CASA computes GPP and assumes that NPP=GPP/2. In reality, NPP is closer to
        0.4 GPP. Therefore, we need to multiply the terrestrial disequilibrium flux as calculated from CASA by 0.8.
        """
        ym_dict = self.makeOverlap(ts, te, 'month')
        ret_arr = None
        biodis_file_pattern = self.rcf.get('C_D14C.emission.biodis.file_pattern')
        biodis_scale = self.rcf.get('C_D14C.emission.biodis.scale', 'float', default=0.8)
        var_prefix = self.rcf.get('C_D14C.emission.biodis.var_prefix')
        for (y,m), f in ym_dict.items():
            junk_date = datetime(y,m,1)
            file_name = junk_date.strftime(biodis_file_pattern)
            var_name = "%s_%i"%(var_prefix, junk_date.month)
            with my_Dataset(file_name, 'r') as fid:
                emis = biodis_scale * fid.variables[var_name][:] # nlat x nlon, Kg 14CO2/cell/month, for this month
            if ret_arr == None:
                ret_arr = np.zeros_like(emis)
            ret_arr = ret_arr + f * emis * (44./46.) * (self.frac_factor/self.r_std)
        dt = (te-ts).total_seconds()
        # ret_arr is now in Kg 12CO2 permil/cell, without the factor of 1000
        ret_arr = ret_arr/dt # kg/cell/s

        if len(args) > 0:
            region = args[0]
            nlat, nlon = ret_arr.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            ret_arr_perarea = ret_arr / self.dS_m2[(nlat,nlon)] # kg/m^2/s
            ret_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, ret_arr_perarea, False) # kg/gridbox/sec

        return ret_arr

    def convert_Bq_to_moles(self, bq):
        # 1 Bq = 1 decay/s
        # dN/dt = -N/tau
        half_life = 5730 * 365.25 * 86400 # half life in seconds
        tau = half_life/np.log(2.0)
        # N = (-dN/dt) * tau
        N = bq * tau # atoms of 14C
        NA = 6.023E23 # Avogadro's constant
        moles_14C = N / NA
        return moles_14C

    def Nuclear_Zazzeri_2018(self, ts, te, region):
        # Zazzeri et al (2018) provides the annual total 14CO2 production from nuclear power plants from 1972
        # through 2016. We use those totals and distribute them according to an earlier spatial pattern from
        # Graven & Gruber (2011).
        graven_gruber_total = self.rcf.get('C_D14C.nuclear.gravengruber.total', 'float') # kg 14CO2 for a year
        zazzeri_annual_total_file = self.rcf.get('C_D14C.nuclear.zazzeri.file')
        years, median_TBq = np.loadtxt(zazzeri_annual_total_file, delimiter=',', usecols=(0,1), unpack=True, skiprows=6)
        zazzeri_totals = {}
        for y,tb in zip(years, median_TBq):
            zazzeri_totals[int(y)] = (46./1000.) * self.convert_Bq_to_moles(1.0E12*tb) # kg 14CO2/year

        # To convert pure 14CO2 flux to Kg C\Delta, we need to multiply by
        # (44/46) * (A/r_std), where A = (0.975/(\del 13C + 1))^2
        ym_dict = self.makeOverlap(ts, te, 'month')
        emis = 0.0
        for (y,m), f in ym_dict.items():
            target_annual_total = zazzeri_totals[y]
            total_scale = target_annual_total/graven_gruber_total
            emis_c14 = total_scale * self.Graven_Gruber_2011(y,m) # kg 14CO2/cell/day
            d13c = self.atmos_delta_13c[y]/1000.0
            frac_factor = (0.975/(d13c+1.))**2
            emis = emis + f * emis_c14 * (44./46.) * (frac_factor/self.r_std) # kg CO2 per mille/cell/day, without 1000

        emis = emis/86400.0 # kg/cell/s

        # now coarsen to region
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        emis_perarea = emis / self.dS_m2[(nlat,nlon)] # kg/m^2/s
        ret_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis_perarea, False) # kg/gridbox/sec

        return ret_arr

    def Graven_Gruber_2011(self, year, month):
        file_name = self.rcf.get('C_D14C.nuclear.gravengruber.file')
        var_name = "graven_gruber__%i"%(month-1)
        with my_Dataset(file_name, 'r') as fid:
            emis = fid.variables[var_name][:] # nlat x nlon, Kg 14CO2/cell/month, for this month
        num_days = calendar.monthrange(year,month)[1]
        emis = emis/num_days # kg 14CO2/cell/day
        return emis

    def nucFlux(self, ts, te, *args):
        # The nuclear production flux, from Graven & Gruber, is in Kg 14CO2/month. To convert to Kg 12CO2
        # equivalent, we need to multiply by
        # (44/46) * (A/r_std), where A = (0.975/(\del 13C + 1))^2
        ym_dict = self.makeOverlap(ts, te, 'month')
        ret_arr = None
        for (y,m), f in ym_dict.items():
            junk_date = datetime(y,m,1)
            file_name = self.rcf.get('C_D14C.emission.nuclear.pattern')
            var_name = "graven_gruber__%i"%(junk_date.month-1)
            with my_Dataset(file_name, 'r') as fid:
                emis = fid.variables[var_name][:] # nlat x nlon, Kg 14CO2/cell/month, for this month
            if ret_arr == None:
                ret_arr = np.zeros_like(emis)
            ret_arr = ret_arr + f * emis * (44./46.) * (self.frac_factor/self.r_std)
        dt = (te-ts).total_seconds()
        # ret_arr is now in Kg 12CO2 permil/cell, without the factor of 1000
        ret_arr = ret_arr/dt # Kg 12CO2 permil/cell/s

        if len(args) > 0:
            region = args[0]
            nlat, nlon = ret_arr.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            ret_arr_perarea = ret_arr / self.dS_m2[(nlat,nlon)] # kg/m^2/s
            ret_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, ret_arr_perarea, False) # kg/gridbox/sec

        return ret_arr

    def createAtmosDel(self):
        """
        Same thing as createAtmosDel, except that it uses a de-seasonalized time series
        provided by the ccgg library at NWR.
        """
        atmos_delta_ip_file = self.rcf.get('atmospheric.D14C.timeseries.miller')
        atmos_delta_op_file = self.rcf.get('atmospheric.D14C.timeseries.output')
        # if the atmospheric delta file exists already, do nothing
        if os.path.exists(atmos_delta_op_file):
            sys.stderr.write("%s Atmospheric delta file %s already exist, not overwriting\n"%(self.pre_chars['warn'], atmos_delta_op_file))
            return

        years, dels = np.loadtxt(atmos_delta_ip_file, unpack=True)
        # filter out years before 1985, we are not interested
        idx = (years >= 1985.0)
        years = years[idx] ; dels = dels[idx]

        min_year = int(years.min())
        max_year = int(years.max()) + 1
        month_list = []
        frac_month_list = []
        cur_date = datetime(min_year, 1, 15)
        while cur_date < datetime(max_year, 1, 15):
            frac_secs = (cur_date - datetime(cur_date.year, 1, 1)).total_seconds()
            total_secs = (365.+calendar.isleap(cur_date.year)) * 86400.0
            frac_year = cur_date.year + frac_secs/total_secs
            if years.min() <= frac_year <= years.max():
                month_list.append(cur_date)
                frac_month_list.append(frac_year)
            cur_date = cur_date + relativedelta(months=1)
        spl = interpolate.UnivariateSpline(years, dels, k=1, s=0.0)
        interp_dels = spl(frac_month_list)/1000.0
        with my_Dataset(atmos_delta_op_file, 'w') as fid:
            fid.createDimension('ndate', 2)
            fid.createDimension('nobs', len(interp_dels))
            v = fid.createVariable('dates', np.int16, ('nobs', 'ndate'))
            v[:] = np.array([d.timetuple()[:2] for d in month_list], np.int16)
            v = fid.createVariable('Del_14C', np.float64, ('nobs',))
            v[:] = interp_dels.astype(np.float64)
            v = fid.createVariable('frac_year', np.float32, ('nobs',))
            v[:] = np.array(frac_month_list, np.float32)
            fid.time_series_file = atmos_delta_ip_file

    def createAtmosDel_JM(self):
        # same thing as createAtmosDel, except use a long term NH time series provided by John Miller
        atmos_delta_ip_file = self.rcf.get('atmospheric.D14C.timeseries.miller')
        atmos_delta_op_file = self.rcf.get('atmospheric.D14C.timeseries.output')
        # if the atmospheric delta file exists already, do nothing
        if os.path.exists(atmos_delta_op_file):
            sys.stderr.write("%s Atmospheric delta file %s already exist, not overwriting\n"%(self.pre_chars['warn'], atmos_delta_op_file))
            return

        years, dels = np.loadtxt(atmos_delta_ip_file, unpack=True)
        # filter out years before 1985, we are not interested
        idx = (years >= 1985.0)
        years = years[idx] ; dels = dels[idx]

        # sort the years and remove duplicates
        years, ID, counts = np.unique(years, return_inverse=True, return_counts=True)
        dels = np.bincount(ID, weights=dels)/counts
        spl = interpolate.UnivariateSpline(years, dels, k=1, s=2.0*len(years))

        min_year = int(years.min())
        max_year = int(years.max()) + 1
        month_list = []
        frac_month_list = []
        cur_date = datetime(min_year, 1, 15)
        while cur_date < datetime(max_year, 1, 15):
            frac_secs = (cur_date - datetime(cur_date.year, 1, 1)).total_seconds()
            total_secs = (365.+calendar.isleap(cur_date.year)) * 86400.0
            frac_year = cur_date.year + frac_secs/total_secs
            if years.min() <= frac_year <= years.max():
                month_list.append(cur_date)
                frac_month_list.append(frac_year)
            cur_date = cur_date + relativedelta(months=1)

        interp_dels = spl(frac_month_list)/1000.0

        with my_Dataset(atmos_delta_op_file, 'w') as fid:
            fid.createDimension('ndate', 2)
            fid.createDimension('nobs', len(interp_dels))
            v = fid.createVariable('dates', np.int16, ('nobs', 'ndate'))
            v[:] = np.array([d.timetuple()[:2] for d in month_list], np.int16)
            v = fid.createVariable('Del_14C', np.float64, ('nobs',))
            v[:] = interp_dels.astype(np.float64)
            v = fid.createVariable('frac_year', np.float32, ('nobs',))
            v[:] = np.array(frac_month_list, np.float32)
            fid.time_series_file = atmos_delta_ip_file

    def CosmogenicProd_201701(self):
        """
        John Miller reproduced the cosmogenic fields in Jan 2017, by following the methodology of the latest Masarik
        and Beer paper. This has a slightly different spatial pattern which varies from year to year, in contrast to
        Jocelyn's fixed pattern. The unit is kg14co2/month/cell. What is "1 month" according to John?
        """
        # If the output file already exists, we do not want to clobber it. This helps for OSSEs where we want to run the
        # assimilation step with the exact same inputs as the simulation step, and for ensemble runs where multiple members
        # might be writing into the same input folder, and clobbering each other's production files.
        output_file = self.rcf.get('cosmogenic.production.output')
        if os.path.exists(output_file):
            sys.stderr.write("%s Cosmogenic production file %s already exists, not overwriting\n"%(self.pre_chars['warn'], output_file))
            return
        checkDir(output_file)

        cosmogenic_scale = self.rcf.get('C_D14C.emission.cosmogenic.scale', 'float', default=1.0) # Could be 0.8, 1.6/2.02, or the product, 0.71
        file_pattern = self.rcf.get('C_D14C.emission.cosmogenic.file')
        var_name = self.rcf.get('C_D14C.emission.cosmogenic.varname')

        # the production is from 2000 to 2015 (inclusive)
        cosmo_year = np.arange(2000,2016)
        n_year = cosmo_year.shape[0]

        with my_Dataset(output_file, 'w') as fid:
            fid.createDimension('years', n_year)

            v = fid.createVariable('years', np.int32, ('years',))
            v[:] = cosmo_year

            v = fid.createVariable('annual_total', np.float64, ('years',))
            v.unit = 'Kg C_D14C/year'

            v = fid.createVariable('molar_totals', np.float64, ('years',))
            v.unit = 'Moles 14CO2/year'

            for region in self.zoom_regions_names:
                op_lats = self.lat_grid[region]
                op_lons = self.lon_grid[region]
                gid = fid.createGroup(region)
                gid.createDimension('nlat', len(op_lats)-1)
                gid.createDimension('nlon', len(op_lons)-1)
                v = gid.createVariable('production', np.float64, ('years', 'nlat', 'nlon'))
                v.unit = 'Kg C_D14C/second/gridbox'

            for iy, year in enumerate(cosmo_year):
                junk_date = datetime(year, 1, 1)
                input_file = junk_date.strftime(file_pattern)
                with my_Dataset(input_file, 'r') as ifid:
                    prod_jm = cosmogenic_scale * 12.0 * ifid.variables[var_name][:].sum(axis=0) # 2D pattern in Kg 14CO2/year/cell

                nlat_in, nlon_in = prod_jm.shape
                ip_lats = np.linspace(-90., 90., nlat_in+1)
                ip_lons = np.linspace(-180., 180., nlon_in+1)
                dS_in = self.dS_m2[(nlat_in, nlon_in)]

                molar_total = prod_jm.sum() * 1000.0 / 46.0 # moles 14CO2/year
                prod_jm = (44./46.) * (self.frac_factor/self.r_std) * prod_jm # Kg C_D14C/year/cell
                annual_total = prod_jm.sum()

                fid.variables['annual_total'][iy] = annual_total
                fid.variables['molar_totals'][iy] = molar_total

                num_secs = 86400.0 * (365.0 + calendar.isleap(year))
                prod_jm = prod_jm/num_secs/dS_in # Kg C_D14C/m^2/sec

                for region in self.zoom_regions_names:
                    gid = fid.groups[region]
                    op_lats = self.lat_grid[region]
                    op_lons = self.lon_grid[region]
                    gid.variables['production'][iy] = redistrib_flux.regrid_flux_submul(
                        ip_lats, ip_lons, op_lats, op_lons, prod_jm, False
                        ) # Kg CD14C/gridbox/sec

    def newCosmogenicProd(self):
        """
        John Miller created a new 14CO2 production field by following the methodology of the latest Masarik
        and Beer paper. This has a slightly different spatial pattern which varies from year to year, in
        contrast to Jocelyn's fixed pattern. The unit is mol 14C/1x1 grid cell/year.
        """
        cosmogenic_file = self.rcf.get('C_D14C.emission.cosmogenic.file') # production_mol_2000_2012_2d.sav
        cosmogenic_scale = self.rcf.get('C_D14C.emission.cosmogenic.scale', 'float') # 0.9, estimated by John Miller
        min_year = self.rcf.get('C_D14C.emission.cosmogenic.min_year', 'int')
        # Updating the cosmogenic production takes time and lags a few years behind real time, because different data
        # sources need to be combined. Therefore, we can decide to extend by a certain number of years, using the
        # average of previous years.
        extend_years = self.rcf.get('C_D14C.emission.cosmogenic.extend_years', 'int', default=0)

        # If the output file already exists, we do not want to clobber it. This helps for OSSEs where we want to run the
        # assimilation step with the exact same inputs as the simulation step, and for ensemble runs where multiple members
        # might be writing into the same input folder, and clobbering each other's production files.
        output_file = self.rcf.get('cosmogenic.production.output')
        if os.path.exists(output_file):
            sys.stderr.write("%s Cosmogenic production file %s already exists, not overwriting\n"%(self.pre_chars['warn'], output_file))
            return

        idl_dict = io.readsav(cosmogenic_file, python_dict=True)
        annual_prod = idl_dict['prodarr3d2'] # this is in moles/1x1 grid cell/year
        molar_totals = np.sum(np.sum(annual_prod * cosmogenic_scale, axis=1), axis=1)
        annual_prod = cosmogenic_scale * (self.frac_factor/self.r_std) * (annual_prod * 44./1000.) # Kg CD14C/1x1 grid cell/year
        annual_totals = np.sum(np.sum(annual_prod, axis=1), axis=1)

        n_year_in, nlat_in, nlon_in = annual_prod.shape
        n_year_out = n_year_in+extend_years
        cosmo_year = np.arange(min_year, min_year+n_year_out)
        ip_lats = np.linspace(-90.,90.,nlat_in+1)
        ip_lons = np.linspace(-180.,180.,nlon_in+1)
        dS_in = self.dS_m2[(nlat_in, nlon_in)]

        checkDir(output_file)
        with my_Dataset(output_file, 'w') as fid:
            fid.createDimension('years', n_year_out)

            v = fid.createVariable('years', np.int32, ('years',))
            v[:] = cosmo_year

            v = fid.createVariable('annual_total', np.float64, ('years',))
            v[:n_year_in] = annual_totals
            if extend_years > 0:
                v[n_year_in:n_year_out] = np.average(annual_totals)
            v.unit = 'Kg C_D14C/year'

            v = fid.createVariable('molar_totals', np.float64, ('years',))
            v[:n_year_in] = molar_totals
            if extend_years > 0:
                v[n_year_in:n_year_out] = np.average(molar_totals)
            v.unit = 'Moles 14CO2/year'

            for region in self.zoom_regions_names:
                op_lats = self.lat_grid[region]
                op_lons = self.lon_grid[region]
                gid = fid.createGroup(region)
                gid.createDimension('nlat', len(op_lats)-1)
                gid.createDimension('nlon', len(op_lons)-1)
                v = gid.createVariable('production', np.float64, ('years', 'nlat', 'nlon'))
                for i, y in enumerate(cosmo_year):
                    num_secs = (365.0+calendar.isleap(y)) * 86400.0 # seconds in that year
                    if i < n_year_in:
                        emis = annual_prod[i]/dS_in/num_secs # Kg CD14C/m^2/sec in that year
                    else:
                        print("Production does not exist for %i, using mean"%y)
                        emis = annual_prod.mean(axis=0)/dS_in/num_secs # Kg CD14C/m^2/sec in that year
                    v[i] = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # Kg CD14C/gridbox/sec
                v.unit = 'Kg C_D14C/second/gridbox'

    def parseCosmogenicProd(self):
        """
        The cosmogenic production is known in moles 14CO2 per year for a number of years. Here,
        we will write out a file, which will have, per zoom region, the production at the top
        of the atmosphere per grid cell, in Kg C_D14C/second/gridcell. The vertical redistribution
        is not specified here. There are three types of vertical redistribution possible:

        (1) The entire production is in the stratosphere, and the mass of 14CO2 added in each layer
            is proportional to the airmass in that layer. This results in 14C addition with a constant
            mixing ratio in the stratosphere and zero elsewhere. The layers in the stratosphere are
            not determined dynamically. Rather, they're climatological, layers 17:24 (F90) for
            tropo25, 18:31 (F90) for tropo34. This is coded in emission_fwd_C_D14C.F90, in the
            subroutine Emission_fwd_after_read. This choice is called 'c14proda' in John's mixing
            ratio files.

        (2) The production in a column is first distriuted according to the mass in each layer,
            so that the 14CO2 mixing ratio added is uniform vertically. Then, this addition is
            redistributed linearly with mid-layer altitude, so that more is added to the layers
            at the top. This is called 'c14prodb' in John's mixing ratio files.

        (3) The production in a column is distributed according to the mass in each layer, so that
            the change in the 14CO2 mixing ratio due to this addition is a constant vertically. This
            is just the first step of choice (2) above. This is called 'c14prodc' in John's mixing
            ratio files.

        All of these choices should be coded up in emission_fwd_C_D14C.F90/emission_fwd_after_read.
        However, John thinks that choice (1) is the best, so I have only coded that up in F90 so far.
        If in the future I need to code up (2) and/or (3), I will also need to add an rc key to
        specify which vertical redistribution choice to use.
        """
        # If the file exists, return
        output_file = self.rcf.get('cosmogenic.production.output')
        if os.path.exists(output_file):
            return

        self.cosmogenic_file = self.rcf.get('%s.emission.cosmogenic.file'%self.tracer) # total_atm_smooth_production.txt (a pattern)
        self.cosmogenic_iav = self.rcf.get('%s.emission.cosmogenic.timevar'%self.tracer) # colin_prod_scalar.txt (global totals by year)
        self.cosmogenic_scale = self.rcf.get('%s.emission.cosmogenic.scale'%self.tracer, 'float') # 0.80198
        # 1.6/2.02 = 0.80198 is the ratio required to balance the budget of ocean decays
        # 1.65/2.02 is the ratio of Kovaltsov: Masarik and Beer

        production_pattern = np.loadtxt(self.cosmogenic_file) # 180x360 array that adds up to 530.86, moles of 14C/yr
        record_type = dtype([('year', np.int32), ('scale', np.float64)])
        cosmo_year, cosmo_scale = np.loadtxt(self.cosmogenic_iav, skiprows=1, unpack=True, dtype=record_type)
        # convert from moles 14C/yr to Kg C_D14C/yr
        production_pattern = (self.frac_factor/self.r_std) * production_pattern * 44. * self.cosmogenic_scale / 1000.0
        # multiply by the scale factors to get IAV
        yearly_pattern = np.zeros((len(cosmo_year),)+production_pattern.shape, np.float64)
        yearly_totals = np.zeros(len(cosmo_year), np.float64)
        for i, (y,s) in enumerate(zip(cosmo_year, cosmo_scale)):
            yearly_pattern[i] = s * production_pattern / (365.0+calendar.isleap(y)) / 86400.0 # Kg C_D14C/sec/gridcell
            yearly_totals[i] = s * production_pattern.sum()
        # create empty arrays for holding production per region
        year_patt_dict = {}
        for region, xlims, ylims in zip(self.zoom_regions_names, self.zoom_regions_lon, self.zoom_regions_lat):
            year_patt_dict[region] = np.zeros((len(cosmo_year), ylims[2], xlims[2]), np.float64)
        for i, patt in enumerate(yearly_pattern):
            junk_dict = self.CoarsenEmissionsByZoom(patt)
            for region in self.zoom_regions_names:
                year_patt_dict[region][i] = junk_dict[region]

        # Now write to file
        checkDir(output_file)
        with my_Dataset(output_file, 'w') as fid:
            fid.createDimension('years', len(cosmo_year))
            v = fid.createVariable('years', np.int32, ('years',))
            v[:] = cosmo_year
            v = fid.createVariable('annual_total', np.float64, ('years',))
            v[:] = yearly_totals
            v.unit = 'Kg C_D14C/year'
            for region in self.zoom_regions_names:
                gid = fid.createGroup(region)
                gid.createDimension('nlat', year_patt_dict[region][0].shape[0])
                gid.createDimension('nlon', year_patt_dict[region][0].shape[1])
                v = gid.createVariable('production', np.float64, ('years', 'nlat', 'nlon'))
                v[:] = year_patt_dict[region]
                v.unit = 'Kg C_D14C/second/gridbox'

    # def LoopThroughPeriods(self, **kwargs):
        # self.Emission[self.tracer]['tf_bb_diurnal'] =  None
        # for region in self.zoom_regions_names:
            # categories = self.Emission[region][self.tracer]['categories']
            # for cat in categories:
                # # Should we multiply emissions by certain factors over certain regions? Will be applied inside the time loop.
                # num_scales = self.rcf.get('emission.%s.%s.num_scales'%(self.tracer, cat), 'int', default=0)
                # if num_scales > 0:
                    # print("Emissions for %s/%s will be scaled heterogeneously"%(self.tracer, cat))

                # # Should we scale errors for this category based on masks? Will be applied inside the time loop.
                # scale_error = self.rcf.get('%s.%s.scale_error'%(self.tracer, cat), 'bool', default=False)
                # if scale_error:
                    # print("Errors for %s/%s to be heterogeneously scaled"%(self.tracer, cat))

                # for time_index, time in enumerate(self.Emission[region][self.tracer][cat]['time_interval']['time_mid']):
                    # time_start = self.Emission[region][self.tracer][cat]['time_interval']['time_start'][time_index]
                    # time_end   = self.Emission[region][self.tracer][cat]['time_interval']['time_end'][time_index]
                    # sec_period = (time_end-time_start).total_seconds()
                    # readFlux = getattr(self, self.rcf.get('%s.%s.routine'%(self.tracer, cat)))

                    # coarse_emis = self.CoarsenEmissionsByZoom(readFlux(time_start, time_end))
                    # if num_scales > 0:
                        # coarse_emis[region] = self.multiplyEmission(coarse_emis[region], region, cat)

                    # self.Emission[region][self.tracer][cat]['emission_data'][time_index,:,:] = coarse_emis[region]

                    # if scale_error:
                        # self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:] = self.multiplyError(region, cat, emis=coarse_emis[region])

                    # print("%20s %s-%s %10s : %20.6f Tg"%(
                        # cat, time_start.strftime("%Y/%m/%d"), time_end.strftime("%Y/%m/%d"),
                        # region, sec_period*coarse_emis[region].sum()*1.0e-9))

        # # The method to get the cosmogenic production depends on an rc setting
        # getattr(self, self.rcf.get('%s.cosmogenic production.routine'%self.tracer))()
        # # Write out the D14C time series for later use
        # getattr(self, self.rcf.get('C_D14C.atmospheric delta.routine'))()

    def LoopThroughPeriods(self, **kwargs):
        super().LoopThroughPeriods(**kwargs)

        # The method to get the cosmogenic production depends on an rc setting
        getattr(self, self.rcf.get('%s.cosmogenic production.routine'%self.tracer))()
        # Write out the D14C time series for later use
        getattr(self, self.rcf.get('C_D14C.atmospheric delta.routine'))()

class CO2_natural(CO2_Emission_Components):
    """
    This class assembles the biospheric and oceanic fluxes that go into making CO2_nat. The biospheric fluxes
    come from CASA GFED 3.1, and the fire fluxes from GFED 3.1.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_natural, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_nat'
        self.MolarMass = 44.00995 * 1.e-3 # to convert from moles of CO2 to kg CO2
        self.output_dir = os.path.dirname(self.emission_file_name)
        # Some variables to prevent reading in the same file over and over
        self.current_files = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}}
        self.current_emis = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}}
        self.current_dates = {'ocean': None, 'bio': None, 'fire': {'monthly': None, 'daily': None, 'hourly': None}}
        # This class combines NEE and fires. We want to know what they are separately. So we define a structure
        # to store their totals for each region.
        self.total_emission = dict.fromkeys(self.zoom_regions_names)
        for region in self.zoom_regions_names:
            self.total_emission[region] = {'bio': 0.0, 'fire': 0.0}
        self.optim_mc = not self.rcf.get('emission.CO2.daily_cycle.overwrite', 'bool', default=True)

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

        """
        for year in range(start_year, end_year+1):
            for month in range(1,13):
                self.consolidateMonth(year, month)

    def consolidateMonth(self, year, month):
        # Helper function to consolidateFluxFiles
        dst_dir = self.consolidated_dir
        fmt = '%Y%m%d%H%M'
        src_fmt = os.path.join(self.consolidated_dir, '%Y', '%m')
        dt = timedelta(hours=3)
        num_days = calendar.monthrange(year, month)[1]
        file_list = []
        for day in range(1, num_days+1):
            for hr in range(8):
                cur_date = datetime(year, month, day) + hr*dt
                next_date = cur_date + dt
                src_dir = cur_date.strftime(src_fmt)
                file_name = '_'.join(['flux1x1', cur_date.strftime(fmt), next_date.strftime(fmt)+'.nc'])
                file_name = os.path.join(src_dir, file_name)
                if not os.path.exists(file_name):
                    sys.stderr.write('File %s does not exist\n'%os.path.basename(file_name))
                    return
                file_list.append(file_name)
        dst_file = os.path.join(dst_dir, 'flux_%04i%02i.nc'%(year, month))
        if os.path.exists(dst_file):
            os.remove(dst_file)
        sbp_comm = ['ncrcat', '-L 5', '-4', '-O'] + file_list + [dst_file]
        print('Merging %04i/%02i .... '%(year, month), end=' ')
        sys.stdout.flush()
        subprocess.check_call(sbp_comm)
        print('done!')

    def readBioFireFlux(self, start_time, region):
        secs_per_granule = self.rcf.get('%s.terrestrial flux.source.resolution.temporal'%self.tracer, 'int')

        bio_flux_routine = getattr(self, self.rcf.get('%s.biosphere flux.routine'%self.tracer))
        bio_arr = bio_flux_routine(start_time, region)
        # The emission is returned in Kg CO2/grid cell/second, so we can add that to self.total_emission
        self.total_emission[region]['bio'] += (bio_arr.sum() * secs_per_granule)

        fire_flux_routine = getattr(self, self.rcf.get('%s.fire flux.routine'%self.tracer))
        fire_arr = fire_flux_routine(start_time, region)
        self.total_emission[region]['fire'] += (fire_arr.sum() * secs_per_granule)

        return bio_arr+fire_arr

class CO2_fossil(CO2_Emission_Components):
    """
    This class assembles the CO2 fossil fuel flux.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_fossil, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_ff'
        # On zeus this is /scratch2/portfolios/BMC/co2/Sourish.Basu/tm5_inputs/emissions_CO2/CT2013/unopt/ei-b3oifmu/%Y/%m
        self.MolarMass = 44.00995 * 1.e-3 # to convert from moles of CO2 to kg CO2
        self.output_dir = os.path.dirname(self.emission_file_name)

    def makeAnnualAverage(self, year):
        """
        From the monthly flux files in self.consolidated_dir, create a new set of files that have the same annual total per pixel,
        but have no temporal variation within a year. In that case, there is no need to store those fields at three hourly time
        scales. Instead, we will store one yearly average flux.
        """
        input_dir = self.consolidated_dir
        output_dir = os.path.join(self.consolidated_dir, 'annual_average')
        if not os.path.isdir(output_dir):
            os.makedirs(output_dir)
        total_fossil_flux = np.zeros((180,360), np.float64)
        for month in range(1,13):
            file_name = os.path.join(input_dir, 'flux_%04i%02i.nc'%(year, month))
            with my_Dataset(file_name, 'r') as fid:
                fossil_flux = fid.variables['fossil_flux_imp'][:] # 3-hourly, in mol C/m^2/s
            fossil_flux = 3600.0 * 3.0 * np.sum(fossil_flux, axis=0) # now in mol C/m^2 over the entire month
            total_fossil_flux += fossil_flux
        secs_in_year = 86400.0 * (365.0+calendar.isleap(year))
        intensive_flux = total_fossil_flux/secs_in_year # back to mol C/m^2/s
        output_file = os.path.join(output_dir, 'annual_average_fossil_flux_%04i.nc'%year)
        if os.path.exists(output_file):
            os.remove(output_file)
        with my_Dataset(output_file, 'w') as fid:
            fid.createDimension('lat', 180)
            fid.createDimension('lon', 360)

            var = fid.createVariable('fossil_flux_intensive', np.float64, ('lat', 'lon'))
            var[:] = intensive_flux
            var.unit = 'mol C/m^2/sec'

            var = fid.createVariable('fossil_flux_per_area', np.float64, ('lat', 'lon'))
            var[:] = total_fossil_flux
            var.unit = 'mol C/m^2'

            dS = self.dS_m2[(180,360)]
            intensive_flux = dS * intensive_flux # in mol C/gridbox/s
            var = fid.createVariable('fossil_flux_per_time', np.float64, ('lat', 'lon'))
            var[:] = intensive_flux
            var.unit = 'mol C/sec'

            total_fossil_flux = dS * total_fossil_flux # in mol C/gridbox
            var = fid.createVariable('fossil_flux', np.float64, ('lat', 'lon'))
            var[:] = total_fossil_flux
            var.unit = 'mol C/gridbox'

class CO2_fossil_CDIAC_diurnal(CO2_fossil):
    """
    Same as the class CO2_fossil, except that it implements diurnal variation according to Ray
    Nassar's algorithm.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_fossil_CDIAC_diurnal, self).__init__(*args, **kwargs)
        if self.rcf.get('%s.fossil fuel.dailycycle'%self.tracer, 'bool'):
            self.readFFScaling()
        self.output_dir = os.path.dirname(self.emission_file_name)
        self.apply_weekly_fac = self.rcf.get('CO2_ff.emission.weeklycycle', 'bool', default=False)
        self.current_files = {'fossil': None}
        self.current_emis = {'fossil': None}
        self.current_dates = {'fossil': None}
        self.current_region_flux = dict.fromkeys(self.zoom_regions_names)

    def readFossil_annual_av(self, start_time, region):
        # Same as self.readFossil, except that it reads from an annual average flux file
        file_name = os.path.join(self.consolidated_fos_dir, 'annual_average', start_time.strftime("annual_average_fossil_flux_%Y.nc"))
        if file_name != self.current_files['fossil']:
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['fossil'] = self.MolarMass * fid.variables['fossil_flux_intensive'][:] # in Kg CO2/m^2/sec
            # coarsen once for this year
            nlat, nlon = self.current_emis['fossil'].shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            for reg_name in self.zoom_regions_names:
                op_lats = self.lat_grid[reg_name]
                op_lons = self.lon_grid[reg_name]
                self.current_region_flux[reg_name] = \
                    redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,self.current_emis['fossil'],False) # in Kg CO2/gridbox/sec
            self.current_files['fossil'] = file_name
        return_arr = self.current_region_flux[region]
        if self.writeCycle:
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() / self.fossil_src_granularity.total_seconds() )
            return_arr = return_arr * self.daily_factors[region][hr_idx]
        return return_arr

    # def LoopThroughPeriods(self):
        # """
        # A single call to self.readFossil gives the flux (in Kg CO2/cell/sec) during a three hour time window. This routine
        # aggregates those fluxes into total flux over a given period, and writes out the daily cycle files. This is complicated
        # if the granularity of emissions is different for different categories. For each category, we will write a different
        # daily cycle file, and at the end of the subroutine we will assemble them together into one daily cycle file per day.
        # """
        # self.dailycycle_dates = set()
        # self.Emission[self.tracer]['tf_bb_diurnal'] =  None
        # subperiod_var = False

        # for ireg, region in enumerate(self.zoom_regions_names):
            # categories = self.Emission[region][self.tracer]['categories']
            # for icat, cat in enumerate(categories):
                # # What is the routine which is supposed to read fluxes for this category?
                # flux_routine = self.rcf.get('%s.%s.routine'%(self.tracer, cat))
                # readFlux = getattr(self, flux_routine)
                # write_cycle = self.rcf.get('%s.%s.dailycycle'%(self.tracer, cat), 'bool', default=False)
                # subperiod_var = subperiod_var or write_cycle

                # # What is the temporal resolution of this flux?
                # cat_granularity_sec = self.rcf.get('%s.%s.source.resolution.temporal'%(self.tracer, cat), 'int')
                # cat_granularity = timedelta(seconds=cat_granularity_sec)

                # for time_index, time in enumerate(self.Emission[region][self.tracer][cat]['time_interval']['time_mid']):
                    # time_start = self.Emission[region][self.tracer][cat]['time_interval']['time_start'][time_index]
                    # time_end   = self.Emission[region][self.tracer][cat]['time_interval']['time_end'][time_index]
                    # sec_period = (time_end - time_start).total_seconds()
                    # # How many three hour periods are there in this time window?
                    # del_period = int(sec_period/cat_granularity_sec)
                    # nlat, nlon = self.zoom_info[region]['jm'], self.zoom_info[region]['im']
                    # emission_fine = np.zeros((del_period, nlat, nlon), np.float64)
                    # emission_coarse = np.zeros((nlat, nlon), np.float64) # this one will hold the total emission over this time period
                    # i_time = 0
                    # cur_time = time_start
                    # while cur_time < time_end:
                        # emission_fine[i_time] = readFlux(cur_time, region)
                        # i_time += 1
                        # cur_time += cat_granularity

                    # # Do we need to scale the emissions over any region?
                    # num_scales = self.rcf.get('emission.%s.%s.num_scales'%(self.tracer, cat), 'int', default=0)
                    # if num_scales > 0:
                        # emission_fine = self.multiplyEmission(emission_fine, region, cat)

                    # # what is the total emission?
                    # for emis in emission_fine:
                        # emission_coarse += (emis * cat_granularity_sec)

                    # # print total, remembering that emission_coarse is now in Kg CO2/gridbox/period
                    # print "%20s %s-%s %10s : %20.6f Tg"%(cat, time_start.strftime("%Y/%m/%d"), \
                        # time_end.strftime("%Y/%m/%d"), region, emission_coarse.sum()*1.0e-9)
                    # emission_coarse = emission_coarse/sec_period # bring back to per second
                    # self.Emission[region][self.tracer][cat]['emission_data'][time_index,:,:] = emission_coarse

                    # # Fill up the emission error structure
                    # sep_error = self.rcf.get('%s.%s.sep_error'%(self.tracer, cat), 'bool', default=False)
                    # if sep_error:
                        # err_routine = self.rcf.get('%s.%s.error.routine'%(self.tracer, cat))
                        # readSpread = getattr(self, err_routine)
                        # self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:] = readSpread(time_start, time_end, region)

                    # if write_cycle:
                        # # take the average out of emission_fine
                        # emission_fine = emission_fine - np.average(emission_fine, axis=0)
                        # cur_time = time_start
                        # i_time = 0
                        # # How many self.granularity are there in one day?
                        # time_steps_per_day = 86400/cat_granularity_sec
                        # while cur_time < time_end:
                            # t_idx_1 = i_time * time_steps_per_day
                            # t_idx_2 = (i_time+1) * time_steps_per_day
                            # file_name = os.path.join(self.output_dir, \
                                # 'dailycycle_temp_%s_cat%i_%s.nc'%(region,icat,cur_time.strftime("%Y%m%d")))
                            # self.dailycycle_dates.add(cur_time)
                            # if os.path.exists(file_name):
                                # os.remove(file_name)
                            # checkDir(file_name)
                            # fid = my_Dataset(file_name, 'w')
                            # fid.createDimension('nt', time_steps_per_day)
                            # fid.createDimension('nlat', emission_fine.shape[1])
                            # fid.createDimension('nlon', emission_fine.shape[2])
                            # v = fid.createVariable('emission_anomaly', np.float64, ('nt','nlat','nlon'))
                            # v[:] = emission_fine[t_idx_1:t_idx_2]
                            # fid.close()
                            # i_time += 1
                            # cur_time += timedelta(days=1)

        # if subperiod_var:
            # # In case we're doing a MC estimation of posterior covariance, do not overwrite daily cycle files
            # # That should be specified as an rc key, not here
            # self.consolidateDailyCycles()

        # # Free up memory
        # del self.current_files, self.current_dates, self.current_emis

class CO2_fossil_distrib(CO2_fossil_CDIAC_diurnal, CO2_Emission_Components):
    """
    This class reads the regridded ODIAC or FFDAS emissions created with hourly resolution.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_fossil_distrib, self).__init__(*args, **kwargs)
        # If we use this class in an OSSE, we might want to use the diurnal pattern I derived from TIMES, or the diurnal pattern
        # from the "true" emissions. If the latter, we do not want to overwrite diurnal cycle files already in place. The easiest
        # way/hack to ensure that is to fool this class into thinking that it's part of a Monte Carlo ensemble, so that it will
        # not overwrite daily cycle files created by another member of the ensemble.
        self.optim_mc = not self.rcf.get('emission.CO2.daily_cycle.overwrite', 'bool', default=True)

class CO2_fossil_ODIAC(CO2_fossil_CDIAC_diurnal):

    def __init__(self, *args, **kwargs):
        super(CO2_fossil_ODIAC, self).__init__(*args, **kwargs)
        self.odiac_filepatt = self.rcf.get('emissions.ODIAC.CO2.file_pattern')
        self.current_month = None
        self.fossil_emis_coarse = dict.fromkeys(self.zoom_regions_names)
        # When we use these emissions in an OSSE -- and that's the only place we will use them -- we do not want to overwrite
        # the daily cycles with ODIAC-derived daily cycles. So the hack to prevent that is the following line.
        self.optim_mc = True

    def readFossil(self, start_time, region):
        if (start_time.year, start_time.month) != self.current_month:
            file_name = start_time.strftime(self.odiac_filepatt)
            with my_Dataset(file_name, 'r') as fid:
                fossil_emis = fid.variables['land'][start_time.month-1] + fid.variables['intl_bunker'][start_time.month-1] # gC/m^2/day

            fossil_emis = (44.0/12.0) * 1.0E-3 * fossil_emis / 86400.0 # Kg CO2/m^2/sec

            # Now coarsen, or in this case, since it's already at 1x1, subset
            nlat, nlon = fossil_emis.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            for reg in self.zoom_regions_names:
                op_lats = self.lat_grid[reg]
                op_lons = self.lon_grid[reg]
                self.fossil_emis_coarse[reg] = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,fossil_emis,False) # in Kg CO2/gridbox/sec

            self.current_month = (start_time.year, start_time.month)

        if self.writeCycle:
            granularity_sec = self.rcf.get('%s.fossil fuel.source.resolution.temporal'%self.tracer, 'int')
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() / granularity_sec )
            if self.apply_weekly_fac:
                day_idx = start_time.timetuple().tm_wday
                return_arr = self.fossil_emis_coarse[region] * self.daily_factors[region][hr_idx] * self.weekly_factors[region][day_idx]
            else:
                return_arr = self.fossil_emis_coarse[region] * self.daily_factors[region][hr_idx]
        else:
            return_arr = self.fossil_emis_coarse[region]

        return return_arr

class CO2_fossil_trend_detection(CO2_fossil_CDIAC_diurnal):
    """
    For the trend detection OSSE, we will use 2015 (or 2010?) emissions in 2000 as the base year emissions.Then we will impose
    a trend based on the 2010-2030 emissions read in from a file. For now, we use ODIAC to construct that base year emission.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_fossil_trend_detection, self).__init__(*args, **kwargs)
        self.fossil_emis_coarse = dict.fromkeys(self.zoom_regions_names)
        # Has the base year already been read?
        self.read_base_year = False
        # Do we need to impose a trend?
        self.impose_ff_trend = self.rcf.get('emissions.CO2.impose.ff_trend', 'bool')
        if self.impose_ff_trend:
            # What should be the base year? This is the year whose emissions will be used for the year 2000 emission. Typically 2015.
            self.base_year = self.rcf.get('emissions.CO2.trend_simul.base_year', 'int')
            # The trend should be imposed w.r.t. which year? Typically 2000.
            self.orig_year = self.rcf.get('emissions.CO2.trend_simul.orig_year', 'int')
            # What are the trends to be imposed? Read tables from the following files
            bau_file = self.rcf.get('emissions.CO2.trend_simul.bau_table')
            indc_file = self.rcf.get('emissions.CO2.trend_simul.indc_table')
            which_trend = self.rcf.get('emissions.CO2.trend_simul.trend')
            if which_trend.upper() == 'BAU':
                self.emis_trends = self.ReadTrends(bau_file)
            elif which_trend.upper() == 'INDC':
                self.emis_trends = self.ReadTrends(indc_file)
            else:
                raise RuntimeError("Trend scenario %s not defined"%which_trend)
            # which file contains the country masks?
            country_mask_file = self.rcf.get('emissions.CO2.trend_simul.country_mask_file')
            self.country_masks = self.ReadCountryMask(country_mask_file, list(self.emis_trends.keys()))

    def ReadTrends(self, file_name):
        with open(file_name, 'r') as fid:
            all_lines = fid.readlines()
        # the first line contains the years
        years = np.array([float(y) for y in all_lines[0].split(',')[1:]])
        # ignore the first two lines
        all_lines = all_lines[2:]
        country_emis = {}
        for line in all_lines:
            country_name = line.split(',')[0].strip()
            country_emis[country_name] = np.array([float(y) for y in line.split(',')[1:]])

        # Subtract all countries from Globe to derive emissions for 'rest'
        major_countries = list(country_emis.keys())
        major_countries.remove('Globe')
        major_total = np.zeros_like(country_emis['Globe'])
        for country in major_countries:
            major_total += country_emis[country]
        country_emis['Rest'] = country_emis['Globe'] - major_total

        country_trends = dict.fromkeys(country_emis.keys())
        for country, emis in country_emis.items():
            spl = interpolate.InterpolatedUnivariateSpline(years, emis, k=1)
            emis_2010 = spl(2010.)
            emis_2030 = spl(2030.)
            # if emission in 2010 is "1", what is the slope required to reach 2030 emission?
            slope = (emis_2030-emis_2010)/(2030.-2010.)/emis_2010
            country_trends[country] = slope # fractional increment per year
            print('Emissions from %s will go up by %5.2f %%/yr'%(country, slope*100.0))

        return country_trends

    def ReadCountryMask(self, file_name, country_list):
        country_masks = {}
        with my_Dataset(file_name, 'r') as fid:
            country_names = fid.country_names_eng.split(';')
            msk = fid.variables['country_mask'][:]
            for country in country_list:
                if country in ['Globe', 'EU-15', 'Rest']:
                    continue
                country_idx = country_names.index(country) + 1
                country_masks[country] = np.where(msk == country_idx, 1.0, 0.0)

            # Now make the special region 'EU-15'
            eu15_countries = self.rcf.get('EU-15.constituent.countries').split(', ')
            eu15_msk = np.zeros(msk.shape, np.float32)
            for country in eu15_countries:
                country_idx = country_names.index(country) + 1
                eu15_msk = eu15_msk + np.where(msk == country_idx, 1.0, 0.0)
            eu15_msk = np.where(eu15_msk > 1.1, 1.0, eu15_msk)
            country_masks['EU-15'] = eu15_msk

        # now make the 'Rest' region
        all_others = 0.0
        for country in country_masks.keys():
            all_others = all_others + country_masks[country]
        if all_others.max() > 1.5:
            raise RuntimeError('Each pixel should belong to exactly one country')

        # now coarsen over all zoom regions
        ret_masks = dict.fromkeys(self.zoom_regions_names)
        for region in self.zoom_regions_names:
            ret_masks[region] = dict.fromkeys(country_masks.keys())
            all_countries = 0.0
            for country in country_masks.keys():
                ret_masks[region][country] = self.coarsenMask(country_masks[country], region)
                all_countries = all_countries + ret_masks[region][country]

            if all_countries.max() > 1.1:
                raise RuntimeError('Countries seem to be overlapping too much')

            ret_masks[region]['Rest'] = 1.0 - all_countries # rest of the world within this zoom region

        return ret_masks

    def readFossil_prior(self, start_time, region):
        """
        For the prior flux, we read in Miller/CT for self.base_year (typically 2010), take that to be the emission in
        self.orig_year (typically 2000), and apply a trend per country/region defined in self.emis_trends. Typically the
        trends are 'BAU', or business as usual.
        """
        if not self.read_base_year:
            base_year = self.rcf.get('emissions.CO2.trend_assim.base_year', 'int')
            base_date = start_time.replace(year=base_year)
            miller_filepatt = self.rcf.get('emissions.CO2.ff.miller.ct2015.filename')
            miller_filename = base_date.strftime(miller_filepatt)
            var_pfx = self.rcf.get('emissions.CO2.ff.miller.ct2015.var_pfx')

            days_in_year = (365.0 + calendar.isleap(base_year))
            secs_in_year = days_in_year * 86400.0

            with my_Dataset(miller_filename, 'r') as fid:
                nlat = len(fid.dimensions['LAT'])
                nlon = len(fid.dimensions['LON'])
                nmonth = 12
                fossil_emis = np.zeros((nmonth, nlat, nlon), np.float64)
                surf_area = self.dS_m2[(nlat, nlon)]

                for month in range(nmonth):
                    var_name = '%s%i'%(var_pfx, month+1)
                    # variable in file is GtC/yr
                    fossil_emis[month] = (44.0/12.0) * 1.0E12 * fid.variables[var_name][:] / secs_in_year / surf_area # Kg CO2/m^2/sec

            # now coarsen to whatever grid necessary
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            for reg in self.zoom_regions_names:
                self.fossil_emis_coarse[reg] = np.zeros((nmonth, self.zoom_info[reg]['jm'], self.zoom_info[reg]['im']), np.float64)
                op_lats = self.lat_grid[reg]
                op_lons = self.lon_grid[reg]
                for imonth in range(nmonth):
                    self.fossil_emis_coarse[reg][imonth] = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,fossil_emis[imonth],False) # in Kg CO2/gridbox/sec

            self.read_base_year = True

        # self.fossil_emis_coarse has emissions for self.orig_year, now we need to impose geographically distinct trends, if needed
        if self.impose_ff_trend:
            monthly_emis = self.fossil_emis_coarse[region][start_time.month-1]
            years_past = (start_time.year - self.orig_year)
            scaled_emis = np.zeros_like(monthly_emis)
            for country, country_mask in self.country_masks[region].items(): # will not have 'Globe', but will have 'Rest'
                country_trend = self.emis_trends[country]
                country_scale = (1.0 + years_past * country_trend)
                scaled_emis = scaled_emis + monthly_emis * country_mask * country_scale
        else:
            scaled_emis = self.fossil_emis_coarse[region][start_time.month-1]

        if self.rcf.get('%s.fossil fuel.dailycycle'%self.tracer, 'bool'):
            granularity_sec = self.rcf.get('%s.fossil fuel.source.resolution.temporal'%self.tracer, 'int')
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() / granularity_sec )
            # we will not apply weekly time factors, so forget the if block here
            scaled_emis = scaled_emis * self.daily_factors[region][hr_idx]

        return scaled_emis

    def readFossil_true(self, start_time, region):
        """
        For the true/nature run, we read in ODIAC emissions for self.base_year (typically 2015), take that to be the emission in
        self.orig_year (typically 2000), and apply a trend per country/region defined in self.emis_trends. Typically the trends
        are 'INDC', or according to the Paris INDC.
        """
        if not self.read_base_year:
            base_date = start_time.replace(year=self.base_year)
            odiac_filepatt = self.rcf.get('emissions.ODIAC.CO2.file_pattern')
            odiac_filename = base_date.strftime(odiac_filepatt)
            with my_Dataset(odiac_filename, 'r') as fid:
                fossil_emis = fid.variables['land'][:] + fid.variables['intl_bunker'][:] # gC/m^2/day

            fossil_emis = (44.0/12.0) * 1.0E-3 * fossil_emis / 86400.0 # Kg CO2/m^2/sec

            # now coarsen to whatever grid necessary
            nmonth, nlat, nlon = fossil_emis.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            for reg in self.zoom_regions_names:
                self.fossil_emis_coarse[reg] = np.zeros((nmonth, self.zoom_info[reg]['jm'], self.zoom_info[reg]['im']), np.float64)
                op_lats = self.lat_grid[reg]
                op_lons = self.lon_grid[reg]
                for imonth in range(nmonth):
                    self.fossil_emis_coarse[reg][imonth] = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,fossil_emis[imonth],False) # in Kg CO2/gridbox/sec

            self.read_base_year = True

        # self.fossil_emis_coarse has emissions for the year 2000 (self.orig_year), now we need to impose geographically distinct trends
        monthly_emis = self.fossil_emis_coarse[region][start_time.month-1]
        years_past = (start_time.year - self.orig_year)
        scaled_emis = np.zeros_like(monthly_emis)
        for country, country_mask in self.country_masks[region].items(): # will not have 'Globe', but will have 'Rest'
            country_trend = self.emis_trends[country]
            country_scale = (1.0 + years_past * country_trend)
            scaled_emis = scaled_emis + monthly_emis * country_mask * country_scale

        if self.rcf.get('%s.fossil fuel.dailycycle'%self.tracer, 'bool'):
            granularity_sec = self.rcf.get('%s.fossil fuel.source.resolution.temporal'%self.tracer, 'int')
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() / granularity_sec )
            # we will not apply weekly time factors, so forget the if block here
            scaled_emis = scaled_emis * self.daily_factors[region][hr_idx]

        return scaled_emis

class CO2_fossil_FFDAS(CO2_fossil_CDIAC_diurnal):

    def __init__(self, *args, **kwargs):
        super(CO2_fossil_FFDAS, self).__init__(*args, **kwargs)
        self.ffdas_filepatt = self.rcf.get('emissions.FFDAS.CO2.file_pattern')
        self.current_year = None
        self.fossil_emis_coarse = dict.fromkeys(self.zoom_regions_names)
        # # When we use these emissions in an OSSE -- and that's the only place we will use them -- we do not want to overwrite
        # # the daily cycles with FFDAS-derived daily cycles. So the hack to prevent that is the following line.
        # self.optim_mc = not self.rcf.get('emission.CO2.daily_cycle.overwrite', 'bool', default=True)

    def readFossil(self, start_time, region):
        if start_time.year != self.current_year:
            file_name = start_time.strftime(self.ffdas_filepatt)
            with my_Dataset(file_name, 'r') as fid:
                fossil_emis_fine = np.flipud(fid.variables['flux'][:]) # KgC/m^2/yr

            num_secs_in_year = 86400.0 * (365.0 + calendar.isleap(start_time.year))
            fossil_emis_fine = (44.0/12.0) * fossil_emis_fine / num_secs_in_year # Kg CO2/m^2/sec

            # Now coarsen
            nlat, nlon = fossil_emis_fine.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            for reg in self.zoom_regions_names:
                op_lats = self.lat_grid[reg]
                op_lons = self.lon_grid[reg]
                self.fossil_emis_coarse[reg] = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,fossil_emis_fine,False) # in Kg CO2/gridbox/sec

            self.current_year = start_time.year

        daily_cycle = self.rcf.get('%s.fossil fuel.dailycycle'%self.tracer, 'bool', default=False)
        if daily_cycle:
            granularity_sec = self.rcf.get('%s.fossil fuel.source.resolution.temporal'%self.tracer, 'int')
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() / granularity_sec )
            # We will not apply the weekly cycle here, because it's complicated, different longitudes will have different days of week
            return_arr = self.fossil_emis_coarse[region] * self.daily_factors[region][hr_idx]
        else:
            return_arr = self.fossil_emis_coarse[region]

        return return_arr

class CO2_fossil_EDGAR(CO2_fossil_CDIAC_diurnal):
    """
    For the radiocarbon OSSE, we want to start with a prior which is very different from CDIAC. We can use EDGARv4.2FT2010
    for this purpose.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_fossil_EDGAR, self).__init__(*args, **kwargs)
        self.edgar_dir = self.rcf.get('emissions.EDGAR.CO2.dir') # should be /scratch1/portfolios/BMC/co2/Sourish.Basu/tm5_inputs/fluxes/CO2/EDGARv4.2FT2010
        self.edgar_sectors = self.rcf.get('emissions.EDGAR.CO2.fossil_sectors').split() # should be '1A1a 1A1c ... 7A'
        self.current_year = -1
        self.fossil_emis_coarse = dict.fromkeys(self.zoom_regions_names)
        self.readBPGrowthRates()
        # When we use these emissions in an OSSE -- and that's the only place we will use them -- we do not want to overwrite the daily cycles
        # with EDGAR-derived daily cycles. We will need to set 'CO2_ff.daily_cycle.overwrite : F' in the rc file to ensure that.

    def readBPGrowthRates(self):
        file_name = self.rcf.get('emissions.EDGAR.CO2.growth_rates')
        # EDGAR gives emissions up to 2010, so we only need the scalings for 2011 onwards
        self.scaling_factors = dict.fromkeys([2011,2012,2013])
        ref_year = 2010
        with my_Dataset(file_name, 'r') as fid:
            years = list(fid.variables['years'][:])
            ref_idx = years.index(ref_year)
            ref_emis = fid.variables['fossil_fuel_co2'][:,:,ref_idx] # in mass/gridcell/year
            # now convert to a 0.1x0.1 grid
            nlat, nlon = ref_emis.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            op_lats = np.linspace(-90.,90.,1800+1)
            op_lons = np.linspace(-180.,180.,3600+1)
            ref_emis = redistrib_flux.regrid_fluxes_from_grid(ip_lats,ip_lons,op_lats,op_lons,ref_emis,False) # in mass/gridbox/year
            for year in self.scaling_factors.keys():
                idx = years.index(year)
                emis = fid.variables['fossil_fuel_co2'][:,:,idx]
                emis = redistrib_flux.regrid_fluxes_from_grid(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in mass/gridbox/year
                # I used to have the simple statement
                # self.scaling_factors[year] = where(abs(ref_emis) < 1.0E-10, 1.0, emis/ref_emis)
                # but it turn out that the emis/ref_emis is evaluated even when it's not needed, which throws a Warning.
                # So I need to create an array called ref_emis_idiotproof, which is 1.0E36 every time ref_emis is below 1.0E-10.
                # Then I will divide by that instead of ref_emis.
                ref_emis_idiotproof = np.where(np.abs(ref_emis) < 1.0E-10, 1.0E36, ref_emis)
                # In the construct below, whenever ref_emis is below 1.0E-10, the scaling factor is set to 1.
                # Therefore, the 1.0E36 elements of ref_emis_idiotproof are never used.
                self.scaling_factors[year] = np.where(np.abs(ref_emis) < 1.0E-10, 1.0, emis/ref_emis_idiotproof)
                del ref_emis_idiotproof

    def readFossil(self, start_time, region):

        if start_time.year != self.current_year:
            fossil_emis_fine = np.zeros((1800,3600), np.float64)
            # If we want emissions for a year after 2010, we will have to apply self.scaling_factors
            if start_time.year > 2010:
                file_year = 2010
            else:
                file_year = start_time.year

            for sector in self.edgar_sectors:
                file_name = 'v42_FT2010_CO2_excl_short-cycle_org_C_%4.4i_IPCC_%s.0.1x0.1.nc'%(file_year, sector)
                file_name = os.path.join(self.edgar_dir, file_name)
                with my_Dataset(file_name, 'r') as fid:
                    ff_emis = np.roll(fid.variables['emi_co2'][:], -1800, axis=1) # Now in kg CO2/m^2/sec
                fossil_emis_fine = fossil_emis_fine + ff_emis

            if start_time.year > 2010:
                fossil_emis_fine = fossil_emis_fine * self.scaling_factors[start_time.year]

            # Now coarsen
            nlat, nlon = fossil_emis_fine.shape
            ip_lats = np.linspace(-90.,90.,nlat+1)
            ip_lons = np.linspace(-180.,180.,nlon+1)
            for reg in self.zoom_regions_names:
                op_lats = self.lat_grid[reg]
                op_lons = self.lon_grid[reg]
                self.fossil_emis_coarse[reg] = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,fossil_emis_fine,False) # in Kg CO2/gridbox/sec

            self.current_year = start_time.year

        if self.rcf.get('%s.fossil fuel.dailycycle'%self.tracer, 'bool'):
            granularity_sec = self.rcf.get('%s.fossil fuel.source.resolution.temporal'%self.tracer, 'int')
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() / granularity_sec )
            if self.apply_weekly_fac:
                day_idx = start_time.timetuple().tm_wday
                return_arr = self.fossil_emis_coarse[region] * self.daily_factors[region][hr_idx] * self.weekly_factors[region][day_idx]
            else:
                return_arr = self.fossil_emis_coarse[region] * self.daily_factors[region][hr_idx]
        else:
            return_arr = self.fossil_emis_coarse[region]

        return return_arr

class CO2_fossil_Miller(CO2_fossil_CDIAC_diurnal):
    """
    For the radiocarbon OSSE we need to do, we will read fossil fuel emissions from the monthly emission files
    at /scratch1/portfolios/BMC/co2/Sourish.Basu/tm5_inputs/fluxes/CO2/Miller/ct13_c14basev7c instead of the CT2013
    inputs.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_fossil_Miller, self).__init__(*args, **kwargs)

    def ReadFossil_annual_av(self, start_time, region):
        # Read, e.g., /scratch3/BMC/co2/john/ct13_c14basev7c/eic-b2oifmf/output/fluxes/yearly/flux1x1_2011.nc
        fossil_fuel_var = self.rcf.get('emissions.miller.fossil.var_name')
        file_pattern = self.rcf.get('emissions.miller.annual.file.pattern')
        file_name = start_time.strftime(file_pattern)
        if file_name != self.current_files['fossil']:
            if not os.path.exists(file_name):
                raise RuntimeError('File %s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['fossil'] = fid.variables[fossil_fuel_var][0] # first axis has length 1
            self.current_files['fossil'] = file_name
        emis = self.MolarMass * self.current_emis['fossil'] # Kg CO2/m^2/sec

        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec

        if self.rcf.get('%s.fossil fuel.dailycycle'%self.tracer, 'bool'):
            granularity_sec = self.rcf.get('%s.fossil fuel.source.resolution.temporal'%self.tracer, 'int')
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() / granularity_sec )

            if self.apply_weekly_fac:
                day_idx = start_time.timetuple().tm_wday
                return_arr = return_arr * self.daily_factors[region][hr_idx] * self.weekly_factors[region][day_idx]
            else:
                return_arr = return_arr * self.daily_factors[region][hr_idx]

        return return_arr

    def readFossil(self, start_time, region):
        # On zeus, fossil_fuel_dir is /scratch1/portfolios/BMC/co2/Sourish.Basu/tm5_inputs/fluxes/CO2/Miller/ct13_c14basev7c
        fossil_fuel_var = self.rcf.get('emissions.miller.fossil.var_name')
        file_pattern = self.rcf.get('emissions.miller.file.pattern')
        file_name = start_time.strftime(file_pattern)
        if file_name != self.current_files['fossil']:
            if not os.path.exists(file_name):
                raise RuntimeError('File %s does not exist'%file_name)
            with my_Dataset(file_name, 'r') as fid:
                self.current_emis['fossil'] = fid.variables[fossil_fuel_var][:]
            self.current_files['fossil'] = file_name
        # Which day does this start_time correspond to?
        i_day = start_time.day - 1
        emis = self.MolarMass * self.current_emis['fossil'][i_day] # Kg CO2/m^2/sec
        # now convert to Kg CO2/gridbox/sec
        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO2/gridbox/sec

        if self.rcf.get('%s.fossil fuel.dailycycle'%self.tracer, 'bool'):
            granularity_sec = self.rcf.get('%s.fossil fuel.source.resolution.temporal'%self.tracer, 'int')
            hr_idx = int( (start_time - datetime(*start_time.timetuple()[:3])).total_seconds() / granularity_sec )

            if self.apply_weekly_fac:
                day_idx = start_time.timetuple().tm_wday
                return_arr = return_arr * self.daily_factors[region][hr_idx] * self.weekly_factors[region][day_idx]
            else:
                return_arr = return_arr * self.daily_factors[region][hr_idx]

        return return_arr
