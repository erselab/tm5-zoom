#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc, os
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import numpy as np
from tqdm import tqdm
from datetime import datetime, timedelta
from calendar import isleap
from netCDF4 import Dataset
from scipy import interpolate
from tm5_utils import redistrib_flux

from IniConc_base import InitialConcentration

class Miller_Model_Runs(InitialConcentration):

    def __init__(self, *args, **kwargs):
        super(Miller_Model_Runs, self).__init__(*args, **kwargs)
        # To get the input folder, we will need to add a week-specific folder to a more general folder
        input_folder = self.rcf.get('iniconc.miller.run.folder')
        miller_start_date = datetime.strptime(self.rcf.get('iniconc.miller.starting.date'), '%Y-%m-%d')
        miller_end_date = datetime.strptime(self.rcf.get('iniconc.miller.ending.date'), '%Y-%m-%d') + timedelta(days=7)
        # So which week does IniDate correspond to?
        if self.inidate < miller_start_date or self.inidate > miller_end_date:
            raise RuntimeError( 'Initial date %s is outside of the run window of %s'%(self.inidate.strftime('%c'), input_folder) )
        folder_date = miller_start_date
        while folder_date < miller_end_date:
            if self.inidate >= folder_date and self.inidate < folder_date + timedelta(days=7):
                break
            folder_date += timedelta(days=7)
        self.input_folder = os.path.join(input_folder, folder_date.strftime('%Y%m%d'))

    def CheckLateralDims(self, file_name, region):
        """
        The official CT code, as well as John's code, writes out only the "core" region for nam1x1, i.e., excluding the interface
        cells. This creates problems using those files to create my initial conditions, because my mix files expect the full region.
        So, we need to check whether the lateral dimensions in the file are as expected for this region.
        """
        with Dataset(file_name, 'r') as fid:
            lats = fid.variables['lat'][:]
            lons = fid.variables['lon'][:]

        if len(lats) != self.zoom_info[region]['jm'] or len(lons) != self.zoom_info[region]['im']:
            return False

        my_lat_mids = 0.5*(self.lat_grid[region][1:] + self.lat_grid[region][:-1])
        my_lon_mids = 0.5*(self.lon_grid[region][1:] + self.lon_grid[region][:-1])

        lat_abs_diff = np.abs(my_lat_mids - lats)
        lon_abs_diff = np.abs(my_lon_mids - lons)

        if np.any(lat_abs_diff > 1.0E-4) or np.any(lon_abs_diff > 1.0E-4):
            return False

        return True

    def ReadRug(self, species, date_time, lat_array):
        # Read NOAA's DEI flying carpet for species at date_time. The read array is length 41, going from SP to NP,
        # equally spaced in sine(latitude). The return array is of the same shape as lat_array.
        total_seconds_in_year = 86400.0 * (365.0 + isleap(date_time.year))
        total_seconds_elapsed = (date_time - datetime(date_time.year, 1, 1)).total_seconds()
        target_date = date_time.year + total_seconds_elapsed/total_seconds_in_year

        file_name = self.rcf.get('ccgg.dei.flying_carpet.%s'%species)
        _temp = np.loadtxt(file_name)
        rug_years = _temp[:,0]
        t_idx = np.argmin(np.abs(rug_years - target_date))
        value = _temp[t_idx, 1:] # on 41 latitudes

        sine_lat_src = np.linspace(-1.0, 1.0, len(value))
        sine_lat_tgt = np.sin(lat_array * np.pi/180.0)
        spl = interpolate.InterpolatedUnivariateSpline(sine_lat_src, value, k=1)
        ret_arr = spl(sine_lat_tgt)

        return ret_arr

class Miller_CO2_nat(Miller_Model_Runs):
    """
    This class creates the initial concentration field from CT2013 fields as produced by John Miller
    for the tracer CO2_nat. I have decided to assign all the CO2 to CO2_nat and start from CO2_ff = 0.
    John's files are all on 34 levels, while I want to use 25 levels, and I don't know how to regrid
    slopes. Therefore, I will convert John's masses into mixing ratios and then rebin.
    """
    def __init__(self, *args, **kwargs):
        super(Miller_CO2_nat, self).__init__(*args, **kwargs)
        # The filename pattern can be, e.g., ${tm5.data.input.dir}/starting_fields/Miller/TM5_restart_%Y%m%d_%H%M_
        # It will be understood that we need to add something like '_glb3x2.nc' or '_nam1x1.nc' after it.
        #self.iniconc_filePattern = self.rcf.get('iniconc.CO2.miller.input.filename') # only gets the 'TM5_restart_%Y%m%d_%H%M_' part
        #self.tracer_bg_name = self.rcf.get('iniconc.CO2.miller.CO2.bg.name')
        #self.tracer_names = self.rcf.get('iniconc.CO2.miller.CO2.tracers').split() # e.g., [ff, ocean, bio, fires]
        self.tracer = 'CO2_nat'
        #self.fscale = 657578.57

    def tracerMix(self, fid):
        ff_var = self.rcf.get('iniconc.miller.fossil.tracer') # to choose from multiple possible fossil fuels

        bg = fid.variables['bg'][0]
        bio = fid.variables['bio'][0] - bg
        oce = fid.variables['ocean'][0] - bg
        bmb = fid.variables['fires'][0] - bg
        fos = fid.variables[ff_var][0] - bg

        return bg+bio+oce+bmb+fos

    def readMixFile(self, i_reg, region):
        reg_shortname = self.rcf.get('my.region%1is'%(i_reg+1))
        t1 = self.inidate
        t2 = t1 + timedelta(hours=3)
        file_name = os.path.join(self.input_folder, 'molefrac_' + reg_shortname + t1.strftime('_%Y%m%d%H') + t2.strftime('_%Y%m%d%H.nc'))

        region_file_ok = os.path.exists(file_name) and self.CheckLateralDims(file_name, region)

        if region_file_ok:
            with Dataset(file_name, 'r') as fid:
                mix_ratio = self.tracerMix(fid)
                # read the input pressure levels
                pres_levels = fid.variables['press'][0]

        else:
            # This particular region definition does not exist, read from a global definition and regrid
            fallback_region = self.rcf.get('iniconc.miller.fallback.region')
            file_name = os.path.join(self.input_folder, 'molefrac_' + fallback_region + t1.strftime('_%Y%m%d%H') + t2.strftime('_%Y%m%d%H.nc'))
            print('Reading mixing ratio for tracer %s in region %s from %s'%(self.tracer, region, os.path.basename(file_name)))
            with Dataset(file_name, 'r') as fid:
                mix_glb = self.tracerMix(fid)
                # calculate the input pressure levels
                glb_sp = fid.variables['press'][0,0]

                nlat = len(fid.dimensions['lat'])
                nlon = len(fid.dimensions['lon'])
                nlev = len(fid.dimensions['level'])

            # we can use redistrib_flux.regrid_fluxes, because just like fluxes defined per unit area,
            # both the surface pressure and the mixing ratio need to be distributed with the surface area
            # of the grid cells as weights
            orig_lats = np.linspace(-90., 90., nlat+1)
            orig_lons = np.linspace(-180., 180., nlon+1)
            new_lats = self.lat_grid[region]
            new_lons = self.lon_grid[region]
            sp = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, glb_sp, True)
            mix_ratio = np.zeros((nlev, self.zoom_info[region]['jm'], self.zoom_info[region]['im']), np.float64)
            for ilev in range(nlev):
                mix_ratio[ilev] = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, mix_glb[ilev], True)

            pres_levels = np.zeros((self.AT.shape[0], sp.shape[0], sp.shape[1]), np.float64)
            for l in range(self.AT.shape[0]):
                pres_levels[l] = self.AT[l] + self.BT[l] * sp

        if mix_ratio.shape[0]+1 != len(self.AT):
            # Input mole fractions are on a different vertical grid, need to rebin
            new_mix_ratio = np.zeros((len(self.AT)-1, mix_ratio.shape[1], mix_ratio.shape[2]), np.float64)
            new_pres_levels = np.zeros((len(self.AT), mix_ratio.shape[1], mix_ratio.shape[2]), np.float64)
            for i in tqdm(range(mix_ratio.shape[1]), desc='Rebinning vertically'):
                for j in range(mix_ratio.shape[2]):
                    pres_in = pres_levels[:,i,j]
                    conc_in = mix_ratio[:,i,j]
                    pres_out = self.AT + self.BT*pres_levels[0,i,j]
                    new_mix_ratio[:,i,j] = self.VerticalRebin(conc_in, pres_in, pres_out)
            mix_ratio = new_mix_ratio
            pres_levels = new_pres_levels

        self.IniConc[region][self.tracer]['mixing_ratio'] = mix_ratio
        self.IniConc[region][self.tracer]['pressure_boundaries'] = pres_levels
        self.IniConc[region]['shape'] = mix_ratio.shape

    def AssembleIniconc(self):
        for i_reg,region in enumerate(self.region_names):
            self.readMixFile(i_reg, region)
        self.IniConc['type'] = 'mix'

class Miller_CO2_ff(Miller_Model_Runs):
    """
    This class creates a fossil fuel tracer with zero initial concentration
    """
    def __init__(self, *args, **kwargs):
        super(Miller_CO2_ff, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_ff'
        self.fscale = 657578.57

    def AssembleIniconc(self):
        for region in self.region_names:
            im = self.zoom_info[region]['im']
            jm = self.zoom_info[region]['jm']
            self.IniConc[region][self.tracer]['mixing_ratio'] = np.zeros((self.nlev, jm, im), np.float64)
            self.IniConc[region]['shape'] = self.IniConc[region][self.tracer]['mixing_ratio'].shape
        self.IniConc['type'] = 'mix'

class Miller_CD14C(Miller_Model_Runs):
    """
    This class initializes the C_D14C tracer by multiplying the CO2 concentrations with the right
    atmospheric Delta 14C value.
    """
    def __init__(self, *args, **kwargs):
        super(Miller_CD14C, self).__init__(*args, **kwargs)
        self.tracer = 'C_D14C'
        # some constants for C14 work
        self.pdb = 0.011112
        self.r_std = 1.176E-12
        self.ff_del13c = -29./1000. # del13c signature, on average, of fossil fuel

    def bias_to_subtract(self, lats):
        try:
            bias_file = self.rcf.get('iniconc.miller.subtract.c14_bias')
            lat, bias = np.loadtxt(bias_file, unpack=True, usecols=(1,3))
            so = np.argsort(lat)
            lat = lat[so] ; bias = bias[so]
            spl = interpolate.UnivariateSpline(lat, bias, s=500)
            lat_bias = spl(lats)
            print('Subtracting latitude-dependent bias in D14C')
        except KeyError:
            lat_bias = np.zeros(len(lats), np.float64)
        return lat_bias

    def atmosDelta(self, species):
        # convert self.inidate into fractional year
        secs_in_year = (365.+isleap(self.inidate.year)) * 86400.0
        secs_covered = (self.inidate - datetime(self.inidate.year, 1, 1)).total_seconds()
        frac_year = self.inidate.year + secs_covered/secs_in_year
        if species == '13co2':
            # returns the del13co2 value for the point in time given by self.inidate
            atmos_delta_file = self.rcf.get('co2c13.atmos.del.timeseries.highfreq')
        elif species == '14co2':
            atmos_delta_file = self.rcf.get('atmospheric.D14C.timeseries.miller') # not quite sure what this resolves to
        years, dels = np.loadtxt(atmos_delta_file, unpack=True)
        spl = interpolate.UnivariateSpline(years, dels, k=1, s=0.0)
        return spl(frac_year)/1000.0 # without the unnecessary factor of 1000

    def tracerMix(self, fid):
        # I used to have a lot of rc keys which made it very flexible to combine the different tracers. Unfortunately, that made
        # tracing errors rather difficult. Moreover, it's mostly redundant, because the variable names, for example, are not going
        # to change across several of John's model runs. So this routine is a straight up adaptation of mix_combinec14month_cy3_big.pro
        # that John sent me on 7 Apr 2016.
        eps_bio = self.rcf.get('iniconc.CO2.miller.13CO2.bio.eps', 'float')
        eps_oce = self.rcf.get('iniconc.CO2.miller.13CO2.oce.eps', 'float')
        alphaab = 1. - eps_bio/1000.
        alphaao = 1. - eps_oce/1000.
        del_13c = self.atmosDelta('13co2') # this is del_13co2, without the factor of 1000
        Ratm13 = 1. + del_13c # this is (C13:C)_air/(C13:C)_std

        # The pure CO2 fields
        bg = fid.variables['bg'][0]
        bio = fid.variables['bio'][0] - bg
        ocean = fid.variables['ocean'][0] - bg
        fires = fid.variables['fires'][0] - bg
        # Fossil fuel has three options, ff, ffb and ffc, so make an rc key to choose from them
        fos_var = self.rcf.get('iniconc.miller.fossil.tracer')
        ff = fid.variables[fos_var][0] - bg

        # Total CO2
        co2 = ff + bio + ocean + fires + bg

        # Background for C13
        bg13 = bg * self.pdb * Ratm13 # self.pdb = (C13:C)_std, so bg13 is in ppm

        # Construct the rest of the C13 budget
        c13nb = bio * Ratm13 * self.pdb * alphaab # bio
        c13no = ocean * Ratm13 * self.pdb * alphaao # ocean
        c13bmb = fires * Ratm13 * self.pdb * alphaab # fires
        c13fos = ff * self.pdb * (1. + self.ff_del13c) # fossil fuel, only 13C term, there will be no corresponding C14 term

        # Quick 13C budget for check big/little delta differences. The total 13C disequilibrium flux is 120 PgC permil/yr.
        # First, get the flux per second.
        c13dis_per_sec = 120.E15/365.25/86400.0/1000.0 # gC permil/sec, without the factor of 1000 of permil
        # Calculate the total accumulation since miller_start_date
        miller_start_date = datetime.strptime(self.rcf.get('iniconc.miller.starting.date'), '%Y-%m-%d')
        total_seconds = (self.inidate - miller_start_date).total_seconds()
        c13dis_total = c13dis_per_sec * total_seconds # Total C13 diseq flux accumulated, in grams C per mil (without 1000)
        c13dis_total_moles = c13dis_total/13.0 # moles C per mil (without 1000)
        # The total dry air mass in TM5 is 5.123192e+18 Kg, and molar mass is 28.94
        air_total_moles = 5.123192e+21/28.94
        # Go from moles C per mil to moles 13C
        c13dis_total_moles = c13dis_total_moles * self.pdb
        # Now make 13C mixing ratio in ppm of dry air
        c13dis = 1.0E6 * c13dis_total_moles/air_total_moles
        # Total 13C mixing ratio in ppm
        c13 = c13fos + c13nb + c13no + c13bmb + c13dis + bg13
        # Debug: print out the relative sizes of the different terms
        print('C13 bio = ', c13nb.mean())
        print('C13 oce = ', c13no.mean())
        print('C13 bg  = ', bg13.mean())
        print('C13 fos = ', c13fos.mean())
        print('C13 bmb = ', c13bmb.mean())
        print('C13 dis = ', c13dis)
        # small delta 13CO2, without factor of 1000.
        dc13 = c13/co2/self.pdb - 1.0

        # print the difference from the MBL value
        print('Mean difference of delta 13CO2 between budget and MBL value = %.3f per mil'%( 1000.0 * (dc13.mean() - del_13c) ))

        # alpha13 correction factor (from Jocelyn's Thesis: eq. A.29)
        alpha13 = 0.975/(1.+dc13)

        # Background for C14
        bg14 = fid.variables['bg14'][0]

        Ratm0 = bg14/bg/self.r_std # this is (C14:C12)_atm/(C14:C12)_std, or "fraction modern"

        # The C14 budget needs a correction due to the net bio and ocean fluxes
        c14nb = bio * Ratm0 * self.r_std * alphaab**2 # bio
        c14no = ocean * Ratm0 * self.r_std * alphaao**2 # ocean
        c14bmb = fires * Ratm0 * self.r_std * alphaab**2 # fires

        # free up some memory
        del bio, ocean, fires, ff, Ratm0
        del bg13, c13dis, c13fos, c13nb, c13no, c13bmb, c13, dc13

        # 14CO2 budget: ocean
        c14do = np.zeros_like(co2)
        for i in range(1,9):
            var_name = 'odiseqa%1i'%i
            c14do += (fid.variables[var_name][0] - bg14)

        # 14CO2 budget: biosphere, to be scaled by 0.8, represents reduced global carbon use efficiency (CUE) from 0.5 to 0.4 in CASA
        biodis_scale = self.rcf.get('iniconc.miller.biodis.scale', 'float')
        c14db = biodis_scale * (fid.variables['tdiseq'][0] - bg14)

        # The cosmogenic production field has several candidates, so need an rc key to choose
        var_name = self.rcf.get('iniconc.miller.production.tracer')
        cosmo_scale = self.rcf.get('iniconc.miller.cosmogenic.scale', 'float')
        c14prod = cosmo_scale * (fid.variables[var_name][0] - bg14)

        c14nuc = fid.variables['nuc'][0] - bg14

        # John Miller fixed the starting value of his C14 field to match JFJ in 2000. However, later investigation with more data revealed
        # that lowering the initial field by 3 per mil would provide better match to the timeseries at all background sites. So we need the
        # flexibility of being able to add/subtract an arbitrary offset, in per mil, from the background.
        if 'iniconc.miller.c14.offset' in self.rcf:
            ## create a C13 3D array
            #d13c_3d = np.zeros_like(bg)
            #lat_array = fid.variables['lat'][:]
            #d13c_rug = self.ReadRug('co2c13', self.inidate, lat_array)
            #nlat = len(lat_array)
            #for ilat in range(nlat):
                #d13c_3d[:,ilat,:] = d13c_rug[ilat]/1000.0 # without the per mil
            #alpha13_3d = ((d13c_3d+1.0)/0.975)**2

            ini_offset = self.rcf.get('iniconc.miller.c14.offset', 'float')/1000.0 # get rid of the per mil
            #bg14 = bg14 + co2 * ini_offset * self.r_std * alpha13_3d
            bg14 = bg14 + co2 * ini_offset * self.r_std / alpha13**2

            #del d13c_3d, d13c_rug, alpha13_3d

        # Total 14CO2
        c14 = c14do + c14db + c14prod + c14nuc + c14nb + c14no + c14bmb + bg14

        # free up some memory
        del c14do, c14db, c14prod, c14nuc, c14nb, c14no, c14bmb, bg14

        # fraction modern
        fm = c14/co2/self.r_std

        D14 = (fm*alpha13**2 - 1.0) # big Delta, without the factor of 1000

        # subtract a latitude-dependent bias if needed
        subtract_lat_bias = self.rcf.get('iniconc.miller.c14.subtract.lat_bias', 'bool', default=False)
        if subtract_lat_bias:
            latitudes = fid.variables['lat'][:]
            lat_bias = self.bias_to_subtract(latitudes)/1000.0 # without the factor of 1000
            for ilat in range(len(latitudes)):
                D14[:,ilat,:] = D14[:,ilat,:] - lat_bias[ilat]

        # free up some memory
        del alpha13, c14

        ret_dict = {'CO2': co2, 'D14': D14}

        return ret_dict

    def readMixFile(self, i_reg, region):
        reg_shortname = self.rcf.get('my.region%1is'%(i_reg+1))
        t1 = self.inidate
        t2 = t1 + timedelta(hours=3)
        file_name = os.path.join(self.input_folder, 'molefrac_' + reg_shortname + t1.strftime('_%Y%m%d%H') + t2.strftime('_%Y%m%d%H.nc'))

        region_file_ok = os.path.exists(file_name) and self.CheckLateralDims(file_name, region)

        if region_file_ok:
            with Dataset(file_name, 'r') as fid:
                data_dict = self.tracerMix(fid) # {'CO2': co2, 'C14O2': c14, 'DC14': D14}
                c12o2_mix = data_dict['CO2']
                D14       = data_dict['D14']
                mix_ratio = c12o2_mix * D14
                # read the input pressure levels
                pres_levels = fid.variables['press'][0]

        else:
            # This particular region definition does not exist, read from a global definition and regrid
            fallback_region = self.rcf.get('iniconc.miller.fallback.region')
            file_name = os.path.join(self.input_folder, 'molefrac_' + fallback_region + t1.strftime('_%Y%m%d%H') + t2.strftime('_%Y%m%d%H.nc'))
            print('Reading mixing ratio for tracer %s in region %s from %s'%(self.tracer, region, os.path.basename(file_name)))
            with Dataset(file_name, 'r') as fid:
                data_dict = self.tracerMix(fid)
                c12o2_mix = data_dict['CO2']
                D14       = data_dict['D14']
                mix_glb   = c12o2_mix * D14
                # calculate the input pressure levels
                glb_sp = fid.variables['press'][0,0]

                nlat = len(fid.dimensions['lat'])
                nlon = len(fid.dimensions['lon'])
                nlev = len(fid.dimensions['level'])

            # we can use redistrib_flux.regrid_fluxes, because just like fluxes defined per unit area,
            # both the surface pressure and the mixing ratio need to be distributed with the surface area
            # of the grid cells as weights
            orig_lats = np.linspace(-90., 90., nlat+1)
            orig_lons = np.linspace(-180., 180., nlon+1)
            new_lats = self.lat_grid[region]
            new_lons = self.lon_grid[region]
            sp = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, glb_sp, True)
            mix_ratio = np.zeros((nlev, self.zoom_info[region]['jm'], self.zoom_info[region]['im']), np.float64)
            for ilev in range(nlev):
                mix_ratio[ilev] = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, mix_glb[ilev], True)

            pres_levels = np.zeros((self.AT.shape[0], sp.shape[0], sp.shape[1]), np.float64)
            for l in range(self.AT.shape[0]):
                pres_levels[l] = self.AT[l] + self.BT[l] * sp

        same_vert_level = mix_ratio.shape[0]+1 == len(self.AT)
        if not same_vert_level:
            # Input mole fractions are on a different vertical grid, need to rebin
            new_mix_ratio = np.zeros((len(self.AT)-1, mix_ratio.shape[1], mix_ratio.shape[2]), np.float64)
            new_pres_levels = np.zeros((len(self.AT), mix_ratio.shape[1], mix_ratio.shape[2]), np.float64)
            for i in tqdm(range(mix_ratio.shape[1]), desc='Rebinning vertically'):
                for j in range(mix_ratio.shape[2]):
                    pres_in = pres_levels[:,i,j]
                    conc_in = mix_ratio[:,i,j]
                    pres_out = self.AT + self.BT*pres_levels[0,i,j]
                    new_mix_ratio[:,i,j] = self.VerticalRebin(conc_in, pres_in, pres_out)
            mix_ratio = new_mix_ratio
            pres_levels = new_pres_levels

        self.IniConc[region][self.tracer]['mixing_ratio'] = mix_ratio
        self.IniConc[region][self.tracer]['pressure_boundaries'] = pres_levels
        if region_file_ok and same_vert_level:
            self.IniConc[region][self.tracer]['Del_14C'] = D14
            self.IniConc[region][self.tracer]['aux fields'] = ['Del_14C']
        self.IniConc[region]['shape'] = mix_ratio.shape

    def AssembleIniconc(self):
        for i_reg,region in enumerate(self.region_names):
            self.readMixFile(i_reg, region)
        self.IniConc['type'] = 'mix'
