#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os, calendar
sys.dont_write_bytecode = True
if sys.version_info <= (3,5,0):
    raise RuntimeError('This python version is too old, please use python 3.5+')

from datetime import datetime, timedelta
import numpy as np
from tm5_utils import redistrib_flux
from scipy import interpolate

from IniConc_base import InitialConcentration
from helper_functions import my_Dataset

class IDS_CTCH4(InitialConcentration):

    # Use the global 3x2 CH4 concentrations from Lori Bruhwiler's CT-CH4

    def __init__(self, *args, **kwargs):
        super(IDS_CTCH4, self).__init__(*args, **kwargs)
        self.r_std = self.rcf.get('r_std.c13h4.to.c12h4', 'float')
        if 'target_date' in kwargs:
            self.target_date = datetime(*kwargs['target_date'])
        else:
            self.target_date = self.inidate
        if 'source_date' in kwargs:
            self.source_date = datetime(*kwargs['source_date'])
        else:
            self.source_date = self.inidate

    def Read_MBL_C13(self, date_time, region):
        # Create the output array
        out_lats = self.lat_grid[region]
        out_lons = self.lon_grid[region]
        d13c_output = np.zeros((len(out_lats)-1, len(out_lons)-1), np.float64)

        # Read a 2D MBL carpet of dC13-CH4
        carpet_file = self.rcf.get('CH4.C13.MBL.surface.file')
        _temp = np.loadtxt(carpet_file)
        years = _temp[:,0]
        d13c = _temp[:,1:]

        # choose the nearest time
        fractional_year = (date_time - datetime(date_time.year, 1, 1)).total_seconds() / ((365.0 + calendar.isleap(date_time.year)) * 86400.0)
        decimal_year = date_time.year + fractional_year

        # If we want a time which is before when started creating MBL C13 carpets, return a single global average value
        if decimal_year < years.min():
            global_avg_file = self.rcf.get('CH4.C13.historic.averages')
            years, d13c = np.loadtxt(global_avg_file, delimiter=',', unpack=True)
            if decimal_year < years.min():
                raise ValueError('Data in %s cannot be interpolated to %s'%(global_avg_file, date_time.strftime('%d-%b-%Y')))
            year_idx = np.argmin(np.abs(decimal_year - years))
            d13c_output[:] = d13c[year_idx] / 1000.0 # get rid of the per mil
            print('Avg d13C in %.2f = %.3f'%(decimal_year, d13c[year_idx]))

        else:
            year_idx = np.argmin(np.abs(decimal_year - years))
            d13c_curtain = d13c[year_idx] / 1000.0 # get rid of the per mil

            print('Avg d13C in %.2f = %.3f'%(decimal_year, d13c[year_idx].mean()))

            # create an interpolating spline
            sine_lat_curtain = np.linspace(-1., 1., len(d13c_curtain))
            spl = interpolate.InterpolatedUnivariateSpline(sine_lat_curtain, d13c_curtain, k=1)

            # now fill the output array
            out_lat_mids = 0.5*(out_lats[1:]+out_lats[:-1])
            out_lat_sine = np.sin(out_lat_mids * np.pi/180.0)
            d13c_on_out_lats = spl(out_lat_sine)
            for i in range(d13c_output.shape[1]):
                d13c_output[:,i] = d13c_on_out_lats

        # Do we want to add an offset to the d13C field at the beginning? This is needed for model runs starting
        # in 1984, because the d13C global field was very poorly known at that time. An offset needs to be added
        # to match the marine boundary layer d13C from 1999 onwards, when more measurements became available.
        if 'CH4.C13.add.initial.offset' in self.rcf:
            c13_offset = self.rcf.get('CH4.C13.add.initial.offset', 'float')
            print('WARNING :: Adding %f per mille to the initial C13 field, make sure this is intentional'%c13_offset)
            d13c_output = d13c_output + c13_offset/1000.0

        return d13c_output

    def readMixFile(self, region):
        folder = self.rcf.get('CH4.iniconc.CT-CH4.folder')
        file_name = os.path.join(folder, self.source_date.strftime('%Y%m%d.nc'))
        time_index = self.source_date.hour//3
        print('Reading time step %i from file %s'%(time_index, file_name))

        with my_Dataset(file_name, 'r') as fid:
            mix = 0.0
            for component in ['bgrnd', 'fossil', 'agwaste', 'natural', 'bioburn', 'ocean']:
                mix = mix + fid.variables[component][time_index] # lev x lat x lon
            pres_mid = 100.0 * fid.variables['pressure'][time_index] # Pa

            nlat = len(fid.dimensions['lat'])
            nlon = len(fid.dimensions['lon'])
            nlay = len(fid.dimensions['lev'])

        pres_edges = np.zeros((nlay+1, nlat, nlon), np.float64)
        for i in range(nlat):
            for j in range(nlon):
                pres_edges[:,i,j] = self.Midlevel_pres_to_edge(pres_mid[:,i,j])

        # For debugging, compute the original average mixing ratio
        dS_orig = self.diffArea(-90., 90., nlat, -180., 180., nlon)
        orig_avg_mixing = np.average(mix, weights=-np.diff(pres_edges, axis=0), axis=0) # the column mixing ratio
        orig_avg_mixing = np.average(orig_avg_mixing, weights=pres_edges[0]*dS_orig)

        # Check if the vertical grids are the same, just by checking the number of levels
        if nlay+1 != len(self.AT):
            print('File %s has %i vertical layers, incompatible with the required %i'%(file_name, nlay, len(self.AT)-1))
            print('Regridding ... ', end=' ')
            sys.stdout.flush()
            new_mix = np.zeros((len(self.AT)-1, nlat, nlon), np.float64)
            for i in range(nlat):
                for j in range(nlon):
                    pres_in = pres_edges[:,i,j]
                    pres_out = self.AT + self.BT * pres_edges[0,i,j]
                    conc_in = mix[:,i,j]
                    new_mix[:,i,j] = self.VerticalRebin(conc_in, pres_in, pres_out)
            print('done')
            # Now replace mix and nlev
            mix = np.zeros_like(new_mix)
            mix[:] = new_mix
            del new_mix
            nlay = len(self.AT)-1

        # we can use redistrib_flux.regrid_fluxes, because just like fluxes defined per unit area,
        # both the surface pressure and the mixing ratio need to be distributed with the surface area
        # of the grid cells as weights
        orig_lats = np.linspace(-90., 90., nlat+1)
        orig_lons = np.linspace(-180., 180., nlon+1)
        new_lats = self.lat_grid[region]
        new_lons = self.lon_grid[region]

        mix_ratio = np.zeros((nlay, self.zoom_info[region]['jm'], self.zoom_info[region]['im']), np.float64)
        for ilev in range(nlay):
            mix_ratio[ilev] = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, mix[ilev], True)

        sp = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, pres_edges[0], True)
        pres_levels = np.zeros((self.AT.shape[0], sp.shape[0], sp.shape[1]), np.float64)
        for l in range(self.AT.shape[0]):
            pres_levels[l] = self.AT[l] + self.BT[l] * sp

        # For debugging, the new average mixing ratio
        dS_new = self.diffArea(new_lats.min(), new_lats.max(), sp.shape[0], new_lons.min(), new_lons.max(), sp.shape[1])
        new_avg_mixing = np.average(mix_ratio, weights=-np.diff(pres_levels, axis=0), axis=0) # the column mixing
        new_avg_mixing = np.average(new_avg_mixing, weights=pres_levels[0]*dS_new)

        print("Old average mixing ratio = %11.4g ppb"%orig_avg_mixing)
        print("New average mixing ratio in region %s = %11.4g ppb"%(region, new_avg_mixing))
        print("Difference = %11.4g ppb"%(new_avg_mixing-orig_avg_mixing))

        if self.target_date != self.source_date:
            # we need to scale the CH4 field to match the global average CH4 mole fraction on target_date
            ch4_mbl = self.GetAvgCH4(self.target_date)
            # for the CT-CH4 mole fraction field, we should take the average of the lower 20% over the Pacific
            nlev_avg = mix_ratio.shape[0]//4 # lowest fourth of the layers gives us ca. 160 hPa, which is good enough
            avg_mixing_pacific = np.average(mix_ratio[:nlev_avg,:,0], weights=-np.diff(pres_levels[:nlev_avg+1,:,0], axis=0), axis=0) # the column mixing
            avg_mixing_pacific = np.average(avg_mixing_pacific, weights=(pres_levels[0,:,0]-pres_levels[nlev_avg,:,0])*dS_new[:,0])
            avg_pres_thickness = np.average(pres_levels[0,:,0]-pres_levels[nlev_avg,:,0])
            print('Global MBL average CH4 mole fraction on %s was %.2f ppb'%(self.target_date.strftime('%d-%b-%Y'), ch4_mbl))
            print('CT-CH4 mole fraction field on %s, averaged over the lowest %.2f hPa over the Pacific = %.2f ppb'%(self.source_date.strftime('%d-%b-%Y'), avg_pres_thickness/100.0, avg_mixing_pacific))
            print('Scaling CH4 field by %.5f to match'%(ch4_mbl/avg_mixing_pacific))
            mix_ratio = mix_ratio * (ch4_mbl/avg_mixing_pacific)

        if self.rcf.get('my.tracer.name').lower().startswith('c13'):
            # What we have is the total CH4 mole fraction. Now we need to convert to the C13H4 mole fraction.
            d13c_surface = self.Read_MBL_C13(self.target_date, region) # nlat x nlon
            nlev = mix_ratio.shape[0]
            d13c_3d = np.zeros_like(mix_ratio)
            for ilev in range(nlev):
                d13c_3d[ilev] = d13c_surface
            c13_to_c12 = (d13c_3d + 1.0) * self.r_std
            c13_to_c = c13_to_c12/(1.0+c13_to_c12)
            mix_ratio_13 = c13_to_c * mix_ratio

            # print out some info for debugging
            print('Average D13C signature = %.3f'%(1000.0 * d13c_3d.mean()))
            pthick = -np.diff(pres_levels, axis=0)
            dS = self.diffArea(new_lats.min(), new_lats.max(), self.zoom_info[region]['jm'], new_lons.min(), new_lons.max(), self.zoom_info[region]['im'])
            col_avg_c12 = np.average(mix_ratio-mix_ratio_13, weights=pthick, axis=0)
            atm_avg_c12 = np.average(col_avg_c12, weights=sp*dS)
            col_avg_c13 = np.average(mix_ratio_13, weights=pthick, axis=0)
            atm_avg_c13 = np.average(col_avg_c13, weights=sp*dS)
            avg_del_13 = 1000.0 * (atm_avg_c13/atm_avg_c12/self.r_std - 1.0)
            print('Average atmospheric delta 13C = %.3f'%avg_del_13)

            mix_ratio = mix_ratio_13

        self.IniConc[region][self.tracer]['mixing_ratio'] = mix_ratio
        self.IniConc[region][self.tracer]['pressure_boundaries'] = pres_levels
        self.IniConc[region]['shape'] = mix_ratio.shape

    def GetAvgCH4(self, date_time):
        target_ch4_fname = self.rcf.get('CH4.MBL.surface.file')
        temp = np.loadtxt(target_ch4_fname)
        years = temp[:,0]
        ch4 = temp[:,1:]

        # choose the nearest time
        frac_year = (date_time - datetime(date_time.year, 1, 1)).total_seconds() / ((365.0 + calendar.isleap(date_time.year)) * 86400.0)
        decimal_year = date_time.year + frac_year
        year_idx = np.argmin(np.abs(decimal_year - years))
        ch4 = (ch4[year_idx]).mean() # allowed, since the latitude grid is in sine latitudes

        return ch4

class IDS_CH4_bg(IDS_CTCH4):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_bg, self).__init__(*args, **kwargs)
        self.tracer = 'bgrnd'

    def AssembleIniconc(self):
        for region in self.region_names:
            self.readMixFile(region)
        self.IniConc['type'] = 'mix'

class IDS_CH4_nullmix(InitialConcentration):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_nullmix, self).__init__(*args, **kwargs)

    def AssembleIniconc(self):
        for region in self.region_names:
            im = self.zoom_info[region]['im']
            jm = self.zoom_info[region]['jm']
            self.IniConc[region][self.tracer]['mixing_ratio'] = np.zeros((self.nlev, jm, im), np.float64)
            self.IniConc[region]['shape'] = self.IniConc[region][self.tracer]['mixing_ratio'].shape
        self.IniConc['type'] = 'mix'

class IDS_CH4_oilgas(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_oilgas, self).__init__(*args, **kwargs)
        self.tracer = 'oilgas'

class IDS_CH4_coal(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_coal, self).__init__(*args, **kwargs)
        self.tracer = 'coal'

class IDS_CH4_biomass(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_biomass, self).__init__(*args, **kwargs)
        self.tracer = 'bburn'

class IDS_CH4_geologic(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_geologic, self).__init__(*args, **kwargs)
        self.tracer = 'geo'

class IDS_CH4_rice(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_rice, self).__init__(*args, **kwargs)
        self.tracer = 'rice'

class IDS_CH4_ruminant(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_ruminant, self).__init__(*args, **kwargs)
        self.tracer = 'rum'

class IDS_CH4_biofuel(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_biofuel, self).__init__(*args, **kwargs)
        self.tracer = 'biof'

class IDS_CH4_termite(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_termite, self).__init__(*args, **kwargs)
        self.tracer = 'onat'

class IDS_CH4_waste(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_waste, self).__init__(*args, **kwargs)
        self.tracer = 'waste'

class IDS_CH4_wetland(IDS_CH4_nullmix):

    def __init__(self, *args, **kwargs):
        super(IDS_CH4_wetland, self).__init__(*args, **kwargs)
        self.tracer = 'wetl'
