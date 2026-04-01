#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True

from datetime import datetime, timedelta
import numpy as np
from tm5_utils import redistrib_flux

from IniConc_base import InitialConcentration
from helper_functions import my_Dataset

class SF6_NOAA(InitialConcentration):

    # Use the global 3x2 SF6 concentrations from John Miller's ct13_c14basev7a/eic-b2oifmf run from 2000 to 2013

    def __init__(self, *args, **kwargs):
        super(SF6_NOAA, self).__init__(*args, **kwargs)
        self.tracer = 'SF6'

    def readMixFile(self, region):
        t1 = self.inidate
        t2 = t1 + timedelta(hours=3)
        folder = t1.strftime(self.rcf.get('SF6.iniconc.miller.folder'))
        file_name = os.path.join(folder, t1.strftime('molefrac_glb3x2_%Y%m%d%H') + t2.strftime('_%Y%m%d%H.nc'))

        with my_Dataset(file_name, 'r') as fid:
            mix_sf6 = fid.variables['sf6'][0] # convert from ppm to ppt
            pres_glb = fid.variables['press'][0]

            nlat = len(fid.dimensions['lat'])
            nlon = len(fid.dimensions['lon'])
            nlev = len(fid.dimensions['level'])

        # For debugging, compute the original average mixing ratio
        dS_orig = self.diffArea(-90., 90., nlat, -180., 180., nlon)
        orig_avg_mixing = np.average(mix_sf6, weights=-np.diff(pres_glb, axis=0), axis=0) # the column mixing ratio
        orig_avg_mixing = np.average(orig_avg_mixing, weights=pres_glb[0]*dS_orig)

        # Check if the vertical grids are the same, just by checking the number of levels
        if nlev+1 != len(self.AT):
            print 'File %s has %i vertical layers, incompatible with the required %i'%(file_name, nlev, len(self.AT)-1)
            print 'Regridding ... ',
            sys.stdout.flush()
            new_mix_sf6 = np.zeros((len(self.AT)-1, nlat, nlon), np.float64)
            for i in range(nlat):
                for j in range(nlon):
                    pres_in = pres_glb[:,i,j]
                    pres_out = self.AT + self.BT * pres_glb[0,i,j]
                    conc_in = mix_sf6[:,i,j]
                    new_mix_sf6[:,i,j] = self.VerticalRebin(conc_in, pres_in, pres_out)
            print 'done'
            # Now replace mix_sf6 and nlev
            mix_sf6 = np.zeros_like(new_mix_sf6)
            mix_sf6[:] = new_mix_sf6
            del new_mix_sf6
            nlev = len(self.AT)-1

        # we can use redistrib_flux.regrid_fluxes, because just like fluxes defined per unit area,
        # both the surface pressure and the mixing ratio need to be distributed with the surface area
        # of the grid cells as weights
        orig_lats = np.linspace(-90., 90., nlat+1)
        orig_lons = np.linspace(-180., 180., nlon+1)
        new_lats = self.lat_grid[region]
        new_lons = self.lon_grid[region]

        mix_ratio = np.zeros((nlev, self.zoom_info[region]['jm'], self.zoom_info[region]['im']), np.float64)
        for ilev in range(nlev):
            mix_ratio[ilev] = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, mix_sf6[ilev], True)

        sp = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, pres_glb[0], True)
        pres_levels = np.zeros((self.AT.shape[0], sp.shape[0], sp.shape[1]), np.float64)
        for l in range(self.AT.shape[0]):
            pres_levels[l] = self.AT[l] + self.BT[l] * sp

        # For debugging, the new average mixing ratio
        dS_new = self.diffArea(new_lats.min(), new_lats.max(), sp.shape[0], new_lons.min(), new_lons.max(), sp.shape[1])
        new_avg_mixing = np.average(mix_ratio, weights=-np.diff(pres_levels, axis=0), axis=0) # the column mixing
        new_avg_mixing = np.average(new_avg_mixing, weights=pres_levels[0]*dS_new)

        print "Old average mixing ratio = %11.4g ppt"%orig_avg_mixing
        print "New average mixing ratio in region %s = %11.4g ppt"%(region, new_avg_mixing)
        print "Difference = %11.4g ppt"%(new_avg_mixing-orig_avg_mixing)

        self.IniConc[region][self.tracer]['mixing_ratio'] = mix_ratio
        self.IniConc[region][self.tracer]['pressure_boundaries'] = pres_levels
        self.IniConc[region]['shape'] = mix_ratio.shape

    def AssembleIniconc(self):
        for region in self.region_names:
            self.readMixFile(region)
        self.IniConc['type'] = 'mix'
