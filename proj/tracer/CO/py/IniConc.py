#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import re, os, rc
from numpy import *
from Utilities import *
from datetime import datetime
from netCDF4 import Dataset
from tm5_utils import interpolate_fields

from IniConc_base import InitialConcentration

class CT2011(InitialConcentration):
    """
    The job of any class derived from InitialConcentration is to fill up self.IniConc[region][self.tracer].
    This class does that for CO2, using posterior CT2011 concentrations.
    """

    def __init__(self, IniDate):
        InitialConcentration.__init__(self, IniDate)
        self.iniconc_filePattern = self.rcf.get('iniconc.CT2011.input.filename') # this is a filename pattern, not a fixed filename
        self.tracer = 'CO2'

    def readFile(self, pick_time):
        ct_file = self.inidate.strftime(self.iniconc_filePattern)
        try:
            ct_fid = Dataset(ct_file, 'r')
        except:
            print("%s not found"%ct_file)
            raise
        self.latitudes = ct_fid.variables['lat'][:]
        self.longitudes = ct_fid.variables['lon'][:]
        date_index = pick_time.hour//3
        pressures = float64(ct_fid.variables['pressure'][date_index]) # 26 x 90 x 120
        self.conc_3d = float64(ct_fid.variables['co2'][date_index]) # 25 x 90 x 120
        nlev = len(ct_fid.dimensions['level']) # 25
        ct_fid.close()
        print('Read concentration from ' + ct_file)
        # redistribute over required pressure levels
        surface_pressure = pressures[0]
        out_levels = zeros((self.nlev+1, pressures.shape[1], pressures.shape[2]), self.conc_3d.dtype)
        for lev_index in range(self.nlev+1):
            out_levels[lev_index] = self.AT[lev_index] + self.BT[lev_index] * surface_pressure
        new_co2 = interpolate_fields.rebin_3d(pressures[::-1], self.conc_3d[::-1], out_levels[1:-1][::-1])[::-1]
        orig_surface = average(self.conc_3d, weights=-diff(pressures, axis=0), axis=0)
        new_surface = average(new_co2, weights=-diff(out_levels, axis=0), axis=0)
        print('Maximum difference before and after rebinning = ', ptp(orig_surface-new_surface))
        self.conc_3d = new_co2
        self.isobars = out_levels
        del new_co2, pressures, out_levels, orig_surface, new_surface

    def AssembleIniconc(self):
        self.readFile()
        if len(self.latitudes) < self.max_lat_div or len(self.longitudes) < self.max_lon_div:
            self.spreadOverFineGrid()
        self.coarsenField() # this already populates self.IniConc[region][self.tracer]

# Still need to write one for CO
