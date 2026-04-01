#!/usr/bin/env python
# -*- coding: utf-8 -*-

# At some point we will need to transition to python 3... sigh!
from __future__ import division

import sys, os, calendar
sys.dont_write_bytecode = True

import numpy as np

from IniConc_base import InitialConcentration
from IniConc_ch4comp import IDS_CTCH4

class IniConc_CT_CH4(IDS_CTCH4):

    def __init__(self, *args, **kwargs):
        super(IniConc_CT_CH4, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'

    def AssembleIniconc(self):
        for region in self.region_names:
            self.readMixFile(region)
        self.IniConc['type'] = 'mix'

class IniConc_CT_CD13C(IDS_CTCH4):

    def __init__(self, *args, **kwargs):
        super(IniConc_CT_CD13C, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'
        self.r_std = self.rcf.get('r_std.c13h4.to.c12h4', 'float')

    def AssembleIniconc(self):
        for region in self.region_names:
            self.readMixFile(region)
            # Now self.IniConc[region][self.tracer] has two arrays, 'mixing_ratio' and 'pressure_boundaries'
            # Read the d13c carpet
            d13c_surface = self.Read_MBL_C13(self.target_date, region) # nlat x nlon
            nlev = self.IniConc[region]['shape'][0]
            little_del = np.zeros(self.IniConc[region]['shape'], np.float64)
            for ilev in range(nlev):
                little_del[ilev] = d13c_surface
            big_del = (1.0+little_del)/(1.0+self.r_std*(1.0+little_del)) - 1.0
            self.IniConc[region][self.tracer]['mixing_ratio'] = big_del * self.IniConc[region][self.tracer]['mixing_ratio']
        self.IniConc['type'] = 'mix'
