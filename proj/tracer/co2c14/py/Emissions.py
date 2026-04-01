#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import numpy as np

from Emissions_base import Emissions
from helper_functions import my_Dataset

class C14_OceDis_Emis(Emissions):

    def __init__(self, *args, **kwargs):
        super(C14_OceDis_Emis, self).__init__(*args, **kwargs)
        self.tracer = 'c14ocedis'
        self.MolarMass = 46.0 * 1.e-3 # to convert from moles of 14CO2 to kg 14CO2

    def SetZeroFlux(self, start_time, region):
        nlat = self.zoom_info[region]['jm']
        nlon = self.zoom_info[region]['im']
        return np.zeros((nlat, nlon), np.float64)
