#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from IniConc_base import InitialConcentration # keep PyShell.py happy
from IniConc_CO2 import CarbonTracker as CT_Init

class CarbonTracker_bg(CT_Init):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_bg, self).__init__(*args, **kwargs)
        self.tracer = 'bg'

class CarbonTracker_nee(CT_Init):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_nee, self).__init__(*args, **kwargs)
        self.tracer = 'nee'

class CarbonTracker_oce(CT_Init):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_oce, self).__init__(*args, **kwargs)
        self.tracer = 'oce'

class CarbonTracker_fire(CT_Init):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_fire, self).__init__(*args, **kwargs)
        self.tracer = 'fire'

class CarbonTracker_fos(CT_Init):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_fos, self).__init__(*args, **kwargs)
        self.tracer = 'fos'

class CarbonTracker_C13(CT_Init):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_C13, self).__init__(*args, **kwargs)
        self.read_atmos_delta()
        self.r_std = self.rcf.get('r_std.c13o2.to.c12o2', 'float')

    def read_atmos_delta(self):
        atmos_delta_file = self.rcf.get('co2c13.atmos.delta.timeseries')
        with open(atmos_delta_file, 'r') as fid:
            all_lines = fid.readlines()
        self.atmos_delta = {}
        for line in all_lines:
            atoms = line.strip().split()
            self.atmos_delta[int(atoms[0])] = float(atoms[1])

    def AssembleIniconc(self):
        ct_data = self.Read_CT_molefrac()
        # get the C13/Ctot ratio
        delta = self.atmos_delta[self.inidate.year]/1000.0 # without the per mille
        c13_to_ctot = self.r_std*(delta+1.0)/(1.0+self.r_std*(delta+1.0))
        # now make the C13 mole fractions
        for region in self.region_names:
            self.IniConc[region][self.tracer]['mixing_ratio'] = c13_to_ctot * ct_data[region]['mixing_ratio']
            self.IniConc[region][self.tracer]['pressure_boundaries'] = ct_data[region]['pressure_boundaries']
            self.IniConc[region]['shape'] = ct_data[region]['shape']

        self.IniConc['type'] = 'mix'

class CarbonTracker_bg13(CarbonTracker_C13):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_bg13, self).__init__(*args, **kwargs)
        self.tracer = 'bg13'

class CarbonTracker_nee13(CarbonTracker_C13):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_nee13, self).__init__(*args, **kwargs)
        self.tracer = 'nee13'

class CarbonTracker_oce13(CarbonTracker_C13):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_oce13, self).__init__(*args, **kwargs)
        self.tracer = 'oce13'

class CarbonTracker_fire13(CarbonTracker_C13):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_fire13, self).__init__(*args, **kwargs)
        self.tracer = 'fire13'

class CarbonTracker_fos13(CarbonTracker_C13):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_fos13, self).__init__(*args, **kwargs)
        self.tracer = 'fos13'

class CarbonTracker_tdiseq(CarbonTracker_C13):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_tdiseq, self).__init__(*args, **kwargs)
        self.tracer = 'tdiseq'

class CarbonTracker_odiseq(CarbonTracker_C13):

    def __init__(self, *args, **kwargs):
        super(CarbonTracker_odiseq, self).__init__(*args, **kwargs)
        self.tracer = 'odiseq'
