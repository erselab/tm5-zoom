#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from Satellite_base import ApplySatelliteObs as ASO_Base
from Satellite_CO2 import OCO2
from helper_functions import my_Dataset
import numpy as np

class ApplySatelliteObs(ASO_Base):
    """
    We only need to change the 'SatelliteCost' method of the base class, to count the cost just from CO2_nat
    or CO2_ff, not from both tracers.
    """
    def SatelliteCost(self):
        J_obs = 0.0
        for month in self.months:
            DepartureFile = self.getDepartureFileName(month)
            if not os.path.exists(DepartureFile):
                continue

            with my_Dataset(DepartureFile, 'r') as fid:
                # ignore the global variable 'J_obs_satellite'
                for region, reg_data in fid.groups.items():
                    for tracer in ['CO2_nat', 'C_D14C']:
                        if tracer not in reg_data.groups:
                            continue
                        J_obs += reg_data.groups[tracer].variables['J_obs_satellite'][:].sum()

        return J_obs

class OCO2_CO2_Dep(OCO2):
    # 99% of the code between CO2_nat_dep and CO2_ff_dep are identical, so put it in a common group. Remember
    # the 'modeled mixing' is the sum of two modeled concentrations, that of CO2_nat and CO2_ff.
    def __init__(self, *args, **kwargs):
        super(OCO2_CO2_Dep, self).__init__(*args, **kwargs)

    def OpenSatelliteTrackFile(self,inputFileName,region):
        # This method needs to be modified because the "modeled mole fraction" is the sum of CO2_nat and CO2_ff
        self.n_obs = 0 # default
        if os.path.isfile(inputFileName):
            with my_Dataset(inputFileName,'r') as f:
                if region in f.groups:
                    # Group Dimensions
                    g = f.groups[region]
                    self.n_lev = len(g.dimensions['n_lev'])
                    if 'CO2_nat' in g.groups and 'CO2_ff' in g.groups:
                        t1 = g.groups['CO2_nat'] ; t2 = g.groups['CO2_ff']
                        self.n_obs = len(t1.dimensions['n_obs'])
                        # variables
                        self.profiles  = t1.variables['profiles'][:] + t2.variables['profiles'][:] if self.n_obs > 0 else None
                        self.std_profiles = np.sqrt(
                            t1.variables['profiles'][:]**2 + t2.variables['profiles'][:]**2) if self.n_obs > 0 else None
                        self.psurf_model = t1.variables['psurf'][:] if self.n_obs > 0 else None
                        self.ind = t1.variables['input_positions'][:] - 1 if self.n_obs > 0 else None # indices are hereby converted to the pythonic numbering system
                        self.instr_ind = t1.variables['instrument_positions'][:] - 1 if self.n_obs > 0 else None # indices are hereby converted to the pythonic numbering system
                        self.nsamples = t1.variables['nsamples'][:] if self.n_obs > 0 else None
                        self.sampling_strategy = t1.variables['sampling_strategy'][:] if self.n_obs > 0 else None
                        self.total_weight = t1.variables['total_weight'][:] if self.n_obs > 0 else None
                        self.modeled_column_avg = t1.variables['model_column'][:] + t2.variables['model_column'][:] if self.n_obs > 0 else None
                        self.modeled_column_avg_err = np.sqrt(
                            t1.variables['sigma_model_column'][:]**2 + t2.variables['sigma_model_column'][:]**2) if self.n_obs > 0 else None

                        # What are track variables common to all instruments?
                        self.common_track_vars = ['n_obs', 'profiles', 'std_profiles', 'psurf_model', 'ind', 'instr_ind',
                            'nsamples', 'sampling_strategy', 'total_weight', 'modeled_column_avg', 'modeled_column_avg_err']

                        if 'meteo' in t1.groups:
                            self.mole_frac_water = (28.94/18.0152) * t1.groups['meteo'].variables['specific_humidity'][:] if self.n_obs > 0 else None
                            self.gph = t1.groups['meteo'].variables['geopotential_height'][:] if self.n_obs > 0 else None
                            self.temperature = t1.groups['meteo'].variables['temperature'][:] if self.n_obs > 0 else None

                            self.common_track_vars.extend(['mole_frac_water', 'gph', 'temperature'])

class OCO2_CO2_nat_dep(OCO2_CO2_Dep):

    def __init__(self, *args, **kwargs):
        super(OCO2_CO2_nat_dep, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_nat'

class OCO2_CO2_ff_dep(OCO2_CO2_Dep):

    def __init__(self, *args, **kwargs):
        super(OCO2_CO2_ff_dep, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_ff'

class CD14C_dep(ApplySatelliteObs):

    def __init__(self, *args, **kwargs):
        super(CD14C_dep, self).__init__(*args, **kwargs)
        self.tracer = 'C_D14C'

    def ApplyAveragingKernel(self, i_obs):
        return False
