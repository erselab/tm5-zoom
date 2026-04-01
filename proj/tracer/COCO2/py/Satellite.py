#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True

from Satellite_base import ApplySatelliteObs as ApplySatelliteObs_base 
from Satellite_CO import IASI
from Satellite_CO2 import RemoTeC
from Satellite_CO2 import GOSAT_ACOS_b34_r03, GOSAT_ACOS_b34_r03_biasOptim
from netCDF4 import Dataset

class ApplySatelliteObs(ApplySatelliteObs_base):

    def SatelliteCost(self):
        J_obs = {}
        for region in self.region_names:
            J_obs[region] = {}
            for tracer in self.species:
                J_obs[region][tracer] = 0.0
        for month in self.months:
            DepartureFile = self.getDepartureFileName(month)
            if os.path.isfile(DepartureFile):
                fid = Dataset(DepartureFile,'r')
                for region in self.region_names:
                    for tracer in self.species:
                        print 'herehereJ', J_obs[region][tracer] 
                        if (self.rcf.get(tracer+'.satellite.assimilate')=='T'):
                            print 'herehereJ', J_obs[region][tracer] 
                            J_obs[region][tracer] += fid.groups[region].groups[tracer].variables['J_obs_satellite'][0]
                            print 'herehereJ', J_obs[region][tracer] 
                fid.close()
        return J_obs
