#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True

from PointObs_base import PointObs as PointObs_basecls
from PointObs_CO import CCGG_CO_dep
from PointObs_CO2 import CT2013_CO2_dep
from netCDF4 import Dataset

class PointObs(PointObs_basecls):
    def PointCost(self):
        J_obs = {}
        for region in self.region_names:
            J_obs[region] = {}
            for tracer in self.species:
                J_obs[region][tracer] = 0.0
        for month_tuple in self.months:
            track_file = self.getMismatchFileName(month_tuple)
            if os.path.exists(track_file):
                track_fid = Dataset(track_file, 'r')
                for region, region_data in track_fid.groups.items():
                    for tracer, tracer_data in region_data.groups.items():
                        J_obs[region][tracer] += 0.5 * sum((tracer_data.variables['mismatch'][:]/tracer_data.variables['error'][:])**2)
                track_fid.close()
        return J_obs

