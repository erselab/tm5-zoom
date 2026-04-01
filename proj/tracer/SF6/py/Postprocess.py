#!/usr/bin/env python
# -*- coding: utf-8 -*-

import cPickle as pickle
from netCDF4 import Dataset
import numpy as np

import sys, os
sys.dont_write_bytecode = True

from Postprocess_base import Postprocess

class SF6_NOAA(Postprocess):

    def __init__(self, *args):
        super(SF6_NOAA, self).__init__(*args)
        self.tracer = 'SF6'

    def SiteSummary(self, stage):
        # stage is 'prior' or 'poste'
        obs_file = os.path.join(self.outputdir, 'aggregated_obs_%s.nc4'%stage)
        output_file = os.path.join(self.outputdir, 'sf6_station_obs_%s.nc'%stage)
        if not os.path.exists(obs_file):
            self.summarizeObservations(os.path.basename(obs_file))

        # load the station IDs
        id_file = os.path.join(self.rcf.get('output.point.input.dir'), '%s_site_codes.dict'%self.tracer)
        with open(id_file, 'r') as fid:
            site_dict = pickle.load(fid)

        # create the output file
        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}
        with Dataset(output_file, 'w') as ofid, Dataset(obs_file, 'r') as ifid:
            ofid.createDimension('date_comps', 6)

            igid = ifid.groups['point'].groups[self.tracer]
            all_station_ids = igid.variables['station_id'][:]

            for stat_id, stat_data in site_dict.items():
                idx = (all_station_ids == stat_id)
                if idx.sum() == 0:
                    continue

                stat_code = stat_data['code']
                stat_type = stat_data['type']
                ogid = ofid.createGroup('%s_%s'%(stat_type, stat_code))
                ogid.createDimension('n_obs', idx.sum())

                v = ogid.createVariable('idate', np.int16, ('n_obs', 'date_comps'), **comp_args)
                v[:] = igid.variables['times'][:][idx]
                v.comment = "UTC time (year, month, day, hour, minute, second)"

                v = ogid.createVariable('obs_sf6', np.float64, ('n_obs',), **comp_args)
                v[:] = igid.variables['measurement'][:][idx]
                v.unit = 'ppt'

                v = ogid.createVariable('model_sf6', np.float64, ('n_obs',), **comp_args)
                v[:] = igid.variables['model'][:][idx]
                v.unit = 'ppt'

                v = ogid.createVariable('lat', np.float32, ('n_obs',), **comp_args)
                v[:] = igid.variables['latitude'][:][idx]
                v.unit = "degrees north"

                v = ogid.createVariable('lon', np.float32, ('n_obs',), **comp_args)
                v[:] = igid.variables['longitude'][:][idx]
                v.unit = "degrees east"

                v = ogid.createVariable('alt', np.float32, ('n_obs',), **comp_args)
                v[:] = igid.variables['altitude'][:][idx]
                v.unit = "meters above sea level"
