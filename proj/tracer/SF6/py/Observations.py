#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os, re
sys.dont_write_bytecode = True

from collections import defaultdict, OrderedDict
from datetime import datetime, timedelta
import numpy as np

from Observations_base import Observations

class SF6_NOAA(Observations):

    def __init__(self, *args, **kwargs):
        super(SF6_NOAA, self).__init__(*args, **kwargs)
        self.tracer = 'SF6'
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        self.site_id_dict = self.readSiteIDFile(self.site_id_save_file) # keys are 1, 2, 3, ...
        self.site_code_dict = self.Site_code_to_ID(self.site_id_dict) # keys are ('FM', 'MHD'), ('AR', 'PFA'), ...

    def ParseObservations(self, file_name, site_type):
        # for parsing, e.g., /scratch3/BMC/co2/Sourish.Basu/tm5_inputs/observations/CCGG/sf6/sf6-ccg_aircraft-from_2000-to_2015.txt
        with open(file_name, 'r') as fid:
            all_lines = fid.readlines()

        # get rid of comments
        all_lines = [l for l in all_lines if not l.startswith('#')]

        # get the column numbers
        header_line = all_lines[0]
        header_cols = re.split(r'\s{2,}', header_line) # split at two or more whitespaces, to keep the date and time together later
        site_col = header_cols.index('site')
        date_col = header_cols.index('ev_datetime')
        lat_col  = header_cols.index('lat')
        lon_col  = header_cols.index('lon')
        alt_col  = header_cols.index('alt')
        val_col  = header_cols.index('value')

        # get rid of the header line
        all_lines = all_lines[1:]

        # read common point parameters from the rc file
        sampl_strat = self.rcf.get('point.SF6.sampling.strategy', 'int')
        obs_err = self.rcf.get('point.SF6.obs.error', 'float')

        ret_dict = defaultdict(list)

        for line in all_lines:
            atoms = re.split(r'\s{2,}', line) # split at two or more whitespaces, to keep the date and time together
            obs_utc_time = datetime.strptime(atoms[date_col], '%Y-%m-%d %H:%M:%S')
            lat = float(atoms[lat_col])
            lon = float(atoms[lon_col])
            alt = float(atoms[alt_col])
            value = float(atoms[val_col])

            valid_obs = obs_utc_time >= self.StartTime \
                and obs_utc_time <= self.EndTime \
                and abs(lat) <= 90.0 \
                and abs(lon) <= 180.0 \
                and value >= 0.0 \
                and alt >= -100.0

            if valid_obs:
                # What should the site ID be?
                site_code = atoms[site_col]
                if (site_type, site_code) in self.site_code_dict.keys():
                    site_id = self.site_code_dict[(site_type, site_code)]['site_id']
                else:
                    if len(self.site_id_dict.keys()) > 0:
                        previous_max_id = max(self.site_id_dict.keys())
                    else:
                        previous_max_id = 0
                    site_id = previous_max_id + 1
                    self.site_id_dict[site_id] = {
                        'type': site_type,
                        'code': site_code,
                        'lat': lat,
                        'lon': lon,
                        'alt': alt
                        }
                    self.site_code_dict = self.Site_code_to_ID(self.site_id_dict)
                    print 'Added %s/%s as site %i'%(site_type, site_code, site_id)

                # Now add to ret_dict, keeping key names as close as possible to variable names in point_output.nc4
                ret_dict['lat'].append(lat)
                ret_dict['lon'].append(lon)
                ret_dict['alt'].append(alt)
                ret_dict['mixing_ratio'].append(value)
                ret_dict['mixing_ratio_error'].append(obs_err)
                ret_dict['utc_time'].append(obs_utc_time) # needs to be converted to date_components later
                ret_dict['sampling_strategy'].append(sampl_strat)
                ret_dict['station_id'].append(site_id)

        return ret_dict

    def AssembleObservations(self):
        ret_dict = defaultdict(list)
        projects = self.rcf.get('point.SF6.gmd.projects').split()
        for project in projects:
            file_name = self.rcf.get('point.SF6.%s.file'%project)
            site_type = self.rcf.get('point.SF6.%s.type'%project)
            data = self.ParseObservations(file_name, site_type)
            for k,v in data.items():
                ret_dict[k].extend(v)

        # sort by time
        sort_order = np.argsort(ret_dict['utc_time'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        # create the 'date_components' field
        ret_dict['date_components'] = np.array([d.timetuple()[:6] for d in ret_dict['utc_time']], np.int16)

        # create the 'id' field
        num_obs = len(ret_dict['lat'])
        ret_dict['id'] = np.arange(1, num_obs+1, dtype=np.int32)

        # write the site ID file
        self.writeSiteIDFile(self.site_id_save_file, self.site_id_dict)

        return ret_dict

    def __call__(self):
        data = self.AssembleObservations()

        self.PointObservation[self.tracer]['dimensions'] = {'id': len(data['lat'])}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = data['id']
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = data['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = data['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = data['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = data['mixing_ratio'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio_error'] = data['mixing_ratio_error'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = data['date_components']
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = data['sampling_strategy'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = data['station_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)
