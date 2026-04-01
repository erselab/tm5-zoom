#!/usr/bin/env python
# -*- coding: utf-8 -*-

from netCDF4 import Dataset
import numpy as np
from collections import defaultdict

import sys, os, pickle
sys.dont_write_bytecode = True
if sys.version_info <= (3,5,0):
    raise RuntimeError('This python version is too old, please use python 3.5+')

# Optional module
try:
    from progress.bar import IncrementalBar
    progressbar_exists = True
except ImportError:
    progressbar_exists = False

from Postprocess_base import Postprocess

class CH4_NOAA_IDS(Postprocess):

    def __init__(self, *args):
        super(CH4_NOAA_IDS, self).__init__(*args)
        self.tracer = self.rcf.get('my.tracer.name')

    def Gather_CH4_point_samples(self):
        # Gather all the CH4 point samples and organize by input file name
        # First, gather all possible site IDs
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CH4_%s'%bname
        site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        with open(site_id_save_file, 'rb') as fid:
            site_dict = pickle.load(fid)

        all_tracers = self.rcf.get('my.tracer').split(',')

        # where should the summary file be saved?
        if self.tracer.lower().startswith('c13'):
            summary_file = os.path.join(self.outputdir, 'ch4c13_obs_summary.nc')
        else:
            summary_file = os.path.join(self.outputdir, 'ch4_obs_summary.nc')

        # a single input file can have multiple site ids, due to different intake heights
        site_id_to_file_name = {}
        distinct_file_names = set()
        file_name_to_site_name = defaultdict(list)
        for k,v in site_dict.items():
            site_id_to_file_name[k] = v['filename']
            distinct_file_names.add(v['filename'])
            file_name_to_site_name[v['filename']].append(v['name'])
        distinct_file_names = list(distinct_file_names)
        distinct_file_names.sort()

        # collapse a list of names such as ['Demyanskoe (NIES, Russia) level 1', 'Demyanskoe (NIES, Russia) level 2'] to
        # a single name such as 'Demyanskoe (NIES, Russia)'
        for fname, namelist in file_name_to_site_name.items():
            if len(namelist) == 1:
                file_name_to_site_name[fname] = namelist[0].strip('level 1')
            else:
                file_name_to_site_name[fname] = os.path.commonprefix(namelist).strip()

        gid_dict = dict.fromkeys(distinct_file_names)
        index_dict = dict.fromkeys(distinct_file_names)
        for k in index_dict.keys():
            index_dict[k] = 0

        input_dir = self.rcf.get('output.point.input.dir')
        output_dir = os.path.join(self.outputdir, 'point')
        comp_dict = {'zlib': True, 'complevel': 5, 'shuffle': True}

        with Dataset(summary_file, 'w') as fid:
            fid.createDimension('idate', 6)
            fid.createDimension('n_tracer', len(all_tracers))
            fid.tracer_components = ','.join(all_tracers)

            if progressbar_exists:
                nperiod = len(self.point_ymd)
                pbar = IncrementalBar('Summarizing obs', max=nperiod)

            for ymd_tuple in self.point_ymd:
                if self.point_split_period == 'd':
                    input_file = os.path.join(input_dir, 'point_input_%04i%02i%02i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i%02i%02i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i%02i%02i.nc4'%ymd_tuple)
                elif self.point_split_period == 'm':
                    input_file = os.path.join(input_dir, 'point_input_%04i%02i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i%02i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i%02i.nc4'%ymd_tuple)
                elif self.point_split_period == 'y':
                    input_file = os.path.join(input_dir, 'point_input_%04i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i.nc4'%ymd_tuple)
                elif self.point_split_period == 'a':
                    input_file = os.path.join(input_dir, 'point_input.nc4')
                    track_file = os.path.join(output_dir, 'point_output.nc4')
                    depar_file = os.path.join(output_dir, 'point_departures.nc4')

                if not os.path.exists(depar_file):
                    if progressbar_exists:
                        next(pbar)
                    continue

                with Dataset(input_file, 'r') as ifid, Dataset(track_file, 'r') as tfid, Dataset(depar_file, 'r') as dfid:
                    for region in dfid.groups.keys():
                        tracer = all_tracers[0]
                        # the input index from the track file
                        input_idx = tfid.groups[region].groups[tracer].variables['id'][:] - 1
                        # model error from the departure file
                        ch4_model_err = dfid.groups[region].groups[tracer].variables['model_error'][:]
                        # some more from the input file
                        ch4_obs = ifid.groups[tracer].variables['mixing_ratio'][:][input_idx]
                        ch4_obs_error = ifid.groups[tracer].variables['mixing_ratio_error'][:][input_idx]
                        station_id = ifid.groups[tracer].variables['station_id'][:][input_idx]
                        lat = ifid.groups[tracer].variables['lat'][:][input_idx]
                        lon = ifid.groups[tracer].variables['lon'][:][input_idx]
                        alt = ifid.groups[tracer].variables['alt'][:][input_idx]
                        idate = ifid.groups[tracer].variables['date_components'][:][input_idx]
                        decdate = ifid.groups[tracer].variables['time_decimal'][:][input_idx]
                        event_num = ifid.groups[tracer].variables['event_number'][:][input_idx]
                        qcflag = ifid.groups[tracer].variables['qcflag'][:][input_idx]
                        # the modeled components
                        ch4_model = np.zeros((len(ch4_model_err), len(all_tracers)), np.float64)
                        for itr, tracer in enumerate(all_tracers):
                            ch4_model[:,itr] = tfid.groups[region].groups[tracer].variables['mixing_ratio'][:]

                        # now classify by file and put them in the proper groups
                        unique_station_ids = np.unique(station_id)
                        for site_id in unique_station_ids:
                            file_name = site_id_to_file_name[site_id]

                            # create this group if it's not present
                            if file_name not in fid.groups:
                                gid_dict[file_name] = fid.createGroup(file_name)

                                gid_dict[file_name].site_name = file_name_to_site_name[file_name]
                                gid_dict[file_name].createDimension('n_obs', 0)

                                _ = gid_dict[file_name].createVariable('observed', np.float64, ('n_obs',), **comp_dict)
                                _ = gid_dict[file_name].createVariable('modeled', np.float64, ('n_obs','n_tracer'), **comp_dict)
                                _ = gid_dict[file_name].createVariable('modeled_total', np.float64, ('n_obs',), **comp_dict)
                                _ = gid_dict[file_name].createVariable('date_components', np.int16, ('n_obs', 'idate'), **comp_dict)
                                _ = gid_dict[file_name].createVariable('date_decimal', np.float64, ('n_obs',), **comp_dict)
                                _ = gid_dict[file_name].createVariable('event_number', np.int32, ('n_obs',), **comp_dict)
                                _ = gid_dict[file_name].createVariable('latitude', np.float64, ('n_obs',), **comp_dict)
                                _ = gid_dict[file_name].createVariable('longitude', np.float64, ('n_obs',), **comp_dict)
                                _ = gid_dict[file_name].createVariable('altitude', np.float64, ('n_obs',), **comp_dict)
                                _ = gid_dict[file_name].createVariable('qcflag', np.str, ('n_obs',), **comp_dict)

                            gid = gid_dict[file_name]
                            start_index = index_dict[file_name]
                            idx = (station_id == site_id)
                            nobs = idx.sum()

                            gid.variables['observed'][start_index:start_index+nobs] = ch4_obs[idx]
                            gid.variables['modeled'][start_index:start_index+nobs,:] = ch4_model[idx]
                            gid.variables['modeled_total'][start_index:start_index+nobs] = ch4_model[idx].sum(axis=1)
                            gid.variables['date_components'][start_index:start_index+nobs,:] = idate[idx]
                            gid.variables['date_decimal'][start_index:start_index+nobs] = decdate[idx]
                            gid.variables['event_number'][start_index:start_index+nobs] = event_num[idx]
                            gid.variables['latitude'][start_index:start_index+nobs] = lat[idx]
                            gid.variables['longitude'][start_index:start_index+nobs] = lon[idx]
                            gid.variables['altitude'][start_index:start_index+nobs] = alt[idx]
                            gid.variables['qcflag'][start_index:start_index+nobs] = qcflag[idx]

                            index_dict[file_name] = start_index+nobs

                if progressbar_exists:
                    next(pbar)

            if progressbar_exists:
                pbar.finish()

