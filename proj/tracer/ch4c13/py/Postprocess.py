#!/usr/bin/env python
# -*- coding: utf-8 -*-
import sys, os, pickle, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from collections import defaultdict
from helper_functions import my_Dataset, index_one_array_in_another
import numpy as np
import glob

# Optional module
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm

from Postprocess_base import Postprocess

class CH4_C13_ObsPack(Postprocess):

    def __init__(self, *args):
        super(CH4_C13_ObsPack, self).__init__(*args)
        self.tracer = self.rcf.get('my.tracer.name')
        self.r_std = self.rcf.get('r_std.c13h4.to.c12h4', 'float')

    def Gather_point_samples(self, stage, tracer):
        # Gather all the point samples and organize by input dataset
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CH4_%s'%bname
        site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        with open(site_id_save_file, 'rb') as fid:
            site_dict = pickle.load(fid) # keys are numeric site IDs, values are site info

        # tracer is either 'CH4' or 'CD13C'
        summary_file = None
        if tracer == 'CH4':
            summary_file = os.path.join(self.outputdir, 'ch4_obs_summary_%s.nc'%stage)
        elif tracer == 'CD13C':
            summary_file = os.path.join(self.outputdir, 'c13_obs_summary_%s.nc'%stage)

        data_dict = dict.fromkeys(site_dict.keys())
        index_dict = dict.fromkeys(site_dict.keys())
        for k in index_dict.keys():
            index_dict[k] = 0
        gid_dict = {}

        input_dir = self.rcf.get('output.point.input.dir')
        output_dir = os.path.join(self.outputdir, 'point')
        comp_dict = {'zlib': True, 'complevel': 5, 'shuffle': True}

        with my_Dataset(summary_file, 'w') as fid:
            fid.createDimension('idate', 6)

            for ymd_tuple in tqdm(self.point_ymd, desc='Aggregating %s for point samples'%tracer):
                if self.point_split_period == 'd':
                    input_file = os.path.join(input_dir, 'point_input_%04i%02i%02i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i%02i%02i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i%02i%02i.nc4'%ymd_tuple)
                elif self.point_split_period == 'y':
                    input_file = os.path.join(input_dir, 'point_input_%04i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i.nc4'%ymd_tuple)
                elif self.point_split_period == 'm':
                    input_file = os.path.join(input_dir, 'point_input_%04i%02i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i%02i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i%02i.nc4'%ymd_tuple)
                elif self.point_split_period == 'a':
                    input_file = os.path.join(input_dir, 'point_input.nc4')
                    track_file = os.path.join(output_dir, 'point_output.nc4')
                    depar_file = os.path.join(output_dir, 'point_departures.nc4')

                if not os.path.exists(depar_file):
                    continue

                with my_Dataset(input_file, 'r') as ifid, my_Dataset(track_file, 'r') as tfid, my_Dataset(depar_file, 'r') as dfid:
                    for region in dfid.groups.keys():
                        if not tracer in tfid.groups[region].groups.keys():
                            continue

                        # the input index from the track file
                        input_idx = tfid.groups[region].groups[tracer].variables['id'][:] - 1

                        # some more variables from the input file, using input_idx to index them in the same order
                        obs = ifid.groups[tracer].variables['mixing_ratio'][:][input_idx]
                        station_id = ifid.groups[tracer].variables['station_id'][:][input_idx]
                        lat = ifid.groups[tracer].variables['lat'][:][input_idx]
                        lon = ifid.groups[tracer].variables['lon'][:][input_idx]
                        alt = ifid.groups[tracer].variables['alt'][:][input_idx]
                        idate = ifid.groups[tracer].variables['date_components'][:][input_idx]
                        decdate = ifid.groups[tracer].variables['time_decimal'][:][input_idx]
                        obspack_id = ifid.groups[tracer].variables['obspack_id'][:][input_idx]
                        qcflag = ifid.groups[tracer].variables['qcflag'][:][input_idx]
                        if tracer == 'CD13C':
                            # since we assimilate C.d, we need to read in the d separately
                            obs_d13c = ifid.groups[tracer].variables['d13CH4'][:][input_idx]
                            obs_d13c_err = ifid.groups[tracer].variables['d13CH4_unc'][:][input_idx]

                        # errors from the departure file
                        model_err = dfid.groups[region].groups[tracer].variables['model_error'][:]
                        obs_error = dfid.groups[region].groups[tracer].variables['obs_error'][:]
                        total_err = dfid.groups[region].groups[tracer].variables['error'][:]

                        # modeled mole fraction from the track file
                        model = tfid.groups[region].groups[tracer].variables['mixing_ratio'][:]
                        if tracer == 'CD13C':
                            # since we model C.d, we need to read in the modeled C to derive the modeled d
                            ch4_index = ifid.groups[tracer].variables['CH4_index'][:][input_idx] # the variable CH4_index, read from CD13C and rearranged to be in output order
                            # now read in the 'id' of CH4 and put it in output order
                            input_idx_ch4 = tfid.groups[region].groups['CH4'].variables['id'][:] - 1 # CH4 input indices
                            ch4_id_from_input = ifid.groups['CH4'].variables['id'][:][input_idx_ch4] # 'id' from CH4, in output order
                            model_ch4 = tfid.groups[region].groups['CH4'].variables['mixing_ratio'][:] # model CH4, in output order
                            # for each element in ch4_index, find its position in ch4_id_from_input
                            ch4_model_indices = index_one_array_in_another(ch4_id_from_input, ch4_index)
                            if np.any(ch4_model_indices.mask):
                                raise RuntimeError('Not all d13C obs have corresponding CH4 obs')
                            ch4_model_indices = ch4_model_indices.data
                            # now we get modeled CH4 at those indices
                            model_ch4 = model_ch4[ch4_model_indices]
                            # calculate modeled d13c from these two
                            big_del = model/model_ch4
                            little_del = (1.0 + big_del)/(1.0 - self.r_std*(1.0 + big_del)) - 1.0
                            model_d13c = little_del * 1000.0
                            # as a check, verify that the CH4 and d13C station IDs match
                            station_id_ch4 = tfid.groups[region].groups['CH4'].variables['station_id'][:][ch4_model_indices]
                            assert np.all(station_id == station_id_ch4), 'Unable to match d13C and CH4 modeled values'
                            # as another check, read in the lat/lon/alt/time for CH4 from the departure file and store them separately
                            lat_ch4 = dfid.groups[region].groups['CH4'].variables['lat'][:][ch4_model_indices]
                            lon_ch4 = dfid.groups[region].groups['CH4'].variables['lon'][:][ch4_model_indices]
                            alt_ch4 = dfid.groups[region].groups['CH4'].variables['alt'][:][ch4_model_indices]
                            idate_ch4 = dfid.groups[region].groups['CH4'].variables['date_components'][:][ch4_model_indices]

                        # now classify by dataset and put in output file
                        unique_station_ids = np.unique(station_id) # station_id came from the input file
                        for site_id in unique_station_ids:
                            if tracer == 'CH4':
                                dataset = os.path.splitext(site_dict[site_id]['filename'])[0]
                            elif tracer == 'CD13C':
                                dataset = os.path.splitext(site_dict[site_id]['filename_c13'])[0]

                            if dataset not in fid.groups:
                                # create the group and all associated variables/dimensions
                                gid = fid.createGroup(dataset)
                                setattr(gid, 'site_name', site_dict[site_id]['name'])
                                setattr(gid, 'station_id', np.int32(site_id))
                                gid.createDimension('n_obs', None)

                                _ = gid.createVariable('observed', np.float64, ('n_obs',), **comp_dict)
                                _ = gid.createVariable('modeled', np.float64, ('n_obs',), **comp_dict)
                                _ = gid.createVariable('date_components', np.int16, ('n_obs', 'idate'), **comp_dict)
                                _ = gid.createVariable('date_decimal', np.float64, ('n_obs',), **comp_dict)
                                _ = gid.createVariable('latitude', np.float64, ('n_obs',), **comp_dict)
                                _ = gid.createVariable('longitude', np.float64, ('n_obs',), **comp_dict)
                                _ = gid.createVariable('altitude', np.float64, ('n_obs',), **comp_dict)
                                _ = gid.createVariable('qcflag', str, ('n_obs',))
                                _ = gid.createVariable('obspack_id', str, ('n_obs',))
                                _ = gid.createVariable('obs_error', np.float64, ('n_obs',), **comp_dict)
                                _ = gid.createVariable('model_error', np.float64, ('n_obs',), **comp_dict)
                                _ = gid.createVariable('total_error', np.float64, ('n_obs',), **comp_dict)

                                if tracer == 'CD13C':
                                    # a few extra variables, which are related to raw d13C (instead  of what is assimilated)
                                    _ = gid.createVariable('obs_d13CH4', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid.createVariable('obs_d13CH4_err', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid.createVariable('model_d13CH4', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid.createVariable('model_CH4', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid.createVariable('lat_CH4', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid.createVariable('lon_CH4', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid.createVariable('alt_CH4', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid.createVariable('idate_CH4', np.int16, ('n_obs', 'idate'), **comp_dict)

                                gid_dict[site_id] = gid

                            gid = gid_dict[site_id]
                            start_index = index_dict[site_id]
                            idx = (station_id == site_id) # station_id is an array from the input file, site_id is a scalar
                            nobs = idx.sum()

                            gid.variables['observed'][start_index:start_index+nobs] = obs[idx]
                            gid.variables['modeled'][start_index:start_index+nobs] = model[idx]
                            gid.variables['date_components'][start_index:start_index+nobs,:] = idate[idx]
                            gid.variables['date_decimal'][start_index:start_index+nobs] = decdate[idx]
                            gid.variables['latitude'][start_index:start_index+nobs] = lat[idx]
                            gid.variables['longitude'][start_index:start_index+nobs] = lon[idx]
                            gid.variables['altitude'][start_index:start_index+nobs] = alt[idx]
                            gid.variables['qcflag'][start_index:start_index+nobs] = qcflag[idx]
                            gid.variables['obspack_id'][start_index:start_index+nobs] = obspack_id[idx]
                            gid.variables['obs_error'][start_index:start_index+nobs] = obs_error[idx]
                            gid.variables['model_error'][start_index:start_index+nobs] = model_err[idx]
                            gid.variables['total_error'][start_index:start_index+nobs] = total_err[idx]

                            if tracer == 'CD13C':
                                gid.variables['obs_d13CH4'][start_index:start_index+nobs] = obs_d13c[idx]
                                gid.variables['obs_d13CH4_err'][start_index:start_index+nobs] = obs_d13c_err[idx]
                                gid.variables['model_d13CH4'][start_index:start_index+nobs] = model_d13c[idx]
                                gid.variables['model_CH4'][start_index:start_index+nobs] = model_ch4[idx]
                                gid.variables['lat_CH4'][start_index:start_index+nobs] = lat_ch4[idx]
                                gid.variables['lon_CH4'][start_index:start_index+nobs] = lon_ch4[idx]
                                gid.variables['alt_CH4'][start_index:start_index+nobs] = alt_ch4[idx]
                                gid.variables['idate_CH4'][start_index:start_index+nobs] = idate_ch4[idx]

                            index_dict[site_id] = start_index+nobs

    def summarizeOutputs(self, stage):
        self.switchOutputs('on')

        if stage == 'first':
            # self.summarizeObservations('aggregated_obs_prior.nc4')
            self.Gather_point_samples('apri', 'CD13C')
            self.Gather_point_samples('apri', 'CH4')
            if self.rcf.get('satellite.CH4.daily.summary.files', 'bool', default=True):
                self.daily_sat_summary_files('apri') # tracers specified in rc file

        elif stage == 'last':
            # self.summarizeObservations('aggregated_obs_poste.nc4')
            self.Gather_point_samples('apos', 'CD13C')
            self.Gather_point_samples('apos', 'CH4')
            # self.stationMismatches()
            if self.rcf.get('satellite.CH4.daily.summary.files', 'bool', default=True):
                self.daily_sat_summary_files('apos') # tracers specified in rc file

        self.switchOutputs('off')

    def extendedFilesToArchive(self, mode):
        file_list = []

        if mode == 'i':
            return file_list

        elif mode == 'o':
            target_dir = os.path.join(self.archive_folder, 'outputs')

            for stage in ['apri', 'apos']:
                # CH4 and d13C summary files
                for tracer in ['ch4', 'c13']:
                    fname = os.path.join(self.outputdir, '%s_obs_summary_%s.nc'%(tracer, stage))
                    if os.path.exists(fname):
                        file_list.append((fname, target_dir))

                # TROPOMI output files
                sat_daily_files = self.rcf.get('satellite.CH4.daily.summary.files', 'bool', default=False)
                if sat_daily_files:
                    sat_summary_dir = os.path.join(self.archive_folder, 'outputs', 'daily-sat-%s'%stage)
                    source_files = glob.glob(os.path.join(self.outputdir, 'daily-sat-%s'%stage, 'TM5-4DVAR.histo_inputs.*.nc'))
                    for src_file in source_files:
                        file_list.append((src_file, sat_summary_dir))

        return file_list

class CH4_C13_IDS(Postprocess):

    def __init__(self, *args):
        super(CH4_C13_IDS, self).__init__(*args)
        self.tracer = self.rcf.get('my.tracer.name')
        self.r_std = self.rcf.get('r_std.c13h4.to.c12h4', 'float')

    def Gather_point_samples(self, stage):
        # Gather all the point samples and organize by input file name
        # First, gather all possible site IDs
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CH4_%s'%bname
        site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        with open(site_id_save_file, 'rb') as fid:
            site_dict = pickle.load(fid)

        ctot_summary_file = os.path.join(self.outputdir, 'ch4_obs_summary_%s.nc'%stage)
        c13_summary_file = os.path.join(self.outputdir, 'c13_obs_summary_%s.nc'%stage)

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
                common_part = os.path.commonprefix(namelist).strip()
                if common_part.endswith('level'):
                    file_name_to_site_name[fname] = common_part.strip('level').strip()
                else:
                    file_name_to_site_name[fname] = common_part.strip()

        gid_dict = dict.fromkeys(self.species)
        for tracer in self.species:
            gid_dict[tracer] = dict.fromkeys(distinct_file_names)
        index_dict = dict.fromkeys(self.species)
        for tracer in self.species:
            index_dict[tracer] = defaultdict(int) # the keys will be file names

        input_dir = self.rcf.get('output.point.input.dir')
        output_dir = os.path.join(self.outputdir, 'point')
        comp_dict = {'zlib': True, 'complevel': 5, 'shuffle': True}

        fid = dict.fromkeys(self.species)
        with my_Dataset(ctot_summary_file, 'w') as fid['CH4'], my_Dataset(c13_summary_file, 'w') as fid['CD13C']:
            fid['CH4'].createDimension('idate', 6)
            fid['CD13C'].createDimension('idate', 6)

            for ymd_tuple in tqdm(self.point_ymd, desc='Calculating C13 for point samples'):
                if self.point_split_period == 'd':
                    input_file = os.path.join(input_dir, 'point_input_%04i%02i%02i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i%02i%02i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i%02i%02i.nc4'%ymd_tuple)
                elif self.point_split_period == 'y':
                    input_file = os.path.join(input_dir, 'point_input_%04i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i.nc4'%ymd_tuple)
                elif self.point_split_period == 'm':
                    input_file = os.path.join(input_dir, 'point_input_%04i%02i.nc4'%ymd_tuple)
                    track_file = os.path.join(output_dir, 'point_output_%04i%02i.nc4'%ymd_tuple)
                    depar_file = os.path.join(output_dir, 'point_departures_%04i%02i.nc4'%ymd_tuple)
                elif self.point_split_period == 'a':
                    input_file = os.path.join(input_dir, 'point_input.nc4')
                    track_file = os.path.join(output_dir, 'point_output.nc4')
                    depar_file = os.path.join(output_dir, 'point_departures.nc4')

                if not os.path.exists(depar_file):
                    continue

                with my_Dataset(input_file, 'r') as ifid, my_Dataset(track_file, 'r') as tfid, my_Dataset(depar_file, 'r') as dfid:
                    for region in dfid.groups.keys():
                        # Some variables need to be present at the same time for both tracers to construct the d13C modeled
                        model = dict.fromkeys(self.species)
                        event_num = dict.fromkeys(self.species)
                        station_id = dict.fromkeys(self.species)

                        for tracer in self.species:
                            if not tracer in tfid.groups[region].groups.keys():
                                continue

                            # the input index from the track file
                            input_idx = tfid.groups[region].groups[tracer].variables['id'][:] - 1
                            # errors from the departure file
                            model_err = dfid.groups[region].groups[tracer].variables['model_error'][:]
                            obs_error = dfid.groups[region].groups[tracer].variables['obs_error'][:]
                            total_err = dfid.groups[region].groups[tracer].variables['error'][:]
                            # some more variables from the input file, using input_idx to index them in the same order
                            obs = ifid.groups[tracer].variables['mixing_ratio'][:][input_idx]
                            station_id[tracer] = ifid.groups[tracer].variables['station_id'][:][input_idx]
                            lat = ifid.groups[tracer].variables['lat'][:][input_idx]
                            lon = ifid.groups[tracer].variables['lon'][:][input_idx]
                            alt = ifid.groups[tracer].variables['alt'][:][input_idx]
                            idate = ifid.groups[tracer].variables['date_components'][:][input_idx]
                            decdate = ifid.groups[tracer].variables['time_decimal'][:][input_idx]
                            event_num[tracer] = ifid.groups[tracer].variables['event_number'][:][input_idx]
                            qcflag = ifid.groups[tracer].variables['qcflag'][:][input_idx]
                            if tracer == 'CD13C':
                                # since we assimilate C.d, we need to read in the d separately
                                obs_d13c = ifid.groups[tracer].variables['d13CH4'][:][input_idx]
                                obs_d13c_err = ifid.groups[tracer].variables['d13CH4_unc'][:][input_idx]
                            # modeled mole fraction from the track file
                            model[tracer] = tfid.groups[region].groups[tracer].variables['mixing_ratio'][:]

                            # now classify by file and put them in the proper groups
                            unique_station_ids = np.unique(station_id[tracer]) # station_id came from the input file
                            for site_id in unique_station_ids:
                                file_name = site_id_to_file_name[site_id]

                                # create this group if it's not present
                                if file_name not in fid[tracer].groups:
                                    gid_dict[tracer][file_name] = fid[tracer].createGroup(file_name)

                                    gid_dict[tracer][file_name].site_name = file_name_to_site_name[file_name]
                                    gid_dict[tracer][file_name].createDimension('n_obs', 0)

                                    _ = gid_dict[tracer][file_name].createVariable('observed', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('modeled', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('date_components', np.int16, ('n_obs', 'idate'), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('date_decimal', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('event_number', np.int32, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('station_id', np.int32, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('latitude', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('longitude', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('altitude', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('qcflag', np.str, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('obs_error', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('model_error', np.float64, ('n_obs',), **comp_dict)
                                    _ = gid_dict[tracer][file_name].createVariable('total_error', np.float64, ('n_obs',), **comp_dict)

                                    if tracer == 'CD13C':
                                        # a few extra variables, which are related to raw d13C (instead  of what is assimilated)
                                        _ = gid_dict[tracer][file_name].createVariable('obs_d13CH4', np.float64, ('n_obs',), **comp_dict)
                                        _ = gid_dict[tracer][file_name].createVariable('obs_d13CH4_err', np.float64, ('n_obs',), **comp_dict)
                                        _ = gid_dict[tracer][file_name].createVariable('model_d13CH4', np.float64, ('n_obs',), **comp_dict)

                                gid = gid_dict[tracer][file_name]
                                start_index = index_dict[tracer][file_name]
                                idx = (station_id[tracer] == site_id) # station_id[tracer] is an array from the input file, site_id is a scalar
                                nobs = idx.sum()

                                gid.variables['observed'][start_index:start_index+nobs] = obs[idx]
                                gid.variables['modeled'][start_index:start_index+nobs] = model[tracer][idx]
                                gid.variables['date_components'][start_index:start_index+nobs,:] = idate[idx]
                                gid.variables['date_decimal'][start_index:start_index+nobs] = decdate[idx]
                                gid.variables['event_number'][start_index:start_index+nobs] = event_num[tracer][idx]
                                gid.variables['station_id'][start_index:start_index+nobs] = station_id[tracer][idx]
                                gid.variables['latitude'][start_index:start_index+nobs] = lat[idx]
                                gid.variables['longitude'][start_index:start_index+nobs] = lon[idx]
                                gid.variables['altitude'][start_index:start_index+nobs] = alt[idx]
                                gid.variables['qcflag'][start_index:start_index+nobs] = qcflag[idx]
                                gid.variables['obs_error'][start_index:start_index+nobs] = obs_error[idx]
                                gid.variables['model_error'][start_index:start_index+nobs] = model_err[idx]
                                gid.variables['total_error'][start_index:start_index+nobs] = total_err[idx]

                                if tracer == 'CD13C':
                                    # This piece of code relies on event_num['CH4'], model['CH4'] and station_id['CH4'] already being filled by the time we get to CD13C
                                    gid.variables['obs_d13CH4'][start_index:start_index+nobs] = obs_d13c[idx]
                                    gid.variables['obs_d13CH4_err'][start_index:start_index+nobs] = obs_d13c_err[idx]

                                    # Calculate the modeled d13C assuming that both modeled CH4 and CD13C have been filled
                                    evt_num_13 = event_num['CD13C'][idx] # only the event nums for this station for C13 obs

                                    # We also need to find Ctot-related variables for this station. We can't use the array idx, because that refers to d13C now.
                                    idx_tot = (station_id['CH4'] == site_id)
                                    model_tot = model['CH4'][idx_tot]
                                    evt_num_tot = event_num['CH4'][idx_tot] # all CH4 obs for this site/station

                                    # The event numbers better be unique
                                    if len(set(evt_num_tot)) != len(evt_num_tot):
                                        print('Not all CH4 event numbers in {0:s} for site {1:d} corresponding to {2:s} are unique'.format(input_file, site_id, file_name))
                                        raise RuntimeError
                                    if len(set(evt_num_13)) != len(evt_num_13):
                                        print('Not all d13CH4 event numbers in {0:s} for site {1:d} corresponding to {2:s} are unique'.format(input_file, site_id, file_name))

                                    # Given a set of event numbers for C13 obs (evt_num_13), we need to find the matching indices in evt_num_tot, which are the
                                    # event numbers for CH4 obs. E.g., if evt_num_tot = [1,4,11,15,16,17,25,30], and evt_num_13=[4,17,25], we need the result
                                    # [1,5,6], because evt_num_tot[1,5,6] = evt_num_13. Say evt_num_13 is length N and evt_num_tot is length M>N. evt_num_13[:,None]
                                    # is an Nx1 array, and evt_num_tot[None,:] is a 1xM array. Then (evt_num_13[:,None] == evt_num_tot[None,:]) is an MxN boolean
                                    # array, where the ij-th element is True iff evt_num_13[i] = evt_num_tot[j]. So each row should contain exactly one True, and the
                                    # column indices of those True elements are the indices we want. This is achieved by np.where(), which, if fed a 2D array, returns
                                    # a tuple of indices, the first element being the row indices and the second column indices, of the True elements in the 2D array.
                                    index_match = np.where(evt_num_13[:,None] == evt_num_tot[None,:])[1] # this is [1,5,6] in the above example
                                    nmatches = len(index_match)

                                    if nmatches != nobs:
                                        raise RuntimeError(
                                            '{0:s} with site number {1:d} has {2:d} C13 obs and {3:d} matching C obs in {4:s}'.format(
                                            file_name, site_id, nobs, nmatches, os.path.basename(input_file)
                                            ))

                                    modeled_ch4 = model_tot[index_match]
                                    modeled_cd13c = model['CD13C'][idx]
                                    big_del = modeled_cd13c/modeled_ch4
                                    little_del = (1.0 + big_del)/(1.0 - self.r_std*(1.0 + big_del)) - 1.0
                                    little_del = little_del * 1000.0
                                    gid.variables['model_d13CH4'][start_index:start_index+nobs] = little_del

                                index_dict[tracer][file_name] = start_index+nobs

    def summarizeOutputs(self, stage):
        self.switchOutputs('on')

        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            self.Gather_point_samples('apri')
        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            self.Gather_point_samples('apos')
            self.stationMismatches()

        self.switchOutputs('off')

    def extendedFilesToArchive(self, mode):
        file_list = []

        if mode == 'i':
            pass

        elif mode == 'o':
            target_dir = os.path.join(self.archive_folder, 'outputs')

            for stage in ['apri', 'apos']:
                # CH4 and d13C summary files
                for tracer in ['ch4', 'c13']:
                    fname = os.path.join(self.outputdir, '%s_obs_summary_%s.nc'%(tracer, stage))
                    if os.path.exists(fname):
                        file_list.append((fname, target_dir))

        return file_list

class CH4_C13_IDS_MC(CH4_C13_IDS):
    # When we do a Monte Carlo run to calculate covariances, there is no reason to archive anything other than the VPP files.
    # So we will re-write the basicFilesToArchive method to ignore everything else.
    def __init__(self, *args):
        super(CH4_C13_IDS_MC, self).__init__(*args)

    def basicFilesToArchive(self, mode):
        # Return a list of files to archive, common to all inversions. Mode is 'i' for input files,
        # 'o' for output files. In fact, we will return a list of tuples, each tuple being
        # (source, destination), because we want to put files into folders such as 'satellite', 'point', etc.
        file_list = []

        if mode == 'i':
            target_dir = os.path.join(self.archive_folder, 'inputs')

            # The VPP rc file
            file_list.append((self.vpp_rc_file, target_dir))
            # The emissions
            fname = os.path.join(self.outputdir, 'emission_apri.nc4')
            file_list.append((fname, target_dir))
            fname = os.path.join(self.outputdir, 'emission_apos.nc4')
            file_list.append((fname, target_dir))

        elif mode == 'o':
            target_dir = os.path.join(self.archive_folder, 'outputs')

            # The optimization trajectory
            optim_class = self.rcf.get('my.optimizer.class')
            if optim_class in ['conGrad', 'conGrad_MC']:
                fname = os.path.join(self.outputdir, 'congrad_debug.out')
            elif optim_class == 'm1qn3':
                fname = os.path.join(self.outputdir, 'm1qn3_debug.out')
            file_list.append((fname, target_dir))

            flist_rc = self.rcf.get('archive.other.output.files', default='').split()
            for fname_rc in flist_rc:
                fname = os.path.join(self.outputdir, fname_rc)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))

            # The VPP output files
            if self.rcf.get('vpp.APOS', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_APOS.nc')
                file_list.append((fname, target_dir))
            if self.rcf.get('vpp.APRI', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_APRI.nc')
                file_list.append((fname, target_dir))
            if self.rcf.get('vpp.APOSCOV', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_COV_APOS.nc')
                file_list.append((fname, target_dir))
            if self.rcf.get('vpp.APRICOV', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_COV_APRI.nc')
                file_list.append((fname, target_dir))
            if self.rcf.get('vpp.grid', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_GRID.nc')
                file_list.append((fname, target_dir))

        return file_list
