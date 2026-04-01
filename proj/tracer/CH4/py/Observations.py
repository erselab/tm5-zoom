#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os, re, calendar, glob, warnings
from datetime import datetime, timedelta
import numpy as np
from collections import defaultdict, OrderedDict

from Observations_base import Observations
from helper_functions import my_Dataset, decimal_date, Timer
from tm5_utils import sat_utils # for inflating errors

class ObsPack(Observations):

    def __init__(self, *args, **kwargs):
        super(ObsPack, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'
        obspack_versions = self.rcf.get('%s.obspack.versions'%self.tracer).split()
        obspack_root = self.rcf.get('%s.obspack.root'%self.tracer)
        # We can specify a set of ObsPacks to read, along with their periods of validity. E.g., GV+2.1 from the beginning of time to
        # Jan 1 2015, NRT3.3 from Jan 1 2015 to the Jan 1 2017, NRT4.0 from Jan 1 2017 to the end of time.
        # Currently the GV+ N.x and NRT N+1.x are designed not to overlap, so we don't need this functionality
        self.obspack_dirs = dict.fromkeys(obspack_versions)
        self.obspack_time_periods = dict.fromkeys(obspack_versions)
        for obs_ver in obspack_versions:
            self.obspack_dirs[obs_ver] = os.path.join(obspack_root, obs_ver, 'data', 'nc')
            key = '%s.%s.start_date'%(self.tracer, obs_ver)
            value = self.rcf.get(key, default='1900-01-01')
            start_date = datetime.strptime(value, '%Y-%m-%d')
            key = '%s.%s.end_date'%(self.tracer, obs_ver)
            value = self.rcf.get(key, default='2100-01-01')
            end_date = datetime.strptime(value, '%Y-%m-%d')
            self.obspack_time_periods[obs_ver] = (start_date, end_date)

        # What should the sampling strategy be?
        self.sampling_strategy = self.rcf.get('%s.obspack.sampling.strategy'%self.tracer, 'int')
        # We add flags to (optionally) disable the assimilation of these data
        self.assimilate = self.rcf.get('%s.point.assimilate'%self.tracer, 'bool', default=True)
        self.unassim_mdm = self.rcf.get('%s.point.unassimilate.mdm'%self.tracer, 'float')
        self.static_platforms = self.rcf.get('%s.obspack.static_platforms'%self.tracer).split()

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        self.latest_site_id = 1
        self.site_id_dict = {}

        # For ObsPack, keep track of which PI contributed data for which station
        self.stations_by_PI = defaultdict(list)

    def detect_duplicate_obspack_files(self):
        # When we are combining multiple obspacks, it is easy to double count datasets
        # This routine detects such possible duplicates
        max_len = max([len(s) for s in self.obspack_dirs.keys()])
        obspack_files_by_release = {}
        for obspack_ver, obspack_dir in self.obspack_dirs.items():
            new_files = glob.glob(os.path.join(obspack_dir, 'ch4_*.nc'))
            new_files.sort(key=lambda x: os.path.basename(x))
            # before we add this list to obspack_files_by_release, check for duplicates
            for cur_file in new_files:
                for prev_dir, prev_files in obspack_files_by_release.items():
                    prev_basenames = [os.path.basename(x) for x in prev_files]
                    if os.path.basename(cur_file) in prev_basenames:
                        # get and print the time spans
                        prev_file = prev_files[prev_basenames.index(os.path.basename(cur_file))]
                        with my_Dataset(prev_file, 'r') as fid:
                            time = fid.variables['time'][:]
                            prev_max_time = datetime(1970,1,1) + timedelta(seconds=int(time.max()))
                            prev_min_time = datetime(1970,1,1) + timedelta(seconds=int(time.min()))
                        with my_Dataset(cur_file, 'r') as fid:
                            time = fid.variables['time'][:]
                            cur_max_time = datetime(1970,1,1) + timedelta(seconds=int(time.max()))
                            cur_min_time = datetime(1970,1,1) + timedelta(seconds=int(time.min()))

                        # is there one that covers the other?
                        if prev_max_time == cur_max_time and prev_min_time == cur_min_time:
                            prev_post = '¯\_(ツ)_/¯' ; cur_post = '¯\_(ツ)_/¯'
                        elif prev_max_time < cur_min_time or prev_min_time > cur_max_time:
                            prev_post = self.pre_chars['succ'] ; cur_post = self.pre_chars['succ']
                        elif prev_max_time >= cur_max_time and prev_min_time <= cur_min_time:
                            prev_post = self.pre_chars['succ'] ; cur_post = ''
                        elif cur_max_time >= prev_max_time and cur_min_time <= prev_min_time:
                            prev_post = '' ; cur_post = self.pre_chars['succ']
                        else:
                            prev_post = self.pre_chars['warn'] ; cur_post = self.pre_chars['warn']
                        print('%s exists in multiple obspacks'%os.path.basename(cur_file))
                        print('-'*len(os.path.basename(cur_file)))
                        print('%s : %s to %s  %s'%(
                            prev_dir.rjust(max_len), prev_min_time.strftime('%Y-%m-%d %H:%M'), prev_max_time.strftime('%Y-%m-%d %H:%M'), prev_post))
                        print('%s : %s to %s  %s'%(
                            obspack_ver.rjust(max_len), cur_min_time.strftime('%Y-%m-%d %H:%M'), cur_max_time.strftime('%Y-%m-%d %H:%M'), cur_post))
                        print()
            obspack_files_by_release[obspack_ver] = new_files

    def ConsolidateObs(self, **kwargs):
        new_site_dict = kwargs['new_site_dict'] if 'new_site_dict' in kwargs else True

        if not new_site_dict:
            self.site_id_dict = self.Load_prev_site_ids()
            if len(self.site_id_dict.keys()) == 0: # must be that previous periods had no observations
                self.latest_site_id = 1
            else:
                self.latest_site_id = max(self.site_id_dict.keys()) + 1

        obspack_files_by_release = {}
        selection_criteria = {}
        for obspack_ver, obspack_dir in self.obspack_dirs.items():
            new_files = glob.glob(os.path.join(obspack_dir, 'ch4_*.nc'))
            new_files.sort(key=lambda x: os.path.basename(x))
            obspack_files_by_release[obspack_ver] = new_files
            selection_file = self.rcf.get('%s.obspack.selection.%s'%(self.tracer, obspack_ver))
            with open(selection_file, 'r') as fid:
                all_lines = fid.readlines()
                header_cols = [s.lower() for s in all_lines[0].split(',')]
                fname_col = header_cols.index('filename')
                night_col = header_cols.index('assim nighttime')
                day_col = header_cols.index('assim daytime')
                alt_col = header_cols.index('min altitude')
                err_col = header_cols.index('nominal obs err')

                all_lines = all_lines[1:] # data lines
                selection_criteria[obspack_ver] = {}
                for line in all_lines:
                    atoms = [s.strip() for s in line.split(',')]
                    fname = atoms[fname_col]
                    selection_criteria[obspack_ver][fname] = {
                        'assim_night': bool(int(atoms[night_col])),
                        'assim_day': bool(int(atoms[day_col])),
                        }
                    if len(atoms[alt_col]) > 0:
                        selection_criteria[obspack_ver][fname]['min_alt'] = float(atoms[alt_col])
                    if len(atoms[err_col]) > 0:
                        selection_criteria[obspack_ver][fname]['nominal_err'] = float(atoms[err_col])

            # check if each netcdf file has a corresponding data selection row
            for fname in obspack_files_by_release[obspack_ver]:
                if not os.path.basename(fname) in selection_criteria[obspack_ver]:
                    raise RuntimeError('No selection criteria specified for file %s in obspack version %s'%(os.path.basename(fname), obspack_ver))

        for obspack_ver, file_list in obspack_files_by_release.items():
            self.log_message(self.point_obs_log_file, 'ObsPack release %s has %i files'%(obspack_ver, len(file_list)), True)

        # keep track of how many obs from each file
        # obs_from_file = OrderedDict()
        write_dict = defaultdict(list)

        for obspack_ver, file_list in obspack_files_by_release.items():
            for file_name in file_list:
                # obs_from_file[file_name] = (0, 0, 0) # (total obs, obs assimilated, site id)

                bname = os.path.basename(file_name)
                try:
                    ret_dict = self.parseFile(file_name, selection_criteria[obspack_ver][bname])
                except:
                    self.log_message(self.point_obs_log_file,
                        '%s Error reading %s'%(self.pre_chars['err'], file_name), True)
                    raise

                if len(ret_dict.keys()) == 0:
                    continue

                for key, value in ret_dict.items():
                    write_dict[key].extend(value)

                # obs_from_file[file_name] = (len(ret_dict['value']), (ret_dict['value_unc'] < self.unassim_mdm/2.0).sum(), ret_dict['site_id'][0])

        # now write out the dictionary of site codes, etc.
        self.writeSiteIDFile(self.site_id_save_file, self.site_id_dict)

        self.writeStationFile()

        # sort by time and put into dictionary
        sort_order = np.argsort(write_dict['times'])
        for k, v in write_dict.items():
            write_dict[k] = np.array(v)[sort_order]

        return write_dict

    def parseFile(self, file_name, select_dict, **kwargs):
        verbose = kwargs['verbose'] if 'verbose' in kwargs else False
        ret_dict = {}

        site_cat = os.path.basename(file_name).split('_')[2] # such as 'shipboard-flask', will be used later
        lab_code = os.path.basename(file_name).split('_')[3] # string, '1' or '7' or '2' or ...
        abbr_fname = os.path.sep.join(file_name.split(os.path.sep)[-4:])

        start_time_decimal = decimal_date(self.StartTime)
        end_time_decimal = decimal_date(self.EndTime)

        qcflag_labs = self.rcf.get('%s.respect.qcflag.labs'%self.tracer, default='').split()

        with my_Dataset(file_name, 'r') as fid:
            decimal_year = fid.variables['time_decimal'][:]
            time_idx = np.logical_and(decimal_year >= start_time_decimal, decimal_year < end_time_decimal)

            # From now on, all variables will be read with this time_idx
            n_obs = time_idx.sum()
            if n_obs == 0:
                return ret_dict

            if site_cat.endswith('insitu'):
                value_unc_varname = 'value_std_dev'
            else:
                value_unc_varname = 'value_unc'
            if value_unc_varname not in fid.variables:
                value_unc_varname = None

            # Catch NaNs in some variables that absolutely should not have NaNs
            vars_without_invalids = ['value', 'latitude', 'longitude', 'altitude']
            if value_unc_varname is not None:
                vars_without_invalids.append(value_unc_varname)
            for var_name in vars_without_invalids:
                x_ = fid.variables[var_name][:]
                nan_idx = np.logical_or(np.isnan(x_), np.isinf(x_))
                if nan_idx.sum() > 0:
                    self.log_message(
                        self.point_obs_log_file, '%s File %s has NaN or Inf in some critical variable'%(self.pre_chars['warn'], abbr_fname), True)
                    time_idx = np.logical_and(time_idx, ~nan_idx)

            # Also catch negative mole fraction values
            neg_idx = fid.variables['value'][:] <= 0.0
            if neg_idx.sum() > 0:
                time_idx = np.logical_and(time_idx, ~neg_idx)

            n_obs = time_idx.sum()
            if n_obs == 0:
                return ret_dict

            # Read the latitude, longitude and altitude here, and subset the times
            latitude = fid.variables['latitude'][:][time_idx]
            longitude = fid.variables['longitude'][:][time_idx]
            altitude = fid.variables['altitude'][:][time_idx]
            epoch_times = fid.variables['time'][:][time_idx]
            utc_times = np.array([datetime(1970,1,1) + timedelta(seconds=int(d)) for d in epoch_times])
            decimal_year = decimal_year[time_idx]

            # Read the CH4 value
            ch4 = 1.0E9 * fid.variables['value'][:][time_idx] # ppb

            # And the uncertainty
            if value_unc_varname is not None:
                mdm = 1.0E9 * fid.variables[value_unc_varname][:][time_idx]
                if isinstance(mdm, np.ma.MaskedArray):
                    if mdm.mask.sum() > 0:
                        self.log_message(
                            self.point_obs_log_file,
                            '%s Filling %i masked %s in %s'%(self.pre_chars['warn'], mdm.mask.sum(), value_unc_varname, abbr_fname),
                            True)
                    mdm = mdm.filled(self.unassim_mdm)
                # in case we're using 'value_std_dev', check if the stddev is too low
                if value_unc_varname == 'value_std_dev':
                    stddev_min = self.rcf.get('%s.obspack.value_std_dev.min'%self.tracer, 'float')
                    mdm = np.where(mdm < stddev_min, stddev_min, mdm)
            else:
                if 'nominal_err' in select_dict:
                    mdm = select_dict['nominal_err'] * np.ones(n_obs, np.float64)
                    self.log_message(
                        self.point_obs_log_file,
                        '%s Assigning obs error of %.2f ppm to %s'%(self.pre_chars['stat'], select_dict['nominal_err'], abbr_fname), True)
                else:
                    mdm = self.unassim_mdm * np.ones(n_obs, np.float64)
                    # print a warning if we were supposed to assimilate any data from this dataset
                    if select_dict['assim_day'] or select_dict['assim_night']:
                        self.log_message(
                            self.point_obs_log_file,
                            '%s no way to assign uncertainty for %s, not assimilating any data'%(self.pre_chars['err'], abbr_fname), True)

            # Now we get to subselecting for assimilation. Even obs that are not assimilated will be simulated.
            assim_idx = np.ones(n_obs, bool)
            assim_idx[:] = True # just to be sure

            obs_flag = fid.variables['obs_flag'][:][time_idx]
            # should we filter by qcflag?
            use_qcflag = lab_code in qcflag_labs and 'qcflag' in fid.variables
            if use_qcflag:
                if fid.variables['qcflag'].dtype == str:
                    qcflag = fid.variables['qcflag'][:][time_idx]
                elif fid.variables['qcflag'].dtype == 'S1':
                    qcflag = np.array([bytes.decode(b''.join(s)) for s in fid.variables['qcflag'][:].data[time_idx]])
                else:
                    raise RuntimeError('Do not know how to parse qcflag from %s'%file_name)
                assim_idx = np.logical_and(assim_idx, np.array([q.startswith('..') for q in qcflag]))
            else: # filter other labs by obs_flag
                assim_idx = np.logical_and(assim_idx, obs_flag == 1)

            # is there a minimum altitude specified for assimilation?
            if 'min_alt' in select_dict:
                assim_idx = np.logical_and(assim_idx, altitude >= select_dict['min_alt'])

            # Filter by custom ranges of variables defined in the rc file
            subselect_key = '%s.obspack.%s.subselect'%(self.tracer, os.path.basename(file_name))
            try:
                values = self.rcf.get(subselect_key).split(';')
                for value in values:
                    var_name, lo, hi = value.split(',')
                    var_name = var_name.strip() ; lo = float(lo) ; hi = float(hi)
                    filter_var = fid.variables[var_name][:][time_idx]
                    if filter_var.dtype == 'S1':
                        if isinstance(filter_var, np.ma.masked_array):
                            filter_var = filter_var.data
                        filter_var = np.array([float(''.join(s)) for s in filter_var])
                    add_idx = np.logical_and(filter_var > lo, filter_var < hi)
                    assim_idx = np.logical_and(assim_idx, add_idx)
                    self.log_message(
                        self.point_obs_log_file,
                        '%s Of %i obs in file %s, %i filtered out due to key %s : %s'%(
                            self.pre_chars['warn'], len(add_idx), os.path.basename(file_name), len(add_idx)-add_idx.sum(), subselect_key, value),
                        True)
            except KeyError:
                pass

            # Filter by local time, if needed
            assim_day = select_dict['assim_day']
            assim_night = select_dict['assim_night']
            add_idx = np.ones(n_obs, bool)
            if assim_day and assim_night:
                add_idx[:] = True
            elif assim_day:
                add_idx = self.filter_by_local_time(utc_times, longitude, 'afternoon')
            elif assim_night:
                add_idx = self.filter_by_local_time(utc_times, longitude, 'night')
            else:
                add_idx[:] = False
            assim_idx = np.logical_and(assim_idx, add_idx)

            if (assim_day ^ assim_night) and not np.all(add_idx): # logical XOR, for debugging
                self.log_message(self.point_obs_log_file,
                    '%s %i of %i obs from %s rejected by day/night filtering'%(self.pre_chars['warn'], (~add_idx).sum(), n_obs, abbr_fname),
                    True)

            if assim_idx.sum() < len(assim_idx):
                mdm[~assim_idx] = self.unassim_mdm

            # Is there a minimum MDM for this category?
            min_mdm_key = '%s.obspack.%s.min.mdm'%(self.tracer,site_cat)
            if min_mdm_key in self.rcf:
                min_mdm = self.rcf.get(min_mdm_key, 'float')
                underflow_idx = mdm < min_mdm
                if underflow_idx.sum() > 0:
                    mdm[underflow_idx] = min_mdm
                    self.log_message(self.point_obs_log_file,
                        '%s Setting the MDM of %i obs from %s to %.2f ppm'%(
                            self.pre_chars['stat'], underflow_idx.sum(), abbr_fname, min_mdm),
                        True)

            # Debug
            if (mdm < 0.1).sum() > 0:
                self.log_message(
                    self.point_obs_log_file,
                    '%s %s: %i MDMs are below 0.1 ppm'%(self.pre_chars['err'], os.path.basename(file_name), (mdm < 0.1).sum()),
                    True)
            if (mdm < 1.0E-5).sum() > 0:
                self.log_message(
                    self.point_obs_log_file,
                    '%s %s: %i MDMs are almost zero'%(self.pre_chars['err'], os.path.basename(file_name), (mdm < 1.0E-5).sum()),
                    True)
            # End debug

            num_simul = (mdm > self.unassim_mdm/2.0).sum()
            num_assim = (mdm < self.unassim_mdm/2.0).sum()
            if num_simul > 0:
                self.log_message(
                    self.point_obs_log_file, '%s Simulating %i obs from .../%s'%(self.pre_chars['stat'], num_simul, abbr_fname), True)
            if num_assim > 0:
                self.log_message(
                    self.point_obs_log_file, '%s Assimilating %i obs from .../%s'%(self.pre_chars['succ'], num_assim, abbr_fname), True)

            # Read the obspack IDs
            if fid.variables['obspack_id'].dtype == str:
                obspack_ids = fid.variables['obspack_id'][:][time_idx] # stored as netcdf4 strings
            elif fid.variables['obspack_id'].dtype == 'S1':
                obspack_ids = np.array([bytes.decode(b''.join(s)) for s in fid.variables['obspack_id'][:][time_idx].data]) # obspack_id in obspack is a masked array
            else:
                raise RuntimeError('Do not know how to parse obspack_id from %s'%file_name)

            # create the sampling strategy, based on whether time averaging is needed or not
            sampling_strategy = self.sampling_strategy * np.ones(n_obs, np.int16) # default
            time_window_length = np.zeros(n_obs, np.int32) # default
            if 'time_interval' in fid.variables:
                time_int = fid.variables['time_interval'][:][time_idx]
                min_time_to_average = self.rcf.get('%s.obspack.min_time_to_avg'%self.tracer, 'int', default=3600) # any averaging interval greater than this will involve model averaging
                avg_idx = time_int > min_time_to_average
                if avg_idx.sum() > 0:
                    sampling_strategy[avg_idx] = 4
                    time_window_length[avg_idx] = time_int[avg_idx]
                    self.log_message(
                        self.point_obs_log_file, '%s %i obs in %s will require model averaging'%(
                            self.pre_chars['stat'], avg_idx.sum(), abbr_fname), True)

            ret_dict['times'] = utc_times
            ret_dict['time_decimal'] = decimal_year
            ret_dict['epoch_times'] = epoch_times
            ret_dict['value'] = ch4
            ret_dict['value_unc'] = mdm
            ret_dict['lat'] = latitude
            ret_dict['alt'] = altitude
            ret_dict['lon'] = longitude
            ret_dict['obspack_id'] = obspack_ids
            ret_dict['sampling_strategy'] = sampling_strategy
            ret_dict['time_window_length'] = time_window_length
            if use_qcflag:
                ret_dict['qcflag'] = qcflag
            else:
                ret_dict['qcflag'] = np.array(['N/A']*len(decimal_year))
            ret_dict['obs_flag'] = obs_flag

            site_found, site_id = self.LookupSiteID(filename=os.path.basename(file_name))
            if not site_found:
                site_id = self.latest_site_id
                self.latest_site_id = self.latest_site_id + 1

            ret_dict['site_id'] = site_id * np.ones(n_obs, np.int32)

            # Also, define a list of keys to read in for each station
            site_info_tocopy = {}
            map_key = self.rcf.get('%s.obspack.site.metadata'%self.tracer).split()
            for key_tuple in map_key:
                shortname,longname = key_tuple.split(',')
                site_info_tocopy[shortname] = longname # e.g., self.site_info_tocopy['lon'] = 'site_longitude'

            loc_dict = {}
            loc_dict['n_obs'] = n_obs
            loc_dict['n_assim'] = num_assim

            for shortname,longname in site_info_tocopy.items():
                try:
                    loc_dict[shortname] = getattr(fid, longname)
                except AttributeError:
                    self.log_message(
                        self.point_obs_log_file, '%s File %s does not have attribute %s'%(
                            self.pre_chars['warn'], file_name, longname), True)
            # construct the site name from site name and country
            try:
                country = getattr(fid, 'site_country')
                site_name = getattr(fid, 'site_name')
                loc_dict['name'] = '%s (%s)'%(site_name, country)
            except AttributeError:
                loc_dict['name'] = getattr(fid, 'site_name')

            # get some info from the filename
            site_code = os.path.basename(file_name).split('_')[1] # such as 'drp'
            site_cat = os.path.basename(file_name).split('_')[2]  # such as 'shipboard-flask'
            ite_lab = int(os.path.basename(file_name).split('_')[3])  # such as 6 for Environment Canada, 1 for NOAA

            # To add a line to the stationlist file, we need to assign a type to this measurement. This is largely a legacy
            # of the times when there were few measurements and they could be classified neatly into (e.g.) "flask" or FM,
            # "continuous" or CM, etc. Now, where each site gets a number instead of a letter code in the station list file,
            # this is superfluous. Still, to change it would require a change to the station output code, which I'm feeling
            # too lazy to do now. Also, it would break backward compatibility of post-processing scripts.
            if site_cat in self.static_platforms:
                stat_type = self.rcf.get('%s.obspack.%s.obs_type'%(self.tracer, site_cat)).upper()
                loc_dict['type'] = stat_type.upper()

            try:
                lab_abbr = getattr(fid, 'lab_1_abbr')
                long_code = '%s.%s'%(site_code.upper(), lab_abbr.upper())
            except AttributeError:
                long_code = site_code.upper()
            loc_dict['code'] = long_code
            loc_dict['filename'] = os.path.basename(file_name)
            loc_dict['site_category'] = site_cat

            if site_cat in self.static_platforms:
                loc_dict['altitude'] = np.average(ret_dict['alt'])
                loc_dict['alt'] = loc_dict['altitude']
                loc_dict['static'] = True
                loc_dict['latitude'] = np.average(ret_dict['lat'])
                loc_dict['lat'] = loc_dict['latitude']
                loc_dict['longitude'] = np.average(ret_dict['lon'])
                loc_dict['lon'] = loc_dict['longitude']

                # Add this site to the list of sites, if it's not there already
                if not (site_code.upper(), stat_type) in self.station_name_list:
                    loc_dict['site_num'] = site_id
                    self.station_name_list.append((site_code.upper(), stat_type))
            else:
                loc_dict['static'] = False

            if not site_found: # first time this dataset is being accessed
                self.site_id_dict[site_id] = loc_dict
            else: # dataset has been accessed before, so add to the n_obs and n_assim
                self.site_id_dict[site_id]['n_obs'] += loc_dict['n_obs']
                self.site_id_dict[site_id]['n_assim'] += loc_dict['n_assim']

            # Store the PI's name and email
            pi_found = False
            for pi_num in range(1,4):
                try:
                    pi_name = getattr(fid, 'provider_%i_name'%pi_num)
                    pi_email = getattr(fid, 'provider_%i_email'%pi_num)
                    pi_found = True
                    break
                except AttributeError:
                    pass
            if pi_found:
                pi_key = '%s (%s)'%(pi_name, pi_email)
                self.stations_by_PI[pi_key].append(site_id)

        return ret_dict

    def __call__(self, **kwargs):
        write_dict = self.ConsolidateObs(**kwargs)
        n_obs = len(write_dict['value'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()

        if n_obs == 0:
            return

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = write_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['lat'] = [('units', 'degrees north')]

        self.PointObservation[self.tracer]['lon'] = write_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['lon'] = [('units', 'degrees east')]

        self.PointObservation[self.tracer]['alt'] = write_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['alt'] = [('units', 'meters above sea level')]

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['value'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio'] = [('units', 'ppb')]

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['value_unc'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('comment', 'These data will not be assimilated')]
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('units', 'ppb')]

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in write_dict['times']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['time_decimal'] = write_dict['time_decimal'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['time_decimal'] = ('id',)

        self.PointObservation[self.tracer]['epoch_times'] = write_dict['epoch_times'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['epoch_times'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['epoch_times'] = [('units', 'seconds since 1970-01-01 00:00:00 UTC')]

        self.PointObservation[self.tracer]['sampling_strategy'] = write_dict['sampling_strategy'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = write_dict['site_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['obspack_id'] = write_dict['obspack_id']
        self.PointObservation[self.tracer]['variable_shapes']['obspack_id'] = ('id',)

        self.PointObservation[self.tracer]['qcflag'] = write_dict['qcflag']
        self.PointObservation[self.tracer]['variable_shapes']['qcflag'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['qcflag'] = [
            ('comment', 'For relevant labs, data with first or second column flagging are not assimilated'),
            ('relevant_labs', self.rcf.get('%s.respect.qcflag.labs'%self.tracer, default='')),
            ('disclaimer', 'Even for relevant labs, some datasets do not have qcflag, in which case obs_flag has been used')]

        self.PointObservation[self.tracer]['obs_flag'] = write_dict['obs_flag'].astype(np.int8)
        self.PointObservation[self.tracer]['variable_shapes']['obs_flag'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['obs_flag'] = [
            ('description', '1 => representative of large scale fluxes, 0 => locally influenced'),
            ('comment', 'This flag is only used to select data if qcflag is not used for that purpose')]

        self.PointObservation[self.tracer]['time_window_length'] = write_dict['time_window_length'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['time_window_length'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['time_window_length'] = [
            ('comment', 'This is only relevant for sampling_strategy=4'),
            ('units', 'seconds')]

        # Add the list of PIs as attributes
        for i_pi, (pi_name, pi_stations) in enumerate(self.stations_by_PI.items()):
            pi_stations = list(set(pi_stations))
            attr_name = 'ObsPack_PI_%03i'%(i_pi+1)
            attr_value = pi_name
            self.PointObservation[self.tracer]['attr_dict'][attr_name] = attr_value
            attr_name = 'ObsPack_PI_%03i_stations'%(i_pi+1)
            attr_value = ','.join(['%i'%x for x in pi_stations])
            self.PointObservation[self.tracer]['attr_dict'][attr_name] = attr_value

        # Add the number of assimilated obs as an attribute
        n_assim = np.count_nonzero(self.PointObservation[self.tracer]['mixing_ratio_error'] < self.unassim_mdm/2.0)
        self.PointObservation[self.tracer]['attr_dict']['assimilated'] = np.int32(n_assim)

class CH4_NOAA_IDS(Observations):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS, self).__init__(*args, **kwargs)
        self.tracer = 'CH4' # may be overwritten by other classes that use this class
        self.input_folder = self.rcf.get('schwietzke.ids.obs.folder')
        self.static_platforms = self.rcf.get('schwietzke.ids.static.platforms').split()

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CH4_%s'%bname
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        self.latest_site_id = 1
        self.site_id_dict = {}

    def is_c13(self):
        if self.rcf.get('my.tracer.name').lower().startswith('c13'): # tracer combination c13h4comp
            return True
        if self.tracer == 'CD13C': # C13 part of the dual tracer inversion
            return True
        return False

    def GetFileList(self):
        # Since the structure of C and C13 obs are the same, we need to decide whether to read ch4 obs or c13 obs
        if self.is_c13():
            file_list = glob.glob(os.path.join(self.input_folder, '*_ch4c13_*_*_*.nc')) # e.g., CVO_ch4c13_surface_event_MPI-BGC.nc
        else:
            file_list = glob.glob(os.path.join(self.input_folder, '*_ch4_*_*_*.nc')) # e.g., BSC_ch4_surface_event_NOAA.nc

        file_list.sort(key=lambda x: os.path.basename(x))

        return file_list

    def ParseFile(self, file_name, **kwargs):
        verbose = kwargs['verbose'] if 'verbose' in kwargs else False

        base_name = os.path.splitext(os.path.basename(file_name))[0] # e.g., BSC_ch4_surface_event_NOAA
        site_code = base_name.split('_')[0]
        species   = base_name.split('_')[1]
        platform = base_name.split('_')[2]
        timefreq = base_name.split('_')[3]
        lab = base_name.split('_')[4]

        unassim_mdm = self.rcf.get('%s.point.unassimilate.mdm'%self.tracer, 'float')
        ret_dict = {}

        # If we have already assembled CH4 obs, and want the site IDs for the C13 obs to be consistent, then we might not
        # want to create new site IDs if the C13 code does not find a matching one.
        use_prev_site_dict = kwargs['use_prev_site_dict'] if 'use_prev_site_dict' in kwargs else False
        ref_base_name = kwargs['ref_base_name'] if 'ref_base_name' in kwargs else base_name

        # Should we filter by local time?
        cats_to_filter_by_lst = self.rcf.get('timefreq.to_filter.local_time', default='').split()
        filter_by_tod = timefreq in cats_to_filter_by_lst

        # Any other restrictions to put on this file?
        restrict_dict = {}
        try:
            restrict_line = self.rcf.get('restrict.%s'%base_name)
            atoms = restrict_line.split(';')
            for atom in atoms:
                var_name,var_min,var_max = atom.split(',')
                restrict_dict[var_name.strip()] = (float(var_min), float(var_max))
        except KeyError:
            pass

        # Unicode warning sign
        warn_char = '\u274c'

        start_time_decimal = decimal_date(self.StartTime)
        end_time_decimal = decimal_date(self.EndTime)

        with my_Dataset(file_name, 'r') as fid, warnings.catch_warnings():
            # Stupid netCDF4 throws RuntimeWarnings galore even if no values are masked
            warnings.simplefilter("ignore", RuntimeWarning)

            decimal_year = fid.variables['time_decimal'][:]
            idx = np.logical_and(decimal_year >= start_time_decimal, decimal_year < end_time_decimal)

            if idx.sum() == 0:
                return ret_dict

            # For static platforms, we need the number of unique altitudes before any filtering. Otherwise, let's say during
            # a certain period only one altitude is present, then that becomes site type F1. Later, at a different period, if
            # the altitude changes, that is also called F1 because the second period does not know about the first period.
            # E.g., at MWO, most of the samples have altitude 1774 masl, but a few have 1770.58 masl.
            if platform in self.static_platforms and not use_prev_site_dict:
                unique_alts_possible = fid.variables['altitude'][:]
                if np.any(np.isnan(unique_alts_possible)):
                    nan_idx = np.isnan(unique_alts_possible)
                    unique_alts_possible = unique_alts_possible[~nan_idx]
                unique_alts_possible = np.unique(unique_alts_possible)

            # Filter out obs where one of the necessary variables (lat, lon, mix, ...) is NaN
            # 2021-02-22: Also check for infs, because some obs are masked by inf, not nan
            nan_idx = np.zeros(len(idx), bool)
            nan_idx[:] = False # nothing is NaN
            for var_name in ['latitude', 'longitude', 'altitude', 'value', 'value_unc']:
                nan_idx = np.logical_or.reduce((nan_idx, np.isnan(fid.variables[var_name][:]), np.isinf(fid.variables[var_name][:])))
            # Now nan_idx has a NaN if any one of the variables is NaN
            idx = np.logical_and(idx, ~nan_idx)

            # sometimes invalid measurements are denoted by -9999 (grr...), and sometimes they're denoted by +9999 (which I will not even attempt to filter!)
            neg_idx = fid.variables['value'][:] > -1000.0
            idx = np.logical_and(idx, neg_idx)

            # and sometimes altitudes are negative, latitudes are invalid, etc.
            neg_idx = fid.variables['altitude'][:] > 0.0
            idx = np.logical_and(idx, neg_idx)
            neg_idx = np.abs(fid.variables['latitude'][:]) <= 90.0
            idx = np.logical_and(idx, neg_idx)
            neg_idx = np.abs(fid.variables['longitude'][:]) <= 180.0
            idx = np.logical_and(idx, neg_idx)

            # Also filter out any QC flagged sample
            if 'qcflag' in fid.variables:
                if fid.variables['qcflag'].dtype == str:
                    qcflag = fid.variables['qcflag'][:]
                elif fid.variables['qcflag'].dtype == 'S1':
                    qcflag = np.array([bytes.decode(b''.join(s)) for s in fid.variables['qcflag'][:].data])
                else:
                    raise RuntimeError('Do not know how to parse qcflag from %s'%file_name)
                # qcflag = np.array([''.join(s.compressed()) for s in fid.variables['qcflag'][:]])
                qc_idx = np.array([s.startswith('..') or s.startswith('.U') for s in qcflag])
                idx = np.logical_and(idx, qc_idx)
            else:
                qcflag = np.array([''] * idx.sum())

            # For NOAA flask pairs, the pairs have not been averaged. So detect the pairs and just take the first element of each pair
            # (they're supposed to be close anyway). The variable 'event_number' used to be a masked array of strings, but now I've
            # convinced Kirk to make them integers.
            evt_num_dtype = fid.variables['event_number'].dtype
            if evt_num_dtype in [np.dtype('int16'), np.dtype('int32'), np.dtype('int64')]:
                event_num = fid.variables['event_number'][:]
            elif evt_num_dtype in [np.dtype('S1')]:
                event_num = np.array([int(''.join(s.compressed())) for s in fid.variables['event_number'][:]])
            else:
                raise ValueError('Do not know how to handle dtype %s for event_number in %s'%(evt_num_dtype, base_name))
            _, unique_list = np.unique(event_num, return_index=True)
            # unique_list contains the indices of the unique event_num, which means that any index not in unique_list is a duplicate
            unique_idx = np.zeros(len(event_num), bool)
            unique_idx[:] = False
            unique_idx[unique_list] = True
            idx = np.logical_and(idx, unique_idx)

            if idx.sum() == 0:
                return ret_dict

            # A print statement here avoids printing file names which do not have any usable data
            self.log_message(
                self.point_obs_log_file,
                'Parsing {0:5d} obs from {1:s}'.format(idx.sum(), base_name),
                verbose)

            ret_dict['times'] = np.array([datetime(*d) for d in fid.variables['time_components'][:][idx]])
            ret_dict['time_components'] = np.array([d.timetuple()[:6] for d in ret_dict['times']], np.int16)
            ret_dict['lat'] = fid.variables['latitude'][:][idx]
            ret_dict['lon'] = fid.variables['longitude'][:][idx]
            ret_dict['alt'] = fid.variables['altitude'][:][idx]
            ret_dict['mix'] = fid.variables['value'][:][idx]
            ret_dict['mix_err'] = fid.variables['value_unc'][:][idx]
            ret_dict['time_decimal'] = fid.variables['time_decimal'][:][idx]
            ret_dict['qcflag'] = qcflag[idx]
            ret_dict['event_num'] = event_num[idx]

            # For non-NOAA sites, we may need to add an offset or multiply by a scale factor
            if lab != 'NOAA':
                if species.lower() == 'ch4c13':
                    if 'ch4c13_scale_offset' in fid.ncattrs():
                        offset = getattr(fid, 'ch4c13_scale_offset')
                        ret_dict['mix'] = ret_dict['mix'] - offset
                    else:
                        self.log_message(
                            self.point_obs_log_file,
                            '{0:>5s} File {1:s} does not have a ch4c13_scale_offset, but is from a non-INSTAAR/NOAA lab'.format(
                                warn_char, os.path.basename(file_name)),
                            True)
                else:
                    if 'ch4_scale_multiplier' in fid.ncattrs():
                        offset = getattr(fid, 'ch4_scale_multiplier')
                        ret_dict['mix'] = ret_dict['mix'] * offset
                    else:
                        self.log_message(
                            self.point_obs_log_file,
                            '{0:>5s} File {1:s} does not have a ch4_scale_multiplier, but is from a non-INSTAAR/NOAA lab'.format(
                                warn_char, os.path.basename(file_name)),
                            True)

            # For each platform and time frequency, we define a set of sites and labs to assimilate. For all other sites, we simulate
            # but do not assimilate.
            key = 'include.sites.{0:s}.{1:s}.{2:s}'.format(platform, timefreq, lab)
            sites_to_accept = self.rcf.get(key, default='').split()
            if site_code not in sites_to_accept:
                ret_dict['mix_err'][:] = unassim_mdm
                self.log_message(self.point_obs_log_file, '{1:>3s} Not assimilating any obs from {0:s}'.format(base_name, warn_char), verbose)

            # If we are going to assimilate measurements from this site, a few additional checks need to be performed
            if site_code in sites_to_accept:
                # If the measurements are high frequency and the site is either a continental MBL or mountaintop site, filter
                # by local time. Instead of rejecting the obs, we will assign large uncertainties to the non-preferred times.
                if filter_by_tod:
                    mountaintop_sites = self.rcf.get('filter.hourly.mountaintop.sites').split()
                    if site_code in mountaintop_sites:
                        good_idx = self.filter_by_local_time(ret_dict['times'], ret_dict['lon'], 'night')
                    else:
                        good_idx = self.filter_by_local_time(ret_dict['times'], ret_dict['lon'], 'afternoon')
                    bad_idx = ~good_idx
                    if bad_idx.sum() > 0:
                        self.log_message(
                            self.point_obs_log_file,
                            '{4:>3s} Setting MDM of {0:d} {1:s} {2:s} measurements to {3:.1e} to account for local time'.format(
                                bad_idx.sum(), site_code, timefreq, unassim_mdm, warn_char),
                            verbose)
                        ret_dict['mix_err'][bad_idx] = unassim_mdm

                # Filter out bogus uncertainties. However, all C13 obs before 2006 have negative uncertainties, because they were not assigned
                # Therefore, for C13 obs just change negative uncertainties to 0.1 per mil, and for CH4 obs set them to unassim_mdm.
                bogus_unc = (ret_dict['mix_err'] <= 0.0).sum()
                if bogus_unc > 0:
                    if species.lower() == 'ch4c13':
                        try:
                            default_unc = self.rcf.get('point.ch4c13.default.unc.%s'%lab, 'float') # allows different labs to have different default uncertainties
                        except KeyError:
                            default_unc = self.rcf.get('point.ch4c13.default.unc', 'float')
                        self.log_message(
                            self.point_obs_log_file,
                            '{3:>3s} {0:s} has {1:d} obs with negative uncertainties, setting to {2:.3f}'.format(
                                base_name, bogus_unc, default_unc, warn_char),
                            verbose)
                        ret_dict['mix_err'] = np.where(ret_dict['mix_err'] > 0.0, ret_dict['mix_err'], default_unc)
                    else:
                        self.log_message(
                            self.point_obs_log_file,
                            '{3:>3s} {0:s} has {1:d} obs with negative uncertainties, setting to {2:.1e}'.format(
                                base_name, bogus_unc, unassim_mdm, warn_char),
                            verbose)
                        ret_dict['mix_err'] = np.where(ret_dict['mix_err'] > 0.0, ret_dict['mix_err'], unassim_mdm)

                # For non-NOAA labs, there is a scale offset between them and INSTAAR (fixed above), and an uncertainty in that scale offset.
                # We need to add that uncertainty in quadrature to the analytical or default uncertainty.
                if lab != 'NOAA' and species.lower() == 'ch4c13':
                    analytical_unc = ret_dict['mix_err']
                    try:
                        offset_unc = self.rcf.get('c13.scale_offset.uncertainty.%s'%lab, 'float')
                    except KeyError:
                        print('Offset uncertainty for lab {0:s} not specified, needed to process {1:s}'.format(lab, os.path.basename(file_name)))
                        raise
                    ret_dict['mix_err'] = np.sqrt(analytical_unc**2 + offset_unc**2)

                # If there is a restriction based on other variables in the file, impose it
                if len(restrict_dict.keys()) > 0:
                    restrict_idx = np.ones(len(ret_dict['mix_err']), bool)
                    restrict_idx[:] = True
                    for vname, (vmin, vmax) in restrict_dict.items():
                        v_value = fid.variables[vname][:][idx]
                        restrict_idx = np.logical_and(restrict_idx, np.logical_and(v_value > vmin, v_value < vmax))
                    if not np.all(restrict_idx):
                        bad_idx = ~restrict_idx
                        ret_dict['mix_err'][bad_idx] = unassim_mdm
                        self.log_message(
                            self.point_obs_log_file,
                            "{2:>3s} Not assimilating {0:d} obs from {1:s}.nc due to additional restrictions from key restrict.{1:s}".format(
                                bad_idx.sum(), base_name, warn_char),
                            verbose)

            ret_dict['station_id'] = -np.ones(len(ret_dict['lat']), np.int32)

            # We need to look up or create a new site id. Each file can be associated with multiple site ids, one for each unique sampling height.
            mobile_sites_masquerading_as_static = self.rcf.get('haraami.mobile.sites', default='').split()
            if (platform in self.static_platforms) and (site_code not in mobile_sites_masquerading_as_static):
                unique_alts = np.unique(ret_dict['alt']) # the unique altitudes for this file and period
                for ht in unique_alts:
                    site_found, site_id = self.LookupSiteID(filename=ref_base_name, alt=ht)
                    if not site_found:
                        if use_prev_site_dict:
                            raise RuntimeError('No site code found for species %s, file %s, altitude %s'%(species, ref_base_name, ht))
                        else:
                            site_id = self.latest_site_id
                            self.latest_site_id = self.latest_site_id + 1

                    # If we are using a previously defined site dictionary, we need the unique sampling altitudes
                    # that have already been calculated
                    if use_prev_site_dict:
                        unique_alts_possible = self.site_id_dict[site_id]['unique_alts']

                    ht_idx = ret_dict['alt'] == ht
                    site_lat = ret_dict['lat'][ht_idx].mean()
                    site_lon = ret_dict['lon'][ht_idx].mean()
                    site_alt = ht

                    if ht in unique_alts_possible:
                        iht = np.argmin(np.abs(ht-unique_alts_possible))
                    else:
                        raise RuntimeError('Height %.1f not found in previously constructed list of heights for %s'%(ht, site_code))

                    if timefreq in ['event']:
                        site_type = 'F%1i'%(iht+1)
                    elif timefreq in ['hourly', 'highfreq']:
                        site_type = 'T%1i'%(iht+1)
                    else:
                        site_type = 'L%1i'%(iht+1)

                    # Sometimes the same site will have samples from multiple agencies, e.g., CSIRO and NOAA at CGO.
                    # They should get different site codes, because otherwise there is a duplicate id/type combination in the station list file.
                    if not site_found:
                        self.site_id_dict[site_id] = {
                            'code': '%s.%s'%(site_code, lab), 'type': site_type, 'lab': lab, 'filename': base_name,
                            'static': True, 'lat': site_lat, 'lon': site_lon, 'alt': site_alt,
                            'name': '%s (%s, %s) level %i'%(fid.site_name, fid.lab_abbr, fid.site_country, iht+1),
                            'unique_alts': unique_alts_possible, 'n_obs': idx.sum(),
                            }
                    else:
                        self.site_id_dict[site_id]['n_obs'] += idx.sum()

                    ret_dict['station_id'][ht_idx] = site_id

            else:
                site_found, site_id = self.LookupSiteID(filename=ref_base_name)
                if not site_found:
                    if use_prev_site_dict:
                        raise RuntimeError('No site code found for species %s, file %s'%(species, ref_base_name))
                    else:
                        site_id = self.latest_site_id
                        self.latest_site_id = self.latest_site_id + 1

                if not site_found:
                    self.site_id_dict[site_id] = {
                        'code': '%s.%s'%(site_code, lab), 'lab': lab, 'filename': base_name, 'static': False,
                        'name': '%s (%s)'%(fid.site_name, fid.lab_abbr), 'type': 'mobile',
                        }
                ret_dict['station_id'][:] = site_id

        return ret_dict

    def AssembleObservations(self, **kwargs):
        new_site_dict = kwargs['new_site_dict'] if 'new_site_dict' in kwargs else True

        if not new_site_dict:
            self.site_id_dict = self.Load_prev_site_ids()
            if len(self.site_id_dict.keys()) == 0: # must be that previous periods had no observations
                self.latest_site_id = 1
            else:
                self.latest_site_id = max(self.site_id_dict.keys()) + 1

        file_list = self.GetFileList()
        ret_dict = defaultdict(list)
        for fname in file_list:
            data = self.ParseFile(fname, **kwargs)
            for k,v in data.items():
                ret_dict[k].extend(v)

        sort_order = np.argsort(ret_dict['times'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        n_obs = len(ret_dict['mix'])
        ret_dict['samp_strat'] = self.rcf.get('point.%s.sampling.strategy'%self.tracer, 'int') * np.ones(n_obs, np.int8)
        ret_dict['id'] = np.arange(1, n_obs+1, dtype=np.int32)

        self.writeSiteIDFile(self.site_id_save_file, self.site_id_dict)

        self.writeStationFile()

        return ret_dict

    def __call__(self, **kwargs):
        data = self.AssembleObservations(**kwargs)

        self.PointObservation[self.tracer]['dimensions'] = {'id': len(data['lat'])}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        if len(data['lat']) == 0:
            return

        self.PointObservation[self.tracer]['id'] = data['id']
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = data['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = data['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = data['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['time_decimal'] = data['time_decimal'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['time_decimal'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = data['mix'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio'] = [('unit', 'ppb')]

        self.PointObservation[self.tracer]['mixing_ratio_error'] = data['mix_err'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('unit', 'ppb')]

        self.PointObservation[self.tracer]['date_components'] = data['time_components']
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = data['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['event_number'] = data['event_num'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['event_number'] = ('id',)

        self.PointObservation[self.tracer]['qcflag'] = np.array(data['qcflag'])
        self.PointObservation[self.tracer]['variable_shapes']['qcflag'] = ('id',)

        #self.PointObservation[self.tracer]['intake_height'] = data['intake_ht'].astype(np.int32)
        #self.PointObservation[self.tracer]['variable_shapes']['intake_height'] = ('id',)
        #self.PointObservation[self.tracer]['variable_attrs']['intake_height'] = [('unit', 'meters above ground level')]

        self.PointObservation[self.tracer]['station_id'] = data['station_id']
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

class FOCAL(Observations):

    def __init__(self, *args, **kwargs):
        super(FOCAL, self).__init__(*args, **kwargs)

    def read_daily_file(self, cur_date):
        # for daily files produced by Bremen's FOCAL algorithm
        return_dict = {}
        file_name = cur_date.strftime(self.input_file_pattern)
        if not os.path.exists(file_name):
            return return_dict



class TROPOMI(Observations):

    def __init__(self, *args, **kwargs):
        super(TROPOMI, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'
        self.split_period = self.rcf.get('output.satellite.split.period')
        self.sampling_strategy = self.rcf.get('satellite.TROPOMI.CH4.sampling.strategy', 'int')
        self.assimilate = self.rcf.get('TROPOMI.CH4.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CH4.satellite.unassimilate.mdm', 'float')
        self.inflate_errors = self.rcf.get('CH4.TROPOMI.error.inflate', 'bool', default=False)
        if self.inflate_errors:
            self.err_bin_time = self.rcf.get('CH4.TROPOMI.error.binning.time', 'float') # seconds
            self.err_bin_length = self.rcf.get('CH4.TROPOMI.error.binning.length', 'float') # km
            self.err_floor = self.rcf.get('CH4.TROPOMI.err_inflate.floor', 'float', default=0.0)
        self.instrument = self.rcf.get('CH4.TROPOMI.instrument.group', 'int')
        self.input_file_pattern = self.rcf.get('CH4.TROPOMI.daily.file_pattern')

class TROPOMI_Bremen(TROPOMI):

    def __init__(self, *args, **kwargs):
        super(TROPOMI_Bremen, self).__init__(*args, **kwargs)

    def read_daily_file(self, cur_date):
        # for daily files from Bremen's WFMD
        return_dict = {}
        file_name = cur_date.strftime(self.input_file_pattern)
        if not os.path.exists(file_name):
            return return_dict

        # get variables to restrict, such as sensor_zenith_angle, or land_fraction
        restrict_vars = self.rcf.get('TROPOMI.CH4.restrict_by.variables', default='').split()
        restrict_dict = {}
        for var_name in restrict_vars:
            min_val = self.rcf.get('TROPOMI.CH4.restrict.%s.min'%var_name, 'float')
            max_val = self.rcf.get('TROPOMI.CH4.restrict.%s.max'%var_name, 'float')
            restrict_dict[var_name] = (min_val, max_val)

        # now read the file
        with my_Dataset(file_name, 'r') as fid:
            all_times = [datetime(1970,1,1)+timedelta(seconds=s) for s in fid.variables['time'][:]]
            valid_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times]) # filter by soundings within this period

            # filter by QC flag
            qc_flag = fid.variables['xch4_quality_flag'][:]
            valid_idx = np.logical_and(valid_idx, qc_flag == 0)

            # restrict by other variables if needed
            for var_name, (var_min, var_max) in restrict_dict.items():
                var_value = fid.variables[var_name][:]
                var_idx = np.logical_and(var_value > var_min, var_value < var_max)
                valid_idx = np.logical_and(valid_idx, var_idx)

            # return if nothing to be read
            if valid_idx.sum() == 0:
                return return_dict

            # now read in everything needed for simulation/assimilation
            return_dict['var_names'] = []
            return_dict['var_attrs'] = {}

            return_dict['times'] = np.array(all_times)[valid_idx]
            return_dict['var_names'].append('times')

            vars_to_read = [
                'latitude', 'longitude', 'sensor_zenith_angle', 'solar_zenith_angle', 'apparent_albedo',
                'ch4_profile_apriori', 'xch4_averaging_kernel', 'pressure_levels', 'pressure_weight',
                'ground_pixel', 'land_fraction']
            # to keep the Xgas and Xgas_err variable names flexible across instruments, read them in
            vars_to_read.append(self.rcf.get('satellite.CH4.TROPOMI.xgas_var')) # for Brad's files, methane_mixing_ratio_bias_corrected
            vars_to_read.append(self.rcf.get('satellite.CH4.TROPOMI.xgas_error_var')) # for Brad's files, methane_mixing_ratio_precision

            for var_name in vars_to_read:
                return_dict[var_name] = fid.variables[var_name][:][valid_idx]
                return_dict['var_names'].append(var_name)
                return_dict['var_attrs'][var_name] = {}
                for attr_name in fid.variables[var_name].ncattrs():
                    if not attr_name.startswith('_'):
                        return_dict['var_attrs'][var_name][attr_name] = getattr(fid.variables[var_name], attr_name)

        return return_dict

    def read_period(self, ymd_tuple):
        # ymd_tuple can either be (year, month) or (year, month, day)
        if len(ymd_tuple) == 2:
            year, month = ymd_tuple
            num_days = calendar.monthrange(year, month)[1]
            month_dates = [datetime(year, month, d+1) for d in range(num_days)]
            possible_days = [d for d in month_dates if d >= self.StartDate and d < self.EndDate]
            ymd_string = '%s %4i'%(calendar.month_abbr[ymd_tuple[1]], ymd_tuple[0]) # used later for printing
        elif len(ymd_tuple) == 3:
            year, month, day = ymd_tuple
            possible_days = [datetime(year, month, day)]
            ymd_string = datetime(*ymd_tuple).strftime('%Y-%m-%d')
        else:
            raise RuntimeError('ymd_tuple must be length 2 or 3')

        return_dict = defaultdict(list)
        attr_dict = {}

        with Timer() as t_read:
            for d in possible_days:
                new_dict = self.read_daily_file(d)
                if not new_dict:
                    continue

                var_names = new_dict['var_names']
                for var_name in var_names:
                    return_dict[var_name].extend(new_dict[var_name])
                attr_dict = new_dict['var_attrs']

            if return_dict:
                sort_order = np.argsort(return_dict['times'])
                for k,v in return_dict.items():
                    return_dict[k] = np.array(v)[sort_order]

                # get rid of NaNs or Infs
                nobs = len(return_dict['times'])
                invalid_idx = np.zeros(nobs, bool)
                invalid_idx[:] = False
                for k,v in return_dict.items():
                    if k == 'times':
                        continue
                    if v.ndim == 1:
                        invalid_idx = np.logical_or.reduce((invalid_idx, np.isnan(v), np.isinf(v)))
                    else:
                        nx = v.shape[0]
                        for i in range(nx):
                            invalid_idx[i] = invalid_idx[i] or np.any(np.isnan(v[i])) or np.any(np.isinf(v[i]))

                if np.any(invalid_idx):
                    self.log_message(self.sat_obs_log_file, 'WARNING :: %i invalid value(s) in %s'%(invalid_idx.sum(), repr(ymd_tuple)), True)
                    for k, v in return_dict.items():
                        return_dict[k] = v[~invalid_idx]

                n_obs = len(return_dict['times'])

            else:
                n_obs = 0

            # do we want to inflate L2 errors?
            if self.inflate_errors and n_obs > 0:
                # which algorithm to use to inflate errors?
                err_algo = self.rcf.get('CH4.TROPOMI.err_inflate.choice', default='b')
                sample_seconds = np.array([(t-return_dict['times'][0]).total_seconds() for t in return_dict['times']], np.float64)
                # convert lats and lons to a nx2 array
                locations = np.zeros((n_obs,2), return_dict['latitude'].dtype)
                locations[:,0] = return_dict['latitude']
                locations[:,1] = return_dict['longitude']

                # store the original errors
                orig_err = np.zeros(n_obs, np.float64)
                xgas_error_var = self.rcf.get('satellite.CH4.TROPOMI.xgas_error_var')
                orig_err[:] = return_dict[xgas_error_var]

                xch4_err, num_err_samples = sat_utils.errorInflation(
                    sample_seconds, orig_err, locations, self.err_bin_time, self.err_bin_length, err_algo, self.err_floor)

                return_dict[xgas_error_var] = xch4_err
                attr_dict[xgas_error_var]['inflation_comment'] = 'these errors have been inflated'

                return_dict['original_errors'] = orig_err
                attr_dict['original_errors'] = {'description': 'original precision of XCH4 retrievals before inflation'}

            print_string = 'Read %i obs for %s in %s'%(n_obs, ymd_string, t_read.elapsed_str())
        self.log_message(self.sat_obs_log_file, print_string, True)

        return return_dict, attr_dict

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, attr_dict = self.read_period(ymd_tuple)

        n_obs = len(data_dict['times'])
        # maintain a dictionary of dimensions to write and variable shapes
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs == 0:
            return

        self.SatObservation[self.tracer]['dimensions']['instruments'] = 1

        written_vars = []

        self.SatObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer]['file_attrs'] = {}

        self.SatObservation[self.tracer]['file_attrs']['creation_time'] = datetime.now().strftime("%c")

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        for var_name in ['latitude', 'longitude']:
            self.SatObservation[self.tracer][var_name] = data_dict[var_name]
            self.SatObservation[self.tracer]['variable_shapes'][var_name] = ('n_obs',)
            self.SatObservation[self.tracer]['variable_attrs'][var_name] = [(n,v) for n,v in attr_dict[var_name].items()]
            written_vars.append(var_name)

        self.SatObservation[self.tracer]['sampling_strategy'] = self.sampling_strategy * np.ones(n_obs, np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['sampling_strategy'] = [('comment', '3 => symmetric sampling')]
        written_vars.append('sampling_strategy')

        self.SatObservation[self.tracer]['instrument'] = self.instrument * np.ones(n_obs, np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument'] = [('comment', 'instrument i corresponds to variables in group instrument_i')]
        written_vars.append('instrument')

        self.SatObservation[self.tracer]['instrument_nums'] = np.array([self.instrument], np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument_nums'] = ('instruments',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument_nums'] = [('comment', 'unique instrument numbers')]

        # The following variables are instrument-specific, and not really needed for the fortran code
        instr_grp = 'instrument_%02i'%self.instrument

        self.SatObservation[self.tracer][instr_grp] = {}
        self.SatObservation[self.tracer][instr_grp]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'TROPOMI'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lay = data_dict['pressure_weight'].shape[1]
        n_lev = data_dict['pressure_levels'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        for var_name, var_data in data_dict.items():
            if var_name in written_vars:
                continue

            self.SatObservation[self.tracer][instr_grp][var_name] = var_data
            if var_data.ndim == 1:
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr',)
            elif var_data.shape[1] == n_lay:
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr','n_lay')
            elif var_data.shape[1] == n_lev:
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr','n_lev')
            else:
                raise RuntimeError('Unable to determine dimensions of %s'%var_name)

            if var_name in attr_dict:
                self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name] = [(n,v) for n,v in attr_dict[var_name].items()]
            written_vars.append(var_name)

class TROPOMI_GSFC(TROPOMI):

    def __init__(self, *args, **kwargs):
        super(TROPOMI_GSFC, self).__init__(*args, **kwargs)

    def read_daily_file(self, cur_date):
        # for daily files created by Brad
        return_dict = {}
        file_name = cur_date.strftime(self.input_file_pattern)
        if not os.path.exists(file_name):
            return return_dict

        # get the values for qa_flag and potential surface types to exclude
        qa_thresh = self.rcf.get('TROPOMI.CH4.qa_value.min', 'float')
        surfs_excluded = self.rcf.get('TROPOMI.CH4.surfaces.excluded', default='').split()
        # get other variables to restrict, such as latitude, longitude, etc.
        restrict_vars = self.rcf.get('TROPOMI.CH4.restrict_by.variables', default='').split()
        restrict_dict = {}
        for var_name in restrict_vars:
            min_val = self.rcf.get('TROPOMI.CH4.restrict.%s.min'%var_name, 'float')
            max_val = self.rcf.get('TROPOMI.CH4.restrict.%s.max'%var_name, 'float')
            restrict_dict[var_name] = (min_val, max_val)

        # now read the file
        with my_Dataset(file_name, 'r') as fid:
            all_times = [datetime(*d) for d in fid.variables['date'][:]] # datetime can handle milliseconds, so let it
            valid_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times]) # filter by soundings within this period

            # filter by QA threshold
            qa_value = fid.variables['qa_value'][:]
            valid_idx = np.logical_and(valid_idx, qa_value >= qa_thresh)

            # filter by surface type if needed
            sc_names = getattr(fid.variables['surface_classification'], 'flag_meanings').split() # land water some_water coast ...
            sc_flags = getattr(fid.variables['surface_classification'], 'flag_values') # 0 1 2 3 ...
            sc_masks = getattr(fid.variables['surface_classification'], 'flag_masks') # 3 3 3 3 4 249 ...
            tropomi_surface_classification = fid.variables['surface_classification'][:]
            if len(surfs_excluded) > 0:
                for surf_name in surfs_excluded:
                    surf_idx = sc_names.index(surf_name)
                    surf_mask = sc_masks[surf_idx]
                    not_surf = np.bitwise_and(tropomi_surface_classification, surf_mask) != sc_flags[surf_idx]
                    valid_idx = np.logical_and(valid_idx, not_surf)

            # restrict by other variables if needed
            for var_name, (var_min, var_max) in restrict_dict.items():
                var_value = fid.variables[var_name][:]
                var_idx = np.logical_and(var_value > var_min, var_value < var_max)
                valid_idx = np.logical_and(valid_idx, var_idx)

            # return if nothing to be read
            if valid_idx.sum() == 0:
                return return_dict

            # now read in everything needed for simulation/assimilation
            return_dict['var_names'] = []
            return_dict['var_attrs'] = {}

            return_dict['times'] = np.array(all_times)[valid_idx]
            return_dict['var_names'].append('times')

            # create an index for denoting land/water/mixed soundings, which may be useful later
            surface_class = -np.ones(valid_idx.sum(), dtype=np.int8)
            surf_descrip_string = ['-1 = all others']
            for surf_num, surf_type in enumerate(['land', 'water', 'some_water', 'coast']):
                surf_idx = sc_names.index(surf_type)
                surf_mask = sc_masks[surf_idx]
                this_surf = np.bitwise_and(tropomi_surface_classification[valid_idx], surf_mask) == sc_flags[surf_idx]
                surface_class[this_surf] = surf_num
                surf_descrip_string.append('%i = %s'%(surf_num,surf_type))
            surf_descrip_string = ', '.join(surf_descrip_string)
            return_dict['surface_type'] = surface_class
            return_dict['var_names'].append('surface_type')
            return_dict['var_attrs']['surface_type'] = {'description': surf_descrip_string}

            vars_to_read = [
                'latitude', 'longitude', 'sounding_id', 'solar_zenith_angle',
                'methane_profile_apriori', 'column_averaging_kernel', 'dry_air_subcolumns', 'surface_pressure',
                'processing_quality_flags', 'qa_value']
            # to keep the Xgas and Xgas_err variable names flexible across instruments, read them in
            vars_to_read.append(self.rcf.get('satellite.CH4.TROPOMI.xgas_var')) # for Brad's files, methane_mixing_ratio_bias_corrected
            vars_to_read.append(self.rcf.get('satellite.CH4.TROPOMI.xgas_error_var')) # for Brad's files, methane_mixing_ratio_precision

            for var_name in vars_to_read:
                return_dict[var_name] = fid.variables[var_name][:][valid_idx]
                return_dict['var_names'].append(var_name)
                return_dict['var_attrs'][var_name] = {}
                for attr_name in fid.variables[var_name].ncattrs():
                    if not attr_name.startswith('_'):
                        return_dict['var_attrs'][var_name][attr_name] = getattr(fid.variables[var_name], attr_name)

        return return_dict

    def read_period(self, ymd_tuple):
        # ymd_tuple can either be (year, month) or (year, month, day)
        if len(ymd_tuple) == 2:
            year, month = ymd_tuple
            num_days = calendar.monthrange(year, month)[1]
            month_dates = [datetime(year, month, d+1) for d in range(num_days)]
            possible_days = [d for d in month_dates if d >= self.StartDate and d < self.EndDate]
            ymd_string = '%s %4i'%(calendar.month_abbr[ymd_tuple[1]], ymd_tuple[0]) # used later for printing
        elif len(ymd_tuple) == 3:
            year, month, day = ymd_tuple
            possible_days = [datetime(year, month, day)]
            ymd_string = datetime(*ymd_tuple).strftime('%Y-%m-%d')
        else:
            raise RuntimeError('ymd_tuple must be length 2 or 3')

        return_dict = defaultdict(list)
        attr_dict = {}

        with Timer('reading obs for %s'%ymd_string) as t_read:
            for d in possible_days:
                new_dict = self.read_daily_file(d)
                if not new_dict:
                    continue

                var_names = new_dict['var_names']
                for var_name in var_names:
                    return_dict[var_name].extend(new_dict[var_name])
                attr_dict = new_dict['var_attrs']

            if return_dict:
                sort_order = np.argsort(return_dict['times'])
                for k,v in return_dict.items():
                    return_dict[k] = np.array(v)[sort_order]

                # get rid of NaNs or Infs
                nobs = len(return_dict['times'])
                invalid_idx = np.zeros(nobs, bool)
                invalid_idx[:] = False
                for k,v in return_dict.items():
                    if k == 'times':
                        continue
                    if v.ndim == 1:
                        invalid_idx = np.logical_or.reduce((invalid_idx, np.isnan(v), np.isinf(v)))
                    else:
                        nx = v.shape[0]
                        for i in range(nx):
                            invalid_idx[i] = invalid_idx[i] or np.any(np.isnan(v[i])) or np.any(np.isinf(v[i]))

                if np.any(invalid_idx):
                    self.log_message(self.sat_obs_log_file, 'WARNING :: %i invalid value(s) in %s'%(invalid_idx.sum(), repr(ymd_tuple)), True)
                    for k, v in return_dict.items():
                        return_dict[k] = v[~invalid_idx]

                n_obs = len(return_dict['times'])

            else:
                n_obs = 0

            # do we want to inflate L2 errors?
            if self.inflate_errors and n_obs > 0:
                # which algorithm to use to inflate errors?
                err_algo = self.rcf.get('CH4.TROPOMI.err_inflate.choice', default='b')
                sample_seconds = np.array([(t-return_dict['times'][0]).total_seconds() for t in return_dict['times']], np.float64)
                # convert lats and lons to a nx2 array
                locations = np.zeros((n_obs,2), return_dict['latitude'].dtype)
                locations[:,0] = return_dict['latitude']
                locations[:,1] = return_dict['longitude']

                num_err_samples = np.zeros(n_obs, np.int32)
                # initialise with the original errors
                xgas_error_var = self.rcf.get('satellite.CH4.TROPOMI.xgas_error_var')
                xch4_err = np.zeros(n_obs, np.float64)
                xch4_err[:] = return_dict[xgas_error_var]
                # store the original errors
                orig_err = np.zeros(n_obs, np.float64)
                orig_err[:] = return_dict[xgas_error_var]

                # have to do this by surface type
                unique_surfaces = np.unique(return_dict['surface_type'])
                # need to know the surface names
                surf_descrip = attr_dict['surface_type']['description'].split(',')
                surf_name_dict = {}
                for atom in surf_descrip:
                    k,v = atom.split('=')
                    surf_name_dict[int(k)] = v.strip()

                for surf in unique_surfaces:
                    surf_idx = return_dict['surface_type'] == surf
                    surf_name = surf_name_dict[surf]
                    # what are the time and length scales for this surface?
                    err_bin_length = self.rcf.get('TROPOMI.CH4.error.%s.binning.length'%surf_name, 'float', default=self.err_bin_length)
                    err_bin_time = self.rcf.get('TROPOMI.CH4.error.%s.binning.time'%surf_name, 'float', default=self.err_bin_time)
                    err_floor = self.rcf.get('TROPOMI.CH4.err_inflate.%s.floor'%surf_name, 'float', default=self.err_floor)

                    this_locs = locations[surf_idx]
                    this_errs = orig_err[surf_idx]
                    this_secs = sample_seconds[surf_idx]
                    new_errs, num_samples = sat_utils.errorInflation(this_secs, this_errs, this_locs, err_bin_time, err_bin_length, err_algo, err_floor)

                    xch4_err[surf_idx] = new_errs
                    num_err_samples[surf_idx] = num_samples

                return_dict[xgas_error_var] = xch4_err
                attr_dict[xgas_error_var]['inflation_comment'] = 'these errors have been inflated'

                return_dict['original_errors'] = orig_err
                attr_dict['original_errors'] = {'description': 'original precision of XCH4 retrievals before inflation'}

            print_string = 'Read %i obs for %s in %s'%(n_obs, ymd_string, t_read.elapsed_str())
        self.log_message(self.sat_obs_log_file, print_string, True)

        return return_dict, attr_dict

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, attr_dict = self.read_period(ymd_tuple)

        n_obs = len(data_dict['times'])
        # maintain a dictionary of dimensions to write and variable shapes
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs == 0:
            return

        self.SatObservation[self.tracer]['dimensions']['instruments'] = 1

        written_vars = []

        self.SatObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer]['file_attrs'] = {}

        self.SatObservation[self.tracer]['file_attrs']['creation_time'] = datetime.now().strftime("%c")

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        for var_name in ['latitude', 'longitude']:
            self.SatObservation[self.tracer][var_name] = data_dict[var_name]
            self.SatObservation[self.tracer]['variable_shapes'][var_name] = ('n_obs',)
            self.SatObservation[self.tracer]['variable_attrs'][var_name] = [(n,v) for n,v in attr_dict[var_name].items()]
            written_vars.append(var_name)

        self.SatObservation[self.tracer]['sampling_strategy'] = self.sampling_strategy * np.ones(n_obs, np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['sampling_strategy'] = [('comment', '3 => symmetric sampling')]
        written_vars.append('sampling_strategy')

        self.SatObservation[self.tracer]['instrument'] = self.instrument * np.ones(n_obs, np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument'] = [('comment', 'instrument i corresponds to variables in group instrument_i')]
        written_vars.append('instrument')

        self.SatObservation[self.tracer]['instrument_nums'] = np.array([self.instrument], np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument_nums'] = ('instruments',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument_nums'] = [('comment', 'unique instrument numbers')]

        # The following variables are instrument-specific, and not really needed for the fortran code
        instr_grp = 'instrument_%02i'%self.instrument

        self.SatObservation[self.tracer][instr_grp] = {}
        self.SatObservation[self.tracer][instr_grp]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'TROPOMI'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lay = data_dict['dry_air_subcolumns'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        for var_name, var_data in data_dict.items():
            if var_name in written_vars:
                continue

            self.SatObservation[self.tracer][instr_grp][var_name] = var_data
            if var_data.ndim == 1:
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr',)
            else:
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr','n_lay')
            if var_name in attr_dict:
                self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name] = [(n,v) for n,v in attr_dict[var_name].items()]
            written_vars.append(var_name)
