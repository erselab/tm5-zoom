#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os, glob
sys.dont_write_bytecode = True

import warnings
warnings.simplefilter('always', UserWarning)

import numpy as np
from collections import defaultdict, OrderedDict
from datetime import datetime, timedelta

from Observations_CH4 import CH4_NOAA_IDS
from Observations_base import Observations
from Observations_CH4 import TROPOMI_GSFC, TROPOMI_Bremen, ObsPack

from helper_functions import my_Dataset, decimal_date, decimal_date_to_datetime

class NoSatObs_d13C(Observations):

    def __init__(self, *args, **kwargs):
        super(NoSatObs_d13C, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'

    def __call__(self):
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': 0}

class CH4_tot(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_tot, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'
        # define the site id file
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        self.latest_site_id = 1
        self.site_id_dict = {}

class ObsPack_ch4c13(Observations):

    def __init__(self, *args, **kwargs):
        super(ObsPack_ch4c13, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'
        self.r_std = self.rcf.get('r_std.c13h4.to.c12h4', 'float')

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%('CH4', bname) # use the same site ID file as CH4
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        obspack_versions = self.rcf.get('%s.obspack.versions'%self.tracer).split()
        obspack_root = self.rcf.get('%s.obspack.root'%self.tracer)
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

        self.latest_site_id = 1
        self.site_id_dict = {}

        # For ObsPack, keep track of which PI contributed data for which station
        self.stations_by_PI = defaultdict(list)

    def ConsolidateObs(self, **kwargs):
        if not os.path.exists(self.site_id_save_file):
            raise RuntimeError('Must process CH4 obs first, otherwise the site ID file will not exist')
        self.site_id_dict = self.Load_prev_site_ids() # we have to use the same dictionary for CH4 and d13CH4

        obspack_files_by_release = {}
        selection_criteria = {}
        for obspack_ver, obspack_dir in self.obspack_dirs.items():
            new_files = glob.glob(os.path.join(obspack_dir, 'ch4c13_*.nc'))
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
        obs_from_file = OrderedDict()
        write_dict = defaultdict(list)

        for obspack_ver, file_list in obspack_files_by_release.items():
            for file_name in file_list:
                obs_from_file[file_name] = (0, 0, 0) # (total obs, obs assimilated, site id)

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

                obs_from_file[file_name] = (len(ret_dict['value']), (ret_dict['value_unc'] < self.unassim_mdm/2.0).sum(), ret_dict['site_id'][0])

        # now write out the dictionary of site codes, etc.
        self.writeSiteIDFile(self.site_id_save_file, self.site_id_dict)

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

            value_unc_varname = 'value_unc' if lab_code == '7' else 'total_measurement_uncertainty' # INSTAAR vs non-INSTAAR
            if value_unc_varname not in fid.variables:
                value_unc_varname = None

            # Catch NaNs in some variables that absolutely should not have NaNs
            vars_without_invalids = ['value', 'latitude', 'longitude', 'altitude']
            if value_unc_varname is not None:
                vars_without_invalids.append(value_unc_varname)
            for var_name in vars_without_invalids:
                x_ = fid.variables[var_name][:]
                if isinstance(x_, np.ma.MaskedArray):
                    nan_idx = ~np.isfinite(x_.data)
                else:
                    nan_idx = ~np.isfinite(x_)
                if nan_idx.sum() > 0:
                    self.log_message(
                        self.point_obs_log_file, '%s File %s has NaN or Inf in some critical variable'%(self.pre_chars['warn'], abbr_fname), True)
                    time_idx = np.logical_and(time_idx, ~nan_idx)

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

            # Read the obspack IDs here because we want to print them out for those d13C obs that can't be matched to a CH4 obs
            if fid.variables['obspack_id'].dtype == str:
                obspack_ids = fid.variables['obspack_id'][:][time_idx] # stored as netcdf4 strings
            elif fid.variables['obspack_id'].dtype == 'S1':
                obspack_ids = np.array([bytes.decode(b''.join(s)) for s in fid.variables['obspack_id'][:][time_idx].data]) # obspack_id in obspack is a masked array
            else:
                raise RuntimeError('Do not know how to parse obspack_id from %s'%file_name)

            # Read the d13C-CH4 value
            d13c = fid.variables['value'][:][time_idx] # per mille

            # And the uncertainty
            if value_unc_varname is not None:
                d13c_err = fid.variables[value_unc_varname][:][time_idx] # per mille
                if isinstance(d13c_err, np.ma.MaskedArray):
                    if d13c_err.mask.sum() > 0:
                        self.log_message(
                            self.point_obs_log_file,
                            '%s Filling %i masked %s in %s'%(self.pre_chars['warn'], d13c_err.mask.sum(), value_unc_varname, abbr_fname),
                            True)
                    d13c_err = d13c_err.filled(self.unassim_mdm)

            else:
                if 'nominal_err' in select_dict:
                    d13c_err = select_dict['nominal_err'] * np.ones(n_obs, np.float64)
                    self.log_message(
                        self.point_obs_log_file,
                        '%s Assigning obs error of %.2f per mille to %s'%(self.pre_chars['stat'], select_dict['nominal_err'], abbr_fname), True)
                else:
                    d13c_err = self.unassim_mdm * np.ones(n_obs, np.float64)
                    # print a warning if we were supposed to assimilate any data from this dataset
                    if select_dict['assim_day'] or select_dict['assim_night']:
                        self.log_message(
                            self.point_obs_log_file,
                            '%s no way to assign uncertainty for %s, not assimilating any data'%(self.pre_chars['err'], abbr_fname), True)

            # Now get the corresponding CH4 obs
            try:
                site_id = self.find_matching_ch4_siteid(file_name)
            except RuntimeError:
                self.log_message(self.point_obs_log_file,
                '%s Could not determine CH4 site ID corresponding to %s'%(self.pre_chars['err'], os.path.basename(file_name)), True)
                return ret_dict
            ch4_data_indices = self.get_matching_ch4_data(site_id, latitude, longitude, altitude, epoch_times,
                site_cat=site_cat, obspack_ids=obspack_ids, c13_file=file_name) # keyword arguments

            if np.all(ch4_data_indices < 0): # no c13 obs were matched
                self.log_message(self.point_obs_log_file,
                    '%s Could not find any matching CH4 obs for %i d13C obs in %s for %s'%(
                        self.pre_chars['warn'], len(latitude), abbr_fname, self.obs_time_interval_string()), True)
                return ret_dict

            if np.any(ch4_data_indices < 0): # not all d13c obs were matched, subselect for those that were
                self.log_message(self.point_obs_log_file,
                    '%s Could not match the following %i d13CH4 obs in %s for %s to CH4 obs'%(
                        self.pre_chars['warn'], (ch4_data_indices<0).sum(), abbr_fname, self.obs_time_interval_string()), True)
                # print out which d13C obs could not be matched
                unmatched_indices = np.where(ch4_data_indices < 0)[0] # indexing by array of integers
                for j in unmatched_indices:
                    self.log_message(self.point_obs_log_file,
                        "%s %s"%(self.pre_chars['warn'], obspack_ids[j]), True)

                indices_matched = ch4_data_indices >= 0 # boolean indexing
                latitude = latitude[indices_matched]
                longitude = longitude[indices_matched]
                altitude = altitude[indices_matched]
                utc_times = utc_times[indices_matched]
                epoch_times = epoch_times[indices_matched]
                decimal_year = decimal_year[indices_matched]
                d13c = d13c[indices_matched]
                d13c_err = d13c_err[indices_matched]
                obspack_ids = obspack_ids[indices_matched]
                # set the mismatched elements in time_idx to False so subsequent reads from file will not read obs that could not be matched
                time_idx_int = np.where(time_idx)[0] # integer index for where time_idx is True, meaning data are read from file
                time_idx_int = time_idx_int[~indices_matched] # C13 obs that were not matched
                time_idx[time_idx_int] = False # no need to read these obs from file
                # recompute n_obs
                n_obs = time_idx.sum()
                # henceforth only need the obs that were matched
                ch4_data_indices = ch4_data_indices[indices_matched]

            # now get corresponding CH4 obs and their errors
            ch4 = self.PointObservation['CH4']['mixing_ratio'][ch4_data_indices] # ppb
            ch4_err = self.PointObservation['CH4']['mixing_ratio_error'][ch4_data_indices] # ppb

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

            # if a CH4 obs is not being assimilated, should the corresponding d13C obs be assimilated?
            if self.rcf.get('CD13C.assim.follows.CH4', 'bool'):
                ch4_unassim_mdm = self.rcf.get('CH4.point.unassimilate.mdm')
                assim_idx[ch4_err > 0.5*ch4_unassim_mdm] = False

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

            # Now create CD13C and its error
            little_del = d13c/1000.0 # get rid of the 1000
            big_del = (1.0+little_del)/(1.0+self.r_std*(1.0+little_del)) - 1.0 # convert little deltas into big deltas
            # If c = a * b, then the fractional uncertainties add in quadrature
            # del_c/|c| = sqrt((del_a/a)**2 + (del_b/b)**2)
            meas_C_del = big_del * ch4 # to be stored in 'value'
            frac_error_C_del = np.sqrt( ((d13c_err/1000.0)/big_del)**2 + (ch4_err/ch4)**2 )
            meas_err_C_del = frac_error_C_del * np.abs(meas_C_del) # to be stored in 'value_unc'

            if assim_idx.sum() < len(assim_idx):
                meas_err_C_del[~assim_idx] = self.unassim_mdm

            # Is there a minimum MDM for this category?
            min_mdm_key = '%s.obspack.%s.min.mdm'%(self.tracer,site_cat)
            if min_mdm_key in self.rcf:
                min_mdm = self.rcf.get(min_mdm_key, 'float')
                underflow_idx = meas_err_C_del < min_mdm
                if underflow_idx.sum() > 0:
                    meas_err_C_del[underflow_idx] = min_mdm
                    self.log_message(self.point_obs_log_file,
                        '%s Setting the MDM of %i obs from %s to %.2f ppm'%(
                            self.pre_chars['stat'], underflow_idx.sum(), abbr_fname, min_mdm),
                        True)

            # Debug
            if (meas_err_C_del < 0.01).sum() > 0:
                self.log_message(
                    self.point_obs_log_file,
                    '%s %s: %i MDMs are below 0.01 ‰'%(self.pre_chars['err'], os.path.basename(file_name), (meas_err_C_del < 0.01).sum()),
                    True)
            if (meas_err_C_del < 1.0E-5).sum() > 0:
                self.log_message(
                    self.point_obs_log_file,
                    '%s %s: %i MDMs are almost zero'%(self.pre_chars['err'], os.path.basename(file_name), (meas_err_C_del < 1.0E-5).sum()),
                    True)
            # End debug

            num_simul = (meas_err_C_del > self.unassim_mdm/2.0).sum()
            num_assim = (meas_err_C_del < self.unassim_mdm/2.0).sum()
            if num_simul > 0:
                self.log_message(
                    self.point_obs_log_file, '%s Simulating %i obs from .../%s'%(self.pre_chars['stat'], num_simul, abbr_fname), True)
            if num_assim > 0:
                self.log_message(
                    self.point_obs_log_file, '%s Assimilating %i obs from .../%s'%(self.pre_chars['succ'], num_assim, abbr_fname), True)

            # the sampling strategy and time window length have to match CH4
            sampling_strategy = self.PointObservation['CH4']['sampling_strategy'][ch4_data_indices]
            time_window_length = self.PointObservation['CH4']['time_window_length'][ch4_data_indices]

            ret_dict['times'] = utc_times
            ret_dict['time_decimal'] = decimal_year
            ret_dict['epoch_times'] = epoch_times
            ret_dict['value'] = meas_C_del
            ret_dict['value_unc'] = meas_err_C_del
            ret_dict['lat'] = latitude
            ret_dict['alt'] = altitude
            ret_dict['lon'] = longitude
            ret_dict['obspack_id'] = obspack_ids
            ret_dict['sampling_strategy'] = sampling_strategy
            ret_dict['time_window_length'] = time_window_length
            # store original C13 obs
            ret_dict['d13c'] = d13c
            ret_dict['d13c_err'] = d13c_err
            # also store relevant CH4 quantities
            ret_dict['ch4'] = ch4
            ret_dict['ch4_err'] = ch4_err
            # ret_dict['ch4_obspack_id'] = self.PointObservation['CH4']['obspack_id'][ch4_data_indices]
            ret_dict['ch4_index'] = self.PointObservation['CH4']['id'][ch4_data_indices] # index of corresponding CH4 obs, tied to 'id'
            # site_id has already been determined
            ret_dict['site_id'] = site_id * np.ones(n_obs, np.int32)
            if use_qcflag:
                ret_dict['qcflag'] = qcflag
            else:
                ret_dict['qcflag'] = np.array(['N/A']*len(decimal_year))
            ret_dict['obs_flag'] = obs_flag

            # add the C13 filename to the site info dictionary
            self.site_id_dict[site_id]['filename_c13'] = os.path.basename(file_name)
            # add the number of C13 obs to the count in site_id_dict
            try:
                self.site_id_dict[site_id]['n_obs_c13'] += n_obs
                self.site_id_dict[site_id]['n_assim_c13'] += num_assim
            except KeyError:
                self.site_id_dict[site_id]['n_obs_c13'] = n_obs
                self.site_id_dict[site_id]['n_assim_c13'] = num_assim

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

    def get_matching_ch4_data(self, site_id, lat_c13, lon_c13, alt_c13, time_c13, **kwargs):
        # empty array to store indices of matching CH4 obs
        ch4_idx = -np.ones(len(time_c13), dtype=np.int32)

        site_idx = self.PointObservation['CH4']['station_id'] == site_id
        if site_idx.sum() == 0:
            self.log_message(self.point_obs_log_file,
                '%s For %s, no CH4 obs found to match %i d13CH4 obs in %s'%(
                    self.pre_chars['err'], self.obs_time_interval_string(), len(time_c13), os.path.basename(kwargs['c13_file'])),
                True)
            return ch4_idx

        if 'obspack_ids' in kwargs:
            obspack_ids_c13 = kwargs['obspack_ids']
        else:
            raise RuntimeError('Please supply C13 obspack ids')

        time_ch4 = self.PointObservation['CH4']['epoch_times'][site_idx] # all CH4 sampling times for this dataset
        lat_ch4 = self.PointObservation['CH4']['lat'][site_idx] # All CH4 obs lats for this dataset
        lon_ch4 = self.PointObservation['CH4']['lon'][site_idx] # All CH4 obs lons for this dataset
        alt_ch4 = self.PointObservation['CH4']['alt'][site_idx] # All CH4 obs alts for this dataset

        # define tolerances
        # lat, lon and alt tolerances could depend on the sampling protocol
        tolerance_dict = {
            'surface-flask'  : {'lat': 0.01, 'lon': 0.01, 'alt':  5., 'dt':  2*60}, # 0.01 degrees,  5 meters,  2 minutes
            'surface-pfp'    : {'lat': 0.01, 'lon': 0.01, 'alt': 10., 'dt': 10*60}, # 0.01 degrees, 10 meters, 10 minutes,
            'tower-insitu'   : {'lat': 0.01, 'lon': 0.01, 'alt': 10., 'dt': 10*60}, # 0.01 degrees, 10 meters, 10 minutes,
            'surface-insitu' : {'lat': 0.01, 'lon': 0.01, 'alt': 10., 'dt': 10*60}, # 0.01 degrees, 10 meters, 10 minutes,
            'aircraft-flask' : {'lat': 0.05, 'lon': 0.05, 'alt': 30., 'dt':  5*60}, # 0.05 degrees, 30 meters,  5 minutes,
            'aircraft-pfp'   : {'lat': 0.05, 'lon': 0.05, 'alt': 30., 'dt':  5*60}, # 0.05 degrees, 30 meters,  5 minutes,
            'shipboard-flask': {'lat': 0.02, 'lon': 0.02, 'alt': 10., 'dt': 10*60}, # 0.02 degrees, 10 meters, 10 minutes
            }
        try:
            tol_dict = tolerance_dict[kwargs['site_cat']]
        except KeyError:
            raise RuntimeError('Do not know lat/lon/alt tolerances for sampling platform %s'%kwargs['site_cat'])

        # see if this dataset has a custom tolerance defined for any of the coordinate variables
        site_tol_key = '%s.d13c_to_ch4.matching.tolerance'%os.path.basename(kwargs['c13_file'])
        if self.rcf.has_key(site_tol_key):
            site_tol_line = self.rcf.get(site_tol_key) # e.g., alt=10,dt=20,lat=0.05,lon=0.03
            site_tol_pairs = site_tol_line.split(',')
            for pair in site_tol_pairs:
                k,v = pair.split('=')
                tol_dict[k.strip()] = float(v)

        dt_tol = tol_dict['dt']
        lat_tol = tol_dict['lat']
        lon_tol = tol_dict['lon']
        alt_tol = tol_dict['alt']

        time_orig = datetime(1970,1,1) # origin of epoch time
        for i, (t, lat, lon, alt) in enumerate(zip(time_c13, lat_c13, lon_c13, alt_c13)):
            idx = np.where(np.abs(t-time_ch4) <= dt_tol)[0]
            if len(idx) == 0:
                continue
            sub_idx = np.abs(alt-alt_ch4[idx]) <= alt_tol
            if sub_idx.sum() == 0:
                continue
            else:
                idx = idx[sub_idx] # the goal is to choose from smaller and smaller arrays
            sub_idx = np.abs(lat-lat_ch4[idx]) <= lat_tol
            if sub_idx.sum() == 0:
                continue
            else:
                idx = idx[sub_idx] # the goal is to choose from smaller and smaller arrays
            sub_idx = np.abs(lon-lon_ch4[idx]) <= lon_tol
            if sub_idx.sum() == 0:
                continue
            else:
                idx = idx[sub_idx] # the goal is to choose from smaller and smaller arrays

            # if the match is to more than one CH4 obs, list them
            if len(idx) > 1:
                print('%s d13CH4 obs with obspack_id %s on %s at %.2f lat, %.2f lon, %.1f masl has %i corresponding CH4 obs'%(
                    self.pre_chars['err'], obspack_ids_c13[i], (time_orig+timedelta(seconds=int(t))).strftime('%Y-%m-%d %H:%M:%S'),
                    lat, lon, alt, len(idx)))
                print("CH4 filename: %s"%(self.site_id_dict[site_id]['filename']))
                # get max length of obspack_id
                max_obspack_id_len = max([len(self.PointObservation['CH4']['obspack_id'][site_idx][j]) for j in idx])
                format_string = "%%%is %%19s %%7s %%7s %%7s"%max_obspack_id_len
                print(format_string%("obspack_id".ljust(max_obspack_id_len), "time".rjust(19), "lat".rjust(7), "lon".rjust(7), "alt".rjust(7)))
                print("-"*(max_obspack_id_len+44))
                format_string = "%%%is %%19s %%7.2f %%7.2f %%7.1f"%max_obspack_id_len
                for j in idx:
                    print(format_string%(
                        self.PointObservation['CH4']['obspack_id'][site_idx][j],
                        (time_orig+timedelta(seconds=int(time_ch4[j]))).strftime('%Y-%m-%d %H:%M:%S'),
                        lat_ch4[j], lon_ch4[j], alt_ch4[j]))

            # if there is exactly one match, store that index
            if len(idx) == 1:
                ch4_idx[i] = idx[0] # idx is between 0 and len(dec_year_ch4)-1
            # if there are more than 1 match, choose the one closest in time
            elif len(idx) > 1:
                time_diffs = [abs(t-time_ch4[j]) for j in idx]
                min_pos = np.argmin(time_diffs)
                ch4_idx[i] = idx[min_pos]
                print("-"*(max_obspack_id_len+44))
                print('Choosing %s'%self.PointObservation['CH4']['obspack_id'][site_idx][idx[min_pos]])

        # create a way to index back to self.PointObservation['CH4']
        ch4_obs_indices = np.arange(len(self.PointObservation['CH4']['lat'])) # all CH4 obs
        ch4_obs_thissite = ch4_obs_indices[site_idx] # integer indices for this dataset
        for i, index in enumerate(ch4_idx):
            if index >= 0:
                ch4_idx[i] = ch4_obs_thissite[index]
        # now ch4_idx is an index to self.PointObservation['CH4'] where it is positive

        # print a summary
        self.log_message(self.point_obs_log_file,
            "%s Of %i d13C obs, %i were matched to CH4 obs at site %i"%(self.pre_chars['succ'], len(ch4_idx), (ch4_idx >= 0).sum(), site_id), True)

        # double check that our indexing algorithm has worked
        matched_idx = ch4_idx >= 0 # boolean array
        assert np.all(np.abs(time_c13[matched_idx]-self.PointObservation['CH4']['epoch_times'][ch4_idx[matched_idx]]) <= dt_tol), "Not all times matched to within tolerance"
        assert np.all(np.abs(lat_c13[matched_idx]-self.PointObservation['CH4']['lat'][ch4_idx[matched_idx]]) <= lat_tol), "Not all latitudes matched to within tolerance"
        assert np.all(np.abs(lon_c13[matched_idx]-self.PointObservation['CH4']['lon'][ch4_idx[matched_idx]]) <= lon_tol), "Not all longitudes matched to within tolerance"
        assert np.all(np.abs(alt_c13[matched_idx]-self.PointObservation['CH4']['alt'][ch4_idx[matched_idx]]) <= alt_tol), "Not all altitudes matched to within tolerance"

        return ch4_idx

    def find_matching_ch4_siteid(self, c13_file):
        # Given a ch4c13 obspack file, find the site ID for the corresponding CH4 obspack file
        rc_key = 'CD13C.to.CH4.map.%s'%os.path.basename(c13_file)
        try:
            bname_ch4 = self.rcf.get(rc_key)
        except KeyError:
            bname = os.path.basename(c13_file)
            atoms = bname.split('_')
            atoms[0] = 'ch4'
            # for ch4 lab code 1, the c13 data can have lab code 1 or 7
            if atoms[3] == '7': # INSTAAR
                atoms[3] = '1' # NOAA GML
            bname_ch4 = '_'.join(atoms)
        # print("looking for %s"%bname_ch4)
        # now find the site IDs that correspond to this file
        site_id_list = []
        for site_id, site_data in self.site_id_dict.items():
            if site_data['filename'] == bname_ch4:
                site_id_list.append(site_id)
        if len(site_id_list) == 0:
            raise RuntimeError('Cannot find site id for %s among CH4 obs'%os.path.basename(c13_file))
        if len(site_id_list) > 1:
            raise RuntimeError('Too many site ids found for %s, %s'%(os.path.basename(c13_file), str(site_id_list)))
        return site_id_list[0]

    def __call__(self, **kwargs):
        write_dict = self.ConsolidateObs(**kwargs)
        n_obs = len(write_dict['value'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        if n_obs == 0:
            return

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = write_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = write_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['time_decimal'] = write_dict['time_decimal'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['time_decimal'] = ('id',)

        self.PointObservation[self.tracer]['epoch_times'] = write_dict['epoch_times'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['epoch_times'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['epoch_times'] = [('units', 'seconds since 1970-01-01 00:00:00 UTC')]

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in write_dict['times']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['value'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio'] = [
            ('unit', 'ppb'),
            ('description', 'CH₄ × Δ¹³CH₄, where CH₄ is in ppb and Δ¹³CH₄ has the ‰ removed'),
            ('comment', 'For the relationship between Δ¹³CH₄ and δ¹³CH₄ see https://acp.copernicus.org/articles/22/15351/2022/')]

        self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['value_unc'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [
            ('unit', 'ppb'),
            ('description', 'Uncertainty in CH₄ × Δ¹³CH₄ calculated by taking into account errors in both CH₄ and δ¹³CH₄ measurements')]
        if self.rcf.get('CD13C.assim.follows.CH4', 'bool'):
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'].append(
                ('comment', 'If a CH₄ obs is not assimilated, then the corresponding δ¹³CH₄ is also not assimilated'))
        else:
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'].append(
                ('comment', 'A δ¹³CH₄ obs can be assimilated even if the corresponding CH₄ obs is not assimilated'))

        self.PointObservation[self.tracer]['d13CH4'] = write_dict['d13c'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['d13CH4'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['d13CH4'] = [
            ('unit', '‰'),
            ('description', 'original measurements of δ¹³CH₄')]

        self.PointObservation[self.tracer]['d13CH4_unc'] = write_dict['d13c_err'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['d13CH4_unc'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['d13CH4_unc'] = [
            ('unit', '‰'),
            ('description', 'original measurement uncertainties of δ¹³CH₄')]

        self.PointObservation[self.tracer]['CH4'] = write_dict['ch4'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['CH4'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['CH4'] = [
            ('unit', 'ppb'),
            ('description', 'corresponding measurements of CH₄')]

        self.PointObservation[self.tracer]['CH4_unc'] = write_dict['ch4_err'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['CH4_unc'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['CH4_unc'] = [
            ('unit', 'ppb'),
            ('description', 'uncertainties of corresponding CH₄ measurements')]

        self.PointObservation[self.tracer]['sampling_strategy'] = write_dict['sampling_strategy'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['time_window_length'] = write_dict['time_window_length'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['time_window_length'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['time_window_length'] = [
            ('comment', 'This is only relevant for sampling_strategy=4'),
            ('units', 'seconds')]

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

        self.PointObservation[self.tracer]['CH4_index'] = write_dict['ch4_index']
        self.PointObservation[self.tracer]['variable_shapes']['CH4_index'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['CH4_index'] = [
            ('description', 'Index of corresponding CH₄ measurements in this file (tied to id variable of CH4 group)')]

        self.PointObservation[self.tracer]['qcflag'] = write_dict['qcflag']
        self.PointObservation[self.tracer]['variable_shapes']['qcflag'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['qcflag'] = [
            ('description', 'For some datasets, qcflag has to start with .. for assimilation'),
            ('disclaimer', 'Some datasets can have non-empty qcflag that mean nothing')]

        self.PointObservation[self.tracer]['station_id'] = write_dict['site_id']
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['station_id'] = [
            ('comment', 'these should match the station ids of the corresponding CH₄ datasets')]

class CH4_C13(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_C13, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'
        self.r_std = self.rcf.get('r_std.c13h4.to.c12h4', 'float')

        # define the site id file
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

    def get_matching_ch4_file(self, c13_filename):
        """
        For the inversion, for every d13C observation we need to find the matching CH4 observation. The first step for this is
        to find the matching CH4 filename.
        """
        file_name = os.path.basename(c13_filename)
        dir_name = os.path.dirname(c13_filename)
        file_name = file_name.replace('_ch4c13_', '_ch4_')
        ctot_filename = os.path.join(dir_name, file_name)
        if not os.path.isfile(ctot_filename):
            raise RuntimeError('%s is not a regular file'%ctot_filename)
        return ctot_filename

    def get_matching_ch4_data(self, event_nums, c13_filename):
        # event_nums refer to d13C measurements
        ctot_filename = self.get_matching_ch4_file(c13_filename)
        ctot_data = self.ParseFile(ctot_filename)

        # We want a mechanism for when a valid C13 measurement does not have a valid CH4 measurement
        valid_indices = np.ones(len(event_nums), bool)

        ctot_obs = np.zeros(len(event_nums), np.float64)
        ctot_obs_err = np.zeros(len(event_nums), np.float64)

        # Unicode warning sign
        warn_char = u'\u274e'

        # I know it's not efficient to convert an array to a list and then index it, but numpy doesn't currently have a method to return
        # the first index of an element found. There's a feature request for this in numpy 2.0. We need this functionality in the 2nd block below.
        ctot_evt_num_list = list(ctot_data['event_num'])
        for i,c13_evt_num in enumerate(event_nums):
            if c13_evt_num not in ctot_evt_num_list:
                # we can't use this C13 value because the CH4 value is missing
                self.log_message(
                    self.point_obs_log_file,
                    '{0:>5s} Event {1:d} is in {2:s} but not in {3:s}'.format(
                        warn_char, c13_evt_num, os.path.basename(c13_filename), os.path.basename(ctot_filename)),
                    True)
                valid_indices[i] = False
                continue

            idx = ctot_evt_num_list.index(c13_evt_num)
            # check the qcflag for this obs
            qc = ctot_data['qcflag'][idx]
            if not (qc == '' or qc.startswith('..') or qc.startswith('.U')):
                self.log_message(
                    self.point_obs_log_file,
                    '{0:>5s} Event {1:d} is QC-flagged in {2:s} but not in {3:s}'.format(
                        warn_char, c13_evt_num, os.path.basename(ctot_filename), os.path.basename(c13_filename)),
                    True)
                valid_indices[i] = False
            else:
                valid_indices[i] = True
                ctot_obs[i] = ctot_data['mix'][idx]
                ctot_obs_err[i] = ctot_data['mix_err'][idx]

        if not np.all(valid_indices):
            ctot_obs = ctot_obs[valid_indices]
            ctot_obs_err = ctot_obs_err[valid_indices]

        return {'ctot': ctot_obs, 'ctot_err': ctot_obs_err, 'valid': valid_indices}

    def AssembleObservations(self, **kwargs):
        # For any given period, we assume that the CH4 obs have already been written, and we always use the site dict
        # of CH4 for C13. So we ignore 'new_site_dict' in kwargs.
        if 'new_site_dict' in kwargs:
            warnings.warn('new_site_dict in kwargs ignored')

        ctot_site_filename = self.site_id_save_file.replace(self.tracer, 'CH4')
        self.site_id_dict = self.Load_prev_site_ids(file=ctot_site_filename)

        file_list = self.GetFileList()
        ret_dict = defaultdict(list)

        for fname in file_list:
            ref_base_name = os.path.splitext(os.path.basename(fname))[0].replace('_ch4c13_', '_ch4_')
            data = self.ParseFile(fname, use_prev_site_dict=True, ref_base_name=ref_base_name)

            # If there are no valid observations within this time range, data will be an empty dictionary
            if len(data.keys()) == 0:
                # print('No data from %s'%fname)
                continue

            # At this point, we need to perform a couple of things:
            # (1) convert from small delta to capital delta
            # (2) multiply by matching CH4
            ctot_data = self.get_matching_ch4_data(data['event_num'], fname)
            valid_indices = ctot_data['valid']
            if not np.all(valid_indices):
                for k,v in data.items():
                    data[k] = [v[i] for i,x in enumerate(valid_indices) if x] # all this to avoid prematurely converting them into arrays

            # convert little deltas into big deltas
            c13_values = np.array(data['mix'])
            little_del = c13_values/1000.0 # get rid of the 1000
            big_del = (1.0+little_del)/(1.0+self.r_std*(1.0+little_del)) - 1.0
            # now convert this to measurements of CD13C and associated errors
            c13_errors = np.array(data['mix_err'])

            # If c = a * b, then the fractional uncertainties add in quadrature
            # del_c/|c| = sqrt((del_a/a)**2 + (del_b/b)**2)
            meas_C_del = big_del * ctot_data['ctot']
            frac_error_C_del = np.sqrt(((c13_errors/1000.0)/big_del)**2 + (ctot_data['ctot_err']/ctot_data['ctot'])**2)
            meas_err_C_del = frac_error_C_del * np.abs(meas_C_del)

            data['mix'] = list(meas_C_del)
            data['mix_err'] = list(meas_err_C_del)

            # storing the original C13 measurements in a different variable
            data['d13CH4'] = list(c13_values)
            data['d13CH4_unc'] = list(c13_errors)

            for k,v in data.items():
                ret_dict[k].extend(v)

        sort_order = np.argsort(ret_dict['times'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        n_obs = len(ret_dict['mix'])
        ret_dict['samp_strat'] = self.rcf.get('point.%s.sampling.strategy'%self.tracer, 'int') * np.ones(n_obs, np.int8)
        ret_dict['id'] = np.arange(1, n_obs+1, dtype=np.int32)

        # self.Save_site_id_file(self.site_id_dict)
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

        self.PointObservation[self.tracer]['d13CH4'] = data['d13CH4'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['d13CH4'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['d13CH4'] = [('unit', 'per mille'), ('description', 'original measurements of d13CH4')]

        self.PointObservation[self.tracer]['d13CH4_unc'] = data['d13CH4_unc'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['d13CH4_unc'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['d13CH4_unc'] = [('unit', 'per mille'), ('description', 'original measurement uncertainties of d13CH4')]

        self.PointObservation[self.tracer]['date_components'] = data['time_components']
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = data['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['event_number'] = data['event_num'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['event_number'] = ('id',)

        self.PointObservation[self.tracer]['qcflag'] = np.array(data['qcflag'])
        self.PointObservation[self.tracer]['variable_shapes']['qcflag'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = data['station_id']
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)
