#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import numpy as np
from scipy import interpolate
from glob import glob
from datetime import datetime, timedelta
from collections import defaultdict, OrderedDict
from Utilities import checkDir
import h5py, calendar, random, importlib, json, gzip, pickle, os

# import warnings
# warnings.simplefilter('error', UserWarning)
# warnings.simplefilter('error', RuntimeWarning)

from Observations_base import Observations
from Observations_base import MakeSyntheticObs_point
from helper_functions import my_Dataset, find_closest

# Optional module
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm
from helper_functions import tqdm_cols

class Synthetic_CO2_point(MakeSyntheticObs_point):

    def __init__(self, *args, **kwargs):
        super(Synthetic_CO2_point, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.readRcKeys()

class Validate_points(Observations):

    def __init__(self, *args, **kwargs):
        super(Validate_points, self).__init__(*args, **kwargs)
        self.validate_methods = self.rcf.get('CO2.point.validate.methods').split()
        self.tracer = 'CO2'

    def writeStationFile(self):
        pass

    def consolidateObs(self):
        ret_dict = defaultdict(list)
        needed_vars = ['date', 'co2', 'lat', 'lon', 'alt', 'co2_err', 'samp_strat', 'site_id', 'obspack_num']

        for val_method in self.validate_methods:
            print('Getting obs from method %s ... '%val_method)

            if not locals().get('oco2_validation_classes', False):
                validation_methods = importlib.import_module('oco2_validation_classes')
            ValClass = getattr(validation_methods, val_method)
            val_inst = ValClass(self.StartDate.timetuple()[:6], self.EndDate.timetuple()[:6])
            data_dict = val_inst.createObservations()

            if len(data_dict['co2']) == 0:
                continue

            for var_name in needed_vars:
                if var_name in data_dict:
                    ret_dict[var_name].extend(data_dict[var_name])
                else:
                    n_obs = len(data_dict['co2'])
                    ret_dict[var_name].extend(-9999*np.ones(n_obs, np.int32))
                    print('%s not returned by %s, setting to -9999'%(var_name, val_method))

        # sort by time and convert into arrays
        sort_order = np.argsort(ret_dict['date'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        return ret_dict

    def __call__(self):
        data_dict = self.consolidateObs()
        n_obs = len(data_dict['co2'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = data_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = data_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = data_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = data_dict['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio_error'] = data_dict['co2_err'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in data_dict['date']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = data_dict['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = data_dict['site_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['obspack_num'] = data_dict['obspack_num'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['obspack_num'] = ('id',)

class GOSAT_RemoTeC(Observations):

    def __init__(self, *args, **kwargs):
        super(GOSAT_RemoTeC, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.split_period = self.rcf.get('output.satellite.split.period')
        self.sampling_strategy = self.rcf.get('RemoTeC.GOSAT.CO2.sampling.strategy', 'int')
        self.assimilate = self.rcf.get('RemoTeC.GOSAT.CO2.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')
        self.inflate_errors = self.rcf.get('RemoTeC.GOSAT.CO2.error.inflate', 'bool', default=False)
        if self.inflate_errors:
            self.err_bin_time = self.rcf.get('RemoTeC.GOSAT.CO2.error.binning.time', 'float')
            self.err_bin_length = self.rcf.get('RemoTeC.GOSAT.CO2.binning.length', 'float')
            self.err_floor = self.rcf.get('RemoTeC.GOSAT.CO2.err_inflate.floor', 'float', default=0.0)
        # What should be the instrument number? Different from 1, to catch bugs, since I might have coded "1" as the default number somewhere
        self.instrument = self.rcf.get('RemoTeC.GOSAT.CO2.instrument.group', 'int')
        self.makeFileList()

    def makeFileList(self):
        file_patt = self.rcf.get('RemoTeC.GOSAT.CO2.file.pattern')
        lite_files_by_date = defaultdict(list)

        cur_date = self.StartDate
        while cur_date < self.EndDate:
            file_name = cur_date.strftime(file_patt)
            if os.path.exists(file_name):
                lite_files_by_date[cur_date].append(file_name)
            cur_date += timedelta(days=1)

        # Now classify them by day or month, depending on self.split_period
        self.filename_dict = defaultdict(list)
        if self.split_period == 'm':
            ym_list = self.get_YM_tuples()
            for year, month in ym_list:
                month_end = calendar.monthrange(year, month)[1]
                for i in range(1, month_end+1):
                    this_day = datetime(year, month, i)
                    if this_day in lite_files_by_date:
                        self.filename_dict[(year,month)].extend(lite_files_by_date[this_day])
        elif self.split_period == 'd':
            ymd_list = self.get_YMD_tuples()
            for year, month, day in ymd_list:
                this_day = datetime(year, month, day)
                if this_day in lite_files_by_date:
                    self.filename_dict[(year,month,day)].extend(lite_files_by_date[this_day])

    def readData(self, file_name):
        use_qf = self.rcf.get('RemoTeC.GOSAT.CO2.quality_flag', 'bool', default=True)
        # whether we want to assimilate XCO2 with or without bias correction
        xco2_varname = self.rcf.get('RemoTeC.GOSAT.CO2.varname', default='xco2')
        # according to Eva Schoemann's email on 21 Sep 2021, the 'xco2_uncertainty' variable in RemoTeC 2.3.8 contains inflated
        # errors, and I need to use 'raw_xco2_err' instead if I am going to inflate errors using my own algorithm
        xco2_err_varname = self.rcf.get('RemoTeC.GOSAT.CO2_err.varname', default='xco2_uncertainty')
        modes_to_assimilate = self.rcf.get('RemoTeC.GOSAT.CO2.modes_to_assim', default='land_H ocean').split()
        # We could either read only 'valid' soundings, or read all soundings and only assimilate 'valid' ones
        read_all_soundings = self.rcf.get('RemoTeC.GOSAT.CO2.sample.all', 'bool', default=False)

        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:
            n_sound = len(fid.dimensions['sounding_dim'])

            if use_qf:
                valid_idx = (fid.variables['xco2_quality_flag'][:] == 0)
            else:
                valid_idx = np.ones(n_sound, bool)

            # First, we need to classify soundings between land H, land M, and ocean
            surface_type = fid.variables['flag_landtype'][:]
            gain = fid.variables['gain'][:,0] # H or M

            land_H = np.logical_and(surface_type == 0, gain == b'H')
            land_M = np.logical_and(surface_type == 0, gain == b'M')
            ocean = (surface_type == 1)
            surface_index = np.zeros(n_sound, bool)
            if 'land_H' in modes_to_assimilate:
                surface_index = np.logical_or(surface_index, land_H)
            if 'land_M' in modes_to_assimilate:
                surface_index = np.logical_or(surface_index, land_M)
            if 'ocean' in modes_to_assimilate:
                surface_index = np.logical_or(surface_index, ocean)
            valid_idx = np.logical_and(valid_idx, surface_index)

            if read_all_soundings:
                read_idx = np.arange(n_sound)
                N_land_H    = land_H.sum()
                N_land_M    = land_M.sum()
                N_ocean     = ocean.sum()
            else:
                read_idx = valid_idx
                N_land_H    = land_H[valid_idx].sum()
                N_land_M    = land_M[valid_idx].sum()
                N_ocean     = ocean[valid_idx].sum()

            return_dict['num obs'] = {}
            return_dict['num obs']['land H'] = N_land_H
            return_dict['num obs']['land M'] = N_land_M
            return_dict['num obs']['ocean']  = N_ocean
            return_dict['num obs']['total'] = n_sound

            return_dict['var names'] = []

            if read_all_soundings:
                return_dict['assimilate'] = np.where(valid_idx, 1, 0).astype(np.int8)
                return_dict['var names'].append('assimilate')

            try:
                time_origin = datetime.strptime(fid.variables['time'].units, 'seconds since %Y-%m-%d %H:%M:%S')
            except ValueError: # they changed the units in 2.4.1
                time_origin = datetime.strptime(fid.variables['time'].units, 'seconds since %Y-%m-%d')
            return_dict['times'] = np.array([time_origin + timedelta(seconds=int(s)) for s in fid.variables['time'][:][read_idx]])
            return_dict['latitude'] = fid.variables['latitude'][:][read_idx]
            return_dict['longitude'] = fid.variables['longitude'][:][read_idx]

            return_dict['var names'].extend(['times', 'latitude', 'longitude'])

            return_dict['pres_levels'] = 100.0 * fid.variables['pressure_levels'][:][read_idx] # in Pa, from surface to TOA
            return_dict['Xco2'] = fid.variables[xco2_varname][:][read_idx] # in ppm
            return_dict['Xco2_err'] = fid.variables[xco2_err_varname][:][read_idx] # ppm
            if read_all_soundings:
                return_dict['Xco2_err'][~valid_idx] = self.unassim_mdm

            return_dict['var names'].extend(['pres_levels', 'Xco2', 'Xco2_err'])

            return_dict['glint'] = fid.variables['flag_sunglint'][:][read_idx] # 0 = nadir, 1 = glint
            return_dict['gain'] = gain[read_idx]
            return_dict['surface'] = surface_type[read_idx] # 0 = land, 1 = ocean
            return_dict['var names'].extend(['glint', 'gain', 'surface'])

            if use_qf:
                return_dict['xco2_quality_flag'] = fid.variables['xco2_quality_flag'][:][read_idx] # 0 = good, 1 = bad
                return_dict['var names'].extend(['xco2_quality_flag'])

            return_dict['avg_kernel'] = fid.variables['xco2_averaging_kernel'][:][read_idx]
            return_dict['co2_apri'] = fid.variables['co2_profile_apriori'][:][read_idx]
            return_dict['dry_airmass'] = fid.variables['dry_airmass_layer'][:][read_idx] # use this to calculate pressure weights rather than pres_levels because this accounts for conversion from wet to dry air

            return_dict['var names'].extend(['avg_kernel', 'co2_apri', 'dry_airmass'])

        return return_dict

    def readPeriod(self, ymd_tuple):
        # ymd_tuple can either be (year, month) or (year, month, day)
        return_data_dict = defaultdict(list)
        return_num_dict = defaultdict(int)
        aux_var_attrs = {}

        if len(self.filename_dict[ymd_tuple]) > 0:

            for file_name in self.filename_dict[ymd_tuple]:
                new_dict = self.readData(file_name)

                if not new_dict: # no valid data points returned
                    continue

                var_names = new_dict['var names']
                for var_name in var_names:
                    return_data_dict[var_name].extend(new_dict[var_name])

                if 'num obs' in new_dict:
                    for obs_type, n_obs in new_dict['num obs'].items():
                        return_num_dict[obs_type] += n_obs

                try:
                    aux_var_attrs = new_dict['aux var attrs']
                except KeyError:
                    aux_var_attrs = {}

        if return_data_dict: # some data have been read in

            # Sort according to time and convert to arrays
            sort_order = np.argsort(return_data_dict['times'])
            for var_name in var_names:
                return_data_dict[var_name] = np.array(return_data_dict[var_name])[sort_order]

            # Get rid of NaNs and Infs from some key variables
            invalid_idx = np.zeros(len(return_data_dict['times']), bool)
            invalid_idx[:] = False
            key_variables = self.rcf.get('RemoTeC.GOSAT.CO2.check.valid_vars', default='').split()
            for key_var in key_variables:
                v = return_data_dict[key_var]
                if v.ndim == 1:
                    invalid_idx = np.logical_or.reduce((invalid_idx, np.isnan(v), np.isinf(v)))
                else:
                    nx = v.shape[0]
                    for i in range(nx):
                        invalid_idx[i] = invalid_idx[i] or np.any(np.isnan(v[i])) or np.any(np.isinf(v[i]))

            if np.any(invalid_idx):
                print('WARNING :: %i invalid value(s) in '%invalid_idx.sum(), ymd_tuple)
                for k, v in return_data_dict.items():
                    return_data_dict[k] = v[~invalid_idx]

            n_all_obs = len(return_data_dict['times'])
            if 'assimilate' in return_data_dict:
                n_obs = return_data_dict['assimilate'].sum()
                inflate_indices = np.where(return_data_dict['assimilate'] == 1)[0]
            else:
                n_obs = len(return_data_dict['times'])
                inflate_indices = np.arange(n_obs)

            # Do we want to inflate the errors?
            if self.inflate_errors and n_obs > 0:
                from tm5_utils import sat_utils

                # which algorithm to use to inflate errors?
                err_algo = self.rcf.get('RemoTeC.GOSAT.CO2.err_inflate.choice', default='b')

                # convert sample times to floating point seconds
                sample_seconds = np.array([(t-return_data_dict['times'][0]).total_seconds() for t in return_data_dict['times'][inflate_indices]], np.float64)
                # convert lats and lons to a nx2 array
                locations = np.zeros((n_obs,2), return_data_dict['latitude'].dtype)
                locations[:,0] = return_data_dict['latitude'][inflate_indices]
                locations[:,1] = return_data_dict['longitude'][inflate_indices]

                num_err_samples = np.zeros(n_obs, np.int32)
                xco2_err = np.zeros(n_obs, np.float64)
                xco2_err[:] = return_data_dict['Xco2_err'][inflate_indices] # initialise with the original errors

                orig_err = np.zeros(n_all_obs, np.float64)
                orig_err[:] = return_data_dict['Xco2_err'] # store the original errors, all of them, not just the ones to be inflated

                # have to do this by gain and surface type
                land_H = np.logical_and(return_data_dict['surface'][inflate_indices] == 0, return_data_dict['gain'][inflate_indices] == 'H')
                land_M = np.logical_and(return_data_dict['surface'][inflate_indices] == 0, return_data_dict['gain'][inflate_indices] == 'M')
                ocean = return_data_dict['surface'][inflate_indices] == 1
                for mode_name, idx in zip(['land_H', 'land_M', 'ocean'], [land_H, land_M, ocean]):
                    if idx.sum() > 0:
                        # what are the time and length scales for this mode/surface?
                        err_bin_length = self.rcf.get('RemoTeC.GOSAT.CO2.error.%s.binning.length'%mode_name, 'float', default=self.err_bin_length)
                        err_bin_time = self.rcf.get('RemoTeC.GOSAT.CO2.error.%s.binning.time'%mode_name, 'float', default=self.err_bin_time)
                        err_floor = self.rcf.get('RemoTeC.GOSAT.CO2.err_inflate.%s.floor'%mode_name, 'float', default=self.err_floor)

                        this_locs = locations[idx]
                        this_errs = orig_err[inflate_indices][idx]
                        this_secs = sample_seconds[idx]
                        new_errs, num_samples = sat_utils.errorInflation(this_secs, this_errs, this_locs, err_bin_time, err_bin_length, err_algo, err_floor)

                        xco2_err[idx] = new_errs
                        num_err_samples[idx] = num_samples

                return_data_dict['Xco2_err'][inflate_indices] = xco2_err
                return_data_dict['Xco2_err_orig'] = orig_err

                return_data_dict['err_inflate_nsamples'] = np.zeros(n_all_obs, np.int32)
                return_data_dict['err_inflate_nsamples'][inflate_indices] = num_err_samples

            if len(ymd_tuple) == 2:
                print_string = 'Read %i obs for %04i-%02i, of which %i will be assimilated'%((n_all_obs,) + ymd_tuple + (n_obs,))
            elif len(ymd_tuple) == 3:
                print_string = 'Read %i obs for %04i-%02i-%02i, of which %i will be assimilated'%((n_all_obs,) + ymd_tuple + (n_obs,))
            print(print_string)

        return return_data_dict, return_num_dict, aux_var_attrs

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, num_dict, aux_var_attrs = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
        # maintain a dictionary of dimensions to write and variable shapes
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs == 0:
            return

        self.SatObservation[self.tracer]['dimensions']['instruments'] = 1

        written_vars = []

        self.SatObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer]['file_attrs'] = {}

        # self.SatObservation[self.tracer]['file_attrs']['creation_time'] = datetime.now().strftime("%c")
        # for obs_type, obs_num in num_dict.items():
            # self.SatObservation[self.tracer]['file_attrs']['%s observations'%obs_type] = np.int32(obs_num)

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'GOSAT RemoTeC'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['pres_levels'].shape[1]
        n_lay = data_dict['co2_apri'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['surface_type'] = data_dict['surface'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['surface_type'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['surface_type'] = [('comment', '0 => land, 1 => ocean')]
        written_vars.append('surface_type')

        if 'xco2_quality_flag' in data_dict:
            self.SatObservation[self.tracer][instr_grp]['xco2_quality_flag'] = data_dict['xco2_quality_flag'].astype(np.int8)
            self.SatObservation[self.tracer][instr_grp]['variable_shapes']['xco2_quality_flag'] = ('n_obs_instr',)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['xco2_quality_flag'] = [('comment', '0 => good, 1 => bad')]
            written_vars.append('xco2_quality_flag')

        self.SatObservation[self.tracer][instr_grp]['glint'] = data_dict['glint'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['glint'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['glint'] = [('comment', '0 => nadir, 1 => glint')]
        written_vars.append('glint')

        self.SatObservation[self.tracer][instr_grp]['gain'] = data_dict['gain']
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['gain'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['gain'] = \
            [('comment', 'H or M, denoting high and medium gain respectively')]
        written_vars.append('gain')

        self.SatObservation[self.tracer][instr_grp]['p_levels'] = data_dict['pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels'] = [('unit', 'Pascal'), \
            ('comment', 'Pressure boundaries for L2 retrieval, ground first, TOA last')]
        written_vars.append('pres_levels')

        if self.inflate_errors:
            # We should check for the existence of the variables in data_dict, because we may have asked for error inflation,
            # but not had any valid soundings on which to apply error inflation
            if 'Xco2_err_orig' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['XCO2_error_original'] = data_dict['Xco2_err_orig']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['XCO2_error_original'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['XCO2_error_original'] = \
                    [('unit', 'Dry air mole fraction in parts per million'), ('comment', 'Pre-inflation XCO2 errors from RemoTeC')]
                written_vars.append('Xco2_err_orig')

            if 'err_inflate_nsamples' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['num_samples_in_err_bin'] = data_dict['err_inflate_nsamples']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['num_samples_in_err_bin'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['num_samples_in_err_bin'] = [('comment', 'Number of samples averaged for error inflation')]
                written_vars.append('err_inflate_nsamples')

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'First index is the surface, last index is the TOA')]
        written_vars.append('co2_apri')

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [('description', 'Column averaging kernel'), \
            ('comment', 'First index is the surface, last index is the TOA')]
        written_vars.append('avg_kernel')

        self.SatObservation[self.tracer][instr_grp]['dry_airmass'] = data_dict['dry_airmass'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['dry_airmass'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['dry_airmass'] = [('description', 'Dry air mass of layer in molec/cm^2'), \
            ('comment', 'First index is the surface, last index is the TOA')]
        written_vars.append('dry_airmass')

        # Now the auxiliary variables
        for var_name, var_value in data_dict.items():
            if not var_name in written_vars:
                self.SatObservation[self.tracer][instr_grp][var_name] = var_value
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr',)
                if var_name in aux_var_attrs:
                    self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name] = []
                    for attr_name, attr_value in aux_var_attrs[var_name].items():
                        self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name].append((attr_name, attr_value))

class ObsPack_base(Observations):

    def __init__(self, *args, **kwargs):
        super(ObsPack_base, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        obspack_versions = self.rcf.get('%s.obspack.versions'%self.tracer).split()
        obspack_root = self.rcf.get('%s.obspack.root'%self.tracer)
        # We can specify a set of ObsPacks to read, along with their periods of validity. E.g., GV+2.1 from the beginning of time to
        # Jan 1 2015, NRT3.3 from Jan 1 2015 to the Jan 1 2017, NRT4.0 from Jan 1 2017 to the end of time.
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
            # Currently the GV+ N.x and NRT N+1.x are designed not to overlap, so we don't need this functionality

        # What should the sampling strategy be?
        self.sampling_strategy = self.rcf.get('%s.obspack.sampling.strategy'%self.tracer, 'int')
        # We add flags to (optionally) disable the assimilation of these data
        self.assimilate = self.rcf.get('%s.point.assimilate'%self.tracer, 'bool', default=True)
        self.unassim_mdm = self.rcf.get('%s.point.unassimilate.mdm'%self.tracer, 'float')

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        self.latest_site_id = 1
        self.site_id_dict = {}

    def getStationList(self, file_name):
        # The getStationList from Observations needs to be overwritten with a dummy routine because we want to write it out
        self.station_name_list = []

    def __call__(self):
        write_dict = self.ConsolidateObs()
        n_obs = len(write_dict['co2'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = write_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = write_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['co2_err'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('comment', 'These data will not be assimilated')]
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in write_dict['times']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = write_dict['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = write_dict['site_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['obspack_id'] = write_dict['obspack_id']
        self.PointObservation[self.tracer]['variable_shapes']['obspack_id'] = ('id',)

class ObsPack_AndyJ_prepped_OCO2(ObsPack_base):
    """
    For the OCO2 intercomparison experiment, Andy J has provided some obs in daily obs files. I won't use them for my
    usual inversions (they end on Mar 2, 2016), but I will perform an inversion suite with them for intercomparison.
    """
    def __init__(self, *args, **kwargs):
        super(ObsPack_AndyJ_prepped_OCO2, self).__init__(*args, **kwargs)
        # The ObsPack site ID dictionary will have to be built on the fly
        self.current_site_id = 1
        self.obspack_cats = {}
        # For sites classified as static platforms, we will output a continuous modeled time series
        self.static_platforms = self.rcf.get('CO2.obspack.static_platforms').split()
        # For the different static platforms, what are the types in the station list file?
        self.static_platform_types = {}
        for platform in self.static_platforms:
            key = 'CO2.obspack.%s.obs_type'%platform
            self.static_platform_types[platform] = self.rcf.get(key)

    def GetObsPackSiteID(self, obspack_cat, site):
        if not obspack_cat in self.obspack_cats:
            self.obspack_cats[obspack_cat] = {}
        if not site in self.obspack_cats[obspack_cat]:
            self.obspack_cats[obspack_cat][site] = {'site_id': self.current_site_id, 'n_obs': 0}
            self.current_site_id += 1
        return self.obspack_cats[obspack_cat][site]['site_id']

    def ParseFile(self, file_name):
        ret_dict = {}

        with my_Dataset(file_name, 'r') as fid:

            utc_times = [datetime(*d) for d in fid.variables['time_components'][:]]
            # Andy provides prepped obs in daily files. However, thanks to an idiosyncracy of CarbonTracker, obs near the end of
            # a UTC day are duplicated. E.g., obspack_co2_1_ORCAS_v2.0_2017-04-05~co2_orc_aircraft-insitu_3_allvalid-merge10~985
            # occurs both in flask_input.20160105_20160106.nc and flask_input.20160106_20160107.nc, even though it was collected
            # at 2016-01-05 23:13:04. So we need to get the date of the file, and filter out obs that do not belong to this date.
            file_date = os.path.basename(file_name).split('.')[1].split('_')[0] # a string like '20160105'
            utc_time_string = [t.strftime('%Y%m%d') for t in utc_times]
            idx = np.array([t == file_date for t in utc_time_string])
            if not np.all(idx):
                print('  %5i obs do not belong in %s'%((~idx).sum(), os.path.basename(file_name)))

            ret_dict['times'] = [datetime(*d) for d in fid.variables['time_components'][:][idx]]
            ret_dict['lat'] = fid.variables['latitude'][:][idx]
            ret_dict['lon'] = fid.variables['longitude'][:][idx]
            ret_dict['alt'] = fid.variables['altitude'][:][idx]
            ret_dict['co2'] = 1.0E6 * fid.variables['value'][:][idx]

            # For the CO2 error, we need the MDM mask
            mdm_mask = fid.variables['mdm'][:][idx].mask
            ret_dict['co2_err'] = fid.variables['mdm'][:][idx].data
            ret_dict['co2_err'][mdm_mask] = self.unassim_mdm

            # Parse the obspack_id to get site_id, etc.
            ret_dict['site_id'] = -999 * np.ones(len(ret_dict['co2']), np.int32)
            obspack_ids = [''.join(s) for s in fid.variables['obspack_id'][:][idx]]
            ret_dict['obspack_id'] = obspack_ids

            for i_obs, obspack_id in enumerate(obspack_ids):
                site_spec = obspack_id.split('~')[1].split('_')
                site_code = site_spec[1] # lef
                site_cat = site_spec[2]  # tower-insitu
                site_mod = site_spec[4]  # allvalid-396magl
                site_id = self.GetObsPackSiteID(site_cat, site_code)
                ret_dict['site_id'][i_obs] = site_id
                self.obspack_cats[site_cat][site_code]['n_obs'] += 1

                loc_dict = {}
                if site_cat in self.static_platforms:
                    loc_dict['static'] = True
                    loc_dict['latitude'] = ret_dict['lat'][i_obs]
                    loc_dict['longitude'] = ret_dict['lon'][i_obs]
                    loc_dict['altitude'] = ret_dict['alt'][i_obs]

                    stat_type = self.static_platform_types[site_cat]
                    loc_dict['code'] = site_code.upper()
                    loc_dict['type'] = stat_type
                    loc_dict['site_num'] = site_id

                    loc_dict['name'] = '_'.join(site_spec)
                    loc_dict['country'] = stat_type

                    # Add this site to the list of sites, if it's not there already
                    if not (site_code.upper(), stat_type) in self.station_name_list:
                        self.station_name_list.append((site_code.upper(), stat_type))

                else:
                    loc_dict['static'] = False

                self.obspack_cats[site_cat][site_code].update(loc_dict)

        return ret_dict

    def ConsolidateObs(self):
        write_dict = defaultdict(list)

        cur_date = self.StartDate
        while cur_date < self.EndDate:
            next_date = cur_date + timedelta(days=1)
            file_name = 'flask_input.' + cur_date.strftime('%Y%m%d_') + next_date.strftime('%Y%m%d.nc')
            for obspack_ver, obspack_dir in self.obspack_dirs.items():
                file_name = os.path.join(obspack_dir, file_name)

                if os.path.exists(file_name):
                    data_dict = self.ParseFile(file_name)
                    for key, value in data_dict.items():
                        write_dict[key].extend(value)

                else:
                    print(cur_date.strftime('No input file for %Y-%m-%d') + ' from obspack version ' + obspack_ver)

            cur_date = next_date

        # sort by time
        sort_order = np.argsort(write_dict['times'])
        for k,v in write_dict.items():
            write_dict[k] = np.array(v)[sort_order]

        n_obs = len(write_dict['co2'])
        write_dict['samp_strat'] = self.sampling_strategy * np.ones(n_obs, np.int16)

        # convert self.obspack_cats to a dictionary with site IDs as keys
        site_dict = self.reverseLookup()
        checkDir(self.site_id_save_file)
        with open(self.site_id_save_file, 'wb') as fid:
            pickle.dump(site_dict, fid, pickle.HIGHEST_PROTOCOL)

        self.writeStationFile()

        return write_dict

class ObsPack_umbrella(ObsPack_base):
    """
    A class for parsing ObsPack obs, for the case when we're getting obs solely from ObsPack, and not from CT2013.
    """
    def __init__(self, *args, **kwargs):
        super(ObsPack_umbrella, self).__init__(*args, **kwargs)
        # self.obspack_cats is a list like ['aircraft-pfp', 'aircraft-flask', 'shipboard-flask', ...]
        self.obspack_cats = OrderedDict.fromkeys(self.rcf.get('CO2.obspack.categories').split())
        for obspack_cat in self.obspack_cats.keys():
            # Read a list of (three-letter) site codes such as 'bgi bne car cma dnd esp etl ftl ...'
            self.obspack_cats[obspack_cat] = OrderedDict.fromkeys(self.rcf.get('CO2.obspack.%s.sites'%obspack_cat).split())

        self.sampling_error = OrderedDict.fromkeys(self.rcf.get('CO2.obspack.categories').split())
        for obspack_cat in self.sampling_error.keys():
            self.sampling_error[obspack_cat] = self.rcf.get('CO2.obspack.%s.sampling.error'%obspack_cat, 'float')

        # Apart from the rc keys read in by ObsPack.__init__, we also need the following
        self.accept_types = {}
        for obspack_cat in self.obspack_cats:
            key = 'CO2.obspack.%s.accept'%obspack_cat
            # For each category, such as 'aircraft-pfp', there will be a list of event types we will accept,
            # such as ['allvalid', 'representative', ...]
            self.accept_types[obspack_cat] = self.rcf.get(key, default='').split()

        # Some sites such as POC cruises and aircraft profiles need not be filtered by time of day, so get the site types that do
        self.tod_filter_site_types = self.rcf.get('CO2.obspack.time_of_day.subsample', default='').split()
        # For each of these sites, there should be a list of sites that do not need to be filtered
        self.allday_sites = {}
        for site_type in self.tod_filter_site_types:
            key = 'CO2.obspack.%s.all_day.sites'%site_type
            self.allday_sites[site_type] = self.rcf.get(key, default='').split()
        self.mountaintop_sites = self.rcf.get('CO2.obspack.mountaintop.sites', default='').split()

        # Sometimes we want to ignore the obs_flag set by ObsPack, because it relies on local time filtering not relevant to a model
        # They should be provided as a list of site_code:lab_code in the rc file.
        self.ignore_obs_flag = defaultdict(list)
        for cat in self.obspack_cats:
            key = 'CO2.obspack.%s.ignore.obs_flag'%cat
            ignore_obs_flag = self.rcf.get(key, default='').split()
            for site in ignore_obs_flag:
                atoms = site.split(':')
                site_code = atoms[0]
                lab_code = int(atoms[1])
                self.ignore_obs_flag[cat].append((site_code, lab_code))

        # For aircraft measurements, we sometimes need to check whether the lats and lons are correct, because GPS units
        # sometimes drop the minus signs for lats and lons.
        self.check_latlon_cats = self.rcf.get('CO2.obspack.check_latlon.categories', default='').split()
        self.aircraft_latlon_tol = self.rcf.get('CO2.obspack.check_latlon.tolerance', 'float', default=2.0)
        self.latlon_problem_sites = self.rcf.get('CO2.obspack.latlon.problem_sites', default='').split()

        # Some measurements need to be rejected. For each type of measurement (surface-flask, aircraft-pfp, etc.), they should
        # be provided as a list of site_code:lab_code in the rc file.
        self.reject_sites = defaultdict(list)
        for site_type in self.obspack_cats.keys():
            key = 'CO2.obspack.%s.reject_sites'%site_type
            reject_sites = self.rcf.get(key, default='').split()
            for site in reject_sites:
                atoms = site.split(':')
                site_code = atoms[0]
                lab_code = int(atoms[1])
                self.reject_sites[site_type].append((site_code, lab_code))

        # Some other sites need to be sampled but not assimilated
        self.unassim_sites = defaultdict(list)
        for site_type in self.obspack_cats.keys():
            key = 'CO2.obspack.%s.unassim_sites'%site_type
            unassim_sites = self.rcf.get(key, default='').split() # e.g., brz:20 discover-aq:428 korus-aq:428 seac4rs:428
            for site in unassim_sites:
                atoms = site.split(':')
                site_code = atoms[0]
                lab_code = int(atoms[1])
                self.unassim_sites[site_type].append((site_code, lab_code))

        # Some sites need to be time averaged
        self.timeavg_sites = defaultdict(list)
        for site_type in self.obspack_cats.keys():
            key = 'CO2.obspack.%s.time_avg.sites'%site_type
            sites = self.rcf.get(key, default='').split()
            for site in sites:
                atoms = site.split(':')
                site_code = atoms[0]
                lab_code = int(atoms[1])
                self.timeavg_sites[site_type].append((site_code, lab_code))

        # For sites classified as static platforms, we will output a continuous modeled time series
        self.static_platforms = self.rcf.get('CO2.obspack.static_platforms').split()
        # For the different static platforms, what are the types in the station list file?
        self.platform_types = {}
        for platform in self.obspack_cats.keys():
            key = 'CO2.obspack.%s.obs_type'%platform
            self.platform_types[platform] = self.rcf.get(key)

        # For ObsPack, keep track of which PI contributed data for which station
        self.stations_by_PI = defaultdict(list)

        # We need to keep track of the samples lost to the time of day filter
        self.lost_samples = {}

    def ConsolidateObs(self, **kwargs):
        new_site_dict = kwargs['new_site_dict'] if 'new_site_dict' in kwargs else True

        if not new_site_dict:
            self.site_id_dict = self.Load_prev_site_ids()
            if len(self.site_id_dict.keys()) == 0: # must be that previous periods had no observations
                self.latest_site_id = 1
            else:
                self.latest_site_id = max(self.site_id_dict.keys()) + 1

        all_files = []
        for obspack_ver, obspack_dir in self.obspack_dirs.items():
            new_files = glob(os.path.join(obspack_dir, 'co2_*.nc'))
            all_files.extend(new_files)
            self.log_message(self.point_obs_log_file, 'ObsPack release %s has %i files'%(obspack_ver, len(new_files)), True)
        all_files.sort(key=lambda x: os.path.basename(x))
        write_dict = defaultdict(list)

        # keep track of how many obs from each file
        # obs_from_file = OrderedDict()

        for file_name in all_files:
            # obs_from_file[file_name] = (0, 0, 0) # (total obs, obs assimilated, site id)

            file_wo_ext = os.path.splitext(os.path.basename(file_name))[0]
            site_code = os.path.basename(file_wo_ext).split('_')[1] # oxk, mlo, etc.
            site_cat  = os.path.basename(file_wo_ext).split('_')[2] # tower-insitu, surface-flask, etc.
            lab_code = int(os.path.basename(file_wo_ext).split('_')[3]) # 1 for NOAA, 6 for EC, etc.
            meas_type = os.path.basename(file_wo_ext).split('_')[4] # representative, afternoon-379magl, etc.

            # self.reject_sites[site_type] is a list of tuples (site_code, lab_code)
            if (site_code, lab_code) in self.reject_sites[site_cat]:
                continue

            if site_cat in self.obspack_cats and site_code in self.obspack_cats[site_cat]:
                # Certain tower sites have one obspack dataset per intake height. So we need to define accepted measurement types on a per-site
                # basis. So first check if an 'accepted type' is defined for this site. If not, use the global list self.accept_types[site_cat].
                rc_key = 'CO2.obspack.%s.accept.%s'%(site_cat, site_code)
                try:
                    accepted_types = self.rcf.get(rc_key).split()
                except KeyError:
                    accepted_types = self.accept_types[site_cat]

                if meas_type in accepted_types:
                    try:
                        ret_dict = self.parseFile(file_name)
                    except:
                        self.log_message(self.point_obs_log_file, "Error processing %s"%file_name, True)
                        raise

                    if len(ret_dict.keys()) == 0:
                        continue

                    # Is this site in the list of sites that should not be assimilated?
                    if (site_code, lab_code) in self.unassim_sites[site_cat]:
                        junk_mdm = self.unassim_mdm * np.ones(len(ret_dict['co2_err']), np.float64)
                        ret_dict['co2_err'][:] = junk_mdm
                        print('%s Not assimilating %s by setting MDM of %i obs to %.4g'%(
                            self.pre_chars['err'], os.path.basename(file_name), len(junk_mdm), self.unassim_mdm))

                    for key, value in ret_dict.items():
                        write_dict[key].extend(value)

                    # obs_from_file[file_name] = (len(ret_dict['co2']), (ret_dict['co2_err'] < self.unassim_mdm/2.0).sum(), ret_dict['site_id'][0])

        # At this point, write_dict has the keys 'times', 'co2', 'co2_err', 'samp_strat', 'lat', 'alt', 'lon', 'obspack_id', 'site_id'

        # now write out the dictionary of site codes, etc.
        self.writeSiteIDFile(self.site_id_save_file, self.site_id_dict)

        self.writeStationFile()

        # sort by time and put into dictionary
        sort_order = np.argsort(write_dict['times'])
        for k, v in write_dict.items():
            write_dict[k] = np.array(v)[sort_order]

        return write_dict

    def parseFile(self, file_name):
        site_code = os.path.basename(file_name).split('_')[1] # such as 'drp'
        site_cat = os.path.basename(file_name).split('_')[2]  # such as 'shipboard-flask'
        site_lab = int(os.path.basename(file_name).split('_')[3])  # such as 6 for Environment Canada, 1 for NOAA

        ret_dict = {}

        with my_Dataset(file_name, 'r') as fid:
            # # debug: print filename if temporal frequency is higher than 1/hour
            # nobs = len(fid.dimensions['obs'])
            # times = fid.variables['time'][:].astype(np.float64) # seconds
            # time_interval = (times.max() - times.min())/60.0/(nobs-1.0) # minutes
            # if time_interval < 60.0:
                # print '        **** %s : %.2f'%(os.path.basename(file_name), time_interval)
            # # end debug
            # Filter 1: take only those obs which fall within the assimilation window
            epoch_seconds = np.array(fid.variables['time'][:], dtype='timedelta64[s]')
            utc_times = np.datetime64('1970-01-01') + epoch_seconds
            time_idx = np.logical_and(utc_times >= self.StartTime, utc_times <= self.EndTime)

            # From now on, all variables will be read with this time_idx
            n_obs = time_idx.sum()
            if n_obs == 0:
                return ret_dict

            abbr_fname = os.path.sep.join(file_name.split(os.path.sep)[-4:])
            self.log_message(self.point_obs_log_file, 'Parsing .../%s'%abbr_fname, True)

            # Filter 2: filter by QC flag if required
            if self.rcf.get('CO2.obspack.filter_by_obs_flag', 'bool', default=True):
                if (site_code, site_lab) in self.ignore_obs_flag[site_cat]:
                    idx = np.ones(len(fid.dimensions['obs']), bool)
                    idx[:] = True
                else:
                    idx = fid.variables['obs_flag'][:] == 1
                time_idx = np.logical_and(time_idx, idx)

            # Filter 3: Catch NaNs in some variables that absolutely should not have NaNs
            for var_name in ['value', 'latitude', 'longitude', 'altitude']:
                x_ = fid.variables[var_name][:]
                nan_idx = np.logical_or(np.isnan(x_), np.isinf(x_))
                if nan_idx.sum() > 0:
                    self.log_message(self.point_obs_log_file, 'File %s has NaN or Inf in some critical variable'%abbr_fname, True)
                    time_idx = np.logical_and(time_idx, ~nan_idx)

            # Filter 4: filter by custom ranges of variables defined in the rc file
            subselect_key = 'CO2.obspack.%s.%s.subselect'%(site_cat.lower(), site_code.lower())
            try:
                values = self.rcf.get(subselect_key).split(';')
                for value in values:
                    var_name, lo, hi = value.split(',')
                    var_name = var_name.strip() ; lo = float(lo) ; hi = float(hi)
                    filter_var = fid.variables[var_name][:]
                    if filter_var.dtype == 'S1':
                        if isinstance(filter_var, np.ma.masked_array):
                            filter_var = filter_var.data
                        filter_var = np.array([float(''.join(s)) for s in filter_var])
                    add_idx = np.logical_and(filter_var > lo, filter_var < hi)
                    time_idx = np.logical_and(time_idx, add_idx)
                    print('** Of %i obs in file %s, %i filtered out due to key %s : %s'%(len(add_idx), os.path.basename(file_name), len(add_idx)-add_idx.sum(), subselect_key, value))
            except KeyError:
                pass

            # Read the latitude, longitude and altitude here, and subset the times
            latitude = fid.variables['latitude'][:][time_idx]
            longitude = fid.variables['longitude'][:][time_idx]
            altitude = fid.variables['altitude'][:][time_idx]
            utc_times = utc_times[time_idx]

            # Read the CO2 value
            co2 = 1.0E6 * fid.variables['value'][:][time_idx] # ppm

            if self.rcf.get('CO2.obspack.use.ct_assim_choices', 'bool', default=False):
                # Does this file have a CT_assim variable? If so, then the MDM is CT_MDM. If not, then the MDM is unassim_mdm
                if 'CT_assim' in fid.variables:
                    ct_assim = fid.variables['CT_assim'][:][time_idx]
                    idx = (ct_assim == 1)
                    mdm = 1.0E6 * fid.variables['CT_MDM'][:][time_idx]
                    if isinstance(mdm, np.ma.MaskedArray):
                        # Check whether CT_assim is 1 for any masked element
                        masked_elements = mdm.mask
                        if np.any(ct_assim[masked_elements] == 1):
                            count_problem = (ct_assim[masked_elements] == 1).sum()
                            self.log_message(self.point_obs_log_file, "In %s, at least %i obs with CT_assim 1 have invalid CT_mdm"%(file_name, count_problem), True)
                            raise RuntimeError
                        # convert to a non-masked array
                        mdm.data[masked_elements] = self.unassim_mdm
                        mdm = mdm.data
                    mdm[~idx] = self.unassim_mdm
                else:
                    mdm = np.zeros(n_obs, np.float64)
                    mdm[:] = self.unassim_mdm
                    ct_assim = np.zeros(n_obs, dtype=np.int32)
                    self.log_message(self.point_obs_log_file, '**** Not assimilating any data from %s'%abbr_fname, True)
            else:
                mdm = 1.0E6 * fid.variables['value_unc'][:][time_idx]

            # For aircraft measurements, we sometimes need to check whether the lats and lons are correct, because GPS units
            # sometimes drop the minus signs for lats and lons.
            if site_cat in self.check_latlon_cats:
                site_lat = fid.site_latitude
                site_lon = fid.site_longitude
                if abs(site_lat) < 100.0 and abs(site_lon) < 200.0:
                    # a profile site, makes sens to check
                    latlon_ok = np.logical_and.reduce((
                        latitude >= site_lat - self.aircraft_latlon_tol, latitude <= site_lat + self.aircraft_latlon_tol,
                        longitude >= site_lon - self.aircraft_latlon_tol, longitude <= site_lon + self.aircraft_latlon_tol,
                        ))
                    # print if some obs fail this test, however do not try to correct the errant obs
                    if not np.all(latlon_ok):
                        print('[%s] :: %i obs are not within latlon tolerance of site location'%(os.path.basename(file_name), (~latlon_ok).sum()))
                        print('    site latitude is %.2f, longitude is %.2f'%(site_lat, site_lon))
                        print('    sample latitude goes from %.2f to %.2f, longitude goes from %.2f to %.2f'%(latitude.min(), latitude.max(), longitude.min(), longitude.max()))
                        if site_code in self.latlon_problem_sites:
                            latitude[~latlon_idx] = site_lat
                            longitude[~latlon_idx] = site_lon
                            print('    set %i latitudes to %.2f and longitudes to %.2f'%((~latlon_idx).sum(), site_lat, site_lon))

            # After this point, we will (a) time average obs that are too frequent, and (b) kick out obs outside of an allowed local time window.
            # Before that, we need to read in all the arrays we need from the file, because of the time averaging step.
            latitude = latitude[idx]
            longitude = longitude[idx]
            altitude = altitude[idx]
            utc_times = utc_times[idx]
            co2 = 1.0E6 * fid.variables['value'][:][idx] # ppm
            obspack_ids = np.array([''.join(s) for s in fid.variables['obspack_id'][:][idx].data]) # obspack_id in obspack is a masked array

            # Time averaging, if required
            if (site_code, site_lab) in self.timeavg_sites[site_cat]:
                n_obs_prev = len(latitude)
                data = np.zeros((n_obs_prev, 4), np.float64)
                data[:,0] = latitude
                data[:,1] = longitude
                data[:,2] = altitude
                data[:,3] = co2
                utc_times, mean_data, std_data, _, _, _ = self.timeAverage(utc_times, data, chunk='hour', error='std', min_samples=1)
                latitude = mean_data[:,0]
                longitude = mean_data[:,1]
                altitude = mean_data[:,2]
                co2 = mean_data[:,3]
                n_obs = len(co2)
                obspack_ids = np.array(['']*n_obs)
                mdm = np.maximum(self.sampling_error[site_cat], std_data[:,3])
                print('**** %s :: %i obs time averaged to %i'%(os.path.basename(file_name), n_obs_prev, n_obs))
            else:
                mdm = self.sampling_error[site_cat] * np.ones(n_obs, np.float64)

            # Filter by local time, if needed. The obs that we do not assimilate, we will simulate. This is different from what we used to do.
            # Previously, we used to kick out obs completely if they did not fall within the allowed local time window.
            if site_cat in self.tod_filter_site_types: # Do not assimilate measurements at any time of day
                if site_code in self.allday_sites[site_cat]: # Accept measurements at any time of day
                    add_idx = np.ones(n_obs, bool)
                    add_idx[:] = True
                elif site_code in self.mountaintop_sites:
                    # For mountaintop sites, accept measurements from 0:00 to 07:00 local solar time
                    add_idx = self.filter_by_local_time(utc_times, longitude, 'night')
                else:
                    # For all other sites, accept measurements from 11:00 to 17:00 local solar time
                    add_idx = self.filter_by_local_time(utc_times, longitude, 'afternoon')

                n_new = add_idx.sum()
                if n_new < n_obs:
                    mdm[~add_idx] = self.unassim_mdm
                    self.lost_samples[os.path.basename(file_name)] = (n_obs, n_new, 100.0*(n_obs-n_new)/n_obs)
                    print('* %s :: %i of %i samples (%.1f%%) not assimilated due to local time filtering'%(os.path.basename(file_name), n_obs-n_new, n_obs, 100.0*(n_obs-n_new)/n_obs))

            ret_dict['times'] = utc_times
            ret_dict['co2'] = co2
            ret_dict['co2_err'] = mdm
            ret_dict['lat'] = latitude
            ret_dict['alt'] = altitude
            ret_dict['lon'] = longitude
            ret_dict['obspack_id'] = obspack_ids

            ret_dict['samp_strat'] = self.sampling_strategy * np.ones(n_obs, np.int16)

            site_found, site_id = self.LookupSiteID(filename=os.path.basename(file_name))
            if not site_found:
                site_id = self.latest_site_id
                self.latest_site_id = self.latest_site_id + 1

            ret_dict['site_id'] = site_id * np.ones(n_obs, np.int32)

            # Also, define a list of keys to read in for each station
            site_info_tocopy = {}
            map_key = self.rcf.get('CO2.obspack.site.metadata').split()
            for key_tuple in map_key:
                shortname,longname = key_tuple.split(',')
                site_info_tocopy[shortname] = longname # e.g., self.site_info_tocopy['lon'] = 'site_longitude'

            loc_dict = {}
            loc_dict['n_obs'] = n_obs
            loc_dict['nobs'] = n_obs

            for shortname,longname in site_info_tocopy.items():
                try:
                    loc_dict[shortname] = getattr(fid, longname)
                except AttributeError:
                    self.log_message(self.point_obs_log_file, 'File %s does not have attribute %s'%(file_name, longname), True)
            # construct the site name from site name and country
            try:
                country = getattr(fid, 'site_country')
                site_name = getattr(fid, 'site_name')
                loc_dict['name'] = '%s (%s)'%(site_name, country)
            except AttributeError:
                loc_dict['name'] = getattr(fid, 'site_name')

            stat_type = self.platform_types[site_cat]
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

            if not site_found:
                self.site_id_dict[site_id] = loc_dict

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
                pi_site_name = getattr(fid, 'site_name')
                pi_site_code = getattr(fid, 'site_code')
                pi_key = '%s (%s)'%(pi_name, pi_email)
                pi_value = '%s (%s)'%(pi_site_name, pi_site_code)
                self.stations_by_PI[pi_key].append(pi_value)

        return ret_dict

    def __call__(self, **kwargs):
        write_dict = self.ConsolidateObs(**kwargs)
        n_obs = len(write_dict['co2'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = write_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = write_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['co2_err'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('comment', 'These data will not be assimilated')]
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in write_dict['times']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = write_dict['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = write_dict['site_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['obspack_id'] = write_dict['obspack_id']
        self.PointObservation[self.tracer]['variable_shapes']['obspack_id'] = ('id',)

        self.PointObservation[self.tracer]['event_num'] = write_dict['event_num']
        self.PointObservation[self.tracer]['variable_shapes']['event_num'] = ('id',)

        # if self.add_gatti:
            # # Add the site IDs for Gatti's sites to the comment
            # gatti_co_strings = []
            # site_list = self.rcf.get('gatti.co2.profile.sites').split()
            # site_offset = self.rcf.get('gatti.co2.site_id.offset', 'int')
            # for i_site, site_code in enumerate(site_list):
                # gatti_co_strings.append('%i => %s'%(site_offset-i_site, site_code.upper()))
            # gatti_co_string = ', '.join(gatti_co_strings)
            # self.PointObservation[self.tracer]['variable_attrs']['station_id'] = [('Gatti_site_indices', gatti_co_string)]

        # Add the list of PIs as attributes
        for i_pi, (pi_name, pi_stations) in enumerate(self.stations_by_PI.items()):
            pi_stations = list(set(pi_stations))
            attr_name = 'ObsPack_PI_%03i'%(i_pi+1)
            attr_value = pi_name
            self.PointObservation[self.tracer]['attr_dict'][attr_name] = attr_value
            attr_name = 'ObsPack_PI_%03i_stations'%(i_pi+1)
            attr_value = ', '.join(pi_stations)
            self.PointObservation[self.tracer]['attr_dict'][attr_name] = attr_value

class ObsPack_SB_Selection(ObsPack_base):

    def __init__(self, *args, **kwargs):
        super(ObsPack_SB_Selection, self).__init__(*args, **kwargs)
        # we don't need everything that's done in ObsPack_umbrella.__init__, but we need some of those
        # For sites classified as static platforms, we will output a continuous modeled time series
        self.static_platforms = self.rcf.get('%s.obspack.static_platforms'%self.tracer).split()
        # For ObsPack, keep track of which PI contributed data for which station
        self.stations_by_PI = defaultdict(list)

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
            new_files = glob(os.path.join(obspack_dir, 'co2_*.nc'))
            new_files.sort(key=lambda x: os.path.basename(x))
            obspack_files_by_release[obspack_ver] = new_files
            selection_file = self.rcf.get('%s.obspack.selection.%s'%(self.tracer, obspack_ver))
            with open(selection_file, 'r') as fid:
                all_lines = fid.readlines()
                all_lines = all_lines[1:] # reject header
                selection_criteria[obspack_ver] = {}
                for line in all_lines:
                    atoms = [s.strip() for s in line.split(',')]
                    fname = atoms[0]
                    selection_criteria[obspack_ver][fname] = {
                        'assim_night': bool(int(atoms[1])),
                        'assim_day': bool(int(atoms[2])),
                        }
                    if len(atoms) > 3 and len(atoms[3]) > 0:
                        selection_criteria[obspack_ver][fname]['min_alt'] = float(atoms[3])
                    if len(atoms) > 4 and len(atoms[4]) > 0:
                        selection_criteria[obspack_ver][fname]['nominal_err'] = float(atoms[4])
                    if len(atoms) > 5 and len(atoms[5]) > 0:
                        selection_criteria[obspack_ver][fname]['time_avg'] = atoms[5]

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
                ret_dict = self.parseFile(file_name, selection_criteria[obspack_ver][bname])

                if len(ret_dict.keys()) == 0:
                        continue

                for key, value in ret_dict.items():
                    write_dict[key].extend(value)

                obs_from_file[file_name] = (len(ret_dict['co2']), (ret_dict['co2_err'] < self.unassim_mdm/2.0).sum(), ret_dict['site_id'][0])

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

        site_cat = os.path.basename(file_name).split('_')[2]  # such as 'shipboard-flask', will be used later
        abbr_fname = os.path.sep.join(file_name.split(os.path.sep)[-4:])

        with my_Dataset(file_name, 'r') as fid:
            utc_times = np.array([datetime(1970,1,1) + timedelta(seconds=int(d)) for d in fid.variables['time'][:]])
            time_idx = np.logical_and(utc_times >= self.StartTime, utc_times <= self.EndTime)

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

            # Also catch negative CO2 values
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
            utc_times = utc_times[time_idx]

            # Read the CO2 value
            co2 = 1.0E6 * fid.variables['value'][:][time_idx] # ppm

            # And the uncertainty
            if value_unc_varname is not None:
                mdm = 1.0E6 * fid.variables[value_unc_varname][:][time_idx]
                if isinstance(mdm, np.ma.MaskedArray):
                    if mdm.mask.sum() > 0:
                        self.log_message(
                            self.point_obs_log_file,
                            '%s Filling %i masked %s in %s'%(self.pre_chars['warn'], mdm.mask.sum(), value_unc_varname, abbr_fname),
                            True)
                    mdm = mdm.filled(self.unassim_mdm)
                # in case we're using 'value_std_dev', check if the stddev is too low
                if value_unc_varname == 'value_std_dev':
                    stddev_min = self.rcf.get('CO2.obspack.value_std_dev.min', 'float')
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

            # is there a minimum altitude specified for assimilation?
            if 'min_alt' in select_dict:
                assim_idx = np.logical_and(assim_idx, altitude >= select_dict['min_alt'])

            # Filter by custom ranges of variables defined in the rc file
            subselect_key = 'CO2.obspack.%s.subselect'%(os.path.basename(file_name))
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
                    '%s %i obs from %s rejected by day/night filtering'%(self.pre_chars['warn'], (~add_idx).sum(), abbr_fname),
                    True)

            if assim_idx.sum() < len(assim_idx):
                mdm[~assim_idx] = self.unassim_mdm

            # Is there a minimum MDM for this category?
            min_mdm_key = 'CO2.obspack.%s.min.mdm'%site_cat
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
            obspack_ids = np.array([''.join(s) for s in fid.variables['obspack_id'][:][time_idx].data]) # obspack_id in obspack is a masked array

            # keep track of CT_assim and CT_MDM for reference, although we do not use them
            try:
                ct_assim = fid.variables['CT_assim'][:][time_idx]
                ct_mdm = fid.variables['CT_MDM'][:][time_idx]
            except KeyError:
                ct_assim = 3 * np.ones(n_obs, np.int8) # make up something that is not there otherwise
                ct_mdm = self.unassim_mdm * np.ones(len(co2), np.float32)

            # At this point, decide whether we need to time average the obs. This may apply for some in situ obs. E.g., NIES
            # shipboard in situ obs are reported in 10 minute bins, while we want to use hourly averages.
            if 'time_avg' in select_dict:
                if 'nominal_err' not in select_dict:
                    raise RuntimeError('Must specify nominal error if averaging is needed')

                # separately average assimilated and non-assimilated obs
                avg_time = [] ; avg_co2 = [] ; avg_co2_err = []
                avg_lat = [] ; avg_lon = [] ; avg_alt = []
                indices = [mdm < self.unassim_mdm/2.0, mdm > self.unassim_mdm/2.0]
                modes = ['assim', 'simul']

                for idx, mode in zip(indices, modes):
                    if idx.sum() == 0:
                        continue

                    # convert time to decimal in order to average
                    epoch_seconds = np.array([(d-datetime(1970,1,1)).total_seconds() for d in utc_times[idx]])
                    _, epoch_seconds_avg, _, num_samples, digitized, bin_indices = self.timeAverage(
                        utc_times[idx], epoch_seconds, select_dict['time_avg'], min_samples=1)
                    avg_time.extend([datetime(1970,1,1)+timedelta(seconds=s) for s in epoch_seconds_avg])

                    # average lats/lons/etc
                    _, dum1_, dum2_, _, _, _ = self.timeAverage(
                        utc_times[idx], co2[idx], select_dict['time_avg'], min_samples=1, digitized=digitized, bin_indices=bin_indices)
                    avg_co2.extend(list(dum1_))
                    if mode == 'assim':
                        dum2_ = np.where(dum2_ < select_dict['nominal_err'], select_dict['nominal_err'], dum2_)
                        avg_co2_err.extend(list(dum2_))
                        self.log_message(self.point_obs_log_file,
                            '%s Averaged %i assimilated obs to %i from .../%s'%(
                                self.pre_chars['succ'], num_assim, len(dum1_), abbr_fname), True)
                    elif mode == 'simul':
                        avg_co2_err.extend([self.unassim_mdm]*len(dum1_))
                        self.log_message(self.point_obs_log_file,
                            '%s Averaged %i simulated obs to %i from .../%s'%(
                                self.pre_chars['stat'], num_simul, len(dum1_), abbr_fname), True)

                    _, dum1_, _, _, _, _ = self.timeAverage(
                        utc_times[idx], latitude[idx], select_dict['time_avg'], min_samples=1, digitized=digitized, bin_indices=bin_indices)
                    avg_lat.extend(list(dum1_))

                    _, dum1_, _, _, _, _ = self.timeAverage(
                        utc_times[idx], longitude[idx], select_dict['time_avg'], min_samples=1, digitized=digitized, bin_indices=bin_indices)
                    avg_lon.extend(list(dum1_))

                    _, dum1_, _, _, _, _ = self.timeAverage(
                        utc_times[idx], altitude[idx], select_dict['time_avg'], min_samples=1, digitized=digitized, bin_indices=bin_indices)
                    avg_alt.extend(list(dum1_))

                # now overwrite the relevant quantities with the averages
                utc_times = np.array(avg_time)
                co2 = np.array(avg_co2)
                mdm = np.array(avg_co2_err)
                latitude = np.array(avg_lat)
                longitude = np.array(avg_lon)
                altitude = np.array(avg_alt)
                n_obs = len(utc_times)
                # some junk to satisfy other routines
                obspack_ids = ['does_not_make_sense_for_averaged_obs']*n_obs
                ct_assim = [5]*n_obs
                ct_mdm = [-1.0E10]*n_obs

            ret_dict['times'] = utc_times
            ret_dict['co2'] = co2
            ret_dict['co2_err'] = mdm
            ret_dict['lat'] = latitude
            ret_dict['alt'] = altitude
            ret_dict['lon'] = longitude
            ret_dict['obspack_id'] = obspack_ids

            ret_dict['samp_strat'] = self.sampling_strategy * np.ones(n_obs, np.int16)

            ret_dict['CT_assim'] = ct_assim
            ret_dict['CT_MDM'] = ct_mdm

            site_found, site_id = self.LookupSiteID(filename=os.path.basename(file_name))
            if not site_found:
                site_id = self.latest_site_id
                self.latest_site_id = self.latest_site_id + 1

            ret_dict['site_id'] = site_id * np.ones(n_obs, np.int32)

            # Also, define a list of keys to read in for each station
            site_info_tocopy = {}
            map_key = self.rcf.get('CO2.obspack.site.metadata').split()
            for key_tuple in map_key:
                shortname,longname = key_tuple.split(',')
                site_info_tocopy[shortname] = longname # e.g., self.site_info_tocopy['lon'] = 'site_longitude'

            loc_dict = {}
            loc_dict['n_obs'] = n_obs
            loc_dict['nobs'] = n_obs

            for shortname,longname in site_info_tocopy.items():
                try:
                    loc_dict[shortname] = getattr(fid, longname)
                except AttributeError:
                    self.log_message(
                        self.point_obs_log_file, '%s File %s does not have attribute %s'%(self.pre_chars['warn'], file_name, longname), True)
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
            stat_type = self.rcf.get('CO2.obspack.%s.obs_type'%site_cat).upper()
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

            if not site_found:
                self.site_id_dict[site_id] = loc_dict
            #self.obspack_cats[site_cat][site_code].update(loc_dict)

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
        n_obs = len(write_dict['co2'])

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

        self.PointObservation[self.tracer]['lon'] = write_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['co2_err'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('comment', 'These data will not be assimilated')]
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['CT_assim'] = np.array(write_dict['CT_assim'], dtype=np.int8)
        self.PointObservation[self.tracer]['variable_shapes']['CT_assim'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['CT_assim'] = [('comment', 'This choice is not respected for assimilation, rather it is carried forward for comparison to CarbonTracker')]

        self.PointObservation[self.tracer]['CT_MDM'] = np.array(write_dict['CT_MDM'], dtype=np.float32)
        self.PointObservation[self.tracer]['variable_shapes']['CT_MDM'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in write_dict['times']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = np.array(write_dict['samp_strat'], dtype=np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = np.array(write_dict['site_id'], dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['obspack_id'] = write_dict['obspack_id']
        self.PointObservation[self.tracer]['variable_shapes']['obspack_id'] = ('id',)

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

class ObsPack_RECCAP2(ObsPack_umbrella):

    def __init__(self, *args, **kwargs):
        super(ObsPack_RECCAP2, self).__init__(*args, **kwargs)

    def parseFile(self, file_name):
        site_code = os.path.basename(file_name).split('_')[1] # such as 'drp'
        site_cat = os.path.basename(file_name).split('_')[2]  # such as 'shipboard-flask'
        site_lab = int(os.path.basename(file_name).split('_')[3])  # such as 6 for Environment Canada, 1 for NOAA

        dir_name = os.path.dirname(file_name)
        obspack_release = dir_name.split(os.path.sep)[-3]
        if not obspack_release.startswith('obspack_co2'):
            raise RuntimeError("Cannot parse %s to figure out obspack release"%file_name)

        ret_dict = {}

        with my_Dataset(file_name, 'r') as fid:
            # Filter 1: take only those obs which fall within the assimilation window
            utc_times = np.array([datetime(*d) for d in fid.variables['time_components'][:]])
            time_idx = np.logical_and(utc_times >= self.StartTime, utc_times <= self.EndTime)

            # Filter 2: Catch NaNs in some variables that absolutely should not have NaNs
            for var_name in ['value', 'latitude', 'longitude', 'altitude']:
                x_ = fid.variables[var_name][:]
                nan_idx = np.logical_or(np.isnan(x_), np.isinf(x_))
                if nan_idx.sum() > 0:
                    print('File %s has NaN or Inf in some critical variable'%(os.path.basename(file_name)))
                    time_idx = np.logical_and(time_idx, ~nan_idx)

            # From now on, all variables will be read with this time_idx
            n_obs = time_idx.sum()
            if n_obs == 0:
                return ret_dict

            abbr_fname = os.path.sep.join(file_name.split(os.path.sep)[-4:])
            print('Parsing .../%s'%abbr_fname)

            # Read the latitude, longitude and altitude here, and subset the times
            latitude = fid.variables['latitude'][:][time_idx]
            longitude = fid.variables['longitude'][:][time_idx]
            altitude = fid.variables['altitude'][:][time_idx]
            utc_times = utc_times[time_idx]

            # Read the CO2 value
            co2 = 1.0E6 * fid.variables['value'][:][time_idx] # ppm

            # Does this file have a CT_assim variable? If so, then the MDM is CT_MDM. If not, then the MDM is unassim_mdm
            if 'CT_assim' in fid.variables:
                ct_assim = fid.variables['CT_assim'][:][time_idx]
                idx = (ct_assim == 1)
                mdm = 1.0E6 * fid.variables['CT_MDM'][:][time_idx]
                if isinstance(mdm, np.ma.MaskedArray):
                    # Check whether CT_assim is 1 for any masked element
                    masked_elements = mdm.mask
                    if np.any(ct_assim[masked_elements] == 1):
                        count_problem = (ct_assim[masked_elements] == 1).sum()
                        print("In %s, at least %i obs with CT_assim 1 have invalid CT_mdm"%(file_name, count_problem))
                        raise RuntimeError
                    # conver to a non-masked array
                    mdm.data[masked_elements] = self.unassim_mdm
                    mdm = mdm.data
                mdm[~idx] = self.unassim_mdm
            else:
                additional_obspacks = self.rcf.get('CO2.obspack.additional.assimilate', default='').split()
                if obspack_release in additional_obspacks:
                    # first, filter by obs_flag or qcflag
                    if 'qcflag' in fid.variables:
                        qcflag = fid.variables['qcflag'][:][time_idx]
                        if isinstance(qcflag[0,0], np.string_):
                            idx = np.logical_and(qcflag[:,0] == '.', qcflag[:,1] == '.')
                        elif isinstance(qcflag[0,0], np.bytes_):
                            idx = np.logical_and(qcflag[:,0] == b'.', qcflag[:,1] == b'.')
                        else:
                            raise ValueError('Unknown type %s of qcflag in %s'%(type(qcflag[0,0]), file_name))
                    else:
                        obs_flag = fid.variables['obs_flag'][:][time_idx]
                        idx = (obs_flag == 1)
                    # next, filter by local time
                    if site_cat in self.tod_filter_site_types: # Do not assimilate measurements at any time of day
                        if site_code in self.allday_sites[site_cat]: # Accept measurements at any time of day
                            tod_idx = np.ones(n_obs, bool)
                            tod_idx[:] = True
                        elif site_code in self.mountaintop_sites:
                            # For mountaintop sites, accept measurements from 0:00 to 07:00 local solar time
                            tod_idx = self.filter_by_local_time(utc_times, longitude, 'night')
                        else:
                            # For all other sites, accept measurements from 11:00 to 17:00 local solar time
                            tod_idx = self.filter_by_local_time(utc_times, longitude, 'afternoon')
                        idx = np.logical_and(idx, tod_idx)
                    # what is the nominal measurement error?
                    rc_key = 'CO2.obspack.%s.sampling.error'%site_cat
                    nominal_error = self.rcf.get(rc_key, 'float')
                    # overwrite the error for this specific obspack?
                    rc_key = 'CO2.obspack.%s.error.%s'%(site_cat, obspack_release)
                    nominal_error = self.rcf.get(rc_key, 'float', default=nominal_error)
                    # overwrite the error for this specific obspack *and* site?
                    rc_key = 'CO2.obspack.%s.error.%s.%s'%(site_cat, obspack_release, site_code)
                    nominal_error = self.rcf.get(rc_key, 'float', default=nominal_error)
                    # now assign this error
                    mdm = nominal_error * np.ones(n_obs, np.float64)
                    mdm[~idx] = self.unassim_mdm
                    ct_assim = np.where(idx, 1, 0).astype(np.int32)
                else:
                    mdm = np.zeros(n_obs, np.float64)
                    mdm[:] = self.unassim_mdm
                    ct_assim = np.zeros(n_obs, dtype=np.int32)

            # Read the obspack IDs
            obspack_ids = np.array([''.join(s) for s in fid.variables['obspack_id'][:][time_idx].data]) # obspack_id in obspack is a masked array

            ret_dict['times'] = utc_times
            ret_dict['co2'] = co2
            ret_dict['co2_err'] = mdm
            ret_dict['lat'] = latitude
            ret_dict['alt'] = altitude
            ret_dict['lon'] = longitude
            ret_dict['obspack_id'] = obspack_ids
            ret_dict['CT_assim'] = ct_assim

            ret_dict['samp_strat'] = self.sampling_strategy * np.ones(n_obs, np.int16)

            site_found, site_id = self.LookupSiteID(filename=os.path.basename(file_name))
            if not site_found:
                site_id = self.latest_site_id
                self.latest_site_id = self.latest_site_id + 1

            ret_dict['site_id'] = site_id * np.ones(n_obs, np.int32)

            # Also, define a list of keys to read in for each station
            site_info_tocopy = {}
            map_key = self.rcf.get('CO2.obspack.site.metadata').split()
            for key_tuple in map_key:
                shortname,longname = key_tuple.split(',')
                site_info_tocopy[shortname] = longname # e.g., self.site_info_tocopy['lon'] = 'site_longitude'

            loc_dict = {}
            loc_dict['n_obs'] = n_obs
            loc_dict['nobs'] = n_obs

            for shortname,longname in site_info_tocopy.items():
                try:
                    loc_dict[shortname] = getattr(fid, longname)
                except AttributeError:
                    sys.stderr.write('File %s does not have attribute %s\n'%(file_name, longname))
            # construct the site name from site name and country
            try:
                country = getattr(fid, 'site_country')
                site_name = getattr(fid, 'site_name')
                loc_dict['name'] = '%s (%s)'%(site_name, country)
            except AttributeError:
                loc_dict['name'] = getattr(fid, 'site_name')

            stat_type = self.platform_types[site_cat]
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

            if not site_found:
                self.site_id_dict[site_id] = loc_dict
            #self.obspack_cats[site_cat][site_code].update(loc_dict)

            # Store the PI's name and email
            pi_name = getattr(fid, 'provider_1_name')
            pi_email = getattr(fid, 'provider_1_email')
            pi_site_name = getattr(fid, 'site_name')
            pi_site_code = getattr(fid, 'site_code')
            pi_key = '%s (%s)'%(pi_name, pi_email)
            pi_value = '%s (%s)'%(pi_site_name, pi_site_code)
            self.stations_by_PI[pi_key].append(pi_value)

        return ret_dict

    def __call__(self, **kwargs):
        write_dict = self.ConsolidateObs(**kwargs)
        n_obs = len(write_dict['co2'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = write_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = write_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['co2_err'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('comment', 'These data will not be assimilated')]
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['CT_assim'] = write_dict['CT_assim'].astype(np.int8)
        self.PointObservation[self.tracer]['variable_shapes']['CT_assim'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in write_dict['times']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = write_dict['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = write_dict['site_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['obspack_id'] = write_dict['obspack_id']
        self.PointObservation[self.tracer]['variable_shapes']['obspack_id'] = ('id',)

        # Add the list of PIs as attributes
        for i_pi, (pi_name, pi_stations) in enumerate(self.stations_by_PI.items()):
            pi_stations = list(set(pi_stations))
            attr_name = 'ObsPack_PI_%03i'%(i_pi+1)
            attr_value = pi_name
            self.PointObservation[self.tracer]['attr_dict'][attr_name] = attr_value
            attr_name = 'ObsPack_PI_%03i_stations'%(i_pi+1)
            attr_value = ', '.join(pi_stations)
            self.PointObservation[self.tracer]['attr_dict'][attr_name] = attr_value

class ObsPack_OCO2_MIP_2019(ObsPack_umbrella):

    def __init__(self, *args, **kwargs):
        super(ObsPack_OCO2_MIP_2019, self).__init__(*args, **kwargs)

    def parseFile(self, file_name):
        site_code = os.path.basename(file_name).split('_')[1] # such as 'drp'
        site_cat = os.path.basename(file_name).split('_')[2]  # such as 'shipboard-flask'
        site_lab = int(os.path.basename(file_name).split('_')[3])  # such as 6 for Environment Canada, 1 for NOAA

        # should we use CT_assim to dictate our assimilation choices?
        use_ct_assim_choices = self.rcf.get('CO2.obspack.use.ct_assim_choices', 'bool', default=True)

        ret_dict = {}

        with my_Dataset(file_name, 'r') as fid:
            # # debug: print filename if temporal frequency is higher than 1/hour
            # nobs = len(fid.dimensions['obs'])
            # times = fid.variables['time'][:].astype(np.float64) # seconds
            # time_interval = (times.max() - times.min())/60.0/(nobs-1.0) # minutes
            # if time_interval < 60.0:
                # print '        **** %s : %.2f'%(os.path.basename(file_name), time_interval)
            # # end debug
            # Filter 1: take only those obs which fall within the assimilation window
            # epoch_seconds = np.array(fid.variables['time'][:], dtype='timedelta64[s]')
            # utc_times = np.datetime64('1970-01-01') + epoch_seconds
            utc_times = np.array([datetime(1970,1,1) + timedelta(seconds=int(d)) for d in fid.variables['time'][:]])
            time_idx = np.logical_and(utc_times >= self.StartTime, utc_times <= self.EndTime)

            # From now on, all variables will be read with this time_idx
            n_obs = time_idx.sum()
            if n_obs == 0:
                return ret_dict

            abbr_fname = os.path.sep.join(file_name.split(os.path.sep)[-4:])
            # self.log_message(self.point_obs_log_file, 'Parsing .../%s'%abbr_fname, True)

            # Filter 2: filter by QC flag if required
            if self.rcf.get('CO2.obspack.filter_by_obs_flag', 'bool', default=False):
                if (site_code, site_lab) in self.ignore_obs_flag[site_cat]:
                    idx = np.ones(len(fid.dimensions['obs']), bool)
                    idx[:] = True
                else:
                    idx = fid.variables['obs_flag'][:] == 1
                time_idx = np.logical_and(time_idx, idx)

            # Filter 3: Catch NaNs in some variables that absolutely should not have NaNs
            vars_without_invalids = ['value', 'latitude', 'longitude', 'altitude']
            if (not use_ct_assim_choices) and ('value_unc' in fid.variables): # we need to care about value_unc
                vars_without_invalids.append('value_unc')
            for var_name in vars_without_invalids:
                x_ = fid.variables[var_name][:]
                nan_idx = np.logical_or(np.isnan(x_), np.isinf(x_))
                if nan_idx.sum() > 0:
                    self.log_message(self.point_obs_log_file, 'File %s has NaN or Inf in some critical variable'%abbr_fname, True)
                    time_idx = np.logical_and(time_idx, ~nan_idx)

            # Filter 4: filter by custom ranges of variables defined in the rc file
            subselect_key = 'CO2.obspack.%s.%s.subselect'%(site_cat.lower(), site_code.lower())
            try:
                values = self.rcf.get(subselect_key).split(';')
                for value in values:
                    var_name, lo, hi = value.split(',')
                    var_name = var_name.strip() ; lo = float(lo) ; hi = float(hi)
                    filter_var = fid.variables[var_name][:]
                    if filter_var.dtype == 'S1':
                        if isinstance(filter_var, np.ma.masked_array):
                            filter_var = filter_var.data
                        filter_var = np.array([float(''.join(s)) for s in filter_var])
                    add_idx = np.logical_and(filter_var > lo, filter_var < hi)
                    time_idx = np.logical_and(time_idx, add_idx)
                    print('** Of %i obs in file %s, %i filtered out due to key %s : %s'%(len(add_idx), os.path.basename(file_name), len(add_idx)-add_idx.sum(), subselect_key, value))
            except KeyError:
                pass

            n_obs = time_idx.sum()
            if n_obs == 0:
                return ret_dict

            # Read the latitude, longitude and altitude here, and subset the times
            latitude = fid.variables['latitude'][:][time_idx]
            longitude = fid.variables['longitude'][:][time_idx]
            altitude = fid.variables['altitude'][:][time_idx]
            utc_times = utc_times[time_idx]

            # Read the CO2 value
            co2 = 1.0E6 * fid.variables['value'][:][time_idx] # ppm

            # Do we need scale conversion for CO2?
            convert_to_X2007 = self.rcf.get('CO2.obspack.convert.X2019.to.X2007', 'bool', default=False)
            if convert_to_X2007:
                co2 = (co2 + 0.142)/1.00079

            if use_ct_assim_choices:
                # Does this file have a CT_assim variable? If so, then the MDM is CT_MDM. If not, then the MDM is unassim_mdm
                if 'CT_assim' in fid.variables:
                    ct_assim = fid.variables['CT_assim'][:][time_idx]
                    idx = (ct_assim == 1)
                    mdm = 1.0E6 * fid.variables['CT_MDM'][:][time_idx]
                    if isinstance(mdm, np.ma.MaskedArray):
                        # Check whether CT_assim is 1 for any masked element
                        masked_elements = mdm.mask
                        if np.any(ct_assim[masked_elements] == 1):
                            count_problem = (ct_assim[masked_elements] == 1).sum()
                            self.log_message(
                                self.point_obs_log_file,
                                "%s In %s, at least %i obs with CT_assim 1 have invalid CT_mdm"%(
                                    self.pre_chars['warn'], abbr_fname, count_problem), True)
                            raise RuntimeError
                        # convert to a non-masked array
                        mdm.data[masked_elements] = self.unassim_mdm
                        mdm = mdm.data
                    mdm[~idx] = self.unassim_mdm
                else:
                    mdm = np.zeros(len(co2), np.float64)
                    mdm[:] = self.unassim_mdm
                    ct_assim = np.zeros(len(co2), dtype=np.int32)
                    self.log_message(self.point_obs_log_file, '%s Not assimilating any data from %s'%(
                        self.pre_chars['warn'], abbr_fname), True)
                ret_dict['CT_assim'] = ct_assim
            else:
                try:
                    mdm = 1.0E6 * fid.variables['value_unc'][:][time_idx]
                    if isinstance(mdm, np.ma.MaskedArray):
                        mdm = mdm.filled(self.unassim_mdm)
                except KeyError:
                    mdm = self.unassim_mdm * np.ones(len(co2), np.float64)
                    self.log_message(self.point_obs_log_file, '%s value_unc not found in %s, not assimilating any data'%(
                        self.pre_chars['warn'], abbr_fname), True)

            # Filter by local time, if needed. The obs that we do not assimilate, we will simulate. This is different from what we used to do.
            # Previously, we used to kick out obs completely if they did not fall within the allowed local time window.
            if site_cat in self.tod_filter_site_types: # Do not assimilate measurements at any time of day
                if site_code in self.allday_sites[site_cat]: # Accept measurements at any time of day
                    add_idx = np.ones(n_obs, bool)
                    add_idx[:] = True
                elif site_code in self.mountaintop_sites:
                    # For mountaintop sites, accept measurements from 0:00 to 07:00 local solar time
                    add_idx = self.filter_by_local_time(utc_times, longitude, 'night')
                else:
                    # For all other sites, accept measurements from 11:00 to 17:00 local solar time
                    add_idx = self.filter_by_local_time(utc_times, longitude, 'afternoon')

                n_new = add_idx.sum()
                if n_new < n_obs:
                    mdm[~add_idx] = self.unassim_mdm
                    self.lost_samples[os.path.basename(file_name)] = (n_obs, n_new, 100.0*(n_obs-n_new)/n_obs)
                    self.log_message(
                        self.point_obs_log_file,
                        '%s %s :: %i of %i samples (%.1f%%) not assimilated due to local time filtering'%(
                            self.pre_chars['warn'], os.path.basename(file_name), n_obs-n_new, n_obs, 100.0*(n_obs-n_new)/n_obs),
                        True)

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

            ret_dict['times'] = utc_times
            ret_dict['co2'] = co2
            ret_dict['co2_err'] = mdm
            ret_dict['lat'] = latitude
            ret_dict['alt'] = altitude
            ret_dict['lon'] = longitude
            ret_dict['obspack_id'] = obspack_ids

            ret_dict['samp_strat'] = self.sampling_strategy * np.ones(n_obs, np.int16)

            site_found, site_id = self.LookupSiteID(filename=os.path.basename(file_name))
            if not site_found:
                site_id = self.latest_site_id
                self.latest_site_id = self.latest_site_id + 1

            ret_dict['site_id'] = site_id * np.ones(n_obs, np.int32)

            # Also, define a list of keys to read in for each station
            site_info_tocopy = {}
            map_key = self.rcf.get('CO2.obspack.site.metadata').split()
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
                    self.log_message(self.point_obs_log_file, 'File %s does not have attribute %s'%(file_name, longname), True)
            # construct the site name from site name and country
            try:
                country = getattr(fid, 'site_country')
                site_name = getattr(fid, 'site_name')
                loc_dict['name'] = '%s (%s)'%(site_name, country)
            except AttributeError:
                loc_dict['name'] = getattr(fid, 'site_name')

            stat_type = self.platform_types[site_cat]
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

            if not site_found:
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
                pi_site_name = getattr(fid, 'site_name')
                pi_site_code = getattr(fid, 'site_code')
                pi_key = '%s (%s)'%(pi_name, pi_email)
                pi_value = '%s (%s)'%(pi_site_name, pi_site_code)
                self.stations_by_PI[pi_key].append(pi_value)

        return ret_dict

    def __call__(self, **kwargs):
        write_dict = self.ConsolidateObs(**kwargs)
        n_obs = len(write_dict['co2'])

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

        self.PointObservation[self.tracer]['lon'] = write_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['co2_err'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('comment', 'These data will not be assimilated')]
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        if self.rcf.get('CO2.obspack.use.ct_assim_choices', 'bool', default=True):
            self.PointObservation[self.tracer]['CT_assim'] = np.array(write_dict['CT_assim'], dtype=np.int8)
            self.PointObservation[self.tracer]['variable_shapes']['CT_assim'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in write_dict['times']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = np.array(write_dict['samp_strat'], dtype=np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = np.array(write_dict['site_id'], dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['obspack_id'] = write_dict['obspack_id']
        self.PointObservation[self.tracer]['variable_shapes']['obspack_id'] = ('id',)

        # Add the list of PIs as attributes
        for i_pi, (pi_name, pi_stations) in enumerate(self.stations_by_PI.items()):
            pi_stations = list(set(pi_stations))
            attr_name = 'ObsPack_PI_%03i'%(i_pi+1)
            attr_value = pi_name
            self.PointObservation[self.tracer]['attr_dict'][attr_name] = attr_value
            attr_name = 'ObsPack_PI_%03i_stations'%(i_pi+1)
            attr_value = ', '.join(pi_stations)
            self.PointObservation[self.tracer]['attr_dict'][attr_name] = attr_value

class TCCON(Observations):

    def __init__(self, *args, **kwargs):
        super(TCCON, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.split_period = self.rcf.get('output.satellite.split.period')
        self.sampling_strategy = self.rcf.get('TCCON.CO2.sampling.strategy', 'int')
        self.assimilate = self.rcf.get('TCCON.CO2.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')
        self.tccon_files_dir = self.rcf.get('TCCON.CO2.folder')
        # In case we're assimilating TCCON, we should probably only assimilate close-to-zenith soundings
        self.tccon_max_sza = self.rcf.get('TCCON.CO2.max.sza', 'float', default=90.0)
        self.instrument = self.rcf.get('CO2.TCCON.instrument.group', 'int')

    def ReadPreExtractedData(self, ymd_tuple):
        input_dir = self.rcf.get('TCCON.CO2.averaged.folder')
        if len(ymd_tuple) == 2:
            input_file = os.path.join(input_dir, 'tccon_timeavg_%04i%02i.nc4'%ymd_tuple)
        elif len(ymd_tuple) == 3:
            input_file = os.path.join(input_dir, 'tccon_timeavg_%04i%02i%02i.nc4'%ymd_tuple)

        if not os.path.exists(input_file):
            return None

        data_dict = {} ; index_dict = {}
        with my_Dataset(input_file, 'r') as fid:
            gid = fid.groups[self.tracer]

            # for some variables, the name in data_dict is different from the variable name in the file
            data_dict['Xco2'] = gid.variables['column_mixing'][:] # n_obs
            data_dict['Xco2_err'] = gid.variables['sigma_column_mixing'][:] # n_obs
            data_dict['ak_pres_levels'] = gid.variables['p_levels_ak'][:] # 51
            data_dict['co2_apri'] = gid.variables['prior_mixing_tccon'][:] # n_obsx51, this is the original wet air prior profile that we will dry with modeled water vapor
            data_dict['prior_pres_levels'] = gid.variables['p_levels_prior'][:] # n_obsx51
            data_dict['times'] = np.array([datetime(*d) for d in gid.variables['cdate'][:]])

            # while for others, the name in data_dict is the same as the variable name in the file
            common_var_names = ['avg_kernel', 'latitude', 'longitude', 'num_soundings', 'obs_num', 'p_surf', 'public', 'station_id', 'sza', 'prior_h2o']
            for common_var in common_var_names:
                data_dict[common_var] = gid.variables[common_var][:]

            if not self.assimilate:
                data_dict['Xco2_err'][:] = self.unassim_mdm

            unique_stat_ids = np.unique(data_dict['station_id'])
            for id in unique_stat_ids:
                index_dict[id] = getattr(gid.variables['station_id'], 'station_%03i'%id)

        print('Read pre-averaged data from %s'%os.path.basename(input_file))

        return data_dict, index_dict

    def ExtractForDistribution(self):
        # Once we have time-averaged TCCON soundings for one project, we can use those input files to produce time-averaged TCCON files
        tccon_input_files = glob(os.path.join(self.rcf.get('input.dir'), 'satellites', 'inputfile_*.nc4'))
        tccon_output_dir = self.rcf.get('TCCON.CO2.averaged.folder')
        if not os.path.isdir(tccon_output_dir):
            os.makedirs(tccon_output_dir)

        vars_to_exclude = ['sampling_strategy', 'instrument', 'instrument_nums']
        tccon_prior_is_wet = self.rcf.get('tccon.prior.is_wet', 'bool', default=True)
        if tccon_prior_is_wet:
            # we do need the prior mixing, but since TCCON priors are wet, that one needs special handling
            vars_to_exclude.append('prior_mixing')

        comp_dict = {'zlib': True, 'complevel': 5, 'shuffle': True}

        for input_file in sorted(tccon_input_files):
            with my_Dataset(input_file, 'r') as ifid:
                igid = ifid.groups[self.tracer]
                instr_idx = igid.variables['instrument'][:] == self.instrument
                if instr_idx.sum() == 0:
                    continue

                igid_instr = igid.groups['instrument_%02i'%self.instrument]
                tail_part = os.path.basename(input_file).split('_')[-1]
                output_file = os.path.join(tccon_output_dir, 'tccon_timeavg_%s'%tail_part)
                with my_Dataset(output_file, 'w') as ofid:
                    ofid.createDimension('idate', 6)
                    ofid.creation_time = datetime.now().strftime("%c")

                    ogid = ofid.createGroup(self.tracer)
                    ogid.createDimension('n_obs', instr_idx.sum())
                    ogid.createDimension('n_obs_instr', instr_idx.sum())
                    ogid.createDimension('n_lev', len(igid_instr.dimensions['n_lev']))

                    for var_name, var_data in igid.variables.items():
                        if var_name in vars_to_exclude:
                            continue

                        v = ogid.createVariable(var_name, var_data.dtype, var_data.dimensions, **comp_dict)
                        v[:] = var_data[:][instr_idx]
                        for attr_name in var_data.ncattrs():
                            setattr(v, attr_name, getattr(var_data, attr_name))

                    for var_name, var_data in igid_instr.variables.items():
                        if var_name in vars_to_exclude:
                            continue

                        v = ogid.createVariable(var_name, var_data.dtype, var_data.dimensions, **comp_dict)
                        v[:] = var_data[:]
                        for attr_name in var_data.ncattrs():
                            setattr(v, attr_name, getattr(var_data, attr_name))

                    if tccon_prior_is_wet:
                        # Now read the prior mixing, and store the dry and wet prior mole fractions
                        tccon_h2o_prior = igid_instr.variables['prior_h2o'][:] # mole/mole
                        tccon_wet_prior = igid_instr.variables['prior_mixing'][:]
                        tccon_dry_prior = tccon_wet_prior * (1.0+tccon_h2o_prior)

                        v = ogid.createVariable('prior_mixing', np.float64, ('n_obs_instr', 'n_lev'), **comp_dict)
                        v[:] = tccon_dry_prior
                        setattr(v, 'unit', "Dry air mole fraction in parts per million")
                        setattr(v, 'comment', "First index is the surface layer, last index is TOA")
                        setattr(v, 'adjustment', "This has been dried with the TCCON prior water profile")

                        v = ogid.createVariable('prior_mixing_tccon', np.float64, ('n_obs_instr', 'n_lev'), **comp_dict)
                        v[:] = tccon_wet_prior
                        setattr(v, 'unit', "Wet air mole fraction in parts per million")
                        setattr(v, 'comment', "The original prior CO2 mixing profile from TCCON")

                    setattr(ofid, 'creation_time', datetime.now().strftime("%Y-%m-%d %H:%M:%S"))

            print('Extracted %i TCCON obs from %s'%(instr_idx.sum(), os.path.basename(input_file)))

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, stat_dict = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
        # maintain a dictionary of dimensions to write and variable shapes
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs == 0:
            return

        self.SatObservation[self.tracer]['dimensions']['instruments'] = 1

        self.SatObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer]['file_attrs'] = {}

        self.SatObservation[self.tracer]['file_attrs']['creation_time'] = datetime.now().strftime("%c")
        self.SatObservation[self.tracer]['file_attrs']['retrieval_version'] = self.rcf.get('TCCON.version')

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Sounding date and time')]

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['longitude'] = [('unit', 'degrees east')]

        self.SatObservation[self.tracer]['sampling_strategy'] = self.sampling_strategy * np.ones(n_obs, np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['sampling_strategy'] = [('comment', '3 => symmetric sampling')]

        self.SatObservation[self.tracer]['instrument'] = self.instrument * np.ones(n_obs, np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument'] = [('comment', 'instrument i corresponds to variables in group instrument_i')]

        self.SatObservation[self.tracer]['instrument_nums'] = np.array([self.instrument], np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument_nums'] = ('instruments',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument_nums'] = [('comment', 'unique instrument numbers')]

        # The following variables are instrument-specific, and not really needed for the fortran code
        instr_grp = 'instrument_%02i'%self.instrument

        self.SatObservation[self.tracer][instr_grp] = {}
        self.SatObservation[self.tracer][instr_grp]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['grp_attrs']['instrument_name'] = 'TCCON'
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['prior_pres_levels'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions'].update({'n_lev': n_lev})
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['p_surf'] = data_dict['p_surf'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_surf'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_surf'] = [('unit', 'Pascals'), \
            ('description', 'Surface pressure from TCCON (pout_hpa)')]

        self.SatObservation[self.tracer][instr_grp]['p_levels_prior'] = data_dict['prior_pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels_prior'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels_prior'] = [('unit', 'Pascals'),
            ('comment', 'Pressure boundaries for TCCON prior, ground first, TOA last')]

        self.SatObservation[self.tracer][instr_grp]['prior_h2o'] = data_dict['prior_h2o'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_h2o'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_h2o'] = [('unit', 'mole/mole'),
            ('comment', 'H2O mole fraction of the prior TCCON profile')]

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'First index is the surface layer, last index is TOA')]

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [('description', 'Column averaging kernel'), \
            ('comment', 'First index is the surface layer, last index is TOA')]

        self.SatObservation[self.tracer][instr_grp]['p_levels_ak'] = data_dict['ak_pres_levels'].astype(np.float32)
        if self.SatObservation[self.tracer][instr_grp]['p_levels_ak'].ndim == 1:
            self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels_ak'] = ('n_lev',)
        elif self.SatObservation[self.tracer][instr_grp]['p_levels_ak'].ndim == 2:
            self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels_ak'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels_ak'] = [('unit', 'Pascals'), \
            ('comment', 'Pressure boundaries for TCCON averaging kernel, ground first, TOA last')]

        self.SatObservation[self.tracer][instr_grp]['sza'] = data_dict['sza'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sza'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sza'] = [('description', 'Solar zenith angle')]

        self.SatObservation[self.tracer][instr_grp]['station_id'] = data_dict['station_id'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['station_id'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['station_id'] = [('description', 'Mapping from station ID to name'), \
            ('num_stations', np.int32(len(stat_dict.keys())))]
        for k,v in stat_dict.items():
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['station_id'].append(('station_%03i'%k, v))

        if 'obs_num' in data_dict:
            self.SatObservation[self.tracer][instr_grp]['obs_num'] = data_dict['obs_num'].astype(np.int64)
            self.SatObservation[self.tracer][instr_grp]['variable_shapes']['obs_num'] = ('n_obs_instr',)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['obs_num'] = [
                ('description', 'Unique identifier for each sounding'),
                ('comment', 'YYYYmmddHHMMSSII, where II is the station code/identifier')
                ]

        if 'num_soundings' in data_dict:
            self.SatObservation[self.tracer][instr_grp]['num_soundings'] = data_dict['num_soundings'].astype(np.int32)
            self.SatObservation[self.tracer][instr_grp]['variable_shapes']['num_soundings'] = ('n_obs_instr',)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['num_soundings'] = [('description', 'Number of soundings averaged')]

        if 'public' in data_dict:
            self.SatObservation[self.tracer][instr_grp]['public'] = data_dict['public'].astype(np.int8)
            self.SatObservation[self.tracer][instr_grp]['variable_shapes']['public'] = ('n_obs_instr',)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['public'] = [('description', '1 => sounding is likely in the CDIAC public release, 0 => not so')]

class TCCON_GGG_2014(TCCON):

    def readPeriod(self, ymd_tuple):
        return_data_dict = defaultdict(list)
        station_indices = OrderedDict()

        # get a list of files
        tccon_files = glob(os.path.join(self.tccon_files_dir, '*.public.nc'))

        # make a mapping from file/station name to an index
        stat_idx = 0

        for file_name in tccon_files:
            new_dict = self.readData(file_name, ymd_tuple)

            var_names = new_dict['var names']
            for var_name in var_names:
                return_data_dict[var_name].extend(new_dict[var_name])

            # add station index
            if len(var_names) > 0:
                with my_Dataset(file_name, 'r') as fid:
                    stat_name = fid.longName
                station_indices[stat_idx] = stat_name
                n_obs = len(new_dict['Xco2'])
                stat_ids = stat_idx * np.ones(n_obs, np.int8)
                return_data_dict['station_id'].extend(stat_ids)
                stat_idx += 1

        sort_order = np.argsort(return_data_dict['times'])

        for var_name, var_value in return_data_dict.items():
            return_data_dict[var_name] = np.array(var_value)[sort_order]

        return return_data_dict, station_indices

    def readData(self, file_name, ymd_tuple):
        return_dict = {}
        return_dict['var names'] = []

        with my_Dataset(file_name, 'r') as fid:
            # filter by the correct time indices
            utc_times = np.array([datetime(1970,1,1) + timedelta(days=d) for d in fid.variables['time'][:]])
            year = np.array([u.year for u in utc_times])
            month = np.array([u.month for u in utc_times])
            valid_idx = np.logical_and(year == ymd_tuple[0], month == ymd_tuple[1])
            if len(ymd_tuple) == 3:
                day = np.array([u.day for u in utc_times])
                valid_idx = np.logical_and(valid_idx, day == ymd_tuple[2])

            n_obs = valid_idx.sum()
            if n_obs > 0:

                return_dict['times'] = utc_times[valid_idx]
                return_dict['latitude'] = fid.variables['lat_deg'][:][valid_idx]
                return_dict['longitude'] = fid.variables['long_deg'][:][valid_idx]
                return_dict['var names'].extend(['times', 'latitude', 'longitude'])

                return_dict['Xco2'] = fid.variables['xco2_ppm'][:][valid_idx]
                # We may or may not assimilate a TCCON sounding, depending on the SZA
                sza = fid.variables['asza_deg'][:][valid_idx] # the actual SZAs for the soundings
                return_dict['Xco2_err'] = np.where(sza <= self.tccon_max_sza, fid.variables['xco2_ppm_error'][:][valid_idx], self.unassim_mdm)
                return_dict['var names'].extend(['Xco2', 'Xco2_err'])

                # Read the surface pressure at the TCCON site (from a met station at the site)
                return_dict['p_surf'] = 100.0 * fid.variables['pout_hPa'][:][valid_idx] # convert from hPa to Pa
                return_dict['var names'].append('p_surf')

                # The TCCON prior profiles and averaging kernels are specified on 71 pressure edges. They need to be cut off
                # near the ground depending on Pout. This will be done by Satellite.py/ApplyAveragingKernel, so no need to
                # do the interpolation to mid-levels here.

                # We need to read pressure levels, averaging kernels and prior profiles. THe prior profiles are in the form of a
                # lookup table, which the actual prior profiles being fewer than the number of soundings.
                prior_day_idx = fid.variables['prior_date_index'][:][valid_idx]
                return_dict['co2_apri'] = fid.variables['prior_co2'][:][prior_day_idx] # n_obs x 71
                return_dict['prior_pres_levels'] = 100.0 * fid.variables['prior_Pressure'][:][prior_day_idx] # n_obs x 71, boundary values, in Pa
                return_dict['var names'].extend(['prior_pres_levels', 'co2_apri'])

                # The averaging kernels are only sensitive to the solar zenith angle. So there's a lookup table mapping each sounding
                # to the appropriate averaging kernel. Also, we need to interpolate to the pressure levels of the prior.
                sza_array = fid.variables['ak_zenith'][:] # the bin end-points for AK definition
                sza_idx = sza_array.searchsorted(sza) # all values will be between 0 and 15 (inclusive)
                return_dict['ak_pres_levels'] = 100.0 * fid.variables['ak_P_hPa'][:] # 71, in Pa
                return_dict['avg_kernel'] = transpose(fid.variables['ak_co2'][:][:,sza_idx]) # n_obs x 71
                return_dict['var names'].extend(['avg_kernel', 'ak_pres_levels'])

                return_dict['sza'] = sza
                return_dict['var names'].append('sza')

        print('Read ', n_obs, ' soundings for ', ymd_tuple, ' from ', os.path.basename(file_name))

        return return_dict

class TCCON_from_file(TCCON):
    """
    Class to create observations from TCCON.skeleton.nc and TCCON.auxiliary.nc, which has been distributed to all modellers.
    """
    def readPeriod(self, ymd_tuple):
        skel_file_name = os.path.join(self.tccon_files_dir, 'TCCON.skeleton.nc')
        aux_file_name = os.path.join(self.tccon_files_dir, 'TCCON.auxiliary.nc')

        # read the station ID to station name mapping
        station_indices = OrderedDict()
        with my_Dataset(skel_file_name, 'r') as fid:
            max_site_id = fid.variables['site_id'][:].max()
            for site_id in range(1, max_site_id+1):
                site_name = getattr(fid.variables['site_id'], 'site_%03i'%site_id)
                station_indices[site_id] = site_name

        return_data_dict = self.readData(skel_file_name, aux_file_name, ymd_tuple)

        return return_data_dict, station_indices

    def readData(self, skel_file_name, aux_file_name, ymd_tuple):
        return_dict = defaultdict(list)

        with my_Dataset(skel_file_name, 'r') as sfid, my_Dataset(aux_file_name, 'r') as afid:
            # filter by the correct time indices
            utc_times = sfid.variables['itime'][:]
            valid_idx = np.logical_and(utc_times[:,0] == ymd_tuple[0], utc_times[:,1] == ymd_tuple[1])
            if len(ymd_tuple) == 3:
                valid_idx = np.logical_and(valid_idx, utc_times[:,2] == ymd_tuple[2])

            n_obs = valid_idx.sum()
            if n_obs > 0:

                return_dict['times'] = np.array([datetime(*d) for d in utc_times[valid_idx]])
                return_dict['latitude'] = sfid.variables['latitude'][:][valid_idx]
                return_dict['longitude'] = sfid.variables['longitude'][:][valid_idx]

                return_dict['Xco2'] = afid.variables['XCO2'][:][valid_idx]
                sza = afid.variables['sza'][:][valid_idx]
                return_dict['Xco2_err'] = np.where(sza <= self.tccon_max_sza, afid.variables['XCO2_err'][:][valid_idx], self.unassim_mdm)

                return_dict['p_surf'] = 100.0 * sfid.variables['p_surf'][:][valid_idx] # in Pa

                return_dict['prior_pres_levels'] = 100.0 * afid.variables['prior_pres_levels'][:][valid_idx] # in Pa
                return_dict['co2_apri'] = afid.variables['co2_apri'][:][valid_idx]

                return_dict['ak_pres_levels'] = 100.0 * afid.variables['ak_pres_levels'][:][valid_idx] # in Pa
                return_dict['avg_kernel'] = afid.variables['avg_kernel'][:][valid_idx]

                return_dict['sza'] = sza
                return_dict['station_id'] = sfid.variables['site_id'][:][valid_idx]
                return_dict['obs_num'] = np.arange(len(afid.dimensions['n_obs']))[valid_idx]

        print('Read ', n_obs, ' soundings for ', ymd_tuple)

        return return_dict

class TCCON_ODell_filtered(TCCON):

    def __init__(self, *args, **kwargs):
        super(TCCON_ODell_filtered, self).__init__(*args, **kwargs)
        #self.cdiac_folder = self.rcf.get('TCCON.CO2.CDIAC.folder')
        self.time_avg = self.rcf.get('TCCON.CO2.time.average', 'bool', default=False)
        if self.time_avg:
            self.time_avg_chunk = self.rcf.get('TCCON.CO2.time.average.span')
            self.min_samples_in_chunk = self.rcf.get('TCCON.CO2.time.average.min.samples', 'int', default=1)

    def makeFileList(self):
        index_file = self.rcf.get('TCCON.CO2.files_by_date.index')
        with open(index_file, 'rb') as fid:
            try:
                file_by_date = pickle.load(fid)
            except UnicodeDecodeError:
                file_by_date = pickle.load(fid, encoding='latin1')

        # Now classify them by day or month, depending on self.split_period
        self.filename_dict = defaultdict(set)
        if self.split_period == 'm':
            ym_list = self.get_YM_tuples()
            for year, month in ym_list:
                month_end = calendar.monthrange(year, month)[1]
                for i in range(1, month_end+1):
                    this_day = datetime(year, month, i)
                    if this_day in file_by_date:
                        self.filename_dict[(year,month)].update(file_by_date[this_day])
        elif self.split_period == 'd':
            ymd_list = self.get_YMD_tuples()
            for year, month, day in ymd_list:
                this_day = datetime(year, month, day)
                if this_day in file_by_date:
                    self.filename_dict[(year,month,day)].update(file_by_date[this_day])

    def GetLagPeriods(self):
        lag_file = self.rcf.get('TCCON.CO2.release_lag.file')
        with open(lag_file, 'r') as fid:
            # skip the first two lines
            lines = fid.readlines()[2:]
        ret_dict = {}
        for i_line, line in enumerate(lines):
            code = line.split()[0] ; site_name = line.split()[1] ; lag = int(line.split()[2])
            ret_dict[site_name] = {'code': code, 'lag': lag, 'latest_date': datetime.now() - timedelta(days=lag), 'site_num': i_line+1}
        return ret_dict

    def readPeriod(self, ymd_tuple):
        try_precomputed = self.rcf.get('TCCON.CO2.try.precomputed', 'bool', default=False)
        if try_precomputed:
            _temp = self.ReadPreExtractedData(ymd_tuple)
            if _temp is not None:
                return_data_dict, station_indices = _temp
                return return_data_dict, station_indices

        return_data_dict = defaultdict(list)
        station_indices = OrderedDict()

        only_precomputed = self.rcf.get('TCCON.CO2.only.precomputed', 'bool', default=False) # do not try to read the native HDF5 files
        if only_precomputed:
            return return_data_dict, station_indices

        if 'filename_dict' not in dir(self):
            self.makeFileList()

        # get a list of files
        # tccon_files = glob(os.path.join(self.tccon_files_dir, 'tccon_pub.*.h5'))
        tccon_data_folder = self.rcf.get('TCCON.CO2.folder')
        tccon_files = [os.path.join(tccon_data_folder, f) for f in self.filename_dict[ymd_tuple]]
        if len(tccon_files) == 0:
            return return_data_dict, station_indices

        # Which stations to accept? By default accept everything
        all_station_names = ' '.join([os.path.basename(f).split('.')[1].split('_')[0] for f in tccon_files])
        accepted_station_names = self.rcf.get('TCCON.CO2.accept.stations', default=all_station_names).split()

        # get the latest release dates for all stations
        latest_dates = self.GetLagPeriods()

        for file_name in tccon_files:
            stat_name = os.path.basename(file_name).split('.')[1].split('_')[0]
            if not stat_name in accepted_station_names:
                continue

            new_dict = self.readData(file_name, ymd_tuple)

            if len(new_dict['var names']) > 0:

                # Add an extra flag to denote which obs are public and which are not
                n_obs = len(new_dict['sza'])
                public = np.ones(n_obs, np.int8)
                if stat_name in latest_dates:
                    private_idx = new_dict['times'] > latest_dates[stat_name]['latest_date']
                    public[private_idx] = 0
                else:
                    raise ValueError('%s has no entry in %s'%(stat_name, self.rcf.get('TCCON.CO2.release_lag.file')))
                new_dict['public'] = public
                new_dict['var names'].append('public')

                # Add the station index
                #ordered_list_of_stations = self.odell_to_cdiac.keys()
                #stat_idx = ordered_list_of_stations.index(stat_name)
                stat_idx = latest_dates[stat_name]['site_num']
                station_indices[stat_idx] = stat_name
                stat_ids = stat_idx * np.ones(n_obs, np.int8)
                new_dict['station_id'] = stat_ids
                new_dict['var names'].append('station_id')

                # Also add a unique identifier for each obs. The identifier should be YYYYMMDDHHMMSSID, where
                # ID is the station ID. For now ID will definitely be less than 100.
                unique_id = [(((((t.year*100 + t.month)*100 + t.day)*100 + t.hour)*100 + t.minute)*100 + t.second)*100 + stat_idx for t in new_dict['times']]
                new_dict['obs_num'] = np.array(unique_id, np.int64)
                new_dict['var names'].append('obs_num')

            var_names = new_dict['var names']
            for var_name in var_names:
                return_data_dict[var_name].extend(new_dict[var_name])

        sort_order = np.argsort(return_data_dict['times'])

        for var_name, var_value in return_data_dict.items():
            return_data_dict[var_name] = np.array(var_value)[sort_order]

        return return_data_dict, station_indices

    def readData(self, file_name, ymd_tuple):
        tccon_min_error = self.rcf.get('TCCON.CO2.min.error', 'float', default=0.5)
        return_dict = {}
        return_dict['var names'] = []

        with h5py.File(file_name, 'r') as fid:
            # filter by the correct time indices
            frac_days_epoch = fid['/TCCON/time'][:]
            utc_times = np.array([datetime(1970,1,1) + timedelta(days=d) for d in frac_days_epoch])

            year = np.array([u.year for u in utc_times])
            month = np.array([u.month for u in utc_times])
            valid_idx = np.logical_and(year == ymd_tuple[0], month == ymd_tuple[1])
            if len(ymd_tuple) == 3:
                day = np.array([u.day for u in utc_times])
                valid_idx = np.logical_and(valid_idx, day == ymd_tuple[2])

            # Fiter for high SZA
            valid_idx = np.logical_and(valid_idx, fid['/TCCON/asza'][:] <= self.tccon_max_sza)

            # Filter for quality flag
            valid_idx = np.logical_and(valid_idx, np.abs(fid['/TCCON/flag'][:]) < 0.1)

            utc_times = utc_times[valid_idx]
            frac_days_epoch = frac_days_epoch[valid_idx]
            n_obs = valid_idx.sum()

            if n_obs > 0:

                # Time averaging, if required, must be in chunks of local time, not UTC time
                if self.time_avg:
                    longitude = fid['/TCCON/long'][:][valid_idx].mean()
                    local_time = np.array([t+timedelta(hours=longitude/15.0) for t in utc_times])

                    _, frac_days_epoch_avg, _, num_samples, digitized, bin_indices = self.timeAverage(local_time, frac_days_epoch, self.time_avg_chunk, min_samples=self.min_samples_in_chunk)
                    return_dict['times'] = np.array([datetime(1970,1,1) + timedelta(days=d) for d in frac_days_epoch_avg])
                    return_dict['num_soundings'] = num_samples

                    _, return_dict['latitude'],  _, _, _, _ = self.timeAverage(local_time, fid['/TCCON/lat'][:][valid_idx],
                        self.time_avg_chunk, min_samples=self.min_samples_in_chunk, digitized=digitized, bin_indices=bin_indices)
                    _, return_dict['longitude'], _, _, _, _ = self.timeAverage(local_time, fid['/TCCON/long'][:][valid_idx],
                        self.time_avg_chunk, min_samples=self.min_samples_in_chunk, digitized=digitized, bin_indices=bin_indices)
                    return_dict['var names'].extend(['times', 'latitude', 'longitude', 'num_soundings'])

                    _, return_dict['Xco2'], return_dict['Xco2_err'], _, _, _ = self.timeAverage(local_time, fid['/TCCON/xco2'][:][valid_idx],
                        self.time_avg_chunk, error='sem', min_samples=self.min_samples_in_chunk, digitized=digitized, bin_indices=bin_indices)
                    # Xco2_err is now standard error of the mean. If there is a single sounding, then the error is going to be zero.
                    return_dict['Xco2_err'] = np.where(return_dict['Xco2_err'] < tccon_min_error, tccon_min_error, return_dict['Xco2_err'])
                    return_dict['var names'].extend(['Xco2', 'Xco2_err'])

                    _, sza_avg, _, _, _, _ = self.timeAverage(local_time, fid['/TCCON/asza'][:][valid_idx],
                        self.time_avg_chunk, min_samples=self.min_samples_in_chunk, digitized=digitized, bin_indices=bin_indices)
                    return_dict['sza'] = sza_avg
                    return_dict['var names'].append('sza')

                    # Read the surface pressure at the TCCON site (from a barometer at the site)
                    _, return_dict['p_surf'], _, _, _, _ = self.timeAverage(local_time, fid['/TCCON/pout'][:][valid_idx],
                        self.time_avg_chunk, min_samples=self.min_samples_in_chunk, digitized=digitized, bin_indices=bin_indices)
                    return_dict['p_surf'] = 100.0 * return_dict['p_surf'] # in Pa
                    return_dict['var names'].append('p_surf')

                    # debug
                    p_raw = fid['/TCCON/pout'][:][valid_idx]
                    p_avg = return_dict['p_surf']
                    if np.any(p_avg < 1.0):
                        print("In file %s"%file_name)
                        print("For YMD ", ymd_tuple)
                        print("%i averaged observations have bad p_surf"%(p_avg < 1.0).sum())
                        print("%i raw observations have bad pout"%(p_raw < 1.0).sum())
                    # end debug

                    # The TCCON prior profiles and averaging kernels are specified on 71 pressure edges. They need to be cut off
                    # near the ground depending on Pout. This will be done by Satellite.py/ApplyAveragingKernel, so no need to
                    # do the interpolation to mid-levels here.

                    # We need to read pressure levels, averaging kernels and prior profiles. The prior profiles are in the form of a
                    # lookup table, which the actual prior profiles being fewer than the number of soundings.
                    prior_day_idx = fid['/TCCON/prior_date_index'][:][valid_idx]
                    co2_apri = fid['/PRIOR/co2'][:][prior_day_idx] # n_obs x 71, need to average
                    _, return_dict['co2_apri'], _, _, _, _ = self.timeAverage(local_time, co2_apri,
                        self.time_avg_chunk, min_samples=self.min_samples_in_chunk, digitized=digitized, bin_indices=bin_indices)

                    prior_pres_levels = fid['/PRIOR/pressure'][:][prior_day_idx] # n_obs x 71, boundary values
                    _, return_dict['prior_pres_levels'], _, _, _, _ = self.timeAverage(local_time, prior_pres_levels,
                        self.time_avg_chunk, min_samples=self.min_samples_in_chunk, digitized=digitized, bin_indices=bin_indices)
                    return_dict['prior_pres_levels'] = 100.0 * return_dict['prior_pres_levels'] # in Pa
                    return_dict['var names'].extend(['prior_pres_levels', 'co2_apri'])

                    prior_h2o = fid['/PRIOR/h2o'][:][prior_day_idx]
                    _, return_dict['prior_h2o'], _, _, _, _ = self.timeAverage(local_time, prior_h2o,
                        self.time_avg_chunk, min_samples=self.min_samples_in_chunk, digitized=digitized, bin_indices=bin_indices)
                    return_dict['var names'].append('prior_h2o')

                    # The averaging kernels are only sensitive to the solar zenith angle. So there's a lookup table mapping each sounding
                    # to the appropriate averaging kernel. Also, we need to interpolate to the pressure levels of the prior.
                    sza_array = fid['/AK/zenith'][:] # the bin end-points for AK definition
                    sza_idx = sza_array.searchsorted(sza_avg) # all values will be between 0 and 15 (inclusive)
                    # since we have already averaged the SZA, no need to further average the AK
                    return_dict['ak_pres_levels'] = fid['/AK/pressure'][:][sza_idx] # num_avg_obs x 71
                    return_dict['ak_pres_levels'] = 100.0 * return_dict['ak_pres_levels'] # in Pa
                    return_dict['avg_kernel'] = fid['/AK/co2'][:][sza_idx] # num_avg_obs x 71
                    return_dict['var names'].extend(['avg_kernel', 'ak_pres_levels'])

                    print('Averaged %i soundings to %i for '%(n_obs, len(sza_avg)), ymd_tuple, ' from ', os.path.basename(file_name))

                else:
                    return_dict['times'] = utc_times[valid_idx]
                    return_dict['num_soundings'] = np.ones(len(utc_times), np.int32)
                    return_dict['latitude'] = fid['/TCCON/lat'][:][valid_idx]
                    return_dict['longitude'] = fid['/TCCON/long'][:][valid_idx]
                    return_dict['var names'].extend(['times', 'latitude', 'longitude', 'num_soundings'])

                    return_dict['Xco2'] = fid['/TCCON/xco2'][:][valid_idx]
                    return_dict['Xco2_err'] = fid['/TCCON/xco2_error'][:][valid_idx]
                    return_dict['var names'].extend(['Xco2', 'Xco2_err'])

                    sza = fid['/TCCON/asza'][:][valid_idx]
                    return_dict['sza'] = sza
                    return_dict['var names'].append('sza')

                    return_dict['p_surf'] = 100.0 * fid['/TCCON/pout'][:][valid_idx]
                    return_dict['var names'].append('p_surf')

                    prior_day_idx = fid['/TCCON/prior_date_index'][:][valid_idx]
                    return_dict['co2_apri'] = fid['/PRIOR/co2'][:][prior_day_idx] # n_obs x 71, need to average
                    return_dict['prior_pres_levels'] = 100.0 * fid['/PRIOR/pressure'][:][prior_day_idx] # n_obs x 71, boundary values
                    return_dict['prior_h2o'] = fid['/PRIOR/h2o'][:][prior_day_idx]
                    return_dict['var names'].extend(['prior_pres_levels', 'co2_apri'])

                    sza_array = fid['/AK/zenith'][:] # the bin end-points for AK definition
                    sza_idx = sza_array.searchsorted(sza_avg) # all values will be between 0 and 15 (inclusive)
                    return_dict['ak_pres_levels'] = 100.0 * fid['/AK/pressure'][:][sza_idx] # num_avg_obs x 71
                    return_dict['avg_kernel'] = fid['/AK/co2'][:][sza_idx] # num_avg_obs x 71
                    return_dict['var names'].extend(['avg_kernel', 'ak_pres_levels'])

                    print('Read %i soundings for '%n_obs, ymd_tuple, ' from ', os.path.basename(file_name))

        return return_dict

class PartialAircraftColumn(Observations):
    """
    We will assimilate partial columns as if they are satellite profile observations. The profile will have two elements.
    The lower element will be the partial column value, with an averaging kernel of 1. The upper element will be 0, with
    an averaging kernel of 0. The AK will be diagonal, and the prior will be a set of zeros.
    """
    def __init__(self, *args, **kwargs):
        super(PartialAircraftColumn, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.split_period = self.rcf.get('output.satellite.split.period')
        self.sampling_strategy = self.rcf.get('partial.column.CO2.sampling.strategy', 'int')
        self.assimilate = self.rcf.get('CO2.satellite.assimilate', 'bool', default=True)
        if not self.assimilate:
            self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')
        self.input_dir = self.rcf.get('partial.column.CO2.input.folder')
        self.input_files = glob(os.path.join(self.input_dir, '*_co2_aircraft_profiles.nc'))

    def readPeriod(self):
        # No need to specify a year/month/day tuple, because this class will already have the correct StartDate and EndDate
        return_dict = defaultdict(list)
        site_dict = {}

        for i_file, file_name in enumerate(self.input_files):
            data_dict = self.readData(file_name)
            n_obs = len(data_dict['avg_time'])
            for k,v in data_dict.items():
                return_dict[k].extend(v)

            site_code = (i_file+1) * np.ones(n_obs, np.int32)
            site_name = os.path.basename(file_name).split('_')[0]
            return_dict['site_code'].extend(site_code)
            site_dict[i_file+1] = site_name

        sort_order = np.argsort(return_dict['avg_time'])
        for k,v in return_dict.items():
            return_dict[k] = np.array(v)[sort_order]

        return return_dict, site_dict

    def readData(self, file_name):
        return_dict = defaultdict(list)
        with my_Dataset(file_name, 'r') as fid:
            for date, date_data in fid.groups.items():
                if not 'partial_column_co2' in date_data.variables:
                    continue

                # calculate the "average time"
                utc_times = [datetime(*d) for d in date_data.variables['utc_time'][:]]
                orig_time = datetime(1990,1,1)
                utc_times = np.array([(u-orig_time).total_seconds() for u in utc_times], np.float64)
                avg_time = orig_time + timedelta(seconds=np.average(utc_times))
                if avg_time < self.StartDate or avg_time > self.EndDate:
                    continue

                return_dict['avg_time'].append(avg_time)

                cols = date_data.variables['partial_column_co2'][:]
                idx = (cols > 0.0)
                if len(idx) == 0:
                    continue

                cols = cols[idx]
                col_errs = date_data.variables['partial_column_co2_error'][:][idx]
                col_bounds = date_data.variables['partial_column_bounds'][:]
                if len(cols) == 1:
                    col_err = col_errs[0]
                else:
                    col_err = np.sqrt(np.ptp(cols)**2 + col_errs.max()**2)
                col_avg = np.average(cols)

                return_dict['partial_column'].append(col_avg)
                return_dict['partial_column_err'].append(col_err)

                col_bounds = date_data.variables['partial_column_bounds'][:]
                return_dict['upper_pressure'].append(col_bounds[0])
                return_dict['surface_pressure'].append(col_bounds[1])

                return_dict['lat'].append(np.average(date_data.variables['lat']))
                return_dict['lon'].append(np.average(date_data.variables['lon']))

        return return_dict

    def __call__(self):
        data_dict, site_dict = self.readPeriod()

        n_obs = len(data_dict['avg_time'])
        # maintain a dictionary of dimensions to write and variable shapes
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs == 0:
            return

        n_lev = 3
        n_lay = 2
        self.SatObservation[self.tracer]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer]['dimensions']['n_lay'] = n_lay

        self.SatObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer]['file_attrs'] = {}

        self.SatObservation[self.tracer]['file_attrs']['creation_time'] = datetime.now().strftime("%c")
        for i_site in sorted(site_dict.keys()):
            site_name = site_dict[i_site]
            self.SatObservation[self.tracer]['file_attrs']['site_%03i'%i_site] = site_name
        self.SatObservation[self.tracer]['file_attrs']['num_sites'] = np.int32(len(site_dict.keys()))

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['avg_time']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Average profile date and time')]

        self.SatObservation[self.tracer]['latitude'] = data_dict['lat'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]

        self.SatObservation[self.tracer]['longitude'] = data_dict['lon'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]

        self.SatObservation[self.tracer]['sampling_strategy'] = self.sampling_strategy * np.ones(n_obs, np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['sampling_strategy'] = [('comment', '3 => symmetric sampling')]

        pres_levels = np.zeros((n_obs, 3), np.float32) # Ground to TOA
        pres_levels[:,0] = 100.0 * data_dict['surface_pressure'].astype(np.float32)
        pres_levels[:,1] = 100.0 * data_dict['upper_pressure'].astype(np.float32)
        self.SatObservation[self.tracer]['p_levels'] = pres_levels
        self.SatObservation[self.tracer]['variable_shapes']['p_levels'] = ('n_obs', 'n_lev')
        self.SatObservation[self.tracer]['variable_attrs']['p_levels'] = [('unit', 'Pascals'), \
            ('comment', 'Pressure bounds for the partial column, ground last, TOA first (top level is always zero)')]

        self.SatObservation[self.tracer]['column_mixing'] = data_dict['partial_column'].astype(np.float64)
        self.SatObservation[self.tracer]['variable_shapes']['column_mixing'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['column_mixing'] = [('unit', 'Dry air partial column mole fraction in parts per million'), \
            ('comment', 'This is a single value, because the upper part is always zero')]

        if self.assimilate:
            self.SatObservation[self.tracer]['sigma_column_mixing'] = data_dict['partial_column_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer]['variable_shapes']['sigma_column_mixing'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'This is a single value, because the upper part is not assimilated')]

        self.SatObservation[self.tracer]['prior_mixing'] = np.zeros((n_obs, 2), np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['prior_mixing'] = ('n_obs', 'n_lay')
        self.SatObservation[self.tracer]['variable_attrs']['prior_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'Prior is zero for this instrument, kept here as a placeholder')]

        self.SatObservation[self.tracer]['avg_kernel'] = np.zeros((n_obs, 2), np.float32)
        self.SatObservation[self.tracer]['avg_kernel'][:,0] = 1.0
        self.SatObservation[self.tracer]['variable_shapes']['avg_kernel'] = ('n_obs', 'n_lay')
        self.SatObservation[self.tracer]['variable_attrs']['avg_kernel'] = [('description', 'Column averaging kernel'), \
            ('comment', 'One for the lower layer, zero for the upper layer')]

class GOSAT_ACOS(Observations):

    def __init__(self, *args, **kwargs):
        super(GOSAT_ACOS, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.split_period = self.rcf.get('output.satellite.split.period')
        self.sampling_strategy = self.rcf.get('ACOS.GOSAT.CO2.sampling.strategy', 'int')
        self.assimilate = self.rcf.get('ACOS.GOSAT.CO2.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')
        self.inflate_errors = self.rcf.get('ACOS.GOSAT.CO2.error.inflate', 'bool', default=False)
        if self.inflate_errors:
            self.err_bin_time = self.rcf.get('ACOS.GOSAT.CO2.error.binning.time', 'float')
            self.err_bin_length = self.rcf.get('ACOS.GOSAT.CO2.binning.length', 'float')
            self.err_floor = self.rcf.get('ACOS.GOSAT.CO2.err_inflate.floor', 'float', default=0.0)
        # What should be the instrument number? Different from 1, to catch bugs, since I might have coded "1" as the default number somewhere
        self.instrument = self.rcf.get('ACOS.GOSAT.CO2.instrument.group', 'int')
        self.makeFileList()

    def makeFileList(self):
        try:
            file_patt = self.rcf.get('ACOS.GOSAT.CO2.file.pattern')
            multi_l1b = False
        except KeyError:
            input_folder = self.rcf.get('ACOS.GOSAT.CO2.data.folder')
            l1_versions = self.rcf.get('ACOS.GOSAT.CO2.level1.versions').split()
            prefix = self.rcf.get('ACOS.GOSAT.CO2.inputfile.prefix')
            suffix = self.rcf.get('ACOS.GOSAT.CO2.inputfile.suffix')
            date_patt = self.rcf.get('ACOS.GOSAT.CO2.datetime.pattern')
            multi_l1b = True

        lite_files_by_date = defaultdict(list)

        cur_date = self.StartDate
        while cur_date < self.EndDate:
            if multi_l1b:
                for l1v in l1_versions:
                    base_name = prefix + cur_date.strftime(date_patt) + l1v + suffix
                    file_name = os.path.join(input_folder, base_name)
                    if os.path.exists(file_name):
                        lite_files_by_date[cur_date].append(file_name)
            else:
                file_name = cur_date.strftime(file_patt)
                if os.path.exists(file_name):
                    lite_files_by_date[cur_date].append(file_name)
            cur_date += timedelta(days=1)

        # Now classify them by day or month, depending on self.split_period
        self.filename_dict = defaultdict(list)
        if self.split_period == 'm':
            ym_list = self.get_YM_tuples()
            for year, month in ym_list:
                month_end = calendar.monthrange(year, month)[1]
                for i in range(1, month_end+1):
                    this_day = datetime(year, month, i)
                    if this_day in lite_files_by_date:
                        self.filename_dict[(year,month)].extend(lite_files_by_date[this_day])
        elif self.split_period == 'd':
            ymd_list = self.get_YMD_tuples()
            for year, month, day in ymd_list:
                this_day = datetime(year, month, day)
                if this_day in lite_files_by_date:
                    self.filename_dict[(year,month,day)].extend(lite_files_by_date[this_day])

    def readData(self, file_name):
        use_qf = self.rcf.get('ACOS.GOSAT.CO2.quality_flag', 'bool', default=True) # whether to use Chris O'Dell's quality flag or not
        xco2_varname = self.rcf.get('ACOS.GOSAT.CO2.varname', default='xco2') # whether we want to assimilate XCO2 with or without bias correction
        # We could either read only 'valid' soundings, or read all soundings and only assimilate 'valid' ones
        read_all_soundings = self.rcf.get('ACOS.GOSAT.CO2.sample.all', 'bool', default=False)

        # There can be restrictions per mode, e.g., we might want to cut off ocean glint soundings below 40S
        restrict_dict = {'land_H': {}, 'land_M': {}, 'ocean': {}}
        for mode in restrict_dict.keys():
            restrict_vars = self.rcf.get('ACOS.GOSAT.CO2.%s.restrict.vars'%mode, default='').split() # a list such as 'Retrieval/albedo_2 Preprocessors/h2o_ratio ...'
            for restrict_var in restrict_vars:
                var_name = restrict_var.split('/')[-1]
                key_name = 'ACOS.GOSAT.CO2.%s.restrict.%s'%(mode,var_name)
                restrict_val_string = self.rcf.get(key_name).split()
                if len(restrict_val_string) == 1:
                    restrict_dict[mode][restrict_var] = [int(restrict_val_string[0])]
                elif len(restrict_val_string) == 2:
                    restrict_dict[mode][restrict_var] = [float(s) for s in restrict_val_string]
                else:
                    raise ValueError('%s must be either a single value or a pair of values'%key_name)

        # There can also be global restrictions, e.g., 'only land H data', or 'no data with SZA > 10'
        global_var_bounds = {}
        restrict_vars = self.rcf.get('ACOS.GOSAT.CO2.restrict.vars', default='').split() # a list such as 'Retrieval/surface_type Preprocessors/h2o_ratio ...'
        for restrict_var in restrict_vars:
            var_name = restrict_var.split('/')[-1]
            key_name = 'ACOS.GOSAT.CO2.restrict.%s'%var_name
            restrict_val_string = self.rcf.get(key_name).split()
            if len(restrict_val_string) == 1:
                global_var_bounds[restrict_var] = [int(restrict_val_string[0])]
            elif len(restrict_val_string) == 2:
                global_var_bounds[restrict_var] = [float(s) for s in restrict_val_string]
            else:
                raise ValueError('%s must be either a single value or a pair of values'%key_name)

        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:

            n_sound = len(fid.dimensions['sounding_id'])
            valid_idx = np.ones(n_sound, dtype=bool)
            valid_idx[:] = True

            # First, we need to classify soundings between land H, land M, and ocean
            # From the variable comment: "0=ocean;1=land"
            surface_type = fid.groups['Retrieval'].variables['surface_type'][:]
            gain = fid.groups['Sounding'].variables['gain'][:] # H or M

            land_H = np.logical_and(surface_type == 1, gain == 'H')
            land_M = np.logical_and(surface_type == 1, gain == 'M')
            ocean = (surface_type == 0)

            # We can filter by Chris O'Dell's xco2_quality_flag.
            if use_qf:
                valid_idx_qf = (fid.variables['xco2_quality_flag'][:] == 0)
                valid_idx = np.logical_and(valid_idx, valid_idx_qf)

            # Filter out lat/lon values to avoid trouble later
            valid_idx_lat = np.logical_and(fid.variables['latitude'][:] > -90., fid.variables['latitude'][:] < 90.)
            valid_idx = np.logical_and(valid_idx, valid_idx_lat)
            valid_idx_lon = np.logical_and(fid.variables['longitude'][:] > -180., fid.variables['longitude'][:] < 180.)
            valid_idx = np.logical_and(valid_idx, valid_idx_lon)

            # If there are global restrictions on some variables, filter them here
            for aux_var, var_bounds in global_var_bounds.items():
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]

                if len(var_bounds) == 1:
                    var_exact = var_bounds[0]
                    rejected_idx = np.ma.masked_not_equal(var_obj[:], var_exact).mask
                else:
                    var_min, var_max = var_bounds
                    rejected_idx = np.ma.masked_outside(var_obj[:], var_min, var_max).mask

                # rejected_idx is False for valid soundings, True for rejected soundings
                if np.any(rejected_idx):
                    n_reject = (rejected_idx).sum()
                    print('INFO: %i soundings do not meet restriction on %s'%(n_reject, aux_var))
                    valid_idx = np.logical_and(valid_idx, ~rejected_idx)

            # We can further filter by restrictions imposed by auxiliary variables
            for mode, mode_mask in zip(['land_H', 'land_M', 'ocean'], [land_H, land_M, ocean]):
                for aux_var, var_bounds in restrict_dict[mode].items():
                    try:
                        grp_name, var_name = aux_var.split('/')
                        var_obj = fid.groups[grp_name].variables[var_name]
                    except ValueError:
                        var_name = aux_var
                        var_obj = fid.variables[aux_var]

                    # This new limit only applies to soundings of this mode
                    if len(var_bounds) == 1:
                        var_exact = var_bounds[0]
                        rejected_idx = np.logical_and(np.ma.masked_not_equal(var_obj[:], var_exact).mask, mode_mask)
                    else:
                        var_min, var_max = var_bounds
                        rejected_idx = np.logical_and(np.ma.masked_outside(var_obj[:], var_min, var_max).mask, mode_mask)

                    # rejected_idx is False for valid soundings, True for rejected soundings
                    if np.any(rejected_idx):
                        n_reject = (rejected_idx).sum()
                        print('INFO: %i soundings in mode %s do not meet restriction on %s'%(n_reject, mode, aux_var))
                        valid_idx = np.logical_and(valid_idx, ~rejected_idx)

            # Check whether all the soundings fall within StartDate and EndDate
            all_times = np.array([datetime(*d) for d in fid.variables['date'][:,:6]])
            time_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times])
            if not np.all(time_idx):
                err_msg = '%i soundings in %s do not fall between %s and %s'%\
                    ((~time_idx).sum(), file_name, self.StartDate.strftime('%d %b %Y'), self.EndDate.strftime('%d %b %Y'))
                raise RuntimeError(err_msg)
            #valid_idx = np.logical_and(time_idx, valid_idx)

            if read_all_soundings:
                read_idx = np.arange(n_sound)
            else:
                read_idx = valid_idx

                # Recompute the number of different obs types from the valid ones
                N_land_H    = land_H[valid_idx].sum()
                N_land_M    = land_M[valid_idx].sum()
                N_ocean     = ocean[valid_idx].sum()

            return_dict['num obs'] = {}
            return_dict['num obs']['land H'] = N_land_H
            return_dict['num obs']['land M'] = N_land_M
            return_dict['num obs']['ocean']  = N_ocean
            return_dict['num obs']['total'] = n_sound

            return_dict['var names'] = []

            if read_all_soundings:
                return_dict['assimilate'] = np.where(valid_idx, 1, 0).astype(np.int8)
                return_dict['var names'].append('assimilate')

            # now read the relevant variables
            return_dict['latitude'] = fid.variables['latitude'][:][read_idx]
            return_dict['longitude'] = fid.variables['longitude'][:][read_idx]
            return_dict['times'] = all_times[read_idx]

            return_dict['var names'].extend(['latitude', 'longitude', 'times'])

            return_dict['Xco2'] = fid.variables[xco2_varname][:][read_idx]

            return_dict['Xco2_err'] = fid.variables['xco2_uncertainty'][:][read_idx]
            if read_all_soundings:
                return_dict['Xco2_err'][~valid_idx] = self.unassim_mdm

            return_dict['var names'].extend(['Xco2', 'Xco2_err'])

            # pressure levels (in the file they are oriented TOA to surface)
            return_dict['pres_levels'] = 100.0 * fid.variables['pressure_levels'][:][read_idx] # in Pa, from TOA to surface
            return_dict['surf_pres'] = 100.0 * fid.groups['Retrieval'].variables['psurf'][:][read_idx]

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # The averaging kernel, prior profile and pressure weighting function have to be re-gridded to mid-levels
            raw_co2_apri = fid.variables['co2_profile_apriori'][:][read_idx]
            raw_ak = fid.variables['xco2_averaging_kernel'][:][read_idx]
            #raw_pwf = fid.variables['pressure_weight'][:][read_idx]
            mid_levels = 0.5*(return_dict['pres_levels'][:,1:] + return_dict['pres_levels'][:,:-1])
            layer_thickness = np.diff(return_dict['pres_levels'], axis=1)
            n_obs, n_lev = raw_ak.shape

            return_dict['avg_kernel'] = np.zeros((n_obs, n_lev-1), np.float64)
            return_dict['co2_apri'] = np.zeros((n_obs, n_lev-1), np.float64)
            # What Chris calls the normalized averaging kernel -- standard since ACOS B3.5 -- is different from ACOS B3.4
            # and below. If A is the formal 20x20 averaging kernel in mixing ratio space, then a_i = (A^T h)_i/h_i, where
            # h = \delta_P/Psurf is the pressure weighting vector. Therefore, to interpolate to mid-levels, we do not need
            # to divide by the pressure weighting function.
            for i_obs in range(n_obs):
                ak_norm = raw_ak[i_obs] # still 20 values
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], ak_norm, k=1) # same as UnivariateSpline with smoothing forced to 0
                ak_new = spl(mid_levels[i_obs])
                #pwf_new = layer_thickness[i_obs]/return_dict['surf_pres'][i_obs]
                return_dict['avg_kernel'][i_obs] = ak_new
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], raw_co2_apri[i_obs], k=1)
                return_dict['co2_apri'][i_obs] = spl(mid_levels[i_obs])

            return_dict['var names'].extend(['avg_kernel', 'co2_apri'])

            # Now read some auxiliary variables for diagnosing problems
            aux_vars = self.rcf.get('ACOS.GOSAT.CO2.auxiliary.variables').split()
            aux_var_attrs = {}
            for aux_var in aux_vars:
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]

                # If there are missing values, raise a warning
                var_values = var_obj[:][read_idx]
                if isinstance(var_values, np.ma.masked_array):
                    return_dict[var_name] = var_values.data
                    if any(var_values.mask):
                        missing_value = getattr(var_obj, 'missing_value')
                        sys.stderr.write('WARNING :: variable %s in file %s has %i masked/missing values\n'%\
                            (var_name, file_name, var_values.mask.sum()))
                else:
                    return_dict[var_name] = var_values

                return_dict['var names'].append(var_name)

                aux_var_attrs[var_name] = {}
                for attr_name in var_obj.ncattrs():
                    aux_var_attrs[var_name][attr_name] = getattr(var_obj, attr_name)

            return_dict['aux var attrs'] = aux_var_attrs

        return return_dict

    def readPeriod(self, ymd_tuple):
        # ymd_tuple can either be (year, month) or (year, month, day)
        return_data_dict = defaultdict(list)
        return_num_dict = defaultdict(int)
        aux_var_attrs = {}

        if len(self.filename_dict[ymd_tuple]) > 0:

            for file_name in self.filename_dict[ymd_tuple]:
                new_dict = self.readData(file_name)

                if not new_dict: # no valid data points returned
                    continue

                var_names = new_dict['var names']
                for var_name in var_names:
                    return_data_dict[var_name].extend(new_dict[var_name])

                if 'num obs' in new_dict:
                    for obs_type, n_obs in new_dict['num obs'].items():
                        return_num_dict[obs_type] += n_obs

                try:
                    aux_var_attrs = new_dict['aux var attrs']
                except KeyError:
                    aux_var_attrs = {}

        if return_data_dict: # some data have been read in

            # Sort according to time and convert to arrays
            sort_order = np.argsort(return_data_dict['times'])
            for var_name in var_names:
                return_data_dict[var_name] = np.array(return_data_dict[var_name])[sort_order]

            # Get rid of NaNs and Infs from some key variables
            invalid_idx = np.zeros(len(return_data_dict['times']), bool)
            invalid_idx[:] = False
            key_variables = self.rcf.get('ACOS.GOSAT.CO2.check.valid_vars', default='').split()
            for key_var in key_variables:
                v = return_data_dict[key_var]
                if v.ndim == 1:
                    invalid_idx = np.logical_or.reduce((invalid_idx, np.isnan(v), np.isinf(v)))
                else:
                    nx = v.shape[0]
                    for i in range(nx):
                        invalid_idx[i] = invalid_idx[i] or np.any(np.isnan(v[i])) or np.any(np.isinf(v[i]))

            if np.any(invalid_idx):
                print('WARNING :: %i invalid value(s) in '%invalid_idx.sum(), ymd_tuple)
                for k, v in return_data_dict.items():
                    return_data_dict[k] = v[~invalid_idx]

            n_all_obs = len(return_data_dict['times'])
            if 'assimilate' in return_data_dict:
                n_obs = return_data_dict['assimilate'].sum()
                inflate_indices = np.where(return_data_dict['assimilate'] == 1)[0]
            else:
                n_obs = len(return_data_dict['times'])
                inflate_indices = np.arange(n_obs)

            # Do we want to inflate the errors?
            if self.inflate_errors and n_obs > 0:
                from tm5_utils import sat_utils

                # which algorithm to use to inflate errors?
                err_algo = self.rcf.get('ACOS.GOSAT.CO2.err_inflate.choice', default='b')

                # convert sample times to floating point seconds
                sample_seconds = np.array([(t-return_data_dict['times'][0]).total_seconds() for t in return_data_dict['times'][inflate_indices]], np.float64)
                # convert lats and lons to a nx2 array
                locations = np.zeros((n_obs,2), return_data_dict['latitude'].dtype)
                locations[:,0] = return_data_dict['latitude'][inflate_indices]
                locations[:,1] = return_data_dict['longitude'][inflate_indices]

                num_err_samples = np.zeros(n_obs, np.int32)
                xco2_err = np.zeros(n_obs, np.float64)
                xco2_err[:] = return_data_dict['Xco2_err'][inflate_indices] # initialise with the original errors

                orig_err = np.zeros(n_all_obs, np.float64)
                orig_err[:] = return_data_dict['Xco2_err'] # store the original errors, all of them, not just the ones to be inflated

                # have to do this by gain and surface type
                land_H = np.logical_and(return_data_dict['surface_type'][inflate_indices] == 1, return_data_dict['gain'][inflate_indices] == 'H')
                land_M = np.logical_and(return_data_dict['surface_type'][inflate_indices] == 1, return_data_dict['gain'][inflate_indices] == 'M')
                ocean = return_data_dict['surface_type'][inflate_indices] == 0
                for mode_name, idx in zip(['land_H', 'land_M', 'ocean'], [land_H, land_M, ocean]):
                    if idx.sum() > 0:
                        # what are the time and length scales for this mode/surface?
                        err_bin_length = self.rcf.get('ACOS.GOSAT.CO2.error.%s.binning.length'%mode_name, 'float', default=self.err_bin_length)
                        err_bin_time = self.rcf.get('ACOS.GOSAT.CO2.error.%s.binning.time'%mode_name, 'float', default=self.err_bin_time)
                        err_floor = self.rcf.get('ACOS.GOSAT.CO2.err_inflate.%s.floor'%mode_name, 'float', default=self.err_floor)

                        this_locs = locations[idx]
                        this_errs = orig_err[inflate_indices][idx]
                        this_secs = sample_seconds[idx]
                        new_errs, num_samples = sat_utils.errorInflation(this_secs, this_errs, this_locs, err_bin_time, err_bin_length, err_algo, err_floor)

                        xco2_err[idx] = new_errs
                        num_err_samples[idx] = num_samples

                return_data_dict['Xco2_err'][inflate_indices] = xco2_err
                return_data_dict['Xco2_err_orig'] = orig_err

                return_data_dict['err_inflate_nsamples'] = np.zeros(n_all_obs, np.int32)
                return_data_dict['err_inflate_nsamples'][inflate_indices] = num_err_samples

            if len(ymd_tuple) == 2:
                print_string = 'Read %i obs for %04i-%02i, of which %i will be assimilated'%((n_all_obs,) + ymd_tuple + (n_obs,))
            elif len(ymd_tuple) == 3:
                print_string = 'Read %i obs for %04i-%02i-%02i, of which %i will be assimilated'%((n_all_obs,) + ymd_tuple + (n_obs,))
            print(print_string)

        return return_data_dict, return_num_dict, aux_var_attrs

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, num_dict, aux_var_attrs = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
        # maintain a dictionary of dimensions to write and variable shapes
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs == 0:
            return

        self.SatObservation[self.tracer]['dimensions']['instruments'] = 1

        written_vars = []

        self.SatObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer]['file_attrs'] = {}

        # self.SatObservation[self.tracer]['file_attrs']['creation_time'] = datetime.now().strftime("%c")
        # for obs_type, obs_num in num_dict.items():
            # self.SatObservation[self.tracer]['file_attrs']['%s observations'%obs_type] = np.int32(obs_num)

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'GOSAT ACOS'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['pres_levels'].shape[1]
        n_lay = data_dict['co2_apri'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['p_surf'] = data_dict['surf_pres'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_surf'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_surf'] = [('unit', 'Pascal'), \
            ('description', 'Retrieved surface pressure')]
        written_vars.append('surf_pres')

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['surface_type'] = data_dict['surface_type'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['surface_type'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['surface_type'] = [('comment', '1 => land, 0 => ocean')]
        written_vars.append('surface_type')

        self.SatObservation[self.tracer][instr_grp]['gain'] = data_dict['gain']
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['gain'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['gain'] = \
            [('comment', 'H or M, denoting high and medium gain respectively')]
        written_vars.append('gain')

        self.SatObservation[self.tracer][instr_grp]['p_levels'] = data_dict['pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels'] = [('unit', 'Pascal'), \
            ('comment', 'Pressure boundaries for L2 retrieval, TOA first, ground last')]
        written_vars.append('pres_levels')

        if self.inflate_errors:
            # We should check for the existence of the variables in data_dict, because we may have asked for error inflation,
            # but not had any valid soundings on which to apply error inflation
            if 'Xco2_err_orig' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['XCO2_error_original'] = data_dict['Xco2_err_orig']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['XCO2_error_original'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['XCO2_error_original'] = \
                    [('unit', 'Dry air mole fraction in parts per million'), ('comment', 'Pre-inflation XCO2 errors from ACOS')]
                written_vars.append('Xco2_err_orig')

            if 'err_inflate_nsamples' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['num_samples_in_err_bin'] = data_dict['err_inflate_nsamples']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['num_samples_in_err_bin'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['num_samples_in_err_bin'] = [('comment', 'Number of samples averaged for error inflation')]
                written_vars.append('err_inflate_nsamples')

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('co2_apri')

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [('description', 'Column averaging kernel'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('avg_kernel')

        # Now the auxiliary variables
        for var_name, var_value in data_dict.items():
            if not var_name in written_vars:
                self.SatObservation[self.tracer][instr_grp][var_name] = var_value
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr',)
                if var_name in aux_var_attrs:
                    self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name] = []
                    for attr_name, attr_value in aux_var_attrs[var_name].items():
                        self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name].append((attr_name, attr_value))

class OCO2_test_biascorrection(Observations):
    """
    This is a very limited class which creates pseudo-obs for testing my online bias correction scheme. So it takes existing
    inputfile_YYYYMMDD.nc4 files and modifies the OCO2 soundings by artificially biasing them as follows:

    XCO2(land nadir)  = XCO2(raw) + 0.01 * co2_grad_del - 2.0 * albedo_1 + 0.002 * altitude
    XCO2(ocean glint) = XCO2(raw) - 0.1 * airmass - 0.15 * logDWS + 0.03 * dp

    so that these bias correction coefficients can later be retrieved with my online bias correction. This class should, however,
    be flexible enough to handle multiple instruments, such that if a satellite input file contains OCO2 and GOSAT and TCCON, it
    will only modify the OCO2 soundings.
    """
    def __init__(self, *args, **kwargs):
        super(OCO2_test_biascorrection, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.instrument = self.rcf.get('CO2.OCO2.instrument.group', 'int')

        if self.rcf.get('CO2.OCO2.optim.bias_param', 'bool', default=False):
            land_nadir_bias_spec = self.rcf.get('CO2.OCO2.land nadir.added_bias', default='').split() # should be, e.g., 'albedo,-4.3  altitude,0.1'
            self.land_nadir_bias = {}
            for atom in land_nadir_bias_spec:
                var_name = atom.split(',')[0].strip()
                var_value = float(atom.split(',')[1])
                self.land_nadir_bias[var_name] = var_value
            ocean_glint_bias_spec = self.rcf.get('CO2.OCO2.ocean glint.added_bias', default='').split()
            self.ocean_glint_bias = {}
            for atom in ocean_glint_bias_spec:
                var_name = atom.split(',')[0].strip()
                var_value = float(atom.split(',')[1])
                self.ocean_glint_bias[var_name] = var_value
            land_glint_bias_spec = self.rcf.get('CO2.OCO2.land glint.added_bias', default='').split()
            self.land_glint_bias = {}
            for atom in land_glint_bias_spec:
                var_name = atom.split(',')[0].strip()
                var_value = float(atom.split(',')[1])
                self.land_glint_bias[var_name] = var_value

    def AddBiasToFile(self, file_name):
        if not os.path.exists(file_name):
            return

        with my_Dataset(file_name, 'a') as fid:
            instr_name = 'instrument_%02i'%self.instrument
            try:
                instr_grp = fid.groups[self.tracer].groups[instr_name]
            except KeyError:
                return

            # get the ocean glint and land nadir indices from the instrument group
            surf_var = 'SURFACE_TYPE' if 'SURFACE_TYPE' in instr_grp.variables else 'surface_type'
            oper_var = 'OPERATION_MODE' if 'OPERATION_MODE' in instr_grp.variables else 'operation_mode'

            ln_idx = np.logical_and(instr_grp.variables[surf_var][:] == 1, instr_grp.variables[oper_var][:] == 0)
            og_idx = np.logical_and(instr_grp.variables[surf_var][:] == 0, instr_grp.variables[oper_var][:] == 1)
            lg_idx = np.logical_and(instr_grp.variables[surf_var][:] == 1, instr_grp.variables[oper_var][:] == 1)

            # read the offsets to be added for each mode
            ln_offset = self.rcf.get('CO2.OCO2.land nadir.added_offset', 'float', default=0.0)
            og_offset = self.rcf.get('CO2.OCO2.ocean glint.added_offset', 'float', default=0.0)
            lg_offset = self.rcf.get('CO2.OCO2.land glint.added_offset', 'float', default=0.0)

            # and the scalings to be added for each mode
            ln_scale = self.rcf.get('CO2.OCO2.land nadir.added_scale', 'float', default=1.0)
            og_scale = self.rcf.get('CO2.OCO2.ocean glint.added_scale', 'float', default=1.0)
            lg_scale = self.rcf.get('CO2.OCO2.land glint.added_scale', 'float', default=1.0)

            # construct the bias for land nadir and ocean glint
            ln_bias = np.zeros(ln_idx.sum(), np.float64) + ln_offset
            og_bias = np.zeros(og_idx.sum(), np.float64) + og_offset
            lg_bias = np.zeros(lg_idx.sum(), np.float64) + lg_offset

            for var_name, coeff in self.land_nadir_bias.items():
                ln_bias = ln_bias + coeff * instr_grp.variables[var_name][:][ln_idx]
            for var_name, coeff in self.ocean_glint_bias.items():
                og_bias = og_bias + coeff * instr_grp.variables[var_name][:][og_idx]
            for var_name, coeff in self.land_glint_bias.items():
                lg_bias = lg_bias + coeff * instr_grp.variables[var_name][:][lg_idx]

            # store the original column mixing in a separate variable
            if 'orig_column_mixing' in instr_grp.variables:
                # we have done this once already
                xco2 = instr_grp.variables['orig_column_mixing'][:]
            else:
                xco2 = instr_grp.variables['column_mixing'][:]
                xco2_dims = instr_grp.variables['column_mixing'].dimensions
                v = instr_grp.createVariable('orig_column_mixing', np.float64, xco2_dims)
                v[:] = xco2
                v.comment = 'Dry air column average mole fraction (ppm) before adding bias'

            # now add the biases to the correct soundings
            xco2[ln_idx] = ln_scale * xco2[ln_idx] + ln_bias
            xco2[og_idx] = og_scale * xco2[og_idx] + og_bias
            xco2[lg_idx] = lg_scale * xco2[lg_idx] + lg_bias

            instr_grp.variables['column_mixing'][:] = xco2

            # print debugging info
            print('Added land nadir bias to %6i soundings, land glint bias to %6i soundings, and ocean glint bias to %6i soundings in %s'%\
                (ln_idx.sum(), lg_idx.sum(), og_idx.sum(), os.path.basename(file_name)))
            print('Mean land nadir bias = %12.5g, land glint bias = %12.5g, ocean glint bias = %12.5g'%\
                (ln_bias.mean(), lg_bias.mean(), og_bias.mean()))

    def CombineDaysToMonth(self, year, month):
        # combine a bunch of inputfile_YYYYMMDD.nc4 to a single inputfile_YYYYMM.nc4
        input_dir = self.rcf.get('output.satellite.output.directory')
        sat_pfx = self.rcf.get('output.satellite.ipfile.prefix')
        instr_name = 'instrument_%02i'%self.instrument

        output_file = os.path.join(input_dir, sat_pfx + '%04i%02i.nc4'%(year, month))
        with my_Dataset(output_file, 'w') as ofid:
            ofid.createDimension('idate', 6)
            ogid_tr = ofid.createGroup(self.tracer)
            ogid_instr = ogid_tr.createGroup(instr_name)

            ogid_tr.createDimension('n_obs', 0)
            ogid_instr.createDimension('n_obs_instr', 0)
            counter = {'tracer': 0, 'instrument': 0}

            for day in range(1, calendar.monthrange(year, month)[1]+1):
                cur_date = datetime(year, month, day)
                input_file = os.path.join(input_dir, sat_pfx + cur_date.strftime("%Y%m%d.nc4"))
                if not os.path.exists(input_file):
                    continue

                with my_Dataset(input_file, 'r') as ifid:
                    igid_tr = ifid.groups[self.tracer]
                    igid_instr = igid_tr.groups[instr_name]

                    for igid, ogid, count_key in zip([igid_tr, igid_instr], [ogid_tr, ogid_instr], ['tracer', 'instrument']):
                        # dim_names = list(igid.dimensions.keys())
                        for dim_name in igid.dimensions.keys():
                            if dim_name not in ogid.dimensions:
                                ogid.createDimension(dim_name, len(igid.dimensions[dim_name]))

                        ipos = counter[count_key]
                        for var_name, var_data in igid.variables.items():
                            if var_name not in ogid.variables:
                                out_var = ogid.createVariable(var_name, var_data.dtype, var_data.dimensions)
                                for attr_name in var_data.ncattrs():
                                    setattr(out_var, attr_name, getattr(var_data, attr_name))
                            else:
                                out_var = ogid.variables[var_name]

                            N = var_data.shape[0]
                            out_var[ipos:ipos+N] = var_data[:]

                        ipos += N
                        counter[count_key] = ipos

    def SelectRandomSample(self, date_time, oper, surf):
        # Create an input file with a single sounding, by selecting from the 'biased' subfolder
        input_dir = os.path.join(self.rcf.get('output.satellite.output.directory'), 'biased')
        output_dir = self.rcf.get('output.satellite.output.directory')
        sat_pfx = self.rcf.get('output.satellite.ipfile.prefix')
        instr_name = 'instrument_%02i'%self.instrument

        input_file = os.path.join(input_dir, sat_pfx + date_time.strftime("%Y%m%d.nc4"))
        output_file = os.path.join(output_dir, sat_pfx + date_time.strftime("%Y%m%d.nc4"))
        if not os.path.exists(input_file):
            return

        with my_Dataset(input_file, 'r') as ifid, my_Dataset(output_file, 'w') as ofid:
            idx = np.logical_and(ifid.groups[self.tracer].groups[instr_name].variables['surface_type'][:] == surf, \
                    ifid.groups[self.tracer].groups[instr_name].variables['operation_mode'][:] == oper)
            idx = np.where(idx)[0] # numerical indices
            idx = random.choice(idx)

            ofid.createDimension('idate', 6)

            igid = ifid.groups[self.tracer]
            ogid = ofid.createGroup(self.tracer)

            ogid.createDimension('n_obs', 1)
            ogid.createDimension('instruments', len(igid.dimensions['instruments']))

            for var_name, var_data in igid.variables.items():
                v = ogid.createVariable(var_name, var_data.dtype, var_data.dimensions)
                v[:] = var_data[idx]
                for attr_name in var_data.ncattrs():
                    setattr(v, attr_name, getattr(var_data, attr_name))

            igid = igid.groups[instr_name]
            ogid = ogid.createGroup(instr_name)

            ogid.createDimension('n_obs_instr', 1)
            ogid.createDimension('n_lay', len(igid.dimensions['n_lay']))
            ogid.createDimension('n_lev', len(igid.dimensions['n_lev']))

            for var_name, var_data in igid.variables.items():
                v = ogid.createVariable(var_name, var_data.dtype, var_data.dimensions)
                v[:] = var_data[idx]
                for attr_name in var_data.ncattrs():
                    setattr(v, attr_name, getattr(var_data, attr_name))

    def __call__(self):
        output_dir = self.rcf.get('output.satellite.output.directory')
        output_pfx = self.rcf.get('output.satellite.ipfile.prefix')
        all_dates = []
        cur_date = self.StartDate
        while cur_date < self.EndDate:
            all_dates.append(cur_date)
            cur_date += timedelta(days=1)
        for cur_date in all_dates:
            fileName = os.path.join(output_dir, output_pfx + cur_date.strftime("%Y%m%d.nc4"))
            self.AddBiasToFile(fileName)

class ObsPack_Junjie_ROSES_2021(Observations):

    def __init__(self, *args, **kwargs):
        super(ObsPack_Junjie_ROSES_2021, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        # What should the sampling strategy be?
        self.sampling_strategy = self.rcf.get('CO2.obspack.sampling.strategy', 'int')
        # We add flags to (optionally) disable the assimilation of these data
        self.assimilate = self.rcf.get('CO2.point.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CO2.point.unassimilate.mdm', 'float')

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        self.latest_site_id = 1
        self.site_id_dict = {}

        # Sometimes Junjie's files will have an obs that we will not find in the pickle files
        self.altitude_dict = {
            'co2_shm_surface-flask_1_representative'    : 28.0,
            'co2_thd_surface-flask_1_representative'    : 112.0,
            'co2_bhd_surface-flask_1_representative'    : 95.0,
            'co2_smo_surface-flask_1_representative'    : 60.3,
            'co2_owa_surface-insitu_68_allhours'        : 787.0,
            'co2_brw_surface-flask_1_representative'    : 27.5,
            'co2_bhd_surface-insitu_15_baseline'        : 95.0,
            'co2_ong_surface-insitu_68_allhours'        : 1404.0,
            'co2_poc_shipboard-flask_1_representative'  : 20.0,
            'co2_mid_surface-flask_1_representative'    : 16.0,
            'co2_chr_surface-flask_1_representative'    : 5.0,
            'co2_cba_surface-flask_1_representative'    : 57.0,
            'co2_kum_surface-flask_1_representative'    : 8.0,
        }

    def ParseFile(self, file_name, cur_date):
        ret_dict = {}

        # load the obspack summary file for reading the altitude, which is missing from Junjie's file
        obspack_summary_file = cur_date.strftime(self.rcf.get('CO2.obspack.summary.file'))
        with gzip.GzipFile(obspack_summary_file, 'rb') as fid:
            D_ = json.load(fid)
            alt_dict = dict(list(zip(D_['obspack_id'], D_['altitude'])))

        with my_Dataset(file_name, 'r') as fid:
            hours_elapsed = fid.variables['time'][:]
            if not np.all(np.logical_and(hours_elapsed >= 0.0, hours_elapsed < 24.0)):
                raise RuntimeError('File %s contains obs from other days'%file_name)

            ret_dict['times'] = np.array([cur_date + timedelta(hours=float(h)) for h in hours_elapsed])
            ret_dict['lat'] = fid.variables['latitude'][:]
            ret_dict['lon'] = fid.variables['longitude'][:]
            # ret_dict['alt'] = fid.variables['height'][:] # Junjie didn't give me altitude
            ret_dict['co2'] = 1.0e6 * fid.variables['CO2'][:]
            co2_unc = fid.variables['CO2-uncertainty'][:]
            ret_dict['co2_err'] = np.where(np.abs(co2_unc)>1.0, 1.0E34, 1.0e6*co2_unc)

            # Parse the obspack_id to construct/get site_id and fill in altitude
            obspack_ids = [''.join(s) for s in fid.variables['obspack_id'][:]]
            ret_dict['obspack_id'] = obspack_ids
            ret_dict['site_id'] = -999 * np.ones(len(ret_dict['co2']), np.int32)
            ret_dict['alt'] = -999 * np.ones(len(ret_dict['co2']), np.float32)

            for i_obs, obspack_id in enumerate(obspack_ids):
                dataset_spec = obspack_id.split('~')[1]

                if dataset_spec in self.site_id_dict:
                    site_id = self.site_id_dict[dataset_spec]
                else:
                    site_id = self.latest_site_id
                    self.site_id_dict[dataset_spec] = site_id
                    self.latest_site_id += 1

                ret_dict['site_id'][i_obs] = site_id

                try:
                    ret_dict['alt'][i_obs] = alt_dict[obspack_id]
                except KeyError:
                    site_spec = obspack_id.split('~')[1]
                    try:
                        ret_dict['alt'][i_obs] = self.altitude_dict[site_spec]
                        self.log_message(self.point_obs_log_file, 'Could not find %s on %s (index %i), but filled it in'%(obspack_id, cur_date.strftime('%Y-%m-%d'), i_obs), False)
                    except KeyError:
                        self.log_message(self.point_obs_log_file, 'Could not find %s on %s (index %i)'%(obspack_id, cur_date.strftime('%Y-%m-%d'), i_obs), True)

        return ret_dict

    def ConsolidateObs(self, **kwargs):
        new_site_dict = kwargs['new_site_dict'] if 'new_site_dict' in kwargs else True
        if not new_site_dict:
            site_dict = self.Load_prev_site_ids()
            # go from a numeric_id -> site_spec mapping to a site_spec -> numeric_id mapping
            self.site_id_dict = {}
            for k,v in site_dict.items():
                self.site_id_dict[v] = k
            if len(site_dict.keys()) == 0: # must be that previous periods had no observations
                self.latest_site_id = 1
            else:
                self.latest_site_id = max(site_dict.keys()) + 1

        write_dict = defaultdict(list)
        file_pattern = self.rcf.get('CO2.obspack.daily.filename')
        cur_date = self.StartDate
        while cur_date < self.EndDate:
            file_name = cur_date.strftime(file_pattern)
            if os.path.exists(file_name):
                data_dict = self.ParseFile(file_name, cur_date)
                for key, value in data_dict.items():
                    write_dict[key].extend(value)
            else:
                print('%s does not exist'%file_name)
            cur_date += timedelta(days=1)

        # sort by time
        sort_order = np.argsort(write_dict['times'])
        for k,v in write_dict.items():
            write_dict[k] = np.array(v)[sort_order]

        n_obs = len(write_dict['co2'])
        write_dict['samp_strat'] = self.sampling_strategy * np.ones(n_obs, np.int16)

        # convert self.site_id_dict to a dictionary with site ids as keys
        site_dict = {}
        for k,v in self.site_id_dict.items():
            site_dict[v] = k
        checkDir(self.site_id_save_file)
        with open(self.site_id_save_file, 'wb') as fid:
            pickle.dump(site_dict, fid, pickle.HIGHEST_PROTOCOL)

        return write_dict

    def __call__(self, **kwargs):
        write_dict = self.ConsolidateObs(**kwargs)
        n_obs = len(write_dict['co2'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = write_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = write_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['co2_err'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('comment', 'These data will not be assimilated')]
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in write_dict['times']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = write_dict['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = write_dict['site_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['obspack_id'] = write_dict['obspack_id']
        self.PointObservation[self.tracer]['variable_shapes']['obspack_id'] = ('id',)

class OCO2_Junjie_ROSES_2021(Observations):

    def __init__(self, *args, **kwargs):
        super(OCO2_Junjie_ROSES_2021, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.split_period = self.rcf.get('output.satellite.split.period')
        self.sampling_strategy = self.rcf.get('satellite.OCO2.CO2.sampling.strategy', 'int')
        self.assimilate = self.rcf.get('OCO2.CO2.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')
        self.assimilated_data_types = self.rcf.get('satellite.OCO2.CO2.data_types').split()
        self.instrument = self.rcf.get('CO2.OCO2.instrument.group', 'int')

    def readData(self, file_name, cur_date):
        # This is specifically for daily files created by Junjie Liu
        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:
            all_times = np.array([cur_date + timedelta(hours=float(h)) for h in fid.variables['time'][:]])
            time_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times])
            if not np.all(time_idx):
                err_msg = '%i soundings in %s do not fall between %s and %s'%\
                    ((~time_idx).sum(), file_name, self.StartDate.strftime('%d %b %Y'), self.EndDate.strftime('%d %b %Y'))
                raise RuntimeError(err_msg)

            return_dict['num obs'] = {'total': len(fid.dimensions['nSamples'])}
            return_dict['var names'] = []

            return_dict['latitude'] = fid.variables['latitude'][:]
            return_dict['longitude'] = fid.variables['longitude'][:]
            return_dict['times'] = all_times

            return_dict['var names'].extend(['latitude', 'longitude', 'times'])

            return_dict['Xco2'] = 1.0e6 * fid.variables['xCO2'][:]
            return_dict['Xco2_err'] = 1.0e6 * fid.variables['xCO2-uncertainty'][:]

            return_dict['var names'].extend(['Xco2', 'Xco2_err'])

            return_dict['pres_levels'] = 100.0 * fid.variables['pressure'][:] # in Pa, surface to top
            return_dict['surf_pres'] = 100.0 * fid.variables['pressure'][:,0] # in Pa

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # The averaging kernels and prior profiles have to be re-gridded to mid-levels
            raw_co2_apri = 1.0e6 * fid.variables['CO2-apriori'][:]
            raw_ak = fid.variables['xCO2-averagingKernel'][:]/fid.variables['xCO2-pressureWeight'][:] # to get back to the lite file definition of AK
            mid_levels = 0.5*(return_dict['pres_levels'][:,1:] + return_dict['pres_levels'][:,:-1])
            n_obs, n_lev = raw_ak.shape

            return_dict['avg_kernel'] = np.zeros((n_obs, n_lev-1), np.float64)
            return_dict['co2_apri'] = np.zeros((n_obs, n_lev-1), np.float64)
            for i_obs in range(n_obs):
                # there is a strange bug in some of Junjie's files, looks like instead of pressures she has put pressure weighting functions
                if np.all(return_dict['pres_levels'][i_obs] < 1.0):
                    raise RuntimeError('Please check obs %i in %s'%(i_obs,file_name))
                if np.any(np.diff(return_dict['pres_levels'][i_obs]) > 0.0):
                    raise RuntimeError('Please check obs %i in %s'%(i_obs,file_name))

                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs][::-1], raw_ak[i_obs][::-1], k=1)
                ak_new = spl(mid_levels[i_obs])
                return_dict['avg_kernel'][i_obs] = ak_new
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs][::-1], raw_co2_apri[i_obs][::-1], k=1)
                return_dict['co2_apri'][i_obs] = spl(mid_levels[i_obs])

            return_dict['var names'].extend(['avg_kernel', 'co2_apri'])

        return return_dict

    def readPeriod(self, ymd_tuple):
        modes_to_num = {
            'LN': {'surface': 1, 'mode': 0},
            'LG': {'surface': 1, 'mode': 1},
            'OG': {'surface': 0, 'mode': 1},
        }
        return_data_dict = defaultdict(list)

        for mode in self.assimilated_data_types:
            file_patt = self.rcf.get('satellite.OCO2.CO2.%s.file_pattern'%mode)
            files_to_read = {}
            if len(ymd_tuple) == 3:
                jd = datetime(ymd_tuple[0], ymd_tuple[1], ymd_tuple[2])
                file_name = jd.strftime(file_patt)
                if os.path.exists(file_name):
                    files_to_read[jd] = file_name
            elif len(ymd_tuple) == 2:
                num_days = calendar.monthrange(ymd_tuple[0], ymd_tuple[1])[1]
                for day in range(1, num_days+1):
                    jd = datetime(ymd_tuple[0], ymd_tuple[1], day)
                    file_name = jd.strftime(file_patt)
                    if os.path.exists(file_name):
                        files_to_read[jd] = file_name

            for cur_date, file_name in files_to_read.items():
                new_dict = self.readData(file_name, cur_date)
                if not new_dict: # no valid data points returned
                    continue

                var_names = new_dict['var names']
                for var_name in var_names:
                    return_data_dict[var_name].extend(new_dict[var_name])

                nobs = new_dict['num obs']['total']
                surf_type = modes_to_num[mode]['surface'] * np.ones(nobs, dtype=np.int8)
                oper_mode = modes_to_num[mode]['mode'] * np.ones(nobs, dtype=np.int8)
                return_data_dict['surface_type'].extend(surf_type)
                return_data_dict['operation_mode'].extend(oper_mode)

        if return_data_dict: # some data have been read in
            var_names.extend(['surface_type', 'operation_mode'])
            # Sort according to time and convert to arrays
            sort_order = np.argsort(return_data_dict['times'])
            for var_name in var_names:
                return_data_dict[var_name] = np.array(return_data_dict[var_name])[sort_order]

            # Get rid of NaNs and Infs from some key variables
            invalid_idx = np.zeros(len(return_data_dict['times']), bool)
            invalid_idx[:] = False
            key_variables = self.rcf.get('satellite.OCO2.ACOS.check.valid_vars', default='').split()
            for key_var in key_variables:
                v = return_data_dict[key_var]
                if v.ndim == 1:
                    invalid_idx = np.logical_or.reduce((invalid_idx, np.isnan(v), np.isinf(v)))
                else:
                    nx = v.shape[0]
                    for i in range(nx):
                        invalid_idx[i] = invalid_idx[i] or np.any(np.isnan(v[i])) or np.any(np.isinf(v[i]))

            if np.any(invalid_idx):
                self.log_message(self.sat_obs_log_file, 'WARNING :: %i invalid value(s) in %s'%(invalid_idx.sum(), repr(ymd_tuple)), True)
                for k, v in return_data_dict.items():
                    return_data_dict[k] = v[~invalid_idx]

            n_obs = len(return_data_dict['times'])
            if len(ymd_tuple) == 2:
                print_string = 'Read %i obs for %04i-%02i'%((n_obs,) + ymd_tuple)
            elif len(ymd_tuple) == 3:
                print_string = 'Read %i obs for %04i-%02i-%02i'%((n_obs,) + ymd_tuple)
            self.log_message(self.sat_obs_log_file, print_string, True)

        return return_data_dict

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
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

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'OCO2 ACOS'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['pres_levels'].shape[1]
        n_lay = data_dict['co2_apri'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['p_surf'] = data_dict['surf_pres'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_surf'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_surf'] = [
            ('unit', 'Pascal'),
            ('description', 'Retrieved surface pressure'),
            ]
        written_vars.append('surf_pres')

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['surface_type'] = data_dict['surface_type'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['surface_type'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['surface_type'] = [('comment', '1 => land, 0 => ocean')]
        written_vars.append('surface_type')

        self.SatObservation[self.tracer][instr_grp]['operation_mode'] = data_dict['operation_mode'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['operation_mode'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['operation_mode'] = [
            ('comment', '0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target'),
            ]
        written_vars.append('operation_mode')

        self.SatObservation[self.tracer][instr_grp]['p_levels'] = data_dict['pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels'] = [
            ('unit', 'Pascal'),
            ('comment', 'Pressure boundaries for L2 retrieval, ground first, TOA last'),
            ]
        written_vars.append('pres_levels')

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [
            ('unit', 'Dry air mole fraction in parts per million'),
            ('comment', 'First index is the surface, last index is the TOA'),
            ]
        written_vars.append('co2_apri')

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [
            ('description', 'Column averaging kernel'),
            ('comment', 'First index is the surface, last index is the TOA'),
            ]
        written_vars.append('avg_kernel')

class OCO2(Observations):

    def __init__(self, *args, **kwargs):
        super(OCO2, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.instrument_name = kwargs['instrument'] if 'instrument' in kwargs else 'OCO2'
        self.split_period = self.rcf.get('output.satellite.split.period')
        self.sampling_strategy = self.rcf.get('satellite.%s.CO2.sampling.strategy'%self.instrument_name, 'int')
        self.assimilate = self.rcf.get('%s.CO2.assimilate'%self.instrument_name, 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')
        self.inflate_errors = self.rcf.get('satellite.%s.CO2.error.inflate'%self.instrument_name, 'bool', default=False)
        if self.inflate_errors:
            self.err_bin_time = self.rcf.get('satellite.%s.CO2.error.binning.time'%self.instrument_name, 'float')
            self.err_bin_length = self.rcf.get('satellite.%s.CO2.error.binning.length'%self.instrument_name, 'float')
            self.err_floor = self.rcf.get('satellite.%s.CO2.err_inflate.floor'%self.instrument_name, 'float', default=0.0)
        # What should be the instrument number? Different from 1, to catch bugs, since I might have coded "1" as the default number somewhere
        self.instrument = self.rcf.get('CO2.%s.instrument.group'%self.instrument_name, 'int')

    def correctResidualFPBias(self, xco2, oper_mode, surf_type, footprints):
        """
        In the v7101 release of the lite files, there are some residual biases in the bias corrected XCO2 that are depdenent
        on the footprint.(Table 5 of the users' guide). For coding this up, remember that glint is oper_mode 1, nadir is
        oper_mode 0, and target is oper_mode 2; land is surf_type 1, ocean is surf_type 0. The dictionary fp_bias has keys
        (surf_type, oper_mode).
        """
        xco2_ret = np.zeros_like(xco2)
        xco2_ret[:] = xco2

        for (st, om) in self.fp_bias.keys():
            # do we also need to apply a global scaling?
            sounding_idx = np.logical_and(np.ma.masked_equal(surf_type, st).mask, np.ma.masked_equal(oper_mode, om).mask)
            # these are the soundings for this surface type and operation mode
            if sounding_idx.sum() > 0:
                fp = footprints[sounding_idx] - 1 # 1 subtracted to serve as array indices
                residual_bias = self.fp_bias[(st,om)][fp]
                xco2_ret[sounding_idx] = xco2[sounding_idx] - residual_bias

        return xco2_ret

    def readData(self, file_name):
        # This should work for general L2 lite files produced by Chris O'Dell, and may need to be modified for specific releases
        use_qf = self.rcf.get('satellite.%s.ACOS.quality_flag'%self.instrument_name, 'bool') # whether to use Chris O'Dell's quality flag or not
        xco2_varname = self.rcf.get('satellite.%s.ACOS.CO2.varname'%self.instrument_name) # whether we want to assimilate XCO2 with or without bias correction
        correct_fp_bias = self.rcf.get('satellite.%s.ACOS.CO2.correct.fp_bias'%self.instrument_name, 'bool', default=False) # usually true if you want to optimize bias correction parameters
        max_warn_level = self.rcf.get('satellite.%s.ACOS.max.warn_level'%self.instrument_name, 'int', default=19)

        # We could either read only 'valid' soundings, or read all soundings and only assimilate 'valid' ones
        read_all_soundings = self.rcf.get('satellite.%s.ACOS.CO2.sample.all'%self.instrument_name, 'bool', default=False)

        # There can be restrictions per mode, e.g., we might want to cut off ocean glint soundings below 40S
        restrict_dict = {'land nadir': {}, 'land glint': {}, 'ocean glint': {}}
        for mode in restrict_dict.keys():
            restrict_vars = self.rcf.get('satellite.%s.ACOS.%s.restrict.vars'%(self.instrument_name, mode), default='').split() # a list such as 'Retrieval/albedo_2 Preprocessors/h2o_ratio ...'
            for restrict_var in restrict_vars:
                var_name = restrict_var.split('/')[-1]
                key_name = 'satellite.%s.ACOS.%s.restrict.%s'%(self.instrument_name,mode,var_name)
                restrict_val_string = self.rcf.get(key_name).split()
                if len(restrict_val_string) == 1:
                    restrict_dict[mode][restrict_var] = [int(restrict_val_string[0])]
                elif len(restrict_val_string) == 2:
                    restrict_dict[mode][restrict_var] = [float(s) for s in restrict_val_string]
                else:
                    raise ValueError('%s must be either a single value or a pair of values'%key_name)

        # There can also be global restrictions, e.g., 'only land nadir data', or 'no data with SZA > 10'
        global_var_bounds = {}
        restrict_vars = self.rcf.get('satellite.%s.ACOS.restrict.vars'%self.instrument_name, default='').split() # a list such as 'Retrieval/surface_type Preprocessors/h2o_ratio ...'
        for restrict_var in restrict_vars:
            var_name = restrict_var.split('/')[-1]
            key_name = 'satellite.%s.ACOS.restrict.%s'%(self.instrument_name,var_name)
            restrict_val_string = self.rcf.get(key_name).split()
            if len(restrict_val_string) == 1:
                global_var_bounds[restrict_var] = [int(restrict_val_string[0])]
            elif len(restrict_val_string) == 2:
                global_var_bounds[restrict_var] = [float(s) for s in restrict_val_string]
            else:
                raise ValueError('%s must be either a single value or a pair of values'%key_name)

        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:

            n_sound = len(fid.dimensions['sounding_id'])

            # First, we need to classify the soundings
            # From the variable comment: "0=ocean;1=land"
            surface_type = fid.groups['Retrieval'].variables['surface_type'][:]
            # From the variable comment: "OCO-2 Operation Mode: 0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target"
            oper_mode = fid.groups['Sounding'].variables['operation_mode'][:]
            # We will reject the transition data, because it has not been looked at in detail by the L2 team. Target mode
            # data will have its own warn level threshold. Nadir ocean data should be rejected. Both glint land and ocean
            # data will be used, but with their individual warn levels.

            # We need to distinguish six types of soundings
            nadir_land  = np.logical_and(surface_type == 1, oper_mode == 0) ; N_nadir_land  = nadir_land.sum()
            nadir_ocean = np.logical_and(surface_type == 0, oper_mode == 0) ; N_nadir_ocean = nadir_ocean.sum() # Annmarie says these are horrible
            glint_land  = np.logical_and(surface_type == 1, oper_mode == 1) ; N_glint_land  = glint_land.sum()
            glint_ocean = np.logical_and(surface_type == 0, oper_mode == 1) ; N_glint_ocean = glint_ocean.sum()
            target_mode = (oper_mode == 2) ; N_target     = target_mode.sum()
            trans_mode  = (oper_mode == 3) ; N_transition = trans_mode.sum()

            # each sounding must be one of the above six types, so their sum should be the total number of soundings
            if n_sound != N_nadir_land + N_nadir_ocean + N_glint_land + N_glint_ocean + N_target + N_transition:
                err_msg = 'There are %i land nadir, %i ocean nadir, %i land glint, %i ocean glint, %i target and %i transition soundings, which do not add up to %i'%\
                    (N_nadir_land, N_nadir_ocean, N_glint_land, N_glint_ocean, N_target, N_transition, n_sound)
                raise RuntimeError(err_msg)

            try:
                warn_levels = fid.variables['warn_level'][:] # integers from 0 to 19 up to v7b, 0 to 5 from v8 onward

                # Up until OCO2 v8 data, the warn levels were in the lite files, and we could use them to select opration mode and
                # surface type to assimilate. E.g., if we only wanted land nadir, we could set satellite.OCO2.ACOS.nadir.land.warn_thres
                # to 19 (or 6, for v8, max_warn_level in general), and all other warn level thresholds to -1.
                gl_thresh = self.rcf.get('satellite.OCO2.ACOS.glint.land.warn_thres', 'int', default=max_warn_level)
                go_thresh = self.rcf.get('satellite.OCO2.ACOS.glint.ocean.warn_thres', 'int', default=max_warn_level)
                nl_thresh = self.rcf.get('satellite.OCO2.ACOS.nadir.land.warn_thres', 'int', default=max_warn_level)
                no_thresh = self.rcf.get('satellite.OCO2.ACOS.nadir.ocean.warn_thres', 'int', default=-1)
                tg_thresh = self.rcf.get('satellite.OCO2.ACOS.target.warn_thres', 'int', default=-1)
                tr_thresh = self.rcf.get('satellite.OCO2.ACOS.transition.warn_thres', 'int', default=-1)

                valid_idx = np.logical_or.reduce( (
                    np.logical_and(nadir_land,  warn_levels <= nl_thresh),
                    np.logical_and(nadir_ocean, warn_levels <= no_thresh),
                    np.logical_and(glint_land,  warn_levels <= gl_thresh),
                    np.logical_and(glint_ocean, warn_levels <= go_thresh),
                    np.logical_and(target_mode, warn_levels <= tg_thresh),
                    np.logical_and(trans_mode,  warn_levels <= tr_thresh),
                    ) )

            except KeyError:
                # B9 does not have warn levels
                valid_idx = np.ones(n_sound, dtype=bool)
                # warn_levels = np.zeros(n_sound, dtype=np.int32)

            # We can further filter by Chris O'Dell's xco2_quality_flag.
            if use_qf:
                valid_idx_qf = (fid.variables['xco2_quality_flag'][:] == 0)
                valid_idx = np.logical_and(valid_idx, valid_idx_qf)

            # Filter out lat/lon values to avoid trouble later
            valid_idx_lat = np.logical_and(fid.variables['latitude'][:] > -90., fid.variables['latitude'][:] < 90.)
            valid_idx = np.logical_and(valid_idx, valid_idx_lat)
            valid_idx_lon = np.logical_and(fid.variables['longitude'][:] > -180., fid.variables['longitude'][:] < 180.)
            valid_idx = np.logical_and(valid_idx, valid_idx_lon)

            # If there are global restrictions on some variables, filter them here
            for aux_var, var_bounds in global_var_bounds.items():
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]

                if len(var_bounds) == 1:
                    var_exact = var_bounds[0]
                    rejected_idx = np.ma.masked_not_equal(var_obj[:], var_exact).mask
                else:
                    var_min, var_max = var_bounds
                    rejected_idx = np.ma.masked_outside(var_obj[:], var_min, var_max).mask

                # rejected_idx is False for valid soundings, True for rejected soundings
                if np.any(rejected_idx):
                    n_reject = (rejected_idx).sum()
                    print('INFO: %i soundings do not meet restriction on %s'%(n_reject, aux_var))
                    valid_idx = np.logical_and(valid_idx, ~rejected_idx)

            # We can further filter by restrictions imposed by auxiliary variables
            for mode, mode_mask in zip(['land nadir', 'land glint', 'ocean glint'], [nadir_land, glint_land, glint_ocean]):
                for aux_var, var_bounds in restrict_dict[mode].items():
                    try:
                        grp_name, var_name = aux_var.split('/')
                        var_obj = fid.groups[grp_name].variables[var_name]
                    except ValueError:
                        var_name = aux_var
                        var_obj = fid.variables[aux_var]

                    # This new limit only applies to soundings of this mode
                    if len(var_bounds) == 1:
                        var_exact = var_bounds[0]
                        rejected_idx = np.logical_and(np.ma.masked_not_equal(var_obj[:], var_exact).mask, mode_mask)
                    else:
                        var_min, var_max = var_bounds
                        rejected_idx = np.logical_and(np.ma.masked_outside(var_obj[:], var_min, var_max).mask, mode_mask)

                    # rejected_idx is False for valid soundings, True for rejected soundings
                    if np.any(rejected_idx):
                        n_reject = (rejected_idx).sum()
                        print('INFO: %i soundings in mode %s do not meet restriction on %s'%(n_reject, mode, aux_var))
                        valid_idx = np.logical_and(valid_idx, ~rejected_idx)

            # Check whether all the soundings fall within StartDate and EndDate
            all_times = np.array([datetime(*d) for d in fid.variables['date'][:,:6]])
            time_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times])
            if not np.all(time_idx):
                err_msg = '%i soundings in %s do not fall between %s and %s'%\
                    ((~time_idx).sum(), file_name, self.StartDate.strftime('%d %b %Y'), self.EndDate.strftime('%d %b %Y'))
                raise RuntimeError(err_msg)
            #valid_idx = np.logical_and(time_idx, valid_idx)

            if read_all_soundings:
                read_idx = np.arange(n_sound)
            else:
                read_idx = valid_idx

                # Recompute the number of different obs types from the valid ones
                N_nadir_land  = nadir_land[valid_idx].sum()
                N_nadir_ocean = nadir_ocean[valid_idx].sum()
                N_glint_land  = glint_land[valid_idx].sum()
                N_glint_ocean = glint_ocean[valid_idx].sum()
                N_target      = target_mode[valid_idx].sum()
                N_transition  = trans_mode[valid_idx].sum()
                n_sound       = valid_idx.sum()

            return_dict['num obs'] = {}
            return_dict['num obs']['nadir land'] = N_nadir_land ; return_dict['num obs']['nadir ocean'] = N_nadir_ocean
            return_dict['num obs']['glint land'] = N_glint_land ; return_dict['num obs']['glint ocean'] = N_glint_ocean
            return_dict['num obs']['target'] = N_target ; return_dict['num obs']['transition'] = N_transition
            return_dict['num obs']['total'] = n_sound

            return_dict['var names'] = []

            if read_all_soundings:
                return_dict['assimilate'] = np.where(valid_idx, 1, 0).astype(np.int8)
                return_dict['var names'].append('assimilate')

            # now read the relevant variables
            return_dict['latitude'] = fid.variables['latitude'][:][read_idx]
            return_dict['longitude'] = fid.variables['longitude'][:][read_idx]
            return_dict['times'] = all_times[read_idx]

            return_dict['var names'].extend(['latitude', 'longitude', 'times'])

            if correct_fp_bias:
                try:
                    xco2_prebias = fid.variables[xco2_varname][:][read_idx]
                except KeyError:
                    xco2_prebias = fid.groups['Retrieval'].variables[xco2_varname][:][read_idx]
                footprints = fid.groups['Sounding'].variables['footprint'][:][read_idx]
                return_dict['Xco2'] = self.correctResidualFPBias(xco2_prebias, oper_mode[read_idx], surface_type[read_idx], footprints)
            else:
                return_dict['Xco2'] = fid.variables[xco2_varname][:][read_idx]

            return_dict['Xco2_err'] = fid.variables['xco2_uncertainty'][:][read_idx]
            if read_all_soundings:
                return_dict['Xco2_err'][~valid_idx] = self.unassim_mdm

            return_dict['var names'].extend(['Xco2', 'Xco2_err'])

            # pressure levels (in the file they are oriented TOA to surface)
            return_dict['pres_levels'] = 100.0 * fid.variables['pressure_levels'][:][read_idx] # in Pa, from TOA to surface
            return_dict['surf_pres'] = 100.0 * fid.groups['Retrieval'].variables['psurf'][:][read_idx]

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # The averaging kernel, prior profile and pressure weighting function have to be re-gridded to mid-levels
            raw_co2_apri = fid.variables['co2_profile_apriori'][:][read_idx]
            raw_ak = fid.variables['xco2_averaging_kernel'][:][read_idx]
            #raw_pwf = fid.variables['pressure_weight'][:][read_idx]
            mid_levels = 0.5*(return_dict['pres_levels'][:,1:] + return_dict['pres_levels'][:,:-1])
            layer_thickness = np.diff(return_dict['pres_levels'], axis=1)
            n_obs, n_lev = raw_ak.shape

            return_dict['avg_kernel'] = np.zeros((n_obs, n_lev-1), np.float64)
            return_dict['co2_apri'] = np.zeros((n_obs, n_lev-1), np.float64)
            # What Chris calls the normalized averaging kernel -- standard since ACOS B3.5 -- is different from ACOS B3.4
            # and below. If A is the formal 20x20 averaging kernel in mixing ratio space, then a_i = (A^T h)_i/h_i, where
            # h = \delta_P/Psurf is the pressure weighting vector. Therefore, to interpolate to mid-levels, we do not need
            # to divide by the pressure weighting function.
            for i_obs in range(n_obs):
                ak_norm = raw_ak[i_obs] # still 20 values
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], ak_norm, k=1) # same as UnivariateSpline with smoothing forced to 0
                ak_new = spl(mid_levels[i_obs])
                #pwf_new = layer_thickness[i_obs]/return_dict['surf_pres'][i_obs]
                return_dict['avg_kernel'][i_obs] = ak_new
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], raw_co2_apri[i_obs], k=1)
                return_dict['co2_apri'][i_obs] = spl(mid_levels[i_obs])

            return_dict['var names'].extend(['avg_kernel', 'co2_apri'])

            # Now read some auxiliary variables for diagnosing problems
            aux_vars = self.rcf.get('satellite.OCO2.ACOS.auxiliary.variables').split()
            aux_var_attrs = {}
            for aux_var in aux_vars:
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]

                # If there are missing values, raise a warning
                var_values = var_obj[:][read_idx]
                if isinstance(var_values, np.ma.masked_array):
                    return_dict[var_name] = var_values.data
                    if any(var_values.mask):
                        missing_value = getattr(var_obj, 'missing_value')
                        sys.stderr.write('WARNING :: variable %s in file %s has %i masked/missing values\n'%\
                            (var_name, file_name, var_values.mask.sum()))
                else:
                    return_dict[var_name] = var_values

                return_dict['var names'].append(var_name)

                aux_var_attrs[var_name] = {}
                for attr_name in var_obj.ncattrs():
                    aux_var_attrs[var_name][attr_name] = getattr(var_obj, attr_name)

            return_dict['aux var attrs'] = aux_var_attrs

        return return_dict

    def AdditionalBiasCorrection(self, data_dict):
        """
        Sometimes we need to apply an additional bias correction to already bias-corrected XCO2. E.g., Chris O'Dell thinks that
        there is a bias dependent on s31 which he hasn't taken out from the bias-corrected XCO2. So we estimate the size of that
        bias correction here.
        """
        bias = np.zeros(data_dict['Xco2'].shape, np.float64)
        # What are the additional parameters against which to bias correct?
        additional_bc_params = self.rcf.get('satellite.OCO2.ACOS.additional.bc.params', default='').split() # a list such as 's31 airmass'
        for param_name in additional_bc_params:
            for mode, mode_name in zip([0, 1, 2, 3], ['nadir', 'glint', 'target', 'transition']):
                for surf, surf_name in zip([0, 1], ['ocean', 'land']):
                    key_name = 'satellite.OCO2.ACOS.bc_coeffs.%s.%s'%(surf_name, mode_name)
                    if key_name not in self.rcf:
                        continue

                    key_vals = self.rcf.get(key_name).split() # list such as 7.0 0.2
                    slope = float(key_vals[0]) ; offset = float(key_vals[1])
                    idx = np.logical_and(data_dict['surface_type'] == surf, data_dict['operation_mode'] == mode)
                    if idx.sum() == 0:
                        continue

                    bias[idx] = bias[idx] + slope * (data_dict[param_name][idx] - offset)

                    # Debug
                    print("Added bias to %i %s %s soundings (out of %i) against %s"%(idx.sum(), surf_name, mode_name, n_obs, param_name))
                    # End debug

        return bias

    def readPeriod(self, ymd_tuple):
        # ymd_tuple can either be (year, month) or (year, month, day)
        return_data_dict = defaultdict(list)
        return_num_dict = defaultdict(int)
        aux_var_attrs = {}

        if len(self.filename_dict[ymd_tuple]) > 0:

            for file_name in self.filename_dict[ymd_tuple]:
                new_dict = self.readData(file_name)

                if not new_dict: # no valid data points returned
                    continue

                var_names = new_dict['var names']
                for var_name in var_names:
                    return_data_dict[var_name].extend(new_dict[var_name])

                if 'num obs' in new_dict:
                    for obs_type, n_obs in new_dict['num obs'].items():
                        return_num_dict[obs_type] += n_obs

                try:
                    aux_var_attrs = new_dict['aux var attrs']
                except KeyError:
                    aux_var_attrs = {}

        if return_data_dict: # some data have been read in

            # Sort according to time and convert to arrays
            sort_order = np.argsort(return_data_dict['times'])
            #if 'sounding_id' in return_data_dict:
                #sort_order = np.argsort(return_data_dict['sounding_id'])
            #else:
                #sort_order = np.argsort(return_data_dict['times'])
            for var_name in var_names:
                return_data_dict[var_name] = np.array(return_data_dict[var_name])[sort_order]

            # Get rid of NaNs and Infs from some key variables
            invalid_idx = np.zeros(len(return_data_dict['times']), bool)
            invalid_idx[:] = False
            key_variables = self.rcf.get('satellite.%s.ACOS.check.valid_vars'%self.instrument_name, default='').split()
            for key_var in key_variables:
                v = return_data_dict[key_var]
                if v.ndim == 1:
                    invalid_idx = np.logical_or.reduce((invalid_idx, np.isnan(v), np.isinf(v)))
                else:
                    nx = v.shape[0]
                    for i in range(nx):
                        invalid_idx[i] = invalid_idx[i] or np.any(np.isnan(v[i])) or np.any(np.isinf(v[i]))

            if np.any(invalid_idx):
                self.log_message(self.sat_obs_log_file, 'WARNING :: %i invalid value(s) in %s'%(invalid_idx.sum(), repr(ymd_tuple)), True)
                for k, v in return_data_dict.items():
                    return_data_dict[k] = v[~invalid_idx]

            n_all_obs = len(return_data_dict['times'])
            if 'assimilate' in return_data_dict:
                n_obs = return_data_dict['assimilate'].sum()
                inflate_indices = np.where(return_data_dict['assimilate'] == 1)[0]
            else:
                n_obs = len(return_data_dict['times'])
                inflate_indices = np.arange(n_obs)

            # Do we want to add more bias correction?
            return_data_dict['Xco2'] += self.AdditionalBiasCorrection(return_data_dict)

            # Do we want to inflate the errors?
            if self.inflate_errors and n_obs > 0:
                from tm5_utils import sat_utils

                # which algorithm to use to inflate errors?
                err_algo = self.rcf.get('satellite.OCO2.ACOS.CO2.err_inflate.choice', default='b')

                # convert sample times to floating point seconds
                sample_seconds = np.array([(t-return_data_dict['times'][0]).total_seconds() for t in return_data_dict['times'][inflate_indices]], np.float64)
                # convert lats and lons to a nx2 array
                locations = np.zeros((n_obs,2), return_data_dict['latitude'].dtype)
                locations[:,0] = return_data_dict['latitude'][inflate_indices]
                locations[:,1] = return_data_dict['longitude'][inflate_indices]

                num_err_samples = np.zeros(n_obs, np.int32)
                xco2_err = np.zeros(n_obs, np.float64)
                xco2_err[:] = return_data_dict['Xco2_err'][inflate_indices] # initialise with the original errors

                orig_err = np.zeros(n_all_obs, np.float64)
                orig_err[:] = return_data_dict['Xco2_err'] # store the original errors, all of them, not just the ones to be inflated

                # have to do this by sounding mode and surface type
                oper_mode = return_data_dict['operation_mode'][inflate_indices] # 0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target
                surf_type = return_data_dict['surface_type'][inflate_indices] # 1 => land, 0 => ocean
                for om, om_name in zip([0,1,2,3], ['nadir', 'glint', 'target', 'transition']):
                    for st, st_name in zip([0,1], ['land', 'ocean']):
                        idx = np.logical_and(oper_mode == om, surf_type == st)
                        if idx.sum() > 0:
                            # what are the time and length scales for this mode/surface?
                            err_bin_length = self.rcf.get('satellite.%s.CO2.error.%s.%s.binning.length'%(self.instrument_name, st_name, om_name), 'float', default=self.err_bin_length)
                            err_bin_time = self.rcf.get('satellite.%s.CO2.error.%s.%s.binning.time'%(self.instrument_name, st_name, om_name), 'float', default=self.err_bin_time)
                            err_floor = self.rcf.get('satellite.%s.CO2.err_inflate.%s.%s.floor'%(self.instrument_name, st_name, om_name), 'float', default=self.err_floor)

                            this_locs = locations[idx]
                            this_errs = orig_err[inflate_indices][idx]
                            this_secs = sample_seconds[idx]
                            new_errs, num_samples = sat_utils.errorInflation(this_secs, this_errs, this_locs, err_bin_time, err_bin_length, err_algo, err_floor)

                            xco2_err[idx] = new_errs
                            num_err_samples[idx] = num_samples

                return_data_dict['Xco2_err'][inflate_indices] = xco2_err
                return_data_dict['Xco2_err_orig'] = orig_err

                return_data_dict['err_inflate_nsamples'] = np.zeros(n_all_obs, np.int32)
                return_data_dict['err_inflate_nsamples'][inflate_indices] = num_err_samples

            if len(ymd_tuple) == 2:
                print_string = 'Read %i obs for %04i-%02i, of which %i will be assimilated'%((n_all_obs,) + ymd_tuple + (n_obs,))
            elif len(ymd_tuple) == 3:
                print_string = 'Read %i obs for %04i-%02i-%02i, of which %i will be assimilated'%((n_all_obs,) + ymd_tuple + (n_obs,))
            self.log_message(self.sat_obs_log_file, print_string, True)

        return return_data_dict, return_num_dict, aux_var_attrs

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, num_dict, aux_var_attrs = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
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
        for obs_type, obs_num in num_dict.items():
            self.SatObservation[self.tracer]['file_attrs']['%s observations'%obs_type] = np.int32(obs_num)

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'OCO2 ACOS'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['pres_levels'].shape[1]
        n_lay = data_dict['co2_apri'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['p_surf'] = data_dict['surf_pres'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_surf'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_surf'] = [('unit', 'Pascal'), \
            ('description', 'Retrieved surface pressure')]
        written_vars.append('surf_pres')

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['surface_type'] = data_dict['surface_type'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['surface_type'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['surface_type'] = [('comment', '1 => land, 0 => ocean')]
        written_vars.append('surface_type')

        self.SatObservation[self.tracer][instr_grp]['operation_mode'] = data_dict['operation_mode'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['operation_mode'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['operation_mode'] = \
            [('comment', '0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target')]
        written_vars.append('operation_mode')

        self.SatObservation[self.tracer][instr_grp]['p_levels'] = data_dict['pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels'] = [('unit', 'Pascal'), \
            ('comment', 'Pressure boundaries for L2 retrieval, TOA first, ground last')]
        written_vars.append('pres_levels')

        if self.inflate_errors:
            # We should check for the existence of the variables in data_dict, because we may have asked for error inflation,
            # but not had any valid soundings on which to apply error inflation
            if 'Xco2_err_orig' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['XCO2_error_original'] = data_dict['Xco2_err_orig']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['XCO2_error_original'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['XCO2_error_original'] = \
                    [('unit', 'Dry air mole fraction in parts per million'), ('comment', 'Pre-inflation XCO2 errors from ACOS')]
                written_vars.append('Xco2_err_orig')

            if 'err_inflate_nsamples' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['num_samples_in_err_bin'] = data_dict['err_inflate_nsamples']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['num_samples_in_err_bin'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['num_samples_in_err_bin'] = [('comment', 'Number of samples averaged for error inflation')]
                written_vars.append('err_inflate_nsamples')

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('co2_apri')

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [('description', 'Column averaging kernel'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('avg_kernel')

        # Now the auxiliary variables
        for var_name, var_value in data_dict.items():
            if not var_name in written_vars:
                self.SatObservation[self.tracer][instr_grp][var_name] = var_value
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr',)
                if var_name in aux_var_attrs:
                    self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name] = []
                    for attr_name, attr_value in aux_var_attrs[var_name].items():
                        self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name].append((attr_name, attr_value))

class OCO2_dated_releases(OCO2):

    def __init__(self, *args, **kwargs):
        super(OCO2_dated_releases, self).__init__(*args, **kwargs)

    def makeFileList(self):
        try:
            file_patt = self.rcf.get('satellite.OCO2.CO2.file.pattern')
            multi_l1b = False
        except KeyError:
            input_folder = self.rcf.get('satellite.OCO2.ACOS.CO2.data.folder')
            l1_versions = self.rcf.get('satellite.OCO2.ACOS.CO2.level1.versions').split()
            prefix = self.rcf.get('satellite.OCO2.ACOS.CO2.inputfile.prefix')
            suffix = self.rcf.get('satellite.OCO2.ACOS.CO2.inputfile.suffix')
            date_patt = self.rcf.get('satellite.OCO2.ACOS.CO2.datetime.pattern')
            multi_l1b = True

        lite_files_by_date = defaultdict(list)

        cur_date = self.StartDate
        while cur_date < self.EndDate:
            if multi_l1b:
                for l1v in l1_versions:
                    base_name = prefix + cur_date.strftime(date_patt) + l1v + suffix
                    file_name = os.path.join(input_folder, base_name)
                    if os.path.exists(file_name):
                        lite_files_by_date[cur_date].append(file_name)
            else:
                file_name = cur_date.strftime(file_patt)
                if os.path.exists(file_name):
                    lite_files_by_date[cur_date].append(file_name)
            cur_date += timedelta(days=1)

        # Now classify them by day or month, depending on self.split_period
        self.filename_dict = defaultdict(list)
        if self.split_period == 'm':
            ym_list = self.get_YM_tuples()
            for year, month in ym_list:
                month_end = calendar.monthrange(year, month)[1]
                for i in range(1, month_end+1):
                    this_day = datetime(year, month, i)
                    if this_day in lite_files_by_date:
                        self.filename_dict[(year,month)].extend(lite_files_by_date[this_day])
        elif self.split_period == 'd':
            ymd_list = self.get_YMD_tuples()
            for year, month, day in ymd_list:
                this_day = datetime(year, month, day)
                if this_day in lite_files_by_date:
                    self.filename_dict[(year,month,day)].extend(lite_files_by_date[this_day])

class OCO2_b9(OCO2_dated_releases):

    def __init__(self, *args, **kwargs):
        super(OCO2_b9, self).__init__(*args, **kwargs)
        # Get a list of all L2 lite files and classify them by date/month
        self.makeFileList()
        # The keys to self.fp_bias are (surf_type, oper_mode), where
        # surf_type = 0 for ocean, 1 for land,
        # oper_mode = 0 for nadir, 1 for glint, 2 for target
        self.fp_bias = {
            (1, 1): np.array([-0.36, -0.15, -0.16, -0.14, 0.02, 0.33, 0.13, 0.34]), # land glint
            (1, 0): np.array([-0.36, -0.15, -0.16, -0.14, 0.02, 0.33, 0.13, 0.34]), # land nadir
            (0, 1): np.array([-0.36, -0.15, -0.16, -0.14, 0.02, 0.33, 0.13, 0.34])  # ocean glint
            }

class OCO2_b10(OCO2_dated_releases):

    def __init__(self, *args, **kwargs):
        super(OCO2_b10, self).__init__(*args, **kwargs)
        # Get a list of all L2 lite files and classify them by date/month
        self.makeFileList()
        # The keys to self.fp_bias are (surf_type, oper_mode), where
        # surf_type = 0 for ocean, 1 for land,
        # oper_mode = 0 for nadir, 1 for glint, 2 for target
        self.fp_bias = {
            (1, 1): np.array([-0.51, -0.24, -0.20, -0.15, 0.11, 0.40, 0.20, 0.39]), # land glint
            (1, 0): np.array([-0.51, -0.24, -0.20, -0.15, 0.11, 0.40, 0.20, 0.39]), # land nadir
            (0, 1): np.array([-0.37, -0.10, -0.15, -0.10, 0.04, 0.28, 0.11, 0.29])  # ocean glint
            }

class OCO2_b10_AK_correction(OCO2_b10):

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        # decide whether the change to AK due to the bias correction should also be accounted for
        include_ak_corr = self.rcf.get('CO2.OCO2.bias_corr.include_ak', 'bool', default=False)
        # will only work for daily files, too much work to code the general case
        if include_ak_corr and self.split_period != 'd':
            raise RuntimeError('Do not know how to include the averaging kernel corrections unless satellite files are daily')

        data_dict, num_dict, aux_var_attrs = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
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
        for obs_type, obs_num in num_dict.items():
            self.SatObservation[self.tracer]['file_attrs']['%s observations'%obs_type] = np.int32(obs_num)

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'OCO2 ACOS'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['pres_levels'].shape[1]
        n_lay = data_dict['co2_apri'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['p_surf'] = data_dict['surf_pres'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_surf'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_surf'] = [('unit', 'Pascal'), \
            ('description', 'Retrieved surface pressure')]
        written_vars.append('surf_pres')

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['surface_type'] = data_dict['surface_type'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['surface_type'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['surface_type'] = [('comment', '1 => land, 0 => ocean')]
        written_vars.append('surface_type')

        self.SatObservation[self.tracer][instr_grp]['operation_mode'] = data_dict['operation_mode'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['operation_mode'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['operation_mode'] = \
            [('comment', '0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target')]
        written_vars.append('operation_mode')

        self.SatObservation[self.tracer][instr_grp]['p_levels'] = data_dict['pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels'] = [('unit', 'Pascal'), \
            ('comment', 'Pressure boundaries for L2 retrieval, TOA first, ground last')]
        written_vars.append('pres_levels')

        if self.inflate_errors:
            # We should check for the existence of the variables in data_dict, because we may have asked for error inflation,
            # but not had any valid soundings on which to apply error inflation
            if 'Xco2_err_orig' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['XCO2_error_original'] = data_dict['Xco2_err_orig']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['XCO2_error_original'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['XCO2_error_original'] = \
                    [('unit', 'Dry air mole fraction in parts per million'), ('comment', 'Pre-inflation XCO2 errors from ACOS')]
                written_vars.append('Xco2_err_orig')

            if 'err_inflate_nsamples' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['num_samples_in_err_bin'] = data_dict['err_inflate_nsamples']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['num_samples_in_err_bin'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['num_samples_in_err_bin'] = [('comment', 'Number of samples averaged for error inflation')]
                written_vars.append('err_inflate_nsamples')

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('co2_apri')

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [('description', 'Column averaging kernel'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('avg_kernel')

        # Now the auxiliary variables
        for var_name, var_value in data_dict.items():
            if not var_name in written_vars:
                self.SatObservation[self.tracer][instr_grp][var_name] = var_value
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr',)
                if var_name in aux_var_attrs:
                    self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name] = []
                    for attr_name, attr_value in aux_var_attrs[var_name].items():
                        self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name].append((attr_name, attr_value))

        # Addition to this __call__ method for reading averaging kernel corrections
        if include_ak_corr:
            ak_filename = self.StartDate.strftime(self.rcf.get('CO2.OCO2.avg_kernel.correction.file_patt'))
            ip_sounding_id = data_dict['sounding_id']
            with my_Dataset(ak_filename, 'r') as ak_f:
                ak_sounding_id = ak_f.variables['sounding_id'][:]
                # Now we need to find the order in which ak_sounding_id must be shuffled in order to match ip_sounding_id
                sort_order_ak = np.argsort(ak_sounding_id)
                sorted_ak_sounding_id = ak_sounding_id[sort_order_ak]
                sorted_index = np.searchsorted(sorted_ak_sounding_id, ip_sounding_id)
                ak_index = np.take(sort_order_ak, sorted_index, mode='clip')
                mask = ak_sounding_id[ak_index] != ip_sounding_id
                if np.any(mask):
                    print('The following sounding_id on %s were not found in %s'%(self.StartDate.strftime('%Y-%m-%d'), ak_filename))
                    print(ip_sounding_id[mask])
                    raise RuntimeError
                # need to interpolate the corrected AK to mid-levels, which is in the satellite input files
                ak_pres_levels = ak_f.variables['pres_levels'][:][ak_index]
                ak_pres_mid = 0.5*(ak_pres_levels[:,1:] + ak_pres_levels[:,:-1])
                for ak_var_name in ['ak_corr_land_dpfrac', 'ak_corr_land_co2_grad_del', 'ak_corr_land_dws', 'ak_corr_land_aod_fine', 'ak_corr_ocean_dp_sco2', 'ak_corr_ocean_co2_grad_del']:
                    temp_var = ak_f.variables[ak_var_name][:][ak_index]
                    self.SatObservation[self.tracer][instr_grp][ak_var_name] = np.zeros_like(ak_pres_mid)
                    for i in range(temp_var.shape[0]):
                        spl = interpolate.InterpolatedUnivariateSpline(ak_pres_levels[i], temp_var[i], k=1)
                        self.SatObservation[self.tracer][instr_grp][ak_var_name][i] = spl(ak_pres_mid[i])
                    self.SatObservation[self.tracer][instr_grp]['variable_shapes'][ak_var_name] = ('n_obs_instr', 'n_lay')
                    self.SatObservation[self.tracer][instr_grp]['variable_attrs'][ak_var_name] = [('comment', 'averaging kernel correction term from the bias correction')]
                    written_vars.append(ak_var_name)

class MEASURES_fused(Observations):

    def __init__(self, *args, **kwargs):
        super(MEASURES_fused, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.split_period = self.rcf.get('output.satellite.split.period')
        self.sampling_strategy = self.rcf.get('satellite.Fused.CO2.sampling.strategy', 'int')
        self.assimilate = self.rcf.get('Fused.CO2.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')
        # What should be the instrument number? Different from 1, to catch bugs, since I might have coded "1" as the default number somewhere
        self.instrument = self.rcf.get('CO2.Fused.instrument.group', 'int')
        self.makeFileList()

    def makeFileList(self):
        file_patt = self.rcf.get('satellite.Fused.CO2.file.pattern')
        lite_files_by_date = defaultdict(list)

        cur_date = self.StartDate
        while cur_date < self.EndDate:
            file_name = cur_date.strftime(file_patt)
            if os.path.exists(file_name):
                lite_files_by_date[cur_date].append(file_name)
            cur_date += timedelta(days=1)

        # Now classify them by day or month, depending on self.split_period
        self.filename_dict = defaultdict(list)
        if self.split_period == 'm':
            ym_list = self.get_YM_tuples()
            for year, month in ym_list:
                month_end = calendar.monthrange(year, month)[1]
                for i in range(1, month_end+1):
                    this_day = datetime(year, month, i)
                    if this_day in lite_files_by_date:
                        self.filename_dict[(year,month)].extend(lite_files_by_date[this_day])
        elif self.split_period == 'd':
            ymd_list = self.get_YMD_tuples()
            for year, month, day in ymd_list:
                this_day = datetime(year, month, day)
                if this_day in lite_files_by_date:
                    self.filename_dict[(year,month,day)].extend(lite_files_by_date[this_day])

    def readData(self, file_name):
        # Made for files from Hai Nguyen
        # Later, we might want to have code to filter by surface_type or source_data_mode
        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:

            # Check whether all the soundings fall within StartDate and EndDate
            all_times = np.array([datetime(*d) for d in fid.variables['date'][:,:6]])
            time_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times])
            if not np.all(time_idx):
                err_msg = '%i soundings in %s do not fall between %s and %s'%\
                    ((~time_idx).sum(), file_name, self.StartDate.strftime('%d %b %Y'), self.EndDate.strftime('%d %b %Y'))
                raise RuntimeError(err_msg)

            return_dict['var names'] = []

            # now read the relevant variables
            return_dict['latitude'] = fid.variables['latitude'][:]
            return_dict['longitude'] = fid.variables['longitude'][:]
            return_dict['times'] = all_times

            return_dict['var names'].extend(['latitude', 'longitude', 'times'])

            return_dict['Xco2'] = fid.variables['xco2'][:]
            return_dict['Xco2_err'] = fid.variables['xco2_uncertainty'][:]

            return_dict['var names'].extend(['Xco2', 'Xco2_err'])

            # pressure levels (in the file they are oriented TOA to surface)
            return_dict['pres_levels'] = 100.0 * fid.variables['pressure_levels'][:] # in Pa, from TOA to surface
            return_dict['surf_pres'] = return_dict['pres_levels'][:,-1]

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # The averaging kernel, prior profile and pressure weighting function have to be re-gridded to mid-levels
            raw_co2_apri = fid.variables['co2_profile_apriori'][:]
            raw_ak = fid.variables['xco2_averaging_kernel'][:]
            mid_levels = 0.5*(return_dict['pres_levels'][:,1:] + return_dict['pres_levels'][:,:-1])
            layer_thickness = np.diff(return_dict['pres_levels'], axis=1)
            n_obs, n_lev = raw_ak.shape

            return_dict['avg_kernel'] = np.zeros((n_obs, n_lev-1), np.float64)
            return_dict['co2_apri'] = np.zeros((n_obs, n_lev-1), np.float64)
            # What Chris calls the normalized averaging kernel -- standard since ACOS B3.5 -- is different from ACOS B3.4
            # and below. If A is the formal 20x20 averaging kernel in mixing ratio space, then a_i = (A^T h)_i/h_i, where
            # h = \delta_P/Psurf is the pressure weighting vector. Therefore, to interpolate to mid-levels, we do not need
            # to divide by the pressure weighting function.
            for i_obs in range(n_obs):
                ak_norm = raw_ak[i_obs] # still 20 values
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], ak_norm, k=1) # same as UnivariateSpline with smoothing forced to 0
                ak_new = spl(mid_levels[i_obs])
                #pwf_new = layer_thickness[i_obs]/return_dict['surf_pres'][i_obs]
                return_dict['avg_kernel'][i_obs] = ak_new
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], raw_co2_apri[i_obs], k=1)
                return_dict['co2_apri'][i_obs] = spl(mid_levels[i_obs])

            return_dict['var names'].extend(['avg_kernel', 'co2_apri'])

            return_dict['surface_type'] = fid.groups['Retrieval'].variables['surface_type'][:]
            return_dict['var names'].append('surface_type')

        return return_dict

    def readPeriod(self, ymd_tuple):
        # ymd_tuple can either be (year, month) or (year, month, day)
        return_data_dict = defaultdict(list)
        return_num_dict = defaultdict(int)

        if len(self.filename_dict[ymd_tuple]) > 0:

            for file_name in self.filename_dict[ymd_tuple]:
                new_dict = self.readData(file_name)

                var_names = new_dict['var names']
                for var_name in var_names:
                    return_data_dict[var_name].extend(new_dict[var_name])

                if 'num obs' in new_dict:
                    for obs_type, n_obs in new_dict['num obs'].items():
                        return_num_dict[obs_type] += n_obs

            # Sort according to time and convert to arrays
            sort_order = np.argsort(return_data_dict['times'])
            for var_name in var_names:
                return_data_dict[var_name] = np.array(return_data_dict[var_name])[sort_order]

            # Get rid of NaNs and Infs from some key variables
            invalid_idx = np.zeros(len(return_data_dict['times']), bool)
            invalid_idx[:] = False
            key_variables = self.rcf.get('satellite.Fused.CO2.check.valid_vars', default='').split()
            for key_var in key_variables:
                v = return_data_dict[key_var]
                if v.ndim == 1:
                    invalid_idx = np.logical_or.reduce((invalid_idx, np.isnan(v), np.isinf(v)))
                else:
                    nx = v.shape[0]
                    for i in range(nx):
                        invalid_idx[i] = invalid_idx[i] or np.any(np.isnan(v[i])) or np.any(np.isinf(v[i]))

            if np.any(invalid_idx):
                print('WARNING :: %i invalid value(s) in '%invalid_idx.sum(), ymd_tuple)
                for k, v in return_data_dict.items():
                    return_data_dict[k] = v[~invalid_idx]

            n_all_obs = len(return_data_dict['times'])

            if 'assimilate' in return_data_dict:
                n_obs = return_data_dict['assimilate'].sum()
                inflate_indices = np.where(return_data_dict['assimilate'] == 1)[0]
            else:
                n_obs = len(return_data_dict['times'])
                inflate_indices = np.arange(n_obs)

            if len(ymd_tuple) == 2:
                print_string = 'Read %i obs for %04i-%02i, of which %i will be assimilated'%((n_all_obs,) + ymd_tuple + (n_obs,))
            elif len(ymd_tuple) == 3:
                print_string = 'Read %i obs for %04i-%02i-%02i, of which %i will be assimilated'%((n_all_obs,) + ymd_tuple + (n_obs,))
            print(print_string)

        return return_data_dict, return_num_dict

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, num_dict = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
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
        for obs_type, obs_num in num_dict.items():
            self.SatObservation[self.tracer]['file_attrs']['%s observations'%obs_type] = np.int32(obs_num)

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'OCO2 ACOS'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['pres_levels'].shape[1]
        n_lay = data_dict['co2_apri'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['p_surf'] = data_dict['surf_pres'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_surf'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_surf'] = [('unit', 'Pascal'), \
            ('description', 'Retrieved surface pressure')]
        written_vars.append('surf_pres')

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['surface_type'] = data_dict['surface_type'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['surface_type'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['surface_type'] = [('comment', '1 => land, 0 => ocean')]
        written_vars.append('surface_type')

        self.SatObservation[self.tracer][instr_grp]['source_data_mode'] = data_dict['source_data_mode'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['source_data_mode'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['source_data_mode'] = \
            [('comment', '0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target')]
        written_vars.append('operation_mode')

        self.SatObservation[self.tracer][instr_grp]['p_levels'] = data_dict['pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels'] = [('unit', 'Pascal'), \
            ('comment', 'Pressure boundaries for L2 retrieval, TOA first, ground last')]
        written_vars.append('pres_levels')

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('co2_apri')

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [('description', 'Column averaging kernel'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('avg_kernel')

class OCO2_b8(OCO2_dated_releases):

    def __init__(self, *args, **kwargs):
        super(OCO2_b8, self).__init__(*args, **kwargs)
        # Get a list of all L2 lite files and classify them by date/month
        self.makeFileList()
        # The keys to self.fp_bias are (surf_type, oper_mode), where
        # surf_type = 0 for ocean, 1 for land,
        # oper_mode = 0 for nadir, 1 for glint, 2 for target
        self.fp_bias = {
            (1, 1): np.array([-0.36, -0.15, -0.16, -0.14, 0.02, 0.33, 0.13, 0.34]), # land glint
            (1, 0): np.array([-0.36, -0.15, -0.16, -0.14, 0.02, 0.33, 0.13, 0.34]), # land nadir
            (0, 1): np.array([-0.36, -0.15, -0.16, -0.14, 0.02, 0.33, 0.13, 0.34]),  # ocean glint
            }

class OCO2_20161003(OCO2_dated_releases):

    def __init__(self, *args, **kwargs):
        super(OCO2_20161003, self).__init__(*args, **kwargs)
        # Get a list of all L2 lite files and classify them by date/month
        self.makeFileList()
        # The keys to self.fp_bias are (surf_type, oper_mode), where
        # surf_type = 0 for ocean, 1 for land,
        # oper_mode = 0 for nadir, 1 for glint, 2 for target
        self.fp_bias = {
            (1, 1): np.array([-0.110, -0.030, -0.070, -0.070, -0.090, 0.211,  0.000, 0.160]), # land glint
            (1, 0): np.array([ 0.060,  0.040, -0.010, -0.151, -0.161, 0.171, -0.121, 0.161]), # land nadir
            (1, 2): np.array([-0.110, -0.040, -0.100, -0.100,  0.000, 0.221, -0.050, 0.201]), # land target
            (0, 1): np.array([-0.200, -0.070, -0.110, -0.100, -0.030, 0.270, -0.010, 0.250])  # ocean glint
            }

class OCO2_20160506(OCO2_dated_releases):

    def __init__(self, *args, **kwargs):
        super(OCO2_20160506, self).__init__(*args, **kwargs)
        # Get a list of all L2 lite files and classify them by date/month
        self.makeFileList()
        # The keys to self.fp_bias are (surf_type, oper_mode)
        self.fp_bias = {
            (1, 1): np.array([-0.11, -0.03, -0.07, -0.07, -0.09, 0.21,  0.00, 0.16]),
            (1, 0): np.array([ 0.06,  0.04, -0.01, -0.15, -0.16, 0.17, -0.12, 0.16]),
            (1, 2): np.array([-0.11, -0.04, -0.10, -0.10,  0.00, 0.22, -0.05, 0.20]),
            (0, 1): np.array([-0.20, -0.07, -0.11, -0.10, -0.03, 0.27, -0.01, 0.25])
            }

class OCO2_LMT_Kulawik(OCO2):

    def __init__(self, *args, **kwargs):
        super(OCO2_LMT_Kulawik, self).__init__(*args, **kwargs)
        self.makeFileList()

    def makeFileList(self):
        self.filename_dict = defaultdict(list)
        filename_patt = self.rcf.get('satellite.OCO2.LMT.CO2.filename.pattern')

        if self.split_period == 'm':
            ym_tuple = self.StartDate.timetuple()[:2]
            num_days = calendar.monthrange(ym_tuple[0], ym_tuple[1])[1]
            for day in range(1,num_days+1):
                cur_date = datetime(ym_tuple[0], ym_tuple[1], day)
                file_name = cur_date.strftime(filename_patt)
                if os.path.exists(file_name):
                    self.filename_dict[ym_tuple].append(file_name)

        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
            file_name = self.StartDate.strftime(filename_patt)
            if os.path.exists(file_name):
                self.filename_dict[ymd_tuple].append(file_name)

class OCO2_LMT_Kulawik_b10(OCO2_LMT_Kulawik):

    def __init__(self, *args, **kwargs):
        super(OCO2_LMT_Kulawik_b10, self).__init__(*args, **kwargs)
        self.bias_correction = {
            'land':  {1: -4.79852, 'co2_grad_del': 0.265134, 'dp_sco2': -0.707578, 'footprint': 0.268095, 'deltat': -0.553219},
            'ocean': {1: -3.66534, 'co2_grad_del': 0.265134, 'dp_sco2': -0.641210, 'footprint': 0.203184, 'deltat': -1.404530},
            }
        # bias = sum(coeff * covariate)
        # LMT (bias corrected) = LMT (raw) - bias

    def WriteParameterFile(self, overwrite=False):
        # LMT(land, true)  = LMT(land, raw) - (b[0] + b[1] * co2_grad_del + b[2] * dp_sco2 + b[3] * footprint + b[4] * deltat)
        # LMT(ocean, true) = LMT(ocean, raw) - (b[5] + b[6] * co2_grad_del + b[7] * dp_sco2 + b[8] * footprint + b[9] * deltat)
        n_param = 10

        # first 5 parameters will be for land, last 5 will be for ocean
        out_file = self.rcf.get('parameter.apri.filename')
        dir_name = os.path.dirname(out_file)
        if not os.path.isdir(dir_name):
            os.makedirs(dir_name)

        if os.path.exists(out_file) and (not overwrite):
            return

        optimize_bc      = self.rcf.get('satellite.OCO2.LMT.CO2.optimize.bc_params',    'bool', default=True)

        opt_offset       = self.rcf.get('satellite.OCO2.LMT.CO2.optimize.offset',       'bool', default=optimize_bc)
        opt_co2_grad_del = self.rcf.get('satellite.OCO2.LMT.CO2.optimize.co2_grad_del', 'bool', default=optimize_bc)
        opt_dp_sco2      = self.rcf.get('satellite.OCO2.LMT.CO2.optimize.dp_sco2',      'bool', default=optimize_bc)
        opt_footprint    = self.rcf.get('satellite.OCO2.LMT.CO2.optimize.footprint',    'bool', default=optimize_bc)
        opt_deltat       = self.rcf.get('satellite.OCO2.LMT.CO2.optimize.deltat',       'bool', default=optimize_bc)

        with my_Dataset(out_file, 'w') as fid:
            gid = fid.createGroup(self.tracer)
            gid.createDimension('n_param', n_param)

            apri_param = np.zeros(n_param, np.float64)
            param_errs = np.zeros(n_param, np.float64)

            if opt_offset:
                param_errs[0] = np.abs(self.bias_correction['land'][1])
                param_errs[5] = np.abs(self.bias_correction['ocean'][1])
            else:
                apri_param[0] = self.bias_correction['land'][1]
                apri_param[5] = self.bias_correction['ocean'][1]

            if opt_co2_grad_del:
                param_errs[1] = np.abs(self.bias_correction['land']['co2_grad_del'])
                param_errs[6] = np.abs(self.bias_correction['ocean']['co2_grad_del'])
            else:
                apri_param[1] = self.bias_correction['land']['co2_grad_del']
                apri_param[6] = self.bias_correction['ocean']['co2_grad_del']

            if opt_dp_sco2:
                param_errs[2] = np.abs(self.bias_correction['land']['dp_sco2'])
                param_errs[7] = np.abs(self.bias_correction['ocean']['dp_sco2'])
            else:
                apri_param[2] = self.bias_correction['land']['dp_sco2']
                apri_param[7] = self.bias_correction['ocean']['dp_sco2']

            if opt_footprint:
                param_errs[3] = np.abs(self.bias_correction['land']['footprint'])
                param_errs[8] = np.abs(self.bias_correction['ocean']['footprint'])
            else:
                apri_param[3] = self.bias_correction['land']['footprint']
                apri_param[8] = self.bias_correction['ocean']['footprint']

            if opt_deltat:
                param_errs[4] = np.abs(self.bias_correction['land']['deltat'])
                param_errs[9] = np.abs(self.bias_correction['ocean']['deltat'])
            else:
                apri_param[4] = self.bias_correction['land']['deltat']
                apri_param[9] = self.bias_correction['ocean']['deltat']

            v = gid.createVariable('params', np.float64, ('n_param',))
            v[:] = apri_param

            v = gid.createVariable('param_errs', np.float64, ('n_param',))
            v[:] = param_errs

            v = gid.createVariable('corr', np.float64, ('n_param', 'n_param'))
            v[:] = np.diag(np.ones(n_param, np.float64))

    def readData(self, file_name):
        return_dict = {}
        read_all_soundings = self.rcf.get('satellite.OCO2.LMT.CO2.sample.all', 'bool', default=False)
        assim_land = self.rcf.get('satellite.OCO2.LMT.CO2.assimilate.land', 'bool', default=True)
        assim_ocean = self.rcf.get('satellite.OCO2.LMT.CO2.assimilate.ocean', 'bool', default=True)

        with my_Dataset(file_name, 'r') as fid:
            n_sound = fid.variables['time'].shape[0]

            valid_idx = fid.groups['lmt'].variables['quality_flag'][:] == 0

            # Check whether all the soundings fall within StartDate and EndDate
            all_times = np.array([datetime(1993,1,1) + timedelta(seconds=s) for s in fid.variables['time'][:]])
            time_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times])
            if not np.all(time_idx):
                err_msg = 'WARNING :: %i soundings in %s do not fall between %s and %s'%(
                    (~time_idx).sum(), os.path.basename(file_name),
                    self.StartDate.strftime('%d %b %Y'), self.EndDate.strftime('%d %b %Y'))
                print(err_msg)
                valid_idx = np.logical_and(valid_idx, time_idx)


            if read_all_soundings:
                read_idx = np.arange(n_sound)
            else:
                read_idx = valid_idx

            return_dict['var names'] = []

            if read_all_soundings:
                return_dict['assimilate'] = np.where(valid_idx, 1, 0).astype(np.int8)
                return_dict['var names'].append('assimilate')

            # now read the relevant variables
            for var_name in ['latitude', 'longitude', 'land_flag', 'glint_flag']:
                return_dict[var_name] = fid.variables[var_name][:][read_idx]
                return_dict['var names'].append(var_name)

            return_dict['times'] = all_times[read_idx]
            return_dict['var names'].append('times')

            optim_bias = self.rcf.get('CO2.OCO2.optim.bias_param')
            if optim_bias:
                return_dict['Xco2'] = fid.groups['lmt'].variables['raw_value'][:][read_idx]
            else:
                return_dict['Xco2'] = fid.groups['lmt'].variables['value'][:][read_idx]
            return_dict['Xco2_err'] = np.sqrt(
                fid.groups['lmt'].variables['error_sys'][:][read_idx]**2 +
                fid.groups['lmt'].variables['error_rand'][:][read_idx]**2)
            if read_all_soundings:
                return_dict['Xco2_err'][~valid_idx] = self.unassim_mdm

            if not assim_land:
                return_dict['Xco2_err'] = np.where(return_dict['land_flag'] == 1, self.unassim_mdm, return_dict['Xco2_err'])
            if not assim_ocean:
                return_dict['Xco2_err'] = np.where(return_dict['land_flag'] == 0, self.unassim_mdm, return_dict['Xco2_err'])

            return_dict['var names'].extend(['Xco2', 'Xco2_err'])

            # pressure levels (in the file they are oriented surface to TOA)
            return_dict['pres_levels'] = fid.variables['pressure'][:][read_idx] # in hPa, from surface to TOA, 20 levels
            return_dict['surf_pres'] = fid.groups['retrieval'].variables['psurf'][:][read_idx] # hPa

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # Susan Kulawik's averaging kernels are already multiplied by the pressure weighting function (pwf), and reported on 20 levels.
            # However, my model reports layer average mole fractions. We can't undo the pressure weighting of her AKs, because not all the
            # levels had the same pressure weight. Specifically, the top and bottom edge had half the weight of all the others. Therefore,
            # to convert her 20-level AK to a 19-layer AK, we need to
            # (1) Multiply the top and bottom edges of her pwf and AK by 2.0
            # (2) Calculate the mid-level pwf and AK by averaging (since the layer thicknesses are identical, no need for fancy interpolation)
            # (3) If the pwf does not sum up to 1, calculate the scaling required to sum it up to 1, then apply the same scaling to the layer-based AK and pwf
            raw_co2_apri = fid.variables['apriori'][:][read_idx] # n_obs x 20
            raw_ak = fid.groups['lmt'].variables['averaging_kernel'][:][read_idx] # n_obs x 20
            pwf = fid.groups['lmt'].variables['pressure_weight'][:][read_idx] # n_obs x 20 (needed for calculating unity_scaling, to calculate layer AKs from level AKs)
            pwf_xco2 = fid.groups['xco2'].variables['pressure_weight'][:][read_idx] # n_obs x 20
            n_obs, n_lev = raw_ak.shape

            # we will later regrid the prior profile, so calculate the prior XCO2 to make sure that that is conserved
            xco2_prior = np.average(raw_co2_apri, axis=1, weights=pwf_xco2) # n_obs
            del pwf_xco2 # not needed after this

            pwf[:,0] = 2.0*pwf[:,0]
            pwf[:,-1] = 2.0*pwf[:,-1]
            pwf_mid = 0.5*(pwf[:,1:] + pwf[:,:-1])
            # What is the scaling factor needed to make the pwf_mid sum up to 1? It usually does anyway, this here is for safety.
            unity_scaling = 1.0/pwf_mid.sum(axis=1)
            # pwf_mid = pwf_mid * unity_scaling[:, np.newaxis]
            del pwf, pwf_mid
            # now do the same for AK
            raw_ak[:,0] = 2.0*raw_ak[:,0]
            raw_ak[:,-1] = 2.0*raw_ak[:,-1]
            layer_ak = 0.5*(raw_ak[:,1:] + raw_ak[:,:-1])
            return_dict['avg_kernel'] = layer_ak * unity_scaling[:,np.newaxis] # n_obs x 19

            # now regrid the prior profile, conserving xco2
            co2_apri_layer = 0.5*(raw_co2_apri[:,1:] + raw_co2_apri[:,:-1]) # n_obs x 19
            xco2_new = np.average(co2_apri_layer, axis=1, weights=-np.diff(return_dict['pres_levels']))
            unity_scaling = xco2_prior/xco2_new
            return_dict['co2_apri'] = co2_apri_layer * unity_scaling[:, np.newaxis] # n_obs x 19

            # Susan's formula is
            # xco2_ak = (pwf, xa) + (averagingkernel, true - xa)
            # where the pwf is from the 'lmt' group, i.e., for the LMT product it has zeros high up. So we will store (pwf, xa)
            pwf_lmt = fid.groups['lmt'].variables['pressure_weight'][:][read_idx] # n_obs x 20
            return_dict['xco2_apri'] = np.sum(raw_co2_apri*pwf_lmt, axis=1)
            del pwf_lmt

            return_dict['var names'].extend(['avg_kernel', 'co2_apri', 'xco2_apri'])

            # now read the variables needed for bias correction
            if optim_bias:
                bias_var_names = set(list(self.bias_correction['land'].keys()) + list(self.bias_correction['ocean'].keys()))
                for var_name in bias_var_names:
                    if not var_name in fid.groups['bias_variables'].variables:
                        continue
                    return_dict[var_name] = fid.groups['bias_variables'].variables[var_name][:][read_idx]
                    return_dict['var names'].append(var_name)

        return return_dict

    def __call__(self):
        # Write the bias parameter apri file first, if required
        optim_bc = self.rcf.get('CO2.OCO2.optim.bias_param', 'bool', default=False)
        if optim_bc:
            self.WriteParameterFile()

        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, num_dict, aux_var_attrs = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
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
        for obs_type, obs_num in num_dict.items():
            self.SatObservation[self.tracer]['file_attrs']['%s observations'%obs_type] = np.int32(obs_num)

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'OCO2 LMT'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['pres_levels'].shape[1]
        n_lay = data_dict['co2_apri'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['p_surf'] = data_dict['surf_pres'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_surf'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_surf'] = [
            ('unit', 'Pascal'), ('description', 'Retrieved surface pressure')]
        written_vars.append('surf_pres')

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['land_flag'] = data_dict['land_flag'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['land_flag'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['land_flag'] = [('comment', '1 => land, 0 => ocean')]
        written_vars.append('land_flag')

        self.SatObservation[self.tracer][instr_grp]['glint_flag'] = data_dict['glint_flag'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['glint_flag'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['glint_flag'] = [('comment', '0=Nadir, 1=Glint')]
        written_vars.append('glint_flag')

        self.SatObservation[self.tracer][instr_grp]['p_levels'] = data_dict['pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels'] = [
            ('unit', 'Pascal'), ('comment', 'Pressure boundaries for L2 retrieval, TOA first, ground last')]
        written_vars.append('pres_levels')

        # if self.inflate_errors:
            # # We should check for the existence of the variables in data_dict, because we may have asked for error inflation,
            # # but not had any valid soundings on which to apply error inflation
            # if 'Xco2_err_orig' in data_dict:
                # self.SatObservation[self.tracer][instr_grp]['XCO2_error_original'] = data_dict['Xco2_err_orig']
                # self.SatObservation[self.tracer][instr_grp]['variable_shapes']['XCO2_error_original'] = ('n_obs_instr',)
                # self.SatObservation[self.tracer][instr_grp]['variable_attrs']['XCO2_error_original'] = \
                    # [('unit', 'Dry air mole fraction in parts per million'), ('comment', 'Pre-inflation XCO2 errors from ACOS')]
                # written_vars.append('Xco2_err_orig')

            # if 'err_inflate_nsamples' in data_dict:
                # self.SatObservation[self.tracer][instr_grp]['num_samples_in_err_bin'] = data_dict['err_inflate_nsamples']
                # self.SatObservation[self.tracer][instr_grp]['variable_shapes']['num_samples_in_err_bin'] = ('n_obs_instr',)
                # self.SatObservation[self.tracer][instr_grp]['variable_attrs']['num_samples_in_err_bin'] = [('comment', 'Number of samples averaged for error inflation')]
                # written_vars.append('err_inflate_nsamples')

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [
            ('unit', 'Dry air mole fraction in parts per million'),
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('co2_apri')

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [
            ('description', 'Column averaging kernel'),
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('avg_kernel')

        self.SatObservation[self.tracer][instr_grp]['prior_XCO2'] = data_dict['xco2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_XCO2'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_XCO2'] = [
            ('unit', 'Dry air mole fraction in parts per million'),
            ('description', 'Prior column average LMT CO2')]
        written_vars.append('xco2_apri')

        # Now the auxiliary variables
        for var_name, var_value in data_dict.items():
            if not var_name in written_vars:
                self.SatObservation[self.tracer][instr_grp][var_name] = var_value
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr',)
                if var_name in aux_var_attrs:
                    self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name] = []
                    for attr_name, attr_value in aux_var_attrs[var_name].items():
                        self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name].append((attr_name, attr_value))

class OCO2_LMT_Kulawik_b9(OCO2_LMT_Kulawik):

    def __init__(self, *args, **kwargs):
        super(OCO2_LMT_Kulawik_b9, self).__init__(*args, **kwargs)
        if self.rcf.get('CO2.OCO2.optim.bias_param', 'bool', default=False):
            land_nadir_bias_spec = self.rcf.get('CO2.OCO2.land nadir.added_bias', default='').split() # should be, e.g., 'albedo,-4.3,0.4  altitude,0.1,-0.2'
            self.land_nadir_bias = {}
            for atom in land_nadir_bias_spec:
                var_name = atom.split(',')[0].strip()
                var_value_lmt = float(atom.split(',')[1])
                var_value_u = float(atom.split(',')[2])
                self.land_nadir_bias[var_name] = (var_value_lmt, var_value_u)
            ocean_glint_bias_spec = self.rcf.get('CO2.OCO2.ocean glint.added_bias', default='').split()
            self.ocean_glint_bias = {}
            for atom in ocean_glint_bias_spec:
                var_name = atom.split(',')[0].strip()
                var_value_lmt = float(atom.split(',')[1])
                var_value_u = float(atom.split(',')[2])
                self.ocean_glint_bias[var_name] = (var_value_lmt, var_value_u)
            land_glint_bias_spec = self.rcf.get('CO2.OCO2.land glint.added_bias', default='').split()
            self.land_glint_bias = {}
            for atom in land_glint_bias_spec:
                var_name = atom.split(',')[0].strip()
                var_value_lmt = float(atom.split(',')[1])
                var_value_u = float(atom.split(',')[2])
                self.land_glint_bias[var_name] = (var_value_lmt, var_value_u)

    def AddBiasToFile(self, file_name):
        if not os.path.exists(file_name):
            return

        with my_Dataset(file_name, 'a') as fid:
            instr_name = 'instrument_%02i'%self.instrument
            try:
                instr_grp = fid.groups[self.tracer].groups[instr_name]
            except KeyError:
                return

            # get the ocean glint and land nadir indices from the instrument group
            surf_var = 'SURFACE_TYPE' if 'SURFACE_TYPE' in instr_grp.variables else 'surface_type'
            oper_var = 'OPERATION_MODE' if 'OPERATION_MODE' in instr_grp.variables else 'operation_mode'

            ln_idx = np.logical_and(instr_grp.variables[surf_var][:] == 1, instr_grp.variables[oper_var][:] == 0)
            og_idx = np.logical_and(instr_grp.variables[surf_var][:] == 0, instr_grp.variables[oper_var][:] == 1)
            lg_idx = np.logical_and(instr_grp.variables[surf_var][:] == 1, instr_grp.variables[oper_var][:] == 1)

            # read the offsets to be added for each mode
            ln_offset = self.rcf.get('CO2.OCO2.land nadir.added_offset', 'float', default=0.0)
            og_offset = self.rcf.get('CO2.OCO2.ocean glint.added_offset', 'float', default=0.0)
            lg_offset = self.rcf.get('CO2.OCO2.land glint.added_offset', 'float', default=0.0)

            # construct the bias for land nadir and ocean glint
            ln_bias = np.zeros((ln_idx.sum(), 2), np.float64) + ln_offset
            og_bias = np.zeros((og_idx.sum(), 2), np.float64) + og_offset
            lg_bias = np.zeros((lg_idx.sum(), 2), np.float64) + lg_offset

            for chan in range(2):
                for var_name, coeff in self.land_nadir_bias.items():
                    ln_bias[:,chan] = ln_bias[:,chan] + coeff[chan] * instr_grp.variables[var_name][:][ln_idx]
                for var_name, coeff in self.ocean_glint_bias.items():
                    og_bias[:,chan] = og_bias[:,chan] + coeff[chan] * instr_grp.variables[var_name][:][og_idx]
                for var_name, coeff in self.land_glint_bias.items():
                    lg_bias[:,chan] = lg_bias[:,chan] + coeff[chan] * instr_grp.variables[var_name][:][lg_idx]

            # store the original column mixing in a separate variable
            if 'orig_column_mixing' in instr_grp.variables:
                # we have done this once already
                xco2 = instr_grp.variables['orig_column_mixing'][:]
            else:
                xco2 = instr_grp.variables['column_mixing'][:]
                xco2_dims = instr_grp.variables['column_mixing'].dimensions
                v = instr_grp.createVariable('orig_column_mixing', np.float64, xco2_dims)
                v[:] = xco2
                v.comment = 'Dry air column average mole fraction (ppm) before adding bias'

            # now add the biases to the correct soundings
            xco2[ln_idx] = xco2[ln_idx] + ln_bias
            xco2[og_idx] = xco2[og_idx] + og_bias
            xco2[lg_idx] = xco2[lg_idx] + lg_bias

            instr_grp.variables['column_mixing'][:] = xco2

            # print debugging info
            print('Added land nadir bias to %6i soundings, land glint bias to %6i soundings, and ocean glint bias to %6i soundings in %s'%\
                (ln_idx.sum(), lg_idx.sum(), og_idx.sum(), os.path.basename(file_name)))
            print('Mean land nadir bias = %12.5g, land glint bias = %12.5g, ocean glint bias = %12.5g'%\
                (ln_bias.mean(), lg_bias.mean(), og_bias.mean()))

    def AddBias(self):
        output_dir = self.rcf.get('output.satellite.output.directory')
        output_pfx = self.rcf.get('output.satellite.ipfile.prefix')
        cur_date = self.StartDate
        while cur_date < self.EndDate:
            fileName = os.path.join(output_dir, output_pfx + cur_date.strftime("%Y%m%d.nc4"))
            self.AddBiasToFile(fileName)
            cur_date += timedelta(days=1)

    def WriteParameterFile(self, overwrite=False):
        """
        Susan Kulawik's recommended bias correction depends on co2_grad_del, co2_ratio, albedo_slope_3 for LN and LG, and
        co2_grad_del, dp_abp for OG. So the formulae are

        XCO2(LN, true) = XCO2(LN, retrieved) + b[0] + b[1] * co2_grad_del + b[2] * co2_ratio + b[3] * log_dws
        XCO2(LG, true) = XCO2(LG, retrieved) + b[4] + b[5] * co2_grad_del + b[6] * co2_ratio + b[7] * log_dws
        XCO2(OG, true) = XCO2(OG, retrieved) + b[8] + b[9] * co2_grad_del + b[10] * dp_abp

        There are many more terms, but in this case the less the merrier. Susan's estimates for the parameters are
        crazy, such as -91 ppm for b[0]. So I will all the priors to zero. For the prior errors, I will get them by
        taking the mean of these quantities, and deriving a scaling factor such that mean * factor = 1,
        the idea being that the typical correction due to any one term should be no larger than 1 ppm. Calculated
        from oco2_LmtCO2_160123_B7305Br_160711221121s.nc4, the factors are

        co2_grad_del (land): 0.44, co2_ratio (land): 0.98, log_dws (land): 0.30, co2_grad_del (ocean): 0.20, dp_abp (ocean): 0.07

        This routine writes out a parameter file with this prior info. Note that the first 11 parameters will be for LMT, the
        last 11 parameters will be for U.
        """
        out_file = self.rcf.get('parameter.apri.filename')
        dir_name = os.path.dirname(out_file)
        if not os.path.isdir(dir_name):
            os.makedirs(dir_name)

        if os.path.exists(out_file) and (not overwrite):
            return

        n_param = self.rcf.get('CO2.sat.bias.num_params', 'int')
        lmt_param = self.rcf.get('CO2.sat.bias.lmt_params', 'int', default=n_param//2)

        with my_Dataset(out_file, 'w') as fid:
            gid = fid.createGroup(self.tracer)
            gid.createDimension('n_param', n_param)

            v = gid.createVariable('params', np.float64, ('n_param',))
            v[:] = np.zeros(n_param, np.float64)
            v.comment = 'Apri values are set to zero'

            corr_mat = np.diag(np.ones(n_param, np.float64))
            # add some correlation between LMT and U
            lmt_u_corr = self.rcf.get('satellite.OCO2.LMT.LMT_U.corr', 'float')
            for i in range(lmt_param):
                corr_mat[i,i+lmt_param] = lmt_u_corr
                corr_mat[i+lmt_param,i] = lmt_u_corr

            v = gid.createVariable('corr', np.float64, ('n_param', 'n_param'))
            v[:] = corr_mat

            param_errs = np.zeros(n_param, np.float64)
            param_errs[0] = 1.0 ; param_errs[1] = 0.44 ; param_errs[2] = 0.98 ; param_errs[3] = 0.30
            param_errs[4] = 1.0 ; param_errs[5] = 0.44 ; param_errs[6] = 0.98 ; param_errs[7] = 0.30
            param_errs[8] = 1.0 ; param_errs[9] = 0.20 ; param_errs[10] = 0.07
            param_errs[11:22] = param_errs[0:11]

            v = gid.createVariable('param_errs', np.float64, ('n_param',))
            v[:] = param_errs

    def readData(self, file_name):
        return_dict = {}
        # We could either read only 'valid' soundings, or read all soundings and only assimilate 'valid' ones
        read_all_soundings = self.rcf.get('satellite.OCO2.ACOS.CO2.sample.all', 'bool', default=False)
        assim_lmt = self.rcf.get('satellite.OCO2.ACOS.assimilate.LMT', 'bool')
        assim_uts = self.rcf.get('satellite.OCO2.ACOS.assimilate.U', 'bool')

        with my_Dataset(file_name, 'r') as fid:
            n_sound = fid.variables['LATITUDE'].shape[0]
            surf_type = fid.groups['RETRIEVAL'].variables['SURFACE_TYPE'][:]
            oper_mode = fid.groups['SOUNDING'].variables['OPERATION_MODE'][:]

            # We need to distinguish six types of soundings
            nadir_land  = np.logical_and(surf_type == 1, oper_mode == 0) ; N_nadir_land  = nadir_land.sum()
            nadir_ocean = np.logical_and(surf_type == 0, oper_mode == 0) ; N_nadir_ocean = nadir_ocean.sum() # Annmarie says these are horrible
            glint_land  = np.logical_and(surf_type == 1, oper_mode == 1) ; N_glint_land  = glint_land.sum()
            glint_ocean = np.logical_and(surf_type == 0, oper_mode == 1) ; N_glint_ocean = glint_ocean.sum()
            target_mode = (oper_mode == 2) ; N_target     = target_mode.sum()
            trans_mode  = (oper_mode == 3) ; N_transition = trans_mode.sum()

            # each sounding must be one of the above six types, so their sum should be the total number of soundings
            if n_sound != N_nadir_land + N_nadir_ocean + N_glint_land + N_glint_ocean + N_target + N_transition:
                err_msg = 'There are %i land nadir, %i ocean nadir, %i land glint, %i ocean glint, %i target and %i transition soundings, which do not add up to %i'%\
                    (N_nadir_land, N_nadir_ocean, N_glint_land, N_glint_ocean, N_target, N_transition, n_sound)
                raise RuntimeError(err_msg)

            warn_levels = fid.variables['WARN_LEVEL'][:] # integers from 0 to 19
            # 19 means use all data, -1 means reject all data. By default, we'll reject all target and transition mode
            # soundings as well as all ocean nadir soundings, and accept all others (land glint, land nadir, ocean glint).
            gl_thresh = self.rcf.get('satellite.OCO2.ACOS.glint.land.warn_thres', 'int', default=19)
            go_thresh = self.rcf.get('satellite.OCO2.ACOS.glint.ocean.warn_thres', 'int', default=19)
            nl_thresh = self.rcf.get('satellite.OCO2.ACOS.nadir.land.warn_thres', 'int', default=19)
            no_thresh = self.rcf.get('satellite.OCO2.ACOS.nadir.ocean.warn_thres', 'int', default=-1)
            tg_thresh = self.rcf.get('satellite.OCO2.ACOS.target.warn_thres', 'int', default=-1)
            tr_thresh = self.rcf.get('satellite.OCO2.ACOS.transition.warn_thres', 'int', default=-1)

            valid_idx = np.logical_or.reduce( ( \
                np.logical_and(nadir_land,  warn_levels <= nl_thresh), \
                np.logical_and(nadir_ocean, warn_levels <= no_thresh), \
                np.logical_and(glint_land,  warn_levels <= gl_thresh), \
                np.logical_and(glint_ocean, warn_levels <= go_thresh), \
                np.logical_and(target_mode, warn_levels <= tg_thresh), \
                np.logical_and(trans_mode,  warn_levels <= tr_thresh), \
                ) )

            # Check whether all the soundings fall within StartDate and EndDate
            all_times = np.array([datetime(*d) for d in fid.variables['DATE'][:,:6]])
            time_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times])
            if not np.all(time_idx):
                err_msg = '%i soundings in %s do not fall between %s and %s'%\
                    ((~time_idx).sum(), file_name, self.StartDate.strftime('%d %b %Y'), self.EndDate.strftime('%d %b %Y'))
                raise RuntimeError(err_msg)

            if read_all_soundings:
                read_idx = np.arange(n_sound)
            else:
                read_idx = valid_idx

                # Recompute the number of different obs types from the valid ones
                N_nadir_land  = nadir_land[valid_idx].sum()
                N_nadir_ocean = nadir_ocean[valid_idx].sum()
                N_glint_land  = glint_land[valid_idx].sum()
                N_glint_ocean = glint_ocean[valid_idx].sum()
                N_target      = target_mode[valid_idx].sum()
                N_transition  = trans_mode[valid_idx].sum()
                n_sound       = valid_idx.sum()

            return_dict['num obs'] = {}
            return_dict['num obs']['nadir land'] = N_nadir_land ; return_dict['num obs']['nadir ocean'] = N_nadir_ocean
            return_dict['num obs']['glint land'] = N_glint_land ; return_dict['num obs']['glint ocean'] = N_glint_ocean
            return_dict['num obs']['target'] = N_target ; return_dict['num obs']['transition'] = N_transition
            return_dict['num obs']['total'] = n_sound

            return_dict['var names'] = []

            if read_all_soundings:
                return_dict['assimilate'] = np.where(valid_idx, 1, 0).astype(np.int8)
                return_dict['var names'].append('assimilate')

            # now read the relevant variables
            return_dict['latitude'] = fid.variables['LATITUDE'][:][read_idx]
            return_dict['longitude'] = fid.variables['LONGITUDE'][:][read_idx]
            return_dict['times'] = all_times[read_idx]
            return_dict['surface_type'] = surf_type[read_idx]
            return_dict['operation_mode'] = oper_mode[read_idx]

            return_dict['var names'].extend(['latitude', 'longitude', 'times', 'surface_type', 'operation_mode'])

            optim_bias = self.rcf.get('CO2.OCO2.optim.bias_param')
            if optim_bias:
                return_dict['Xco2'] = fid.groups['RET2'].variables['ORIGINAL'][:][read_idx]
                return_dict['Xco2_err'] = fid.groups['RET2'].variables['ERROROBS_ORIGINAL'][:][read_idx]
            else:
                return_dict['Xco2'] = fid.groups['RET2'].variables['VALUE'][:][read_idx]
                return_dict['Xco2_err'] = fid.groups['RET2'].variables['ERROR'][:][read_idx]
            if read_all_soundings:
                return_dict['Xco2_err'][~valid_idx] = self.unassim_mdm

            if not assim_lmt:
                return_dict['Xco2_err'][:,0] = self.unassim_mdm
            if not assim_uts:
                return_dict['Xco2_err'][:,1] = self.unassim_mdm

            return_dict['var names'].extend(['Xco2', 'Xco2_err'])

            # pressure levels (in the file they are oriented surface to TOA)
            return_dict['pres_levels'] = fid.variables['PRESSURE'][:][read_idx] # in hPa, from surface to TOA, 20 levels (edges)
            return_dict['surf_pres'] = fid.groups['RETRIEVAL'].variables['PSURF'][:][read_idx]

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # Susan Kulawik's averaging kernels are already multiplied by the pressure weighting function (pwf), and reported on 20 levels.
            # However, my model reports layer average mole fractions. We can't undo the pressure weighting of her AKs, because not all the
            # levels had the same pressure weight. Specifically, the top and bottom edge had half the weight of all the others. Therefore,
            # to convert her 20-level AK to a 19-layer AK, we need to
            # (1) Multiply the top and bottom edges of her pwf and AK by 2.0
            # (2) Calculate the mid-level pwf and AK by averaging (since the layer thicknesses are identical, no need for fancy interpolation)
            # (3) If the pwf does not sum up to 1, calculate the scaling required to sum it up to 1, then apply the same scaling to the layer-based AK and pwf
            raw_co2_apri = fid.variables['CO2_PROFILE_APRIORI'][:][read_idx] # n_obs x 20
            raw_ak = fid.groups['RET2'].variables['AVERAGING_KERNEL'][:][read_idx] # n_obs x 2 x 20
            pwf = fid.groups['XCO2'].variables['PRESSURE_WEIGHT'][:][read_idx] # n_obs x 20
            n_obs, n_channel, n_lev = raw_ak.shape

            # we will later regrid the prior profile, so calculate the prior XCO2 to make sure that that is conserved
            xco2_prior = np.average(raw_co2_apri, axis=1, weights=pwf)

            pwf[:,0] = 2.0*pwf[:,0]
            pwf[:,-1] = 2.0*pwf[:,-1]
            pwf_mid = 0.5*(pwf[:,1:] + pwf[:,:-1])
            # What is the scaling factor needed to make the pwf_mid sum up to 1? It usually does anyway, this here is for safety.
            unity_scaling = 1.0/pwf_mid.sum(axis=1)
            pwf_mid = pwf_mid * unity_scaling[:, np.newaxis]
            # now do the same for AK
            raw_ak[:,:,0] = 2.0*raw_ak[:,:,0]
            raw_ak[:,:,-1] = 2.0*raw_ak[:,:,-1]
            layer_ak = 0.5*(raw_ak[:,:,1:] + raw_ak[:,:,:-1])
            return_dict['avg_kernel'] = layer_ak * unity_scaling[:,np.newaxis,np.newaxis] # n_obs x 2 x 19

            # now regrid the prior profile, conserving xco2
            co2_apri_layer = 0.5*(raw_co2_apri[:,1:] + raw_co2_apri[:,:-1]) # n_obs x 19
            xco2_new = np.average(co2_apri_layer, axis=1, weights=-np.diff(return_dict['pres_levels']))
            unity_scaling = xco2_prior/xco2_new
            return_dict['co2_apri'] = co2_apri_layer * unity_scaling[:, np.newaxis] # n_obs x 19

            # Susan's formula is
            # xco2_ak = (pwf, xa) + (averagingkernel, true - xa)
            # where the pwf is from the 'RET2' group, i.e., for the LMT product it has zeros high up. So we will store (pwf, xa) for the two channels.
            pwf_ret2 = fid.groups['RET2'].variables['PRESSURE_WEIGHT'][:][read_idx] # n_obs x 2 x 20
            return_dict['xco2_apri'] = np.zeros((n_obs, n_channel), np.float32)
            for i in range(n_channel):
                return_dict['xco2_apri'][:,i] = np.sum(raw_co2_apri*pwf_ret2[:,i,:], axis=1)

            return_dict['var names'].extend(['avg_kernel', 'co2_apri', 'xco2_apri'])

            # Now read some auxiliary variables for diagnosing problems
            aux_vars = self.rcf.get('satellite.OCO2.ACOS.auxiliary.variables').split()
            aux_var_attrs = {}
            for aux_var in aux_vars:
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]

                # If there are missing values, raise a warning
                var_values = var_obj[:][read_idx]
                if isinstance(var_values, np.ma.masked_array):
                    return_dict[var_name] = var_values.data
                    if any(var_values.mask):
                        missing_value = getattr(var_obj, 'missing_value')
                        sys.stderr.write('WARNING :: variable %s in file %s has %i masked/missing values\n'%\
                            (var_name, file_name, var_values.mask.sum()))
                else:
                    return_dict[var_name] = var_values

                return_dict['var names'].append(var_name)

                aux_var_attrs[var_name] = {}
                for attr_name in var_obj.ncattrs():
                    aux_var_attrs[var_name][attr_name] = getattr(var_obj, attr_name)

            return_dict['aux var attrs'] = aux_var_attrs

        return return_dict

    def __call__(self):
        # Write the bias parameter apri file first, if required
        optim_bc = self.rcf.get('CO2.OCO2.optim.bias_param', 'bool', default=False)
        if optim_bc:
            self.WriteParameterFile()

        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, num_dict, aux_var_attrs = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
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
        for obs_type, obs_num in num_dict.items():
            self.SatObservation[self.tracer]['file_attrs']['%s observations'%obs_type] = np.int32(obs_num)

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'OCO2 ACOS'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        n_lev = data_dict['pres_levels'].shape[1]
        n_lay = data_dict['co2_apri'].shape[1]
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lev'] = n_lev
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_lay'] = n_lay
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_channel'] = 2 # LMT and U

        self.SatObservation[self.tracer][instr_grp]['p_surf'] = data_dict['surf_pres'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_surf'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_surf'] = [('unit', 'Pascal'), \
            ('description', 'Retrieved surface pressure')]
        written_vars.append('surf_pres')

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr', 'n_channel')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones((n_obs, n_channel), np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr', 'n_channel')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['surface_type'] = data_dict['surface_type'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['surface_type'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['surface_type'] = [('comment', '1 => land, 0 => ocean')]
        written_vars.append('surface_type')

        self.SatObservation[self.tracer][instr_grp]['operation_mode'] = data_dict['operation_mode'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['operation_mode'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['operation_mode'] = \
            [('comment', '0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target')]
        written_vars.append('operation_mode')

        self.SatObservation[self.tracer][instr_grp]['p_levels'] = data_dict['pres_levels'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['p_levels'] = ('n_obs_instr', 'n_lev')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['p_levels'] = [('unit', 'Pascal'), \
            ('comment', 'Pressure boundaries for L2 retrieval, TOA first, ground last')]
        written_vars.append('pres_levels')

        if self.inflate_errors:
            # We should check for the existence of the variables in data_dict, because we may have asked for error inflation,
            # but not had any valid soundings on which to apply error inflation
            if 'Xco2_err_orig' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['XCO2_error_original'] = data_dict['Xco2_err_orig']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['XCO2_error_original'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['XCO2_error_original'] = \
                    [('unit', 'Dry air mole fraction in parts per million'), ('comment', 'Pre-inflation XCO2 errors from ACOS')]
                written_vars.append('Xco2_err_orig')

            if 'err_inflate_nsamples' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['num_samples_in_err_bin'] = data_dict['err_inflate_nsamples']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['num_samples_in_err_bin'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['num_samples_in_err_bin'] = [('comment', 'Number of samples averaged for error inflation')]
                written_vars.append('err_inflate_nsamples')

        self.SatObservation[self.tracer][instr_grp]['prior_mixing'] = data_dict['co2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_mixing'] = ('n_obs_instr', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_mixing'] = [('unit', 'Dry air mole fraction in parts per million'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('co2_apri')

        self.SatObservation[self.tracer][instr_grp]['avg_kernel'] = data_dict['avg_kernel'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['avg_kernel'] = ('n_obs_instr', 'n_channel', 'n_lay')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['avg_kernel'] = [('description', 'Column averaging kernel'), \
            ('comment', 'First index is the TOA, last index is the surface')]
        written_vars.append('avg_kernel')

        self.SatObservation[self.tracer][instr_grp]['prior_XCO2'] = data_dict['xco2_apri'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior_XCO2'] = ('n_obs_instr', 'n_channel')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior_XCO2'] = [('unit', 'Dry air mole fraction in parts per million'),
            ('description', 'Prior column average CO2 in the LMT and U channels')]
        written_vars.append('xco2_apri')

        # Now the auxiliary variables
        for var_name, var_value in data_dict.items():
            if not var_name in written_vars:
                self.SatObservation[self.tracer][instr_grp][var_name] = var_value
                self.SatObservation[self.tracer][instr_grp]['variable_shapes'][var_name] = ('n_obs_instr',)
                if var_name in aux_var_attrs:
                    self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name] = []
                    for attr_name, attr_value in aux_var_attrs[var_name].items():
                        self.SatObservation[self.tracer][instr_grp]['variable_attrs'][var_name].append((attr_name, attr_value))

class OCO2_B7101(OCO2):

    def __init__(self, *args, **kwargs):
        super(OCO2_B7101, self).__init__(*args, **kwargs)
        # Get a list of all L2 lite files and classify them by date/month
        self.makeFileList()
        # The keys to self.fp_bias are (surf_type, oper_mode)
        self.fp_bias = { \
            (1, 1): np.array([-0.13, -0.09, -0.01, -0.14, 0.00,  0.06, 0.09, 0.21]), \
            (1, 0): np.array([-0.17, -0.10, -0.02, -0.09, 0.04,  0.03, 0.13, 0.18]), \
            (1, 2): np.array([-0.17, -0.04,  0.02, -0.10, 0.05,  0.01, 0.07, 0.16]), \
            (0, 1): np.array([ 0.03,  0.00,  0.02,  0.00, 0.00, -0.08, 0.02, 0.01]) \
            }

    def makeFileList(self):
        """
        OCO2 lite files are named, e.g., oco2_LtCO2_150909_B7101A_150914134431s.nc4, where the last component is not predictable.
        Therefore, we should read in all the file names then associate them with their dates. This way, we don't have to look for
        oco2_LtCO2_yymmdd_*.nc4 each time we want the soundings for a particular day.
        """
        input_folder = self.rcf.get('satellite.OCO2.ACOS.CO2.data.folder')
        file_pattern = self.rcf.get('satellite.OCO2.ACOS.CO2.inputfile.pattern')
        next_day_hack = self.rcf.get('satellite.OCO2.ACOS.next_day_hack', 'bool', default=False)
        all_files = glob(os.path.join(input_folder, file_pattern))
        lite_files_by_date = defaultdict(list)
        for file_name in all_files:
            base_name = os.path.basename(file_name)
            date_str  = base_name.split('_')[2]
            date_time = datetime.strptime(date_str, '%y%m%d') # this works because python's default pivot year is 1969
            lite_files_by_date[date_time].append(file_name)
            if next_day_hack:
                # OCO-2 classifies soundings by orbit. Once an orbit is considered to be on a certain day, then all soundings
                # in that orbit are put in the lite file for that day. However, the 'day' for an orbit is calculated as its
                # day of equator crossing. So it's possible for the UTC day to roll over once the platform has crossed the
                # equator. All this is to say that the lite file for, say, June 22 2015, can contain a few soundings from June
                # 23, 2015. In other words, to get all soundings for June 23, 2015, we need to look at the lite files from June 23
                # as well as June 22. So each file has to be added to the next date as well.
                lite_files_by_date[date_time+timedelta(days=1)].append(file_name)

        # Now classify them by day or month, depending on self.split_period
        self.filename_dict = defaultdict(list)
        if self.split_period == 'm':
            ym_list = self.get_YM_tuples()
            for year, month in ym_list:
                month_end = calendar.monthrange(year, month)[1]
                for i in range(1, month_end+1):
                    this_day = datetime(year, month, i)
                    if this_day in lite_files_by_date:
                        self.filename_dict[(year,month)].extend(lite_files_by_date[this_day])
        elif self.split_period == 'd':
            ymd_list = self.get_YMD_tuples()
            for year, month, day in ymd_list:
                this_day = datetime(year, month, day)
                if this_day in lite_files_by_date:
                    self.filename_dict[(year,month,day)].extend(lite_files_by_date[this_day])

    def readData(self, file_name):
        use_qf = self.rcf.get('satellite.OCO2.ACOS.quality_flag', 'bool') # whether to use Chris O'Dell's quality flag or not
        xco2_varname = self.rcf.get('satellite.OCO2.ACOS.CO2.varname') # whether we want to assimilate XCO2 with or without bias correction

        # The data can be subsampled according to a few other variables as well
        restrict_dict = {}
        restrict_vars = self.rcf.get('satellite.OCO2.ACOS.restrict.vars', default='').split() # a list such as 'Retrieval/albedo_2 Preprocessors/h2o_ratio ...'
        for restrict_var in restrict_vars:
            var_name = restrict_var.split('/')[-1]
            restrict_vals = [float(s) for s in self.rcf.get('satellite.OCO2.ACOS.restrict.%s'%var_name).split()]
            restrict_dict[var_name] = restrict_vals

        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:

            n_sound = len(fid.dimensions['sounding_id'])

            # First, we need to classify the soundings
            # From the variable comment: "0=ocean;1=land"
            surface_type = fid.groups['Retrieval'].variables['surface_type'][:]
            # From the variable comment: "OCO-2 Operation Mode: 0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target"
            oper_mode = fid.groups['Sounding'].variables['operation_mode'][:]
            # We will reject the transition data, because it has not been looked at in detail by the L2 team. Target mode
            # data will have its own warn level threshold. Nadir ocean data should be rejected. Both glint land and ocean
            # data will be used, but with their individual warn levels.

            # We need to distinguish six types of soundings
            nadir_land  = np.logical_and(surface_type == 1, oper_mode == 0) ; N_nadir_land  = nadir_land.sum()
            nadir_ocean = np.logical_and(surface_type == 0, oper_mode == 0) ; N_nadir_ocean = nadir_ocean.sum() # Annmarie says these are horrible
            glint_land  = np.logical_and(surface_type == 1, oper_mode == 1) ; N_glint_land  = glint_land.sum()
            glint_ocean = np.logical_and(surface_type == 0, oper_mode == 1) ; N_glint_ocean = glint_ocean.sum()
            target_mode = (oper_mode == 2) ; N_target     = target_mode.sum()
            trans_mode  = (oper_mode == 3) ; N_transition = trans_mode.sum()

            # each sounding must be one of the above six types, so their sum should be the total number of soundings
            if n_sound != N_nadir_land + N_nadir_ocean + N_glint_land + N_glint_ocean + N_target + N_transition:
                sys.stderr.write('There are %i land nadir, %i ocean nadir, %i land glint, %i ocean glint, %i target and %i transition soundings, which do not add up to %i'%\
                    (N_nadir_land, N_nadir_ocean, N_glint_land, N_glint_ocean, N_target, N_transition, n_sound))
                raise RuntimeError

            warn_levels = fid.variables['warn_level'][:] # integers from 0 to 19
            # 19 means use all data, -1 means reject all data. By default, we'll reject all target and transition mode
            # soundings as well as all ocean nadir soundings, and accept all others (land glint, land nadir, ocean glint).
            gl_thresh = self.rcf.get('satellite.OCO2.ACOS.glint.land.warn_thres', 'int', default=19)
            go_thresh = self.rcf.get('satellite.OCO2.ACOS.glint.ocean.warn_thres', 'int', default=19)
            nl_thresh = self.rcf.get('satellite.OCO2.ACOS.nadir.land.warn_thres', 'int', default=19)
            no_thresh = self.rcf.get('satellite.OCO2.ACOS.nadir.ocean.warn_thres', 'int', default=-1)
            tg_thresh = self.rcf.get('satellite.OCO2.ACOS.target.warn_thres', 'int', default=-1)
            tr_thresh = self.rcf.get('satellite.OCO2.ACOS.transition.warn_thres', 'int', default=-1)

            valid_idx = np.logical_or.reduce( ( \
                np.logical_and(nadir_land,  warn_levels <= nl_thresh), \
                np.logical_and(nadir_ocean, warn_levels <= no_thresh), \
                np.logical_and(glint_land,  warn_levels <= gl_thresh), \
                np.logical_and(glint_ocean, warn_levels <= go_thresh), \
                np.logical_and(target_mode, warn_levels <= tg_thresh), \
                np.logical_and(trans_mode,  warn_levels <= tr_thresh), \
                ) )

            # We can further filter by Chris O'Dell's xco2_quality_flag. If we only want to filter by xco2_quality_flag, then
            # we should set use_qf to True, and set all land glint, land nadir and ocean glint warn thresholds to 19 (which
            # they are by default). If we want to use soundings that pass xco2_quality_flag and are of a certain mode, then
            # we need to set use_qf, and the thresholds for all other modes to -1.
            if use_qf:
                valid_idx_qf = (fid.variables['xco2_quality_flag'][:] == 0)
                valid_idx = np.logical_and(valid_idx, valid_idx_qf)

            # We can further filter by restrictions imposed by auxiliary variables
            for aux_var in restrict_vars:
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]
                var_min, var_max = restrict_dict[var_name]
                restrict_idx = np.ma.masked_inside(var_obj[:], var_min, var_max).mask
                # restrict_idx is True for valid soundings, False for rejected soundings
                if np.any(~restrict_idx):
                    n_reject = (~restrict_idx).sum()
                    print('INFO: %i soundings do not meet restriction on %s'%(n_reject, aux_var))
                    valid_idx = np.logical_and(valid_idx, restrict_idx)

            # We are looking at lite files from this day as well as the previous day. So we need to filter for time.
            all_times = np.array([datetime(1970,1,1)+timedelta(seconds=d) for d in fid.variables['time'][:]])
            time_idx = np.array([self.StartDate <= d and d < self.EndDate for d in all_times])
            valid_idx = np.logical_and(time_idx, valid_idx)

            # Recompute the number of different obs types from the valid ones
            N_nadir_land  = nadir_land[valid_idx].sum()
            N_nadir_ocean = nadir_ocean[valid_idx].sum()
            N_glint_land  = glint_land[valid_idx].sum()
            N_glint_ocean = glint_ocean[valid_idx].sum()
            N_target      = target_mode[valid_idx].sum()
            N_transition  = trans_mode[valid_idx].sum()
            n_sound       = valid_idx.sum()

            return_dict['num obs'] = {}
            return_dict['num obs']['nadir land'] = N_nadir_land ; return_dict['num obs']['nadir ocean'] = N_nadir_ocean
            return_dict['num obs']['glint land'] = N_glint_land ; return_dict['num obs']['glint ocean'] = N_glint_ocean
            return_dict['num obs']['target'] = N_target ; return_dict['num obs']['transition'] = N_transition
            return_dict['num obs']['total'] = n_sound

            return_dict['var names'] = []

            # now read the relevant variables
            return_dict['latitude'] = fid.variables['latitude'][:][valid_idx]
            return_dict['longitude'] = fid.variables['longitude'][:][valid_idx]
            return_dict['times'] = np.array([datetime(1970,1,1)+timedelta(seconds=d) for d in fid.variables['time'][:][valid_idx]])

            # We need to correct for residual FP-dependent bias
            xco2_prebias = fid.variables[xco2_varname][:][valid_idx]
            footprints = fid.groups['Sounding'].variables['footprint'][:][valid_idx]
            return_dict['Xco2'] = self.correctResidualFPBias(xco2_prebias, oper_mode[valid_idx], surface_type[valid_idx], footprints)

            return_dict['Xco2_err'] = fid.variables['xco2_uncertainty'][:][valid_idx]

            return_dict['var names'].extend(['latitude', 'longitude', 'times', 'Xco2', 'Xco2_err'])

            # pressure levels (in the file they are oriented TOA to surface)
            return_dict['pres_levels'] = 100.0 * fid.variables['pressure_levels'][:][valid_idx] # in Pa, from TOA to surface
            return_dict['surf_pres'] = 100.0 * fid.groups['Retrieval'].variables['psurf'][:][valid_idx]

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # The averaging kernel, prior profile and pressure weighting function have to be re-gridded to mid-levels
            raw_co2_apri = fid.variables['co2_profile_apriori'][:][valid_idx]
            raw_ak = fid.variables['xco2_averaging_kernel'][:][valid_idx]
            raw_pwf = fid.variables['pressure_weight'][:][valid_idx]
            mid_levels = 0.5*(return_dict['pres_levels'][:,1:] + return_dict['pres_levels'][:,:-1])
            layer_thickness = np.diff(return_dict['pres_levels'], axis=1)
            n_obs, n_lev = raw_ak.shape

            return_dict['avg_kernel'] = np.zeros((n_obs, n_lev-1), np.float64)
            return_dict['co2_apri'] = np.zeros((n_obs, n_lev-1), np.float64)
            # What Chris calls the normalized averaging kernel -- standard since ACOS B3.5 -- is different from ACOS B3.4
            # and below. If A is the formal 20x20 averaging kernel in mixing ratio space, then a_i = (A^T h)_i/h_i, where
            # h = \delta_P/Psurf is the pressure weighting vector. Therefore, to interpolate to mid-levels, we do not need
            # to divide by the pressure weighting function.
            for i_obs in range(n_obs):
                ak_norm = raw_ak[i_obs] # still 20 values
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], ak_norm, k=1) # same as UnivariateSpline with smoothing forced to 0
                ak_new = spl(mid_levels[i_obs])
                pwf_new = layer_thickness[i_obs]/return_dict['surf_pres'][i_obs]
                return_dict['avg_kernel'][i_obs] = ak_new
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], raw_co2_apri[i_obs], k=1)
                return_dict['co2_apri'][i_obs] = spl(mid_levels[i_obs])

            return_dict['var names'].extend(['avg_kernel', 'co2_apri'])

            # Now read some auxiliary variables for diagnosing problems
            aux_vars = self.rcf.get('satellite.OCO2.ACOS.auxiliary.variables').split()
            aux_var_attrs = {}
            for aux_var in aux_vars:
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]

                # If there are missing values, raise a warning
                var_values = var_obj[:][valid_idx]
                if isinstance(var_values, np.ma.masked_array):
                    return_dict[var_name] = var_values.data
                    if any(var_values.mask):
                        missing_value = getattr(var_obj, 'missing_value')
                        sys.stderr.write('WARNING :: variable %s in file %s has %i masked/missing values\n'%\
                            (var_name, file_name, var_values.mask.sum()))
                else:
                    return_dict[var_name] = var_values

                return_dict['var names'].append(var_name)

                aux_var_attrs[var_name] = {}
                for attr_name in var_obj.ncattrs():
                    aux_var_attrs[var_name][attr_name] = getattr(var_obj, attr_name)

            return_dict['aux var attrs'] = aux_var_attrs

        return return_dict

class OCO2_MEASURES_OSSE(OCO2):

    def __init__(self, *args, **kwargs):
        super(OCO2_MEASURES_OSSE, self).__init__(*args, **kwargs)
        # Check if we're using the original or the gap-filled product
        self.gap_filled = self.rcf.get('satellite.OCO2.Nguyen.gap_filled', 'bool')
        if self.gap_filled:
            self.readData = self.ReadData_filled
            # Also need to read in a land/ocean mask
            self.LoadLSMask()
        else:
            self.readData = self.ReadData_raw

        if self.split_period != 'd':
            raise ValueError('MEASURES OSSE needs daily inputs') # not really, but not worth coding up a more flexible routine
        self.filename_dict = defaultdict(list)
        file_patt = self.rcf.get('satellite.OCO2.Nguyen.input_patt')
        ymd_list = self.get_YMD_tuples()
        for year, month, day in ymd_list:
            file_name = datetime(year, month, day).strftime(file_patt)
            if os.path.exists(file_name):
                self.filename_dict[(year,month,day)] = [file_name]

    def LoadLSMask(self):
        lsmask_file = self.rcf.get('satellite.OCO2.Nguyen.landmask.file')
        with my_Dataset(lsmask_file, 'r') as fid:
            self.lsmask_lats = fid.variables['lat'][:]
            self.lsmask_lons = fid.variables['lon'][:]
            self.lsmask_land = fid.variables['land'][:]

    def ReadData_raw(self, file_name):
        # Read histo_input files
        surf_type = self.rcf.get('satellite.OCO2.Nguyen.surface_type', 'int')
        sat_error = self.rcf.get('satellite.OCO2.Nguyen.osse.error', 'float') # should be 1.5 ppm or so...

        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:

            valid_idx = fid.variables['surface_type'][:] == surf_type

            n_sound = valid_idx.sum()
            return_dict['num obs'] = {}
            return_dict['num obs']['total'] = n_sound

            return_dict['var names'] = []
            # now read the relevant variables
            return_dict['latitude'] = fid.variables['latitude'][:][valid_idx]
            return_dict['longitude'] = fid.variables['longitude'][:][valid_idx]

            sounding_id = fid.variables['sounding_id'][:][valid_idx]
            times = []
            for id in sounding_id:
                id = int(id//100) # forget the milliseconds, convert to regular integer so datetime doesn't crib
                second = id%100 ; id = id//100
                minute = id%100 ; id = id//100
                hour   = id%100 ; id = id//100
                day    = id%100 ; id = id//100
                month  = id%100 ; id = id//100
                year = id
                times.append(datetime(year, month, day, hour, minute, second))
            return_dict['times'] = np.array(times)

            return_dict['Xco2'] = fid.variables['modeled_raw'][:][valid_idx]
            return_dict['Xco2_err'] = sat_error * np.ones(n_sound, np.float64)
            return_dict['assimilate'] = np.ones(n_sound, np.int8)

            return_dict['var names'].extend(['latitude', 'longitude', 'times', 'Xco2', 'Xco2_err', 'assimilate'])

            # For this OSSE, we do not separate between nadir and glint
            return_dict['operation_mode'] = np.ones(n_sound, np.int8)
            return_dict['surface_type'] = fid.variables['surface_type'][:][valid_idx]

            return_dict['var names'].extend(['operation_mode', 'surface_type'])

        return return_dict

    def ReadData_filled(self, file_name):
        # Read histo_input files
        surf_type = self.rcf.get('satellite.OCO2.Nguyen.surface_type', 'int')

        return_dict = {}
        with h5py.File(file_name, 'r') as fid:

            # need to choose soundings corresponding to the surface type
            lats = fid['/lat'][0]
            lons = fid['/lon'][0]
            lat_idx = find_closest(self.lsmask_lats, lats)
            lon_idx = find_closest(self.lsmask_lons, lons)
            is_land = self.lsmask_land[lat_idx, lon_idx]
            valid_idx = is_land == surf_type # if surf_type is 1, this will be true for all land pixels

            n_sound = valid_idx.sum()
            return_dict['num obs'] = {}
            return_dict['num obs']['total'] = n_sound

            return_dict['var names'] = []
            # now read the relevant variables
            return_dict['latitude'] = lats[valid_idx]
            return_dict['longitude'] = lons[valid_idx]
            return_dict['times'] = np.array([datetime(1970,1,1)+timedelta(seconds=d) for d in fid['time'][0][valid_idx]])
            # make up the sounding IDs, since they do not exist
            sounding_id = []
            for t in return_dict['times']:
                id = (((((t.year*1000 + t.month)*100 + t.day)*100 + t.hour)*100 + t.minute)*100 + t.second)*100 + int(t.microsecond/10000)
                sounding_id.append(id)
            return_dict['sounding_id'] = np.array(sounding_id, np.int64)

            return_dict['Xco2'] = fid['xco2'][0][valid_idx]
            return_dict['Xco2_err'] = fid['xco2_uncertainty'][0][valid_idx]
            return_dict['assimilate'] = np.ones(n_sound, np.int8)

            return_dict['var names'].extend(['latitude', 'longitude', 'times', 'Xco2', 'Xco2_err', 'assimilate', 'sounding_id'])

            # For this OSSE, we do not separate between nadir and glint
            return_dict['operation_mode'] = np.ones(n_sound, np.int8)
            return_dict['surface_type'] = is_land[valid_idx].astype(np.int8)

            return_dict['var names'].extend(['operation_mode', 'surface_type'])

        return return_dict

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            raise ValueError("Invalid split period specified for satellite data")

        data_dict, num_dict, aux_var_attrs = self.readPeriod(ymd_tuple)

        n_obs = len(data_dict['Xco2'])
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
        for obs_type, obs_num in num_dict.items():
            self.SatObservation[self.tracer]['file_attrs']['%s observations'%obs_type] = np.int32(obs_num)

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in data_dict['times']], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Observation date and time')]
        written_vars.append('times')

        self.SatObservation[self.tracer]['latitude'] = data_dict['latitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]
        written_vars.append('latitude')

        self.SatObservation[self.tracer]['longitude'] = data_dict['longitude'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]
        written_vars.append('longitude')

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
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {'instrument_name': 'OCO2 ACOS'}
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = data_dict['Xco2'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2')

        if self.assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = data_dict['Xco2_err'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('comment', 'These data will not be assimilated')]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('unit', 'Dry air mole fraction in parts per million')]
        written_vars.append('Xco2_err')

        self.SatObservation[self.tracer][instr_grp]['surface_type'] = data_dict['surface_type'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['surface_type'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['surface_type'] = [('comment', '1 => land, 0 => ocean')]
        written_vars.append('surface_type')

        self.SatObservation[self.tracer][instr_grp]['operation_mode'] = data_dict['operation_mode'].astype(np.int8)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['operation_mode'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['operation_mode'] = [('comment', '0=Nadir, 1=Glint, 2=Target, 3=Transition to/from Target')]
        written_vars.append('operation_mode')

        self.SatObservation[self.tracer][instr_grp]['sounding_id'] = data_dict['sounding_id'].astype(np.int64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sounding_id'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sounding_id'] = [('comment', 'This could be made up, especially for gap-filled obs')]
        written_vars.append('sounding_id')

        if self.inflate_errors:
            # We should check for the existence of the variables in data_dict, because we may have asked for error inflation,
            # but not had any valid soundings on which to apply error inflation
            if 'Xco2_err_orig' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['XCO2_error_original'] = data_dict['Xco2_err_orig']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['XCO2_error_original'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['XCO2_error_original'] = \
                    [('unit', 'Dry air mole fraction in parts per million'), ('comment', 'Pre-inflation XCO2 errors from ACOS')]
                written_vars.append('Xco2_err_orig')

            if 'err_inflate_nsamples' in data_dict:
                self.SatObservation[self.tracer][instr_grp]['num_samples_in_err_bin'] = data_dict['err_inflate_nsamples']
                self.SatObservation[self.tracer][instr_grp]['variable_shapes']['num_samples_in_err_bin'] = ('n_obs_instr',)
                self.SatObservation[self.tracer][instr_grp]['variable_attrs']['num_samples_in_err_bin'] = [('comment', 'Number of samples averaged for error inflation')]
                written_vars.append('err_inflate_nsamples')

class OCO_Baker_Common(OCO2):

    def __init__(self, *args, **kwargs):
        super(OCO_Baker_Common, self).__init__(*args, **kwargs)
        # Dave Baker put all 10 second soundings in one file, for all modes
        self.baker_common_file = self.rcf.get('satellite.%s.CO2.common_input'%self.instrument_name)
        self.filename_dict = defaultdict(list)
        if self.split_period == 'm':
            ym_list = self.get_YM_tuples()
            for year, month in ym_list:
                self.filename_dict[(year,month)] = [self.baker_common_file]
        elif self.split_period == 'd':
            ymd_list = self.get_YMD_tuples()
            for year, month, day in ymd_list:
                self.filename_dict[(year,month,day)] = [self.baker_common_file]

    def readData(self, file_name):
        use_qf = self.rcf.get('satellite.%s.quality_flag'%self.instrument_name, 'bool') # whether to use Chris O'Dell's quality flag or not
        xco2_varname = self.rcf.get('satellite.%s.CO2.varname'%self.instrument_name) # whether we want to assimilate XCO2 with or without bias correction

        # What are the allowed data types?
        data_types = self.rcf.get('satellite.%s.CO2.baker.data_types'%self.instrument_name).split()
        data_type_dict = OrderedDict()
        for dt in data_types:
            atoms = dt.split(',')
            data_type_dict[atoms[0].strip()] = int(atoms[1])
        allowed_data_types = self.rcf.get('satellite.%s.CO2.allowed.data_types'%self.instrument_name).split()
        allowed_dtype_ints = []
        for t in allowed_data_types:
            allowed_dtype_ints.append(data_type_dict[t])

        # The data can be subsampled according to a few other variables as well. For Dave Baker's common file, we can put a minimum on the
        # number of single shots to go into a 10s average, or restrict by latitude, etc.
        restrict_dict = {}
        restrict_vars = self.rcf.get('satellite.%s.CO2.restrict.vars'%self.instrument_name, default='').split() # a list such as 'Retrieval/albedo_2 Preprocessors/h2o_ratio ...'
        for restrict_var in restrict_vars:
            var_name = restrict_var.split('/')[-1]
            restrict_vals = [float(s) for s in self.rcf.get('satellite.%s.CO2.restrict.%s'%(self.instrument_name,var_name)).split()]
            restrict_dict[var_name] = restrict_vals

        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:

            # Get the indices corresponding to this particular year/month/date
            file_dates = fid.variables['date'][:]
            time_idx = np.logical_and(file_dates[:,0] == self.StartDate.year, file_dates[:,1] == self.StartDate.month)
            if self.split_period == 'd':
                time_idx = np.logical_and(time_idx, file_dates[:,2] == self.StartDate.day)

            if time_idx.sum() == 0:
                return return_dict

            # Use Dave Baker's new 'data_type' variable to restrict
            data_type = fid.variables['data_type'][:][time_idx]
            valid_idx = np.array([x in allowed_dtype_ints for x in data_type])

            # We can further filter by Chris O'Dell's xco2_quality_flag. Not necessary usually because David already does that.
            if use_qf:
                valid_idx_qf = (fid.variables['xco2_quality_flag'][:][time_idx] == 0)
                valid_idx = np.logical_and(valid_idx, valid_idx_qf)

            # We can further filter by restrictions imposed by auxiliary variables
            for aux_var in restrict_vars:
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]
                var_min, var_max = restrict_dict[var_name]
                restrict_idx = np.logical_and(var_obj[:][time_idx] >= var_min, var_obj[:][time_idx] <= var_max)
                # restrict_idx is True for valid soundings, False for rejected soundings
                if np.any(~restrict_idx):
                    n_reject = (~restrict_idx).sum()
                    self.log_message(self.sat_obs_log_file, 'INFO: %i soundings do not meet restriction on %s'%(n_reject, aux_var), True)
                    valid_idx = np.logical_and(valid_idx, restrict_idx)

            # Classify the soundings returned by data type
            return_dict['num obs'] = {}
            for k,v in data_type_dict.items():
                idx = (data_type == v)
                return_dict['num obs'][k] = idx.sum()
            return_dict['num obs']['total'] = len(data_type)

            return_dict['var names'] = []
            # The satellite input file will have all soundings within this time period. However, only indices in 'valid_idx' will have
            # a realistic MDM, all others will have XCO2 error set to self.unassim_mdm

            # now read the relevant variables
            return_dict['latitude'] = fid.variables['latitude'][:][time_idx]
            return_dict['longitude'] = fid.variables['longitude'][:][time_idx]
            # Dave's latest file has invalid values for 'time', so we read 'date' instead
            #return_dict['times'] = np.array([datetime(1970,1,1)+timedelta(seconds=d) for d in fid.variables['time'][:][time_idx]])
            return_dict['times'] = np.array([datetime(*d) for d in fid.variables['date'][:,:6][time_idx]])

            xco2 = fid.variables[xco2_varname][:][time_idx]
            # Do we need scale conversion for CO2?
            convert_to_X2019 = self.rcf.get('CO2.%s.convert.X2007.to.X2019'%self.instrument_name, 'bool', default=False)
            if convert_to_X2019:
                xco2 = xco2*1.00079 - 0.142
            return_dict['Xco2'] = xco2
            # What we use for XCO2 uncertainty depends on where we want to use canned model errors or TM5's model errors
            if self.rcf.get('sat.CO2.only.obs.error', 'bool', default=False):
                # Use canned model errors
                xco2_err = np.sqrt(fid.variables['xco2_uncertainty'][:][time_idx]**2 + fid.variables['model_error'][:][time_idx]**2)
            else:
                # Get errors from TM5's fwd runs during 4DVAR
                xco2_err = fid.variables['xco2_uncertainty'][:][time_idx]
            return_dict['Xco2_err'] = xco2_err
            return_dict['Xco2_err'][~valid_idx] = self.unassim_mdm
            return_dict['assimilate'] = np.where(valid_idx, 1, 0).astype(np.int8)

            return_dict['var names'].extend(['latitude', 'longitude', 'times', 'Xco2', 'Xco2_err', 'assimilate'])

            # pressure levels (the file gives surface pressure and sigma levels)
            return_dict['surf_pres'] = 100.0 * fid.variables['psurf'][:][time_idx]
            # create the pressure levels from the variable 'sigma_levels', which runs from TOA to the surface
            try:
                sigma = fid.variables['sigma_levels'][:]
            except KeyError: # Chris didn't include this in some of his 10s files
                sigma = np.zeros(20, np.float64)
                sigma[0] = 1.0E-4
                sigma[1:] = np.linspace(1,19,19)/19.0
            return_dict['pres_levels'] = np.zeros((len(return_dict['surf_pres']), len(sigma)), np.float32)
            for ilev in range(len(sigma)):
                return_dict['pres_levels'][:,ilev] = sigma[ilev] * return_dict['surf_pres']

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # The averaging kernel, prior profile and pressure weighting function have to be re-gridded to mid-levels
            raw_co2_apri = fid.variables['co2_profile_apriori'][:][time_idx] # these are TOA to surface
            raw_ak = fid.variables['xco2_averaging_kernel'][:][time_idx] # these are TOA to surface
            #raw_pwf = fid.variables['pressure_weight'][:][valid_idx]
            mid_levels = 0.5*(return_dict['pres_levels'][:,1:] + return_dict['pres_levels'][:,:-1])
            layer_thickness = np.diff(return_dict['pres_levels'], axis=1)
            n_obs, n_lev = raw_ak.shape

            return_dict['avg_kernel'] = np.zeros((n_obs, n_lev-1), np.float64)
            return_dict['co2_apri'] = np.zeros((n_obs, n_lev-1), np.float64)
            # What Chris calls the normalized averaging kernel -- standard since ACOS B3.5 -- is different from ACOS B3.4
            # and below. If A is the formal 20x20 averaging kernel in mixing ratio space, then a_i = (A^T h)_i/h_i, where
            # h = \delta_P/Psurf is the pressure weighting vector. Therefore, to interpolate to mid-levels, we do not need
            # to divide by the pressure weighting function.
            for i_obs in range(n_obs):
                ak_norm = raw_ak[i_obs] # still 20 values
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], ak_norm, k=1) # same as UnivariateSpline with smoothing forced to 0
                ak_new = spl(mid_levels[i_obs])
                #pwf_new = layer_thickness[i_obs]/return_dict['surf_pres'][i_obs]
                return_dict['avg_kernel'][i_obs] = ak_new
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], raw_co2_apri[i_obs], k=1)
                return_dict['co2_apri'][i_obs] = spl(mid_levels[i_obs])

            return_dict['var names'].extend(['avg_kernel', 'co2_apri'])

            # Now read some auxiliary variables for diagnosing problems
            aux_vars = self.rcf.get('satellite.%s.CO2.auxiliary.variables'%self.instrument_name).split()
            aux_var_attrs = {}
            for aux_var in aux_vars:
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]

                # If there are missing values, raise a warning
                var_values = var_obj[:][time_idx]
                if isinstance(var_values, np.ma.masked_array):
                    return_dict[var_name] = var_values.data
                    if any(var_values.mask):
                        sys.stderr.write('WARNING :: variable %s in file %s has %i masked/missing values\n'%\
                            (var_name, file_name, var_values.mask.sum()))
                else:
                    return_dict[var_name] = var_values

                return_dict['var names'].append(var_name)

                aux_var_attrs[var_name] = {}
                for attr_name in var_obj.ncattrs():
                    aux_var_attrs[var_name][attr_name] = getattr(var_obj, attr_name)

            return_dict['aux var attrs'] = aux_var_attrs

        return return_dict

class OCO2_Baker_Common(OCO_Baker_Common):

    def __init__(self, *args, **kwargs):
        super_kwargs = {} ; super_kwargs.update(kwargs)
        super_kwargs['instrument'] = 'OCO2'
        super(OCO2_Baker_Common, self).__init__(*args, **super_kwargs)

class OCO3_Baker_Common(OCO_Baker_Common):

    def __init__(self, *args, **kwargs):
        super_kwargs = {} ; super_kwargs.update(kwargs)
        super_kwargs['instrument'] = 'OCO3'
        super(OCO3_Baker_Common, self).__init__(*args, **super_kwargs)

class OCO2_LMT_fwd_sampling(OCO2_Baker_Common):

    def readData(self, file_name):
        # What are the allowed data types?
        data_types = self.rcf.get('satellite.OCO2.CO2.baker.data_types').split()
        data_type_dict = OrderedDict()
        for dt in data_types:
            atoms = dt.split(',')
            data_type_dict[atoms[0].strip()] = int(atoms[1])
        allowed_data_types = self.rcf.get('satellite.OCO2.CO2.allowed.data_types').split()
        allowed_dtype_ints = []
        for t in allowed_data_types:
            allowed_dtype_ints.append(data_type_dict[t])

        # What are the years we want to collapse onto a single year?
        years_to_read = [int(s) for s in self.rcf.get('satellite.OCO2.CO2.years_to_read').split()]

        return_dict = {}
        with my_Dataset(file_name, 'r') as fid:

            # Get the indices corresponding to this particular month/date. We will collapse multiple years onto one year.
            file_dates = fid.variables['date'][:]
            year_idx = np.array([y in years_to_read for y in file_dates[:,0]])
            valid_idx = np.logical_and(year_idx, file_dates[:,1] == self.StartDate.month)
            if self.split_period == 'd':
                valid_idx = np.logical_and(valid_idx, file_dates[:,2] == self.StartDate.day)

            if valid_idx.sum() == 0:
                return return_dict

            # Eliminate all Feb 29th data, too much headache dealing with leap years
            leap_year_idx = np.logical_and(file_dates[:,1] == 2, file_dates[:,2] == 29)
            valid_idx = np.logical_and(valid_idx, ~leap_year_idx)

            # Use Dave Baker's new 'data_type' variable to restrict
            data_type = fid.variables['data_type'][:]
            data_idx = np.array([x in allowed_dtype_ints for x in data_type])
            valid_idx = np.logical_and(data_idx, valid_idx)

            # Insert filtering by xco2_quality_flag if required

            # Classify the soundings returned by data type
            return_dict['num obs'] = {}
            for k,v in data_type_dict.items():
                idx = (data_type[valid_idx] == v)
                return_dict['num obs'][k] = idx.sum()
            return_dict['num obs']['total'] = valid_idx.sum()

            return_dict['var names'] = []

            # now read the relevant variables
            return_dict['latitude'] = fid.variables['latitude'][:][valid_idx]
            return_dict['longitude'] = fid.variables['longitude'][:][valid_idx]
            temp_time = [datetime(*d) for d in fid.variables['date'][:,:6][valid_idx]]
            return_dict['times'] = np.array([t.replace(year=self.StartDate.year) for t in temp_time])

            return_dict['Xco2'] = np.zeros(valid_idx.sum(), np.float64)
            return_dict['Xco2_err'] = np.ones(valid_idx.sum(), np.float64)

            return_dict['var names'].extend(['latitude', 'longitude', 'times', 'Xco2', 'Xco2_err'])

            # pressure levels (the file gives surface pressure and sigma levels)
            return_dict['surf_pres'] = 100.0 * fid.variables['psurf'][:][valid_idx]
            # create the pressure levels from the variable 'sigma_levels', which runs from TOA to the surface
            sigma = fid.variables['sigma_levels'][:]
            return_dict['pres_levels'] = np.zeros((len(return_dict['surf_pres']), len(sigma)), np.float32)
            for ilev in range(len(sigma)):
                return_dict['pres_levels'][:,ilev] = sigma[ilev] * return_dict['surf_pres']

            return_dict['var names'].extend(['pres_levels', 'surf_pres'])

            # The averaging kernel, prior profile and pressure weighting function have to be re-gridded to mid-levels
            raw_co2_apri = fid.variables['co2_profile_apriori'][:][valid_idx]
            raw_ak = fid.variables['xco2_averaging_kernel'][:][valid_idx]
            #raw_pwf = fid.variables['pressure_weight'][:][valid_idx]
            mid_levels = 0.5*(return_dict['pres_levels'][:,1:] + return_dict['pres_levels'][:,:-1])
            layer_thickness = np.diff(return_dict['pres_levels'], axis=1)
            n_obs, n_lev = raw_ak.shape

            return_dict['avg_kernel'] = np.zeros((n_obs, n_lev-1), np.float64)
            return_dict['co2_apri'] = np.zeros((n_obs, n_lev-1), np.float64)
            # What Chris calls the normalized averaging kernel -- standard since ACOS B3.5 -- is different from ACOS B3.4
            # and below. If A is the formal 20x20 averaging kernel in mixing ratio space, then a_i = (A^T h)_i/h_i, where
            # h = \delta_P/Psurf is the pressure weighting vector. Therefore, to interpolate to mid-levels, we do not need
            # to divide by the pressure weighting function.
            for i_obs in range(n_obs):
                ak_norm = raw_ak[i_obs] # still 20 values
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], ak_norm, k=1) # same as UnivariateSpline with smoothing forced to 0
                ak_new = spl(mid_levels[i_obs])
                #pwf_new = layer_thickness[i_obs]/return_dict['surf_pres'][i_obs]
                return_dict['avg_kernel'][i_obs] = ak_new
                spl = interpolate.InterpolatedUnivariateSpline(return_dict['pres_levels'][i_obs], raw_co2_apri[i_obs], k=1)
                return_dict['co2_apri'][i_obs] = spl(mid_levels[i_obs])

            return_dict['var names'].extend(['avg_kernel', 'co2_apri'])

            # Now read some auxiliary variables for diagnosing problems
            aux_vars = self.rcf.get('satellite.OCO2.CO2.auxiliary.variables').split()
            aux_var_attrs = {}
            for aux_var in aux_vars:
                try:
                    grp_name, var_name = aux_var.split('/')
                    var_obj = fid.groups[grp_name].variables[var_name]
                except ValueError:
                    var_name = aux_var
                    var_obj = fid.variables[aux_var]

                # If there are missing values, raise a warning
                var_values = var_obj[:][valid_idx]
                if isinstance(var_values, np.ma.masked_array):
                    return_dict[var_name] = var_values.data
                    if any(var_values.mask):
                        sys.stderr.write('WARNING :: variable %s in file %s has %i masked/missing values\n'%\
                            (var_name, file_name, var_values.mask.sum()))
                else:
                    return_dict[var_name] = var_values

                return_dict['var names'].append(var_name)

                aux_var_attrs[var_name] = {}
                for attr_name in var_obj.ncattrs():
                    aux_var_attrs[var_name][attr_name] = getattr(var_obj, attr_name)

            return_dict['aux var attrs'] = aux_var_attrs

        return return_dict

class OCO2_and_TCCON(Observations):

    def __init__(self, *args, **kwargs):
        super(OCO2_and_TCCON, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.instruments = self.rcf.get('%s.sat.instruments'%self.tracer).split()
        self.object_dict = OrderedDict()
        for instr in self.instruments:
            self.object_dict[instr] = self.get_class_from_name(self.rcf.get('%s.obs.%s.class'%(self.tracer,instr)))(*args, **kwargs)
            self.object_dict[instr].create_sat_observation_structure()

    def __call__(self):
        n_obs = 0
        n_obs_instr = {}
        for instr in self.instruments:
            self.object_dict[instr]()
            n_obs_instr[instr] = self.object_dict[instr].SatObservation[self.tracer]['dimensions']['n_obs']
            n_obs += n_obs_instr[instr]

        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs == 0:
            return

        # How many instruments are there in this file?
        n_instr_nonzero = 0
        for instr in self.instruments:
            if n_obs_instr[instr] > 0:
                n_instr_nonzero += 1
        self.SatObservation[self.tracer]['dimensions']['instruments'] = n_instr_nonzero

        # First unify the attributes
        self.SatObservation[self.tracer]['variable_shapes'] = {}
        self.SatObservation[self.tracer]['variable_attrs'] = {}
        self.SatObservation[self.tracer]['file_attrs'] = OrderedDict()

        for instr in self.instruments:
            if n_obs_instr[instr] == 0:
                continue

            self.SatObservation[self.tracer]['variable_shapes'].update( self.object_dict[instr].SatObservation[self.tracer]['variable_shapes'] )
            self.SatObservation[self.tracer]['variable_attrs'].update( self.object_dict[instr].SatObservation[self.tracer]['variable_attrs'] )
            self.SatObservation[self.tracer]['file_attrs'].update( self.object_dict[instr].SatObservation[self.tracer]['file_attrs'] )

        # What are the variables common to all instruments?
        common_vars = list(self.SatObservation[self.tracer]['variable_shapes'].keys())
        for var_name in common_vars:
            self.SatObservation[self.tracer][var_name] = np.array([])
            for instr in self.instruments:
                if n_obs_instr[instr] == 0:
                    continue

                self.SatObservation[self.tracer][var_name] = np.concatenate((
                    self.SatObservation[self.tracer][var_name],
                    self.object_dict[instr].SatObservation[self.tracer][var_name]
                    )) if self.SatObservation[self.tracer][var_name].size \
                    else self.object_dict[instr].SatObservation[self.tracer][var_name]

        # Check whether the different instruments have unique instrument numbers
        uniq_instr_nums = np.unique(self.SatObservation[self.tracer]['instrument_nums'])
        if len(uniq_instr_nums) != len(self.SatObservation[self.tracer]['instrument_nums']):
            sys.stderr.write('Not all instruments for %s have their own unique instrument numbers\n'%self.tracer)
            for instr in self.instruments:
                sys.stderr.write("    instrument: %s, number: %i\n"%(instr, self.object_dict[instr].instrument))
            raise RuntimeError

        # Now add instrument-specific variables
        for instr in self.instruments:
            if n_obs_instr[instr] == 0:
                continue

            instr_num = self.object_dict[instr].instrument
            instr_grp = 'instrument_%02i'%instr_num

            # Check if a previous instrument has the same name
            if instr_grp in self.SatObservation[self.tracer]:
                raise RuntimeError('A previous instrument has already taken %s, tough luck!'%instr_grp)

            self.SatObservation[self.tracer][instr_grp] = self.object_dict[instr].SatObservation[self.tracer][instr_grp]
