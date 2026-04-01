#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os, rc
import numpy as np
from Utilities import *
from dateutil.relativedelta import relativedelta
from helper_functions import my_Dataset
from collections import OrderedDict

# Optional module for multiprocessing
try:
    from mpire import WorkerPool
except ImportError:
    pass

class PointObs(object):

    def __init__(self, tm5):
        super(PointObs, self).__init__()
        self.rcf = tm5.rcf
        self.StartTime = tm5.StartTime
        self.EndTime   = tm5.EndTime
        self.runid = self.rcf.get('runid')
        self.Optim_dict = tm5.Optim_dict
        self.output_dir = tm5.output_dir
        self.species = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
        self.ntracer = len(self.species)
        #self.track_file = self.getTrackFileName()
        self.region_names = self.rcf.get('regions').split()
        # Monte Carlo estimation of posterior covariance or not?
        self.optim_mc = self.rcf.get('my.optimizer.class') in ['conGrad_MC', 'm1qn3_MC']

        self.months = []
        self.split_period = self.rcf.get('output.point.split.period', default='a') # 'm' if files are split monthly, 'd' if split daily, 'a' if no split
        if self.split_period == 'y':
            d = self.StartTime.replace(month=1).replace(day=1).replace(hour=0).replace(minute=10)
            while d <= self.EndTime:
                self.months.append((d.year,))
                d += relativedelta(years=1)
        elif self.split_period == 'm':
            d = self.StartTime.replace(day=1).replace(hour=0).replace(minute=10)
            while d <= self.EndTime:
                self.months.append((d.year,d.month))
                d += relativedelta(months=1)
        elif self.split_period == 'd':
            d = self.StartTime.replace(hour=0).replace(minute=10)
            while d <= self.EndTime:
                self.months.append((d.year,d.month,d.day))
                d += timedelta(days=1)
        elif self.split_period == 'a':
            self.months.append(None)

        self.monthFileExists = dict(list(zip(self.months, np.zeros(len(self.months), bool))))
        for month in self.months:
            fname = self.getTrackFileName(month)
            if os.path.isfile(fname):
                self.monthFileExists[month] = True

    def create_pointdeparture_structure( self):
        self.PointDepartures = dict.fromkeys(self.region_names)
        for region in self.region_names:
            self.PointDepartures[region] = {}
            for tracer in self.species:
                self.PointDepartures[region][tracer] = {}
        for tracer in self.species:
            self.PointDepartures[tracer] = {}
            self.PointDepartures[tracer]['departure_class'] = self.rcf.get(tracer+'.departures.point.class')

    def get_class_from_name( self, class_name):
        _temp = __import__('PointObs', fromlist=[class_name])
        try:
            class_from_name = _temp.__dict__[class_name]
            return class_from_name
        except KeyError:
            sys.stderr.write("Class %s not defined in %s.\n"%(class_name,'PointObs'))
            sys.exit()
        except:
            sys.stderr.write("Unknown error importing %s\n"%class_name)
            sys.exit()

    def getTrackFileName(self, month_tuple=None):
        if month_tuple == None:
            fname = os.path.join(self.output_dir, 'point', 'point_output.nc4')
        elif len(month_tuple) == 1:
            fname = os.path.join(self.output_dir, 'point', 'point_output_%04i.nc4'%month_tuple)
        elif len(month_tuple) == 2:
            fname = os.path.join(self.output_dir, 'point', 'point_output_%04i%02i.nc4'%month_tuple)
        elif len(month_tuple) == 3:
            fname = os.path.join(self.output_dir, 'point', 'point_output_%04i%02i%02i.nc4'%month_tuple)
        return fname

    def getMismatchFileName(self, month_tuple):
        if month_tuple == None:
            fname = os.path.join(self.output_dir, 'point', 'point_departures.nc4')
        elif len(month_tuple) == 1:
            fname = os.path.join(self.output_dir, 'point', 'point_departures_%04i.nc4'%month_tuple)
        elif len(month_tuple) == 2:
            fname = os.path.join(self.output_dir, 'point', 'point_departures_%04i%02i.nc4'%month_tuple)
        elif len(month_tuple) == 3:
            fname = os.path.join(self.output_dir, 'point', 'point_departures_%04i%02i%02i.nc4'%month_tuple)
        return fname

    def getInputFileName(self, month_tuple):
        indir_point = self.rcf.get('output.point.input.dir')
        if month_tuple == None:
            fname = os.path.join(indir_point, 'point_input.nc4')
        elif len(month_tuple) == 1:
            fname = os.path.join(indir_point, 'point_input_%04i.nc4'%month_tuple)
        elif len(month_tuple) == 2:
            fname = os.path.join(indir_point, 'point_input_%04i%02i.nc4'%month_tuple)
        elif len(month_tuple) == 3:
            fname = os.path.join(indir_point, 'point_input_%04i%02i%02i.nc4'%month_tuple)
        return fname

    def getInputVars(self, gid, month_tuple):
        # needs to return the date components and observed mixing ratios from the input file
        sample_id = gid.variables['id'][:] - 1
        with my_Dataset(self.getInputFileName(month_tuple), 'r') as ifid:
            date_components = ifid.groups[self.tracer].variables['date_components'][:][sample_id]
            mixing_ratios = ifid.groups[self.tracer].variables['mixing_ratio'][:][sample_id]
            mixing_ratio_errs = ifid.groups[self.tracer].variables['mixing_ratio_error'][:][sample_id]
            lat = ifid.groups[self.tracer].variables['lat'][:][sample_id]
            lon = ifid.groups[self.tracer].variables['lon'][:][sample_id]
            alt = ifid.groups[self.tracer].variables['alt'][:][sample_id]
            # The variable 'time_window_length' may or may not exist
            if 'time_window_length' in ifid.groups[self.tracer].variables:
                time_window_length = ifid.groups[self.tracer].variables['time_window_length'][:][sample_id]
            else:
                time_window_length = np.zeros(len(alt), np.int32)

        # For some special purposes, it is necessary set the measured mole fractions to zero
        zero_mix = self.rcf.get('output.point.mole_frac.zero', 'bool', default=False)
        zero_mix = self.rcf.get('output.point.%s.mole_frac.zero'%self.tracer, 'bool', default=zero_mix)
        if zero_mix:
            mixing_ratios = np.zeros_like(mixing_ratios)
            print('Set observed point mole fractions for %s to zeros'%self.tracer)

        return date_components, lat, lon, alt, mixing_ratios, mixing_ratio_errs, time_window_length

    def readPerturbations(self, region):
        """
        Reads the perturbations corresponding to a particular file from the file measurement_perturbations.nc4, and return
        them as a single array. If that particular file does not have any perturbations recorded, return an array of zeros.
        """
        # what is the file name?
        file_name = os.path.basename(self.track_file)
        # where are the perturbations?
        perturb_file = os.path.join(self.output_dir, 'measurement_perturbations.nc4')
        with my_Dataset(perturb_file, 'r') as fid:
            pert = fid.groups['point_perturbations'].groups[file_name].groups[region].groups[self.tracer].variables['random_vector'][:]
        return pert

    def applyPointObs(self, month_tuple):
        mdm_obs_only = self.rcf.get('point.%s.only.obs.error'%self.tracer, 'bool', default=False)
        mc_obs_error_scale = self.rcf.get('%s.mc.measurement.error.scale'%self.tracer, 'float', default=1.0)

        self.track_file = self.getTrackFileName(month_tuple)
        if not os.path.exists(self.track_file):
            return

        with my_Dataset(self.track_file, 'r') as track_fid:
            for region in self.region_names:
                group_data = track_fid.groups[region]
                if self.tracer in group_data.groups and len(group_data.groups[self.tracer].dimensions['samples']) > 0:
                    date_components, lat, lon, alt, mixing_ratio, obs_error, tw_length = \
                        self.getInputVars(group_data.groups[self.tracer], month_tuple)

                    mod_mixing = group_data.groups[self.tracer].variables['mixing_ratio'][:]
                    mod_error = group_data.groups[self.tracer].variables['mixing_ratio_sigma'][:]

                    self.PointDepartures[region][self.tracer]['dimensions'] = {'samples': len(mod_mixing)}
                    self.PointDepartures[region][self.tracer]['variable_shapes'] = OrderedDict()

                    self.PointDepartures[region][self.tracer]['date_components'] = date_components.astype(np.int32)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['date_components'] = ('samples', 'idate')

                    self.PointDepartures[region][self.tracer]['lat'] = lat.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['lat'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['lon'] = lon.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['lon'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['alt'] = alt.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['alt'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['nsamples'] = group_data.groups[self.tracer].variables['nsamples'][:]
                    self.PointDepartures[region][self.tracer]['variable_shapes']['nsamples'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['total_weight'] = group_data.groups[self.tracer].variables['total_weight'][:]
                    self.PointDepartures[region][self.tracer]['variable_shapes']['total_weight'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['sampling_strategy'] = group_data.groups[self.tracer].variables['sampling_strategy'][:]
                    self.PointDepartures[region][self.tracer]['variable_shapes']['sampling_strategy'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['time_window_length'] = tw_length.astype(np.int32)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['time_window_length'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['model_error'] = mod_error.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['model_error'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['obs_error'] = obs_error.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['obs_error'] = ('samples',)

                    # Should the total error be only the measurement error or the total error?
                    if mdm_obs_only:
                        total_variance = obs_error.astype(np.float64)**2
                        total_error = obs_error.astype(np.float64)
                    else:
                        total_variance = obs_error.astype(np.float64)**2 + mod_error.astype(np.float64)**2
                        total_error = np.sqrt(total_variance)

                    # Should we assimilate this tracer?
                    assim_tracer = self.rcf.get('%s.point.assimilate'%self.tracer, 'bool', default=True)
                    if not assim_tracer:
                        unassim_mdm = self.rcf.get('%s.point.unassimilate.mdm'%self.tracer, 'float')
                        total_error[:] = unassim_mdm
                        total_variance = total_error**2

                    self.PointDepartures[region][self.tracer]['error'] = total_error.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['error'] = ('samples',)

                    # If we're doing a Monte Carlo inversion, perturb the measurements
                    if self.optim_mc:
                        perturb = self.readPerturbations(region)
                        mixing_ratio = mixing_ratio + perturb * total_error * mc_obs_error_scale

                        self.PointDepartures[region][self.tracer]['perturbations'] = perturb * total_error
                        self.PointDepartures[region][self.tracer]['variable_shapes']['perturbations'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['mismatch'] = (mod_mixing - mixing_ratio).astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['mismatch'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['forcing'] = (mod_mixing - mixing_ratio).astype(np.float64)/total_variance
                    self.PointDepartures[region][self.tracer]['variable_shapes']['forcing'] = ('samples',)

                    # debug
                    forcing = (mod_mixing - mixing_ratio).astype(np.float64)/total_variance
                    if np.any(np.isnan(forcing)):
                        nan_idx = np.isnan(forcing)
                        print('model mixing = ', mod_mixing[nan_idx])
                        print('obs_mixing = ', mixing_ratio[nan_idx])
                        print('total_variance = ', total_variance[nan_idx])
                        print('obs_error = ', obs_error[nan_idx])
                        print('model_error = ', mod_error[nan_idx])
                    # end debug

    def ReadCost(self, dep_file):
        J_obs = 0.0
        with my_Dataset(dep_file, 'r') as fid:
            for region, region_data in fid.groups.items():
                    for tracer, tracer_data in region_data.groups.items():
                        J_obs += 0.5 * np.sum((tracer_data.variables['mismatch'][:]/tracer_data.variables['error'][:])**2)
        return J_obs

    def PointCost(self, **kwargs):
        # are we going to use multiprocessing or not?
        if 'num_jobs' in kwargs:
            num_jobs = kwargs['num_jobs']
        else:
            num_jobs = self.rcf.get('par.workers', 'int', default=1)
        do_par = (num_jobs > 1) and ('mpire' in sys.modules)

        # list of existing departure files
        dep_files = []
        for month_tuple in self.months:
            dep_file = self.getMismatchFileName(month_tuple)
            if os.path.exists(dep_file):
                dep_files.append(dep_file)

        do_par = do_par and len(dep_files) > 10 # no sense in multiprocessing for few files

        if do_par:
            with WorkerPool(n_jobs=num_jobs) as pool:
                cost_list = pool.map(
                    self.ReadCost, dep_files, progress_bar=True, concatenate_numpy_output=False,
                    progress_bar_options={'desc': 'Reading point cost with %i processes'%(num_jobs)})
            J_obs = np.sum(cost_list)

        else:
            J_obs = 0.0
            for dep_file in dep_files:
                J_obs += self.ReadCost(dep_file)

        return J_obs

    def writePointDepartureFile(self, month_tuple=None):
        self.mismatch_file = self.getMismatchFileName(month_tuple)
        if os.path.exists(self.mismatch_file):
            os.remove(self.mismatch_file)
        checkDir(self.mismatch_file)
        # do we need to write this file?
        total_nobs = 0
        for region in self.region_names:
            for tracer in self.species:
                total_nobs += len(self.PointDepartures[region][tracer].keys()) # not really the number of observations ...
        if total_nobs == 0:
            return
        with my_Dataset(self.mismatch_file, 'w') as fid:
            fid.createDimension('tracer', self.ntracer)
            fid.createDimension('idate', 6)
            for region in self.region_names:
                # do we need to write this group?
                total_nobs = 0
                for tracer in self.species:
                    total_nobs += len(self.PointDepartures[region][tracer].keys())
                if total_nobs == 0:
                    continue # with the next region
                rgrp = fid.createGroup(region)
                for tracer in self.species:
                    if len(self.PointDepartures[region][tracer].keys()) == 0:
                        # there are no observations for this tracer in this region
                        continue # with the next tracer
                    tgrp = fid.groups[region].createGroup(tracer)
                    for dim_name, dim_len in self.PointDepartures[region][tracer]['dimensions'].items():
                        tgrp.createDimension(dim_name, dim_len)
                    for var_name, var_shape in self.PointDepartures[region][tracer]['variable_shapes'].items():
                        var_value = self.PointDepartures[region][tracer][var_name]
                        v = tgrp.createVariable(var_name, var_value.dtype, var_shape)
                        v[:] = var_value
