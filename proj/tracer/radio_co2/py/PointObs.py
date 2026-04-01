#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc, os
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import numpy as np
from collections import OrderedDict

from PointObs_base import PointObs as PointObs_base
from helper_functions import my_Dataset

class PointObs(PointObs_base):
    """
    We only need to modify the 'PointCost' method of PointCost_base. Basically, for both tracers CO2_ff
    and CO2_nat, the variable 'mismatch' contains the mismatch between total CO2 modeled and measured.
    So we don't need to sum over both the tracers, just one will do.
    """
    def PointCost(self):
        J_obs = 0.0
        for month_tuple in self.months:
            track_file = self.getMismatchFileName(month_tuple)
            if os.path.exists(track_file):
                track_fid = my_Dataset(track_file, 'r')
                for region, region_data in track_fid.groups.items():
                    for tracer in ['CO2_nat', 'C_D14C']:
                        if tracer in region_data.groups:
                            tracer_data = region_data.groups[tracer]
                            J_obs += 0.5 * sum((tracer_data.variables['mismatch'][:]/tracer_data.variables['error'][:])**2)
                track_fid.close()
        return J_obs

class CO2_dep(PointObs):
    # 99% of the code between CO2_nat_dep and CO2_ff_dep are identical, so put it in a common group. Remember
    # the 'modeled mixing' is the sum of two modeled concentrations, that of CO2_nat and CO2_ff.
    def __init__(self, *args, **kwargs):
        super(CO2_dep, self).__init__(*args, **kwargs)
        # For MC inversions, perturbations should be read from CO2_nat
        #self.perturbation_tracer = 'CO2_nat'
        # We don't need self.perturbation_tracer any more, because the way the perturbations are now created,
        # CO2_nat and CO2_ff have the exact same perturbations.

    def applyPointObs(self, month_tuple=None):
        self.track_file = self.getTrackFileName(month_tuple)
        if not os.path.exists(self.track_file):
            return
        with my_Dataset(self.track_file, 'r') as track_fid:
            for region in self.region_names:
                group_data = track_fid.groups[region]
                if self.tracer in group_data.groups and len(group_data.groups[self.tracer].dimensions['samples']) > 0:
                    date_components, lat, lon, alt, mixing_ratio, obs_error, tw_length = \
                        self.getInputVars(group_data.groups[self.tracer], month_tuple)

                    mod_mixing = group_data.groups['CO2_nat'].variables['mixing_ratio'][:] + \
                        group_data.groups['CO2_ff'].variables['mixing_ratio'][:]

                    mod_error_co2nat = group_data.groups['CO2_nat'].variables['mixing_ratio_sigma'][:]
                    mod_error_co2ff  = group_data.groups['CO2_ff'].variables['mixing_ratio_sigma'][:]
                    mod_variance = mod_error_co2nat**2 + mod_error_co2ff**2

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

                    self.PointDepartures[region][self.tracer]['model_error'] = np.sqrt(mod_variance.astype(np.float64))
                    self.PointDepartures[region][self.tracer]['variable_shapes']['model_error'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['model_error_co2nat'] = mod_error_co2nat.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['model_error_co2nat'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['model_error_co2ff'] = mod_error_co2ff.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['model_error_co2ff'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['obs_error'] = obs_error.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['obs_error'] = ('samples',)

                    if self.only_obs_error:
                        total_variance = obs_error**2
                        total_error = obs_error
                    else:
                        total_variance = obs_error**2 + mod_variance
                        total_error = np.sqrt(total_variance)

                    self.PointDepartures[region][self.tracer]['error'] = total_error.astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['error'] = ('samples',)

                    # If we're doing a Monte Carlo inversion, perturb the measurements
                    if self.optim_mc:
                        perturb = self.readPerturbations(region)
                        mixing_ratio = mixing_ratio + perturb * total_error * self.mc_obs_error_scale

                        self.PointDepartures[region][self.tracer]['perturbations'] = perturb * total_error * self.mc_obs_error_scale
                        self.PointDepartures[region][self.tracer]['variable_shapes']['perturbations'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['mismatch'] = (mod_mixing - mixing_ratio).astype(np.float64)
                    self.PointDepartures[region][self.tracer]['variable_shapes']['mismatch'] = ('samples',)

                    self.PointDepartures[region][self.tracer]['forcing'] = (mod_mixing - mixing_ratio).astype(np.float64)/total_variance
                    self.PointDepartures[region][self.tracer]['variable_shapes']['forcing'] = ('samples',)

class CO2_nat_dep(CO2_dep):
    """
    This class creates departures for the tracer CO2_nat from point samples.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_nat_dep, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_nat'
        self.only_obs_error = self.rcf.get('point.%s.only.obs.error'%self.tracer, 'bool', default=False)
        self.mc_obs_error_scale = self.rcf.get('%s.mc.measurement.error.scale'%self.tracer, 'float', default=1.0)

class CO2_ff_dep(CO2_dep):
    """
    This class creates departures for the tracer CO2_ff from point samples. Remember the 'modeled mixing'
    is the sum of two modeled concentrations, that of CO2_nat and CO2_ff.
    """
    def __init__(self, *args, **kwargs):
        super(CO2_ff_dep, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_ff'
        self.only_obs_error = self.rcf.get('point.%s.only.obs.error'%self.tracer, 'bool', default=False)
        self.mc_obs_error_scale = self.rcf.get('%s.mc.measurement.error.scale'%self.tracer, 'float', default=1.0)

class CD14C_dep(PointObs):
    """
    This class creates the departures for point samples of C.D14C.
    """
    def __init__(self, *args, **kwargs):
        super(CD14C_dep, self).__init__(*args, **kwargs)
        self.tracer = 'C_D14C'
        self.only_obs_error = self.rcf.get('point.%s.only.obs.error'%self.tracer, 'bool', default=False)
        self.mc_obs_error_scale = self.rcf.get('%s.mc.measurement.error.scale'%self.tracer, 'float', default=1.0)

    def applyPointObs(self, month_tuple=None):
        self.track_file = self.getTrackFileName(month_tuple)
        if not os.path.exists(self.track_file):
            return
        track_fid = my_Dataset(self.track_file, 'r')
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

                if self.only_obs_error:
                    total_variance = obs_error.astype(np.float64)**2
                    total_error = obs_error.astype(np.float64)
                else:
                    total_variance = (obs_error**2 + mod_error**2).astype(np.float64)
                    total_error = np.sqrt(total_variance)

                self.PointDepartures[region][self.tracer]['error'] = total_error
                self.PointDepartures[region][self.tracer]['variable_shapes']['error'] = ('samples',)

                # If we're doing a Monte Carlo inversion, perturb the measurements
                if self.optim_mc:
                    perturb = self.readPerturbations(region)
                    mixing_ratio = mixing_ratio + perturb * total_error * self.mc_obs_error_scale

                    self.PointDepartures[region][self.tracer]['perturbations'] = perturb * total_error * self.mc_obs_error_scale
                    self.PointDepartures[region][self.tracer]['variable_shapes']['perturbations'] = ('samples',)

                self.PointDepartures[region][self.tracer]['mismatch'] = (mod_mixing - mixing_ratio).astype(np.float64)
                self.PointDepartures[region][self.tracer]['variable_shapes']['mismatch'] = ('samples',)

                self.PointDepartures[region][self.tracer]['forcing'] = (mod_mixing - mixing_ratio).astype(np.float64)/total_variance
                self.PointDepartures[region][self.tracer]['variable_shapes']['forcing'] = ('samples',)

                # debug
                idx = np.where(np.isnan(self.PointDepartures[region][self.tracer]['forcing']))[0]
                if len(idx) > 0:
                    print(self.tracer)
                    var_names = list(self.PointDepartures[region][self.tracer]['variable_shapes'].keys())
                    for var_name in var_names:
                        print(var_name, self.PointDepartures[region][self.tracer][var_name][idx])
                    print('mod_mixing = ', mod_mixing[idx])
                    print('mod_error = ', mod_error[idx])
                    print('mixing_ratio = ', mixing_ratio[idx])
                    print('obs_error = ', obs_error[idx])
                    print('tw_length = ', tw_length[idx])
                    print('total_variance = ', total_variance[idx])
                    print('total_error = ', total_error[idx])
                # end debug

        track_fid.close()
