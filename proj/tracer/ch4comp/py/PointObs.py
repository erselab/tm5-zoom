#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True
from collections import OrderedDict
import numpy as np

from PointObs_base import PointObs as PointObs_base
from helper_functions import my_Dataset

class PointObs(PointObs_base):

    def __init__(self, *args):
        super(PointObs, self).__init__(*args)
        self.tracer = self.rcf.get('my.tracer.name')
        self.only_obs_error = self.rcf.get('point.%s.only.obs.error'%self.tracer, 'bool', default=False)
        self.mc_obs_error_scale = self.rcf.get('%s.mc.measurement.error.scale'%self.tracer, 'float', default=1.0)

    def applyPointObs(self, month_tuple=None):
        self.track_file = self.getTrackFileName(month_tuple)
        if not os.path.exists(self.track_file):
            return

        all_components = self.rcf.get('my.tracer').split(',')

        with my_Dataset(self.track_file, 'r') as track_fid:
            for region in self.region_names:
                group_data = track_fid.groups[region]
                if self.tracer in group_data.groups and len(group_data.groups[self.tracer].dimensions['samples']) > 0:
                    date_components, lat, lon, alt, mixing_ratio, obs_error, tw_length = \
                        self.getInputVars(group_data.groups[self.tracer], month_tuple)

                    mod_mixing = 0.0
                    mod_variance = 0.0
                    for tracer in all_components:
                        mod_mixing = mod_mixing + group_data.groups[tracer].variables['mixing_ratio'][:]
                        mod_error = group_data.groups[tracer].variables['mixing_ratio_sigma'][:]
                        mod_variance = mod_variance + mod_error**2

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

                    # self.PointDepartures[region][self.tracer]['modeled_mixing'] = mod_mixing
                    # self.PointDepartures[region][self.tracer]['variable_shapes']['modeled_mixing'] = ('samples',)

class CH4_IDS_wetl_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_wetl_dep, self).__init__(*args, **kwargs)
        self.tracer = 'wetl'

class CH4_IDS_geo_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_geo_dep, self).__init__(*args, **kwargs)
        self.tracer = 'geo'

class CH4_IDS_onat_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_onat_dep, self).__init__(*args, **kwargs)
        self.tracer = 'onat'

class CH4_IDS_oilgas_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_oilgas_dep, self).__init__(*args, **kwargs)
        self.tracer = 'oilgas'

class CH4_IDS_coal_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_coal_dep, self).__init__(*args, **kwargs)
        self.tracer = 'coal'

class CH4_IDS_waste_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_waste_dep, self).__init__(*args, **kwargs)
        self.tracer = 'waste'

class CH4_IDS_rum_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_rum_dep, self).__init__(*args, **kwargs)
        self.tracer = 'rum'

class CH4_IDS_rice_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_rice_dep, self).__init__(*args, **kwargs)
        self.tracer = 'rice'

class CH4_IDS_bburn_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_bburn_dep, self).__init__(*args, **kwargs)
        self.tracer = 'bburn'

class CH4_IDS_biof_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_biof_dep, self).__init__(*args, **kwargs)
        self.tracer = 'biof'

class CH4_IDS_bgrnd_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_IDS_bgrnd_dep, self).__init__(*args, **kwargs)
        self.tracer = 'bgrnd'
