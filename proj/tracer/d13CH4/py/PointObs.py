#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True
import os
from netCDF4 import Dataset, OrderedDict, date2num, num2date
from numpy import *
from ingos_tools import d13c

from PointObs_base import PointObs as PointObs_base

class PointObs(PointObs_base):
    def __init__(self, tm5Obj):
	self.StartTime = tm5Obj.StartTime
	self.EndTime   = tm5Obj.EndTime
	self.rcf = tm5Obj.rcf
	self.runid = self.rcf.get('runid')
	self.Optim_dict = tm5Obj.Optim_dict
	self.output_dir = tm5Obj.output_dir
	self.species = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
	self.ntracer = len(self.species)
	self.track_file = self.getTrackFileName()
	self.region_names = self.rcf.get('regions').split()

    def applyPointObs(self, tracer):
#	self.tracer = tracer
	if not os.path.exists(self.track_file):
	    return
	track_fid = Dataset(self.track_file, 'r')
	for region in self.region_names:
	    group_data = track_fid.groups[region]
	    if len(group_data.groups[tracer].dimensions['samples']) > 0:
		date_components, lat, lon, alt, mixing_ratio, obs_error = getInputVars(self.rcf, tracer, group_data.groups[tracer].variables['id'][:])
                mod_mixing = group_data.groups[tracer].variables['mixing_ratio'][:]
                mod_error = group_data.groups[tracer].variables['mixing_ratio_sigma'][:]
                total_error = sqrt(float64(obs_error)**2 + float64(mod_error)**2)
                self.PointDepartures[region][tracer]['dimensions'] = {'samples': len(mod_mixing)}
                self.PointDepartures[region][tracer]['variable_shapes'] = OrderedDict()
                self.PointDepartures[region][tracer]['date_components'] = int32(date_components)
                self.PointDepartures[region][tracer]['variable_shapes']['date_components'] = ('samples', 'idate')
                self.PointDepartures[region][tracer]['lat'] = float64(lat)
                self.PointDepartures[region][tracer]['variable_shapes']['lat'] = ('samples',)
                self.PointDepartures[region][tracer]['lon'] = float64(lon)
                self.PointDepartures[region][tracer]['variable_shapes']['lon'] = ('samples',)
                self.PointDepartures[region][tracer]['alt'] = float64(alt)
                self.PointDepartures[region][tracer]['variable_shapes']['alt'] = ('samples',)
                self.PointDepartures[region][tracer]['nsamples'] = group_data.groups[tracer].variables['nsamples'][:]
                self.PointDepartures[region][tracer]['variable_shapes']['nsamples'] = ('samples',)
                self.PointDepartures[region][tracer]['sampling_strategy'] = group_data.groups[tracer].variables['sampling_strategy'][:]
                self.PointDepartures[region][tracer]['variable_shapes']['sampling_strategy'] = ('samples',)
                self.PointDepartures[region][tracer]['model_error'] = float64(mod_error)
                self.PointDepartures[region][tracer]['variable_shapes']['model_error'] = ('samples',)
                self.PointDepartures[region][tracer]['obs_error'] = float64(obs_error)
                self.PointDepartures[region][tracer]['variable_shapes']['obs_error'] = ('samples',)
                self.PointDepartures[region][tracer]['error'] = total_error
                self.PointDepartures[region][tracer]['variable_shapes']['error'] = ('samples',)
                self.PointDepartures[region][tracer]['mismatch'] = float64(mod_mixing - mixing_ratio)
                self.PointDepartures[region][tracer]['variable_shapes']['mismatch'] = ('samples',)
                self.PointDepartures[region][tracer]['forcing'] = float64(mod_mixing - mixing_ratio)/total_error**2
                self.PointDepartures[region][tracer]['variable_shapes']['forcing'] = ('samples',)

        track_fid.close()

    def create_pointdeparture_structure(self):
	self.PointDepartures = dict.fromkeys(self.region_names)
	for region in self.region_names:
	    self.PointDepartures[region] = {}
	    for tracer in self.species:
		self.PointDepartures[region][tracer] = {}
	for tracer in self.species:
	    self.PointDepartures[tracer] = {}

def getInputVars(rcf, tracer, idmod):
    # needs to return the date components and observed mixing ratios from the input file
    
    ifid = Dataset(rcf.get('output.point.infile'), 'r')
    idobs = ifid.groups[tracer].variables['id'][:]
    filter = array([id in idmod for id in idobs])
    mixing_ratios = ifid.groups[tracer].variables['mixing_ratio'][:][filter]
    date_components = ifid.groups[tracer].variables['date_components'][:][filter]
    mixing_ratio_errs = ifid.groups[tracer].variables['mixing_ratio_error'][:][filter]
    lat = ifid.groups[tracer].variables['lat'][:][filter]
    lon = ifid.groups[tracer].variables['lon'][:][filter]
    alt = ifid.groups[tracer].variables['alt'][:][filter]
    if tracer == 'C13CH4':
	idobs = ifid.groups['CH4'].variables['id'][:]
	filter = array([id in idmod for id in idobs])
	mch4 = ifid.groups['CH4'].variables['mixing_ratio'][:][filter]
	mch4_err = ifid.groups['CH4'].variables['mixing_ratio_error'][:][filter]
	mixing_ratios = d13c(mixing_ratios, mch4)
	mixing_ratios_errs = d13c(mixing_ratio_errs, mch4_err)
    ifid.close()
    return date_components, lat, lon, alt, mixing_ratios, mixing_ratio_errs

