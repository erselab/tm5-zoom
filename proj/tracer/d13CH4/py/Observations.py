#!/usr/bin/env python
# -*- coding: utf-8 -*-

from Observations_base import Observations
import glob, os, re, sys
from datetime import *
from numpy import *
from collections import OrderedDict

class surface_obs(Observations):
    def __init__(self, StartTime, EndTime, tracer):
	Observations.__init__(self, StartTime, EndTime)
	self.inputDir_noaa = self.rcf.get('point.noaa.ch4.data.folder')
	self.output_file = self.rcf.get('output.point.infile')
	# get all the observation files
	self.dataFiles_noaa = glob.glob(os.path.join(self.inputDir_noaa, 'ch4_*_event.txt'))
	self.eventData = {}
	self.sampling_strategy = self.rcf.get('point.noaa.ch4.sampling.strategy', 'int')
	self.tracer = tracer

    def parseFile_noaa(self, fileName):
        with open(fileName, 'r') as fid:
            lines = fid.readlines()
        # get rid of the comment lines
        comment_patt = re.compile('^#')
        lines = filter(lambda x: not comment_patt.search(x), lines)
        self.eventData[fileName] = {'idate':[], 'lat':[], 'lon':[], 'alt':[], 'mix':[], 'mix_err': [], 'evt_id': [], 'time': [], 'site_id': []}
        # Is this a static station? If yes, create a station list line
        stat_id = os.path.basename(fileName).split('_')[1].upper()
        obs_type = 'FM'
        if (stat_id, obs_type) not in self.station_name_dict.keys():
            # Could either be sampling without a fixed location, such as a cruise (POC), or an omission from the known station list
            # In either case, do not add to self.station_name_dict
            sys.stderr.write("WARNING: Station %s:%s not in %s\n"%(obs_type, stat_id, self.rcf.get('input.station.filename')))
            return
        else:
            if self.station_name_dict[(stat_id,obs_type)][0]:
                sys.stderr.write("WARNING: Station code %s:%s occurs at least twice in the input file set\n"%(obs_type,stat_id))
                evt_id = self.station_numbers[(stat_id,obs_type)]
            else:
                evt_id = self.station_name_list.index((stat_id, obs_type)) + 1
        for line in lines:
            # check for QC flag
            items = line.split()
            if items[13].startswith('...'):
                y,m,d,H,M,S = int(items[1]), int(items[2]), int(items[3]), int(items[4]), int(items[5]), int(items[6])
                sample_time = datetime(y,m,d,H,M,S)
                if self.StartDate <= sample_time <= self.EndDate:
                    lat = float(items[21])
                    lon = float(items[22])
                    alt = float(items[23])
                    mix = float(items[11])
                    mix_err = float(items[12])
                    self.eventData[fileName]['idate'].append(sample_time.timetuple()[:6])
                    self.eventData[fileName]['time'].append(sample_time)
                    self.eventData[fileName]['lat'].append(lat)
                    self.eventData[fileName]['lon'].append(lon)
                    self.eventData[fileName]['alt'].append(alt)
                    self.eventData[fileName]['mix'].append(mix)
                    self.eventData[fileName]['mix_err'].append(mix_err)
                    self.eventData[fileName]['evt_id'].append(evt_id)
                    self.eventData[fileName]['site_id'].append('%s_%s'%(obs_type, stat_id))

    def createObservations(self):
        for dataFile in self.dataFiles_noaa:
            self.parseFile_noaa(dataFile)
#        for dataFile in self.dataFiles_wmogaw:
#            self.parseFile_wmogaw(dataFile)
        # now self.eventData has all the data
        self.latitudes = []
        self.longitudes = []
        self.altitudes = []
        self.mixing_ratio = []
        self.mixing_ratio_err = []
        self.station_id = []
        self.dates = []
        self.times = []
        self.site_id = []
        for fileName, fileData in self.eventData.items():
            self.latitudes.extend(fileData['lat'])
            self.longitudes.extend(fileData['lon'])
            self.altitudes.extend(fileData['alt'])
            self.mixing_ratio.extend(fileData['mix'])
            self.mixing_ratio_err.extend(fileData['mix_err'])
            self.dates.extend(fileData['idate'])
            self.times.extend(fileData['time'])
            self.station_id.extend(fileData['evt_id'])
            self.site_id.extend(fileData['site_id'])
        sort_order = argsort(array(self.times))
        self.latitudes = array(self.latitudes, float64)[sort_order]
        self.longitudes = array(self.longitudes, float64)[sort_order]
        self.altitudes = array(self.altitudes, float64)[sort_order]
        self.mixing_ratio = array(self.mixing_ratio, float64)[sort_order]
        self.mixing_ratio_err = array(self.mixing_ratio_err, float64)[sort_order]
        self.dates = array(self.dates, int16)[sort_order]
        self.sampling_strat = self.sampling_strategy * ones(len(self.mixing_ratio), int16)
        self.station_id = array(self.station_id, int32)[sort_order]
        max_site_len = 6
        temp_site_id = zeros((len(self.site_id), max_site_len), '|S1')
        for i, site_id in enumerate(self.site_id):
            temp_site_id[i,:] = [s for s in site_id]
        self.site_id = temp_site_id[sort_order]
        self.id = int32(arange(1,len(self.mixing_ratio)+1))
        del self.eventData

    def __call__(self):
        self.createObservations()
        # maintain a dictionary of dimensions to write and variable shapes
        self.PointObservation[self.tracer]['dimensions'] = {'id': len(self.mixing_ratio), 'site_chars': self.site_id.shape[1]}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = self.id
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = self.latitudes
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = self.longitudes
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = self.altitudes
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = self.mixing_ratio
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio_error'] = self.mixing_ratio_err
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = self.dates
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = self.sampling_strat
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = self.station_id
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.PointObservation[self.tracer]['site_identifier'] = self.site_id
        self.PointObservation[self.tracer]['variable_shapes']['site_identifier'] = ('id', 'site_chars')

class ch4_obs(surface_obs):
    def __init__(self, StartTime, EndTime):
	surface_obs.__init__(self, StartTime, EndTime, 'CH4')

class c13ch4_obs(surface_obs):
    def __init__(self, StartTime, EndTime):
	surface_obs.__init__(self, StartTime, EndTime, 'C13CH4')

