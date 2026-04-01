#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

# from numpy import *
from random import choice
# from Utilities import *
from datetime import datetime, timedelta
from netCDF4 import Dataset, date2num, num2date
from collections import defaultdict, OrderedDict
import numpy as np

from Observations_base import Observations

class dummyPoint(Observations):
    """
    This class creates dummy point observations for the dummy tracer. In this class
    there are methods for creating observations in purely a single zoom region, inside
    or outside the interface region, or a combination of both.
    """
    def __init__(self, StartTime, EndTime):
        Observations.__init__(self, StartTime, EndTime)
        self.tracer = 'dummy_tr'
        # self.output_file = self.rcf.get('output.point.infile')
        self.sampling_strategy = self.rcf.get('point.dummy_tracer.sampling.strategy', 'int')
        self.conc_lower = self.rcf.get('point.dummy_tracer.lower.concentration', 'float')
        self.conc_upper = self.rcf.get('point.dummy_tracer.upper.concentration', 'float')
        self.max_conc_error = self.rcf.get('point.dummy_tracer.maximum.error', 'float')
        self.topo_database = self.rcf.get('point.dummy_tracer.topo.database')
        self.regionBands()
        self.readTopo()

    def readTopo(self):
        with Dataset(self.topo_database,'r') as fid:
            self.topo_in_meters = fid.variables['TerrainHeight'][:]
            self.topo_in_meters[self.topo_in_meters == -9999] = 0
            self.topo_in_meters = np.float32(self.topo_in_meters)
        nlats, nlons = self.topo_in_meters.shape
        self.topo_latitudes = np.linspace(-90.,90.,nlats+1)
        self.topo_longitudes = np.linspace(-180.,180.,nlons+1)

    def getSurfaceHeight(self, lat_array, lon_array):
        lat_indices = self.topo_latitudes.searchsorted(lat_array) - 1
        lon_indices = self.topo_longitudes.searchsorted(lon_array) - 1
        return self.topo_in_meters[lat_indices, lon_indices]

    def regionBands(self):
        """
        Assuming that there are at most three regions, 1 being global, 2 being 3x2 something, and 3
        being 1x1 the same thing, create bands -- upto five of them -- for the globe. The first
        (outermost) band will be the global 6x4 region not inside the 3x2 region, the second band
        will be the 3x2 region within the interface cells, i.e., sampled in the global 6x4 region,
        the third band will be the regional 3x2 area sampled as 3x2, the fourth band will be the 1x1
        region sampled within the parent 3x2, and the fifth and last band will be the 1x1 area
        sampled at the 1x1 resolution. Of course, if there are only two regions, there will be three
        bands, and if there is only one region there will be one band. We assume that the regions
        are numbered 0, 1, 2 ... in the order of increasing refinement. In particular, we will not
        code for multiple 3x2 or multiple 1x1 regions.
        """
        num_regions = len(self.zoom_regions_lon)
        self.band_dict = {}
        # The global region first
        self.band_dict[0] = {'outer_lon_w': -180.0, 'outer_lon_e': 180.0, 'outer_lat_s': -90.0, 'outer_lat_n': 90.0}
        if num_regions > 1:
            self.band_dict[0]['inner_lon_w'] = self.zoom_regions_lon[1][0]
            self.band_dict[0]['inner_lon_e'] = self.zoom_regions_lon[1][1]
            self.band_dict[0]['inner_lat_s'] = self.zoom_regions_lat[1][0]
            self.band_dict[0]['inner_lat_n'] = self.zoom_regions_lat[1][1]
        else:
            center_lon = 0.0
            center_lat = 0.0
            self.band_dict[0]['inner_lon_w'] = center_lon
            self.band_dict[0]['inner_lon_e'] = center_lon
            self.band_dict[0]['inner_lat_s'] = center_lat
            self.band_dict[0]['inner_lat_n'] = center_lat
        # Now the 3x2 region, the part inside the interface
        if num_regions > 1:
            self.band_dict[1] = {}
            self.band_dict[1]['outer_lon_w'] = self.zoom_regions_lon[1][0]
            self.band_dict[1]['outer_lon_e'] = self.zoom_regions_lon[1][1]
            self.band_dict[1]['outer_lat_s'] = self.zoom_regions_lat[1][0]
            self.band_dict[1]['outer_lat_n'] = self.zoom_regions_lat[1][1]
            dx_parent = (self.zoom_regions_lon[0][1] - self.zoom_regions_lon[0][0])/self.zoom_regions_lon[0][2]
            dy_parent = (self.zoom_regions_lat[0][1] - self.zoom_regions_lat[0][0])/self.zoom_regions_lat[0][2]
            self.band_dict[1]['inner_lon_w'] = self.zoom_regions_lon[1][0] + dx_parent
            self.band_dict[1]['inner_lon_e'] = self.zoom_regions_lon[1][1] - dx_parent
            self.band_dict[1]['inner_lat_s'] = self.zoom_regions_lat[1][0] + dy_parent
            self.band_dict[1]['inner_lat_n'] = self.zoom_regions_lat[1][1] - dy_parent
            # and the part outside the interface
            self.band_dict[2] = {}
            self.band_dict[2]['outer_lon_w'] = self.band_dict[1]['inner_lon_w']
            self.band_dict[2]['outer_lon_e'] = self.band_dict[1]['inner_lon_e']
            self.band_dict[2]['outer_lat_s'] = self.band_dict[1]['inner_lat_s']
            self.band_dict[2]['outer_lat_n'] = self.band_dict[1]['inner_lat_n']
            if num_regions > 2:
                self.band_dict[2]['inner_lon_w'] = self.zoom_regions_lon[2][0]
                self.band_dict[2]['inner_lon_e'] = self.zoom_regions_lon[2][1]
                self.band_dict[2]['inner_lat_s'] = self.zoom_regions_lat[2][0]
                self.band_dict[2]['inner_lat_n'] = self.zoom_regions_lat[2][1]
            else:
                center_lon = 0.5*(self.zoom_regions_lon[1][0] + self.zoom_regions_lon[1][1])
                center_lat = 0.5*(self.zoom_regions_lat[1][0] + self.zoom_regions_lat[1][1])
                self.band_dict[2]['inner_lon_w'] = center_lon
                self.band_dict[2]['inner_lon_e'] = center_lon
                self.band_dict[2]['inner_lat_s'] = center_lat
                self.band_dict[2]['inner_lat_n'] = center_lat
        # Now the 1x1 region, the part inside the interface
        if num_regions > 2:
            self.band_dict[3] = {}
            self.band_dict[3]['outer_lon_w'] = self.zoom_regions_lon[2][0]
            self.band_dict[3]['outer_lon_e'] = self.zoom_regions_lon[2][1]
            self.band_dict[3]['outer_lat_s'] = self.zoom_regions_lat[2][0]
            self.band_dict[3]['outer_lat_n'] = self.zoom_regions_lat[2][1]
            dx_parent = (self.zoom_regions_lon[1][1] - self.zoom_regions_lon[1][0])/self.zoom_regions_lon[1][2]
            dy_parent = (self.zoom_regions_lat[1][1] - self.zoom_regions_lat[1][0])/self.zoom_regions_lat[1][2]
            self.band_dict[3]['inner_lon_w'] = self.zoom_regions_lon[2][0] + dx_parent
            self.band_dict[3]['inner_lon_e'] = self.zoom_regions_lon[2][1] - dx_parent
            self.band_dict[3]['inner_lat_s'] = self.zoom_regions_lat[2][0] + dy_parent
            self.band_dict[3]['inner_lat_n'] = self.zoom_regions_lat[2][1] - dy_parent
            # and the part outside the interface
            self.band_dict[4] = {}
            self.band_dict[4]['outer_lon_w'] = self.band_dict[3]['inner_lon_w']
            self.band_dict[4]['outer_lon_e'] = self.band_dict[3]['inner_lon_e']
            self.band_dict[4]['outer_lat_s'] = self.band_dict[3]['inner_lat_s']
            self.band_dict[4]['outer_lat_n'] = self.band_dict[3]['inner_lat_n']
            if num_regions > 3:
                self.band_dict[4]['inner_lon_w'] = self.zoom_regions_lon[3][0]
                self.band_dict[4]['inner_lon_e'] = self.zoom_regions_lon[3][1]
                self.band_dict[4]['inner_lat_s'] = self.zoom_regions_lat[3][0]
                self.band_dict[4]['inner_lat_n'] = self.zoom_regions_lat[3][1]
            else:
                center_lon = 0.5*(self.zoom_regions_lon[2][0] + self.zoom_regions_lon[2][1])
                center_lat = 0.5*(self.zoom_regions_lat[2][0] + self.zoom_regions_lat[2][1])
                self.band_dict[4]['inner_lon_w'] = center_lon
                self.band_dict[4]['inner_lon_e'] = center_lon
                self.band_dict[4]['inner_lat_s'] = center_lat
                self.band_dict[4]['inner_lat_n'] = center_lat

    def makeLatLonInBand(self, band_idx):
        """
        Return a latitude and longitude within a given zoom region but outside its child
        regions. Optionally, place it in the interface cell or not. All this is controlled
        by passing the band index, which refers to the bands as computed by self.regionBands.
        In short, band 0 corresponds to the global 6x4 region, band 1 is the 3x2 region
        sampled with the 6x4 tracer fields, band 3 is the 3x2 region sampled with the 3x2
        tracer fields, and so on.
        """
        out_lat_s = self.band_dict[band_idx]['outer_lat_s']
        out_lat_n = self.band_dict[band_idx]['outer_lat_n']
        inn_lat_s = self.band_dict[band_idx]['inner_lat_s']
        inn_lat_n = self.band_dict[band_idx]['inner_lat_n']
        out_lon_w = self.band_dict[band_idx]['outer_lon_w']
        out_lon_e = self.band_dict[band_idx]['outer_lon_e']
        inn_lon_w = self.band_dict[band_idx]['inner_lon_w']
        inn_lon_e = self.band_dict[band_idx]['inner_lon_e']
        lat_width = out_lat_n - out_lat_s
        lon_width = out_lon_e - out_lon_w
        success = False
        while not success:
            lat = (0.00001 + np.random.random_sample()) * lat_width + out_lat_s
            lon = (0.00001 + np.random.random_sample()) * lon_width + out_lon_w
            if not (inn_lat_s <= lat <= inn_lat_n and inn_lon_w <= lon <= inn_lon_e):
                success = True
            # check if lat and lon are within bounds
            success = success and lat > -90.0 and lat < 90.0 and lon > -180.0 and lon < 180.0
        return lat, lon

    def createTimes(self, num_obs):
        """
        Create num_obs random times between self.StartDate and self.EndDate
        """
        dt = (self.EndDate - self.StartDate).total_seconds()
        random_secs = np.random.random_integers(1,dt-1,num_obs)
        time_arr = [self.StartDate + timedelta(seconds=int(r)) for r in random_secs]
        return np.array(time_arr)

    def createMix(self, num_obs):
        """
        Create random mixing ratios and errors
        """
        mix_rat = (self.conc_upper - self.conc_lower) * np.random.random_sample(num_obs) + self.conc_lower
        mix_rat_err = self.max_conc_error * np.random.random_sample(num_obs)
        return mix_rat, mix_rat_err

    def createObservations(self, num_obs, bands=None):
        if bands == None:
            bands = list(self.band_dict.keys())
        self.times = self.createTimes(num_obs)
        self.mixing_ratio, self.mixing_ratio_err = self.createMix(num_obs)
        self.latitudes = np.zeros(num_obs, np.float32)
        self.longitudes = np.zeros(num_obs, np.float32)
        for i in range(num_obs):
            band = choice(bands)
            lat, lon = self.makeLatLonInBand(band)
            self.latitudes[i] = lat
            self.longitudes[i] = lon
        # Sort according to time
        sort_order = np.argsort(self.times)
        self.times = self.times[sort_order]
        self.dates = np.array([d.timetuple()[:6] for d in self.times], np.int16)
        self.mixing_ratio = self.mixing_ratio[sort_order]
        self.mixing_ratio_err = self.mixing_ratio_err[sort_order]
        self.latitudes = self.latitudes[sort_order]
        self.longitudes = self.longitudes[sort_order]
        self.altitudes = self.getSurfaceHeight(self.latitudes, self.longitudes) + 10.0
        self.station_id = np.ones(num_obs, np.int32)
        self.sampling_strat = self.sampling_strategy * np.ones(num_obs, np.int16)
        self.id = np.int32(np.arange(1,num_obs+1))

    def __call__(self, **kwargs):
        num_obs = kwargs['num_obs'] if 'num_obs' in kwargs else 1000
        bands = kwargs['bands'] if 'bands' in kwargs else None
        self.createObservations(num_obs, bands)

        self.PointObservation[self.tracer]['dimensions'] = {'id': len(self.id)}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        if len(self.id) == 0:
            return

        self.PointObservation[self.tracer]['id'] = self.id
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = self.latitudes.astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = self.longitudes.astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = self.altitudes.astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = self.mixing_ratio.astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio'] = [('unit', 'ppb')]

        self.PointObservation[self.tracer]['mixing_ratio_error'] = self.mixing_ratio_err.astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('unit', 'ppb')]

        self.PointObservation[self.tracer]['date_components'] = self.dates
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = self.sampling_strat
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = self.station_id
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)
