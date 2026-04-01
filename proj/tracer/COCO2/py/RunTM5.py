#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

#from RunTM5_base import RunTM5

import glob, os

from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta
from RunTM5_base import RunTM5 as RunTM5_base
from Observations import Observations
from PointObs import PointObs
from Satellite import ApplySatelliteObs
from helper_functions import my_Dataset

class RunTM5(RunTM5_base):
    """
    Identical to the RunTM5 class, except that point observations are broken down by day.
    """
    def SetupPointObservations(self):

        point_split_period = self.rcf.get('output.point.split.period', default='a')
        if point_split_period == 'a':
            startTime = self.StartTime
            d_time = self.EndTime - self.StartTime
        elif point_split_period == 'm':
            startTime = datetime(self.StartTime.year, self.StartTime.month, 1, 0, 0, 0)
            d_time = relativedelta(months=1)
        elif point_split_period == 'd':
            startTime = datetime(self.StartTime.year, self.StartTime.month, self.StartTime.day, 0, 0, 0)
            d_time = timedelta(days=1)
        else:
            raise ValueError("Invalid split period %s specified"%point_split_period)

        curTime = startTime
        while curTime < self.EndTime:
            StartTuple = curTime.timetuple()[:6]
            EndTuple = (curTime+d_time).timetuple()[:6]

            obs = Observations(StartTuple, EndTuple)
            obs.create_point_observation_structure()
            for tracer in obs.species:
                obsfill=obs.get_class_from_name(obs.PointObservation[tracer]['obs_class'])(StartTuple, EndTuple)
                obsfill.PointObservation=obs.PointObservation
                obsfill()
            obs.writePointFile()
            curTime = curTime + d_time

    def PointDepartures(self):

        dp = PointObs(self)
        # Modify to loop over days or months

        for month_tuple in dp.months:
            dp.create_pointdeparture_structure()
            for tracer in dp.species:
                dpfill = dp.get_class_from_name(dp.PointDepartures[tracer]['departure_class'])(self)
                dpfill.PointDepartures = dp.PointDepartures
                dpfill.applyPointObs(month_tuple)

            dp.writePointDepartureFile(month_tuple)

    def ObservationCost(self):
        J_obs_dict = {}
        if self.rcf.get('adjoint.input.satellite', 'bool'):
            satobs = ApplySatelliteObs(self)
            J_obs_dict['sat'] = satobs.SatelliteCost()
        if self.rcf.get('adjoint.input.point', 'bool'):
            pointobs = PointObs(self)
            J_obs_dict['point'] = pointobs.PointCost()
        return J_obs_dict

    def CalculateCosts(self):
        self.J_bg = self.backgroundCost()
        self.J_obs_dict = self.ObservationCost()
        self.J_obs = 0.0
        for tracer in self.species:
            for region in self.region_names:
                self.J_obs += self.J_obs_dict['sat'][region][tracer] + self.J_obs_dict['point'][region][tracer]

        self.J_tot = self.J_bg + self.J_obs
        return self.J_tot

    def StoreModelReprErrors(self):
        # store the model representation error in a file
        repr_error_file = os.path.join(self.output_dir, 'representation_errors.nc4')
        if os.path.exists(repr_error_file):
            os.remove(repr_error_file)
        fid = my_Dataset(repr_error_file, 'w')

        point_split_period = self.rcf.get('output.point.split.period', default='a')
        if point_split_period == 'a':
            point_patt = 'point_output.nc4'
        elif point_split_period == 'm':
            point_patt = 'point_output_??????.nc4'
        elif point_split_period == 'd':
            point_patt = 'point_output_????????.nc4'

        point_list = glob.glob(os.path.join(self.output_dir, 'point', point_patt))
        if self.rcf.get('adjoint.input.point', 'bool') and len(point_list) > 0:
            grp_id = fid.createGroup('point_errors')
            for point_track_file in point_list:
                track_fid = my_Dataset(point_track_file, 'r')
                grp_month = grp_id.createGroup(os.path.basename(point_track_file))
                for region, region_data in track_fid.groups.items():
                    grp_reg = grp_month.createGroup(region)
                    for tracer, tracer_data in region_data.groups.items():
                        if len(tracer_data.dimensions['samples']) > 0:
                            out_grp_tracer = grp_reg.createGroup(tracer)
                            out_grp_tracer.createDimension('samples', len(tracer_data.dimensions['samples']))
                            var = out_grp_tracer.createVariable('mixing_ratio_sigma', 'd', ('samples'))
                            var[:] = tracer_data.variables['mixing_ratio_sigma'][:]
                track_fid.close()

        sat_split_period = self.rcf.get('output.satellite.split.period', default='m')
        if sat_split_period == 'm':
            sat_patt = 'sat-track_??????.nc4'
        elif sat_split_period == 'd':
            sat_patt = 'sat-track_????????.nc4'

        sat_list = glob.glob(os.path.join(self.output_dir, 'satellite', sat_patt))
        if self.rcf.get('adjoint.input.satellite', 'bool') and len(sat_list) > 0:
            grp_id = fid.createGroup('satellite_errors')
            for dep_file in sat_list:
                fid_i = my_Dataset(dep_file, 'r')
                grp_month = grp_id.createGroup(os.path.basename(dep_file))
                for region, region_data in fid_i.groups.items():
                    grp_reg = grp_month.createGroup(region)
                    grp_reg.createDimension('n_lev', len(region_data.dimensions['n_lev']))
                    for tracer, tracer_data in region_data.groups.items():
                        grp_tra = grp_reg.createGroup(tracer)
                        grp_tra.createDimension('n_obs', len(tracer_data.dimensions['n_obs']))
                        var = grp_tra.createVariable('std_profiles', 'd', ('n_obs','n_lev'))
                        var[:] = tracer_data.variables['std_profiles'][:]
                        var = grp_tra.createVariable('sigma_model_column', 'd', ('n_obs',))
                        var[:] = tracer_data.variables['sigma_model_column'][:]
                fid_i.close()
        fid.close()

    def RestoreModelReprErrors(self):
        # restore the model representation errors from a file
        repr_error_file = os.path.join(self.output_dir, 'representation_errors.nc4')
        fid_i = my_Dataset(repr_error_file, 'r')
        if self.rcf.get('adjoint.input.point', 'bool') and 'point_errors' in fid_i.groups:
            gid_i = fid_i.groups['point_errors']
            for fileName, fileData in gid_i.groups.items(): # point_output_*.nc4
                fid_o = my_Dataset(os.path.join(self.output_dir, 'point', fileName), 'a')
                for region, region_data in fileData.groups.items():
                    for tracer, tracer_data in region_data.groups.items():
                        fid_o.groups[region].groups[tracer].variables['mixing_ratio_sigma'][:] = tracer_data.variables['mixing_ratio_sigma'][:]
                fid_o.close()
        if self.rcf.get('adjoint.input.satellite', 'bool') and 'satellite_errors' in fid_i.groups:
            gid_i = fid_i.groups['satellite_errors']
            for fileName, fileData in gid_i.groups.items():
                fid_o = my_Dataset(os.path.join(self.output_dir, 'satellite', fileName), 'a')
                for region, region_data in fileData.groups.items():
                    for tracer, tracer_data in region_data.groups.items():
                        fid_o.groups[region].groups[tracer].variables['std_profiles'][:] = tracer_data.variables['std_profiles'][:]
                fid_o.close()
        fid_i.close()
