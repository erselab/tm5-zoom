#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True
if sys.version_info <= (3,5,0):
    raise RuntimeError('This python version is too old, please use python 3.5+')

from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta

from RunTM5_base import RunTM5 as RunTM5_base
from RunTM5_base import Observations

class RunTM5(RunTM5_base):

    def __init__(self, *args, **kwargs):
        super(RunTM5, self).__init__(*args, **kwargs)

    def SetupPointObservations(self, **kwargs):

        point_split_period = self.rcf.get('output.point.split.period', default='a')
        if point_split_period == 'a':
            startTime = self.StartTime
            d_time = self.EndTime - self.StartTime
        elif point_split_period == 'y':
            startTime = datetime(self.StartTime.year, 1, 1, 0, 0, 0)
            d_time = relativedelta(years=1)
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
            print(curTime.strftime('Setting up observations for %Y-%m-%d')) # debug
            StartTuple = curTime.timetuple()[:6]
            EndTuple = (curTime+d_time).timetuple()[:6]

            obs = Observations(StartTuple, EndTuple)
            obs.create_point_observation_structure()
            # Since all C12 and C13 tracers will have the same obs, we can simply read in the obs for one tracer, then replicate them for all the other tracers
            obs_already_read = False
            for tracer in obs.species:
                obsfill=obs.get_class_from_name(obs.PointObservation[tracer]['obs_class'])(StartTuple, EndTuple)
                obsfill.PointObservation=obs.PointObservation
                if not obs_already_read:
                    obsfill(new_site_dict=(curTime==startTime), **kwargs)
                    obs_already_read = True
                    first_tracer = tracer
                else:
                    obsfill.PointObservation[tracer] = obsfill.PointObservation[first_tracer]
            obs.writePointFile()
            curTime = curTime + d_time
