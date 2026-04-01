#!/usr/bin/env python
# -*- coding: utf-8 -*-

import re, os.path, shutil, sys, rc
from dateutil.relativedelta import relativedelta
import calendar, string, progressbar
from numpy import *
from Utilities import *
from datetime import datetime, timedelta
from netCDF4 import Dataset
from Emissions_flex import Emissions

class CH3CL_Emissions(Emissions):

    def __init__(self, StartTime, EndTime):
        Emissions.__init__(self, StartTime, EndTime)
        self.ch3cl_flat_Version = self.rcf.get('emission.ch3cl_flat.version')
        self.ch3cl_vary_Version = self.rcf.get('emission.ch3cl_vary.version')

    def LoopThroughPeriods(self):
      for region in self.zoom_regions_names:
         categories = self.Emission[region]['categories']
         for cat in categories:
            print region, cat
            for time_index, time in enumerate(self.Emission[region][cat]['time_interval']['time_mid']):
               year = time.year
               month = time.month
               day = time.day
               self.sec_day = 86400.
               self.sec_month = calendar.monthrange(year, month)[1] * self.sec_day
               self.sec_year = self.sec_day * (365 + calendar.isleap(year))
               if cat == 'flat':
                  emi = self.CoarsenEmissionsByZoom(self.Emission_flat(year, month))
                  self.Emission[region][cat]['emission_data'][time_index,:,:] = emi[region]
                  print 'total flat CH3CL emissions for month, region:', month, region, emi[region].sum()*self.sec_month*1e-9, ' Tg/month'
               elif cat == 'vary':
                  emi = self.CoarsenEmissionsByZoom(self.Emission_vary(year, month))
                  self.Emission[region][cat]['emission_data'][time_index,:,:] = emi[region]
                  print 'total vary CH3CL emissions for month, region:', month, region, emi[region].sum()*self.sec_month*1e-9, ' Tg/month'
               else:
                  print "Emission category not known:", cat
                  sys.exit(1)
               print '=====>>>>>',region, cat, year, month,time_index, \
                     sum(self.Emission[region][cat]['emission_data'][time_index,:,:])*self.sec_month*1e-9

    def Emission_flat(self, year, month):
        print 'CH3CL emissions from %s'%self.ch3cl_flat_Version, year, month
        fid = Dataset(self.ch3cl_flat_Version, 'r')
        e_ch3cl = fid.variables['emission_const'][month-1,:,:]
        fid.close()
        return e_ch3cl   #kg/box/s

    def Emission_vary(self, year, month):
        print 'CH3CL emissions from %s'%self.ch3cl_vary_Version, year, month
        fid = Dataset(self.ch3cl_vary_Version, 'r')
        e_ch3cl = fid.variables['emission_var'][month-1,:,:]
        fid.close()
        return e_ch3cl   #kg/box/s
