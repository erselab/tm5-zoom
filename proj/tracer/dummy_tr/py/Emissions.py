#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import numpy as np
#from Utilities import *
from datetime import datetime, timedelta

from Emissions_base import Emissions
from helper_functions import my_Dataset

class dummy_Emissions(Emissions):
    """
    Class to initiate emissions of a dummy tracer. The emission will have four categories, called
    'monthly', 'weekly', 'three-daily' and 'rest'. The 'monthly' and 'rest' will not be optimized,
    the others will. This tracer will have a natural unit of ppb, with a background concentration
    of 150 ppb. The molecular mass is 14.0067, so to get a global increase of 1 ppb, we need to
    add 2.486E+9 kg tracer to the atmosphere. If we do this over one year, then we get a flux of
    78.83 kg tracer per second, globally, or about 0.00122 kg/gridbox/sec if all 360x180 gridboxes
    in a global 1x1 grid were emitting equally. The four categories are as follows:

    monthly
    =======
    Over land, there is a sink every odd month (Jan, Mar, May...) and a source every even month
    (Feb, Apr...). Over the sea, there is a source every odd month and a sink every even month.
    There is no zonal variation of the source/sink, but latitudinally, the amplitude of variation
    is highest over the tropics and decays to zero at the poles. This is achieved by a cos^2(lat)
    function. The sources and sinks are so arranged that the annual total emission is zero.

    weekly
    ======
    Over ocean, this category gives zero emission. Over land, the emission follows a sinusoid with
    a period of 73 days. Latitudinally, the highest amplitude is in the mid-latitudes, which is
    achieved by the sin^2(2*lat) function. There are no zonal variations. The annual sum of this
    category is also zero.

    three-daily
    ===========
    This is only non-zero over N temperate land, between 30N and 60N. The time variation is a
    sinusoid with a period of 5 days. There is no latitudinal variation, but there is a zonal variation
    of the amplitude with np.cos(4*lon). The annual total emission should be zero.

    rest
    ====
    This is not a separate category. It is simply the sum of monthly and weekly emissions inside the
    innermost zoom region, where only the 'three-daily' category is optimized.

    All the emissions will be calculated daily, then aggregated over whatever period is necessary.
    """
    def __init__(self, start_time, end_time, subdir_tag):
        Emissions.__init__(self, start_time, end_time, subdir_tag)
        self.tracer = 'dummy_tr'
        # Load a land sea mask
        topo_file = self.rcf.get('dummy_tr.topo_file')
        with my_Dataset(topo_file, 'r') as fid:
            topo = fid.variables['TerrainHeight'][:]
            ocean_value = fid.Ocean_value
        # the ocean pixels are ocean_value, everything else is land
        ocean_mask = np.zeros(topo.shape, np.float64)
        ocean_mask[topo == ocean_value] = 1.0
        # we finally want a global 1x1 mask, so need to coarsen, assuming that the full mask
        # is on an integer multiple of the 1x1 grid
        coar_fac_lat = ocean_mask.shape[0]//180
        coar_fac_lon = ocean_mask.shape[1]//360
        self.ocean_mask = np.zeros((180,360), np.float64)
        for j in range(180):
            for i in range(360):
                chunk = ocean_mask[coar_fac_lat*j:coar_fac_lat*(j+1), coar_fac_lon*i:coar_fac_lon*(i+1)]
                self.ocean_mask[j,i] = chunk.mean()
        self.land_mask = 1.0 - self.ocean_mask
        self.monthly_max_amplitude = self.rcf.get('dummy_tr.monthly.emis.amplitude', 'float')
        self.weekly_max_amplitude = self.rcf.get('dummy_tr.weekly.emis.amplitude', 'float')
        self.threedaily_max_amplitude = self.rcf.get('dummy_tr.3daily.emis.amplitude', 'float')

    def monthlyEmis(self, ts, te):
        """
        Return the total monthly emission between ts and te, in units of (kg tracer/gridbox/second), over
        a 1x1 grid.
        """
        accum_emis = np.zeros(self.land_mask.shape, np.float64)
        dt = te-ts
        total_seconds = dt.seconds + dt.days*86400.0
        cur_date = ts
        lats = np.pi*np.linspace(-89.5,89.5,180)/180.0
        lat_distrib = np.cos(lats)**2
        lat_distrib = np.outer(lat_distrib, np.ones(accum_emis.shape[1], np.float64))
        while cur_date < te:
            if cur_date.month in [1,3,5,7,9,11]:
                land_sign = -1.0
                ocean_sign = 1.0
            else:
                land_sign = 1.0
                ocean_sign = -1.0
            land_emis = self.monthly_max_amplitude * self.land_mask * land_sign * lat_distrib
            ocean_emis = self.monthly_max_amplitude * self.ocean_mask * ocean_sign * lat_distrib
            accum_emis = accum_emis + 86400.0 * (land_emis+ocean_emis) # the addition is in kg tracer/gridbox for this day
            cur_date += timedelta(days=1)
        accum_emis = accum_emis / total_seconds
        return accum_emis, total_seconds # in kg tracer/gridbox/second

    def weeklyEmis(self, ts, te):
        """
        Return the total weekly emission between ts and te, in units of (kg tracer/gridbox/second), over
        a 1x1 grid.
        """
        accum_emis = np.zeros(self.land_mask.shape, np.float64)
        dt = te-ts
        total_seconds = dt.seconds + dt.days*86400.0
        cur_date = ts
        lats = np.pi*np.linspace(-89.5,89.5,180)/180.0
        lat_distrib = np.sin(2*lats)**2
        lat_distrib = np.outer(lat_distrib, np.ones(accum_emis.shape[1], np.float64))
        omega = 2.0*np.pi/73.0
        while cur_date < te:
            day_of_year = cur_date.timetuple().tm_yday
            time_fac = np.sin(omega*day_of_year)
            accum_emis = accum_emis + 86400.0 * self.weekly_max_amplitude * self.land_mask * lat_distrib * time_fac
            cur_date += timedelta(days=1)
        accum_emis = accum_emis / total_seconds
        return accum_emis, total_seconds # in kg tracer/gridbox/second

    def threeDailyEmis(self, ts, te):
        """
        Return the total three-daily emission between ts and te, in units of (kg tracer/gridbox/second),
        over a 1x1 grid.
        """
        accum_emis = np.zeros(self.land_mask.shape, np.float64)
        dt = te-ts
        total_seconds = dt.seconds + dt.days*86400.0
        cur_date = ts
        lons = np.pi*np.linspace(-179.5,179.5,360)/180.0
        lon_distrib = np.cos(4*lons)
        lon_distrib = np.outer(np.ones(accum_emis.shape[0], np.float64), lon_distrib)
        omega = 2.0*np.pi/5.0
        lat_mask = np.ones_like(accum_emis)
        # set latitudes outside (30N, 60N) to have zero emissions
        lat_mask[:120,:] = 0.0
        lat_mask[150:,:] = 0.0
        while cur_date < te:
            day_of_year = cur_date.timetuple().tm_yday
            time_fac = np.sin(omega*day_of_year)
            accum_emis = accum_emis + 86400.0 * self.threedaily_max_amplitude * self.land_mask * lat_mask * lon_distrib * time_fac
            cur_date += timedelta(days=1)
        accum_emis = accum_emis / total_seconds
        return accum_emis, total_seconds # in kg tracer/gridbox/second

    def LoopThroughPeriods(self):
        self.Emission[self.tracer]['tf_bb_diurnal'] =  None

        for ireg, region in enumerate(self.zoom_regions_names):
            categories = self.Emission[region][self.tracer]['categories']
            for icat, cat in enumerate(categories):

                for time_index, time in enumerate(self.Emission[region][self.tracer][cat]['time_interval']['time_mid']):
                    time_start = self.Emission[region][self.tracer][cat]['time_interval']['time_start'][time_index]
                    time_end   = self.Emission[region][self.tracer][cat]['time_interval']['time_end'][time_index]

                    if cat == 'monthly':
                        emis_1x1, total_sec = self.monthlyEmis(time_start, time_end)
                        coarse_emis = self.CoarsenEmissionsByZoom(emis_1x1) # kg/second/gridbox
                        self.Emission[region][self.tracer][cat]['emission_data'][time_index,:,:] = coarse_emis[region]
                        print('Total Emissions', time_index, region, coarse_emis[region].sum()*total_sec*1e-9, ' Tg')
                        del coarse_emis, emis_1x1
                    elif cat == 'weekly':
                        emis_1x1, total_sec = self.weeklyEmis(time_start, time_end)
                        coarse_emis = self.CoarsenEmissionsByZoom(emis_1x1) # kg/second
                        self.Emission[region][self.tracer][cat]['emission_data'][time_index,:,:] = coarse_emis[region]
                        print('Total Emissions over simulation period', time_index, region, coarse_emis[region].sum()*total_sec*1e-9, ' Tg')
                        del coarse_emis, emis_1x1
                    elif cat == 'three-daily':
                        emis_1x1, total_sec = self.threeDailyEmis(time_start, time_end) # kg/second
                        coarse_emis = self.CoarsenEmissionsByZoom(emis_1x1)
                        self.Emission[region][self.tracer][cat]['emission_data'][time_index,:,:] = coarse_emis[region]
                        print('Total Emissions over simulation period', time_index, region, coarse_emis[region].sum()*total_sec*1e-9, ' Tg')
                        del coarse_emis, emis_1x1
                    elif cat == 'rest':
                        # This is not a separate category, it's the sum of monthly and weekly
                        emis_1x1, total_sec = self.monthlyEmis(time_start, time_end)
                        emis_1x1 += self.weeklyEmis(time_start, time_end)[0]
                        coarse_emis = self.CoarsenEmissionsByZoom(emis_1x1) # kg/second
                        self.Emission[region][self.tracer][cat]['emission_data'][time_index,:,:] = coarse_emis[region]
                        print('Total Emissions over simulation period', time_index, region, coarse_emis[region].sum()*total_sec*1e-9, ' Tg')
                        del coarse_emis, emis_1x1
                    else:
                        print("Emission category not known:", cat)
                        sys.exit(1)
