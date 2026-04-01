#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
For lack of a place to put, I'm putting the gory details of the datetime.strftime()
accepted formats here:

    %a - abbreviated weekday name
    %A - full weekday name
    %b - abbreviated month name
    %B - full month name
    %c - preferred date and time representation
    %C - century number (the year divided by 100, range 00 to 99)
    %d - day of the month (01 to 31)
    %D - same as %m/%d/%y
    %e - day of the month (1 to 31)
    %g - like %G, but without the century
    %G - 4-digit year corresponding to the ISO week number (see %V).
    %h - same as %b
    %H - hour, using a 24-hour clock (00 to 23)
    %I - hour, using a 12-hour clock (01 to 12)
    %j - day of the year (001 to 366)
    %m - month (01 to 12)
    %M - minute
    %n - newline character
    %p - either am or pm according to the given time value
    %r - time in a.m. and p.m. notation
    %R - time in 24 hour notation
    %S - second
    %t - tab character
    %T - current time, equal to %H:%M:%S
    %u - weekday as a number (1 to 7), Monday=1. Warning: In Sun Solaris Sunday=1
    %U - week number of the current year, starting with the first Sunday as the first day of the first week
    %V - The ISO 8601 week number of the current year (01 to 53), where week 1 is the first week that has at least 4 days in the current year, and with Monday as the first day of the week
    %W - week number of the current year, starting with the first Monday as the first day of the first week
    %w - day of the week as a decimal, Sunday=0
    %x - preferred date representation without the time
    %X - preferred time representation without the date
    %y - year without a century (range 00 to 99)
    %Y - year including the century
    %Z or %z - time zone or name or abbreviation
    %% - a literal % character

"""

import sys
sys.dont_write_bytecode = True

import calendar, itertools, rc, gzip
import re, os, shutil, urllib.request, urllib.parse, urllib.error, glob, warnings
from dateutil.relativedelta import relativedelta
import numpy as np
from datetime import datetime, timedelta, time
from netCDF4 import Dataset, date2num, num2date
from tm5_utils import interpolate_fields
from collections import defaultdict, OrderedDict
from Utilities import checkDir
from scipy import interpolate
import h5py, pickle

from Observations_base import Observations
from Observations_base import MakeSyntheticObs_point

class Synthetic_CO_point(MakeSyntheticObs_point):

    def __init__(self, *args, **kwargs):
        super(Synthetic_CO_point, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        self.readRcKeys()

class CO_Reading_Methods(Observations):
    """
    Often we need to write one-off code to read in some files. A classic example are data files provided by INPE. Every time they
    provide something, it's in a different format, the file name pattern is something else, and generally it makes no sense to
    clutter up the code and write a new class each time. Another example is ACG aircraft in situ CO. So I will collect a bunch of
    methods here to read in CO observations from a diversity of files.
    """
    def __init__(self, *args, **kwargs):
        super(CO_Reading_Methods, self).__init__(*args, **kwargs)
        # The prescription of CO errors by height, for aircraft profiles, may be generic.
        sampling_err_line = self.rcf.get('CO.aircraft.sampling.error').split(';')
        # The sampling error line has the form 'alt1,err1;alt2,err2,...;altN,errN', meaning that samples below alt1 get
        # err1, those between alt1 and alt2 get err2, etc.
        self.sampling_error_height = []
        self.sampling_error_mag = []
        for element in sampling_err_line:
            atoms = element.split(',')
            self.sampling_error_height.append(float(atoms[0]))
            self.sampling_error_mag.append(float(atoms[1]))
        self.sampling_error_height = np.array(self.sampling_error_height)
        self.sampling_error_mag = np.array(self.sampling_error_mag)

    def Error_by_height(self, alts):
        ret_arr = np.zeros(len(alts), np.float64)
        for i,a in enumerate(alts):
            alt_idx = self.sampling_error_height.searchsorted(a)
            ret_arr[i] = self.sampling_error_mag[alt_idx]
        return ret_arr

    def Parse_INPE_surface_file_20190617(self, file_name, start_time, end_time, **kwargs):
        site_type = 'FM'
        static = True

        # This file is a temporary file, and the next time Luciana gives me this file, it'll probably have a different
        # structure, in the finest tradition of text files. So instead of defining a bunch of rc keys to make this
        # routine general, I'll just hard-code the columns etc here.
        _temp = np.genfromtxt(
            file_name,
            usecols=(   1,       2,     3,      4,        5,       8,      9),
            names=['year', 'month', 'day', 'hour', 'minute',    'co', 'flag'],
            dtype=[ 'int',   'int', 'int',  'int',    'int', 'float',   'S3'],
            )

        # filter out flagged data
        idx = np.array([i for i,f in enumerate(_temp['flag']) if f.startswith('..')])
        _temp = _temp[idx]

        # filter for time interval
        utc_dates = np.array([datetime(f['year'], f['month'], f['day'], f['hour'], f['minute']) for f in _temp])
        idx = np.logical_and(utc_dates >= start_time, utc_dates < end_time)
        _temp = _temp[idx]
        utc_dates = utc_dates[idx]

        ret_dict = defaultdict(list)

        if len(_temp) == 0:
            return ret_dict

        # Look up the lat/lon/alt for this site, since they're not in the glorious text files.
        # What the heck, I'll just put the dictionary here... which is from Luciana's cut and paste email on 25th June 2019.
        inpe_site_locs = {
            'ABP': {'name': 'Arembepe, Bahia (Brazil)',             'lat': -(12.+45./60+46.79/3600), 'lon': -(38.+10./60+8.39/3600.), 'alt':  15.0},
            'SAL': {'name': 'Salinópolis, Pará (Brazil)',           'lat': -( 0.+36./60+15.03/3600), 'lon': -(47.+22./60+25.02/3600), 'alt':  10.0},
            'NAT': {'name': 'Natal, Rio Grande do Norte, (Brazil)', 'lat': -( 5.+29./60+22.05/3600), 'lon': -(35.+15./60+39.64/3600), 'alt':  87.0},
            'CAM': {'name': 'Camocim, Ceará (Brazil)',              'lat': -( 2.+51./60+47.00/3600), 'lon': -(40.+51./60+36.70/3600), 'alt':  21.5},
            'ITA': {'name': 'Itarema, Ceará (Brazil)',              'lat': -( 2.+55./60+57.11/3600), 'lon': -(39.+50./60+38.49/3600), 'alt': 115.0},
            }

        # Figure out the site ID. Since sites such as ABP and NAT have both INPE and CCGG measurements, we will call the INPE
        # sites "NAT.INPE", "ITA.INPE", etc.
        site_3let = os.path.basename(file_name).split('.')[0].upper()
        site_code = '%s.INPE'%site_3let
        site_type = 'FM'
        if (site_type, site_code) in self.site_code_dict.keys():
            site_id = self.site_code_dict[(site_type, site_code)]['site_id']
        else:
            if len(self.site_id_dict.keys()) > 0:
                previous_max_id = max(self.site_id_dict.keys())
            else:
                previous_max_id = 0
            site_id = previous_max_id + 1

            self.site_id_dict[site_id] = {
                'name': inpe_site_locs[site_3let]['name'],
                'type': site_type,
                'code': site_code,
                'lat': inpe_site_locs[site_3let]['lat'],
                'lon': inpe_site_locs[site_3let]['lon'],
                'alt': inpe_site_locs[site_3let]['alt'],
                'nobs': 0,
                'static': True,
                }
            self.site_code_dict = self.Site_code_to_ID(self.site_id_dict)
            print('Added %s/%s as site %i'%(site_type, site_code, site_id))

        for i,f in enumerate(_temp):
            ret_dict['date'].append(utc_dates[i])
            ret_dict['lat'].append( inpe_site_locs[site_3let]['lat'] )
            ret_dict['lon'].append( inpe_site_locs[site_3let]['lon'] )
            ret_dict['alt'].append( inpe_site_locs[site_3let]['alt'] )
            ret_dict['mixing_ratio'].append(f['co'])
            ret_dict['station_id'].append(site_id)
            self.site_id_dict[site_id]['nobs'] += 1

        return ret_dict

    def Parse_ATTO_file_20171128(self, file_name, start_time, end_time, **kwargs):
        site_type = 'TM'
        static = True
        assim = self.rcf.get('CO.assim.ATTO', 'bool', default=False)

        with open(file_name, 'r') as fid:
            all_lines = fid.readlines()
        header_lines = int(all_lines[0].split()[0])
        all_lines = all_lines[header_lines:]

        # This file is a temporary file, and the next time Jost gives me this file, it'll probably have a different structure,
        # in the finest tradition of text files. So instead of defining a bunch of rc keys to make this routine general, I'll
        # just hard-code the columns etc here.
        lat = -2.1459
        lon = -59.0056
        elev = 130.0
        intake_ht = 79.0
        alt = elev+intake_ht
        date_orig = datetime(2012,1,1)
        dt_middle = timedelta(minutes=15) # time stamps in file are the beginnings of 30 minute intervals, so add 15 minutes to get the center
        utc_to_lst = timedelta(hours=lon/15.0)

        # Get a site ID
        site_code = 'ATT.MPI'
        if (site_type, site_code) in self.site_code_dict.keys():
            site_id = self.site_code_dict[(site_type, site_code)]['site_id']
        else:
            if len(self.site_id_dict.keys()) > 0:
                previous_max_id = max(self.site_id_dict.keys())
            else:
                previous_max_id = 0
            site_id = previous_max_id + 1

            self.site_id_dict[site_id] = {
                'type': site_type,
                'code': site_code,
                'nobs': 0,
                'name': 'Amazon Tall Tower Observatory (ATTO), Amazonas (Brazil)',
                'static': static,
                'lat': lat,
                'lon': lon,
                'alt': alt,
                }
            self.site_code_dict = self.Site_code_to_ID(self.site_id_dict)
            print('Added %s/%s as site %i'%(site_type, site_code, site_id))

        ret_dict = defaultdict(list)

        for line in all_lines:
            atoms = line.split()
            utc = date_orig + timedelta(seconds=int(atoms[0]))
            if utc < start_time or utc >= end_time:
                continue
            co = float(atoms[1]) # ppb

            if assim:
                local_time = utc + utc_to_lst
                if local_time.hour in [12,13,14,15,16]:
                    mdm = self.rcf.get('CO.point.sampling.error', 'float')
                else:
                    mdm = self.unassim_mdm
            else:
                mdm = self.unassim_mdm

            ret_dict['date'].append(utc)
            ret_dict['lat'].append(lat)
            ret_dict['lon'].append(lon)
            ret_dict['alt'].append(alt)
            ret_dict['mixing_ratio'].append(co)
            ret_dict['mixing_ratio_error'].append(mdm)
            ret_dict['station_id'].append(site_id)

            self.site_id_dict[site_id]['nobs'] += 1

        return ret_dict

    def Parse_CCGG_file(self, file_name, start_time, end_time, **kwargs):
        site_type = kwargs['site_type'] if 'site_type' in kwargs else 'FM'
        static = kwargs['static'] if 'static' in kwargs else True
        # File has structure
        # ABP 2006 10 27 15 50 00 G       co     CCGG    90.4200 ... -12.7600  -38.1600     6.00
        # ABP 2006 11 03 16 24 00 G       co     CCGG    85.9400 ... -12.7600  -38.1600     6.00
        # ...
        _temp = np.genfromtxt(
            file_name,
            usecols=(0,1,2,3,4,5,6,10,11,12,13,14),
            dtype=['S3', 'int', 'int', 'int', 'int', 'int', 'int', 'float', 'S3', 'float', 'float', 'float'],
            names=['site_code', 'year', 'month', 'day', 'hour', 'minute', 'second', 'co', 'flag', 'lat', 'lon', 'alt'],
            )

        # filter out flagged data
        idx = np.array([i for i,f in enumerate(_temp['flag']) if f.startswith('..')])
        _temp = _temp[idx]

        # filter out wrong lat/lon (stupid GPS)
        idx = np.logical_and(np.abs(_temp['lat'] <= 90.0), np.abs(_temp['lon'] <= 180.0))
        _temp = _temp[idx]

        # filter for time interval
        utc_dates = np.array([datetime(f['year'], f['month'], f['day'], f['hour'], f['minute'], f['second']) for f in _temp])
        idx = np.logical_and(utc_dates >= start_time, utc_dates < end_time)
        _temp = _temp[idx]
        utc_dates = utc_dates[idx]

        ret_dict = defaultdict(list)

        for i,f in enumerate(_temp):
            ret_dict['date'].append(utc_dates[i])
            ret_dict['lat'].append(f['lat'])
            ret_dict['lon'].append(f['lon'])
            ret_dict['alt'].append(f['alt'])
            ret_dict['mixing_ratio'].append(f['co'])

            # figure out the site ID
            site_3let = f['site_code']
            site_code = '%s.NOAA'%site_3let
            if (site_type, site_code) in self.site_code_dict.keys():
                site_id = self.site_code_dict[(site_type, site_code)]['site_id']
            else:
                if len(self.site_id_dict.keys()) > 0:
                    previous_max_id = max(self.site_id_dict.keys())
                else:
                    previous_max_id = 0
                site_id = previous_max_id + 1

                self.site_id_dict[site_id] = {
                    'type': site_type,
                    'code': site_code,
                    'nobs': 0,
                    'static': static,
                    }
                if static:
                    self.site_id_dict[site_id]['lat'] = f['lat']
                    self.site_id_dict[site_id]['lon'] = f['lon']
                    self.site_id_dict[site_id]['alt'] = f['alt']
                self.site_code_dict = self.Site_code_to_ID(self.site_id_dict)
                print('Added %s/%s as site %i'%(site_type, site_code, site_id))

            ret_dict['station_id'].append(site_id)
            self.site_id_dict[site_id]['nobs'] += 1

        return ret_dict

    def Parse_INPE_aircraft_file_20190617(self, file_name, start_time, end_time):
        # File has structure
        # SAN 2010 01 07 15 26 215-01 A  99.99 ... P1 2010  1 20  9  1 -2.84 -54.94 4267.20 3148 2010-01-07
        # SAN 2010 01 07 15 34 215-02 A  86.72 ... P1 2010  1 20  9  1 -2.83 -54.99 3962.40 3149 2010-01-07
        # SAN 2010 01 07 15 40 215-03 A 106.64 ... P1 2010  1 20  9  1 -2.83 -55.00 3657.60 3150 2010-01-07
        # Or, for SAH, it has a few extra columns (god knows what they are)
        # SAH 2013 01 19 16 19 220-01 A  92.61 ... P1 2013 02 06 17 36 -0.76 -47.84 6705.60 6946 -999.9 -9999.9 -999.9
        _temp = np.genfromtxt(
            file_name,
            skip_header=1, # do not read in the header line Lucas has so helpfully added
            usecols=(   1,       2,     3,      4,        5,       8,      9,      16,      17,      18),
            dtype=[ 'int',   'int', 'int',  'int',    'int', 'float',   'S3', 'float', 'float', 'float'],
            names=['year', 'month', 'day', 'hour', 'minute',    'co', 'flag',   'lat',   'lon',   'alt'],
            )

        # filter out flagged data
        idx = np.array([i for i,f in enumerate(_temp['flag']) if f.startswith('..')])
        _temp = _temp[idx]

        # Do we need to filter for lat/lon? At this point, just print the max and min values to see how different they are from the averages
        # print('In file %s'%os.path.basename(file_name))
        # print('Latitude avg %8.2f'%_temp['lat'].mean())
        # print('Latitude max %8.2f'%_temp['lat'].max())
        # print('Latitude min %8.2f'%_temp['lat'].min())
        # print('Longitude avg %8.2f'%_temp['lon'].mean())
        # print('Longitude max %8.2f'%_temp['lon'].max())
        # print('Longitude min %8.2f'%_temp['lon'].min())
        # print

        # filter for time interval
        utc_dates = np.array([datetime(f['year'], f['month'], f['day'], f['hour'], f['minute']) for f in _temp])
        idx = np.logical_and(utc_dates >= start_time, utc_dates < end_time)
        _temp = _temp[idx]
        utc_dates = utc_dates[idx]

        ret_dict = defaultdict(list)

        if len(_temp) == 0:
            return ret_dict

        # figure out the site ID
        site_3let = os.path.basename(file_name).split('_')[0].upper() # file names are, e.g., san_co.txt
        site_code = '%s.INPE'%site_3let
        site_type = 'AR'
        if (site_type, site_code) in self.site_code_dict.keys():
            site_id = self.site_code_dict[(site_type, site_code)]['site_id']
        else:
            if len(self.site_id_dict.keys()) > 0:
                previous_max_id = max(self.site_id_dict.keys())
            else:
                previous_max_id = 0
            site_id = previous_max_id + 1

            self.site_id_dict[site_id] = {
                'type': site_type,
                'code': site_code,
                'lat': np.percentile(_temp['lat'], 50.0),
                'lon': np.percentile(_temp['lon'], 50.0),
                'nobs': 0,
                'static': False,
                }
            self.site_code_dict = self.Site_code_to_ID(self.site_id_dict)
            print('Added %s/%s as site %i'%(site_type, site_code, site_id))

        for i,f in enumerate(_temp):
            ret_dict['date'].append(utc_dates[i])
            ret_dict['lat'].append(f['lat'])
            ret_dict['lon'].append(f['lon'])
            ret_dict['alt'].append(f['alt'])
            ret_dict['mixing_ratio'].append(f['co'])
            ret_dict['station_id'].append(site_id)
            self.site_id_dict[site_id]['nobs'] += 1

        return ret_dict

class CCGG_Aircraft_Insitu_CO(Observations):
    """
    This class parses in situ CO observations from CCGG aircrafts. So far, the only one I have is ACG, but
    soon there might be more in situ instruments on board aircrafts.
    """
    def __init__(self, *args, **kwargs):
        super(CCGG_Aircraft_Insitu_CO, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        self.input_dir = self.rcf.get('ccgg.aircraft.co.data.folder')
        self.site_list = self.rcf.get('ccgg.aircraft.co.sites').split()
        sampling_err_line = self.rcf.get('ccgg.aircraft.co.sampling.error').split(';')
        self.sampling_error_height = []
        self.sampling_error_mag = []
        for element in sampling_err_line:
            atoms = element.split(',')
            self.sampling_error_height.append(float(atoms[0]))
            self.sampling_error_mag.append(float(atoms[1]))
        self.sampling_error_height = np.array(self.sampling_error_height)
        self.sampling_error_mag = np.array(self.sampling_error_mag)
        # Should we assimilate the aircraft data?
        self.assimilate = self.rcf.get('CCGG.insitu.aircraft.assimilate', 'bool', default=False)
        # create a dictionary mapping sites to site IDs
        self.air_site_ids = {}
        offset = self.rcf.get('ccgg.aircraft.co.site_id.offset', 'int')
        for site in self.site_list:
            self.air_site_ids[site] = offset
            offset = offset - 1
        if not self.assimilate:
            self.unassim_mdm = self.rcf.get('CO.point.unassimilate.mdm', 'float')

    def parseFile(self, file_name):
        # parse a file such as summary_05252010_avg.dat
        # what is the year?
        year = int(os.path.basename(file_name).split('_')[1][-4:])
        with open(file_name, 'r') as fid:
            header_line = fid.readline()
            all_lines = fid.readlines()
        # get the columns corresponding to CO and pressure
        header = header_line.split()
        spec_col = header.index('CO(ppb)')
        pres_col = header.index('AmbientPress(mb)')
        lat_col  = header.index('lat')
        lon_col  = header.index('lon')
        alt_col  = header.index('alt(m)')
        jd_col   = header.index('JulianDate')
        # filter out the nan's
        all_lines = [l for l in all_lines if l.split()[spec_col].upper() != 'NAN']
        # and filter out negative concentrations
        all_lines = [l for l in all_lines if float(l.split()[spec_col]) > 0.0]
        # stupid GPS does not work sometimes, so filter those out as well
        all_lines = [l for l in all_lines if abs(float(l.split()[lat_col])) <= 90.0]
        all_lines = [l for l in all_lines if abs(float(l.split()[lon_col])) <= 180.0]
        all_lines = [l for l in all_lines if float(l.split()[alt_col]) > 0.0]
        # what are the sampling times?
        date_times = [datetime(year, 1, 1, 0, 0, 0) + timedelta(days=float(l.split()[jd_col])) for l in all_lines]
        # only consider soundings within our simulation window
        idx = np.array([i for i,d in enumerate(date_times) if self.StartDate <= d < self.EndDate])
        all_lines = [all_lines[i] for i in idx]
        ret_dict = defaultdict(list)

        if len(idx) > 0:
            for l in all_lines:
                atoms = l.split()
                ret_dict['date'].append(datetime(year,1,1,0) + timedelta(days=float(atoms[jd_col])))
                ret_dict['lat'].append(float(atoms[lat_col]))
                ret_dict['lon'].append(float(atoms[lon_col]))
                alt = float(atoms[alt_col]) # we will reuse it, hence make a variable called 'alt'
                ret_dict['alt'].append(alt)
                ret_dict['pres'].append(100.0 * float(atoms[pres_col]))
                ret_dict['co'].append(float(atoms[spec_col]))
                if self.assimilate:
                    alt_idx = self.sampling_error_height.searchsorted(alt)
                    ret_dict['co_error'].append(self.sampling_error_mag[alt_idx])
                else:
                    ret_dict['co_error'].append(self.unassim_mdm)

        return ret_dict

    def createObservations(self, year):
        # What are the files for this year?
        ret_dict = defaultdict(list)
        for site in self.site_list:
            site_id = self.air_site_ids[site]
            n_obs = 0
            # What are the files for this year?
            input_dir = os.path.join(self.input_dir, site, '%04i_flightdata'%year)
            all_files = glob.glob(os.path.join(input_dir, 'summary_????????_avg.dat'))
            for file_name in all_files:
                data_dict = self.parseFile(file_name)
                for k, v in data_dict.items():
                    ret_dict[k].extend(v)
                n_obs += len(data_dict['co'])
            ret_dict['site_id'].extend([site_id] * n_obs)
        return ret_dict

    def createAllObs(self):
        # what are the years?
        all_years = []
        cur_date = self.StartDate
        while cur_date < self.EndDate:
            if cur_date.year not in all_years:
                all_years.append(cur_date.year)
            cur_date += timedelta(days=1)
        ret_dict = defaultdict(list)
        for year in all_years:
            data_dict = self.createObservations(year)
            for k, v in data_dict.items():
                ret_dict[k].extend(v)
        return ret_dict

class Gatti_CO(Observations):
    """
    This class parses CO observations from Luciana Gatti's Brazilian profiles. The file naming, format, etc. are different every
    time I get some data from her, so this class will have to change frequently. However, this time Lucas Dominguez has given me
    a text format I like more than before. Of course, Lucas has given me aircraft profiles in one format, and Luciana has given
    me surface sites in a different format. So we will have to write *two* readers. Let it be known that I'm doing this in June 2019.
    If the INPE folks change the format tomorrow, I'll rewrite the classes the day after :-/ Why do the observational people like
    text files so much??
    """
    def __init__(self, *args, **kwargs):
        super(Gatti_CO, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        self.inputDir = self.rcf.get('gatti.co.data.folder')
        self.site_list = self.rcf.get('gatti.co.profile.sites').split()
        self.samp_strat = self.rcf.get('gatti.co.sampling.strategy', 'int')
        # Should we assimilate Gatti's CO data?
        self.assimilate = self.rcf.get('gatti.co.assimilate', 'bool', default=True)
        # create a dictionary mapping sites to site IDs
        self.gatti_site_ids = {}
        offset = self.rcf.get('gatti.co.site_id.offset', 'int')
        for site in self.site_list:
            self.gatti_site_ids[site] = offset
            offset = offset - 1
        if not self.assimilate:
            self.unassim_mdm = self.rcf.get('CO.point.unassimilate.mdm', 'float')

    def parseFile(self, file_name):
        # Parse a file such as 'san.mrg'
        spec_col = 19 # This is for CO, for CO2 or any other species, this needs to be changed
        with open(file_name, 'r') as fid:
            all_lines = fid.readlines()
        # Filter by quality flag
        all_lines = [l for l in all_lines if l.split()[spec_col+1].startswith('..')]
        # Get the dates
        date_times = [datetime.strptime(''.join(l.split()[1:6]), '%Y%m%d%H%M') for l in all_lines]
        # Get the indices corresponding to samples within the right time window
        idx = np.array([i for i,d in enumerate(date_times) if self.StartDate <= d < self.EndDate])
        ret_dict = {}
        if len(idx) > 0:
            ret_dict['date'] = np.array(date_times)[idx]
            # The coordinates
            ret_dict['lat'] = np.array([float(l.split()[8]) for l in all_lines])[idx]
            ret_dict['lon'] = np.array([float(l.split()[9]) for l in all_lines])[idx]
            ret_dict['alt'] = np.array([float(l.split()[10]) for l in all_lines])[idx]
            # Now the concentrations
            ret_dict['co'] = np.array([float(l.split()[spec_col]) for l in all_lines])[idx]
            # Construct the MDM
            if self.assimilate:
                ret_dict['co_error'] = np.zeros_like(ret_dict['co'])
                for i, a in enumerate(ret_dict['alt']):
                    alt_idx = self.sampling_error_height.searchsorted(a)
                    ret_dict['co_error'][i] = self.sampling_error_mag[alt_idx]
            else:
                ret_dict['co_error'] = self.unassim_mdm * np.ones_like(ret_dict['co'])
            # Also the event ID
            ret_dict['event_id'] = np.array([int(l.split()[14]) for l in all_lines])[idx]
        return ret_dict

    def createObservations(self):
        # The site ID has to be -100, for the first site, -101 for the second site, etc.
        write_dict = defaultdict(list)
        for site_code in self.site_list:
            file_name = os.path.join(self.inputDir, '%s.mrg'%site_code)
            data_dict = self.parseFile(file_name)
            for k,v in data_dict.items():
                write_dict[k].extend(v)
            if 'co' in data_dict:
                n_obs = len(data_dict['co'])
            else:
                n_obs = 0
            site_id = self.gatti_site_ids[site_code] * np.ones(n_obs, np.int32)
            write_dict['site_id'].extend(list(site_id))

        # Now check if there are duplicate event IDs
        write_dict['event_id'] = np.array(write_dict['event_id'])
        u, i = np.unique(write_dict['event_id'], return_inverse=True)
        duplicates = u[np.bincount(i) > 1]
        if len(duplicates) > 0:
            sys.stderr.write("The following event IDs were found multiple times\n")
            for d in duplicates:
                sys.stderr.write("%i : %i times\n"%(d, count_nonzero(write_dict['event_id'] == d)))
            raise

        # Delete the event ID
        del write_dict['event_id']

        return write_dict

class CARVE_Aircraft_CO(Observations):
    # This class parses observations from the CARVE portal
    def __init__(self, *args, **kwargs):
        super(CARVE_Aircraft_CO, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        self.input_dir = self.rcf.get('CO.CARVE.portal.aircraft.folder')
        self.file_pattern = os.path.join(self.input_dir, self.rcf.get('CO.CARVE.portal.aircraft.file_pattern'))
        self.labs = ['NOAA', 'Harvard']
        self.lab_abbrs = {'N': 'NOAA', 'H': 'Harvard'}
        self.site_id = {}
        for lab in self.labs:
            self.site_id[lab] = self.rcf.get('CO.CARVE.portal.aircraft.site_id.%s'%lab, 'int')

        carve_assim = self.rcf.get('CO.CARVE.portal.aircraft.assimilate', 'bool', default=True)
        if carve_assim:
            self.aircraft_error = self.rcf.get('CO.CARVE.portal.aircraft.error', 'float')
        else:
            self.aircraft_error = self.rcf.get('CO.point.unassimilate.mdm', 'float')

        self.sampling_strategy = self.rcf.get('CO.CARVE.portal.aircraft.sampling.strategy', 'int')

        # make a list of files by date and lab
        self.files_dict = {}
        all_files = glob.glob(self.file_pattern)
        for file_name in all_files:
            base_name = os.path.basename(file_name)
            date_time = datetime.strptime(base_name.split('_')[5], '%Y%m%d')
            if not date_time in self.files_dict:
                self.files_dict[date_time] = defaultdict(list)

            lab_abbr = base_name.split('_')[3]
            lab = self.lab_abbrs[lab_abbr]
            self.files_dict[date_time][lab].append(file_name)

    def readData(self, date_time):
        ret_dict = defaultdict(list)

        if not date_time in self.files_dict:
            return ret_dict

        for lab, lab_files in self.files_dict[date_time].items():
            for lab_file in lab_files:
                with Dataset(lab_file, 'r') as fid:
                    # For getting the valid measurements, we need both co_qc == 0 and co.mask == False
                    valid_idx = (fid.groups['science_measurement'].variables['co_qc'][:] == 0)
                    co_all = fid.groups['science_measurement'].variables['co'][:]
                    if isinstance(co_all, np.ma.masked_array):
                        valid_idx = np.logical_and(valid_idx, -co_all.mask)

                    all_times = [datetime(1980,1,6) + timedelta(seconds=t) for t in fid.groups['geolocation'].variables['time'][:][valid_idx]]
                    ret_dict['times'].extend(all_times)

                    site_id = self.site_id[lab] * np.ones(len(all_times), np.int32)
                    ret_dict['site_id'].extend(site_id)

                    co = fid.groups['science_measurement'].variables['co'][:][valid_idx]
                    if isinstance(co, np.ma.masked_array):
                        co = co.data

                    if np.any(np.isnan(co)) or np.any(co < -100.0):
                        raise ValueError('Check co in %s'%lab_file)

                    lat = fid.groups['geolocation'].variables['center_lat'][:][valid_idx]
                    lon = fid.groups['geolocation'].variables['center_lon'][:][valid_idx]
                    alt = fid.groups['geolocation'].variables['height'][:][valid_idx]

                    if isinstance(lat, np.ma.masked_array):
                        if np.any(lat.mask):
                            raise ValueError('Check center_lat in %s'%lab_file)
                        else:
                            lat = lat.data

                    if isinstance(lon, np.ma.masked_array):
                        if np.any(lon.mask):
                            raise ValueError('Check center_lon in %s'%lab_file)
                        else:
                            lon = lon.data

                    if isinstance(alt, np.ma.masked_array):
                        if np.any(alt.mask):
                            print('%i elements of height are masked, which were not in the %i elements masked by co_qc and co.mask'%(alt.mask.sum(), (-valid_idx).sum()))
                            raise ValueError('Check height in %s'%lab_file)
                        else:
                            alt = alt.data

                    ret_dict['co'].extend(co)
                    ret_dict['lat'].extend(lat)
                    ret_dict['lon'].extend(lon)
                    ret_dict['alt'].extend(alt)

                    co_error = self.aircraft_error * np.ones(len(all_times), np.float64)
                    ret_dict['co_error'].extend(co_error)

        return ret_dict

    def createObservations(self):
        ret_dict = defaultdict(list)
        cur_date = self.StartDate
        while cur_date < self.EndDate:
            data_dict = self.readData(cur_date)
            for k,v in data_dict.items():
                ret_dict[k].extend(v)
            cur_date += timedelta(days=1)

        sort_order = np.argsort(ret_dict['times'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        n_obs = len(ret_dict['co'])
        ret_dict['id'] = np.arange(1, n_obs+1, dtype=np.int32)

        ret_dict['times'] = np.array([d.timetuple()[:6] for d in ret_dict['times']], np.int16)

        ret_dict['sampling_strategy'] = self.sampling_strategy * np.ones(n_obs, np.int16)

        print('%i observations between %s and %s'%(n_obs, self.StartDate.strftime('%Y-%m-%d'), self.EndDate.strftime('%Y-%m-%d')))

        return ret_dict

    def __call__(self):
        write_dict = self.createObservations()
        n_obs = len(write_dict['co'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = write_dict['id']
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = write_dict['lat']
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = write_dict['lon']
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt']
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['co']
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['co_error']
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = write_dict['times']
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = write_dict['sampling_strategy']
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = write_dict['site_id']
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)
        station_id_comment = []
        for lab, lab_code in self.site_id.items():
            station_id_comment += ['%i : %s'%(lab_code, lab)]
        station_id_comment = ', '.join(station_id_comment)
        self.PointObservation[self.tracer]['variable_attrs']['station_id'] = \
            [('comment', station_id_comment)]

class Flask_and_Aircraft_CO(CO_Reading_Methods):
    """
    This class parses CO observations from the GMD/CCGG database, and any additional CO such as INPE, NIES, etc.
    """
    def __init__(self, *args, **kwargs):
        super(Flask_and_Aircraft_CO, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        # Should we assimilate CO data?
        self.assimilate = self.rcf.get('CO.point.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CO.point.unassimilate.mdm', 'float')
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

    def createObservations(self, **kwargs):
        new_site_dict = kwargs['new_site_dict'] if 'new_site_dict' in kwargs else True
        if new_site_dict:
            self.site_id_dict = {}
        else:
            self.site_id_dict = self.readSiteIDFile(self.site_id_save_file) # keys are 1, 2, 3, ...
        self.site_code_dict = self.Site_code_to_ID(self.site_id_dict) # keys are ('FM', 'MHD'), ('AR', 'PFA'), ...

        ret_dict = defaultdict(list)

        # First, the CCG surface file
        surface_file = os.path.join(self.rcf.get('ccgg.co.data.folder'), self.rcf.get('ccgg.co.flask.filename'))
        data = self.Parse_CCGG_file(surface_file, self.StartTime, self.EndTime, site_type='FM', static=True)
        for k,v in data.items():
            ret_dict[k].extend(v)
        assim = self.rcf.get('CO.assim.ccg_surface', 'bool', default=True)
        mdm = self.rcf.get('CO.point.sampling.error', 'float') if assim else self.unassim_mdm
        mdm = mdm * np.ones(len(data['mixing_ratio']), np.float64)
        ret_dict['mixing_ratio_error'].extend(mdm)

        # Now the CCGG aircraft file
        aircraft_file = os.path.join(self.rcf.get('ccgg.co.data.folder'), self.rcf.get('ccgg.co.aircraft.filename'))
        data = self.Parse_CCGG_file(aircraft_file, self.StartTime, self.EndTime, site_type='AR', static=False)
        for k,v in data.items():
            ret_dict[k].extend(v)
        assim = self.rcf.get('CO.assim.ccg_aircraft', 'bool', default=False)
        if assim:
            mdm = self.Error_by_height(data['alt'])
        else:
            mdm = self.unassim_mdm * np.ones(len(data['mixing_ratio']), np.float64)
        ret_dict['mixing_ratio_error'].extend(mdm)

        # Brazilian aircraft data
        gatti_sites = self.rcf.get('gatti.co.profile.sites').split()
        assim = self.rcf.get('CO.assim.gatti.aircraft', 'bool', default=False)
        for site in gatti_sites:
            file_name = os.path.join(self.rcf.get('gatti.co.data.folder'), '%s_co.txt'%site.lower())
            data = self.Parse_INPE_aircraft_file_20190617(file_name, self.StartTime, self.EndTime)
            for k,v in data.items():
                ret_dict[k].extend(v)
            if assim:
                mdm = self.Error_by_height(data['alt'])
            else:
                mdm = self.unassim_mdm * np.ones(len(data['mixing_ratio']), np.float64)
            ret_dict['mixing_ratio_error'].extend(mdm)

        # Brazilian surface data
        gatti_sites = self.rcf.get('gatti.co.surface.sites').split()
        assim = self.rcf.get('CO.assim.gatti.surface', 'bool', default=False)
        for site in gatti_sites:
            file_name = os.path.join(self.rcf.get('gatti.co.data.folder'), '%s.co'%site.lower())
            data = self.Parse_INPE_surface_file_20190617(file_name, self.StartTime, self.EndTime)
            for k,v in data.items():
                ret_dict[k].extend(v)
            mdm = self.rcf.get('CO.point.sampling.error', 'float') if assim else self.unassim_mdm
            mdm = mdm * np.ones(len(data['mixing_ratio']), np.float64)
            ret_dict['mixing_ratio_error'].extend(mdm)

        # ATTO data
        atto_file = self.rcf.get('ATTO.merged.file')
        data = self.Parse_ATTO_file_20171128(atto_file, self.StartTime, self.EndTime)
        for k,v in data.items():
            ret_dict[k].extend(v)

        # Sort by time
        sort_order = np.argsort(ret_dict['date'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        # Add the sampling strategy
        sampling_strategy = self.rcf.get('CO.point.sampling.strategy', 'int')
        ret_dict['sampling_strategy'] = sampling_strategy * np.ones(len(ret_dict['lat']), np.int16)

        # create the 'date_components' field
        ret_dict['date_components'] = np.array([d.timetuple()[:6] for d in ret_dict['date']], np.int16)

        # create the 'id' field
        ret_dict['id'] = np.arange(1, len(ret_dict['lat'])+1, dtype=np.int32)

        # write the site ID file
        self.writeSiteIDFile(self.site_id_save_file, self.site_id_dict)

        # Write the station list file
        self.writeStationFile()

        return ret_dict

    def __call__(self, **kwargs):
        write_dict = self.createObservations(**kwargs)
        n_obs = len(write_dict['lat'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = write_dict['id']
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = write_dict['lat']
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = write_dict['lon']
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = write_dict['alt']
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = write_dict['mixing_ratio']
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = write_dict['mixing_ratio_error']
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(n_obs, np.float64)
            self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('comment', 'These data will not be assimilated')]
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = write_dict['date_components']
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = write_dict['sampling_strategy']
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = write_dict['station_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

class MOPITT(Observations):

    def __init__(self, *args, **kwargs):
        super(MOPITT, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        # What should be the instrument number? Different from 1, to catch bugs, since I might have coded "1" as the default number somewhere
        self.instrument = self.rcf.get('CO.MOPITT.instrument.group', 'int')
        # If we're supposed to filter for observations within some lat-lon bound, read those here
        self.limit_obs_by_region = self.rcf.get('satellite.MOPITT.CO.limit_obs.by_region', 'bool')
        if self.limit_obs_by_region:
            self.obs_region = self.rcf.get('satellite.MOPITT.CO.obslimit.region')
            if not self.obs_region in self.zoom_regions_names:
                sys.stderr.write("Region %s not in current zoom definition %s\n"%(self.obs_region, self.rcf.get('my.zoom')))
                sys.exit(23)
            reg_idx = self.zoom_regions_names.index(self.obs_region)
            xbeg, xend, im = self.zoom_regions_lon[reg_idx]
            ybeg, yend, jm = self.zoom_regions_lat[reg_idx]
            self.min_lat = ybeg - 2.0
            self.max_lat = yend + 2.0
            self.min_lon = xbeg - 3.0
            self.max_lon = xend + 3.0
        else:
            self.min_lat = self.rcf.get('satellite.MOPITT.CO.minimum.latitude', 'float', default=-90.0)
            self.max_lat = self.rcf.get('satellite.MOPITT.CO.maximum.latitude', 'float', default=90.0)
            self.min_lon = self.rcf.get('satellite.MOPITT.CO.minimum.longitude', 'float', default=-180.0)
            self.max_lon = self.rcf.get('satellite.MOPITT.CO.maximum.longitude', 'float', default=180.0)
        self.max_sza = self.rcf.get('satellite.MOPITT.CO.maximum.SZA', 'float', default=80.0)

        self.input_folder = self.rcf.get('satellite.MOPITT.CO.data.folder')
        self.output_dir = self.rcf.get('output.satellite.output.directory')
        self.output_pfx = self.rcf.get('output.satellite.ipfile.prefix')
        self.sampling_strategy = self.rcf.get('satellite.MOPITT.CO.sampling.strategy', 'int')
        self.split_period = self.rcf.get('output.satellite.split.period')
        #self.num_layers = self.rcf.get('satellite.MOPITT.CO.vertical.levels', 'int')

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            sys.stderr.write("Invalid split period specified for satellite data\n")
            raise
        write_dict = self.readObservations(ymd_tuple)
        n_obs = write_dict['num_obs']

        # maintain a dictionary of dimensions to write and variable shapes
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs  == 0:
            return
        self.SatObservation[self.tracer]['dimensions']['instruments'] = 1

        num_layers = write_dict['prior_profile'][0].shape[0]
        sort_order = np.argsort(np.array(write_dict['times']))

        self.SatObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer]['variable_attrs'] = {}
        self.SatObservation[self.tracer]['file_attrs'] = {'creation_time': datetime.now().strftime("%c")}

        self.SatObservation[self.tracer]['cdate'] = np.array([d.timetuple()[:6] for d in np.array(write_dict['times'])[sort_order]], np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'time to be sampled')]

        self.SatObservation[self.tracer]['latitude'] = np.array(write_dict['lat'], np.float32)[sort_order]
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)

        self.SatObservation[self.tracer]['longitude'] = np.array(write_dict['lon'], np.float32)[sort_order]
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)

        self.SatObservation[self.tracer]['sampling_strategy'] = self.sampling_strategy * np.ones(n_obs, np.int16)
        self.SatObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['sampling_strategy'] = \
            [('description', 'sampling strategy, 3 => symmetric sampling, 2=> ndyn sampling, 1 => instantaneous sampling')]

        self.SatObservation[self.tracer]['instrument'] = self.instrument * np.ones(n_obs, np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument'] = [('comment', 'instrument i corresponds to variables in group instrument_i')]

        self.SatObservation[self.tracer]['instrument_nums'] = np.array([self.instrument], np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument_nums'] = ('instruments',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument_nums'] = [('comment', 'unique instrument numbers')]

        # The following variables are instrument-specific, and not really needed for the fortran code
        instr_grp = 'instrument_%02i'%self.instrument

        self.SatObservation[self.tracer][instr_grp] = {}
        self.SatObservation[self.tracer][instr_grp]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {
            'instrument_name': 'MOPITT',
            'latitude_bin' : np.array([self.min_lat, self.max_lat], np.float32),
            'longitude_bin': np.array([self.min_lon, self.max_lon], np.float32),
            }
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {}

        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {'n_obs_instr': n_obs, 'n_levels': num_layers+1, 'n_layers': num_layers}

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = np.array(write_dict['co_col'], np.float64)[sort_order]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = [('description', 'observed total column CO'), ('unit', 'nanomoles/mole')]

        # Should we assimilate CO satellite data?
        assimilate = self.rcf.get('CO.satellite.assimilate.MOPITT', 'bool', default=True)
        if not assimilate:
            unassim_mdm = self.rcf.get('CO.satellite.unassimilate.mdm.MOPITT', 'float')

        if assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = np.array(write_dict['co_col_err'], np.float64)[sort_order]
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = unassim_mdm * np.ones(n_obs, np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = [('description', 'error in observed total column CO'), ('unit', 'nanomoles/mole')]
        if not assimilate:
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'].append(('comment', 'These data will not be assimilated'))

        self.SatObservation[self.tracer][instr_grp]['valid_layers'] = np.array(write_dict['valid_layers'], np.int8)[sort_order]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['valid_layers'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['valid_layers'] = [('description', 'number or valid layers, counting from surface')]

        self.SatObservation[self.tracer][instr_grp]['pressure_levels'] = 100.0 * np.array(write_dict['pressure_levels'], np.float32)[sort_order]
        # The factor of 100 above is to convert from hPa to Pa
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['pressure_levels'] = ('n_obs_instr', 'n_levels')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['pressure_levels'] = \
            [('description', 'pressure levels at layer boundaries'), ('unit', 'hPa')]

        self.SatObservation[self.tracer][instr_grp]['ak'] = np.array(write_dict['averaging_kernel'], np.float32)[sort_order]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['ak'] = ('n_obs_instr', 'n_layers', 'n_layers')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['ak'] = [('description', '\partial log(VMR_ret)/\partial log(VMR_true)')]

        self.SatObservation[self.tracer][instr_grp]['prior'] = np.array(write_dict['prior_profile'], np.float32)[sort_order]
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior'] = ('n_obs_instr', 'n_layers')
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['prior'] = [('description', 'prior CO profile'), ('unit', 'nanomoles/mole')]

class MOPITT_V8(MOPITT):

    def __init__(self, *args, **kwargs):
        super(MOPITT_V8, self).__init__(*args, **kwargs)

    def getValidIdx(self, fid, **kwargs):
        lat = fid['/HDFEOS/SWATHS/MOP02/Geolocation Fields/Latitude'][:]
        lon = fid['/HDFEOS/SWATHS/MOP02/Geolocation Fields/Longitude'][:]

        sza = fid['/HDFEOS/SWATHS/MOP02/Data Fields/SolarZenithAngle'][:]
        surf = fid['/HDFEOS/SWATHS/MOP02/Data Fields/SurfaceIndex'][:]
        ret_anomaly = fid['/HDFEOS/SWATHS/MOP02/Data Fields/RetrievalAnomalyDiagnostic'][:].sum(axis=1)

        temp_arr = fid['/HDFEOS/SWATHS/MOP02/Data Fields/RetrievedCOTotalColumn'][:]
        co_col = temp_arr[:,0]
        co_err = temp_arr[:,1]
        del temp_arr

        valid_idx = np.logical_and.reduce((
            lat >= self.min_lat, lat <= self.max_lat,
            lon >= self.min_lon, lon <= self.max_lon,
            co_col > 0.0, co_err >= 0.0,
            sza <= self.max_sza, ret_anomaly == 0, surf == 1,
            ))

        # We will need the co total columns, their errors, lat and lon later anyway, so store them in a 'self' variable
        # This is to avoid reading them again, probably saves some time
        self.lats = lat[valid_idx]
        self.lons = lon[valid_idx]
        self.co_col = co_col[valid_idx]
        self.co_err = co_err[valid_idx]

        return valid_idx

    def readObservations(self, ymd_tuple):
        # Define some parameters
        m = 28.94E-3 # Kg/mole for dry air
        Na = 6.02214E23 # Avogadro's number
        g = 9.81 # gravitational acceleration
        ret_dict = defaultdict(list)

        if self.split_period == 'm':
            year, month = ymd_tuple
            days_in_month = calendar.monthrange(year, month)[1]
            day_range = list(range(1, days_in_month+1))
        elif self.split_period == 'd':
            year, month, day = ymd_tuple
            day_range = [day]

        counter = 0
        filename_pattern = self.rcf.get('satellite.MOPITT.CO.filename.pattern')

        for day in day_range:
            the_date = datetime(year, month, day)
            fileName = the_date.strftime(filename_pattern)
            if not os.path.exists(fileName):
                continue

            with h5py.File(fileName, 'r') as fid:
                idx = self.getValidIdx(fid)
                nobs = idx.sum()

                surf_pres = fid['/HDFEOS/SWATHS/MOP02/Data Fields/SurfacePressure'][:][idx] # hPa
                dry_air_col = fid['/HDFEOS/SWATHS/MOP02/Data Fields/DryAirColumn'][:][idx] # molec/cm^2
                # now convert CO to ppb
                total_column = 1.0E9 * self.co_col/dry_air_col
                total_column_err = 1.0E9 * self.co_err/dry_air_col

                # the prior profile, averaging kernel and pressure grid
                prior_profiles = fid['/HDFEOS/SWATHS/MOP02/Data Fields/APrioriCOMixingRatioProfile'][:,:,0][idx]
                prior_surf_co = fid['/HDFEOS/SWATHS/MOP02/Data Fields/APrioriCOSurfaceMixingRatio'][:,0][idx]
                avg_kernel = fid['/HDFEOS/SWATHS/MOP02/Data Fields/RetrievalAveragingKernelMatrix'][:][idx] # square matrix for each observation

                # the sounding times
                time_unit = fid['/HDFEOS/SWATHS/MOP02/Geolocation Fields/Time'].attrs.get('units')
                if isinstance(time_unit, bytes):
                    time_unit = time_unit.decode()
                time_orig = datetime.strptime(time_unit, "seconds since %Y-%m-%dT%H:%M:%S.%fZ")
                time_seconds = fid['/HDFEOS/SWATHS/MOP02/Geolocation Fields/Time'][:][idx]
                sounding_times = np.array([time_orig + timedelta(seconds=t) for t in time_seconds])

                # The MOPITT pressure grid is [surface, 900 hPa, 800 hPa, ... 100 hPa, 50 hPa]
                pres_grid = fid['/HDFEOS/SWATHS/MOP02/Data Fields/PressureGrid'][:] # contains 9 values

                # If the surface is above 900 hPa, we need to chop out irrelevent layers
                nlay = avg_kernel.shape[1] # this includes the surface layer
                nlev = nlay + 1
                for i in range(nobs):
                    lower_idx = np.count_nonzero(pres_grid >= surf_pres[i]) # if surf_pres > 900, returns 0, between 900 (inclusive) and 800 (exclusive) returns 1, etc.
                    # Which layers are invalid?
                    invalid_layers = np.arange(lower_idx) # indices of the invalid layers, starting from the surface
                    # How many valid layers are there, including the surface layer?
                    n_layer = nlay-lower_idx

                    # Define some dummy variables
                    prof_prior = np.zeros(n_layer, np.float32)
                    plevs = np.zeros(n_layer+1, np.float32)

                    plevs[0] = surf_pres[i]
                    plevs[-1] = 50.0
                    plevs[1:-1] = pres_grid[lower_idx:]

                    prof_prior[1:] = prior_profiles[i,lower_idx:]
                    prof_prior[0] = prior_surf_co[i]

                    ak = np.delete(np.delete(avg_kernel[i], invalid_layers, axis=0), invalid_layers, axis=1)

                    # Now store these variable length arrays as subsets of larger arrays, which can be stored in netcdf files
                    plevs_store = np.zeros(nlev, np.float32)
                    plevs_store[:n_layer+1] = plevs
                    ret_dict['pressure_levels'].append(plevs_store)

                    prof_prior_store = np.zeros(nlay, np.float32)
                    prof_prior_store[:n_layer] = prof_prior
                    ret_dict['prior_profile'].append(prof_prior_store)

                    ak_store = np.zeros((nlay, nlay), np.float32)
                    ak_store[:n_layer, :n_layer] = ak
                    ret_dict['averaging_kernel'].append(ak_store)

                    ret_dict['valid_layers'].append(n_layer)

                    # Now the more mundane variables
                    ret_dict['co_col'].append(total_column[i])
                    ret_dict['co_col_err'].append(total_column_err[i])

                    ret_dict['lat'].append(self.lats[i])
                    ret_dict['lon'].append(self.lons[i])
                    ret_dict['times'].append(sounding_times[i])

            counter += nobs
            if nobs > 0:
                sys.stdout.write('Read %6i obs from file %s\n'%(nobs,os.path.basename(fileName)))
                sys.stdout.flush()

        ret_dict['num_obs'] = counter
        return ret_dict

class MOPITT_V7(MOPITT):

    def __init__(self, *args, **kwargs):
        super(MOPITT_V7, self).__init__(*args, **kwargs)

    def get_filenames_by_date(self, date_time):
        # MOPITT v7 does not have a single filename pattern. Before 2015-03-31 it is MOP02J-%Y%m%d-L2V17.8.3.he5_Subset.nc,
        # whereas after that date it is MOP02J-%Y%m%d-L2V17.9.3.he5_Subset.nc
        possible_versions = self.rcf.get('satellite.MOPITT.CO.possible.versions').split() # should be '8.3 9.3'
        possible_filenames = [os.path.join(self.input_folder, '%04i'%year, the_date.strftime('MOP02J-%Y%m%d-L2V17.') + ver + '.he5_Subset.nc') for ver in possible_versions]
        return possible_filenames

    def getValidIdx(self, fid, **kwargs):
        # description of all fields at https://www2.acom.ucar.edu/mopitt/v7-mopitt-level-2-parameter-table
        mop_02 = fid.groups['HDFEOS'].groups['SWATHS'].groups['MOP02']

        lat = mop_02.groups['Geolocation Fields'].variables['Latitude'][:]
        lon = mop_02.groups['Geolocation Fields'].variables['Longitude'][:]

        sza = mop_02.groups['Data Fields'].variables['SolarZenithAngle'][:]
        surf = mop_02.groups['Data Fields'].variables['SurfaceIndex'][:]
        ret_anomaly = mop_02.groups['Data Fields'].variables['RetrievalAnomalyDiagnostic'][:].sum(axis=1)

        temp_arr = mop_02.groups['Data Fields'].variables['RetrievedCOTotalColumn'][:]
        co_col = temp_arr[:,0]
        co_err = temp_arr[:,1]
        del temp_arr

        valid_idx = np.logical_and.reduce((
            lat >= self.min_lat, lat <= self.max_lat,
            lon >= self.min_lon, lon <= self.max_lon,
            co_col > 0.0, co_err >= 0.0,
            sza <= self.max_sza, ret_anomaly == 0, surf == 1,
            ))

        # We will need the co total columns, their errors, lat and lon later anyway, so store them in a 'self' variable
        self.lats = lat[valid_idx]
        self.lons = lon[valid_idx]
        self.co_col = co_col[valid_idx]
        self.co_err = co_err[valid_idx]

        return valid_idx

    def readObservations(self, ymd_tuple):
        # Define some parameters
        m = 28.94E-3 # Kg/mole for dry air
        Na = 6.02214E23 # Avogadro's number
        g = 9.81 # gravitational acceleration
        ret_dict = defaultdict(list)

        if self.split_period == 'm':
            year, month = ymd_tuple
            days_in_month = calendar.monthrange(year, month)[1]
            day_range = list(range(1, days_in_month+1))
        elif self.split_period == 'd':
            year, month, day = ymd_tuple
            day_range = [day]
        counter = 0

        for day in day_range:
            the_date = datetime(year, month, day)
            num_files = 0
            possible_filenames = self.get_filenames_by_date(the_date)
            for fname in possible_filenames:
                if os.path.exists(fname):
                    fileName = fname
                    num_files += 1
            if num_files == 0:
                continue
            if num_files > 1:
                raise RuntimeError('%s has more than one file'%the_date.strftime('%d %b %Y'))

            with Dataset(fileName, 'r') as fid:
                valid_idx = self.getValidIdx(fid)

                data_group = fid.groups['HDFEOS'].groups['SWATHS'].groups['MOP02'].groups['Data Fields']
                loc_group = fid.groups['HDFEOS'].groups['SWATHS'].groups['MOP02'].groups['Geolocation Fields']

                surf_pres = data_group.variables['SurfacePressure'][:][valid_idx] # in hPa
                # convert to number of molecules
                air_molec = 1.0E-2 * surf_pres * (Na/m/g) # air molec/cm^2
                # now convert to ppb
                total_column = 1.0E9 * self.co_col/air_molec
                total_column_err = 1.0E9 * self.co_err/air_molec

                # the prior profile, averaging kernel and pressure grid
                nlay = len(fid.dimensions['nPrs2'])
                nlev = nlay + 1
                nobs = valid_idx.sum()

                prior_profiles = np.zeros((nobs, nlay), np.float32)
                prior_profiles = data_group.variables['APrioriCOMixingRatioProfile'][:,:,0][valid_idx]
                prior_surf_co = data_group.variables['APrioriCOSurfaceMixingRatio'][:,0][valid_idx]

                avg_kernel = data_group.variables['RetrievalAveragingKernelMatrix'][:][valid_idx] # square matrix for each observation

                # the sounding times
                time_unit = loc_group.variables['Time'].units
                time_orig = datetime.strptime(time_unit, "seconds since %Y-%m-%dT%H:%M:%S.%fZ")
                time_seconds = loc_group.variables['Time'][:][valid_idx]
                sounding_times = np.array([time_orig + timedelta(seconds=t) for t in time_seconds])

                # The MOPITT pressure grid is [surface, 900 hPa, 800 hPa, ... 100 hPa, 26 hPa]
                pres_grid = data_group.variables['PressureGrid'][:] # contains 9 values

                # If the surface is above 900 hPa, we need to chop out irrelevent layers
                for i in range(nobs):
                    lower_idx = (surf_pres[i]-pres_grid).searchsorted(0.) # if surf_pres <= 900, returns 0, between 900 and 800 returns 1, between 800 and 700 returns 2, etc.
                    # Which layers are invalid?
                    invalid_layers = np.arange(lower_idx) # indices of the invalid layers, starting from the surface
                    # How many valid layers are there, including the surface layer?
                    n_layer = nlay-lower_idx

                    # Define some dummy variables
                    prof_prior = np.zeros(n_layer, np.float32)
                    plevs = np.zeros(n_layer+1, np.float32)

                    plevs[0] = surf_pres[i]
                    plevs[-1] = 26.0
                    plevs[1:-1] = pres_grid[lower_idx:]

                    prof_prior[1:] = prior_profiles[i,lower_idx:]
                    prof_prior[0] = prior_surf_co[i]

                    ak = np.delete(np.delete(avg_kernel[i], invalid_layers, axis=0), invalid_layers, axis=1)

                    # Now store these variable length arrays as subsets of larger arrays, which can be stored in netcdf files
                    plevs_store = np.zeros(nlev, np.float32)
                    plevs_store[:n_layer+1] = plevs
                    ret_dict['pressure_levels'].append(plevs_store)

                    prof_prior_store = np.zeros(nlay, np.float32)
                    prof_prior_store[:n_layer] = prof_prior
                    ret_dict['prior_profile'].append(prof_prior_store)

                    ak_store = np.zeros((nlay, nlay), np.float32)
                    ak_store[:n_layer, :n_layer] = ak
                    ret_dict['averaging_kernel'].append(ak_store)

                    ret_dict['valid_layers'].append(n_layer)

                    # Now the more mundane variables
                    ret_dict['co_col'].append(total_column[i])
                    ret_dict['co_col_err'].append(total_column_err[i])

                    ret_dict['lat'].append(self.lats[i])
                    ret_dict['lon'].append(self.lons[i])
                    ret_dict['times'].append(sounding_times[i])

            counter += nobs
            sys.stdout.write('Read %i obs from file %s\n'%(nobs,fileName))
            sys.stdout.flush()

        ret_dict['num_obs'] = counter
        return ret_dict

class MOPITT_V5(MOPITT):
    """
    This class is for processing MOPITT V5 NIR+TIR CO retrievals.
    """
    def __init__(self, *args, **kwargs):
        super(MOPITT_V5, self).__init__(*args, **kwargs)
        self.filename_pattern = self.rcf.get('satellite.MOPITT.CO.filename.pattern') # should be %Y/MOP02J-%Y%m%d-L2V10.1.3.hdf_Subset.nc

    def getValidIdx(self, fid, **kwargs):

        if 'surf_pres' in kwargs:
            min_pres = kwargs['surf_pres']
        else:
            min_pres = 0.0

        lat = fid.variables['Latitude'][:]
        lon = fid.variables['Longitude'][:] + 0.35 # correct for geolocation error (day only)
        sza = fid.variables['Solar_Zenith_Angle'][:]
        sri = fid.variables['Surface_Index'][:]
        wvc = fid.variables['Water_Vapor_Climatology_Content'][:]
        temp_arr = fid.variables['Retrieved_CO_Total_Column'][:]
        co_col = temp_arr[:,0]
        co_err = temp_arr[:,1]
        del temp_arr
        surf_p = fid.variables['Surface_Pressure'][:]

        valid_idx = (lat >= self.min_lat) & (lat <= self.max_lat) & (lon >= self.min_lon) & (lon <= self.max_lon) \
            & (co_col > 0.0) & (sza <= self.max_sza) & (sri == 1) & (wvc < 1) & (surf_p >= min_pres)

        # We will need the co total columns, their errors, lat and lon later, so store them in a 'self' variable
        self.lats = lat[valid_idx]
        self.lons = lon[valid_idx]
        self.co_col = co_col[valid_idx]
        self.co_err = co_err[valid_idx]

        return valid_idx

    def readObservations(self, ymd_tuple):
        # Define some parameters
        m = 28.94E-3 # Kg/mole for dry air
        Na = 6.02214E23 # Avogadro's number
        g = 9.81 # gravitational acceleration
        ret_dict = defaultdict(list)

        if self.split_period == 'm':
            year, month = ymd_tuple
            days_in_month = calendar.monthrange(year, month)[1]
            day_range = list(range(1, days_in_month+1))
        elif self.split_period == 'd':
            year, month, day = ymd_tuple
            day_range = [day]
        counter = 0

        for day in day_range:
            the_date = datetime(year, month, day)
            fileName = os.path.join(self.input_folder, the_date.strftime(self.filename_pattern))
            if not os.path.isfile(fileName):
                continue

            with Dataset(fileName, 'r') as fid:
                valid_idx = self.getValidIdx(fid)
                surf_pres = fid.variables['Surface_Pressure'][:][valid_idx]
                # convert to number of molecules
                air_molec = 1.0E-2 * surf_pres * (Na/m/g) # air molec/cm^2
                # now convert to ppb
                total_column = 1.0E9 * self.co_col/air_molec
                total_column_err = 1.0E9 * self.co_err/air_molec
                # the prior profile, averaging kernel and pressure grid
                prior_profiles = fid.variables['A_Priori_CO_Mixing_Ratio_Profile'][:,:,0][valid_idx]
                prior_surf_co = fid.variables['A_Priori_CO_Surface_Mixing_Ratio'][:,0][valid_idx]
                avg_kernel = fid.variables['Retrieval_Averaging_Kernel_Matrix'][:][valid_idx]
                # the sounding times
                secs_in_day = fid.variables['Seconds_in_Day'][:][valid_idx]
                sounding_times = [the_date + timedelta(seconds=int(s)) for s in secs_in_day]
                pres_grid = fid.variables['Pressure_Grid'][:]
                num_layers = len(fid.dimensions['nprs_MOP02'])
                # if the surface is above 900 hPa, we need to chop out irrelevent layers
                n_obs = surf_pres.shape[0]
                for i in range(n_obs):
                    lower_idx = (surf_pres[i]-pres_grid).searchsorted(0.)
                    # Which layers are invalid?
                    invalid_layers = np.arange(lower_idx)
                    # How many valid layers are there, excluding the surface?
                    n_layer = num_layers-lower_idx
                    # Define some dummy variables
                    prof_prior = np.zeros(n_layer+1, np.float32) # +1 for the surface layer
                    plevs = np.zeros(n_layer+2, np.float32)

                    plevs[0] = surf_pres[i]
                    plevs[-1] = 0.0
                    plevs[1:-1] = pres_grid[lower_idx:]

                    prof_prior[1:] = prior_profiles[i,lower_idx:]
                    prof_prior[0] = prior_surf_co[i]

                    ak = delete(delete(avg_kernel[i], invalid_layers, axis=0), invalid_layers, axis=1)
                    # Now store these variable length arrays as subsets of larger arrays, which can be stored in netcdf files
                    plevs_store = np.zeros(num_layers+2, np.float32)
                    plevs_store[:n_layer+2] = plevs
                    ret_dict['pressure_levels'].append(plevs_store)

                    prof_prior_store = np.zeros(num_layers+1, np.float32)
                    prof_prior_store[:n_layer+1] = prof_prior
                    ret_dict['prior_profile'].append(prof_prior_store)

                    ak_store = np.zeros((num_layers+1, num_layers+1), np.float32)
                    ak_store[:n_layer+1, :n_layer+1] = ak
                    ret_dict['averaging_kernel'].append(ak_store)

                    ret_dict['valid_layers'].append(n_layer+1)

                    # Now the more mundane variables
                    ret_dict['co_col'].append(total_column[i])
                    ret_dict['co_col_err'].append(total_column_err[i])

                    ret_dict['lat'].append(self.lats[i])
                    ret_dict['lon'].append(self.lons[i])
                    ret_dict['times'].append(sounding_times[i])

            counter += n_obs
            sys.stdout.write('Read %i obs from file %s\n'%(n_obs,fileName))
            sys.stdout.flush()

        ret_dict['num_obs'] = counter
        return ret_dict

class IASI_and_MOPITT(Observations):

    def __init__(self, *args, **kwargs):
        super(IASI_and_MOPITT, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        self.instruments = self.rcf.get('%s.sat.instruments'%self.tracer).split()
        self.object_dict = OrderedDict()
        for instr in self.instruments:
            self.object_dict[instr] = self.get_class_from_name(self.rcf.get('%s.obs.%s.class'%(self.tracer,instr)))(*args, **kwargs)
            self.object_dict[instr].create_sat_observation_structure()

    def __call__(self):
        n_obs = 0
        n_obs_instr = {}
        for instr in self.instruments:
            self.object_dict[instr]()
            n_obs_instr[instr] = self.object_dict[instr].SatObservation[self.tracer]['dimensions']['n_obs']
            n_obs += n_obs_instr[instr]

        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs == 0:
            return

        # How many instruments are there in this file?
        n_instr_nonzero = 0
        for instr in self.instruments:
            if n_obs_instr[instr] > 0:
                n_instr_nonzero += 1
        self.SatObservation[self.tracer]['dimensions']['instruments'] = n_instr_nonzero

        # First unify the attributes
        self.SatObservation[self.tracer]['variable_shapes'] = {}
        self.SatObservation[self.tracer]['variable_attrs'] = {}
        self.SatObservation[self.tracer]['file_attrs'] = OrderedDict()

        for instr in self.instruments:
            if n_obs_instr[instr] == 0:
                continue

            self.SatObservation[self.tracer]['variable_shapes'].update( self.object_dict[instr].SatObservation[self.tracer]['variable_shapes'] )
            self.SatObservation[self.tracer]['variable_attrs'].update( self.object_dict[instr].SatObservation[self.tracer]['variable_attrs'] )
            self.SatObservation[self.tracer]['file_attrs'].update( self.object_dict[instr].SatObservation[self.tracer]['file_attrs'] )

        # What are the variables common to all instruments?
        common_vars = self.SatObservation[self.tracer]['variable_shapes'].keys()
        for var_name in common_vars:
            self.SatObservation[self.tracer][var_name] = np.array([])
            for instr in self.instruments:
                if n_obs_instr[instr] == 0:
                    continue

                self.SatObservation[self.tracer][var_name] = np.concatenate((
                    self.SatObservation[self.tracer][var_name],
                    self.object_dict[instr].SatObservation[self.tracer][var_name]
                    )) if self.SatObservation[self.tracer][var_name].size else self.object_dict[instr].SatObservation[self.tracer][var_name]

        # Check whether the different instruments have unique instrument numbers
        uniq_instr_nums = np.unique(self.SatObservation[self.tracer]['instrument_nums'])
        if len(uniq_instr_nums) != len(self.SatObservation[self.tracer]['instrument_nums']):
            sys.stderr.write('Not all instruments for %s have their own unique instrument numbers\n'%self.tracer)
            for instr in self.instruments:
                sys.stderr.write("    instrument: %s, number: %i\n"%(instr, self.object_dict[instr].instrument))
            raise RuntimeError

        # Now add instrument-specific variables
        for instr in self.instruments:
            if n_obs_instr[instr] == 0:
                continue

            instr_num = self.object_dict[instr].instrument
            instr_grp = 'instrument_%02i'%instr_num

            # Check if a previous instrument has the same name
            if instr_grp in self.SatObservation[self.tracer]:
                raise RuntimeError('A previous instrument has already taken %s, tough luck!'%instr_grp)

            self.SatObservation[self.tracer][instr_grp] = self.object_dict[instr].SatObservation[self.tracer][instr_grp]

class IASI(Observations):
    """
    This class is for processing IASI CO observations. Adapted from Maarten Krol's code.
    """
    def __init__(self, *args, **kwargs):
        # Since satellite observations are split by day or month, only the beginning time,
        # which specifies the day/month, matters
        super(IASI, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        # If we're supposed to filter for observations within some lat-lon bound, read those here
        self.limit_obs_by_region = self.rcf.get('satellite.IASI.CO.limit_obs.by_region', 'bool')
        if self.limit_obs_by_region:
            self.obs_region = self.rcf.get('satellite.IASI.CO.obslimit.region')
            if not self.obs_region in self.zoom_regions_names:
                sys.stderr.write("Region %s not in current zoom definition %s\n"%(self.obs_region, self.rcf.get('my.zoom')))
                sys.exit(23)
            reg_idx = self.zoom_regions_names.index(self.obs_region)
            xbeg, xend, im = self.zoom_regions_lon[reg_idx]
            ybeg, yend, jm = self.zoom_regions_lat[reg_idx]
            self.min_lat = ybeg - 2.0
            self.max_lat = yend + 2.0
            self.min_lon = xbeg - 3.0
            self.max_lon = xend + 3.0
        else:
            self.min_lat = self.rcf.get('satellite.IASI.CO.minimum.latitude', 'float', default=-90.0)
            self.max_lat = self.rcf.get('satellite.IASI.CO.maximum.latitude', 'float', default=90.0)
            self.min_lon = self.rcf.get('satellite.IASI.CO.minimum.longitude', 'float', default=-180.0)
            self.max_lon = self.rcf.get('satellite.IASI.CO.maximum.longitude', 'float', default=180.0)
        self.input_folder = self.rcf.get('satellite.IASI.CO.data.folder')
        self.output_dir = self.rcf.get('output.satellite.output.directory')
        self.output_pfx = self.rcf.get('output.satellite.ipfile.prefix')
        self.num_levels = self.rcf.get('satellite.IASI.CO.vertical.levels', 'int', default=19)
        self.filename_pattern = self.rcf.get('satellite.IASI.CO.filename.pattern') # should be %Y/iasi_CO_LATMOS_ULB_%Y%m%d_v20100815.txt
        self.remote_url_pattern = self.rcf.get('satellite.IASI.CO.url.pattern') # should be http://ether.ipsl.jussieu.fr/ether/pubipsl/iasiaco/v20100815/%Y/%m/iasi_CO_LATMOS_ULB_%Y%m%d_v20100815.txt
        self.average_1x1_grid = self.rcf.get('satellite.IASI.CO.grid.observations', 'bool', default=False)
        self.samp_strat = self.rcf.get('satellite.IASI.CO.sampling.strategy', 'int')
        self.instrument = self.rcf.get('CO.IASI.instrument.group', 'int')
        if self.average_1x1_grid:
            self.readObservations = self.readObservations_average
        else:
            #self.readObservations = self.readObservations_individual
            self.readObservations = self.readObservations_iter
        self.split_period = self.rcf.get('output.satellite.split.period')

    def retrieveURL(self, date_obj):
        remote_url_name = date_obj.strftime(self.remote_url_pattern)
        local_file_name = os.path.join(self.input_folder, date_obj.strftime(self.filename_pattern))
        f = urllib.request.urlopen(remote_url_name)
        if f.getcode() != 200:
            sys.stderr.write("Problem retrieving IASI data for %s\n"%date_obj.strftime('%d/%m/%y'))
        else:
            meta = f.info()
            remote_file_size = int(meta.getheaders('Content-Length')[0])
            data = f.read()
            checkDir(local_file_name)
            out_f = open(local_file_name, 'wb')
            out_f.write(data)
            out_f.close()
            statinfo = os.stat(local_file_name)
            local_file_size = statinfo.st_size
            if (local_file_size != remote_file_size):
                sys.stderr.write("%s: local size %i different from remote size %i\n"%(os.path.basename(local_file_name), local_file_size, remote_file_size))
            else:
                sys.stdout.write("%s: successfully retrieved from the web\n"%(os.path.basename(local_file_name)))
        f.close()

    def retrieveFilesFromEther(self, start_date=None, end_date=None):
        if start_date == None:
            cur_date = self.StartDate.replace(hour=0,minute=0,second=0)
        else:
            cur_date = datetime(*start_date)
        if end_date == None:
            if self.EndDate.timetuple()[3:6] == (0,0,0):
                end_date = self.EndDate
            else:
                end_date = self.EndDate.replace(hour=0,minute=0,second=0) + timedelta(days=1)
        else:
            end_date = datetime(*end_date)
        while cur_date < end_date:
            self.retrieveURL(cur_date)
            cur_date += timedelta(days=1)

    def makeWgetScript(self, start_date=None, end_date=None):

        if start_date == None:
            cur_date = self.StartDate.replace(hour=0,minute=0,second=0)
        else:
            cur_date = datetime(*start_date)
        if end_date == None:
            if self.EndDate.timetuple()[3:6] == (0,0,0):
                end_date = self.EndDate
            else:
                end_date = self.EndDate.replace(hour=0,minute=0,second=0) + timedelta(days=1)
        else:
            end_date = datetime(*end_date)

        dir_name = os.path.dirname(os.path.join(self.input_folder, cur_date.strftime(self.filename_pattern)))
        if not os.path.isdir(dir_name):
            os.makedirs(dir_name)
        script_name = os.path.join(dir_name, 'wget_list.txt')

        write_lines = []
        while cur_date < end_date:
            remote_url_name = cur_date.strftime(self.remote_url_pattern)
            write_lines.append(remote_url_name+'\n')
            cur_date += timedelta(days=1)

        with open(script_name, 'w') as fid:
            fid.writelines(write_lines)

        print('List of URLs written to %s'%script_name)

    def generate_key(self,latitude,longitude,time_object):
        lonbox_1x1 = int(ceil(longitude+180))-1
        latbox_1x1 = int(ceil(latitude+90))-1
        local_time = time_object + timedelta(hours=longitude/15.0)
        ampm = local_time.hour < 12 # True for AM, False for PM
        return latbox_1x1,lonbox_1x1,ampm

    def readObservations_iter(self, ymd_tuple):
        #Read all IASI observations within a region, but do not average them over 1x1 boxes
        ret_dict = defaultdict(list)
        if self.split_period == 'm':
            year, month = ymd_tuple
            days_in_month = calendar.monthrange(year, month)[1]
            day_range = list(range(1, days_in_month+1))
        elif self.split_period == 'd':
            year, month, day = ymd_tuple
            day_range = [day]

        counter = 0
        for day in day_range:
            the_date = datetime(year, month, day)
            # The order of columns changes at a certain data, why oh why do they distribute data in text files???
            if the_date < datetime(2010,12,2):
                iflag = 14
                isza = 4
                ilon = 1
                ilat = 0
                idate = 2
                itime = 3
                iprior = 21
                iak = 40
                itc = 19
                istc = 20
            else:
                iflag = 15
                isza = 4
                ilon = 1
                ilat = 0
                idate = 2
                itime = 3
                iprior = 22
                iak = 41
                itc = 20
                istc = 21

            fileName = os.path.join(self.input_folder, the_date.strftime(self.filename_pattern))
            if not os.path.isfile(fileName):
                continue
            print('Open file %s'%fileName)
            if fileName.endswith('gz'):
                with gzip.open(fileName, 'r') as fid:
                    lines = fid.readlines()
            else:
                with open(fileName, 'r') as fid:
                    lines = fid.readlines()

            for line in lines:
                line_cmpt = line.split()
                sza = float(line_cmpt[isza])
                flag = int(line_cmpt[iflag])
                lat = float(line_cmpt[ilat])
                lon = float(line_cmpt[ilon])
                if sza > 90.0 or flag != 0:
                    continue
                if lat > self.max_lat or lat < self.min_lat:
                    continue
                if lon > self.max_lon or lon < self.min_lon:
                    continue
                tc = float(line_cmpt[itc])
                stc = float(line_cmpt[istc]) * tc
                d = int(line_cmpt[idate])
                t = int(line_cmpt[itime])
                timeObj = datetime(d//10000, (d%10000)//100, d%100) + timedelta(hours=t//10000, minutes=(t%10000)//100, seconds=t%100)
                # Sometimes the FORLI CO files contain data from other days, e.g., iasi_CO_LATMOS_ULB_20081008_v20100815.txt
                # contains 798 rows from 2008/10/09. Throw those out!
                if timeObj >= self.EndDate or timeObj < self.StartDate:
                    continue
                apri = [float(x) for x in line_cmpt[iprior:iprior+self.num_levels]]
                avgk = [float(x) for x in line_cmpt[iak:iak+self.num_levels]]

                # MK: there appear to be NaN's in the files
                if np.any(np.isnan(avgk)) or np.any(np.isinf(avgk)):
                    #sys.stderr.write('%s has NaNs or Infs in input\n'%fileName)
                    continue

                counter += 1
                # Add to the monthly dictionary
                ret_dict['lat_month'].append(lat)
                ret_dict['lon_month'].append(lon)
                ret_dict['time_month'].append(timeObj)
                ret_dict['tc_month'].append(tc)
                ret_dict['stc_month'].append(stc)
                ret_dict['apri_month'].append(apri)
                ret_dict['ak_month'].append(avgk)

            if self.split_period == 'm':
                print('Total obs this month till %s: %i'%(the_date.strftime("%d/%m/%Y"), counter))

        sort_order = np.argsort(ret_dict['time_month'])
        #sort_order = np.random.permutation(len(ret_dict['lat_month'])) # debug
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]
        ret_dict['time_month'] = np.array([d.timetuple()[:6] for d in ret_dict['time_month']], np.int16)

        ret_dict['samp_strat'] = self.samp_strat * np.ones(counter, np.int16)
        ret_dict['instr_num'] = self.instrument * np.ones(counter, np.int8)

        return ret_dict

    def readObservations_average(self, ymd_tuple):
        # Read all observations in year/month and return a dictionary
        ret_dict = defaultdict(list)
        if self.split_period == 'm':
            year, month = ymd_tuple
            days_in_month = calendar.monthrange(year, month)[1]
            day_range = list(range(1, days_in_month+1))
        elif self.split_period == 'd':
            year, month, day = ymd_tuple
            day_range = [day]
        counter = 0
        for day in day_range:
            the_date = datetime(year, month, day)
            if the_date < datetime(2010,12,2):
                iflag = 14
                isza = 4
                ilon = 1
                ilat = 0
                idate = 2
                itime = 3
                iprior = 21
                iak = 40
                itc = 19
                istc = 20
            else:
                iflag = 15
                isza = 4
                ilon = 1
                ilat = 0
                idate = 2
                itime = 3
                iprior = 22
                iak = 41
                itc = 20
                istc = 21
            fileName = os.path.join(self.input_folder, the_date.strftime(self.filename_pattern))
            if os.path.isfile(fileName):
                print('Open file %s'%fileName)
                with open(fileName,'r') as fid:
                    lines = fid.readlines()
                nlines = len(lines)
                print('# obs this day: ',nlines)
                count = defaultdict(int)   # number of observations within a 1x1 gridbox this day
                tc    = defaultdict(float) # total column observations
                stc   = defaultdict(float) # error in the total column observations
                apri  = defaultdict(list)  # apri profile
                ak    = defaultdict(list)  # averaging kernel
                timed = defaultdict(list)  # sampling times
                latl  = defaultdict(float) # latitude
                lonl  = defaultdict(float) # longitude
                for i,l in enumerate(lines):
                    its = l.split()
                    flag= int(its[iflag])
                    sza = float(its[isza])
                    lat = float(its[ilat])
                    lon = float(its[ilon])
                    # make the datetime object
                    MM   = int(its[idate][4:6])
                    dd   = int(its[idate][6:8])
                    time_in_day = '%6.6i'%(int(its[itime]))
                    hh   = int(time_in_day[:2])
                    min  = int(time_in_day[2:4])
                    ss   = int(time_in_day[4:6])
                    timeObject = datetime(year, MM, dd) + timedelta(hours=hh, minutes=min, seconds=ss)
                    # Check for flag, SZA, and whether observation is inside desired rectangle
                    if flag == 0 and sza < 90. \
                      and self.max_lon >= lon >= self.min_lon \
                      and self.max_lat >= lat >= self.min_lat \
                      and self.StartDate <= timeObj < self.EndDate:
                        # MetOp has local overpass times of 9:30 and 21:30, and we should be careful not to average the two
                        kkey = self.generate_key(lat,lon,timeObject)
                        count[kkey] += 1
                        timed[kkey].append(timeObject)
                        # The observation now
                        tc[kkey] += float(its[itc])
                        stc[kkey] += (float(its[istc])*float(its[itc]))**2
                        # The location
                        latl[kkey] += lat
                        lonl[kkey] += lon
                        # The prior profile
                        prior = np.zeros(self.num_levels, np.float64)
                        for i in range(iprior,iprior+self.num_levels):
                            prior[i-iprior] = float(its[i])
                        # mask layers with negative prior
                        prior = ma.masked_less(prior, 0.0)
                        apri[kkey].append(prior)
                        # The averaging kernel
                        avgk = np.zeros(self.num_levels, np.float64)
                        for i in range(iak,iak+self.num_levels):
                            avgk[i-iak] = float(its[i])
                        # MK: there appear to be NaN's in the files
                        if np.any(np.isnan(avgk)) or np.any(np.isinf(avgk)):
                            sys.stderr.write('%s has NaNs or Infs in input\n'%fileName)
                        ak[kkey].append(avgk)
                # finished reading the file, now average everything
                for key in count.keys():
                    avg_lat = latl[key]/count[key]
                    avg_lon = lonl[key]/count[key]
                    avg_time = sum(date2num(np.array(timed[key]), units='days since 0001-01-01 00:00:00', calendar='proleptic_gregorian'))/count[key]
                    avg_time = num2date(avg_time, units='days since 0001-01-01 00:00:00', calendar='proleptic_gregorian')
                    avg_tc = tc[key]/count[key]
                    avg_stc = sqrt(stc[key])/count[key]
                    avg_apri = average(np.array(apri[key]), axis=0)
                    avg_ak = average(np.array(ak[key]), axis=0)
                    # Increment month counter
                    counter += 1
                    # Add to the monthly dictionary
                    ret_dict['lat_month'].append(avg_lat)
                    ret_dict['lon_month'].append(avg_lon)
                    ret_dict['time_month'].append(avg_time)
                    ret_dict['tc_month'].append(avg_tc)
                    ret_dict['stc_month'].append(avg_stc)
                    ret_dict['apri_month'].append(avg_apri)
                    ret_dict['ak_month'].append(avg_ak)
                    ret_dict['nsamples'].append(count[key])
                print('Total obs this month till %s: %i'%(the_date.strftime("%d/%m/%Y"), counter))
        ret_dict['num_obs'].append(counter) # Has to be a bloody list
        return ret_dict

    def __call__(self):
        if self.split_period == 'm':
            ymd_tuple = self.StartDate.timetuple()[:2]
        elif self.split_period == 'd':
            ymd_tuple = self.StartDate.timetuple()[:3]
        else:
            sys.stderr.write("Invalid split period specified for satellite data\n")
            raise
        write_dict = self.readObservations(ymd_tuple)
        n_obs = len(write_dict['lat_month'])

        # maintain a dictionary of dimensions to write and variable shapes
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': n_obs}
        if n_obs  == 0:
            return

        self.SatObservation[self.tracer]['dimensions']['instruments'] = 1

        self.SatObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer]['file_attrs'] = { 'creation_time': datetime.now().strftime("%c") }

        self.SatObservation[self.tracer]['cdate'] = write_dict['time_month']
        self.SatObservation[self.tracer]['variable_shapes']['cdate'] = ('n_obs', 'idate')
        self.SatObservation[self.tracer]['variable_attrs']['cdate'] = [('description', 'Sounding date and time')]

        self.SatObservation[self.tracer]['latitude'] = write_dict['lat_month'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['latitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['latitude'] = [('unit', 'degrees north')]

        self.SatObservation[self.tracer]['longitude'] = write_dict['lon_month'].astype(np.float32)
        self.SatObservation[self.tracer]['variable_shapes']['longitude'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['lonitude'] = [('unit', 'degrees east')]

        self.SatObservation[self.tracer]['sampling_strategy'] = write_dict['samp_strat']
        self.SatObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['sampling_strategy'] = \
            [('description', 'sampling strategy, 3 => symmetric sampling, 2=> ndyn sampling, 1 => instantaneous sampling')]

        self.SatObservation[self.tracer]['instrument'] = write_dict['instr_num']
        self.SatObservation[self.tracer]['variable_shapes']['instrument'] = ('n_obs',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument'] = [('comment', 'instrument i corresponds to variables in group instrument_i')]

        self.SatObservation[self.tracer]['instrument_nums'] = np.array([self.instrument], np.int8)
        self.SatObservation[self.tracer]['variable_shapes']['instrument_nums'] = ('instruments',)
        self.SatObservation[self.tracer]['variable_attrs']['instrument_nums'] = [('comment', 'unique instrument numbers')]

        # The following variables are instrument-specific, and not really needed for the fortran code
        instr_grp = 'instrument_%02i'%self.instrument

        self.SatObservation[self.tracer][instr_grp] = {}
        self.SatObservation[self.tracer][instr_grp]['variable_shapes'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['variable_attrs'] = OrderedDict()
        self.SatObservation[self.tracer][instr_grp]['grp_attrs'] = {
            'instrument_name': 'IASI FORLI',
            'latitude_bin' : np.array([self.min_lat, self.max_lat], np.float32),
            'longitude_bin': np.array([self.min_lon, self.max_lon], np.float32)
            }
        self.SatObservation[self.tracer][instr_grp]['dimensions'] = {'n_levels': self.num_levels}
        self.SatObservation[self.tracer][instr_grp]['dimensions']['n_obs_instr'] = n_obs # because there is only one instrument

        self.SatObservation[self.tracer][instr_grp]['column_mixing'] = write_dict['tc_month'].astype(np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['column_mixing'] = \
            [('description', 'observed total column CO'), ('unit', 'molecules per square centimeter')]

        # Should we assimilate CO satellite data?
        assimilate = self.rcf.get('CO.satellite.assimilate.IASI', 'bool', default=True)
        if not assimilate:
            unassim_mdm = self.rcf.get('CO.satellite.unassimilate.mdm.IASI', 'float')

        if assimilate:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = write_dict['stc_month'].astype(np.float64)
        else:
            self.SatObservation[self.tracer][instr_grp]['sigma_column_mixing'] = unassim_mdm * np.ones(n_obs, np.float64)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['sigma_column_mixing'] = ('n_obs_instr',)
        self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'] = \
            [('description', 'error in observed total column CO'), ('unit', 'molecules per square centimeter')]
        if not assimilate:
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['sigma_column_mixing'].append(('comment', 'These data will not be assimilated'))

        self.SatObservation[self.tracer][instr_grp]['ak'] = write_dict['ak_month'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['ak'] = ('n_obs_instr', 'n_levels')

        self.SatObservation[self.tracer][instr_grp]['prior'] = write_dict['apri_month'].astype(np.float32)
        self.SatObservation[self.tracer][instr_grp]['variable_shapes']['prior'] = ('n_obs_instr', 'n_levels')

        if self.average_1x1_grid:
            self.SatObservation[self.tracer][instr_grp]['nsamples'] = write_dict['nsamples'].astype(np.int32)
            self.SatObservation[self.tracer][instr_grp]['variable_shapes']['nsamples'] = ('n_obs_instr',)
            self.SatObservation[self.tracer][instr_grp]['variable_attrs']['nsamples'] = \
                [('description', 'number of IASI soundings that were averaged to create this observation')]
