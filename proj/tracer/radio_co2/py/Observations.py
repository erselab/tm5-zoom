#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os, itertools, copy, calendar, pickle
import numpy as np
from datetime import datetime, timedelta
import dateutil.rrule as dr
from glob import glob
from collections import defaultdict, OrderedDict
from Utilities import checkDir
from scipy import interpolate

from Observations_base import Observations
from helper_functions import my_Dataset
from Observations_CO2 import ObsPack_OCO2_MIP_2019 as ObsPack_CO2
from Observations_CO2 import ObsPack_SB_Selection as ObsPack_SB
# Adding OCO2 obs
from Observations_CO2 import OCO2_Baker_Common

# import warnings
# warnings.filterwarnings(action='error', category=UserWarning)

class NoSatObs_D14C(Observations):

    def __init__(self, *args, **kwargs):
        super(NoSatObs_D14C, self).__init__(*args, **kwargs)
        self.tracer = 'C_D14C'

    def __call__(self):
        self.SatObservation[self.tracer]['dimensions'] = {'n_obs': 0}

class OCO2_Baker_Common_CO2_nat(OCO2_Baker_Common):

    def __init__(self, *args, **kwargs):
        super(OCO2_Baker_Common_CO2_nat, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_nat'

class OCO2_Baker_Common_CO2_ff(OCO2_Baker_Common):

    def __init__(self, *args, **kwargs):
        super(OCO2_Baker_Common_CO2_ff, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_ff'

class ObsPack_CO2_SB(ObsPack_SB):

    def __init__(self, *args, **kwargs):
        super(ObsPack_CO2_SB, self).__init__(*args, **kwargs)

    def copy_site_id_file(self):
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CO2_%s'%bname
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        # make symlink to CO2_nat_site_codes.dict
        point_dir = os.path.dirname(self.rcf.get('output.point.site_id.dict'))
        dst_file = os.path.join(point_dir, '%s_site_codes.dict'%self.tracer)
        if not os.path.isdir(point_dir):
            os.makedirs(point_dir)
        if os.path.exists(dst_file) or os.path.islink(dst_file):
            os.remove(dst_file)
        os.symlink(os.path.basename(self.site_id_save_file), dst_file)

class ObsPack_CO2_SB_nat(ObsPack_CO2_SB):

    def __init__(self, *args, **kwargs):
        super(ObsPack_CO2_SB_nat, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_nat'
        self.copy_site_id_file()

class ObsPack_CO2_SB_ff(ObsPack_CO2_SB):

    def __init__(self, *args, **kwargs):
        super(ObsPack_CO2_SB_ff, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_ff'
        self.copy_site_id_file()

class ObsPack_CO2_nat(ObsPack_CO2):

    def __init__(self, *args, **kwargs):
        super(ObsPack_CO2_nat, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_nat'

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CO2_%s'%bname
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        # make symlink to CO2_nat_site_codes.dict
        point_dir = os.path.dirname(self.rcf.get('output.point.site_id.dict'))
        dst_file = os.path.join(point_dir, '%s_site_codes.dict'%self.tracer)
        if not os.path.isdir(point_dir):
            os.makedirs(point_dir)
        if os.path.exists(dst_file) or os.path.islink(dst_file):
            os.remove(dst_file)
        os.symlink(os.path.basename(self.site_id_save_file), dst_file)

class ObsPack_CO2_ff(ObsPack_CO2):

    def __init__(self, *args, **kwargs):
        super(ObsPack_CO2_ff, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_ff'

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CO2_%s'%bname
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        # make symlink to CO2_ff_site_codes.dict
        point_dir = os.path.dirname(self.rcf.get('output.point.site_id.dict'))
        dst_file = os.path.join(point_dir, '%s_site_codes.dict'%self.tracer)
        if not os.path.isdir(point_dir):
            os.makedirs(point_dir)
        if os.path.exists(dst_file) or os.path.islink(dst_file):
            os.remove(dst_file)
        os.symlink(os.path.basename(self.site_id_save_file), dst_file)

class RadioCarbon_OSSE(Observations):
    """
    For performing a radiocarbon OSSE, we need a realistic set of 14C and 12C observations. We will do this by defining a set
    of sampling locations and types. For 14CO2, the types are 'flask', 'tower' and 'aircraft'. At flask sites, samples are taken
    weekly at the surface. At tower sites, samples are taken biweekly at the surface (or at the highest intake point of a tall
    tower). At aircraft sites, samples are taken weekly at three altitudes. For 12CO2, there are 'flask', 'aircraft' and
    'in situ' sites. At in situ sites, samples are taken twice a day, every day, at 1200 and 1500 (0000 and 0300 for mountaintop
    sites). At flask sites, samples are taken once a week. At aircraft sites, samples are taken at nine altitudes, once a week.

    This class defines some routines that are common to both 12C and 14C sampling.
    """
    def __init__(self, *args, **kwargs):
        super(RadioCarbon_OSSE, self).__init__(*args, **kwargs)
        # We need to populate self.station_name_dict, self.station_name_list and self.station_coords from the station list
        # file. For normal inversions, it's the other way, since the station list file is created dynamically when the
        # observations are assembled. Here, we need to have that at the beginning.
        station_file_name = self.rcf.get('input.station.filename')
        self.getStationList(station_file_name)

    def manufactureAircraft(self, site_code, sampling_alts, sampling_errors, tagged_alts=[]):
        try:
            station_id = self.station_name_list.index((site_code, 'AR')) + 1
        except ValueError:
            raise KeyError('site %s is not listed as an AR site'%site_code)

        tagged_indices = list(range(len(tagged_alts)))

        if station_id not in self.site_id_dict:
            self.site_id_dict[station_id] = {'type': 'AR', 'code': site_code}
            self.site_id_dict[station_id].update(self.station_lookup_dict[site_code])

        # What is 13:30 LST in UTC?
        lon = self.station_lookup_dict[site_code]['lon']
        lat = self.station_lookup_dict[site_code]['lat']
        local_dt = timedelta(hours=13, minutes=30) - timedelta(hours=lon/15.0)
        # All sampling dates
        end_date = self.EndDate - timedelta(seconds=1)
        all_dates = list(dr.rrule(dr.WEEKLY, byweekday=dr.WE, dtstart=self.StartDate+local_dt, until=end_date))

        ret_dict = defaultdict(list)
        for t in all_dates:
            for i_alt, (alt, err) in enumerate(zip(sampling_alts, sampling_errors)):
                ret_dict['time'].append(t)
                ret_dict['lat'].append(lat)
                ret_dict['lon'].append(lon)
                ret_dict['alt'].append(alt)
                ret_dict['mix_err'].append(err)

                if alt in tagged_alts:
                    i_tag = tagged_alts.index(alt)
                    site_type = 'A%1i'%(i_tag+1)
                    this_station_id = station_id + 1000 * (i_tag+1)
                    #print 'station id for %s is %i, i_tag for %i is %i, therefore this_station_id is %i'%\
                        #(site_code, station_id, i_tag, alt, this_station_id)
                    if this_station_id not in self.site_id_dict:
                        self.site_id_dict[this_station_id] = {'type': site_type, 'code': site_code}
                        temp_dict = copy.deepcopy(self.station_lookup_dict[site_code])
                        temp_dict['alt'] = alt
                        station_name = '%s (C14 level %i)'%(temp_dict['name'], i_tag+1)
                        temp_dict['name'] = station_name
                        self.site_id_dict[this_station_id].update(temp_dict)

                        self.station_name_dict[(site_code, site_type)] = station_name
                        self.station_coords[(site_code, site_type)] = {'lat': lat, 'lon': lon, 'alt': alt}

                    ret_dict['station_id'].append(this_station_id)

                else:
                    ret_dict['station_id'].append(station_id)

        return ret_dict

    def manufactureCruise(self, cruise, isotope):
        # cruises are once a month, one sample per day
        # 'cruise' is a site code such as 'POC', 'isotope' is either 'c12' or 'c14'
        cruise_lats = [float(l) for l in self.rcf.get('radiocarbon.%s.cruise.%s.lats'%(isotope, cruise)).split()]
        cruise_lons = [float(l) for l in self.rcf.get('radiocarbon.%s.cruise.%s.lons'%(isotope, cruise)).split()]
        local_dt = timedelta(hours=13, minutes=30) - timedelta(hours=np.average(cruise_lons)/15.0)
        month_days = list(range(1, len(cruise_lats)+1))
        end_date = self.EndDate - timedelta(seconds=1)
        all_dates = list(dr.rrule(dr.MONTHLY, bymonthday=month_days, dtstart=self.StartDate+local_dt, until=end_date))

        cruise_lats = itertools.cycle(cruise_lats)
        cruise_lons = itertools.cycle(cruise_lons)
        self.cruise_station_id = self.cruise_station_id - 1

        ret_dict = defaultdict(list)
        for t in all_dates:
            ret_dict['time'].append(t)
            lat = next(cruise_lats)
            lon = next(cruise_lons)
            ret_dict['lat'].append(lat)
            ret_dict['lon'].append(lon)
            ret_dict['alt'].append(20.0)
            ret_dict['mix_err'].append(self.background_error)
            ret_dict['station_id'].append(self.cruise_station_id)

        return ret_dict

    def copyOutputToInput(self):
        """
        The generic copyOutputToInput from the base class does not work for radiocarbon, because total CO2 observations are
        constructed by adding the tracers CO2_nat and CO2_ff. So this redefines that method for this specific OSSE.
        """
        if not self.rcf.get('output.point', 'bool'):
            return

        track_dir = self.putDateString(self.rcf.get('output.dir'))
        track_dir = os.path.join(track_dir, 'point')
        all_track_files = glob(os.path.join(track_dir, 'point_output*.nc4'))
        input_dir = self.rcf.get('output.point.input.dir')
        for track_file in sorted(all_track_files):
            bname = os.path.basename(track_file)
            bname = bname.replace('output', 'input')
            input_file = os.path.join(input_dir, bname)

            with my_Dataset(input_file, 'a') as fid_i, my_Dataset(track_file, 'r') as fid_o:

                # First, deal with total CO2 = CO2_nat + CO2_ff
                for tracer in ['CO2_nat', 'CO2_ff']:
                    if tracer in fid_i.groups:
                        in_mix = fid_i.groups[tracer].variables['mixing_ratio'][:]
                        n_obs = 0

                        for region in fid_o.groups:
                            ipos = fid_o.groups[region].groups[tracer].variables['id'][:] - 1
                            out_mix = fid_o.groups[region].groups['CO2_nat'].variables['mixing_ratio'][:] + \
                                fid_o.groups[region].groups['CO2_ff'].variables['mixing_ratio'][:]
                            in_mix[ipos] = out_mix
                            n_obs += len(fid_o.groups[region].groups[tracer].dimensions['samples'])

                        fid_i.groups[tracer].variables['mixing_ratio'][:] = in_mix
                        # check if total number of obs match
                        if n_obs != len(fid_i.groups[tracer].dimensions['id']):
                            # Figure out which observations are not in the output file
                            ids_in_op = []

                            for region in fid_o.groups:
                                ipos = fid_o.groups[region].groups[tracer].variables['id'][:]
                                ids_in_op.extend(ipos)
                            ids_in_ip = fid_i.groups[tracer].variables['id'][:]
                            set_diff = np.setdiff1d(ids_in_ip, ids_in_op)

                            if len(set_diff) > 0:
                                print("For tracer %s, the following samples are in the input but not in the output"%tracer)
                                print(set_diff)
                            set_diff = np.setdiff1d(ids_in_op, ids_in_ip)
                            if len(set_diff) > 0:
                                print("For tracer %s, the following samples are in the output but not in the input"%tracer)
                                print(set_diff)

                            print("=========================")
                            print("Number of observations in %s = %i"%(os.path.basename(track_file), n_obs))
                            print("Number of observations in %s = %i"%(os.path.basename(input_file), len(fid_i.groups[tracer].dimensions['id'])))
                            print("=========================")

                # Now C.D
                tracer = 'C_D14C'
                if tracer in fid_i.groups:
                    in_mix = fid_i.groups[tracer].variables['mixing_ratio'][:]
                    n_obs = 0
                    for region in fid_o.groups:
                        if tracer in fid_o.groups[region].groups:
                            ipos = fid_o.groups[region].groups[tracer].variables['id'][:] - 1
                            out_mix = fid_o.groups[region].groups[tracer].variables['mixing_ratio'][:]
                            in_mix[ipos] = out_mix
                            n_obs += len(fid_o.groups[region].groups[tracer].dimensions['samples'])
                    fid_i.groups[tracer].variables['mixing_ratio'][:] = in_mix
                    # check if total number of obs match
                    if n_obs != len(fid_i.groups[tracer].dimensions['id']):
                        print("=========================")
                        print("Number of observations in %s = %i"%(os.path.basename(track_file), n_obs))
                        print("Number of observations in %s = %i"%(os.path.basename(input_file), len(fid_i.groups[tracer].dimensions['id'])))
                        print("=========================")

                setattr(fid_i, 'obs_simulated', 1)

            print("%s done"%os.path.basename(input_file))

    def SplitIntoDailyFiles(self):
        """
        Because of the way NRC5000 observations are produced, they cannot be produced in daily files. This routine takes a single
        file and splits it into daily files.
        """
        dir_name = self.rcf.get('output.point.input.dir')
        input_file = os.path.join(dir_name, 'point_input.nc4')
        output_file_pattern = os.path.join(dir_name, 'point_input_%Y%m%d.nc4')

        with my_Dataset(input_file, 'r') as ifid:

            # first read all the dates and times for all tracers
            tracer_dates = {}
            for tracer in self.species:
                tracer_dates[tracer] = ifid.groups[tracer].variables['date_components'][:]

            cur_date = self.StartDate
            while cur_date < self.EndDate:

                # check if there are any obs for this date for any tracer
                obs_thisday = {}
                obs_thisday_all_tracer = 0
                for tracer in self.species:
                    obs_thisday[tracer] = np.logical_and.reduce((
                        tracer_dates[tracer][:,0] == cur_date.year,
                        tracer_dates[tracer][:,1] == cur_date.month,
                        tracer_dates[tracer][:,2] == cur_date.day,
                        ))
                    obs_thisday_all_tracer = obs_thisday_all_tracer + obs_thisday[tracer].sum()

                if obs_thisday_all_tracer == 0:
                    cur_date += timedelta(days=1)
                    continue

                # we know now that at least one tracer has at least one obs on this day
                output_file = cur_date.strftime(output_file_pattern)
                with my_Dataset(output_file, 'w') as ofid:
                    ofid.createDimension('idate', 6)

                    for tracer in self.species:
                        if obs_thisday[tracer].sum() == 0:
                            continue

                        igid = ifid.groups[tracer]
                        ogid = ofid.createGroup(tracer)

                        ogid.createDimension('id', obs_thisday[tracer].sum())

                        for var_name, var_value in igid.variables.items():
                            v = ogid.createVariable(var_name, var_value.dtype, var_value.dimensions)
                            v[:] = var_value[:][obs_thisday[tracer]]

                        # This is OK for all variables, except 'id', which is supposed to go from 1 to n_obs for each tracer for each file
                        id_thisday = np.arange(1, obs_thisday[tracer].sum()+1, dtype=np.int32)
                        ogid.variables['id'][:] = id_thisday

                cur_date += timedelta(days=1)

class C12_OSSE_nat(RadioCarbon_OSSE):
    """
    For the OSSE, there are the following types of sites:

    (1) In situ sites, where there is an in situ CO2 analyzer. At these sites, two samples are taken per day, three hours
        apart, every day. The samples are at 12:30 and 15:30 LST for low altitude sites, and 00:30 and 03:30 LST for high
        altitude sites. These sites are identified by the rc key 'radiocarbon.c12.continuous.sites'.
    (2) Bi-weekly sites. These are surface flask sites, where two samples are taken every week. The samples are taken on
        Mondays and Thursdays, either at 13:30 LST or 01:30 LST, depending on altitude. These sites are identified by the
        rc key 'radiocarbon.c12.biweekly.sites'.
    (3) Weekly sites. Same as bi-weekly sites, except that samples are weekly, every Wednesday. This includes all sites in
        the 'stationlist' file ('input.station.filename') which are not in (1) or (2) above.
    (4) Aircraft sites. At aircraft sites, a profile is sampled at 13:30 LST every Wednesday. The list of aircraft sites is
        given by the rc key 'radiocarbon.c12.aircraft.sites'. For each aircraft site, a list of sampling heights is given
        in the rc file. The 'model data mismatch' is determined by altitude for each aircraft profile.
    (5) Cruises. These happen once a month, last between 10 and 14 days, and take one sample per day. The list of cruises
        is given by the rc key 'radiocarbon.c12.cruises'. For each cruise, a list of lats and lons to sample are given in
        the rc file. The protocol is that on the first of each month, a sample is taken at the first lat/lon location, at
        the second lat/lon location on the second of each month, and so on. So if there are 10 lat/lon locations specified
        for a cruise, there will be samples on the first ten days of each month.
    """
    def __init__(self, *args, **kwargs):
        super(C12_OSSE_nat, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_nat'
        self.insitu_sites = self.rcf.get('radiocarbon.c12.continuous.sites').split()
        self.aircraft_sites = self.rcf.get('radiocarbon.c12.aircraft.sites').split()
        self.biweekly_sites = self.rcf.get('radiocarbon.c12.biweekly.sites').split()
        #only_aircraft_sites = self.rcf.get('radiocarbon.c12.aircraft.noflask').split()
        # All sites in the station list file which are not (a) in situ, (b) bi-weekly, (c) in the 'only aircraft' list
        # are surface flask sites, to be sampled weekly. Also exclude aircraft sites, which are denoted 'AR', 'A1', 'A2' and 'A3'.
        all_sites = set([s[0] for s in self.station_name_list if s[1] not in ['AR', 'A1', 'A2', 'A3']])
        self.weekly_sites = all_sites - set(self.insitu_sites) - set(self.biweekly_sites) # - set(only_aircraft_sites)
        self.weekly_sites = list(self.weekly_sites)
        self.nighttime_sampling_sites = self.rcf.get('radiocarbon.nighsample.sites').split()
        # Create a lookup table to go from site code to lat/lon/alt
        self.station_lookup_dict = {}
        for stat_id, stat_type in self.station_name_list:
            self.station_lookup_dict[stat_id] = self.station_coords[(stat_id, stat_type)]
            self.station_lookup_dict[stat_id]['name'] = self.station_name_dict[(stat_id, stat_type)]
        all_stations = self.insitu_sites + self.aircraft_sites + self.biweekly_sites + self.weekly_sites
        for stat_code in all_stations:
            if stat_code not in self.station_lookup_dict:
                sys.stderr.write('Station code %s not present in my list of stations\n'%stat_code)
        self.sampling_strategy = self.rcf.get('radiocarbon.c12.sampling.strategy', 'int')
        # The sampling error varies by site type. For aircraft samples, it also varies by sampling altitude.
        sampling_err_line = self.rcf.get('radiocarbon.c12.airc.sampling.error').split(';')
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
        # For surface sites, background sites get a certain error, all other sites get a larger error
        self.background_sites = self.rcf.get('radiocarbon.c12.background.sites').split()
        self.background_error = self.rcf.get('radiocarbon.c12.background.error', 'float')
        self.default_mixing_error = self.rcf.get('radiocarbon.c12.default.error', 'float')
        # Now the dummy variables
        self.dummy_mixing = self.rcf.get('radiocarbon.c12.dummy.mixing', 'float')
        self.site_id_dict = {} # Translation from site_id to station type/code/name
        # What are the cruises?
        self.cruises = self.rcf.get('radiocarbon.c12.cruises').split()
        self.cruise_station_id = 0

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CO2_%s'%bname
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        # make symlink to CO2_ff_site_codes.dict
        point_dir = os.path.dirname(self.rcf.get('output.point.site_id.dict'))
        dst_file = os.path.join(point_dir, '%s_site_codes.dict'%self.tracer)
        if not os.path.isdir(point_dir):
            os.makedirs(point_dir)
        if os.path.exists(dst_file):
            os.remove(dst_file)
        os.symlink(os.path.basename(self.site_id_save_file), dst_file)

    def manufactureSurface(self, site_code):
        # Get the numerical site ID first
        possible_site_types = ['FM', 'TM', 'CM', 'SH'] # 'SH' is for shipboard sites such as DRP which are nonetheless very local
        found_site = False
        for obs_type in possible_site_types:
            tup = (site_code, obs_type)
            if tup in self.station_name_list:
                station_id = self.station_name_list.index(tup) + 1
                found_site = True
                break

        if not found_site:
            raise KeyError('Site/obs type for site %s could not be determined'%site_code)

        if station_id not in self.site_id_dict:
            self.site_id_dict[station_id] = {'type': obs_type, 'code': site_code}
            self.site_id_dict[station_id].update(self.station_lookup_dict[site_code])

        # What is local sampling time?
        lat = self.station_lookup_dict[site_code]['lat']
        alt = self.station_lookup_dict[site_code]['alt']
        lon = self.station_lookup_dict[site_code]['lon']
        if site_code in self.nighttime_sampling_sites:
            local_dt = timedelta(hours=1, minutes=30) - timedelta(hours=lon/15.0)
        else:
            local_dt = timedelta(hours=13, minutes=30) - timedelta(hours=lon/15.0)

        # The above only applies to weekly and biweekly sites. At sites with in situ analyzers, we have two samples per day, one
        # at 12:30 LST, the other at 15:30 LST. Or their nighttime counterparts, for high altitude sites.
        if site_code in self.insitu_sites:
            if site_code in self.nighttime_sampling_sites:
                lst_1 = timedelta(hours=0, minutes=30) - timedelta(hours=lon/15.0)
                lst_2 = timedelta(hours=3, minutes=30) - timedelta(hours=lon/15.0)
            else:
                lst_1 = timedelta(hours=12, minutes=30) - timedelta(hours=lon/15.0)
                lst_2 = timedelta(hours=15, minutes=30) - timedelta(hours=lon/15.0)

        # All sampling dates
        end_date = self.EndDate - timedelta(seconds=1)
        if site_code in self.insitu_sites:
            hour_1 = (self.StartDate+lst_1).hour
            hour_2 = (self.StartDate+lst_2).hour
            all_dates = list(dr.rrule(dr.DAILY, byhour=[hour_1, hour_2], dtstart=self.StartDate+lst_1, until=end_date))
        elif site_code in self.biweekly_sites:
            all_dates = list(dr.rrule(dr.WEEKLY, byweekday=[dr.MO, dr.TH], dtstart=self.StartDate+local_dt, until=end_date))
        elif site_code in self.weekly_sites:
            all_dates = list(dr.rrule(dr.WEEKLY, byweekday=dr.WE, dtstart=self.StartDate+local_dt, until=end_date))

        # sampling error
        if site_code in self.background_sites:
            sampling_err = self.background_error
        else:
            sampling_err = self.default_mixing_error

        ret_dict = defaultdict(list)
        for t in all_dates:
            ret_dict['time'].append(t)
            ret_dict['lat'].append(lat)
            ret_dict['lon'].append(lon)
            ret_dict['alt'].append(alt)
            ret_dict['mix_err'].append(sampling_err)
            ret_dict['station_id'].append(station_id)

        return ret_dict

    def createObservations(self):
        ret_dict = defaultdict(list)

        for site_code in self.cruises:
            data_dict = self.manufactureCruise(site_code, 'c12')
            for key, value in data_dict.items():
                ret_dict[key].extend(value)

        for site_code in self.weekly_sites + self.biweekly_sites + self.insitu_sites:
            data_dict = self.manufactureSurface(site_code)
            for key, value in data_dict.items():
                ret_dict[key].extend(value)

        for site_code in self.aircraft_sites:
            # Get the sampling altitudes, in case they're specified in the rc file
            key_name = 'radiocarbon.c12.sampling.alts.%s'%site_code
            sampling_alts = [int(float(a)*0.3048) for a in self.rcf.get(key_name).split()] # convert from feet to meters, then take integer
            sampling_errors = np.zeros_like(sampling_alts)
            for i, a in enumerate(sampling_alts):
                alt_idx = self.sampling_error_height.searchsorted(a)
                sampling_errors[i] = self.sampling_error_mag[alt_idx]

            # Are any of the sampling alts in the C14 sampling alts?
            try:
                key_name = 'radiocarbon.c14.sampling.alts.%s'%site_code
                tagged_alts = [int(float(a)*0.3048) for a in self.rcf.get(key_name).split()] # convert from feet to meters, then take integer
            except KeyError:
                tagged_alts = []
            data_dict = self.manufactureAircraft(site_code, sampling_alts, sampling_errors, tagged_alts=tagged_alts)
            for key, value in data_dict.items():
                ret_dict[key].extend(value)

        # Sort by time
        sort_order = np.argsort(ret_dict['time'])
        for key, value in ret_dict.items():
            ret_dict[key] = np.array(value)[sort_order]

        # Write out the station ID <--> Site mapping to a file
        out_file = self.site_id_save_file
        checkDir(out_file)
        with open(out_file, 'wb') as fid:
            pickle.dump(self.site_id_dict, fid, pickle.HIGHEST_PROTOCOL)

        return ret_dict

    def __call__(self):
        data_dict = self.createObservations()
        n_obs = len(data_dict['lat'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = data_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = data_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = data_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = self.dummy_mixing * np.ones(n_obs, np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio_error'] = data_dict['mix_err'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in data_dict['time']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = self.sampling_strategy * np.ones(n_obs, np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = data_dict['station_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

class C12_OSSE_ff(C12_OSSE_nat):

    def __init__(self, *args, **kwargs):
        super(C12_OSSE_ff, self).__init__(*args, **kwargs)
        self.tracer = 'CO2_ff'
        self.site_id_dict = {} # Translation from site_id to station type/code/name

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CO2_%s'%bname
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        # make symlink to CO2_ff_site_codes.dict
        point_dir = os.path.dirname(self.rcf.get('output.point.site_id.dict'))
        dst_file = os.path.join(point_dir, '%s_site_codes.dict'%self.tracer)
        if not os.path.isdir(point_dir):
            os.makedirs(point_dir)
        if os.path.exists(dst_file):
            os.remove(dst_file)
        os.symlink(os.path.basename(self.site_id_save_file), dst_file)

class D14C_OSSE(RadioCarbon_OSSE):
    """
    For performing a radiocarbon OSSE, we need to have a realistic set of 14C observations. We will do this by defining a set
    of tower, flask and aircraft sites. To be realistic, whenever we have a C14 sample, we should have a corresponding CO2
    sample. That is, the C14 sampling points should be a subset of the CO2 sampling points.

    (1) At the tower sites, we will sample twice a week, Mondays and Thursdays, either at 15:30 LST or 3:30 LST.
    (2) At the flask sites, we will sample once a week, Wednesdays, at 13:30 LST or 1:30 LST.
    (3) At the aircraft sites, we will sample once a week (Wednesdays) at 13:30 LST, at altitudes specified per site.
    """
    def __init__(self, *args, **kwargs):
        super(D14C_OSSE, self).__init__(*args, **kwargs)
        self.tracer = 'C_D14C'
        self.flask_sites = self.rcf.get('radiocarbon.c14.flask.sites').split()
        self.tower_sites = self.rcf.get('radiocarbon.c14.tower.sites').split()
        self.aircraft_sites = self.rcf.get('radiocarbon.c14.aircraft.sites').split()
        self.c12_insitu_sites = self.rcf.get('radiocarbon.c12.continuous.sites').split() # we need it to distinguish between sites where the sampling is at 15:30 and 13:30
        # Create a lookup table to go from site code to lat/lon/alt
        self.station_lookup_dict = {}
        for stat_id, stat_type in self.station_name_list:
            self.station_lookup_dict[stat_id] = self.station_coords[(stat_id, stat_type)]
            self.station_lookup_dict[stat_id]['name'] = self.station_name_dict[(stat_id, stat_type)]
        all_stations = self.flask_sites + self.tower_sites + self.aircraft_sites
        for stat_code in all_stations:
            if stat_code not in self.station_lookup_dict:
                sys.stderr.write('Station code %s not present in my list of stations\n'%stat_code)
        self.sampling_strategy = self.rcf.get('radiocarbon.c14.sampling.strategy', 'int')
        self.mixing_error = self.rcf.get('radiocarbon.c14.sampling.error', 'float')
        self.background_error = self.rcf.get('radiocarbon.c12.background.error', 'float') # needed for manufactureCruise
        self.dummy_mixing = self.rcf.get('radiocarbon.c14.dummy.mixing', 'float')
        self.site_id_dict = {} # Translation from site_id to station type/code/name
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        self.nighttime_sampling_sites = self.rcf.get('radiocarbon.nighsample.sites').split()
        # What are the cruises?
        self.cruises = self.rcf.get('radiocarbon.c14.cruises', default='').split()
        self.cruise_station_id = 0

    def manufactureSurface(self, site_code, site_type):
        # Get the numerical site ID first
        possible_site_types = ['FM', 'TM', 'CM', 'SH'] # 'SH' is for shipboard sites such as DRP which are nonetheless very local
        found_site = False
        for obs_type in possible_site_types:
            tup = (site_code, obs_type)
            if tup in self.station_name_list:
                station_id = self.station_name_list.index(tup) + 1
                found_site = True
                break

        if not found_site:
            raise KeyError('Site/obs type for site %s could not be determined'%site_code)

        if station_id not in self.site_id_dict:
            self.site_id_dict[station_id] = {'type': obs_type, 'code': site_code}
            self.site_id_dict[station_id].update(self.station_lookup_dict[site_code])

        # If station is high up, sample at 1:30 LST. Else, sample at 13:30 LST.
        lat = self.station_lookup_dict[site_code]['lat']
        alt = self.station_lookup_dict[site_code]['alt']
        lon = self.station_lookup_dict[site_code]['lon']
        if site_code in self.nighttime_sampling_sites:
            if site_code in self.c12_insitu_sites:
                local_dt = timedelta(hours=3, minutes=30) - timedelta(hours=lon/15.0)
            else:
                local_dt = timedelta(hours=1, minutes=30) - timedelta(hours=lon/15.0)
        else:
            if site_code in self.c12_insitu_sites:
                local_dt = timedelta(hours=15, minutes=30) - timedelta(hours=lon/15.0)
            else:
                local_dt = timedelta(hours=13, minutes=30) - timedelta(hours=lon/15.0)
        # All sampling dates
        end_date = self.EndDate - timedelta(seconds=1)
        if site_type == 'tower':
            all_dates = list(dr.rrule(dr.WEEKLY, byweekday=[dr.MO, dr.TH], dtstart=self.StartDate+local_dt, until=end_date))
        elif site_type == 'flask':
            all_dates = list(dr.rrule(dr.WEEKLY, byweekday=dr.WE, dtstart=self.StartDate+local_dt, until=end_date))
        else:
            raise ValueError('site_type must be either tower or flask')

        ret_dict = defaultdict(list)
        for t in all_dates:
            ret_dict['time'].append(t)
            ret_dict['lat'].append(lat)
            ret_dict['lon'].append(lon)
            ret_dict['alt'].append(alt)
            ret_dict['mix_err'].append(self.mixing_error)
            ret_dict['station_id'].append(station_id)

        return ret_dict

    def createObservations(self):
        ret_dict = defaultdict(list)

        for site_code in self.cruises:
            data_dict = self.manufactureCruise(site_code, 'c14')
            for key, value in data_dict.items():
                ret_dict[key].extend(value)

        for site_code in self.flask_sites:
            data_dict = self.manufactureSurface(site_code, 'flask')
            for key, value in data_dict.items():
                ret_dict[key].extend(value)

        for site_code in self.tower_sites:
            data_dict = self.manufactureSurface(site_code, 'tower')
            for key, value in data_dict.items():
                ret_dict[key].extend(value)

        for site_code in self.aircraft_sites:
            # Get the sampling altitudes, in case they're specified in the rc file
            key_name = 'radiocarbon.c14.sampling.alts.%s'%site_code
            sampling_alts = [int(float(a)*0.3048) for a in self.rcf.get(key_name).split()] # convert from feet to meters, then take integer
            sampling_errors = self.mixing_error * np.ones_like(sampling_alts)
            data_dict = self.manufactureAircraft(site_code, sampling_alts, sampling_errors, tagged_alts=sampling_alts)
            for key, value in data_dict.items():
                ret_dict[key].extend(value)

        # Sort by time
        sort_order = np.argsort(ret_dict['time'])
        for key, value in ret_dict.items():
            ret_dict[key] = np.array(value)[sort_order]

        # Write out the station ID <--> Site mapping to a file
        out_file = self.site_id_save_file
        checkDir(out_file)
        with open(out_file, 'wb') as fid:
            pickle.dump(self.site_id_dict, fid, pickle.HIGHEST_PROTOCOL)

        return ret_dict

    def __call__(self):
        data_dict = self.createObservations()
        n_obs = len(data_dict['lat'])

        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = np.arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = data_dict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = data_dict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = data_dict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = self.dummy_mixing * np.ones(n_obs, np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio_error'] = data_dict['mix_err'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['Del_14co2'] = self.dummy_mixing * np.ones(n_obs, np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['Del_14co2'] = ('id',)

        self.PointObservation[self.tracer]['co2'] = self.dummy_mixing * np.ones(n_obs, np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['co2'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = np.array([d.timetuple()[:6] for d in data_dict['time']], np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = self.sampling_strategy * np.ones(n_obs, np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = data_dict['station_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        self.writeStationFile()

    def writeStationFile(self):
        # Create the lines first
        write_lines = [' ID     LAT     LON     ALT TP STATION NAME\n']
        for (stat_id, stat_type), stat_coords in self.station_coords.items():
            stat_name = self.station_name_dict[(stat_id, stat_type)]
            line = '%3s %7.2f %7.2f %7.1f %2s %s\n'%\
                (stat_id.upper(), stat_coords['lat'], stat_coords['lon'], stat_coords['alt'], stat_type, stat_name)
            write_lines.append(line)

        file_name = self.rcf.get('output.station.timeseries.filename')
        with open(file_name, 'w') as fid:
            fid.writelines(write_lines)

class D14C_multi_lab(Observations):

    def __init__(self, *args, **kwargs):
        super(D14C_multi_lab, self).__init__(*args, **kwargs)
        self.tracer = 'C_D14C'

        self.site_id_dict = {} # Translation from site_id to station type/code/name
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        # Are there sites for which we need to exclude late summer observations?
        exclude_summer_sites = self.rcf.get('co2c14.sites.exclude.summer', default='').split()
        self.summer_month = {}
        for site_code in exclude_summer_sites:
            start_time = [int(s) for s in self.rcf.get('co2c14.%s.summer.start'%site_code).split()] # (month day) tuple
            end_time = [int(s) for s in self.rcf.get('co2c14.%s.summer.end'%site_code).split()] # (month, day) tuple
            self.summer_month[site_code] = {'start': start_time, 'end': end_time}

        # Are there sites for which we need to exclude obs at certain local times? E.g., unfiltered MWO
        local_time_filtered_sites = self.rcf.get('co2c14.sites.filter.local_time', default='').split()
        self.accepted_local_times = {}
        for site_code in local_time_filtered_sites:
            key_name = 'co2c14.%s.local_time.hours'%site_code
            self.accepted_local_times[site_code] = [int(s) for s in self.rcf.get(key_name).split()]

        # The site IDs have to match between CO2 and CD14C, so we will use the CO2 site ID file
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CO2_%s'%bname
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)

        # make symlink to CO2_ff_site_codes.dict
        point_dir = os.path.dirname(self.rcf.get('output.point.site_id.dict'))
        dst_file = os.path.join(point_dir, '%s_site_codes.dict'%self.tracer)
        if not os.path.isdir(point_dir):
            os.makedirs(point_dir)
        if os.path.exists(dst_file):
            os.remove(dst_file)
        os.symlink(os.path.basename(self.site_id_save_file), dst_file)

        self.local_site_dict = {}

    def create_site_lookup(self, **kwargs):
        new_site_dict = kwargs['new_site_dict'] if 'new_site_dict' in kwargs else True

        if not os.path.exists(self.site_id_save_file):
            raise RuntimeError('Must process CO2 obs first, otherwise the site ID file will not exist')
        site_id_dict = self.Load_prev_site_ids()

        if new_site_dict:
            self.missing_stations_id = {'latest': -1}
        else:
            self.missing_stations_id = {'latest': min(site_id_dict.keys())-1}

        self.site_tuple_to_id = {}
        for sid, site_data in site_id_dict.items():
            site_code, lab = site_data['code'].split('.')
            site_type = site_data['type']
            self.site_tuple_to_id[(site_code, site_type)] = sid

        self.site_tuple_to_coord = {}
        for sid, site_data in site_id_dict.items():
            if not site_data['static']:
                continue
            site_code, lab = site_data['code'].split('.')
            site_type = site_data['type']
            self.site_tuple_to_coord[(site_code, site_type)] = {
                'lat': site_data['latitude'],
                'lon': site_data['longitude'],
                'alt': site_data['altitude'],
                }

        self.station_dict = site_id_dict

    def Parse_CCGG(self, file_name, site_type):
        ret_dict = {}

        data = np.genfromtxt(file_name, usecols=(0,1,2,3,4,5,6,9,10,11,12,15,19),
            dtype=[
                ('site', '|S3'), ('year', '<i4'), ('month', '<i4'), ('day', '<i4'), ('hour', '<i4'), ('minute', '<i4'), ('second', '<i4'),
                ('lat', '<f8'), ('lon', '<f8'), ('alt', '<f8'), ('event_num', '<i4'), ('co2', '<f8'), ('co2c14', '<f8'),
                ],
            )

        utc_dates = np.array([datetime(x['year'], x['month'], x['day'], x['hour'], x['minute'], x['second']) for x in data])
        idx = np.logical_and(utc_dates >= self.StartTime, utc_dates < self.EndTime)

        if idx.sum() == 0: # there are no obs within our time window
            return ret_dict

        data = data[idx]
        utc_dates = utc_dates[idx]

        idx = np.zeros(idx.sum(), 'bool')
        idx[:] = True

        station_id_array = np.ones(len(idx), np.int32)

        sites_to_exclude = [s.upper() for s in self.rcf.get('co2c14.%s.exclude.sites'%site_type, default='').split()]

        all_sites = np.unique(data['site'])
        for site in all_sites:
            site_idx = (data['site'] == site)
            site_valid = np.zeros(site_idx.sum(), 'bool')
            site_valid[:] = True

            if site in sites_to_exclude:
                site_valid[:] = False

            for var_name in data.dtype.names:
                key_name = 'co2c14.%s.%s.%s_min'%(site_type, site.lower(), var_name)
                if key_name in self.rcf:
                    var_min = self.rcf.get(key_name, 'float')
                    site_valid = np.logical_and(site_valid, data[var_name][site_idx] >= var_min)

                    invalid_obs = (data[var_name][site_idx] < var_min).sum()
                    if invalid_obs > 0:
                        print('  %i obs at site %s rejected because of %s_min cutoff'%(invalid_obs, site, var_name))

                key_name = 'co2c14.%s.%s.%s_max'%(site_type, site.lower(), var_name)
                if key_name in self.rcf:
                    var_max = self.rcf.get(key_name, 'float')
                    site_valid = np.logical_and(site_valid, data[var_name][site_idx] <= var_max)

                    invalid_obs = (data[var_name][site_idx] > var_max).sum()
                    if invalid_obs > 0:
                        print('  %i obs at site %s rejected because of %s_max cutoff'%(invalid_obs, site, var_name))

            if site.lower() in self.summer_month:
                # self.summer_month[site]['start'] and self.summer_month[site]['end'] are (month,day) tuples
                start_date = datetime( *( [2000] + self.summer_month[site.lower()]['start'] ) )
                end_date   = datetime( *( [2000] + self.summer_month[site.lower()]['end'] ) )
                utc_dates_2000 = np.array([datetime(2000, x['month'], x['day'], x['hour'], x['minute'], x['second']) for x in data[site_idx]])
                outside_summer = np.logical_or(utc_dates_2000 < start_date, utc_dates_2000 > end_date)
                site_valid = np.logical_and(site_valid, outside_summer)

                invalid_obs = np.logical_and(utc_dates_2000 >= start_date, utc_dates_2000 <= end_date).sum()
                if invalid_obs > 0:
                    print('  %i obs at site %s rejected because of late summer'%(invalid_obs, site))

            if site in self.accepted_local_times:
                time_diffs = np.array([timedelta(hours=l/15.0) for l in data['lon'][site_idx]])
                local_time = utc_dates[site_idx] + time_diffs
                local_hour_valid = np.array([t.hour in self.accepted_local_times[site] for t in local_time])
                site_valid = np.logical_and(site_valid, local_hour_valid)

                invalid_obs = np.array([t.hour not in self.accepted_local_times[site] for t in local_time]).sum()
                if invalid_obs > 0:
                    print('  %i obs at site %s rejected because of local time constraints'%(invalid_obs, site))

            idx[site_idx] = site_valid

            # data selection complete, now assign a site ID to this site
            check_key = 'co2c14.ccgg.%s.type.%s'%(site_type,site.lower())
            if check_key in self.rcf:
                obs_type = self.rcf.get(check_key)
            else:
                if site_type == 'ccg_aircraft':
                    obs_type = self.rcf.get('CO2.obspack.aircraft-flask.obs_type')
                elif site_type == 'ccg_surface':
                    obs_type = self.rcf.get('CO2.obspack.surface-flask.obs_type')

            if (site, obs_type) in self.site_tuple_to_id:
                station_id = self.site_tuple_to_id[(site, obs_type)]
            else:
                # Possibly because this station does not have CO2 measurements which is a problem
                sys.stderr.write('WARNING :: station %s/%s does not seem to have had CO2 measurements\n'%(obs_type, site))
                if (obs_type, site) in self.missing_stations_id:
                    station_id = self.missing_stations_id[(obs_type, site)]
                else:
                    station_id = self.missing_stations_id['latest']
                    self.missing_stations_id[(obs_type, site)] = station_id
                    self.missing_stations_id['latest'] = self.missing_stations_id['latest'] - 1
                self.site_tuple_to_id[(site, obs_type)] = station_id
                sys.stderr.write('%s/%s assigned a station ID of %i\n'%(obs_type, site, station_id))
                site_name = self.rcf.get('co2c14.c14only.site_name.%s'%site.lower())
                self.station_dict[station_id] = {'code': site, 'type': obs_type, 'site_num': station_id, 'name': site_name}

            station_id_array[site_idx] = station_id

            if 'lat' not in self.station_dict[station_id]:
                self.station_dict[station_id]['lat'] = data[site_idx]['lat'].mean()
                self.station_dict[station_id]['lon'] = data[site_idx]['lon'].mean()
                self.station_dict[station_id]['alt'] = data[site_idx]['alt'].mean()

        # At this point, observations have been rejected not because they're outside the time window, but because they
        # are outside some lat/lon/etc. tolerance window,  or because we've asked certain sites to be excluded. In such
        # cases, we still want to simulate those, but not assimilate those. So we will set MDMs based on idx, with
        # large MDMs for those obs with idx False.

        # Now time to construct the return arrays from data, utc_dates, and station_id_array
        mix = data['co2'] * data['co2c14'] * 0.001

        unassim_mdm = self.rcf.get('C_D14C.point.unassimilate.mdm', 'float')
        mixing_error = self.rcf.get('co2c14.ccgg.precision', 'float')
        mix_err = np.zeros_like(mix)
        mix_err[idx] = mixing_error * 0.001 * data['co2'][idx]
        mix_err[~idx] = unassim_mdm

        ret_dict['idate'] = np.array([d.timetuple()[:6] for d in utc_dates], np.int16)
        ret_dict['time'] = utc_dates
        ret_dict['mix'] = mix
        ret_dict['mix_err'] = mix_err
        ret_dict['co2'] = data['co2']
        ret_dict['Del_14c'] = data['co2c14']
        ret_dict['station_id'] = station_id_array
        ret_dict['lat'] = data['lat']
        ret_dict['lon'] = data['lon']
        ret_dict['alt'] = data['alt']
        ret_dict['event_num'] = data['event_num']
        ret_dict['samp_strat'] = self.rcf.get('co2c14.ccgg.flask.sampling.strategy', 'int') * np.ones(len(mix), np.int16)
        ret_dict['window_len'] = np.zeros(len(mix), np.int32) # not used

        return ret_dict

    def Heidelberg(self, site):
        c14_file = self.rcf.get('heidelberg.14co2.%s.data'%site.lower())
        co2_file = self.rcf.get('ccgg.co2.%s.monthly'%site.lower())

        # First, load the CO2 values and create a spline
        ta = np.genfromtxt(co2_file, names=True, usecols=['decimal_date', 'co2'])
        spl = interpolate.UnivariateSpline(ta['decimal_date'], ta['co2'], k=1, s=0.0)

        # Now load the 14CO2 delta values
        # The Heidelberg files have some unicode characters in the headers, and numpy.loadtxt fails because it uses latin-1 encoding.
        # This is annoying, because those characters are only in the comments, not even in the real data.
        # Workaround from https://stackoverflow.com/questions/41528192/specifying-encoding-using-numpy-loadtxt-savetxt
        try:
            with open(c14_file, 'rb') as fid:
                dec_date, c14, c14_err = np.loadtxt(fid, delimiter=',', unpack=True)
            has_unc = True
        except ValueError:
            with open(c14_file, 'rb') as fid:
                dec_date, c14 = np.loadtxt(fid, delimiter=',', unpack=True)
            has_unc = False

        sample_date = np.array([self.decimal_date_to_datetime(d) for d in dec_date])
        idx = np.logical_and(sample_date >= self.StartDate, sample_date <= self.EndDate)
        # There is at least one NaN in Heidelberg's files, at Schauinsland
        if np.any(np.isnan(c14)):
            idx = np.logical_and(idx, ~np.isnan(c14))
        dec_date = dec_date[idx]
        sample_date = sample_date[idx]
        c14 = c14[idx]
        if has_unc:
            c14_err = c14_err[idx]

        co2 = spl(dec_date)
        stat_id = site.upper()
        obs_type = self.rcf.get('heidelberg.site.match.%s'%site)
        if (stat_id, obs_type) not in self.site_tuple_to_coord:
            raise RuntimeError('Site (%s,%s) is not in self.site_tuple_to_coord'%(stat_id, obs_type))
        station_id = self.site_tuple_to_id[(stat_id, obs_type)]

        lat = self.site_tuple_to_coord[(stat_id, obs_type)]['lat']
        lon = self.site_tuple_to_coord[(stat_id, obs_type)]['lon']
        alt = self.site_tuple_to_coord[(stat_id, obs_type)]['alt']

        idate = [d.timetuple()[:6] for d in sample_date]
        n_obs = len(c14)

        print('Added %i %s obs with station ID %i'%(n_obs, site.upper(), station_id))

        if has_unc:
            mix_err = 0.001 * co2 * c14_err
        else:
            mix_err = 0.001 * co2 * self.rcf.get('heidelberg.co2c14.precision', 'float')

        ret_dict = {
            'idate': np.array(idate, np.int16),
            'time': sample_date,
            'mix': 0.001 * co2 * c14,
            'mix_err': mix_err,
            'co2': co2,
            'Del_14c': c14,
            'station_id': station_id * np.ones(n_obs, np.int32),
            'lat': lat * np.ones(n_obs, np.float64),
            'lon': lon * np.ones(n_obs, np.float64),
            'alt': alt * np.ones(n_obs, np.float64),
            'event_num': -9999 * np.ones(n_obs, np.int32),
            'samp_strat': 4 * np.ones(n_obs, np.int16), # for UH samples, we need to average over 1 month, which is sampling strategy 4
            'window_len': 15 * 86400 * np.ones(n_obs, np.int32), # monthly averages
            }

        return ret_dict

    def UCI_Barrow(self):
        c14_file = self.rcf.get('uci.14co2.brw.xiaomei.data')
        co2_file = self.rcf.get('ccgg.co2.brw.hourlyavg.output')

        # First, load the CO2 values and create a spline
        ta = np.genfromtxt(co2_file, names=True, usecols=['dd', 'value'], skip_header=1, unpack=True)
        spl = interpolate.UnivariateSpline(ta['dd'], ta['value'], k=1, s=0.0)

        # Now, load the 14CO2 \Delta values
        with open(c14_file, 'r') as fid:
            _ = fid.readline()
            lines = fid.readlines()

        uci_decimal_date = []
        uci_date = []
        uci_d14c = []
        uci_d14c_unc = []
        for line in lines:
            atoms = line.split(',')
            date_string = atoms[0] + ' ' + atoms[1]
            utc_date = datetime.strptime(date_string, '%m/%d/%y %H:%M')
            total_seconds_in_year = (365.0 + calendar.isleap(utc_date.year)) * 86400.0
            decimal_date = utc_date.year + (utc_date-datetime(utc_date.year,1,1)).total_seconds()/total_seconds_in_year
            d14c = float(atoms[3])
            d14c_err = float(atoms[4])

            if utc_date >= self.StartDate and utc_date < self.EndDate and (not np.isnan(d14c)) and (not np.isnan(d14c_err)):
                uci_decimal_date.append(decimal_date)
                uci_date.append(utc_date)
                uci_d14c.append(d14c)
                uci_d14c_unc.append(d14c_err)

        # reproduce CO2 at those points
        uci_co2 = spl(uci_decimal_date)

        uci_d14c = np.array(uci_d14c)
        uci_d14c_unc = np.array(uci_d14c_unc)

        # What is the station ID for Barrow?
        stat_id = 'BRW'
        obs_type = 'CM'
        if (stat_id, obs_type) not in self.site_tuple_to_coord:
            raise RuntimeError('Site (%s,%s) is not in self.site_tuple_to_coord'%(stat_id, obs_type))
        station_id = self.site_tuple_to_id[(stat_id, obs_type)]

        lat = self.site_tuple_to_coord[(stat_id, obs_type)]['lat']
        lon = self.site_tuple_to_coord[(stat_id, obs_type)]['lon']
        alt = self.site_tuple_to_coord[(stat_id, obs_type)]['alt']

        uci_idate = [d.timetuple()[:6] for d in uci_date]
        n_obs = len(uci_d14c)

        print('Added %i BRW obs with station ID %i'%(n_obs, station_id))

        ret_dict = {
            'idate': np.array(uci_idate, np.int16),
            'time': uci_date,
            'mix': 0.001 * uci_co2 * uci_d14c,
            'mix_err': 0.001 * uci_co2 * uci_d14c_unc,
            'co2': uci_co2,
            'Del_14c': uci_d14c,
            'station_id': station_id * np.ones(n_obs, np.int32),
            'lat': lat * np.ones(n_obs, np.float64),
            'lon': lon * np.ones(n_obs, np.float64),
            'alt': alt * np.ones(n_obs, np.float64),
            'event_num': -9999 * np.ones(n_obs, np.int32),
            'samp_strat': self.rcf.get('co2c14.ccgg.flask.sampling.strategy', 'int') * np.ones(n_obs, np.int16),
            'window_len': np.zeros(n_obs, np.int32), # not used
            }

        return ret_dict

    def CreateObservations(self, **kwargs):
        self.create_site_lookup(**kwargs)

        ret_dict = defaultdict(list)
        surface_file = self.rcf.get('co2c14.ccgg.surface_file')
        data = self.Parse_CCGG(surface_file, 'ccg_surface')
        for k,v in data.items():
            ret_dict[k].extend(v)
        # print(u'%s After adding CCGG surface obs, len(mix) = %i'%(self.pre_chars['stat'], len(ret_dict['mix'])))
        aircraft_file = self.rcf.get('co2c14.ccgg.aircraft_file')
        data = self.Parse_CCGG(aircraft_file, 'ccg_aircraft')
        for k,v in data.items():
            ret_dict[k].extend(v)
        # print(u'%s After adding CCGG aircraft obs, len(mix) = %i'%(self.pre_chars['stat'], len(ret_dict['mix'])))

        # In case any of the external data are to be excluded
        unassim_mdm = self.rcf.get('C_D14C.point.unassimilate.mdm', 'float')

        # Add UCI's Barrow data, if applicable
        if self.rcf.get('point.C_D14C.add.UCI.barrow', 'bool'):
            data = self.UCI_Barrow()
            if self.rcf.get('co2c14.uci.exclude.brw', 'bool', default=False):
                data['mix_err'] = unassim_mdm * np.ones_like(data['mix_err'])
            for k,v in data.items():
                ret_dict[k].extend(v)
            # print(u'%s After adding UCI Barrow obs, len(mix) = %i'%(self.pre_chars['stat'], len(ret_dict['mix'])))

        # Add Heidelberg data, if applicable
        if self.rcf.get('C_D14C.add.heidelberg.data', 'bool'):
            sites = self.rcf.get('heidelberg.14co2.sites').split()
            exclude_sites = self.rcf.get('co2c14.heidelberg.exclude.sites', default='').split()
            for site in sites:
                data = self.Heidelberg(site)
                if site in exclude_sites:
                    data['mix_err'] = unassim_mdm * np.ones_like(data['mix_err'])
                    self.log_message(self.point_obs_log_file,
                        '%s Excluded all obs from Heidelberg site %s'%(self.pre_chars['err'], site),
                        True)
                for k,v in data.items():
                    ret_dict[k].extend(v)
            # print(u'%s After adding Heidelberg obs, len(mix) = %i'%(self.pre_chars['stat'], len(ret_dict['mix'])))

        # Add Scripps data, if applicable
        if self.rcf.get('C_D14C.add.scripps.data', 'bool'):
            sites = self.rcf.get('scripps.14co2.sites').split()
            exclude_sites = self.rcf.get('co2c14.scripps.exclude.sites', default='').split()
            for site in sites:
                data = self.Scripps(site)
                if site in exclude_sites:
                    data['mix_err'] = unassim_mdm * np.ones_like(data['mix_err'])
                for k,v in data.items():
                    ret_dict[k].extend(v)

        # Add Baring Head data, if applicable
        if self.rcf.get('point.C_D14C.add.baring_head', 'bool', default=False):
            data = self.Baring_Head()
            if self.rcf.get('co2c14.gns.exclude.bhd', 'bool', default=False):
                data['mix_err'] = unassim_mdm * np.ones_like(data['mix_err'])
            for k,v in data.items():
                ret_dict[k].extend(v)

        sort_order = np.argsort(ret_dict['time'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        # print(u'%s After adding, all obs,'%self.pre_chars['stat'])
        # for k,v in ret_dict.items():
            # print(u'%s   shape(%s) = '%(self.pre_chars['stat'], k) + str(v.shape))

        n_obs = len(ret_dict['mix'])
        ret_dict['id'] = np.arange(1, n_obs+1)

        # # Write out the station ID <-> site mapping to a file in case we have augmented it
        if self.local_site_dict:
            self.log_message(
                self.point_obs_log_file,
                '%s Added new site IDs, so writing out an augmented %s'%(self.pre_chars['stat'], os.path.basename(self.site_id_save_file)),
                True)
            site_dict = self.Load_prev_site_ids()
            site_dict.update(self.local_site_dict)
            self.writeSiteIDFile(self.site_id_save_file, site_dict)

        return ret_dict

    def __call__(self, **kwargs):
        data = self.CreateObservations(**kwargs)

        # maintain a dictionary of dimensions to write and variable shapes
        # the dimension 'idate' will always be written by the main class, do not repeat here
        self.PointObservation[self.tracer]['dimensions'] = {'id': len(data['mix'])}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = data['id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = data['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = data['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = data['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = data['mix'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        assimilate = self.rcf.get('C_D14C.point.assimilate', 'bool', default=True)
        unassim_mdm = self.rcf.get('C_D14C.point.unassimilate.mdm', 'float')
        if assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = data['mix_err'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = unassim_mdm * np.ones(len(data['mix_err']), np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['assimilate'] = (self.PointObservation[self.tracer]['mixing_ratio_error'] < unassim_mdm/2.0).astype(np.int8)
        self.PointObservation[self.tracer]['variable_shapes']['assimilate'] = ('id',)

        self.PointObservation[self.tracer]['Del_14co2'] = data['Del_14c'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['Del_14co2'] = ('id',)

        self.PointObservation[self.tracer]['co2'] = data['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['co2'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = data['idate'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = data['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['time_window_length'] = data['window_len'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['time_window_length'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = data['station_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

        # self.PointObservation[self.tracer]['event_num'] = data['event_num'].astype(np.int32)
        self.PointObservation[self.tracer]['event_num'] = data['event_num']
        self.PointObservation[self.tracer]['variable_shapes']['event_num'] = ('id',)

        # Add the number of assimilated obs as an attribute
        n_assim = np.count_nonzero(self.PointObservation[self.tracer]['mixing_ratio_error'] < unassim_mdm/2.0)
        self.PointObservation[self.tracer]['attr_dict']['assimilated'] = np.int32(n_assim)

class D14C_multi_lab_2022(D14C_multi_lab):

    def __init__(self, *args, **kwargs):
        super(D14C_multi_lab_2022, self).__init__(*args, **kwargs)
        self.latest_station_id = -1

    def create_site_lookup(self, **kwargs):
        new_site_dict = kwargs['new_site_dict'] if 'new_site_dict' in kwargs else True

        if not os.path.exists(self.site_id_save_file):
            raise RuntimeError('Must process CO2 obs first, otherwise the site ID file will not exist')
        self.site_id_dict = self.Load_prev_site_ids() # self.site_id_dict will possibly be augmented in this routine

        if new_site_dict:
            self.latest_station_id = -1
            # self.log_message(self.point_obs_log_file,
                # u'%s new_site_dict is True, starting from latest_station_id = %i'%(self.pre_chars['stat'], self.latest_station_id), True)
        else:
            self.latest_station_id = min(self.site_id_dict.keys())-1
        self.log_message(self.point_obs_log_file,
            '%s new_site_dict is %s, starting from latest_station_id = %i'%(self.pre_chars['stat'], new_site_dict, self.latest_station_id), True)

        self.site_to_id = {}
        for sid, site_data in self.site_id_dict.items():
            site_code, lab = site_data['code'].split('.')
            site_type = site_data['site_category']
            if not site_type in self.site_to_id:
                self.site_to_id[site_type] = {}
            if not lab in self.site_to_id[site_type]:
                self.site_to_id[site_type][lab] = {}
            # Sometimes the same site_type, lab and site_code can have multiple obspack files and therefore multiple site IDs.
            # E.g., there are three files for surface-pfp at INX,
            # co2_inx_surface-pfp_1_allvalid-54magl.nc, co2_inx_surface-pfp_1_allvalid-39magl.nc, and co2_inx_surface-pfp_1_allvalid-40magl.nc
            # So instead of overwriting the site ID with the latest, as in
            #
            # self.site_to_id[site_type][lab][site_code] = sid
            #
            # we will store all of them in a list and use the first one on the list. This will be the first one that was encountered
            # by the CO2 part of the obs preparation, likely because it had obs earlier than the others.
            if not site_code in self.site_to_id[site_type][lab]:
                self.site_to_id[site_type][lab][site_code] = []
            self.site_to_id[site_type][lab][site_code].append(sid)

    def CreateObservations(self, **kwargs):
        self.create_site_lookup(**kwargs)

        ret_dict = defaultdict(list)
        surface_file = self.rcf.get('co2c14.ccgg.surface_file')
        data = self.Parse_CCGG(surface_file, 'ccg_surface')
        for k,v in data.items():
            ret_dict[k].extend(v)

        aircraft_file = self.rcf.get('co2c14.ccgg.aircraft_file')
        data = self.Parse_CCGG(aircraft_file, 'ccg_aircraft')
        for k,v in data.items():
            ret_dict[k].extend(v)

        # In case any of the external data are to be excluded
        unassim_mdm = self.rcf.get('C_D14C.point.unassimilate.mdm', 'float')

        # Add UCI's Barrow data, if applicable
        if self.rcf.get('point.C_D14C.add.UCI.barrow', 'bool'):
            data = self.UCI_Barrow()
            if self.rcf.get('co2c14.uci.exclude.brw', 'bool', default=False):
                data['mix_err'] = unassim_mdm * np.ones_like(data['mix_err'])
            for k,v in data.items():
                ret_dict[k].extend(v)

        # Add Heidelberg data, if applicable
        if self.rcf.get('C_D14C.add.heidelberg.data', 'bool'):
            sites = self.rcf.get('heidelberg.14co2.sites').split()
            exclude_sites = self.rcf.get('co2c14.heidelberg.exclude.sites', default='').split()
            for site in sites:
                data = self.Heidelberg(site)
                if site in exclude_sites:
                    data['mix_err'] = unassim_mdm * np.ones_like(data['mix_err'])
                    self.log_message(self.point_obs_log_file,
                        '%s Excluded all obs from Heidelberg site %s'%(self.pre_chars['err'], site),
                        True)
                for k,v in data.items():
                    ret_dict[k].extend(v)

        # Add Scripps data, if applicable
        if self.rcf.get('C_D14C.add.scripps.data', 'bool'):
            sites = self.rcf.get('scripps.14co2.sites').split()
            exclude_sites = self.rcf.get('co2c14.scripps.exclude.sites', default='').split()
            for site in sites:
                data = self.Scripps(site)
                if site in exclude_sites:
                    data['mix_err'] = unassim_mdm * np.ones_like(data['mix_err'])
                for k,v in data.items():
                    ret_dict[k].extend(v)

        # Add Baring Head data, if applicable
        if self.rcf.get('point.C_D14C.add.baring_head', 'bool', default=False):
            data = self.Baring_Head()
            if self.rcf.get('co2c14.gns.exclude.bhd', 'bool', default=False):
                data['mix_err'] = unassim_mdm * np.ones_like(data['mix_err'])
            for k,v in data.items():
                ret_dict[k].extend(v)

        sort_order = np.argsort(ret_dict['time'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        n_obs = len(ret_dict['mix'])
        ret_dict['id'] = np.arange(1, n_obs+1)

        # Write out the station ID <-> site mapping since we may have added to it
        self.writeSiteIDFile(self.site_id_save_file, self.site_id_dict)

        return ret_dict

    def UCI_Barrow(self):
        c14_file = self.rcf.get('uci.14co2.brw.xiaomei.data')
        co2_file = self.rcf.get('ccgg.co2.brw.hourlyavg.output')

        print(c14_file, co2_file)

        # First, load the CO2 values and create a spline
        ta = np.genfromtxt(co2_file, names=True, usecols=['dd', 'value'], skip_header=1, unpack=True)
        # spl = interpolate.UnivariateSpline(ta['dd'], ta['value'], k=1, s=0.0)
        # at some point, np.genfromtxt started returning lists instead of structured arrays
        spl = interpolate.UnivariateSpline(ta[0], ta[1], k=1, s=0.0)

        # Now, load the 14CO2 \Delta values
        with open(c14_file, 'r') as fid:
            _ = fid.readline()
            lines = fid.readlines()

        uci_decimal_date = []
        uci_date = []
        uci_d14c = []
        uci_d14c_unc = []
        for line in lines:
            atoms = line.split(',')
            date_string = atoms[0] + ' ' + atoms[1]
            utc_date = datetime.strptime(date_string, '%m/%d/%y %H:%M')
            total_seconds_in_year = (365.0 + calendar.isleap(utc_date.year)) * 86400.0
            decimal_date = utc_date.year + (utc_date-datetime(utc_date.year,1,1)).total_seconds()/total_seconds_in_year
            d14c = float(atoms[3])
            d14c_err = float(atoms[4])

            if utc_date >= self.StartDate and utc_date < self.EndDate and (not np.isnan(d14c)) and (not np.isnan(d14c_err)):
                uci_decimal_date.append(decimal_date)
                uci_date.append(utc_date)
                uci_d14c.append(d14c)
                uci_d14c_unc.append(d14c_err)

        # reproduce CO2 at those points
        uci_co2 = spl(uci_decimal_date)

        uci_d14c = np.array(uci_d14c)
        uci_d14c_unc = np.array(uci_d14c_unc)

        # What is the station ID for Barrow?
        station_id = self.site_to_id['surface-flask']['NOAA']['BRW'][0]

        # Now get the coordinates
        site_dict = self.Load_prev_site_ids()
        lat = site_dict[station_id]['lat']
        lon = site_dict[station_id]['lon']
        alt = site_dict[station_id]['alt']

        uci_idate = [d.timetuple()[:6] for d in uci_date]
        n_obs = len(uci_d14c)

        # keep track of number of observations
        if 'n_obs_c14' not in self.site_id_dict[station_id]:
            self.site_id_dict[station_id]['n_obs_c14'] = n_obs
            self.site_id_dict[station_id]['n_assim_c14'] = n_obs
        else:
            self.site_id_dict[station_id]['n_obs_c14'] += n_obs
            self.site_id_dict[station_id]['n_assim_c14'] += n_obs

        print('%s Added %i obs from UCI/Barrow with station ID %i'%(self.pre_chars['succ'], n_obs, station_id))

        ret_dict = {
            'idate': np.array(uci_idate, np.int16),
            'time': uci_date,
            'mix': 0.001 * uci_co2 * uci_d14c,
            'mix_err': 0.001 * uci_co2 * uci_d14c_unc,
            'co2': uci_co2,
            'Del_14c': uci_d14c,
            'station_id': station_id * np.ones(n_obs, np.int32),
            'lat': lat * np.ones(n_obs, np.float64),
            'lon': lon * np.ones(n_obs, np.float64),
            'alt': alt * np.ones(n_obs, np.float64),
            'event_num': -9999 * np.ones(n_obs, np.int32),
            'samp_strat': self.rcf.get('co2c14.ccgg.flask.sampling.strategy', 'int') * np.ones(n_obs, np.int16),
            'window_len': np.zeros(n_obs, np.int32), # not used
            }

        return ret_dict

    def Scripps(self, site):
        c14_file = self.rcf.get('scripps.14co2.%s.data'%site.lower())
        co2_file = self.rcf.get('scripps.co2.%s.data'%site.lower())

        # First, load the C14 data
        with open(c14_file, 'r') as fid:
            all_lines = fid.readlines()
        c14_dates = []
        c14_values = []
        for line in all_lines:
            atoms = line.strip().split(',')
            d = datetime.strptime(atoms[0], '%d-%b-%y')
            c14 = float(atoms[1])
            if d >= self.StartDate and d < self.EndDate:
                c14_dates.append(d)
                c14_values.append(c14)

        # Get the coordinates from an obspack file
        obspack_file = self.rcf.get('scripps.co2.%s.obspack.file'%site.lower())
        with my_Dataset(obspack_file, 'r') as fid:
            lat = getattr(fid, 'site_latitude')
            lon = getattr(fid, 'site_longitude')
            alt = fid.variables['altitude'][:].max()
            site_name = getattr(fid, 'site_name')

        # Now load the CO2 data
        with open(co2_file, 'r') as fid:
            all_lines = fid.readlines()
        # get rid of the header
        all_lines = [l for l in all_lines if not l.startswith('"')]
        co2_data = {} # dictionary with dates as keys
        for line in all_lines:
            atoms = line.strip().split(',')
            flag = int(atoms[5])
            if flag not in [-2, -1, 0]:
                continue
            d = datetime.strptime(atoms[0].strip(), '%Y-%m-%d')
            H,M = atoms[1].strip().split(':') # times in the Scripps file are local, convert to UTC in the next line
            t = d + timedelta(hours=int(H), minutes=int(M)) - timedelta(hours=lon/15.0)
            if not (t >= self.StartDate and t < self.EndDate):
                continue
            co2 = float(atoms[6])
            co2_data[d] = {'time': t, 'co2': co2}

        c14_unc = self.rcf.get('scripps.14co2.precision', 'float')
        samp_strat = self.rcf.get('co2c14.scripps.flask.sampling.strategy', 'int')

        ret_dict = defaultdict(list)

        for d, c14 in zip(c14_dates, c14_values):
            if not d in co2_data:
                continue

            ret_dict['time'].append(co2_data[d]['time'])
            ret_dict['window_len'].append(0.0) # not used
            ret_dict['lat'].append(lat)
            ret_dict['lon'].append(lon)
            ret_dict['alt'].append(alt)

            co2 = co2_data[d]['co2']

            ret_dict['mix'].append(0.001*co2*c14)
            ret_dict['mix_err'].append(0.001*co2*c14_unc)
            ret_dict['co2'].append(co2)
            ret_dict['Del_14c'].append(c14)

        n_obs = len(ret_dict['time'])
        if n_obs == 0:
            return ret_dict

        # Find or assign a station ID
        agency = 'SIO_CO2'
        site_type = 'surface-flask'
        if agency not in self.site_to_id[site_type]:
            self.site_to_id[site_type][agency] = {}
        if site.upper() not in self.site_to_id[site_type][agency]:
            self.site_to_id[site_type][agency][site.upper()] = [self.latest_station_id]
            self.log_message(
                self.point_obs_log_file,
                '%s Assigned a station ID of %i to Scripps measurements at %s'%(self.pre_chars['warn'], self.latest_station_id, site.upper()),
                True)
            # add to local site dict
            self.site_id_dict[self.latest_station_id] = {
                'code': '%s.%s'%(site.upper(), agency),
                'lab_abbr': agency,
                'site_category': site_type,
                'static': True,
                'type': 'FM',
                'n_obs': 0, # no CO2 obs
                'n_assim': 0,
                'name': site_name,
                'lat': lat,
                'lon': lon,
                'alt': alt,
                }
            # change the latest station ID
            self.latest_station_id = self.latest_station_id - 1

        station_id = self.site_to_id[site_type][agency][site.upper()][0]
        # keep track of number of observations
        if 'n_obs_c14' not in self.site_id_dict[station_id]:
            self.site_id_dict[station_id]['n_obs_c14'] = n_obs
            self.site_id_dict[station_id]['n_assim_c14'] = n_obs
        else:
            self.site_id_dict[station_id]['n_obs_c14'] += n_obs
            self.site_id_dict[station_id]['n_assim_c14'] += n_obs

        ret_dict['idate'] = np.array([d.timetuple()[:6] for d in ret_dict['time']], np.int16)
        ret_dict['station_id'] = station_id * np.ones(n_obs, np.int32)
        ret_dict['event_num'] = -9999 * np.ones(n_obs, np.int32)
        ret_dict['samp_strat'] = samp_strat * np.ones(n_obs, np.int16)

        self.log_message(
            self.point_obs_log_file,
            '%s Added %i obs from Scripps/%s'%(self.pre_chars['succ'], n_obs, site),
            True)

        return ret_dict

    def Baring_Head(self):
        c14_file = self.rcf.get('baring_head.14co2.data')
        co2_file = self.rcf.get('baring_head.co2.data')

        # First, load the CO2 values and create a spline
        with my_Dataset(co2_file, 'r') as fid:
            # Do not filter by CT_assim
            co2 = 1.0E6 * fid.variables['value'][:] # ppm
            dec_date = fid.variables['time_decimal'][:]
            if isinstance(co2, np.ma.MaskedArray):
                idx = ~co2.mask
                co2 = co2.data[idx]
                dec_date = dec_date.data[idx]
            # check for and delete duplicates
            if not np.all(np.diff(dec_date) > 0.0):
                num_dup = (np.diff(dec_date) == 0.0).sum()
                self.log_message(
                    self.point_obs_log_file,
                    '%s Removing %i duplicates from CO2 measurements at %s'%(self.pre_chars['warn'], num_dup, site),
                    True)
                dec_date, sorted_idx = np.unique(dec_date, return_index=True)
                co2 = co2[sorted_idx]
            spl = interpolate.InterpolatedUnivariateSpline(dec_date, co2, k=1)

            # read metadata that will enable us to create a station ID
            site_type = getattr(fid, 'dataset_project')
            agency = getattr(fid, 'lab_1_abbr')
            site_name = getattr(fid, 'site_name')
            site_lat = getattr(fid, 'site_latitude')
            site_lon = getattr(fid, 'site_longitude')
            site_alt = fid.variables['altitude'][:].max()

        min_co2_date = dec_date.min()
        max_co2_date = dec_date.max()

        # Now load the 14CO2 values
        with open(c14_file, 'r') as fid:
            all_lines = fid.readlines()

        # The piece-of-sh*t CSV file from BHD doesn't even have a simple way of delineating data lines from header
        # lines, so I'm going to have to hard code that information here.
        header_line = all_lines[15]
        data_lines = all_lines[16:]

        # get the position of the necessary columns
        column_desc = header_line.split(',')
        startdate_col = column_desc.index('DATE_ST')
        enddate_col = column_desc.index('DATE_END')
        d14c_col = column_desc.index('DELTA14C')
        d14c_std_col = column_desc.index('DELTA14C_ERR')
        flag_col = column_desc.index('FLAG')

        ret_dict = defaultdict(list)

        for line in data_lines:
            atoms = line.split(',')

            try:
                t1 = datetime.strptime(atoms[startdate_col].strip(), '%m/%d/%y')
                t2 = datetime.strptime(atoms[enddate_col].strip(), '%m/%d/%y')
            except ValueError:
                continue # shitty date

            if t1 >= self.EndTime or t2 <= self.StartTime:
                continue

            # For flask samples, expand the time window to 3 hours on either side. I'll continue to do this until BHD gives us cleaned up data.
            if t1 == t2:
                t1 = t1 - timedelta(hours=3)
                t2 = t2 + timedelta(hours=3)

            dd_1 = self.decimal_date(t1)
            dd_2 = self.decimal_date(t2)
            # do we have the CO2 data over this time period?
            if dd_1 < min_co2_date or dd_2 > max_co2_date:
                continue

            flag = atoms[flag_col].strip()
            if not flag.startswith('..'):
                continue

            try:
                c14 = float(atoms[d14c_col])
            except ValueError:
                continue
            try:
                c14_std = float(atoms[d14c_std_col])
            except ValueError:
                continue

            tmid = t1 + (t2-t1)/2
            ret_dict['time'].append(tmid)
            ret_dict['window_len'].append((t2-t1).total_seconds()/2.0)

            ret_dict['lat'].append(site_lat)
            ret_dict['lon'].append(site_lon)
            ret_dict['alt'].append(site_alt)

            co2 = spl.integral(dd_1, dd_2)/(dd_2-dd_1)

            ret_dict['mix'].append(0.001*co2*c14)
            ret_dict['mix_err'].append(0.001*co2*c14_std)
            ret_dict['co2'].append(co2)
            ret_dict['Del_14c'].append(c14)

        n_obs = len(ret_dict['time'])
        if n_obs == 0:
            return ret_dict

        # Find the station ID, if there are C14 obs from this site
        if agency not in self.site_to_id[site_type]:
            self.site_to_id[site_type][agency] = {}
        if 'BHD' not in self.site_to_id[site_type][agency]:
            self.site_to_id[site_type][agency]['BHD'] = [self.latest_station_id]
            self.log_message(
                self.point_obs_log_file,
                '%s Assigned a station ID of %i to Baring Head measurements'%(self.pre_chars['warn'], self.latest_station_id),
                True)
            # add to local site dict
            self.site_id_dict[self.latest_station_id] = {
                'code': '%s.%s'%('BHD', agency),
                'lab_abbr': agency,
                'site_category': site_type,
                'static': True,
                'type': 'FM',
                'n_obs': 0, # no CO2 obs
                'n_assim': 0,
                'name': site_name,
                'lat': site_lat,
                'lon': site_lon,
                'alt': site_alt,
                }
            # change the latest station ID
            self.latest_station_id = self.latest_station_id - 1

        station_id = self.site_to_id[site_type][agency]['BHD'][0]
        # keep track of number of observations
        if 'n_obs_c14' not in self.site_id_dict[station_id]:
            self.site_id_dict[station_id]['n_obs_c14'] = n_obs
            self.site_id_dict[station_id]['n_assim_c14'] = n_obs
        else:
            self.site_id_dict[station_id]['n_obs_c14'] += n_obs
            self.site_id_dict[station_id]['n_assim_c14'] += n_obs

        ret_dict['idate'] = np.array([d.timetuple()[:6] for d in ret_dict['time']], np.int16)
        ret_dict['station_id'] = station_id * np.ones(n_obs, np.int32)
        ret_dict['event_num'] = -9999 * np.ones(n_obs, np.int32)
        ret_dict['samp_strat'] = 4 * np.ones(n_obs, np.int16)

        # pre_char = self.pre_chars['succ'] if n_obs > 0 else self.pre_chars['warn']
        self.log_message(
            self.point_obs_log_file,
            '%s Added %i obs from Baring Head'%(self.pre_chars['succ'], n_obs),
            True)

        return ret_dict

    def Heidelberg(self, site):
        c14_file = self.rcf.get('heidelberg.14co2.%s.data'%site.lower())
        co2_file = self.rcf.get('heidelberg.co2.%s.data'%site.lower())

        # First, load the CO2 values and create a spline
        with my_Dataset(co2_file, 'r') as fid:
            # Do not filter by CT_assim, because at SSL all CT_assim=0
            co2 = 1.0E6 * fid.variables['value'][:] # ppm
            dec_date = fid.variables['time_decimal'][:]
            if isinstance(co2, np.ma.MaskedArray):
                idx = ~co2.mask
                co2 = co2.data[idx]
                dec_date = dec_date.data[idx]
            # check for and delete duplicates
            if not np.all(np.diff(dec_date) > 0.0):
                num_dup = (np.diff(dec_date) == 0.0).sum()
                self.log_message(
                    self.point_obs_log_file,
                    '%s Removing %i duplicates from CO2 measurements at %s'%(self.pre_chars['warn'], num_dup, site),
                    True)
                dec_date, sorted_idx = np.unique(dec_date, return_index=True)
                co2 = co2[sorted_idx]
            spl = interpolate.InterpolatedUnivariateSpline(dec_date, co2, k=1)

            # read metadata that will enable us to create a station ID
            site_type = getattr(fid, 'dataset_project')
            agency = getattr(fid, 'lab_1_abbr')

        min_co2_date = dec_date.min()
        max_co2_date = dec_date.max()

        # Now load the 14CO2 values
        with open(c14_file, 'r') as fid:
            all_lines = fid.readlines()

        data_lines = []
        header_lines = []
        for l in all_lines:
            if l.startswith('#'):
                header_lines.append(l.strip('#').strip())
            else:
                data_lines.append(l.strip())

        # get the coordinates
        header = {}
        for l in header_lines:
            if ':' in l:
                k,v = l.split(':', 1)
                header[k.strip()] = v.strip()
        if header['LATITUDE'].endswith('N'):
            lat = float(header['LATITUDE'].split()[0])
        else:
            lat = -float(header['LATITUDE'].split()[0])
        if header['LONGITUDE'].endswith('E'):
            lon = float(header['LONGITUDE'].split()[0])
        else:
            lon = -float(header['LONGITUDE'].split()[0])
        elev = float(header['ALTITUDE'].split()[0]) # sampling height will come from data lines
        # get site name
        site_name = header['STATION NAME']

        # Sometimes we need to move a site off-shore because the model can't resolve local emissions,
        # or move a site up/down because the model can't resolve local topography.
        lat_offset = self.rcf.get('heidelberg.%s.add_lat'%site.lower(), 'float', default=0.0)
        lat = lat + lat_offset
        lon_offset = self.rcf.get('heidelberg.%s.add_lon'%site.lower(), 'float', default=0.0)
        lon = lon + lon_offset
        alt_offset = self.rcf.get('heidelberg.%s.add_alt'%site.lower(), 'float', default=0.0)

        # get the position of the necessary columns
        column_desc = header_lines[-1].split(';')
        sampling_height_col = column_desc.index('samplingheight')
        startdate_col = column_desc.index('startdate')
        enddate_col = column_desc.index('enddate')
        d14c_col = column_desc.index('D14C')
        d14c_std_col = column_desc.index('wheightedanalyticalstdev_D14C')
        d14c_std_col_alt = column_desc.index('weightedstderr_D14C')

        ret_dict = defaultdict(list)

        for line in data_lines:
            atoms = line.split(';')
            t1 = datetime.strptime(atoms[startdate_col].strip(), '%Y-%m-%d %H:%M:%S')
            t2 = datetime.strptime(atoms[enddate_col].strip(), '%Y-%m-%d %H:%M:%S')

            if t1 >= self.EndTime or t2 <= self.StartTime:
                continue

            dd_1 = self.decimal_date(t1)
            dd_2 = self.decimal_date(t2)
            # do we have the CO2 data over this time period?
            if dd_1 < min_co2_date or dd_2 > max_co2_date:
                continue

            # some rows are missing valid C14 values, skip them
            try:
                c14 = float(atoms[d14c_col])
            except ValueError:
                continue

            tmid = t1 + (t2-t1)/2
            ret_dict['time'].append(tmid)
            ret_dict['window_len'].append((t2-t1).total_seconds()/2.0)

            ret_dict['lat'].append(lat)
            ret_dict['lon'].append(lon)
            ret_dict['alt'].append(elev+float(atoms[sampling_height_col])+alt_offset)


            co2 = spl.integral(dd_1, dd_2)/(dd_2-dd_1)
            try:
                c14_std = float(atoms[d14c_std_col])
            except ValueError:
                c14_std = float(atoms[d14c_std_col_alt])
            ret_dict['mix'].append(0.001*co2*c14)
            ret_dict['mix_err'].append(0.001*co2*c14_std)
            ret_dict['co2'].append(co2)
            ret_dict['Del_14c'].append(c14)

        n_obs = len(ret_dict['time'])
        if n_obs == 0:
            return ret_dict

        # Find the station ID, if there are C14 obs from this site
        if agency not in self.site_to_id[site_type]:
            self.site_to_id[site_type][agency] = {}
        if site.upper() not in self.site_to_id[site_type][agency]:
            self.site_to_id[site_type][agency][site.upper()] = [self.latest_station_id]
            self.log_message(
                self.point_obs_log_file,
                '%s Assigned a station ID of %i to Univ Heidelberg measurements at %s'%(self.pre_chars['warn'], self.latest_station_id, site.upper()),
                True)
            # add to local site dict
            self.site_id_dict[self.latest_station_id] = {
                'code': '%s.%s'%(site.upper(), agency),
                'lab_abbr': agency,
                'site_category': site_type,
                'static': True,
                'type': 'FM',
                'n_obs': 0, # no CO2 obs
                'n_assim': 0,
                'name': site_name,
                'lat': lat,
                'lon': lon,
                'alt': max(ret_dict['alt']),
                }
            # change the latest station ID
            self.latest_station_id = self.latest_station_id - 1

        station_id = self.site_to_id[site_type][agency][site.upper()][0]
        # keep track of number of observations
        if 'n_obs_c14' not in self.site_id_dict[station_id]:
            self.site_id_dict[station_id]['n_obs_c14'] = n_obs
            self.site_id_dict[station_id]['n_assim_c14'] = n_obs
        else:
            self.site_id_dict[station_id]['n_obs_c14'] += n_obs
            self.site_id_dict[station_id]['n_assim_c14'] += n_obs

        ret_dict['idate'] = np.array([d.timetuple()[:6] for d in ret_dict['time']], np.int16)
        ret_dict['station_id'] = station_id * np.ones(n_obs, np.int32)
        ret_dict['event_num'] = -9999 * np.ones(n_obs, np.int32)
        ret_dict['samp_strat'] = 4 * np.ones(n_obs, np.int16)

        self.log_message(
            self.point_obs_log_file,
            '%s Added %i obs from Heidelberg/%s'%(self.pre_chars['succ'], n_obs, site),
            True)

        return ret_dict

    def Parse_CCGG(self, file_name, site_type):
        ret_dict = defaultdict(list)
        assim_sites = self.rcf.get('co2c14.%s.assim.sites'%site_type).split()

        with my_Dataset(file_name, 'r') as fid:
            gid = fid.groups[site_type]

            for site_code, site_data in gid.groups.items():
                utc_dates = np.array([datetime(*d) for d in site_data.variables['integer_date'][:]])
                time_idx = np.logical_and(utc_dates >= self.StartTime, utc_dates < self.EndTime)

                # also check lat and lon
                lats = site_data.variables['lat'][:]
                lons = site_data.variables['lon'][:]
                if np.any(np.abs(lats) > 90.0):
                    self.log_message(
                        self.point_obs_log_file,
                        '%s %i invalid latitudes for site %s in group %s'%(
                            self.pre_chars['err'], (np.abs(lats) > 90.0).sum(), site_code, site_type),
                        True)
                    time_idx = np.logical_and(time_idx, np.abs(lats) <= 90.0)
                if np.any(np.abs(lons) > 180.0):
                    self.log_message(
                        self.point_obs_log_file,
                        '%s %i invalid longitudes for site %s in group %s'%(
                            self.pre_chars['err'], (np.abs(lons) > 180.0).sum(), site_code, site_type),
                        True)
                    time_idx = np.logical_and(time_idx, np.abs(lons) <= 180.0)

                utc_dates = utc_dates[time_idx]

                if time_idx.sum() == 0:
                    continue

                assim_idx = np.zeros(time_idx.sum(), bool)
                assim_idx[:] = True

                if site_code not in assim_sites:
                    assim_idx[:] = False

                var_data = {}
                for var_name, var_values in site_data.variables.items():
                    var_data[var_name] = var_values[:][time_idx]

                    key_name = 'co2c14.%s.%s.%s_min'%(site_type, site_code.lower(), var_name)
                    if key_name in self.rcf:
                        var_min = self.rcf.get(key_name, 'float')
                        assim_idx = np.logical_and(assim_idx, var_data[var_name] >= var_min)

                        invalid_obs = (var_data[var_name] < var_min).sum()
                        if invalid_obs > 0:
                            self.log_message(
                                self.point_obs_log_file,
                                '%s %i obs at site %s rejected because of %s_min cutoff'%(
                                    self.pre_chars['err'], invalid_obs, site_code, var_name),
                                True)

                    key_name = 'co2c14.%s.%s.%s_max'%(site_type, site_code.lower(), var_name)
                    if key_name in self.rcf:
                        var_max = self.rcf.get(key_name, 'float')
                        assim_idx = np.logical_and(assim_idx, var_data[var_name] <= var_max)

                        invalid_obs = (var_data[var_name] > var_max).sum()
                        if invalid_obs > 0:
                            self.log_message(
                                self.point_obs_log_file,
                                '%s %i obs at site %s rejected because of %s_max cutoff'%(
                                    self.pre_chars['err'], invalid_obs, site_code, var_name),
                                True)

                if site_code.lower() in self.summer_month:
                    # self.summer_month[site]['start'] and self.summer_month[site]['end'] are (month,day) tuples
                    start_date = datetime( *( [2000] + self.summer_month[site_code.lower()]['start'] ) )
                    end_date   = datetime( *( [2000] + self.summer_month[site_code.lower()]['end'] ) )
                    utc_dates_2000 = np.array([d.replace(year=2000) for d in utc_dates])
                    outside_summer = np.logical_or(utc_dates_2000 < start_date, utc_dates_2000 > end_date)
                    assim_idx = np.logical_and(assim_idx, outside_summer)

                    invalid_obs = np.logical_and(utc_dates_2000 >= start_date, utc_dates_2000 <= end_date).sum()
                    if invalid_obs > 0:
                        self.log_message(
                            self.point_obs_log_file,
                            '%s %i obs at site %s rejected because they were in late summer'%(self.pre_chars['err'], invalid_obs, site_code),
                            True)

                if site_code in self.accepted_local_times:
                    lons = gid.variables['lon'][:][time_idx]
                    time_diffs = np.array([timedelta(hours=l/15.0) for l in lons])
                    local_time = utc_dates + time_diffs
                    local_hour_valid = np.array([t.hour in self.accepted_local_times[site_code] for t in local_time])
                    assim_idx = np.logical_and(assim_idx, local_hour_valid)

                    invalid_obs = np.array([t.hour not in self.accepted_local_times[site_code] for t in local_time]).sum()
                    if invalid_obs > 0:
                        self.log_message(
                            self.point_obs_log_file,
                            '%s %i obs at site %s rejected because of local time constraints'%(self.pre_chars['err'], invalid_obs, site_code),
                            True)

                mix = 0.001 * var_data['co2'] * var_data['co2c14']
                ret_dict['mix'].extend(mix)

                unassim_mdm = self.rcf.get('C_D14C.point.unassimilate.mdm', 'float')
                mix_err = np.zeros_like(mix)
                mix_err[assim_idx] = 0.001 * var_data['co2'][assim_idx] * var_data['co2c14_unc'][assim_idx]
                mix_err[~assim_idx] = unassim_mdm
                ret_dict['mix_err'].extend(mix_err)

                ret_dict['idate'].extend([d.timetuple()[:6] for d in utc_dates])
                ret_dict['time'].extend(utc_dates)
                ret_dict['co2'].extend(var_data['co2'])
                ret_dict['Del_14c'].extend(var_data['co2c14'])
                ret_dict['lat'].extend(var_data['lat'])
                ret_dict['lon'].extend(var_data['lon'])
                ret_dict['alt'].extend(var_data['alt'])
                ret_dict['event_num'].extend(var_data['event_num'])

                samp_strat = self.rcf.get('co2c14.ccgg.flask.sampling.strategy', 'int') * np.ones(len(mix), np.int16)
                ret_dict['samp_strat'].extend(samp_strat)
                ret_dict['window_len'].extend(np.zeros(len(mix), np.int32)) # not used

                # data selection complete, now assign a site ID to this site
                agency_key = 'co2c14.%s.agency.%s'%(site_type, site_code.lower())
                agency = self.rcf.get(agency_key, default='NOAA')
                sampling_programs = {
                    'ccg_surface'   : ['surface-flask', 'surface-pfp', 'tower-insitu'],
                    'ccg_aircraft'  : ['aircraft-pfp', 'aircraft-flask'],
                    }
                type_key = 'co2c14.%s.type.%s'%(site_type, site_code.lower())
                try:
                    project = self.rcf.get(type_key)
                except KeyError:
                    for program in sampling_programs[site_type]:
                        if (agency in self.site_to_id[program]) and (site_code.upper() in self.site_to_id[program][agency]):
                            project = program
                            self.log_message(
                                self.point_obs_log_file,
                                '%s Site %s of type %s found in project %s, which has station ID %i from CO2 obs'%(
                                    self.pre_chars['stat'], site_code, site_type, project,
                                    self.site_to_id[project][agency][site_code.upper()][0]),
                                True)
                            break
                    else:
                        self.log_message(
                            self.point_obs_log_file,
                            '%s Site %s not found in self.site_to_id for agency %s and key %s not defined in rc file'%(
                                self.pre_chars['warn'], site_code, agency, type_key),
                            True)
                        project = sampling_programs[site_type][0] # preferred project
                        if agency not in self.site_to_id[project]:
                            self.site_to_id[project][agency] = {}
                        self.site_to_id[project][agency][site_code.upper()] = [self.latest_station_id]
                        self.log_message(
                            self.point_obs_log_file,
                            '%s Site %s assigned project %s and station ID %i'%(
                                self.pre_chars['warn'], site_code, project, self.latest_station_id),
                            True)
                        # add to self.site_id_dict
                        self.site_id_dict[self.latest_station_id] = {
                            'code': '%s.%s'%(site_code.upper(), agency),
                            'lab_abbr': agency,
                            'site_category': project,
                            'static': site_type == 'ccg_surface',
                            'type': 'FM' if site_type == 'ccg_surface' else 'AR',
                            'n_obs': 0, # clearly no CO2 obs yet
                            'n_assim': 0, # no CO2 obs assimilated thus far
                            'n_obs_c14': 0,
                            'n_assim_c14': 0,
                            'name': self.rcf.get('co2c14.%s.site_name.%s'%(site_type, site_code.lower())),
                            'lat': var_data['lat'].mean(),
                            'lon': var_data['lon'].mean(),
                            'alt': var_data['alt'].mean(),
                            }
                        self.latest_station_id = self.latest_station_id - 1

                station_id = self.site_to_id[project][agency][site_code.upper()][0]
                ret_dict['station_id'].extend(station_id * np.ones(len(mix), np.int32))

                # keep track of number of observations
                if 'n_obs_c14' not in self.site_id_dict[station_id]:
                    self.site_id_dict[station_id]['n_obs_c14'] = len(mix)
                    self.site_id_dict[station_id]['n_assim_c14'] = assim_idx.sum()
                else:
                    self.site_id_dict[station_id]['n_obs_c14'] += len(mix)
                    self.site_id_dict[station_id]['n_assim_c14'] += assim_idx.sum()

                self.log_message(
                    self.point_obs_log_file,
                    '%s Added %i obs from %s/%s, of which %i are to be assimilated'%(
                        self.pre_chars['succ'], len(mix), site_type, site_code, assim_idx.sum()),
                    True)

        return ret_dict

class CCGG_D14C(Observations):
    """
    This class creates C.D14C observations from data obtained by the 'ccg_flask' command on climate/vortex.
    """
    def __init__(self, *args, **kwargs):
        super(CCGG_D14C, self).__init__(*args, **kwargs)
        self.tracer = 'C_D14C'
        self.input_dir = self.rcf.get('point.ccgg.flask.data.folder')
        # get all observation files, sorted per year
        all_files = glob(os.path.join(self.input_dir, 'co2_13co2_14co2_*.txt'))
        self.data_files = {}
        for file_name in all_files:
            year = int(os.path.splitext(os.path.basename(file_name))[0].split('_')[-1])
            self.data_files[year] = file_name
        self.eventData = {}
        self.highalt_sampling = self.rcf.get('point.ccgg.flask.highalt.sampling', 'int')
        self.lowalt_sampling = self.rcf.get('point.ccgg.flask.lowalt.sampling', 'int')
        self.mixing_error = self.rcf.get('point.ccgg.flask.sampling.error', 'float')
        self.site_id_dict = {} # Translation from site_id to station type/code/name
        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = '%s_%s'%(self.tracer, bname)
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        self.uci_barrow_data = self.rcf.get('point.C_D14C.add.UCI.barrow', 'bool', default=False)
        self.unassim_mdm = self.rcf.get('C_D14C.point.unassimilate.mdm', 'float')
        self.assimilate = self.rcf.get('C_D14C.point.assimilate', 'bool', default=True)

        # Are there sites for which we need to exclude late summer observations?
        exclude_summer_sites = self.rcf.get('C_D14C.sites.exclude.summer', default='').split()
        self.summer_month = {}
        for site_code in exclude_summer_sites:
            start_time = [int(s) for s in self.rcf.get('C_D14C.%s.summer.start'%site_code).split()] # (month day) tuple
            end_time = [int(s) for s in self.rcf.get('C_D14C.%s.summer.end'%site_code).split()] # (month, day) tuple
            self.summer_month[site_code] = {'start': start_time, 'end': end_time}
        local_time_filtered_sites = self.rcf.get('C_D14C.sites.filter.local_time', default='').split()
        self.accepted_local_times = {}
        for site_code in local_time_filtered_sites:
            key_name = 'C_D14C.%s.local_time.hours'%site_code
            self.accepted_local_times[site_code] = [int(s) for s in self.rcf.get(key_name).split()]

        # What is the list of sites for which we assimilate obs? By default, assimilate all obs, in which case the list below is empty
        self.sites_to_assimilate = [s.upper() for s in self.rcf.get('C_D14C.assimilate.sites', default='').split()]
        # Are there sites we should exclude?
        self.sites_to_exclude = [s.upper() for s in self.rcf.get('C_D14C.exclude.sites', default='').split()]
        # We need to make a station list, which needs to be consistent with the pure CO2 station IDs
        co2_id_file = os.path.join(self.rcf.get('output.point.input.dir'), 'CO2_nat_site_codes.dict')
        with open(co2_id_file, 'r') as fid:
            self.station_dict = pickle.load(fid)
        self.site_id_to_tuple = {}
        self.site_tuple_to_id = {}
        self.site_tuple_to_coord = {}
        for stat_code, stat_data in self.station_dict.items():
            try:
                cd = stat_data['code']
                tp = stat_data['type']
            except KeyError:
                cd = stat_data['site_code'].upper()
                if stat_data['site_category'] in ['aircraft-pfp', 'aircraft-flask']:
                    tp = 'AR'
                elif stat_data['site_category'] == 'shipboard-flask':
                    tp = 'SH'
                else:
                    tp = 'UN'

            self.site_id_to_tuple[stat_code] = (cd, tp)
            self.site_tuple_to_id[(cd, tp)] = stat_code
            try:
                self.site_tuple_to_coord[(cd, tp)] = {'lat': stat_data['latitude'], 'lon': stat_data['longitude'], 'alt': stat_data['altitude']}
            except KeyError:
                self.site_tuple_to_coord[(cd, tp)] = {'lat': stat_data['latitude'], 'lon': stat_data['longitude']}

        #stationlist_file = self.rcf.get('radiocarbon.station.list')
        #self.getStationList(stationlist_file)
        # Assign site IDs to sites not in stations list
        self.missing_stations_id = {'latest': -1}

    def validLine(self, line):
        """
        Given a line from a ccg_flask output file, return T or F depending on whether the line has valid mesurements
        for CO2 and D14CO2.
        """
        chars = line.split()
        flag_1 = chars[16][:2] == '..'
        flag_2 = chars[24][:2] == '..'
        return (flag_1 and flag_2)

    def UCI_Barrow(self):
        """
        John has finally managed to get real Barrow data from Xiaomei Xu. I still need to create the corresponding CO2 data
        by sampling CCGG's continous CO2 sampling at Barrow.
        """
        c14_file = self.rcf.get('uci.14co2.brw.xiaomei.data')
        co2_file = self.rcf.get('ccgg.co2.brw.hourlyavg.output')
        # First, load the CO2 values and create a spline
        ta = np.genfromtxt(co2_file, names=True, usecols=['dd', 'value'], skip_header=1, unpack=True)
        spl = interpolate.UnivariateSpline(ta['dd'], ta['value'], k=1, s=0.0)
        # Now, load the 14CO2 \Delta values
        stat_id = 'BRW'
        obs_type = 'CM'
        uci_decimal_date, uci_D14C, uci_D14C_unc = np.loadtxt(c14_file, usecols=(0,1,2), unpack=True)
        # reproduce CO2 at those points
        uci_co2 = spl(uci_decimal_date)
        # create an array of datetime objects
        uci_date = [self.decimal_date_to_datetime(d) for d in uci_decimal_date]
        # create a return dictionary
        ret_dict = defaultdict(list)
        # What is the station ID for Barrow?
        if (stat_id, obs_type) not in self.site_tuple_to_coord:
            raise RuntimeError('Site (%s,%s) is not in self.site_tuple_to_coord'%(stat_id, obs_type))
        station_id = self.site_tuple_to_id[(stat_id, obs_type)]

        lat = self.site_tuple_to_coord[(stat_id, obs_type)]['lat']
        lon = self.site_tuple_to_coord[(stat_id, obs_type)]['lon']
        alt = self.site_tuple_to_coord[(stat_id, obs_type)]['alt']

        for t, co2, c14o2, dc14o2 in zip(uci_date, uci_co2, uci_D14C, uci_D14C_unc):
            if self.StartDate <= t <= self.EndDate:
                ret_dict['idate'].append(t.timetuple()[:6])
                ret_dict['time'].append(t)
                ret_dict['lat'].append(lat)
                ret_dict['lon'].append(lon)
                ret_dict['alt'].append(alt)
                ret_dict['mix'].append(0.001*co2*c14o2)
                ret_dict['mix_err'].append(0.001*co2*dc14o2)
                ret_dict['Del_14c'].append(c14o2)
                ret_dict['co2'].append(co2)
                ret_dict['station_id'].append(station_id)

        return ret_dict

    def parseFile(self, file_name):
        """
        The files do not have any headers, and multiple columns. The columns correspond to the following variables:

        0: site code
        1-6: sampling time
        7: no idea (e.g., 3257-99)
        8: no idea (e.g., N)
        9-10: lat and lon
        11: alt in masl
        12: no idea (e.g., 232318)
        13: species name, co2c14
        14: lab name
        15: \Delta 14CO2
        16: QC flag for 14CO2
        17: species name, co2c13
        18: lab name (stable isotope lab?)
        19: \delta 13CO2
        20: QC flag for 13CO2
        21: species name, co2
        22: lab name
        23: dry air mole fraction of CO2 in ppm
        24: QC flag for CO2

        To prevent duplicate samples, create unique keys using dates, latitudes, longitudes, altitudes
        """
        # We need to know which sites have aircraft CO2 samples
        co2_aircraft_sites = [s.upper() for s in self.rcf.get('CO2.obspack.aircraft-pfp.sites').split()] + [s.upper() for s in self.rcf.get('CO2.obspack.aircraft-flask.sites').split()]
        co2_shipboard_sites = [s.upper() for s in self.rcf.get('CO2.obspack.shipboard-flask.sites').split()]
        co2_insitu_sites = [s.upper() for s in self.rcf.get('CO2.obspack.tower-insitu.sites').split()] + [s.upper() for s in self.rcf.get('CO2.obspack.surface-insitu.sites').split()]

        with open(file_name, 'r') as fid:
            lines = fid.readlines()
        # filter out the lines that do not valid measurements of all three tracers
        valid_lines = [l for l in lines if self.validLine(l)]
        self.eventData[file_name] = {'idate':[], 'lat':[], 'lon':[], 'alt':[], 'mix':[], 'mix_err': [], \
            'station_id': [], 'time': [], 'Del_14c': [], 'co2': []}

        unique_set = set()
        for line in valid_lines:
            chars = line.split()
            stat_id = chars[0]

            if stat_id in self.sites_to_exclude:
                continue

            if stat_id in co2_aircraft_sites:
                obs_type = self.rcf.get('CO2.obspack.aircraft-flask.obs_type')
            elif stat_id in co2_shipboard_sites:
                obs_type = self.rcf.get('CO2.obspack.shipboard-flask.obs_type')
            elif stat_id in co2_insitu_sites:
                obs_type = self.rcf.get('CO2.obspack.tower-insitu.obs_type')
            else:
                obs_type = self.rcf.get('CO2.obspack.surface-flask.obs_type')

            if (stat_id, obs_type) in self.site_tuple_to_id:
                station_id = self.site_tuple_to_id[(stat_id, obs_type)]

            else:
                # Possibly because this station does not have CO2 measurements which is a problem
                sys.stderr.write('WARNING :: station %s/%s does not seem to have had CO2 measurements\n'%(obs_type, stat_id))

                if (obs_type, stat_id) in self.missing_stations_id:
                    station_id = self.missing_stations_id[(obs_type, stat_id)]

                else:
                    station_id = self.missing_stations_id['latest']
                    self.missing_stations_id[(obs_type, stat_id)] = station_id
                    self.missing_stations_id['latest'] = self.missing_stations_id['latest'] - 1

                self.site_tuple_to_id[(stat_id, obs_type)] = station_id
                sys.stderr.write('%s/%s assigned a station ID of %i\n'%(obs_type, stat_id, station_id))

                self.station_dict[station_id] = {'code': stat_id, 'type': obs_type, 'site_num': station_id}

            #if station_id not in self.site_id_dict:
                #self.site_id_dict[station_id] = {'type': obs_type, 'code': stat_id}

            #if station_id > 0:
                #self.site_id_dict[station_id]['name'] = self.station_name_dict[(stat_id, obs_type)]
                #self.site_id_dict[station_id].update(self.station_coords[(stat_id, obs_type)])
            #else:
                #dummy_coords = {'alt': -9999.0, 'lat': -9999.0, 'lon': -9999.0, 'name': 'Unknwon'}
                #self.site_id_dict[station_id].update(dummy_coords)

            y,m,d,H,M,S = int(chars[1]), int(chars[2]), int(chars[3]), int(chars[4]), int(chars[5]), int(chars[6])
            sample_time = datetime(y,m,d,H,M,S)
            if self.StartDate <= sample_time <= self.EndDate:
                lat = float(chars[9])
                lon = float(chars[10])
                alt = float(chars[11])

                assim = True

                if stat_id in self.summer_month:
                    summer_beg = datetime(sample_time.year, self.summer_month[stat_id]['start'][0], self.summer_month[stat_id]['start'][1])
                    summer_end = datetime(sample_time.year, self.summer_month[stat_id]['end'][0], self.summer_month[stat_id]['end'][1])
                    if sample_time > summer_beg and sample_time < summer_end:
                        assim = False

                if stat_id in self.accepted_local_times:
                    local_time = sample_time + timedelta(hours=lon/15.0)
                    if local_time.hour not in self.accepted_local_times[stat_id]:
                        assim = False

                if assim:
                    mix_err = self.mixing_error
                else:
                    mix_err = self.unassim_mdm

                Del_14c = float(chars[15])
                co2 = float(chars[23])
                mix = co2*Del_14c*0.001
                # Check for uniqueness within this file. Round the time to the nearest 10 minutes, the latitude
                # and longitude to the nearest 0.1 degree, and altitude to the nearest 500 m.
                # round time to the nearest 10 minutes
                discard = timedelta(minutes=sample_time.minute % 10, seconds=sample_time.second)
                tm = sample_time - discard
                if discard >= timedelta(minutes=5):
                    tm += timedelta(minutes=10)
                # round the latitude to the nearest 0.1 degree
                lat_key = int(round(lat*10.0))
                lon_key = int(round(lon*10.0))
                alt_key = int(round(alt/500.0) * 500.0)
                unique_key = (tm, lat_key, lon_key, alt_key)
                if unique_key not in unique_set:
                    self.eventData[file_name]['idate'].append(sample_time.timetuple()[:6])
                    self.eventData[file_name]['time'].append(sample_time)
                    self.eventData[file_name]['lat'].append(lat)
                    self.eventData[file_name]['lon'].append(lon)
                    self.eventData[file_name]['alt'].append(alt)
                    self.eventData[file_name]['mix'].append(mix)
                    self.eventData[file_name]['mix_err'].append(mix_err)
                    self.eventData[file_name]['Del_14c'].append(Del_14c)
                    self.eventData[file_name]['co2'].append(co2)
                    self.eventData[file_name]['station_id'].append(station_id)
                    unique_set.add(unique_key)

                    if 'latitude' not in self.station_dict[station_id]:
                        self.station_dict[station_id]['latitude'] = lat
                        self.station_dict[station_id]['longitude'] = lon
                        self.station_dict[station_id]['altitude'] = alt

    def createObservations(self):
        # What are the years needed?
        all_years = set()
        cur_date = self.StartDate
        while cur_date < self.EndDate:
            all_years.add(cur_date.year)
            cur_date += timedelta(days=1)

        for year in all_years:
            self.parseFile(self.data_files[year])

        # now self.eventData has all the data, transfer it to self.dataDict
        self.dataDict = defaultdict(list)
        for fileName, fileData in self.eventData.items():
            for var_name, var_value in fileData.items():
                self.dataDict[var_name].extend(var_value)

        # Add UCI's Barrow data, if applicable
        if self.uci_barrow_data:
            # data_dict = self.UCI_thief() # This was for false data, now we have real data!
            data_dict = self.UCI_Barrow()
            for var_name, var_value in data_dict.items():
                self.dataDict[var_name].extend(var_value)

        sort_order = np.argsort(np.array(self.dataDict['time']))
        for var_name, var_value in self.dataDict.items():
            self.dataDict[var_name] = np.array(var_value)[sort_order]

        n_obs = len(self.dataDict['mix'])
        self.dataDict['sampling_strat'] = np.where(self.dataDict['alt'] < 1000.0, self.lowalt_sampling, self.highalt_sampling).astype(np.int16)
        self.dataDict['id'] = np.arange(1,n_obs+1).astype(np.int32)
        del self.eventData

        # Write out the station ID <--> Site mapping to a file
        out_file = self.site_id_save_file
        checkDir(out_file)
        with open(out_file, 'wb') as fid:
            pickle.dump(self.station_dict, fid, pickle.HIGHEST_PROTOCOL)

        # If we're supposed to only assimilate a subset of sites, set errors at all other sites to something really large
        invalid_site_ids = []
        if len(self.sites_to_assimilate) > 0:
            invalid_site_ids = [k for k,v in self.site_id_dict.items() if v['code'] not in self.sites_to_assimilate]
        # Obs from excluded sites are filtered out earlier
        #if len(self.sites_to_exclude) > 0:
            #invalid_site_ids = invalid_site_ids + [k for k,v in self.site_id_dict.items() if v['code'] in self.sites_to_exclude]

        if len(invalid_site_ids) > 0:
            idx_to_mask = np.array([i for i,s in enumerate(self.dataDict['station_id']) if s in invalid_site_ids])
            self.dataDict['mix_err'][idx_to_mask] = self.unassim_mdm
            print('%i of %i observations of %s will not be assimilated'%(len(idx_to_mask), len(self.dataDict['mix_err']), self.tracer))

    def __call__(self):
        self.createObservations()
        # maintain a dictionary of dimensions to write and variable shapes
        # the dimension 'idate' will always be written by the main class, do not repeat here
        self.PointObservation[self.tracer]['dimensions'] = {'id': len(self.dataDict['mix'])}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = self.dataDict['id']
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = self.dataDict['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = self.dataDict['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = self.dataDict['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = self.dataDict['mix'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        if self.assimilate:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.dataDict['mix_err'].astype(np.float64)
        else:
            self.PointObservation[self.tracer]['mixing_ratio_error'] = self.unassim_mdm * np.ones(len(self.dataDict['mix_err']), np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['assimilate'] = (self.PointObservation[self.tracer]['mixing_ratio_error'] < self.unassim_mdm/2.0).astype(np.int8)
        self.PointObservation[self.tracer]['variable_shapes']['assimilate'] = ('id',)

        self.PointObservation[self.tracer]['Del_14co2'] = self.dataDict['Del_14c'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['Del_14co2'] = ('id',)

        self.PointObservation[self.tracer]['co2'] = self.dataDict['co2'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['co2'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = self.dataDict['idate'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = self.dataDict['sampling_strat']
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = self.dataDict['station_id'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)
