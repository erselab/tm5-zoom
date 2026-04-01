#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import glob, pickle, os
from dateutil.relativedelta import relativedelta
import numpy as np
from Utilities import *
from datetime import datetime, timedelta
from helper_functions import my_Dataset, isclose, get_tqdm_cols, DateTime_funcs, PrintFunctions
from netCDF4 import date2num, num2date
from collections import defaultdict, OrderedDict
from warnings import warn
import csv

# Optional module
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm
tqdm_cols = get_tqdm_cols()

class Observations(DateTime_funcs, PrintFunctions):

    def __init__(self, StartTime, EndTime, **kwargs):
        super(Observations, self).__init__(**kwargs)
        if type(StartTime) == datetime:
            self.StartDate = StartTime
        else:
            self.StartDate = datetime(*StartTime)
        if type(EndTime) == datetime:
            self.EndDate = EndTime
        else:
            self.EndDate = datetime(*EndTime)
        # Define strings for debug printing
        self.starttime_string = self.StartDate.strftime("%Y-%m-%d %H:%M:%S")
        self.endtime_string = self.EndDate.strftime("%Y-%m-%d %H:%M:%S")
        self.rcf = rc.RcFile(os.environ['pyshell.rc'])
        self.species = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
        self.ntracer = len(self.species)
        #self.point_file = self.rcf.get('output.point.infile')
        self.GetZoomRegions()
        self.StartTime = self.StartDate
        self.EndTime = self.EndDate
        # and where is the input list?
        self.station_name_list = []
        self.obspack_cats = {}
        #self.stationlist_file = self.rcf.get('input.station.filename')
        #self.getStationList(self.stationlist_file)
        #if self.rcf.get('output.satellite', 'bool'):
        self.sat_split_period = self.rcf.get('output.satellite.split.period', default='d')
        #if self.rcf.get('output.point', 'bool'):
        self.point_split_period = self.rcf.get('output.point.split.period', default='a')
        # hack to shut up things which need subdir_tag
        self.subdir_tag = ''
        # some file names for writing logging messages while assembling obs
        dir_name = self.rcf.get('output.point.input.dir')
        self.point_obs_log_file = os.path.join(dir_name, 'point_obs.log')
        dir_name = self.rcf.get('output.satellite.output.directory')
        self.sat_obs_log_file = os.path.join(dir_name, 'sat_obs.log')

    def log_message(self, file_name, message, echo=False):
        #print(type(message))
        dir_name = os.path.dirname(file_name)
        if not os.path.isdir(dir_name):
            os.makedirs(dir_name)
        message_string = datetime.now().strftime('[%Y-%m-%d %H:%M:%S]: ') + message.rstrip() + '\n'
        #print(type(message_string))
        #print(type(message_string.encode('utf8')))
        with open(file_name, 'a') as fid:
            #fid.write(message_string.encode('utf8'))
            fid.write(message_string)
        if echo:
            print(message.rstrip())

    def obs_time_interval_string(self):
        # express the period between self.StartTime and self.EndTime as a short, human-readable string
        if self.StartTime + relativedelta(months=1) == self.EndTime and self.StartTime.day == 1:
            ret_string = self.StartTime.strftime('%b %Y')
        elif self.StartTime + relativedelta(years=1) == self.EndTime and self.StartTime.day == 1 and self.StartTime.month == 1:
            ret_string = self.StartTime.strftime('year %Y')
        elif self.StartTime + timedelta(days=1) == self.EndTime:
            ret_string = self.StartTime.strftime('%Y-%m-%d')
        elif self.StartTime.month == 1 and self.StartTime.day == 1 and self.EndTime.month == 1 and self.EndTime.day == 1:
            ret_string = 'years %i-%i'%(self.StartTime.year, self.EndTime.year-1)
        else:
            ret_string = 'the period %s to %s'%(self.StartTime.strftime('%Y-%m-%d'), self.EndTime.strftime('%Y-%m-%d'))
        return ret_string

    def Read_GGGRN_site_table(self):
        file_name = self.rcf.get('gggrn.site.table')
        with open(file_name, 'r') as fid:
            all_lines = fid.readlines()
        headers = all_lines[0].strip().split(',')
        all_lines = all_lines[1:]

        code_col    = headers.index('code')
        name_col    = headers.index('name')
        country_col = headers.index('country')
        lat_col     = headers.index('lat')
        lon_col     = headers.index('lon')
        elev_col    = headers.index('elev')

        ret_dict = {}
        for row in csv.reader(all_lines, delimiter=','):
            key = row[code_col]
            ret_dict[key] = {
                'name' : '%s (%s)'%(row[name_col], row[country_col]),
                'lat'  : float(row[lat_col]),
                'lon'  : float(row[lon_col]),
                'elev' : float(row[elev_col]),
                }

        return ret_dict

    def LookupSiteID(self, **conditions):
        # conditions should be a dictionary, like {'filename': 'XXX', 'intake_height': 'YYY'}
        site_found = False
        site_id = 0 # in case self.site_id_dict is empty, right at the beginning

        for site_id, site_data in self.site_id_dict.items():
            site_matches = True # whether the conditions match this site
            for key, value in conditions.items():
                if key in site_data:
                    if isinstance(value, (float, np.floating)):
                        # If the condition is a floating point, like an altitude or latitude, it's a bad idea to test
                        # for equality with '=='. Instead, we use the isclose function defined in helper_functions.
                        site_matches = site_matches and isclose(site_data[key], value, abs_tol=0.1) # 0.1 is good enough for lat, lon, alt
                    else:
                        site_matches = site_matches and (site_data[key] == value)
                else:
                    site_matches = site_matches and False

            if site_matches:
                site_found = True
                break

        return site_found, site_id

    def reverseLookup(self):
        ret_dict = OrderedDict()

        for site_cat, site_cat_data in self.obspack_cats.items():
            for site_code, site_data in site_cat_data.items():
                if site_data['n_obs'] > 0:
                    site_id = site_data['site_id']
                    ret_dict[site_id] = {'site_code': site_code, 'site_category': site_cat}
                    for k,v in site_data.items():
                        if k != 'site_id':
                            ret_dict[site_id][k] = v

        return ret_dict

    def writeStationFile(self):
        # Create the site code to site name translation table, which may be required for some tracers
        try:
            site_names = self.Read_GGGRN_site_table()
            external_site_table = True
        except KeyError:
            external_site_table = False

        # First select the sites to write, which must be static and must have >0 obs
        sites_to_write = {}
        for site_id, site_data in self.site_id_dict.items():
            try:
                if site_data['static'] and site_data['n_obs'] > 0:
                    sites_to_write[site_id] = site_data
            except:
                print(site_data)
                raise

        # Create a sorted list of site codes, then order the site IDs accordingly
        sort_table = []
        for site_id, site_info in sites_to_write.items():
            sort_table.append([site_id, site_info['code']])
        sort_table.sort(key=lambda x: (x[1], x[0])) # sort first by site code, then site ID
        sorted_site_ids = [s[0] for s in sort_table]

        # Now create the lines to be written
        header_line = '%6s %15s %8s %8s %8s %5s    %s\n'%('SITEID', 'CODE', 'LAT', 'LON', 'ALT', 'TYPE', 'NAME')
        write_lines = [header_line]
        line_exists = [] # check if there are duplicate lines, meaning same code and type
        for site_id in sorted_site_ids:
            site_data = sites_to_write[site_id]
            if 'name' in site_data:
                site_name = site_data['name']
            else:
                if external_site_table:
                    # sometimes site codes are ITA.INPE, ATT.MPI, MHD.NOAA, etc.
                    site_3let = site_data['code'].upper().split('.')[0]
                    site_name = site_names[site_3let]['name']
                else:
                    raise RuntimeError('Site name for %s not specified, and no external site table present'%site_data['code'].upper())
            try:
                line = '%6i %15s %8.2f %8.2f %8.2f %5s    %s\n'%(
                    site_id,
                    site_data['code'].upper(),
                    site_data['lat'],
                    site_data['lon'],
                    site_data['alt'],
                    site_data['type'],
                    site_name,
                    )
            except KeyError:
                print(site_id)
                print(site_data)
                raise
            write_lines.append(line)

            # Does this line exist already?
            check_dup = (site_id, site_data['code'].upper(), site_data['type'])
            if check_dup in line_exists:
                print("WARNING :: site number %i code %s type %s was already written to the station list file"%check_dup)
            else:
                line_exists.append(check_dup)

        # # debug
        # dir_name = os.path.dirname(self.rcf.get('output.station.timeseries.filename'))
        # pickle_file = os.path.join(dir_name, 'write_lines.pickle')
        # with open(pickle_file, 'wb') as fid:
            # pickle.dump(write_lines, fid, pickle.HIGHEST_PROTOCOL)
        # # end debug
        # Now write out the station file for TM5
        file_name = self.rcf.get('output.station.timeseries.filename')
        with open(file_name, 'w') as fid:
            fid.writelines(write_lines)
            # # Some station names can have unicode characters, so we need to encode each line as UTF-8
            # for line in write_lines:
                # try:
                    # fid.write(line)
                # except:
                    # print(line)
                    # raise

    def readSiteIDFile(self, site_id_file):
        if os.path.exists(site_id_file):
            with open(site_id_file, 'r') as fid:
                ret_dict = pickle.load(fid)
        else:
            ret_dict = {}
        return ret_dict

    def writeSiteIDFile(self, site_id_file, site_id_dict):
        checkDir(site_id_file)
        with open(site_id_file, 'wb') as fid:
            pickle.dump(site_id_dict, fid, pickle.HIGHEST_PROTOCOL)

        # Also write a plain text summary, if there are any sites to write
        if len(site_id_dict.keys()) == 0:
            return

        plain_text_file = os.path.splitext(site_id_file)[0] + '.txt'
        write_lines = []
        for site_id in sorted(site_id_dict.keys()):
            write_lines.append('Station %3i\n'%site_id)
            write_lines.append('━━━━━━━━━━━\n')
            for attr in sorted(site_id_dict[site_id].keys()):
                line_to_write = '%15s : %s\n'%(attr.rjust(11), site_id_dict[site_id][attr])
                write_lines.append(line_to_write)
            write_lines.append('\n')
        write_lines.pop() # remove the last newline
        with open(plain_text_file, 'w') as fid:
            fid.writelines(write_lines)

    def updateSiteIDFile(self, out_file, site_id_dict):
        # When we are writing out point observations one file per day, we do not want to overwrite the dictionary
        # from the previous day. Therefore, we read it in, update it with self.site_id_dict, and write it back.
        existing_dict = self.readSiteIDFile(out_file)
        if os.path.exists(out_file):
            os.remove(out_file)
        existing_dict.update(site_id_dict)
        self.writeSiteIDFile(out_file, existing_dict)

    def Site_code_to_ID(self, site_id_dict):
        ret_dict = {}
        for id, val in site_id_dict.items():
            try:
                scode = val['code'].upper()
            except KeyError:
                scode = val['site_code'].upper()

            try:
                stype = val['type'].upper()
            except KeyError:
                try:
                    stype = val['site_code'].upper()
                except KeyError:
                    stype = 'FM'

            ret_dict[(stype, scode)] = val
            ret_dict[(stype, scode)].update({'site_id': id})

        return ret_dict

    def Load_prev_site_ids(self, **kwargs):
        # If point files are organized by day or month, we want to make sure that all the point files use the same site id dictionary.
        # So we need routines to load previously written site id lookups, as well as write new ones.
        if 'file' in kwargs:
            file_name = kwargs['file']
        else:
            file_name = self.site_id_save_file
        with open(file_name, 'rb') as fid:
            site_dict = pickle.load(fid)
        return site_dict

    def timeAverage(self, time_array, data_array, chunk, error='std', min_samples=1, digitized=None, bin_indices=None):
        orig_time = datetime(2000,1,1)
        float_time = np.array([(t-orig_time).total_seconds() for t in time_array], np.float64)

        if error not in ['std', 'sem']:
            raise ValueError('Do not know how to calculate error of bins following algorithm %s'%error)

        if not len(time_array) == data_array.shape[0]:
            raise RuntimeError('Lengths of the input arrays do not match')

        if digitized is None or bin_indices is None:
            # What is the lowest bin edge? The highest?
            if chunk in ['half hour', '30 minutes']:
                lower_edge = time_array.min().replace(minute=0, second=0, microsecond=0)
                upper_edge = time_array.max().replace(minute=0, second=0, microsecond=0) + timedelta(hours=1)
                num_divs = (upper_edge-lower_edge).total_seconds()/1800.0
                bin_edges = [lower_edge + timedelta(minutes=30*i) for i in range(int(num_divs)+1)]
            if chunk in ['hour']:
                lower_edge = time_array.min().replace(minute=0, second=0, microsecond=0)
                upper_edge = time_array.max().replace(minute=0, second=0, microsecond=0) + timedelta(hours=1)
                num_hours = (upper_edge-lower_edge).total_seconds()/3600.0
                bin_edges = [lower_edge + timedelta(hours=i) for i in range(int(num_hours)+1)]
            elif chunk == 'day':
                lower_edge = time_array.min().replace(hour=0, minute=0, second=0, microsecond=0)
                upper_edge = time_array.max().replace(hour=0, minute=0, second=0, microsecond=0) + timedelta(days=1)
                num_days = (upper_edge-lower_edge).total_seconds()/86400.0
                bin_edges = [lower_edge + timedelta(days=i) for i in range(int(num_days)+1)]

            # convert the bin edges to the same time origin
            float_bins = np.array([(t-orig_time).total_seconds() for t in bin_edges], np.float64)
            # Now digitize the data. If float_bins have N+1 edges, then np.digitize returns numbers from 1 to N for each
            # element in float_time; digitized[i] is the bin index of float_time[i], where the bin index goes from 1 to N.
            digitized = np.digitize(float_time, float_bins)
            # what are the indices for the non-empty bins?
            bin_indices = [i for i in range(1, len(float_bins)) if (digitized == i).sum() >= min_samples]

        # now take the bin averages
        float_means = [float_time[digitized == i].mean() for i in bin_indices]
        mean_times = np.array([orig_time + timedelta(seconds=f) for f in float_means])
        if data_array.ndim == 1:
            mean_data = np.array([data_array[digitized == i].mean() for i in bin_indices], data_array.dtype)
        else:
            mean_data = np.array([data_array[digitized == i].mean(axis=0) for i in bin_indices], data_array.dtype)

        one_array = np.ones(len(data_array), np.int32)
        num_samples = np.array([one_array[digitized == i].sum() for i in bin_indices], np.int32)

        if error in ['std', 'sem']:
            if data_array.ndim == 1:
                std_data = np.array([data_array[digitized == i].std() for i in bin_indices], data_array.dtype)
            else:
                std_data = np.array([data_array[digitized == i].std(axis=0) for i in bin_indices], data_array.dtype)

        if error == 'sem':
            for i in range(len(num_samples)):
                std_data[i] = std_data[i]/np.sqrt(num_samples[i])

        return mean_times, mean_data, std_data, num_samples, digitized, bin_indices

    def filter_by_local_time(self, datetime_array, lon_array, site_type=None, **kwargs):
        """
        Given a list of datetimes and longitudes, return a list of indices of the datetimes corresponding
        to either mid-afternoon or mid-night samples, as required.
        """
        if 'allowed_hours' in kwargs and site_type is not None:
            raise RuntimeError('You have set both allowed_hours and site_type, please set one')

        assert isinstance(datetime_array[0], datetime), "Input datetime_array must have elements of type datetime.datetime"

        local_times = [d+timedelta(hours=float(lon)/15.0) for d,lon in zip(datetime_array, lon_array)]

        if site_type == 'afternoon':
            allowed_hours = [11, 12, 13, 14, 15, 16]
        elif site_type == 'night':
            allowed_hours = [23, 0, 1, 2, 3, 4, 5, 6]
        else:
            if 'allowed_hours' in kwargs:
                allowed_hours = kwargs['allowed_hours']
            else:
                allowed_hours = []
        valid_indices = np.array([(d.hour in allowed_hours) for d in local_times])
        return valid_indices

    def shorten_path(self, file_name, keep_N):
        # Given a really long file name with path, shorten to keep the last keep_N elements, including the base name
        atoms = file_name.split(os.sep)
        if len(atoms) <= keep_N:
            return file_name
        else:
            return os.sep.join(atoms[-keep_N:])

    def get_YM_tuples(self):
        # What are the year/month tuples for the current run period?
        cur_date = datetime(self.StartDate.year, self.StartDate.month, 1, 0, 0, 0)
        ym_list = []
        while cur_date < self.EndDate:
            ym_list.append((cur_date.year, cur_date.month))
            cur_date = cur_date + relativedelta(months=1)
        return ym_list

    def get_YMD_tuples(self):
        # What are the year/month/day tuples for the current run period?
        cur_date = datetime(self.StartDate.year, self.StartDate.month, self.StartDate.day, 0, 0, 0)
        ymd_list = []
        while cur_date < self.EndDate:
            ymd_list.append(cur_date.timetuple()[:3])
            cur_date += timedelta(days=1)
        return ymd_list

    def getStationList(self, fileName):
        self.station_name_dict = OrderedDict()
        self.station_name_list = []
        self.station_coords = OrderedDict()

        if not os.path.exists(fileName):
            warn("Station list %s does not exist"%fileName, RuntimeWarning, stacklevel=2)
            lines = []
        else:
            with open(fileName, 'r') as fid:
                lines = fid.readlines()
            # get column order from header line
            header_line = lines[0]
            header_cols = [s.strip().lower() for s in header_line.split()]
            code_col = header_cols.index('code')
            type_col = header_cols.index('type')
            name_col = header_cols.index('name') # better be the last column, otherwise we cannot have names with spaces
            lat_col = header_cols.index('lat')
            lon_col = header_cols.index('lon')
            alt_col = header_cols.index('alt')
            # the rest are data lines
            lines = lines[1:]

        for line in lines:
            data_cols = line.split()
            stat_ID = data_cols[code_col].upper()
            stat_type = data_cols[type_col].upper()
            stat_name = ' '.join(data_cols[name_col:])
            stat_lat = float(data_cols[lat_col])
            stat_lon = float(data_cols[lon_col])
            stat_alt = float(data_cols[alt_col])
            self.station_coords[(stat_ID, stat_type)] = {'lat': stat_lat, 'lon': stat_lon, 'alt': stat_alt}
            self.station_name_dict[(stat_ID, stat_type)] = stat_name
            self.station_name_list.append((stat_ID, stat_type))

    def get_class_from_name(self, class_name):
        _temp = __import__('Observations', fromlist=[class_name])
        try:
           class_from_name = _temp.__dict__[class_name]
           return class_from_name
        except KeyError:
           sys.stderr.write("Class %s not defined in %s.\n"%(class_name, 'Observations'))
           sys.exit()
        except:
           sys.stderr.write("Unknown error importing %s\n"%class_name)
           sys.exit()

    def create_point_observation_structure( self):
        # create dictionary to contain observation info to be read from rc file:
        self.PointObservation = {}
        for tracer in self.species:
            self.PointObservation[tracer] = {}
            self.PointObservation[tracer]['obs_class'] = self.rcf.get(tracer+'.obs.point.class')

    def create_sat_observation_structure( self):
        # create dictionary to contain observation info to be read from rc file:
        self.SatObservation = {}
        for tracer in self.species:
            self.SatObservation[tracer] = {}
            self.SatObservation[tracer]['obs_class'] = self.rcf.get(tracer+'.obs.sat.class')

    def GetZoomRegions(self):
        """
        Reads a config file to get zoom region info
        """
        self.zoom_regions_names = self.rcf.get('regions').split()
        xbeg = []
        xend = []
        im = []
        ybeg = []
        yend = []
        jm = []
        self.zoom_info = defaultdict(dict)
        for region in self.zoom_regions_names:
            xbeg.append(self.rcf.get('region.'+region+'.xbeg','float'))
            self.zoom_info[region]['xbeg'] = self.rcf.get('region.'+region+'.xbeg','float')
            ybeg.append(self.rcf.get('region.'+region+'.ybeg','float'))
            self.zoom_info[region]['ybeg'] = self.rcf.get('region.'+region+'.ybeg','float')
            xend.append(self.rcf.get('region.'+region+'.xend','float'))
            self.zoom_info[region]['xend'] = self.rcf.get('region.'+region+'.xend','float')
            yend.append(self.rcf.get('region.'+region+'.yend','float'))
            self.zoom_info[region]['yend'] = self.rcf.get('region.'+region+'.yend','float')
            im.append(self.rcf.get('region.'+region+'.im','int'))
            self.zoom_info[region]['im'] = self.rcf.get('region.'+region+'.im','int')
            jm.append(self.rcf.get('region.'+region+'.jm','int'))
            self.zoom_info[region]['jm'] = self.rcf.get('region.'+region+'.jm','int')
            # Store the dx and dy values as well
            self.zoom_info[region]['dx'] = (self.zoom_info[region]['xend'] - self.zoom_info[region]['xbeg'])/self.zoom_info[region]['im']
            self.zoom_info[region]['dy'] = (self.zoom_info[region]['yend'] - self.zoom_info[region]['ybeg'])/self.zoom_info[region]['jm']
        self.zoom_regions_lon = list(zip(xbeg,xend,im))
        self.zoom_regions_lat = list(zip(ybeg,yend,jm))

    def GetZoomRegion(self,loc_array):
        """
        Given an array of (lat, lon) pairs, returns an array of region indices where they belong
        """
        refinement_factors = np.array(self.zoom_region_xref[1:]) * np.array(self.zoom_region_yref[1:])
        region_order = argsort(refinement_factors)[::-1]
        indices = np.zeros(len(loc_array), np.int16) # the output array
        region_indices = list(range(1,len(self.zoom_regions_names)+1)) # 1,2,3,4,... the index of the zoom region
        for i,location in enumerate(loc_array):
            for idx in region_order:
                if self.zoom_regions_lat[idx,0] <= location[0] <= self.zoom_regions_lat[idx,1] and self.zoom_regions_lon[idx,0] <= location[1] <= self.zoom_regions_lon[idx,1]:
                    break
            indices[i] = region_indices[idx]
        return indices

    def putDateString(self, input_string, file=True):
        output_string = input_string
        for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
            for i, t in zip([1,2], [self.StartTime, self.EndTime]):
                rep_string = '<%1s%1i>'%(atom, i)
                form_string = '%%%1s'%atom
                output_string = output_string.replace(rep_string, t.strftime(form_string))
        # Now add the subdir_tag
        if file:
            dirname, filename = os.path.split(output_string)
            output_string = os.path.join(dirname, self.subdir_tag, filename)
        else:
            output_string = os.path.join(output_string, self.subdir_tag)
        return output_string

    def copyOutputToInput(self):
        """
        For an OSSE, we create a bunch of input files with sampling locations prescribed by the virtual network,
        with dummy concentrations. Then we run TM5 forward with 'true' fluxes to produce pseudo-obs. This routine
        copies over the pseudo-obs to the input files.
        """
        # First, the point files
        if self.rcf.get('output.point', 'bool'):
            track_dir = self.putDateString(self.rcf.get('output.dir'))
            track_dir = os.path.join(track_dir, 'point')
            all_track_files = glob.glob(os.path.join(track_dir, 'point_output*.nc4'))
            input_dir = self.rcf.get('output.point.input.dir')
            for track_file in tqdm(all_track_files, desc='Copying point observations', ncols=tqdm_cols):
                bname = os.path.basename(track_file)
                bname = bname.replace('output', 'input')
                input_file = os.path.join(input_dir, bname)
                with my_Dataset(input_file, 'a') as fid_i, my_Dataset(track_file, 'r') as fid_o:
                    for tracer in self.species:
                        in_mix = fid_i.groups[tracer].variables['mixing_ratio'][:]
                        # keep track of which obs were filled in
                        filled_in = np.zeros(len(in_mix), np.int8)
                        n_obs = 0

                        for region in fid_o.groups:
                            ipos = fid_o.groups[region].groups[tracer].variables['id'][:] - 1
                            out_mix = fid_o.groups[region].groups[tracer].variables['mixing_ratio'][:]
                            in_mix[ipos] = out_mix
                            filled_in[ipos] = 1
                            n_obs += len(fid_o.groups[region].groups[tracer].dimensions['samples'])

                        fid_i.groups[tracer].variables['mixing_ratio'][:] = in_mix

                        if 'copied_from_output' in fid_i.groups[tracer].variables.keys():
                            v = fid_i.groups[tracer].variables['copied_from_output']
                        else:
                            v = fid_i.groups[tracer].createVariable('copied_from_output', np.int8, ('id',))
                            v.comment = '1 => mixing_ratio filled in from a departure file, 0 => mixing_ratio as this file was created'
                        v[:] = filled_in

                        # check if total number of obs match
                        if n_obs != len(fid_i.groups[tracer].dimensions['id']):
                            print("=========================")
                            print("Number of observations in %s = %i"%(os.path.basename(track_file), n_obs))
                            print("Number of observations in %s = %i"%(os.path.basename(input_file), len(fid_i.groups[tracer].dimensions['id'])))
                            print("=========================")
                    setattr(fid_i, 'obs_simulated', 1)

        # Now, satellite files
        if self.rcf.get('output.satellite', 'bool'):
            track_dir = self.putDateString(self.rcf.get('output.dir'))
            track_dir = os.path.join(track_dir, 'satellite')
            all_dep_files = glob.glob(os.path.join(track_dir, 'sat-track_departures*.nc4'))
            input_dir = self.rcf.get('output.satellite.output.directory')
            for dep_file in tqdm(all_dep_files, desc='Copying column obs', ncols=tqdm_cols):
                bname = os.path.basename(dep_file)
                last_part = bname.split('_')[2] # something like '20100222.nc4'
                track_file = os.path.join(track_dir, 'sat-track_%s'%last_part)
                input_file = os.path.join(input_dir, 'inputfile_%s'%last_part)
                with my_Dataset(input_file, 'a') as fid_i, my_Dataset(dep_file, 'r') as fid_d, my_Dataset(track_file, 'r') as fid_t:
                    for tracer in self.species:
                        if tracer not in fid_i.groups:
                            continue # next tracer
                        
                        n_obs = 0
                        try:
                            instrument_nums = fid_i.groups[tracer].variables['instrument_nums'][:]
                        except KeyError:
                            instrument_nums = np.unique(fid_i.groups[tracer].variables['instrument'][:])

                        for i_instr in instrument_nums:
                            instr_grp = 'instrument_%02i'%i_instr
                            instr_name = getattr(fid_i.groups[tracer].groups[instr_grp], 'instrument_name')
                            in_mix_var = self.rcf.get('satellite.%s.%s.xgas_var'%(tracer, instr_name), default='column_mixing')
                            in_mix = fid_i.groups[tracer].groups[instr_grp].variables[in_mix_var][:]

                            # also keep track of whether all the obs were copied from the departures file, or some are original
                            obs_copied = np.zeros(len(in_mix), np.int8)

                            # get the possible regions, need to compute here to avoid 'bias_params'
                            possible_regions = self.rcf.get('regions').split()
                            dep_file_regions = [reg for reg in possible_regions if reg in fid_d.groups.keys()]

                            for region in dep_file_regions:
                                instr_pos = fid_t.groups[region].groups[tracer].variables['instrument_positions'][:] - 1
                                input_pos = fid_t.groups[region].groups[tracer].variables['input_positions'][:] - 1
                                instrument = fid_i.groups[tracer].variables['instrument'][:][input_pos]
                                out_mix = fid_d.groups[region].groups[tracer].variables['modeled_column'][:]

                                # which modeled columns belong to this instrument?
                                instr_idx = (instrument == i_instr) # boolean
                                instr_pos = instr_pos[instr_idx]
                                in_mix[instr_pos] = out_mix[instr_idx]

                                obs_copied[instr_pos] = 1

                                n_obs += len(instr_pos)

                            fid_i.groups[tracer].groups[instr_grp].variables[in_mix_var][:] = in_mix

                            if 'copied_from_output' in fid_i.groups[tracer].groups[instr_grp].variables:
                                copy_var = fid_i.groups[tracer].groups[instr_grp].variables['copied_from_output']
                            else:
                                copy_var = fid_i.groups[tracer].groups[instr_grp].createVariable('copied_from_output', np.int8, ('n_obs_instr',))
                            copy_var[:] = obs_copied
                            setattr(copy_var, 'comment', '%i of %i obs were copied over'%(obs_copied.sum(), len(obs_copied)))

                        # for satellites, the sampling strategy was symmetric to begin with, so change nothing
                        # check if the total number of obs match
                        if n_obs != len(fid_i.groups[tracer].dimensions['n_obs']):
                            print("=========================")
                            print("Number of observations in %s = %i"%(os.path.basename(dep_file), n_obs))
                            print("Number of observations in %s = %i"%(os.path.basename(input_file), len(fid_i.groups[tracer].dimensions['n_obs'])))
                            print("=========================")

                    setattr(fid_i, 'obs_simulated', np.int32(1))

    def DoNotAssim(self, platform, block_type='latlon', **kwargs):
        # Sometimes we need to not assimilate measurements in a certain geographical area and time, for debugging purposes. This increases the MDM for
        # all or some tracers in some geographical area during some time period. The list of tracers should be provided in kwargs as 'tracers=[X,Y,Z]'
        # etc. If that is not provided, the masking is done for all tracers.
        if 'tracers' in kwargs:
            tracers_to_mask = kwargs['tracers']
        else:
            tracers_to_mask = self.species

        if not block_type.lower() == 'latlon':
            raise ValueError('Only masking by latlon box has been implemented so far')

        # Read the the lat/lon box from the rc file, by default masking nothing
        lat_min = self.rcf.get('%s.unassimilate.lat.min'%platform, 'float', default=90.0) # remember, the goal is to not mask anything by default
        lat_max = self.rcf.get('%s.unassimilate.lat.max'%platform, 'float', default=-90.0)
        lon_min = self.rcf.get('%s.unassimilate.lon.min'%platform, 'float', default=180.0)
        lon_max = self.rcf.get('%s.unassimilate.lon.max'%platform, 'float', default=-180.0)
        date_str_min = self.rcf.get('%s.unassimilate.date.min'%platform, default='2200-01-01 00:00:00')
        date_str_max = self.rcf.get('%s.unassimilate.date.max'%platform, default='1800-01-01 00:00:00')
        date_min = datetime.strptime(date_str_min, '%Y-%m-%d %H:%M:%S')
        date_max = datetime.strptime(date_str_max, '%Y-%m-%d %H:%M:%S')

        if platform == 'point':
            file_list = glob.glob(os.path.join(self.rcf.get('output.point.input.dir'), 'point_input*.nc4'))
            for file_name in file_list:
                with my_Dataset(file_name, 'a') as fid:
                    for tracer, tracer_data in fid.groups.items():
                        if tracer not in tracers_to_mask:
                            continue

                        unassim_mdm = self.rcf.get('%s.%s.unassimilate.mdm'%(tracer, platform), 'float')

                        lats = tracer_data.variables['lat'][:]
                        lons = tracer_data.variables['lon'][:]
                        dates = np.array([datetime(*d) for d in tracer_data.variables['date_components'][:]])
                        mdm = tracer_data.variables['mixing_ratio_error'][:]

                        idx = np.logical_and.reduce((
                            lats >= lat_min, lats < lat_max,
                            lons >= lon_min, lons < lon_max,
                            dates >= date_min, dates < date_max,
                            ))

                        mdm[idx] = unassim_mdm
                        tracer_data.variables['mixing_ratio_error'][:] = mdm

                    print('%i measurements of %s in %s will not be assimilated'%(idx.sum(), tracer, self.shorten_path(file_name, 4)))

        elif platform == 'satellite':
            # This gets complicated, because there can be multiple satellite instruments
            raise RuntimeError('Masking for satellite soundings has not been implemented, please finish coding')

            file_list = glob.glob(os.path.join(self.rcf.get('output.satellite.output.directory'), self.rcf.get('output.satellite.ipfile.prefix')+'*.nc4'))
            for file_name in file_list:
                with my_Dataset(file_name, 'a') as fid:
                    for tracer, tracer_data in fid.groups.items():
                        if tracer not in tracers_to_mask:
                            continue

                        unassim_mdm = self.rcf.get('%s.%s.unassimilate.mdm'%(tracer, platform), 'float')

                        lats = tracer_data.variables['latitude'][:]
                        lons = tracer_data.variables['longitude'][:]
                        dates = np.array([datetime(*d) for d in tracer_data.variables['cdate'][:]])

    def writePointFile(self):
        """
        This overwrites the basic writePointFile, so that the point file gets a YYYYMM[DD] tag.
        """
        dir_name = self.rcf.get('output.point.input.dir')
        if self.point_split_period == 'a':
            file_name = 'point_input.nc4'
        elif self.point_split_period == 'y':
            file_name = self.StartDate.strftime("point_input_%Y.nc4")
        elif self.point_split_period == 'm':
            file_name = self.StartDate.strftime("point_input_%Y%m.nc4")
        elif self.point_split_period == 'd':
            file_name = self.StartDate.strftime("point_input_%Y%m%d.nc4")
        point_file = os.path.join(dir_name, file_name)

        if os.path.exists(point_file):
            os.remove(point_file)
        # only create a file if there are observations to write
        total_obs = 0
        for tracer in self.species:
            total_obs += self.PointObservation[tracer]['dimensions']['id']
        if total_obs == 0:
            return

        checkDir(point_file)
        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}

        with my_Dataset(point_file, 'w') as file_id:
            file_id.createDimension('idate', 6)
            for tracer in self.species:
                # If a certain tracer is not to be assimilated, set its error very high
                assim_tracer = self.rcf.get('%s.point.assimilate'%tracer, 'bool', default=True)
                if not assim_tracer:
                    n_obs = self.PointObservation[tracer]['dimensions']['id']
                    junk_mdm = self.rcf.get('%s.point.unassimilate.mdm'%tracer, 'float')
                    self.PointObservation[tracer]['mixing_ratio_error'] = junk_mdm * np.ones(n_obs, dtype=np.float64)

                # Do we need to create a group for this tracer? Are there obs?
                nobs_tracer = self.PointObservation[tracer]['dimensions']['id']
                if nobs_tracer == 0:
                    continue

                fid = file_id.createGroup(tracer)
                for dim_name, dim_len in self.PointObservation[tracer]['dimensions'].items():
                    fid.createDimension(dim_name, dim_len)

                for var_name, var_shape in self.PointObservation[tracer]['variable_shapes'].items():
                    try:
                        var_value = self.PointObservation[tracer][var_name]
                        if type(var_value[0]) is np.str_:
                            v = fid.createVariable(var_name, str, var_shape)
                        else:
                            v = fid.createVariable(var_name, var_value.dtype, var_shape, **comp_args)
                        v[:] = var_value
                    except:
                        print("Error writing variable %s for tracer %s to file %s"%(var_name, tracer, point_file))
                        raise

                    if var_name in self.PointObservation[tracer]['variable_attrs']:
                        try:
                            for attr_name, attr_value in self.PointObservation[tracer]['variable_attrs'][var_name]:
                                setattr(v, attr_name, attr_value)
                        except:
                            print("Error writing attributes of variable %s for tracer %s to file %s"%(var_name, tracer, point_file))
                            raise

                for attr_name, attr_value in self.PointObservation[tracer]['attr_dict'].items():
                    setattr(fid, attr_name, attr_value)

        self.log_message(self.point_obs_log_file, "Wrote %s"%point_file, True)

    def writeSatFile(self):
        output_dir = self.rcf.get('output.satellite.output.directory')
        output_pfx = self.rcf.get('output.satellite.ipfile.prefix')
        if self.sat_split_period == 'm':
            fileName = os.path.join(output_dir, output_pfx + self.StartDate.strftime("%Y%m") + ".nc4")
        elif self.sat_split_period == 'd':
            fileName = os.path.join(output_dir, output_pfx + self.StartDate.strftime("%Y%m%d") + ".nc4")
        if os.path.exists(fileName):
            os.remove(fileName)

        # only create a file if there are observations to write
        total_obs = 0
        for tracer in self.species:
            total_obs += self.SatObservation[tracer]['dimensions']['n_obs']
        if total_obs == 0:
            return

        checkDir(fileName)
        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}

        with my_Dataset(fileName, 'w') as fid:
            fid.createDimension('idate', 6)
            for tracer in self.species:
                if self.SatObservation[tracer]['dimensions']['n_obs'] > 0:
                    gid = fid.createGroup(tracer)
                    # create the dimensions common to all instruments
                    for dim_name, dim_len in self.SatObservation[tracer]['dimensions'].items():
                        gid.createDimension(dim_name, dim_len)
                    # create the attributes common to the file
                    for attr_name, attr_value in self.SatObservation[tracer]['file_attrs'].items():
                        setattr(gid, attr_name, attr_value)
                    # create the variables common to all instruments
                    for var_name, var_shape in self.SatObservation[tracer]['variable_shapes'].items():
                        var_value = self.SatObservation[tracer][var_name]
                        v = gid.createVariable(var_name, var_value.dtype, var_shape, **comp_args)
                        v[:] = var_value
                        if var_name in self.SatObservation[tracer]['variable_attrs']:
                            for attr_name, attr_value in self.SatObservation[tracer]['variable_attrs'][var_name]:
                                setattr(v, attr_name, attr_value)

                    # now loop through instruments
                    #n_instr = self.SatObservation[tracer]['dimensions']['instruments']
                    for i_instr in self.SatObservation[tracer]['instrument_nums']:
                    #for i_instr in range(1,n_instr+1):
                        instr_grp = 'instrument_%02i'%i_instr
                        igid = gid.createGroup(instr_grp)
                        # write the group attributes for this instrument
                        for attr_name, attr_value in self.SatObservation[tracer][instr_grp]['grp_attrs'].items():
                            setattr(igid, attr_name, attr_value)
                        # create the dimensions specific to this instrument
                        for dim_name, dim_len in self.SatObservation[tracer][instr_grp]['dimensions'].items():
                            igid.createDimension(dim_name, dim_len)
                        # now write the variables specific to this instrument
                        for var_name, var_shape in self.SatObservation[tracer][instr_grp]['variable_shapes'].items():
                            try:
                                var_value = self.SatObservation[tracer][instr_grp][var_name]
                                v = igid.createVariable(var_name, var_value.dtype, var_shape, **comp_args)
                                v[:] = var_value
                            except:
                                print('Error writing values of %s'%var_name)
                                print('shape of array = ', var_value.shape)
                                print('shape in file = ', v.shape)
                                print('dimension in file = ', v.dimensions)
                                print('dimension created = ', var_shape)
                                raise

                            if var_name in self.SatObservation[tracer][instr_grp]['variable_attrs']:
                                for attr_name, attr_value in self.SatObservation[tracer][instr_grp]['variable_attrs'][var_name]:
                                    setattr(v, attr_name, attr_value)

class MakeSyntheticObs_point(Observations):
    """
    Sometimes it is necessary to make synthetic observations -- for all tracers -- that lie within a specific zoom region.
    For example, I may want to test the 4DVAR system with N observations within the innermost zoom region, M within the
    first layer of halo cells, etc.
    """
    def __init__(self, *args, **kwargs):
        super(MakeSyntheticObs_point, self).__init__(*args, **kwargs)

    def readRcKeys(self):
        # For N zoom regions, there are N-1 halo cell regions
        self.obs_num_dict = {}
        for region in self.zoom_regions_names:
            self.obs_num_dict[region] = self.rcf.get('point.%s.synthetic.num.obs.%s'%(self.tracer,region), 'int', default=0)
        if len(self.zoom_regions_names) > 1:
            for region in self.zoom_regions_names[1:]:
                self.obs_num_dict['%s.halo'%region] = self.rcf.get('point.%s.synthetic.num.obs.%s.halo'%(self.tracer,region), 'int', default=0)
        self.mean_obs = self.rcf.get('point.%s.synthetic.mean.obs'%self.tracer, 'float')
        self.std_obs = self.rcf.get('point.%s.synthetic.std.obs'%self.tracer, 'float')
        self.mdm = self.rcf.get('point.%s.synthetic.mdm'%self.tracer, 'float')
        self.sampling_strategies = [int(s) for s in self.rcf.get('point.%s.synthetic.sampl_strategies'%self.tracer).split()]
        # To create realistic altitudes, we need a topo map
        self.topo_file = self.rcf.get('topo.database')
        self.createTopoMap()
        # Make a dictionary of all children regions for every parent region
        self.child_dict = defaultdict(list)
        for region in self.zoom_regions_names:
            parent = self.rcf.get('region.%s.parent'%region)
            self.child_dict[parent].append(region)

    def in_region(self, lat, lon, region):
        # Checks whether (lat,lon) is in a rectangular box defined by the region boundaries
        # This does not account for halo cells!
        ret_val = (self.zoom_info[region]['xbeg'] < lon < self.zoom_info[region]['xend'])
        ret_val = ret_val and (self.zoom_info[region]['ybeg'] < lat < self.zoom_info[region]['yend'])
        return ret_val

    def createTopoMap(self):
        """
        Create a lat/lon array of the topography in meters, which will be used for creating the altitudes of synthetic observations
        """
        with my_Dataset(self.topo_file, 'r') as fid:
            topo = fid.variables['TerrainHeight'][:]
            ocean_value = fid.Ocean_value
        self.topo_alt = topo.astype(np.float64)
        self.topo_alt[where(topo == ocean_value)] = 1.0
        # Now add 100 meters as buffer
        self.topo_alt += 100.0

    def createObs(self, region, num_obs, exclude_parent, halo=False):
        if not halo:
            # Create observations for a region excluding the halo cells, and excluding all child regions
            if exclude_parent:
                parent = self.rcf.get('region.%s.parent'%region)
                xbeg = self.zoom_info[region]['xbeg'] + self.zoom_info[parent]['dx'] + 0.00001
                xend = self.zoom_info[region]['xend'] - self.zoom_info[parent]['dx']
                ybeg = self.zoom_info[region]['ybeg'] + self.zoom_info[parent]['dy'] + 0.00001
                yend = self.zoom_info[region]['yend'] - self.zoom_info[parent]['dy']
            else:
                xbeg = self.zoom_info[region]['xbeg'] + 0.00001
                xend = self.zoom_info[region]['xend']
                ybeg = self.zoom_info[region]['ybeg'] + 0.00001
                yend = self.zoom_info[region]['yend']
            # now make the obs, excluding child regions
            random_lats = np.zeros(num_obs, np.float64)
            random_lons = np.zeros(num_obs, np.float64)
            valid_obs = 0
            children = self.child_dict[region]
            while valid_obs < num_obs:
                lat = (yend-ybeg) * random.random_sample() + ybeg
                lon = (xend-xbeg) * random.random_sample() + xbeg
                in_child = False
                for child in children:
                    in_child = in_child or self.in_region(lat, lon, child)
                if not in_child:
                    random_lats[valid_obs] = lat
                    random_lons[valid_obs] = lon
                    valid_obs += 1
        else:
            # Create observations only within the halo region
            parent = self.rcf.get('region.%s.parent'%region)
            xbeg_out = self.zoom_info[region]['xbeg'] + 0.00001
            xbeg_in  = xbeg_out + self.zoom_info[parent]['dx']
            xend_out = self.zoom_info[region]['xend']
            xend_in  = xend_out - self.zoom_info[parent]['dx']
            ybeg_out = self.zoom_info[region]['ybeg'] + 0.00001
            ybeg_in  = ybeg_out + self.zoom_info[parent]['dy']
            yend_out = self.zoom_info[region]['yend']
            yend_in  = yend_out - self.zoom_info[parent]['dy']
            valid_obs = 0
            random_lats = np.zeros(num_obs, np.float64)
            random_lons = np.zeros(num_obs, np.float64)
            while valid_obs < num_obs:
                lat = (yend_out-ybeg_out) * random.random_sample() + ybeg_out
                lon = (xend_out-xbeg_out) * random.random_sample() + xbeg_out
                if lat < ybeg_in or lat > yend_in or lon < xbeg_in or lon > xend_in:
                    random_lats[valid_obs] = lat
                    random_lons[valid_obs] = lon
                    valid_obs += 1
        return random_lats, random_lons

    def createObservations(self):
        # Generate the lats and lons first
        lats = []
        lons = []
        for region in self.zoom_regions_names:
            globe = self.rcf.get('region.%s.parent'%region) == 'globe'
            n_obs = self.obs_num_dict[region]
            if globe:
                r_lats, r_lons = self.createObs(region, n_obs, False, False)
            else:
                r_lats, r_lons = self.createObs(region, n_obs, True, False)
            lats.extend(list(r_lats))
            lons.extend(list(r_lons))
        if len(self.zoom_regions_names) > 1:
            for region in self.zoom_regions_names[1:]:
                n_obs = self.obs_num_dict['%s.halo'%region]
                r_lats, r_lons = self.createObs(region, n_obs, None, True)
                lats.extend(list(r_lats))
                lons.extend(list(r_lons))
        # How many observations in total?
        n_obs = len(lats)
        # Create the times
        time_start = date2num(self.StartDate, units='seconds since 1900-01-01 00:00:00-0:00', calendar='standard') + 0.0001
        time_end = date2num(self.EndDate, units='seconds since 1900-01-01 00:00:00-0:00', calendar='standard')
        r_times = (time_end-time_start) * random.random_sample(n_obs) + time_start
        r_times.sort()
        r_times = [num2date(d, units='seconds since 1900-01-01 00:00:00-0:00', calendar='standard') for d in r_times]
        # Store them in a dictionary
        self.write_dict = {}
        self.write_dict['times'] = np.array([d.timetuple()[:6] for d in r_times], np.int16)
        self.write_dict['lat'] = np.array(lats, np.float64)
        self.write_dict['lon'] = np.array(lons, np.float64)
        nlat, nlon = self.topo_alt.shape
        lat_array = linspace(-90.,90.,nlat+1)
        lon_array = linspace(-180.,180.,nlon+1)
        self.write_dict['alt'] = np.zeros(n_obs, np.float64)
        for i, (lat, lon) in enumerate(zip(lats,lons)):
            lat_idx = lat_array.searchsorted(lat) - 1
            lon_idx = lon_array.searchsorted(lon) - 1
            self.write_dict['alt'][i] = self.topo_alt[lat_idx, lon_idx]
        # Now create the mixing ratios
        self.write_dict['mix'] = self.std_obs * random.standard_normal(n_obs) + self.mean_obs
        self.write_dict['mix_std'] = self.mdm * np.ones(n_obs, np.float64)
        # Sampling strategy should be chosen from the list self.sampling_strategies
        self.write_dict['samp_strat'] = random.choice(self.sampling_strategies, size=n_obs).astype(np.int16)
        # For sampling strategy 4, we need a specification of the time window lengths
        random_window_lengths = random.random_integers(3600, 604800, size=n_obs) # between 1 hour and 1 week
        self.write_dict['tw_length'] = where(self.write_dict['samp_strat'] == 4, random_window_lengths, 0)

    def __call__(self):
        self.createObservations()
        n_obs = len(self.write_dict['mix'])
        self.PointObservation[self.tracer]['dimensions'] = {'id': n_obs}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        self.PointObservation[self.tracer]['id'] = arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = self.write_dict['lat']
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = self.write_dict['lon']
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = self.write_dict['alt']
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = self.write_dict['mix'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio_error'] = self.write_dict['mix_std']
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)

        self.PointObservation[self.tracer]['date_components'] = self.write_dict['times']
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = self.write_dict['samp_strat']
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['time_window_length'] = self.write_dict['tw_length'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['time_window_length'] = ('id',)

        self.PointObservation[self.tracer]['station_id'] = arange(1, n_obs+1, dtype=np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

class MakePerfectObs(Observations):
    """
    We would like to test a CO+CO2 inversion system against individual CO and CO2 systems. The problem is that since we
    are not iterating up to perfect convergence, the intermediate state of the joint tracer system will be different
    from the intermediate states of the single tracer systems. So Maarten suggested that I could manufacture observations
    for one of the tracers in a joint tracer system that are perfect, so only the second tracer contributes to the cost
    function. To take an example:

    (1) Run CO forward with prior fluxes and create modeled total columns and point observations.
    (2) Copy over those modeled total columns and point observations into CO observations assimilated by a CO+CO2
        system.
    (3) Run a CO+CO2 system for N iterations. Since the CO observations match the prior CO fluxes, the CO flux
        should not be changed. Only the CO2 flux should be changed.
    (4) The posterior CO2 flux from the aforementioned CO+CO2 optimization should be identical to the posterior
        CO2 flux from a CO2-only optimization after N iterations.

    This class contains methods to do step (2), i.e., copy over modeled observations of one tracer into the observations
    to be assimilated in a joint tracer inversion.
    """
    def __init__(self, *args, **kwargs):
        super(MakePerfectObs, self).__init__(*args, **kwargs)
        self.tracer_name = self.rcf.get('my.tracer.name')
        # hack to shut up things which need subdir_tag
        self.subdir_tag = ''
        # if we want to ignore an obs during assimilation, we set the error for
        # that particular obs to this factor times the maximum observed value
        self.inflate_error_factor = self.rcf.get('unassimilated.obs.error.factor', 'float', default=1.0E15)

    def readPointObs(self, tracer, base='var4d'):
        # read modeled point obs from 1-tracer output folders
        joint_op_dir = self.putDateString(self.rcf.get('output.dir'))
        # both the base and the tracer are potentially different
        tracer_op_dir = joint_op_dir.replace(self.tracer_name, tracer)
        tracer_op_dir = tracer_op_dir.replace(self.rcf.get('my.branch'), base)
        id_list = []
        meas_list = []
        ip_file = os.path.join(tracer_op_dir, 'point_output.nc4')
        print("Reading point observations from %s for tracer %s"%(ip_file, tracer))
        with my_Dataset(ip_file, 'r') as fid:
            for region in fid.groups.keys():
                if len(fid.groups[region].dimensions['samples']) > 0:
                    id_list.extend(fid.groups[region].variables['id'][:] - 1)
                    meas_list.extend(fid.groups[region].variables['mixing_ratio'][:])
        return {'id': np.array(id_list), 'model': np.array(meas_list)}

    def readSatObs(self, tracer, base='var4d'):
        # read modeled total columns from 1-tracer output folders
        joint_op_dir = self.putDateString(self.rcf.get('output.dir'))
        # both the base and the tracer are potentially different
        tracer_op_dir = joint_op_dir.replace(self.tracer_name, tracer)
        tracer_op_dir = tracer_op_dir.replace(self.rcf.get('my.branch'), base)
        glob_patt = os.path.join(tracer_op_dir, 'sat-track_departures_[0-9]*.nc4')
        dep_files = glob.glob(glob_patt)
        ret_dict = {}
        for file_name in dep_files:
            ymd_string = os.path.splitext(file_name)[0].split('_')[-1]
            meas_list = []
            id_list = []
            print("Reading satellite observations from %s for tracer %s"%(file_name, tracer))
            with my_Dataset(file_name, 'r') as fid:
                for region in fid.groups.keys():
                    valid = fid.groups[region].variables['valid_departure'][:]
                    idx = where(valid == 1)[0]
                    ids = fid.groups[region].variables['input_index'][:][idx]
                    cols = fid.groups[region].variables['modeled_column'][:][idx]
                    meas_list.extend(cols)
                    id_list.extend(ids)
            ret_dict[ymd_string] = {'id': np.array(id_list), 'model': np.array(meas_list)}
        return ret_dict

    def writeSatObs(self, tracer, sat_dict):
        # write out the 'perfect' sat observtions to the 2-tracer sat input files
        input_dir = os.path.join(self.rcf.get('input.dir'), 'satellites')
        for ymd_tuple, sat_data in sat_dict.items():
            sat_file = os.path.join(input_dir, 'inputfile_'+ymd_tuple+'.nc4')
            print("Writing observations for tracer %s to %s"%(tracer, sat_file))
            with my_Dataset(sat_file, 'a') as fid:
                obs = fid.groups[tracer].variables['column_mixing'][:]
                obs[sat_data['id']] = sat_data['model']
                fid.groups[tracer].variables['column_mixing'][:] = obs
                obs_err = fid.groups[tracer].variables['sigma_column_mixing'][:]
                uniform_large_error = self.inflate_error_factor * abs(sat_data['model']).max()
                obs_err[sat_data['id']] = uniform_large_error
                fid.groups[tracer].variables['sigma_column_mixing'][:] = obs_err

    def copyObs(self, tracer):
        data_dict = self.readPointObs(tracer)
        self.writePointObs(tracer, data_dict)
        data_dict = self.readSatObs(tracer)
        self.writeSatObs(tracer, data_dict)
        del data_dict
