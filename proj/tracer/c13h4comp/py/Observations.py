#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function # We have to switch anyway, no benefit in complaining
from __future__ import unicode_literals

import sys, os, glob
sys.dont_write_bytecode = True

import warnings
warnings.simplefilter('always', UserWarning)

from collections import defaultdict, OrderedDict, Counter
from datetime import datetime, timedelta
import numpy as np
from Utilities import checkDir

from Observations_base import Observations
from helper_functions import isclose, my_Dataset, decimal_date

class CH4_NOAA_IDS(Observations):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS, self).__init__(*args, **kwargs)
        self.input_folder = self.rcf.get('schwietzke.ids.obs.folder')
        self.static_platforms = self.rcf.get('schwietzke.ids.static.platforms').split()

        site_id_save_file = self.rcf.get('output.point.site_id.dict')
        bname = os.path.basename(site_id_save_file)
        bname = 'CH4_%s'%bname
        self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        self.latest_site_id = 1
        self.site_id_dict = {}

    def GetFileList(self):
        # Since the structure of C and C13 obs are the same, we need to decide whether to read ch4 obs or c13 obs
        self.is_c13 = False
        if self.rcf.get('my.tracer.name').lower().startswith('c13'): # tracer combination c13h4comp
            self.is_c13 = True
        if self.tracer == 'CD13C': # C13 part of the dual tracer inversion
            self.is_c13 = True

        if self.is_c13:
            file_list = glob.glob(os.path.join(self.input_folder, '*_ch4c13_*_*_*.nc')) # e.g., CVO_ch4c13_surface_event_MPI-BGC.nc
        else:
            file_list = glob.glob(os.path.join(self.input_folder, '*_ch4_*_*_*.nc')) # e.g., BSC_ch4_surface_event_NOAA.nc

        return file_list

    def ParseFile(self, file_name, **kwargs):
        base_name = os.path.splitext(os.path.basename(file_name))[0] # e.g., BSC_ch4_surface_event_NOAA
        site_code = base_name.split('_')[0]
        species   = base_name.split('_')[1]
        platform = base_name.split('_')[2]
        timefreq = base_name.split('_')[3]
        lab = base_name.split('_')[4]

        unassim_mdm = self.rcf.get('%s.point.unassimilate.mdm'%self.tracer, 'float')
        ret_dict = {}

        # If we have already assembled CH4 obs, and want the site IDs for the C13 obs to be consistent, then we might not
        # want to create new site IDs if the C13 code does not find a matching one.
        use_prev_site_dict = kwargs['use_prev_site_dict'] if 'use_prev_site_dict' in kwargs else False
        ref_base_name = kwargs['ref_base_name'] if 'ref_base_name' in kwargs else base_name

        # Should we filter by local time?
        cats_to_filter_by_lst = self.rcf.get('timefreq.to_filter.local_time', default='').split()
        filter_by_tod = timefreq in cats_to_filter_by_lst

        # Any other restrictions to put on this file?
        restrict_dict = {}
        try:
            restrict_line = self.rcf.get('restrict.%s'%base_name)
            atoms = restrict_line.split(';')
            for atom in atoms:
                var_name,var_min,var_max = atom.split(',')
                restrict_dict[var_name.strip()] = (float(var_min), float(var_max))
        except KeyError:
            pass

        # Unicode warning sign
        warn_char = u'\u274c'

        start_time_decimal = decimal_date(self.StartTime)
        end_time_decimal = decimal_date(self.EndTime)

        with my_Dataset(file_name, 'r') as fid, warnings.catch_warnings():
            # Stupid netCDF4 throws RuntimeWarnings galore even if no values are masked
            warnings.simplefilter("ignore", RuntimeWarning)

            decimal_year = fid.variables['time_decimal'][:]
            idx = np.logical_and(decimal_year >= start_time_decimal, decimal_year < end_time_decimal)

            if idx.sum() == 0:
                return ret_dict

            # For static platforms, we need the number of unique altitudes before any filtering. Otherwise, let's say during
            # a certain period only one altitude is present, then that becomes site type F1. Later, at a different period, if
            # the altitude changes, that is also called F1 because the second period does not know about the first period.
            # E.g., at MWO, most of the samples have altitude 1774 masl, but a few have 1770.58 masl.
            if platform in self.static_platforms and not use_prev_site_dict:
                unique_alts_possible = fid.variables['altitude'][:]
                if np.any(np.isnan(unique_alts_possible)):
                    nan_idx = np.isnan(unique_alts_possible)
                    unique_alts_possible = unique_alts_possible[~nan_idx]
                unique_alts_possible = np.unique(unique_alts_possible)

            # Filter out obs where one of the necessary variables (lat, lon, mix, ...) is NaN
            nan_idx = np.zeros(len(idx), bool)
            nan_idx[:] = False # nothing is NaN
            for var_name in ['latitude', 'longitude', 'altitude', 'value', 'value_unc']:
                nan_idx = np.logical_or(nan_idx, np.isnan(fid.variables[var_name][:]))
            # Now nan_idx has a NaN if any one of the variables is NaN
            idx = np.logical_and(idx, ~nan_idx)

            # sometimes invalid measurements are denoted by -9999 (grr...), and sometimes they're denoted by +9999 (which I will not even attempt to filter!)
            neg_idx = fid.variables['value'][:] > -1000.0
            idx = np.logical_and(idx, neg_idx)

            # and sometimes altitudes are negative, latitudes are invalid, etc.
            neg_idx = fid.variables['altitude'][:] > 0.0
            idx = np.logical_and(idx, neg_idx)
            neg_idx = np.abs(fid.variables['latitude'][:]) <= 90.0
            idx = np.logical_and(idx, neg_idx)
            neg_idx = np.abs(fid.variables['longitude'][:]) <= 180.0
            idx = np.logical_and(idx, neg_idx)

            # Also filter out any QC flagged sample
            if 'qcflag' in fid.variables:
                qcflag = np.array([''.join(s.compressed()) for s in fid.variables['qcflag'][:]])
                qc_idx = np.array([s.startswith('..') or s.startswith('.U') for s in qcflag])
                idx = np.logical_and(idx, qc_idx)
            else:
                qcflag = np.array([''] * idx.sum())

            # For NOAA flask pairs, the pairs have not been averaged. So detect the pairs and just take the first element of each pair
            # (they're supposed to be close anyway). The variable 'event_number' used to be a masked array of strings, but now I've
            # convinced Kirk to make them integers.
            evt_num_dtype = fid.variables['event_number'].dtype
            if evt_num_dtype in [np.dtype('int16'), np.dtype('int32'), np.dtype('int64')]:
                event_num = fid.variables['event_number'][:]
            elif evt_num_dtype in [np.dtype('S1')]:
                event_num = np.array([int(''.join(s.compressed())) for s in fid.variables['event_number'][:]])
            else:
                raise ValueError('Do not know how to handle dtype %s for event_number in %s'%(evt_num_dtype, base_name))
            _, unique_list = np.unique(event_num, return_index=True)
            # unique_list contains the indices of the unique event_num, which means that any index not in unique_list is a duplicate
            unique_idx = np.zeros(len(event_num), bool)
            unique_idx[:] = False
            unique_idx[unique_list] = True
            idx = np.logical_and(idx, unique_idx)

            if idx.sum() == 0:
                return ret_dict

            # A print statement here avoids printing file names which do not have any usable data
            print('Parsing {0:5d} obs from {1:s}'.format(idx.sum(), base_name))

            ret_dict['times'] = np.array([datetime(*d) for d in fid.variables['time_components'][:][idx]])
            ret_dict['time_components'] = np.array([d.timetuple()[:6] for d in ret_dict['times']], np.int16)
            ret_dict['lat'] = fid.variables['latitude'][:][idx]
            ret_dict['lon'] = fid.variables['longitude'][:][idx]
            ret_dict['alt'] = fid.variables['altitude'][:][idx]
            ret_dict['mix'] = fid.variables['value'][:][idx]
            ret_dict['mix_err'] = fid.variables['value_unc'][:][idx]
            ret_dict['time_decimal'] = fid.variables['time_decimal'][:][idx]
            ret_dict['qcflag'] = qcflag[idx]
            ret_dict['event_num'] = event_num[idx]

            # For each platform and time frequency, we define a set of sites and labs to assimilate. For all other sites, we simulate
            # but do not assimilate.
            key = 'include.sites.{0:s}.{1:s}.{2:s}'.format(platform, timefreq, lab)
            sites_to_accept = self.rcf.get(key, default='').split()
            if site_code not in sites_to_accept:
                ret_dict['mix_err'][:] = unassim_mdm
                print('{1:>3s} Not assimilating any obs from {0:s}'.format(base_name, warn_char))

            # If we are going to assimilate measurements from this site, a few additional checks need to be performed
            if site_code in sites_to_accept:
                # If the measurements are high frequency and the site is either a continental MBL or mountaintop site, filter
                # by local time. Instead of rejecting the obs, we will assign large uncertainties to the non-preferred times.
                if filter_by_tod:
                    mountaintop_sites = self.rcf.get('filter.hourly.mountaintop.sites').split()
                    if site_code in mountaintop_sites:
                        good_idx = self.filter_by_local_time(ret_dict['times'], ret_dict['lon'], 'night')
                    else:
                        good_idx = self.filter_by_local_time(ret_dict['times'], ret_dict['lon'], 'afternoon')
                    bad_idx = ~good_idx
                    if bad_idx.sum() > 0:
                        print('{4:>3s} Setting MDM of {0:d} {1:s} {2:s} measurements to {3:.1e} to account for local time'.format(
                            bad_idx.sum(), site_code, timefreq, unassim_mdm, warn_char))
                        ret_dict['mix_err'][bad_idx] = unassim_mdm

                # Filter out bogus uncertainties. However, all C13 obs before 2006 have negative uncertainties, because they were not assigned
                # Therefore, for C13 obs just change negative uncertainties to 0.1 per mil, and for CH4 obs set them to unassim_mdm.
                bogus_unc = (ret_dict['mix_err'] <= 0.0).sum()
                if bogus_unc > 0:
                    if self.is_c13:
                        print('{3:>3s} {0:s} has {1:d} obs with negative uncertainties, setting to {2:.1f}'.format(base_name, bogus_unc, 0.1, warn_char))
                        ret_dict['mix_err'] = np.where(ret_dict['mix_err'] > 0.0, ret_dict['mix_err'], 0.1)
                    else:
                        print('{3:>3s} {0:s} has {1:d} obs with negative uncertainties, setting to {2:.1e}'.format(base_name, bogus_unc, unassim_mdm, warn_char))
                        ret_dict['mix_err'] = np.where(ret_dict['mix_err'] > 0.0, ret_dict['mix_err'], unassim_mdm)

                # If there is a restriction based on other variables in the file, impose it
                if len(restrict_dict.keys()) > 0:
                    restrict_idx = np.ones(len(ret_dict['mix_err']), bool)
                    restrict_idx[:] = True
                    for vname, (vmin, vmax) in restrict_dict.items():
                        v_value = fid.variables[vname][:][idx]
                        restrict_idx = np.logical_and(restrict_idx, np.logical_and(v_value > vmin, v_value < vmax))
                    if not np.all(restrict_idx):
                        bad_idx = ~restrict_idx
                        ret_dict['mix_err'][bad_idx] = unassim_mdm
                        print("{2:>3s} Not assimilating {0:d} obs from {1:s}.nc due to additional restrictions from key restrict.{1:s}".format(bad_idx.sum(), base_name, warn_char))

            ret_dict['station_id'] = -np.ones(len(ret_dict['lat']), np.int32)

            # We need to look up or create a new site id. Each file can be associated with multiple site ids, one for each unique sampling height.
            mobile_sites_masquerading_as_static = self.rcf.get('haraami.mobile.sites', default='').split()
            if (platform in self.static_platforms) and (site_code not in mobile_sites_masquerading_as_static):
                unique_alts = np.unique(ret_dict['alt']) # the unique altitudes for this file and period
                for ht in unique_alts:
                    site_found, site_id = self.LookupSiteID(filename=ref_base_name, alt=ht)
                    if not site_found:
                        if use_prev_site_dict:
                            raise RuntimeError('No site code found for species %s, file %s, altitude %s'%(species, ref_base_name, ht))
                        else:
                            site_id = self.latest_site_id
                            self.latest_site_id = self.latest_site_id + 1

                    # If we are using a previously defined site dictionary, we need the unique sampling altitudes
                    # that have already been calculated
                    if use_prev_site_dict:
                        unique_alts_possible = self.site_id_dict[site_id]['unique_alts']

                    ht_idx = ret_dict['alt'] == ht
                    site_lat = ret_dict['lat'][ht_idx].mean()
                    site_lon = ret_dict['lon'][ht_idx].mean()
                    site_alt = ht

                    if ht in unique_alts_possible:
                        iht = np.argmin(np.abs(ht-unique_alts_possible))
                    else:
                        raise RuntimeError('Height %.1f not found in previously constructed list of heights for %s'%(ht, site_code))

                    if timefreq in ['event']:
                        site_type = 'F%1i'%(iht+1)
                    elif timefreq in ['hourly', 'highfreq']:
                        site_type = 'T%1i'%(iht+1)
                    else:
                        site_type = 'L%1i'%(iht+1)

                    # Sometimes the same site will have samples from multiple agencies, e.g., CSIRO and NOAA at CGO.
                    # They should get different site codes, because otherwise there is a duplicate id/type combination in the station list file.
                    if not site_found:
                        self.site_id_dict[site_id] = {
                            'code': '%s.%s'%(site_code, lab), 'type': site_type, 'lab': lab, 'filename': base_name,
                            'static': True, 'lat': site_lat, 'lon': site_lon, 'alt': site_alt,
                            'name': '%s (%s, %s) level %i'%(fid.site_name, fid.lab_abbr, fid.site_country, iht+1),
                            'unique_alts': unique_alts_possible, 'nobs': 1, # we don't care about nobs, except that it has to be >0 for this site to be written out in the station list
                            }

                    ret_dict['station_id'][ht_idx] = site_id

            else:
                site_found, site_id = self.LookupSiteID(filename=ref_base_name)
                if not site_found:
                    if use_prev_site_dict:
                        raise RuntimeError('No site code found for species %s, file %s'%(species, ref_base_name))
                    else:
                        site_id = self.latest_site_id
                        self.latest_site_id = self.latest_site_id + 1

                if not site_found:
                    self.site_id_dict[site_id] = {
                        'code': '%s.%s'%(site_code, lab), 'lab': lab, 'filename': base_name, 'static': False,
                        'name': '%s (%s)'%(fid.site_name, fid.lab_abbr), 'type': 'mobile',
                        }
                ret_dict['station_id'][:] = site_id

        return ret_dict

    #def writeStationFile(self):
        ## Create the lines first
        #write_lines = []
        #detect_dup_list = []
        #for site_id, site_data in self.site_id_dict.items():
            #if site_data['static']:
                #line = '%12s %7.2f %7.2f %7.1f %5s   %s\n'%(
                    #site_data['code'].upper(), site_data['lat'], site_data['lon'], site_data['alt'],
                    #site_data['type'], site_data['site_name'])
                #write_lines.append(line)
                #detect_dup_list.append('%s %s'%(site_data['code'].upper(), site_data['type']))

        ## detect duplicate lines, where duplicate means same site type and code
        #line_count = Counter(detect_dup_list)
        #any_repeat = False
        #for line, count in line_count.items():
            #if count > 1:
                #warnings.warn('The following site is repeated:')
                #warnings.warn(line)
                #any_repeat = True
        #if any_repeat:
            #raise RuntimeError('Repeated sites in station list')

        #write_lines.sort()
        #write_lines = ['SITE_ID'.rjust(12) + 'LAT'.rjust(8) + 'LON'.rjust(8) + 'ALT'.rjust(8) + 'TYPE'.rjust(6) + '   STATION_NAME\n'] + write_lines # add header after sorting
        #write_lines = [s.encode('UTF-8') for s in write_lines] # Some site names have non-English characters
        #file_name = self.rcf.get('output.station.timeseries.filename')
        #with open(file_name, 'w') as fid:
            #fid.writelines(write_lines)

    def AssembleObservations(self, **kwargs):
        new_site_dict = kwargs['new_site_dict'] if 'new_site_dict' in kwargs else True

        if not new_site_dict:
            self.site_id_dict = self.Load_prev_site_ids()
            if len(self.site_id_dict.keys()) == 0: # must be that previous periods had no observations
                self.latest_site_id = 1
            else:
                self.latest_site_id = max(self.site_id_dict.keys()) + 1

        file_list = self.GetFileList()
        ret_dict = defaultdict(list)
        for fname in file_list:
            data = self.ParseFile(fname)
            for k,v in data.items():
                ret_dict[k].extend(v)

        sort_order = np.argsort(ret_dict['times'])
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        n_obs = len(ret_dict['mix'])
        ret_dict['samp_strat'] = self.rcf.get('point.%s.sampling.strategy'%self.tracer, 'int') * np.ones(n_obs, np.int8)
        ret_dict['id'] = np.arange(1, n_obs+1, dtype=np.int32)

        # self.Save_site_id_file(self.site_id_dict)
        self.writeSiteIDFile(self.site_id_save_file, self.site_id_dict)

        self.writeStationFile()

        return ret_dict

    def __call__(self, **kwargs):
        data = self.AssembleObservations(**kwargs)

        self.PointObservation[self.tracer]['dimensions'] = {'id': len(data['lat'])}
        self.PointObservation[self.tracer]['variable_shapes'] = OrderedDict()
        self.PointObservation[self.tracer]['variable_attrs'] = OrderedDict()
        self.PointObservation[self.tracer]['attr_dict'] = OrderedDict()

        if len(data['lat']) == 0:
            return

        self.PointObservation[self.tracer]['id'] = data['id']
        self.PointObservation[self.tracer]['variable_shapes']['id'] = ('id',)

        self.PointObservation[self.tracer]['lat'] = data['lat'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lat'] = ('id',)

        self.PointObservation[self.tracer]['lon'] = data['lon'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['lon'] = ('id',)

        self.PointObservation[self.tracer]['alt'] = data['alt'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['alt'] = ('id',)

        self.PointObservation[self.tracer]['time_decimal'] = data['time_decimal'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['time_decimal'] = ('id',)

        self.PointObservation[self.tracer]['mixing_ratio'] = data['mix'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio'] = [('unit', 'ppb')]

        self.PointObservation[self.tracer]['mixing_ratio_error'] = data['mix_err'].astype(np.float64)
        self.PointObservation[self.tracer]['variable_shapes']['mixing_ratio_error'] = ('id',)
        self.PointObservation[self.tracer]['variable_attrs']['mixing_ratio_error'] = [('unit', 'ppb')]

        self.PointObservation[self.tracer]['date_components'] = data['time_components']
        self.PointObservation[self.tracer]['variable_shapes']['date_components'] = ('id', 'idate')

        self.PointObservation[self.tracer]['sampling_strategy'] = data['samp_strat'].astype(np.int16)
        self.PointObservation[self.tracer]['variable_shapes']['sampling_strategy'] = ('id',)

        self.PointObservation[self.tracer]['event_number'] = data['event_num'].astype(np.int32)
        self.PointObservation[self.tracer]['variable_shapes']['event_number'] = ('id',)

        self.PointObservation[self.tracer]['qcflag'] = np.array(data['qcflag'])
        self.PointObservation[self.tracer]['variable_shapes']['qcflag'] = ('id',)

        #self.PointObservation[self.tracer]['intake_height'] = data['intake_ht'].astype(np.int32)
        #self.PointObservation[self.tracer]['variable_shapes']['intake_height'] = ('id',)
        #self.PointObservation[self.tracer]['variable_attrs']['intake_height'] = [('unit', 'meters above ground level')]

        self.PointObservation[self.tracer]['station_id'] = data['station_id']
        self.PointObservation[self.tracer]['variable_shapes']['station_id'] = ('id',)

class CH4_NOAA_IDS_wetlands(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_wetlands, self).__init__(*args, **kwargs)
        self.tracer = 'wetl'
        #site_id_save_file = self.rcf.get('output.point.site_id.dict')
        #bname = os.path.basename(site_id_save_file)
        #bname = '%s_%s'%(self.tracer, bname)
        #self.site_id_save_file = os.path.join(os.path.dirname(site_id_save_file), bname)
        #self.site_id_dict = self.readSiteIDFile(self.site_id_save_file) # keys are 1, 2, 3, ...
        #self.site_code_dict = self.Site_code_to_ID(self.site_id_dict) # keys are ('FM', 'MHD'), ('AR', 'PFA'), ...

class CH4_NOAA_IDS_geologic(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_geologic, self).__init__(*args, **kwargs)
        self.tracer = 'geo'

class CH4_NOAA_IDS_termite(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_termite, self).__init__(*args, **kwargs)
        self.tracer = 'onat'

class CH4_NOAA_IDS_oilgas(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_oilgas, self).__init__(*args, **kwargs)
        self.tracer = 'oilgas'

class CH4_NOAA_IDS_coal(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_coal, self).__init__(*args, **kwargs)
        self.tracer = 'coal'

class CH4_NOAA_IDS_waste(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_waste, self).__init__(*args, **kwargs)
        self.tracer = 'waste'

class CH4_NOAA_IDS_ruminant(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_ruminant, self).__init__(*args, **kwargs)
        self.tracer = 'rum'

class CH4_NOAA_IDS_rice(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_rice, self).__init__(*args, **kwargs)
        self.tracer = 'rice'

class CH4_NOAA_IDS_biomass(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_biomass, self).__init__(*args, **kwargs)
        self.tracer = 'bburn'

class CH4_NOAA_IDS_energy(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_energy, self).__init__(*args, **kwargs)
        self.tracer = 'indus'

class CH4_NOAA_IDS_biofuel(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_biofuel, self).__init__(*args, **kwargs)
        self.tracer = 'biof'

class CH4_NOAA_IDS_bg(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_bg, self).__init__(*args, **kwargs)
        self.tracer = 'bgrnd'
