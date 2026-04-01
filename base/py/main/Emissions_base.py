#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import logging
logging.basicConfig(datefmt='%d %b %Y %H:%M:%S', format='%(asctime)s [%(levelname)s] %(message)s', level=logging.INFO)

import re, os.path, pickle, glob
from dateutil.relativedelta import relativedelta

import warnings
with warnings.catch_warnings():
    warnings.filterwarnings("ignore",category=FutureWarning)
    import h5py

import numpy as np
from Utilities import *
from datetime import datetime, timedelta
from collections import defaultdict, OrderedDict
from copy import deepcopy
from tm5_utils import redistrib_flux
from helper_functions import Timer, my_Dataset, SurfaceAreaGrid, get_tqdm_cols, PrintFunctions

# Optional module
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm
tqdm_cols = get_tqdm_cols()

class TM5_emission(dict):
    """
    TM5 emissions are stored in a dictionary structure within python. This does not allow for simple operations such as
    'set all emissions to zero', 'halve all emissions', 'duplicate emissions', etc. This derived class will contain those
    methods.
    """
    def setZero(self):
        """
        Set all the emissions to zero
        """
        for region in self['regions']:
            for tracer in self[region]['tracers']:
                for category in self[region][tracer]['categories']:
                    self[region][tracer][category]['emission_data'][:] = 0.0

    def setRandom(self):
        """
        Set emissions to random values, of roughly the same magnitude as actual emissions
        """
        for region in self['regions']:
            for tracer in self[region]['tracers']:
                for category in self[region][tracer]['categories']:
                    orig_emis = self[region][tracer][category]['emission_data']
                    mean_emis = orig_emis.mean()
                    std_emis = orig_emis.std()
                    self[region][tracer][category]['emission_data'][:] = mean_emis + std_emis * np.random.standard_normal(orig_emis.shape)

    def zeros_like(self):
        """
        Return a copy of self with zero emissions
        """
        dummy_struct = TM5_emission.fromkeys(self['regions'])
        for region in self['regions']:
            dummy_struct[region] = deepcopy(self[region])
        dummy_struct['regions'] = deepcopy(self['regions'])
        dummy_struct.setZero()
        return dummy_struct

    def __sub__(self, base_emis):
        # first make a copy
        ret_copy = deepcopy(self)
        for region in self['regions']:
            for tracer in self[region]['tracers']:
                for category in self[region][tracer]['categories']:
                    ret_copy[region][tracer][category]['emission_data'] = \
                        self[region][tracer][category]['emission_data'] - base_emis[region][tracer][category]['emission_data']
        return ret_copy

    def __add__(self, base_emis):
        # first make a copy
        ret_copy = deepcopy(self)
        for region in self['regions']:
            for tracer in self[region]['tracers']:
                for category in self[region][tracer]['categories']:
                    ret_copy[region][tracer][category]['emission_data'] = \
                        self[region][tracer][category]['emission_data'] + base_emis[region][tracer][category]['emission_data']
        return ret_copy

    def __mul__(self, factor):
        """
        Overloaded multiplication operator, to multiply all emissions by some factor
        """
        for region in self['regions']:
            for tracer in self[region]['tracers']:
                for category in self[region][tracer]['categories']:
                    self[region][tracer][category]['emission_data'][:] = factor * self[region][tracer][category]['emission_data'][:]

    def __div__(self, divisor):
        """
        Overloaded division operator, to multiply all emissions by some factor
        """
        for region in self['regions']:
            for tracer in self[region]['tracers']:
                for category in self[region][tracer]['categories']:
                    self[region][tracer][category]['emission_data'][:] = self[region][tracer][category]['emission_data'][:] / divisor

    def save(self, file_name, destruct=True):
        """
        Save self in a bunch of HDF5 and state files. The file_name refers to the netcdf file, add '.state' to it for
        the pickle file. Save is by default destructive, as in 'self' is changed.
        """
        with Timer('saving emission state') as t_save:
            pickle_file = file_name + '.state'

            with h5py.File(file_name, 'w') as h5file, open(pickle_file, 'wb') as pfid:

                for region in self['regions']:
                    tracer_list = self[region]['tracers']
                    r_gid = h5file.create_group(region)
                    for tracer in tracer_list:
                        t_gid = r_gid.create_group(tracer)
                        for category in self[region][tracer]['categories']:
                            c_gid = t_gid.create_group(category)
                            _ = c_gid.create_dataset('emission_data', data=self[region][tracer][category]['emission_data'])
                            if destruct:
                                del self[region][tracer][category]['emission_data']

                for tracer in tracer_list:
                    # Also store the cat_Hor_L and cat_Temp_L arrays if present
                    if 'cat_Hor_L' in self[tracer] and 'cat_Temp_L' in self[tracer]:
                        t_gid = h5file.create_group(tracer)
                        num_cats = len(self[tracer]['cat_Hor_L'])

                        for i_cat in range(num_cats):
                            _ = t_gid.create_dataset('hor_L_%02i'%i_cat, data=self[tracer]['cat_Hor_L'][i_cat])
                            _ = t_gid.create_dataset('temp_L_%02i'%i_cat, data=self[tracer]['cat_Temp_L'][i_cat])

                        if destruct:
                            del self[tracer]['cat_Hor_L']
                            del self[tracer]['cat_Temp_L']

                # now store the rest in the pickle file
                for k, v in self.items():
                    if isinstance(v, rc.RcFile):
                        state_file = os.path.join(os.path.dirname(pickle_file), 'emissions_%s.rc'%k)
                        v.WriteFile(state_file)
                    else:
                        pickle.dump((k,v), pfid, pickle.HIGHEST_PROTOCOL)

    def load(self, file_name, cleanup=True, **kwargs):
        """
        Load the data saved by self.save
        """
        with Timer('loading emission state') as t_load:
            pickle_file = file_name + '.state'

            if not os.path.exists(file_name):
                logging.error('%s not found'%file_name)
                sys.exit(1)

            if not os.path.exists(pickle_file):
                logging.error('%s not found'%pickle_file)
                sys.exit(1)

            # First, load the pickled items
            try:
                with open(pickle_file, 'rb') as fid:
                    try:
                        while True:
                            k,v = pickle.load(fid)
                            self[k] = v
                    except EOFError:
                        pass
                # Delete the state file
                if cleanup:
                    os.remove(pickle_file)
            except:
                print('Error loading %s'%pickle_file, file=sys.stderr)
                raise

            # Load the rc files
            rc_files = glob.glob(os.path.join(os.path.dirname(pickle_file), 'emissions_*.rc'))
            for file_name in rc_files:
                base_name = os.path.basename(file_name)
                obj_name = os.path.splitext(base_name)[0].split('_', 1)[1]
                try:
                    setattr(self, obj_name, rc.RcFile(file_name))
                except:
                    print('Error loading %s'%file_name, file=sys.stderr)
                    raise
                # delete the rc file
                if cleanup:
                    os.remove(file_name)

            # Now load all the large matrices
            try:
                with h5py.File(file_name, 'r') as h5file:
                    for region in self['regions']:
                        tracer_list = self[region]['tracers']
                        for tracer in tracer_list:
                            for category in self[region][tracer]['categories']:
                                self[region][tracer][category]['emission_data'] = h5file[region][tracer][category]['emission_data'][:]

                    for tracer in tracer_list:
                        num_cats = len(self[tracer]['optim_cat_names'])
                        if num_cats > 0:
                            self[tracer]['cat_Hor_L'] = []
                            self[tracer]['cat_Temp_L'] = []

                            for i_cat in range(num_cats):
                                self[tracer]['cat_Hor_L'].append(h5file[tracer]['hor_L_%02i'%i_cat][:])
                                self[tracer]['cat_Temp_L'].append(h5file[tracer]['temp_L_%02i'%i_cat][:])

                # Delete the data file
                if cleanup:
                    os.remove(file_name)

            except:
                print('Error loading %s'%file_name, file=sys.stderr)
                raise

        if 'refresh_rc' in kwargs and kwargs['refresh_rc']:
            self.rcf = rc.RcFile(os.environ['pyshell.rc'])

class Emissions(PrintFunctions):
    """
    The main purpose of this class is to define an emission structure and some general routines for coarsening/refining emissions.
    Emission data for TM5 is stored in Emissions.Emission, which is a dictionary with the following structure:

    {
    'region1' :
        {
        'tracer1' :
            {
            'category1' :
                {
                'emission_data'   : n_time x n_lat x n_lon floating point array with tracer emission in kg/sec/gridbox
                'time_resolution' : a string of the form 'monthly', 'daily', 'daily+2', etc. specifying the time resolution
                'time_interval'   :
                    {
                    'time_start': [t0, t1, t2, ... t(n_time-1)] -- list of datetime objects specifying the starting times for each of the n_time elements of 'emission_data'
                    'time_end'  : [t1, t2, t3, ... t(n_time)] -- list of datetime objects specifying the ending times for each of the n_time elements of 'emission_data'
                    'time_mid'  : [(t0+t1)/2, (t1+t2)/2, ... ] -- list of datetime objects specifying the midpoints for each of the n_time elements of 'emission_data'
                    'dt'        : (ti-t(i-1)) -- single timedelta (or relativedelta for monthly emissions) object specifying the size of the time step
                    }
                'error'           : prior error as percentage of emission at the grid scale, e.g., 100.0 (error as large as absolute emission) or 250.0
                'corr'            : spatial correlation information specified as a string, such as '1000.0-g' or '500.0-e'
                'tcorr'           : temporal correlation information specified as a string, such as '9.50-e-monthly' or '1.00-e-daily+2'
                'optimize'        : 0 or 1, to specify whether this category within this region is to be optimized or not
                }
            'category2' :
            }
        'tracer2' :
            {
            'category1' :
                {
                ...
                }
            'category2' :
                {
                ...
                }
            }
        }
    'region2' :
        {
        'tracer1' :
            {
            'category_21' :
                {
                ...
                }
            'category_22' :
            ...
            }
        'tracer2' :
            {
            ...
            }
        }
    ...
    }

    Any species-specific derived class must have one routine called LoppThroughPeriods(), which fills this structure.
    Of all the elements in this structure, LoopThroughPeriods only needs to fill in 'emission_data'. All the others
    are automatically filled in by Emission.__init__().
    """
    def __init__(self, StartTime, EndTime, subdir_tag=''):
        """
        The times are given as tuples (year,month,day,hour) with hour optional. The subdir_tag is meant to create a
        subdir within which the emission file will be placed. For example, if normally the emission file would
        have been placed in

        /scratch/shared/sbasu/var4d/CO2/glb/ml60/tropo25/carbonsat_unbiased/output/2008100100-2008101100/emission.nc4

        then with a subdir_tag of 'no_slopes', it ends up in

        /scratch/shared/sbasu/var4d/CO2/glb/ml60/tropo25/carbonsat_unbiased/output/2008100100-2008101100/no_slopes/emission.nc4

        This allows multiple forward/adjoint runs over the same period and using the same input data, but perhaps with
        subtle changes in parameters.
        """
        super(Emissions, self).__init__()
        self.StartDate = StartTime if isinstance(StartTime, datetime) else datetime(*StartTime)
        self.EndDate = EndTime if isinstance(EndTime, datetime) else datetime(*EndTime)
        self.subdir_tag = subdir_tag
        self.sec_day = 86400.
        self.rcf = rc.RcFile(os.environ['pyshell.rc'])
        self.species = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
        self.ntracer = len(self.species)
        self.GetZoomRegions()
        # Monte Carlo estimation of posterior covariance or not?
        self.optim_mc = self.rcf.get('my.optimizer.class') in ['conGrad_MC', 'm1qn3_MC']

        emission_file_name = self.rcf.get('PyShell.em.filename')
        self.emission_file_name = self.putDateString(emission_file_name, True)
        self.emis_log_file = os.path.join(os.path.dirname(self.emission_file_name), 'assemble_emis.log')
        self.createDifferentialArea()
        # Define a destination horizontal grid for later
        self.lat_grid = {}
        self.lon_grid = {}
        for region_name, lat_data in zip(self.zoom_regions_names, self.zoom_regions_lat):
            ybeg, yend, jm = lat_data
            self.lat_grid[region_name] = np.linspace(ybeg, yend, jm+1)
        for region_name, lon_data in zip(self.zoom_regions_names, self.zoom_regions_lon):
            xbeg, xend, im = lon_data
            self.lon_grid[region_name] = np.linspace(xbeg, xend, im+1)

        self.molar_masses = { # g/mol
            'C'     : 12.01115,
            'C13'   : 13.0,
            'CO2'   : 12.01115 + 2*15.9994,
            'C13O2' : 13.0 + 2*15.9994,
            }

        # Set up some units for printing from python
        self.emis_print_scale = {
            'SF6'       : 1.0E-6,
            'CO2'       : 1.0E-9 * (self.molar_masses['C']/self.molar_masses['CO2']),
            'co2'       : 1.0E-9 * (self.molar_masses['C']/self.molar_masses['CO2']),
            'co2c13'    : 1.0E-9 * (self.molar_masses['C13']/self.molar_masses['C13O2']),
            'CO2_nat'   : 1.0E-9 * (self.molar_masses['C']/self.molar_masses['CO2']),
            'CO2_ff'    : 1.0E-9 * (self.molar_masses['C']/self.molar_masses['CO2']),
            'C_D14C'    : 1.0E-9 * (self.molar_masses['C']/self.molar_masses['CO2']),
            }
        self.emis_print_unit = {
            'SF6': 'Gg', 'CO2': 'TgC', 'co2': 'TgC', 'co2c13': 'Tg 13C',
            'CO2_nat': 'TgC', 'CO2_ff': 'TgC', 'C_D14C': 'PgC ‰',
            }

    def check_zero_nonzero(self, base_arr, proj_arr, base_name, proj_name):
        # for all non-zero elements of base_arr, check how many elements of proj_arr are zero
        non_zero_idx = ~np.isclose(base_arr, 0.0, atol=1.0E-10)
        if np.any(np.isclose(proj_arr[non_zero_idx], 0.0, atol=1.0E-10)):
            print('++++ There are %i pixels where %s is zero but %s is non-zero'%(
                np.isclose(proj_arr[non_zero_idx], 0.0, atol=1.0E-10).sum(), proj_name, base_name))

    def summary_stat(self, arr, name):
        num_pos = (arr > 0.0).sum()
        num_neg = (arr < 0.0).sum()
        num_zer = (arr == 0.0).sum()
        if num_zer+num_pos > 0:
            print("++++ %s has %i negative, %i positive, and %i zero values, with maximum %.4f, minimum %.4f, mean %.4f and median %.4f"%(
                name, num_neg, num_pos, num_zer, arr.max(), arr.min(), arr.mean(), np.percentile(arr, 50.0)))

    def log_message(self, file_name, message, echo=False):
        dir_name = os.path.dirname(file_name)
        if not os.path.isdir(dir_name):
            os.makedirs(dir_name)
        message_string = datetime.now().strftime('[%Y-%m-%d %H:%M:%S]: ') + message.rstrip() + '\n'
        with open(file_name, 'a') as fid:
            fid.write(message_string)
        if echo:
            print(message.rstrip())

    def create_emission_structure( self):
        # create dictionary to contain emission info to be read from rc file:
        self.Emission = TM5_emission.fromkeys(self.zoom_regions_names)
        self.Emission['regions'] = self.zoom_regions_names
        for region in self.zoom_regions_names:
            self.Emission[region] = dict.fromkeys(self.species)
            self.Emission[region]['tracers'] = self.species
        for tracer in self.species:
            cat_opt = defaultdict(list)
            cat_list  = []
            optim_cat_names = []
            self.Emission[tracer] = {}
            self.Emission[tracer]['emi_class'] = self.rcf.get(tracer+'.emission.class')
            for region, xlims, ylims in zip(self.zoom_regions_names, self.zoom_regions_lon, self.zoom_regions_lat):
                self.Emission[region][tracer] = {}
                ncat = self.rcf.get('emission.'+tracer+'.'+region+'.categories','int')
                categories = []
                for icat in np.arange(ncat):
                    infoline = self.rcf.get('emission.'+tracer+'.'+region+'.category%1i'%(icat+1))
                    categ = infoline[:infoline.find(';')].strip()
                    categories.append(categ)
                    error = float(infoline.split(';')[1])
                    corr  = infoline.split(';')[2]
                    tcorr = infoline.split(';')[3]
                    time_res = infoline.split(';')[3]
                    res_key = time_res.split('-')[2]
                    optimize = int(infoline.split(';')[4])
                    remarks = infoline.split(';')[5].strip()
                    time_interval = self.split_time_interval( self.StartDate, self.EndDate, res_key)
                    nt = len(time_interval['time_start'])
                    self.Emission[region][tracer][categ] = {
                        'emission_data'  : np.zeros((nt,int(ylims[2]),int(xlims[2])), np.float64),
                        'time_resolution': res_key,
                        'time_interval'  : time_interval,
                        'error'          : error,
                        'corr'           : corr,
                        'tcorr'          : tcorr,
                        'optimize'       : optimize,
                        'remarks'        : remarks}
                    # sometimes we want to specify the errors in emissions separately, instead of as a single fraction of the emission
                    # if so, create an empty array to store the emission errors
                    sep_err = self.rcf.get('%s.%s.sep_error'%(tracer, categ), 'bool', default=False)
                    if sep_err:
                        self.Emission[region][tracer][categ]['emission_error'] = np.zeros((nt,int(ylims[2]),int(xlims[2])), np.float64)
                    # create library with tuple as key:
                    if optimize == 1:
                        tup = (categ,corr,tcorr)
                        cat_opt[tup].append({'region':region, 'error':error})
                        if tup not in cat_list:
                            cat_list.append(tup)
                        if categ not in optim_cat_names:
                            optim_cat_names.append(categ)
                self.Emission[region][tracer]['categories'] = categories
            self.Emission[tracer]['cat_list'] = cat_list
            self.Emission[tracer]['cat_opt'] = cat_opt
            self.Emission[tracer]['optim_cat_names'] = optim_cat_names

    def putDateString(self, input_string, file=True):
        output_string = input_string
        for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
            for i, t in zip([1,2], [self.StartDate, self.EndDate]):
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

    def split_time_interval( self, StartDate, EndDate, res_key):
        if res_key.find('+') == -1:
            nres = 1
        else:
            nres = int(res_key.split('+')[1])
        if res_key.find('monthly') != -1:
            delta = relativedelta(months=+nres)
            if nres == 1:
                delta2 = timedelta(days=15)
            else:
                print('optimization for periods longer than month not yet implemented')
                sys.exit()
            # set to start of month: user should start optimization at 1st day month, and end last day month
            # SB: Try to start from the correct start date and not the first of the month
            #TheStartDate = datetime(StartDate.year,StartDate.month,1,0,0,0)
        elif res_key.find('daily') != -1:
            delta = timedelta(days=+nres)
            delta2 = delta/2 # in python 3, floating point division OK
        else:
            print("invalid time resolution:", res_key)
            sys.exit()
        #d = TheStartDate
        d = datetime(StartDate.year,StartDate.month,StartDate.day,0,0,0)
        time_start = []
        time_end = []
        time_mid = []
        while d < EndDate:
            time_start.append(d)
            # what is the ending time for this window?
            if res_key.find('monthly') != -1:
                d_end = self.nextMonth(d)
            elif res_key.find('daily') != -1:
                d_end = d + delta

            # Need to check here whether d+delta exceeds the end date or not
            if d_end <= EndDate:
                time_end.append(d_end)
                time_mid.append(d + (d_end-d)/2)
            else:
                time_end.append(EndDate)
                time_mid.append(d + (EndDate - d)/2)

            d = d_end
        time_interval = {'time_start': time_start, 'time_end': time_end, 'time_mid': time_mid, 'dt': delta}
        return time_interval

    def nextMonth(self, cur_date):
        # return the beginning of next month
        year, month = cur_date.timetuple()[:2]
        if month == 12:
            next_year = year + 1
            next_month = 1
        else:
            next_year = year
            next_month = month + 1
        next_date = datetime(next_year, next_month, 1, 0, 0, 0)
        return next_date

    def makeOverlap(self, ts, te, period):
        """
        Given a time period (ts,te), calculate the fractional coverage per period, which can be 'year', 'month' or 'day'
        """
        assert (period in ['month', 'months', 'year', 'years', 'day', 'days']), "Unknown period %s"%period
        overlap_dict = OrderedDict()
        t1 = ts
        if period.startswith('month'):
            dt = relativedelta(months=1)
            t2 = datetime(t1.year, t1.month, 1) + dt
        elif period.startswith('year'):
            dt = relativedelta(years=1)
            t2 = datetime(t1.year, 1, 1) + dt
        elif period.startswith('day'):
            dt = timedelta(days=1)
            t2 = datetime(t1.year, t1.month, t1.day) + dt
        t2 = min(t2, te)

        year, month, day = t1.year, t1.month, t1.day
        num_secs = (t2-t1).total_seconds()
        if period.startswith('month'):
            overlap_dict[(year, month)] = num_secs
        elif period.startswith('year'):
            overlap_dict[year] = num_secs
        elif period.startswith('day'):
            overlap_dict[(year, month, day)] = num_secs

        while t2 < te:
            t1 = t2
            t2 = t2 + dt
            t2 = min(t2, te)
            year, month, day = t1.year, t1.month, t1.day
            num_secs = (t2-t1).total_seconds()
            if period.startswith('month'):
                overlap_dict[(year, month)] = num_secs
            elif period.startswith('year'):
                overlap_dict[year] = num_secs
            elif period.startswith('day'):
                overlap_dict[(year, month, day)] = num_secs

        total_seconds = 0.0
        for v in overlap_dict.values():
            total_seconds += v

        for k,v in overlap_dict.items():
            overlap_dict[k] = v/total_seconds

        return overlap_dict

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
        self.zoom_regions_lon = list(zip(xbeg,xend,im))
        self.zoom_regions_lat = list(zip(ybeg,yend,jm))

    def multiplyEmission(self, emis, region, cat_name):
        """
        Sometimes, I need to artificially multiply the flux of one specific category over a specific region. An example
        is multiplying the terrestrial disequilibrium flux by 3 over North America for a real data radiocarbon inversion
        experiment.
        """
        # get the scales and masks
        scale_dict = self.readEmisScales(cat_name)
        # To start off, we create an emission identical to the input emission
        base_emis = np.zeros_like(emis)
        base_emis[:] = emis
        for i_scale, scale_info in scale_dict.items():
            # For each mask, we need to coarsen it to a rectangle fitting this zoom region.
            coarse_mask = self.coarsenMask(scale_info['mask'].astype(np.float64), region)
            # Now coarse_mask is a mask of zeros and ones. Where it is zero, we want to keep the original emissions (or
            # the emissions from the previous iteration). Where it is one, we want to replace it completely by
            # scale_info['factor'] * emis, where emis is the original emission. Where it is in between, we want to linearly
            # interpolate between the base_emis and scale_info['factor'] * emis.
            if emis.ndim == 3:
                for it in range(emis.shape[0]):
                    base_emis[it] = (1.0-coarse_mask) * base_emis[it] + coarse_mask * scale_info['factor'] * emis[it]
            elif emis.ndim == 2:
                base_emis = (1.0-coarse_mask) * base_emis + coarse_mask * scale_info['factor'] * emis
        return base_emis

    def multiplyError(self, region, cat_name, unscaled_error=None, emis=None):
        """
        In my standard inversions, the error on the terrestrial disequilibrium flux is set to be a
        constant fraction of the gross flux itself. However, Scott and John think that we should
        allow more freedom to the flux from the boreal North American region in order to fit the bump
        at WLEF. Quite frankly, to me it seems equally likely that the bump in summer is from southerly
        winds, in which case the cause would be enhanced respiration in the SE US. However, it's still
        worthwhile to be able to specify different prior error percentages over different geographical
        regions. This routine multiplies the emission error by a heterogeneous mask to give a
        heterogeneous flux error. This routine can work in two ways. If 'emis' is not None, it points to
        the net flux. Else, if 'unscaled_error' is not None, it points to the (already calculated) flux error.
        """
        # exactly one of unscaled_error and emis has to be provided
        if (unscaled_error is None) == (emis is None):
            raise ValueError("Exactly one of emis and unscaled_error must be provided")

        # check if category is being optimized
        cats_opt = list(self.Emission[self.tracer]['cat_opt'].keys())
        # we need to select the key corresponding to correct category
        found_cat = False
        for cat_opt in cats_opt:
            if cat_opt[0] == cat_name:
                found_cat = True
                break
        if not found_cat:
            warnings.warn(
                "You want to scale errors for %s/%s, but looks like that category is not being optimized"%(
                self.tracer, cat_name), category=RuntimeWarning)
            if emis is not None:
                base_error = np.zeros_like(emis)
            else:
                base_error = np.zeros_like(unscaled_error)
            return base_error

        if emis is not None:
            # what is the standard percentage to be applied globally?
            err_dict = self.Emission[self.tracer]['cat_opt'][cat_opt][0] # select region 0 because error fraction does not change with zoom region
            err_frac = err_dict['error']/100.0
            # to start off, we create an error with the scaling factor err_frac everywhere
            base_error = err_frac * np.abs(emis)
        elif unscaled_error is not None:
            base_error = unscaled_error.copy()

        scale_dict = self.readErrorScales(cat_name)
        scaled_error = base_error.copy()

        for i_scale, scale_info in scale_dict.items():
            # For each mask, we need to coarsen it to a rectangle fitting this zoom region.
            coarse_mask = self.coarsenMask(scale_info['mask'].astype(np.float64), region)
            # Now coarse_mask is a mask of zeros and ones. Where it is zero, we want to keep the error from the previous
            # iteration, i.e., the previous scaled_error. Where it is one, we want to replace it completely by
            # scale_info['factor'] * base_error. Where it is in between, we want to linearly interpolate between the
            # previous scaled_error and scale_info['factor'] * base_error.
            scaled_error = (1.0 - coarse_mask)*scaled_error + coarse_mask * scale_info['factor'] * base_error

        return scaled_error

    def coarsenMask(self, msk, region):
        """
        Sometimes we have a mask (msk) of zeros and ones, indicating which pixels belong to a particular region (say
        Canada). This mask may be on a 1x1 or finer grid. This routine takes such a mask and returns a coarsened
        mask for a specific zoom region.
        """
        nlat, nlon = msk.shape
        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        # We have a mask of ones and zeros that needs to be converted into a new mask of ones and zeros after coarsening.
        # The operation is identical to coarsening an intensive flux field to another intensive flux field.
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,msk,True)
        # Make sure that return_arr is between 0 and 1
        if return_arr.min() < -1.0E-10 or return_arr.max() > 1.0+1.0E-10:
            sys.stderr.write("After coarsening mask, elements are larger than 1 or smaller than 0\n")
            sys.stderr.write("Maximum of mask = 1 + %20.12e\n"%(return_arr.max()-1))
            sys.stderr.write("Minimum of mask = %20.12e\n"%return_arr.min())
            raise RuntimeError("Mask must be between 0 and 1")
        # If it's roughly right, make it exactly right
        return_arr = np.where(return_arr > 1.0, 1.0, return_arr)
        return_arr = np.where(return_arr < 0.0, 0.0, return_arr)
        return return_arr

    def readEmisScales(self, cat_name):
        # For a given tracer/category, read the (optional) scales to apply
        key = 'emission.%s.%s.num_scales'%(self.tracer, cat_name)
        num_scales = self.rcf.get(key, 'int', default=0)
        scale_dict = OrderedDict.fromkeys(range(num_scales))
        for i_scale in range(num_scales):
            file_name = self.rcf.get('emission.%s.%s.%02i.maskfile'%(self.tracer, cat_name, i_scale+1))
            region    = self.rcf.get('emission.%s.%s.%02i.region'%(self.tracer, cat_name, i_scale+1))
            varname   = self.rcf.get('emission.%s.%s.%02i.varname'%(self.tracer, cat_name, i_scale+1))
            reg_list  = self.rcf.get('emission.%s.%s.%02i.regionlist'%(self.tracer, cat_name, i_scale+1))
            scale_fac = self.rcf.get('emission.%s.%s.%02i.scale'%(self.tracer, cat_name, i_scale+1), 'float') # not a percentage
            with my_Dataset(file_name, 'r') as fid:
                reg_names = [s.strip() for s in getattr(fid, reg_list).split(',')]
                reg_idx = reg_names.index(region)
                msk = fid.variables[varname][reg_idx, :, :]
                scale_dict[i_scale] = {'mask': msk[:], 'factor': scale_fac}
        # We do not check for overlapping masks, because it is in fact an advantage not to check. We could, for example,
        # assign a certain factor to N America and a different factor to a subregion N American temperate, simply by specifying
        # the N American temperate factor after the N American factor in the rc file.
        return scale_dict

    def readErrorScales(self, cat_name):
        """
        For a given category, read the scaling and masks for the error specification for a category
        """
        key = 'emission.error.%s.%s.num_scales'%(self.tracer, cat_name)
        num_scales = self.rcf.get(key, 'int')
        scale_dict = OrderedDict.fromkeys(range(num_scales))
        for i_scale in range(num_scales):
            file_name = self.rcf.get('emission.error.%s.%s.%02i.maskfile'%(self.tracer, cat_name, i_scale+1))
            region    = self.rcf.get('emission.error.%s.%s.%02i.region'%(self.tracer, cat_name, i_scale+1))
            varname   = self.rcf.get('emission.error.%s.%s.%02i.varname'%(self.tracer, cat_name, i_scale+1))
            reg_list  = self.rcf.get('emission.error.%s.%s.%02i.regionlist'%(self.tracer, cat_name, i_scale+1))
            scale_fac = self.rcf.get('emission.error.%s.%s.%02i.scale'%(self.tracer, cat_name, i_scale+1), 'float') # not a percentage
            with my_Dataset(file_name, 'r') as fid:
                reg_names = [s.strip() for s in getattr(fid, reg_list).split(',')]
                reg_idx = reg_names.index(region)
                msk = fid.variables[varname][reg_idx, :, :]
                scale_dict[i_scale] = {'mask': msk[:], 'factor': scale_fac}
        # We do not check for overlapping masks, because it is in fact an advantage not to check. We could, for example,
        # assign a certain factor to N America and a different factor to a subregion N American temperate, simply by specifying
        # the N American temperate factor after the N American factor in the rc file.
        return scale_dict

    def parseGFED4EmisFactors(self, file_name, subs_types, **kwargs):
        tracer = kwargs['tracer'] if 'tracer' in kwargs else self.tracer

        with open(file_name, 'r') as fid:
            all_lines = fid.readlines()

        # Filter out the comment lines
        comment_re = re.compile('^#')
        all_lines = [x for x in all_lines if not comment_re.match(x)]

        # Now get the emission factors for self.tracer
        correct_line = ''
        tracer_found = False
        for line in all_lines:
            if line.split()[0] == tracer:
                correct_line = line
                tracer_found = True
        if not tracer_found:
            raise RuntimeError('Factors for %s not found in %s'%(tracer, file_name))

        factors = correct_line.split()[1:]
        for c,f in zip(subs_types, factors):
            self.gfed4_emis_factors[c] = float(f)

    def createDifferentialArea(self):
        """
        Create a bunch of arrays containing the areas of regular gridboxes in square meters
        """
        self.dS_m2 = {}
        for lats, lons in zip([45,90,180,360,1800], [60,120,360,720,3600]):
            self.dS_m2[(lats,lons)] = SurfaceAreaGrid((-90., 90., lats), (-180., 180., lons))

    def CoarsenedEmis(self, in_array, l_x, l_y):
        """
        in_array has emissions, always in a 1x1 grid, because that's the resolution of the priors
        """
        lump_x = in_array.shape[0]//l_x
        lump_y = in_array.shape[1]//l_y
        dummyVar = np.zeros((l_x, l_y), in_array.dtype)
        for i in range(l_x):
            for j in range(l_y):
                dummyVar[i, j] = np.sum(in_array[i*lump_x:(i+1)*lump_x, j*lump_y:(j+1)*lump_y])
        return dummyVar

    def SpreadEmissionsToFineGrid(self, in_array, dy_min, dx_min):
        dx_orig = 360./in_array.shape[1] # longitude bin of the input array
        dy_orig = 180./in_array.shape[0] # latitude bin of the input array
        if fmod(dx_orig,dx_min) != 0.0 or fmod(dy_orig,dy_min) != 0.0 or fmod(180.,dy_orig) != 0.0 or fmod(360.,dx_orig) != 0.0:
            raise RuntimeError('Coarse array cannot be redistributed')
        out_lats = int(round(180./dy_min))
        out_lons = int(round(360./dx_min))
        out_array = np.zeros((out_lats,out_lons), in_array.dtype)
        lump_x = out_array.shape[1]//in_array.shape[1]
        lump_y = out_array.shape[0]//in_array.shape[0]
        for i in range(in_array.shape[0]):
            for j in range(in_array.shape[1]):
                out_array[i*lump_y:(i+1)*lump_y,j*lump_x:(j+1)*lump_x] = in_array[i,j]/(lump_x*lump_y)
        return out_array

    def CoarsenEmissionsByZoom(self, in_array):
        dx_orig = 360./in_array.shape[1] # longitude bin of the input array
        dy_orig = 180./in_array.shape[0] # latitude bin of the input array
        # We assume that the input array covers the entire globe, but not that it's on a 1x1 grid
        # For this routine to work, we need the input array to be on at least as fine a resolution
        # as the finest zoom region. Check if that is the case:
        dx_regs = []
        dy_regs = []
        for lon, lat in zip(self.zoom_regions_lon, self.zoom_regions_lat):
           dx_regs.append((lon[1] - lon[0])/lon[2])
           dy_regs.append((lat[1] - lat[0])/lat[2])
        if dx_orig > np.array(dx_regs).min() or dy_orig > np.array(dy_regs).min():
           # That is not the case, so we need to redistribute the input array
           in_array = self.SpreadEmissionsToFineGrid(in_array, np.array(dy_regs).min(), np.array(dx_regs).min())
           dx_orig = 360./in_array.shape[1]
           dy_orig = 180./in_array.shape[0]
        return_dict = dict.fromkeys(self.zoom_regions_names)
        for region, xlims, ylims in zip(self.zoom_regions_names, self.zoom_regions_lon, self.zoom_regions_lat):
           # region will be a name, such as nam1x1
           # xlims will be the starting point, ending point and divisions of longitude, such as [-132,-66,66]
           # ylims will be the starting point, ending point and divisions of latitude, such as [20,64,44]
           xs_id = int((xlims[0]+180.0)/dx_orig)
           ys_id = int((ylims[0]+90.0)/dy_orig)
           xe_id = xs_id + int((xlims[1]-xlims[0])/dx_orig)
           ye_id = ys_id + int((ylims[1]-ylims[0])/dy_orig)
           relevant_in_array = in_array[ys_id:ye_id, xs_id:xe_id] # lat x lon
           out_array = np.zeros((int(ylims[2]), int(xlims[2])), in_array.dtype)
           lump_x = relevant_in_array.shape[1]//int(xlims[2]) # longitude
           lump_y = relevant_in_array.shape[0]//int(ylims[2]) # latitude
           for i in range(int(ylims[2])): # latitude
               for j in range(int(xlims[2])): # longitude
                   out_array[i, j] = (relevant_in_array[i*lump_y:(i+1)*lump_y, j*lump_x:(j+1)*lump_x]).sum()
           return_dict[region] = out_array
           del out_array
        return return_dict

    def readOptimFromFile(self, file_name, add_perturb=False):
        """
        Sometimes we want to read the emissions from a single file instead of assembling it. Two most common
        examples of this need are (a) doing a forward run with optimized emissions, (b) doing an inversion with
        an unbiased prior, where prior = posterior + Gaussian noise. It assumes that self.Emission has already
        been initialized, and only reads in the emission data, and the emission errors where relevant.
        """
        fid = my_Dataset(file_name, 'r')
        for region in self.zoom_regions_names:
            rgid = fid.groups[region]
            for tracer in self.species:
                tgid = rgid.groups[tracer]
                categories = self.Emission[region][tracer]['categories']
                for cat in categories:
                    cgid = tgid.groups[cat]
                    self.Emission[region][tracer][cat]['emission_data'] = cgid.variables['emission'][:]
                    if 'emission_error' in cgid.variables:
                        self.Emission[region][tracer][cat]['emission_error'] = cgid.variables['emission_error'][:]
                    else:
                        error = self.Emission[region][tracer][cat]['error']
                        self.Emission[region][tracer][cat]['emission_error'] = 0.01 * error * np.abs(self.Emission[region][tracer][cat]['emission_data'])
                    if add_perturb:
                        perturb = np.random.standard_normal(self.Emission[region][tracer][cat]['emission_data'].shape)
                        self.Emission[region][tracer][cat]['emission_data'] += \
                            (perturb * self.Emission[region][tracer][cat]['emission_error'])
        fid.close()

    def WriteEmissions(self):
        outFile = self.emission_file_name
        checkDir(outFile)
        if os.path.exists(outFile):
            os.remove(outFile)

        with my_Dataset(outFile, 'w') as fid:
            fid.createDimension('itime',6)
            for region, xlims, ylims in zip(self.zoom_regions_names, self.zoom_regions_lon, self.zoom_regions_lat):
                group = fid.createGroup(region)
                group.createDimension('latitude', ylims[2])
                group.createDimension('longitude', xlims[2])
                group.latmin = ylims[0]
                group.latmax = ylims[1]
                group.lonmin = xlims[0]
                group.lonmax = xlims[1]
                # write the surface area for debugging
                v = group.createVariable('area', np.float64, ('latitude', 'longitude'))
                v[:] = SurfaceAreaGrid((ylims[0], ylims[1], ylims[2]), (xlims[0], xlims[1], xlims[2]))
                setattr(v, 'units', 'm^2')
                setattr(v, 'long_name', 'grid cell area')
                for tracer in self.species:
                    tgroup = group.createGroup(tracer)
                    categories = self.Emission[region][tracer]['categories']
                    for cat in categories:
                        cgroup = tgroup.createGroup(cat)
                        cgroup.createDimension('nt', self.Emission[region][tracer][cat]['emission_data'].shape[0])
                        cgroup.time_resolution =  self.Emission[region][tracer][cat]['time_resolution']
                        cgroup.optimize =  np.int32(self.Emission[region][tracer][cat]['optimize'])

                        # This is Maarten's modification for CO biomass burning, applicable to other tracers as well
                        if self.Emission[tracer]['tf_bb_diurnal'] != None:
                            cgroup.createDimension('hourly',24)
                            var = cgroup.createVariable('tf_diurnal', np.float64, ('hourly',))
                            var[:] = self.Emission[tracer]['tf_bb_diurnal']

                        var = cgroup.createVariable('time_start', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in self.Emission[region][tracer][cat]['time_interval']['time_start']], np.int16)

                        var = cgroup.createVariable('time_end', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in self.Emission[region][tracer][cat]['time_interval']['time_end']], np.int16)

                        var = cgroup.createVariable('time_mid', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in self.Emission[region][tracer][cat]['time_interval']['time_mid']], np.int16)

                        # check for NaNs before writing
                        if not np.all(np.isfinite(self.Emission[region][tracer][cat]['emission_data'])):
                            raise ValueError('There are nan/inf values for %s emission in region %s category %s'%(tracer, region, cat))

                        var = cgroup.createVariable('emission', self.Emission[region][tracer][cat]['emission_data'].dtype, ('nt', 'latitude', 'longitude'))
                        var[:] = self.Emission[region][tracer][cat]['emission_data']
                        var.unit = 'Kg %s/grid box/second'%tracer

                        write_err = self.rcf.get('%s.%s.sep_error'%(tracer, cat), 'bool', default=False)
                        if write_err:
                            # check for NaNs before writing
                            if not np.all(np.isfinite(self.Emission[region][tracer][cat]['emission_error'])):
                                raise ValueError('There are nan/inf values for %s emission errors in region %s category %s'%(tracer, region, cat))

                            var = cgroup.createVariable('emission_error', self.Emission[region][tracer][cat]['emission_error'].dtype, ('nt', 'latitude', 'longitude'))
                            var[:] = self.Emission[region][tracer][cat]['emission_error']

                        # Write the total emissions per category per zoom region per timestep, for possible debugging
                        # The emissions are in Kg tracer/grid cell/sec
                        nt = self.Emission[region][tracer][cat]['emission_data'].shape[0]
                        emis_totals = np.zeros(nt, np.float64)
                        time_intervals = np.zeros(nt, np.float64)
                        for i in range(nt):
                            t1 = self.Emission[region][tracer][cat]['time_interval']['time_start'][i]
                            t2 = self.Emission[region][tracer][cat]['time_interval']['time_end'][i]
                            dt = (t2-t1).total_seconds()
                            emis_totals[i] = self.Emission[region][tracer][cat]['emission_data'][i].sum() * dt
                            time_intervals[i] = dt

                        var = cgroup.createVariable('emission_total', emis_totals.dtype, ('nt',))
                        var[:] = emis_totals
                        var.comment = 'Total emission for region %s and category %s'%(region, cat)
                        var.unit = 'Kg %s/time step'%tracer

                        var = cgroup.createVariable('time_step_length', time_intervals.dtype, ('nt',))
                        var[:] = time_intervals
                        var.comment = 'Length of time period (seconds)'

                        del emis_totals, time_intervals

        # print emission totals for debugging
        self.print_emission_totals()

    def print_emission_totals(self):
        # For debugging purposes, print the emission totals through the entire simulation period
        # calculate print widths
        max_cat_len = 0
        max_unit_len = 2 # the width of 'Tg'
        for tracer in self.species:
            if tracer in self.emis_print_unit:
                max_unit_len = max(max_unit_len, len(self.emis_print_unit[tracer]))
            for region in self.zoom_regions_names:
                for category in self.Emission[region][tracer]['categories']:
                    max_cat_len = max(max_cat_len, len(category))

        for tracer in self.species:
            try:
                emis_print_unit  = self.emis_print_unit[tracer]
                emis_print_scale = self.emis_print_scale[tracer]
            except KeyError:
                emis_print_unit  = 'Tg'
                emis_print_scale = 1.0E-9

            print()
            print(self.pre_chars['hline']*8 + ' Emission totals for %s '%tracer + self.pre_chars['hline']*8)
            for region in self.zoom_regions_names:
                print('    '+self.pre_chars['hline']*4 + ' region %s '%region + self.pre_chars['hline']*4)
                for category in self.Emission[region][tracer]['categories']:
                    nt = self.Emission[region][tracer][category]['emission_data'].shape[0]
                    emis_total = 0.0
                    dy = 0.0
                    for i in range(nt):
                        t1 = self.Emission[region][tracer][category]['time_interval']['time_start'][i]
                        t2 = self.Emission[region][tracer][category]['time_interval']['time_end'][i]
                        dt = (t2-t1).total_seconds()
                        dy += dt/86400.0/365.25
                        # emission data are in Kg tracer/grid cell/second
                        emis = self.Emission[region][tracer][category]['emission_data'][i]
                        emis_total = emis_total + emis_print_scale * np.sum(emis*dt)
                    format_string = '%%%is : %%10.2f %%%is %8s  (%%10.2f %%s/year)'%(max_cat_len, max_unit_len, tracer.ljust(8))
                    print(format_string%(
                        category.rjust(max_cat_len), emis_total, emis_print_unit.ljust(max_unit_len), emis_total/dy, emis_print_unit))
                    # print('%25s : %11.4g %s %8s   (%11.4g %s/year)'%(
                    #         category.rjust(25), emis_total, emis_print_unit, tracer.ljust(8), emis_total/dy, emis_print_unit))
        print()

    def get_class_from_name( self, class_name):
        _temp = __import__('Emissions', fromlist=[class_name])
        try:
            class_from_name = _temp.__dict__[class_name]
            return class_from_name
        except KeyError:
            sys.stderr.write("Class %s not defined in %s.\n"%(class_name,'Emission'))
            sys.exit()
        except:
            sys.stderr.write("Unknown error importing %s\n"%class_name)
            sys.exit()

    def __call__(self, randomize=False, zero=False):
        if randomize and zero:
            raise RuntimeError('You can choose to either randomize emissions or zero them out, but not both')
        if randomize:
            self.Emission.setRandom()
        elif zero:
            self.Emission.setZero()
        self.WriteEmissions()
        return self.Emission

    def ZeroEmission(self, start_time, region):
        # Sometimes we want to specify zero emissions for a category. In that case, just call this routine.
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        nlat = len(op_lats) - 1
        nlon = len(op_lons) - 1
        return np.zeros((nlat, nlon), dtype=np.float64)

    def readEmission(self, input_file, emis_type=None):
        """
        Sometimes we want to start from emissions that have already been optimized. In that case, we need to know
        which file to read it from (should be some optimized_state*.nc4). We will fill the self.Emission structure
        from that file.
        """
        if emis_type == 'apos':
            var_name = 'poste_emission'
        elif emis_type == 'apri':
            var_name = 'prior_emission'
        else:
            var_name = 'emission'
        with my_Dataset(input_file, 'r') as fid:
            for region_name in self.zoom_regions_names:
                reg_gid = fid.groups[region_name]
                for tracer in self.species:
                    tra_gid = reg_gid.groups[tracer]
                    for cat_name in self.Emission[region_name][tracer]['categories']:
                        cat_gid = tra_gid.groups[cat_name]
                        self.Emission[region_name][tracer][cat_name]['emission_data'] = cat_gid.variables[var_name][:]

    def consolidateDailyCycles(self, **kwargs):
        """
        Takes the individual dailycycle_temp_* files written out by LoopThroughPeriods and creates one
        daily cycle file per day. In some cases we may not want to overwrite existing daily cycle files,
        such as for MC inversions. In those cases, setting overwrite=False will just delete the temp
        files (which are in the output folder) without touching the daily cycle files in the input folder.
        """
        if 'overwrite' in kwargs:
            overwrite = kwargs['overwrite']
        else:
            key_name = '%s.daily_cycle.overwrite'%self.tracer
            overwrite = self.rcf.get(key_name, 'bool', default=True)

        if not overwrite:
            print('%s Not overwriting daily cycle files for %s'%(self.pre_chars['warn'], self.tracer))

        for cur_time in self.dailycycle_dates:
            output_filename = os.path.join(self.rcf.get('dailycycle.folder'), cur_time.strftime("%Y/%m"), \
                self.rcf.get('%s.dailycycle.prefix'%self.tracer)+cur_time.strftime("%Y%m%d.nc4"))
            if os.path.exists(output_filename) and (not overwrite):
                # just delete the temp files
                for ireg, region in enumerate(self.zoom_regions_names):
                    categories = self.Emission[region][self.tracer]['categories']
                    for icat, cat in enumerate(categories):
                        # only delete file if category has sub-period variations
                        write_cycle = self.rcf.get('%s.%s.dailycycle'%(self.tracer, cat), 'bool', default=False)
                        input_filename = os.path.join(self.output_dir, 'dailycycle_temp_%s_cat%i_%s.nc'%(region,icat,cur_time.strftime("%Y%m%d")))
                        if os.path.exists(input_filename):
                            # does an input file exist when one shouldn't?
                            if (not write_cycle):
                                raise RuntimeError('Tracer %s, category %s should not have a daily cycle file, but %s exists'%(self.tracer, cat, input_filename))
                            else:
                                os.remove(input_filename)
            else:
                checkDir(output_filename)
                ofid = my_Dataset(output_filename, 'w')
                for ireg, region in enumerate(self.zoom_regions_names):
                    ogid_reg = ofid.createGroup(region)
                    ogid_reg.createDimension('latitude', self.zoom_regions_lat[ireg][2])
                    ogid_reg.createDimension('longitude', self.zoom_regions_lon[ireg][2])
                    categories = self.Emission[region][self.tracer]['categories']
                    for icat, cat in enumerate(categories):
                        # only create a category in the output file if the category has subdaily variations
                        write_cycle = self.rcf.get('%s.%s.dailycycle'%(self.tracer, cat), 'bool', default=False)
                        if write_cycle:
                            cat_granularity_sec = self.rcf.get('%s.%s.source.resolution.temporal'%(self.tracer, cat), 'int')
                            time_steps_per_day = 86400//cat_granularity_sec

                            ogid_cat = ogid_reg.createGroup(cat)
                            ogid_cat.createDimension('timesteps', time_steps_per_day)
                            input_filename = os.path.join(self.output_dir, 'dailycycle_temp_%s_cat%i_%s.nc'%\
                                (region,icat,cur_time.strftime("%Y%m%d")))
                            with my_Dataset(input_filename, 'r') as ifid:
                                emis = ifid.variables['emission_anomaly'][:]
                            v = ogid_cat.createVariable('emission_anomaly', np.float64, ('timesteps','latitude','longitude'))
                            v[:] = emis
                            os.remove(input_filename)

                ofid.close()

    def LoopThroughPeriods(self, **kwargs):
        """
        A single call to self.read*Flux gives the flux (in Kg tracer/cell/sec) during some granularity time window for a single
        category. This routine aggregates those fluxes into total flux over a given period, and writes out the daily
        cycle files. This is complicated if the granularity of emissions is different for different categories. For each
        category, we will write a different daily cycle file, and at the end of the subroutine we will assemble them
        together into one daily cycle file per day.
        """
        try:
            emis_print_unit  = self.emis_print_unit[self.tracer]
            emis_print_scale = self.emis_print_scale[self.tracer]
        except KeyError:
            emis_print_unit  = 'Tg'
            emis_print_scale = 1.0E-9
        verbose = kwargs['verbose'] if 'verbose' in kwargs else False
        if not verbose:
            # calculate the max length of the string 'tracer/region/category'
            pbar_desc_len = 0
            for region in self.Emission['regions']:
                for tracer in self.Emission[region]['tracers']:
                    for category in self.Emission[region][tracer]['categories']:
                        pbar_desc_len = max(pbar_desc_len, len('%s/%s/%s'%(tracer,region,category)))

        self.dailycycle_dates = set() # no harm done even if we don't want diurnal cycles
        self.Emission[self.tracer]['tf_bb_diurnal'] =  None
        subperiod_var = False

        for ireg, region in enumerate(self.zoom_regions_names):
            categories = self.Emission[region][self.tracer]['categories']
            for icat, cat in enumerate(categories):
                # What is the routine which is supposed to read fluxes for this category?
                flux_routine = self.rcf.get('%s.%s.routine'%(self.tracer, cat))
                readFlux = getattr(self, flux_routine)
                write_cycle = self.rcf.get('%s.%s.dailycycle'%(self.tracer, cat), 'bool', default=False)
                subperiod_var = subperiod_var or write_cycle

                # Should we multiply emissions by certain factors over certain regions? Will be applied inside the time loop.
                num_scales = self.rcf.get('emission.%s.%s.num_scales'%(self.tracer, cat), 'int', default=0)
                if num_scales > 0:
                    print("%s Emissions for %s/%s will be scaled heterogeneously"%(self.pre_chars['stat'], self.tracer, cat))

                # What is the temporal resolution of this flux? If not specified, default to the time
                # resolution specified for this category
                try:
                    cat_granularity_sec = self.rcf.get('%s.%s.source.resolution.temporal'%(self.tracer, cat), 'int')
                    cat_granularity = timedelta(seconds=cat_granularity_sec)
                    read_multiple_steps = True # emission over each period to be assembled by multiple calls to readFlux
                except KeyError:
                    cat_granularity = self.Emission[region][self.tracer][cat]['time_interval']['dt']
                    # cat_granularity_sec = cat_granularity.total_seconds()
                    cat_granularity_sec = None # should not be needed, so throw an error if this is used
                    read_multiple_steps = False # emission over each period to be calculated by a single readFlux call

                # Do we need to calculate emission errors separately for this category?
                sep_error = self.rcf.get('%s.%s.sep_error'%(self.tracer, cat), 'bool', default=False)
                fill_error = self.Emission[region][self.tracer][cat]['optimize'] and sep_error # no need to fill if not optimized
                if fill_error:
                    try:
                        err_routine = self.rcf.get('%s.%s.error.routine'%(self.tracer, cat))
                        readError = getattr(self, err_routine)
                        print("Errors for %s/%s will be calculated by %s"%(self.tracer, cat, err_routine))
                    except KeyError:
                        err_routine = None
                        print("%s Errors for %s/%s are defined by the net flux but will be stored separately"%(self.pre_chars['stat'], self.tracer, cat))

                # Should we scale errors for this category based on masks? Will be applied inside the time loop.
                scale_error = self.rcf.get('%s.%s.scale_error'%(self.tracer, cat), 'bool', default=False)
                if scale_error:
                    print("%s Errors for %s/%s to be heterogeneously scaled"%(self.pre_chars['stat'], self.tracer, cat))

                if not verbose:
                    pbar = tqdm(
                        total=len(self.Emission[region][self.tracer][cat]['time_interval']['time_mid']),
                        desc=('%s/%s/%s'%(self.tracer, region, cat)).rjust(pbar_desc_len), ncols=tqdm_cols)

                for time_index, time in enumerate(self.Emission[region][self.tracer][cat]['time_interval']['time_mid']):
                    time_start = self.Emission[region][self.tracer][cat]['time_interval']['time_start'][time_index]
                    time_end   = self.Emission[region][self.tracer][cat]['time_interval']['time_end'][time_index]
                    sec_period = (time_end - time_start).total_seconds()

                    nlat, nlon = self.zoom_info[region]['jm'], self.zoom_info[region]['im']
                    emission_coarse = np.zeros((nlat, nlon), np.float64) # this one will hold the total emission over this time period

                    if read_multiple_steps: # If we're issuing multiple calls to readFlux to read this time period
                        # How many periods are there in this time window?
                        del_period = int(sec_period)//int(cat_granularity_sec)
                        emission_fine = np.zeros((del_period, nlat, nlon), np.float64)

                        i_time = 0
                        cur_time = time_start
                        while cur_time < time_end:
                            emission_fine[i_time] = readFlux(cur_time, region)
                            i_time += 1
                            cur_time += cat_granularity

                        # Do we need to scale the emissions heterogeneously?
                        if num_scales > 0:
                            emission_fine = self.multiplyEmission(emission_fine, region, cat)

                        # what is the total emission?
                        for emis in emission_fine:
                            emission_coarse += (emis * cat_granularity_sec)

                        # calculate total, remembering that emission_coarse is now in Kg tracer/gridbox/period
                        if verbose:
                            total_emis_per_period = emission_coarse.sum()*emis_print_scale

                        emission_coarse = emission_coarse/sec_period # bring back to per second

                    else: # versus if we're reading the emission for this period at one go
                        emission_coarse = readFlux(time_start, time_end, region) # Kg tracer/cell/sec

                        # Do we need to scale the emissions heterogeneously?
                        if num_scales > 0:
                            emission_coarse = self.multiplyEmission(emission_coarse, region, cat)

                        if verbose:
                            total_emis_per_period = emission_coarse.sum() * sec_period * emis_print_scale # per period

                    self.Emission[region][self.tracer][cat]['emission_data'][time_index,:,:] = emission_coarse

                    if verbose:
                        total_emis_per_year = 365.25 * 86400 * (total_emis_per_period/sec_period)
                        print("%10s %20s %s-%s %10s : %20.6f %s    (%10.2f %s/yr)"%(
                            self.tracer, cat,
                            time_start.strftime("%Y/%m/%d"), time_end.strftime("%Y/%m/%d"),
                            region, total_emis_per_period, emis_print_unit,
                            total_emis_per_year, emis_print_unit,
                            ))
                    else:
                        pbar.update()

                    # Fill up the emission error structure, if required
                    if fill_error:
                        if err_routine is not None:
                            self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:] = readError(time_start, time_end, region)
                        else:
                            err_frac = self.Emission[region][self.tracer][cat]['error']/100.0
                            self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:] = err_frac * np.abs(emission_coarse)

                        if scale_error:
                            # this is inside the 'fill_error' block because errors cannot be scaled unless they're first calculated separately
                            prev_error = self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:].copy()
                            self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:] = self.multiplyError(region, cat, unscaled_error=prev_error)

                    if write_cycle:
                        # take the average out of emission_fine
                        emission_fine = emission_fine - np.average(emission_fine, axis=0)
                        cur_time = time_start
                        i_time = 0
                        # How many self.granularity are there in one day?
                        time_steps_per_day = 86400//cat_granularity_sec
                        while cur_time < time_end:
                            t_idx_1 = i_time * time_steps_per_day
                            t_idx_2 = (i_time+1) * time_steps_per_day
                            file_name = os.path.join(self.output_dir, \
                                'dailycycle_temp_%s_cat%i_%s.nc'%(region,icat,cur_time.strftime("%Y%m%d")))
                            self.dailycycle_dates.add(cur_time)
                            if os.path.exists(file_name):
                                os.remove(file_name)
                            checkDir(file_name)
                            fid = my_Dataset(file_name, 'w')
                            fid.createDimension('nt', time_steps_per_day)
                            fid.createDimension('nlat', emission_fine.shape[1])
                            fid.createDimension('nlon', emission_fine.shape[2])
                            v = fid.createVariable('emission_anomaly', np.float64, ('nt','nlat','nlon'))
                            v[:] = emission_fine[t_idx_1:t_idx_2]
                            fid.close()
                            i_time += 1
                            cur_time += timedelta(days=1)

                if not verbose:
                    pbar.close()

        if subperiod_var:
            # In case we're doing a MC estimation of posterior covariance, do not overwrite daily cycle files
            # That should be specified as an rc key, not here
            self.consolidateDailyCycles()
