#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from datetime import datetime, timedelta
import calendar, time, os
import numpy as np
from netCDF4 import Dataset
import inspect

def print_location(full_path=False, active=True, offset=0, levels=1, end="\n", prefix=''):
    if not active:
        return

    for level in range(levels):
        caller_frame_record = inspect.stack()[level+offset+1]
        frame = caller_frame_record[0]
        info = inspect.getframeinfo(frame)
        filen = info.filename if full_path else os.path.basename(info.filename)
        print('{}[{}:{} {}()]'.format(prefix, filen, info.lineno, info.function), end=end)

# https://medium.com/@neeraj.online/python-show-file-name-and-line-number-when-calling-print-like-javascript-console-log-eb240d757f9a
def debug_print(*args, **kwargs):
    INDENT_STR_DEFAULT = u"\u2605"
    FLAG_ACTIVE_DEFAULT = True
    FLAG_FORCE_LOCATION = False

    if "active" in kwargs:
        active = kwargs.pop("active")
        if not active:
            return

    if "location" in kwargs:
        location = kwargs.pop("location")
    else:
        location = True

    if "indent_str" in kwargs:
        indent_str = kwargs.pop("indent_str")
    else:
        indent_str = INDENT_STR_DEFAULT

    prefix = ""
    if "indent" in kwargs:
        indent = kwargs.pop("indent")
        prefix = indent_str * indent + ' '

    line_start = ""
    if "new_line" in kwargs:
        flag_new_line = kwargs.pop("new_line")
        if flag_new_line:
            line_start = "\n"

    offset = 0
    if "offset" in kwargs:
        offset = kwargs.pop("offset")

    end = " "
    if "end" in kwargs:
        end = kwargs.pop("end")

    if location or FLAG_FORCE_LOCATION:
        print_location(offset=1 + offset, end=end, prefix=prefix)

    print(line_start, end="")
    print(*args, **kwargs)

def get_current_linenumber():
    # https://stackoverflow.com/questions/3056048/filename-and-line-number-of-python-script
    cf = inspect.currentframe()
    return cf.f_back.f_lineno

def find_closest(A, target):
    # http://stackoverflow.com/questions/8914491/finding-the-nearest-value-and-return-the-index-of-array-in-python
    idx = A.searchsorted(target)
    idx = np.clip(idx, 1, len(A)-1)
    left = A[idx-1]
    right = A[idx]
    idx -= target - left < right - target
    return idx

def get_tqdm_cols():
    if sys.version_info > (3,3,0):
        tqdm_cols = None
    else:
        # https://stackoverflow.com/a/3010495/422953
        fno = sys.stdout.fileno()
        if os.isatty(fno):
            import fcntl, termios, struct
            rows, columns, _, _ = struct.unpack('HHHH', fcntl.ioctl(fno, termios.TIOCGWINSZ, struct.pack('HHHH', 0, 0, 0, 0)))
        else:
            columns = None
        tqdm_cols = columns
    return tqdm_cols

def Global_Geometry(nlat, nlon, variant):
    assert (variant in ['geos', 'regular']), "Unknown variant %s"%variant
    Re = 6.371e6 # meters
    if variant == 'geos':
        dlat = 180.0/(nlat-1) # bulk of the sphere
        dlon = 360.0/nlon # bulk of the sphere
        lat_edges = np.zeros(nlat+1, dtype=np.float64)
        lat_edges[0] = -90.0
        lat_edges[-1] = 90.0
        lat_edges[1:nlat] = np.linspace(-90.0+dlat/2., 90.0-dlat/2., nlat-1)
        lon_edges = np.linspace(-180.0-dlon/2., 180.0-dlon/2., nlon+1)
    elif variant == 'regular':
        dlat = 180.0/nlat
        dlon = 360.0/nlon
        lat_edges = np.linspace(-90., 90., nlat+1)
        lon_edges = np.linspace(-180.,180.,nlon+1)

    # now the surface area
    dlon = (np.pi/180.) * dlon
    dS = np.zeros((nlat+1, nlon), np.float64)
    lat_edges_rad = (np.pi/180.0) * lat_edges
    for i, lat in enumerate(lat_edges_rad):
        dS[i] = Re * Re * dlon * np.sin(lat)
    dS = np.diff(dS, axis=0)

    return {
        'lat_edges': lat_edges,
        'lon_edges': lon_edges,
        'surface_area': dS,
        }

def isclose(a, b, rel_tol=1e-09, abs_tol=0.0):
    return abs(a-b) <= max(rel_tol * max(abs(a), abs(b)), abs_tol)

def SurfaceAreaGrid(lat_specs, lon_specs):
    """
    Returns the area of a rectangular lat/lon grid in square meters. 'lat_specs' is a tuple
    (lat_beg, lat_end, lat_divs) and 'lon_end' is a similar tuple for longitudes.
    """
    lat_beg, lat_end, lats = lat_specs
    lon_beg, lon_end, lons = lon_specs
    EarthRad = 6.371e6 # meters
    dLon = (np.pi/180.) * (lon_end-lon_beg)/lons
    dS = np.zeros((lats+1, lons), np.float64)
    Lats = (np.pi/180.) * np.linspace(lat_beg, lat_end, lats+1)
    for i, lat in enumerate(Lats):
        dS[i] = EarthRad * EarthRad * dLon * np.sin(lat)
    dS = np.diff(dS, axis=0)
    return dS

def PCDC_surface_area(nlat, nlon):
    geom = Global_Geometry(nlat, nlon, 'geos')
    return geom['surface_area']

def decimal_date_to_datetime(decimal_date):
    """
    Given a single decimal date such as 2003.4932, convert it to a datetime object datetime(2003, 6, 30, 0, 25, 55, 200000)
    """
    year = int(decimal_date)
    days = (365.0+calendar.isleap(year)) * (decimal_date - year)
    return datetime(year,1,1,0) + timedelta(days=days)

def decimal_date(date_array):
    """
    Given an array or list of datetime objects, convert them to decimal dates. For example, datetime(2009,3,15,9,12,30)
    would be converted to 2009.2010512.
    """
    # check if date_array is a single object
    if isinstance(date_array, datetime):
        return decimal_date_atomic(date_array)
    else:
        ret_array = np.array([decimal_date_atomic(d) for d in date_array], np.float64)
    return ret_array

def decimal_date_atomic(date_obj):
    # This is called by decimal_date to convert a single datetime object into a decimal date
    year = date_obj.year
    dt = date_obj - datetime(year,1,1)
    secs_in_year = dt.seconds + 86400.0 * dt.days
    total_secs = 86400.0 * (int(calendar.isleap(year)) + 365)
    return float(year) + secs_in_year/total_secs

def index_one_array_in_another(bucket_array, drop_array):
    # find indices of drop in bucket
    # https://stackoverflow.com/questions/8251541/numpy-for-every-element-in-one-array-find-the-index-in-another-array
    x = bucket_array
    y = drop_array

    index = np.argsort(x)
    sorted_x = x[index]
    sorted_index = np.searchsorted(sorted_x, y)

    yindex = np.take(index, sorted_index, mode="clip")
    mask = x[yindex] != y

    result = np.ma.array(yindex, mask=mask)
    return result

class PrintFunctions(object):

    def __init__(self, *args, **kwargs):
        super(PrintFunctions, self).__init__()
        self.pre_chars = {
            'succ': '  \u2705',
            'stat': '   \u27a4',
            'warn': '    \u2757',
            'err' : '     \u274c',
            'hline': '\u2501',
            }

class Timer(object):

    def __init__(self, timer_name=None):
        super(Timer, self).__init__()
        self.timer_name = timer_name

    def __enter__(self):
        self.start = time.time()
        return self

    def __exit__(self, *args):
        self.end = time.time()
        self.interval = self.end - self.start
        if self.timer_name is not None:
            print("Time taken for %s: %s"%(self.timer_name, self.repr_timedelta(self.interval)))
            sys.stdout.flush()

    def elapsed_str(self):
        cur_time = time.time()
        interval = cur_time - self.start
        return self.repr_timedelta(interval)

    def repr_timedelta(self, s):
        hours, remainder = divmod(s, 3600)
        minutes, seconds = divmod(remainder, 60)
        cat_str = []
        if hours > 0:
            cat_str.append('%i hours'%hours)
        if minutes > 0:
            cat_str.append('%i minutes'%minutes)
        if seconds > 0:
            cat_str.append('%i seconds'%seconds)
        return ' '.join(cat_str)

class ExecEnvironment(object):
    # A class to make sure that foreground runs come back to the current folder
    def __init__(self, cur_dir, exec_dir):
        self.cur_dir = cur_dir
        self.exec_dir = exec_dir

    def __enter__(self):
        os.chdir(self.exec_dir)
        # debug: print OpenMP mask
        affinity_mask = os.sched_getaffinity(0)
        print("ExecEnvironment :: Affinity mask = ", affinity_mask) 
        print("ExecEnvironment :: Number of allowed CPUs = ", len(affinity_mask))
        if 'OMP_NUM_THREADS' in os.environ:
            num_cores = os.cpu_count()
            affinity_mask = set(range(num_cores))
            os.sched_setaffinity(0, affinity_mask)
            print("ExecEnvironment :: Changed affinity mask = ", os.sched_getaffinity(0))
        sys.stdout.flush()
        # end debug

    def __exit__(self, type, value, tb):
        os.chdir(self.cur_dir)

class del_time(object):

    def __init__(self, del_obj):
        super(del_time, self).__init__()
        # del_obj should be a timedelta object
        self.days = del_obj.days
        self.seconds = del_obj.seconds
        self.microseconds = del_obj.microseconds
        self.resolution = del_obj.resolution

    def to_seconds(self):
        # I'm sick of timedelta not implementing a to_seconds() method
        return (self.seconds + 1.0E-6 * self.microseconds + 86400.0 * self.days)

    def __div__(self, denom):
        self_sec = self.to_seconds()
        denom_sec = denom.to_seconds()
        if self_sec%denom_sec == 0.0:
            return int(self_sec/denom_sec)
        else:
            return self_sec/denom_sec

class DateTime_funcs(object):

    def __init__(self, *args, **kwargs):
        super(DateTime_funcs, self).__init__()

    def decimal_date_to_datetime(self, decimal_date):
        """
        Given a single decimal date such as 2003.4932, convert it to a datetime object datetime(2003, 6, 30, 0, 25, 55, 200000)
        """
        year = int(decimal_date)
        days = (365.0+calendar.isleap(year)) * (decimal_date - year)
        return datetime(year,1,1,0) + timedelta(days=days)

    def decimal_date(self, date_array):
        """
        Given an array or list of datetime objects, convert them to decimal dates. For example, datetime(2009,3,15,9,12,30)
        would be converted to 2009.2010512.
        """
        # check if date_array is a single object
        if isinstance(date_array, datetime):
            return self.decimal_date_atomic(date_array)
        else:
            ret_array = np.array([self.decimal_date_atomic(d) for d in date_array], np.float64)
        return ret_array

    def decimal_date_atomic(self, date_obj):
        # This is called by decimal_date to convert a single datetime object into a decimal date
        year = date_obj.year
        dt = date_obj - datetime(year,1,1)
        secs_in_year = dt.seconds + 86400.0 * dt.days
        total_secs = 86400.0 * (int(calendar.isleap(year)) + 365)
        return float(year) + secs_in_year/total_secs

class my_Dataset(Dataset):

    def __init__(self, file_name, *args, **kwargs):

        # We need to check if the mode is 'r' or 'a'. Basically, if it's not 'w', check for file existence.
        check_exist = True
        if 'mode' in kwargs:
            check_exist = not kwargs['mode'].startswith('w')
        if len(args) > 0:
            check_exist = not args[0].startswith('w')
        if check_exist:
            if not os.path.exists(file_name):
                raise OSError('File %s does not exist'%file_name)

        # If we're trying to write a file, check if the folder exists, and if it doesn't, create it
        check_exist = False
        if 'mode' in kwargs:
            check_exist = check_exist or kwargs['mode'].startswith('w')
        if len(args) > 0:
            check_exist = check_exist or args[0].startswith('w')
        if check_exist:
            dir_name = os.path.dirname(file_name)
            if not os.path.exists(dir_name):
                try:
                    os.makedirs(dir_name)
                except:
                    raise RuntimeError('Cannot create folder %s'%dir_name)

        super(my_Dataset, self).__init__(file_name, *args, **kwargs)
        try:
            self.set_always_mask(False) # https://github.com/Unidata/netcdf4-python/issues/785#issuecomment-526711138 (in more recent versions)
        except AttributeError:
            pass

class Dummy_TQDM(object):

    def __init__(self, iterable, *args, **kwargs):
        super(Dummy_TQDM, self).__init__()
        self.iterator = iter(iterable)

    def __iter__(self):
        return self.iterator

    def __next__(self):
        return next(self.iterator)

    def update(self, *args, **kwargs):
        pass

if sys.version_info > (3,3,0):
    tqdm_cols = None
else:
    # https://stackoverflow.com/a/3010495/422953
    fno = sys.stdout.fileno()
    if os.isatty(fno):
        import fcntl, termios, struct
        rows, columns, _, _ = struct.unpack('HHHH', fcntl.ioctl(fno, termios.TIOCGWINSZ, struct.pack('HHHH', 0, 0, 0, 0)))
    else:
        columns = None
    tqdm_cols = columns

class DummyProgress(object):

    def __init__(self, *args, **kwargs):
        super(DummyProgress, self).__init__()

    def __enter__(self, *args, **kwargs):
        pass

    def __exit__(self, *args, **kwargs):
        pass

    def next(self, *args, **kwargs):
        pass

    def finish(self, *args, **kwargs):
        pass
