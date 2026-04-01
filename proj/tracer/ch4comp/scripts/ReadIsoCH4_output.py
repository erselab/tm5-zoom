#!/usr/bin/env python
# -*- coding: utf-8 -*-
from datetime import datetime
import netCDF4 as nc4
import numpy, os, rc
import sys
sys.dont_write_bytecode = True

from argparse import ArgumentParser, HelpFormatter

parser = ArgumentParser(usage='Usage: %(prog)s <options> rc-file',
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=130))

parser.add_argument('--start', '-s', dest='start_time', nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='Beginning of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='End of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--tag', '-t', dest='dir_tag', default='', metavar='Label',
    help='Optional folder tag to separate multiple runs with same start/end times')

parser.add_argument('rc_file', metavar='rc-file', help='Name of the rc file to run the model')

args = parser.parse_args()

os.environ['pyshell.rc'] = os.path.realpath(args.rc_file)
# Add the proper python paths
rcf = rc.RcFile(os.environ['pyshell.rc'])
base_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'main')
util_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'helper')
f2py_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'f2py', 'lib')
proj_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.proj.root'), 'tracer', rcf.get('my.tracer.name'), 'py')
sys.path.append(base_py_dir)
sys.path.append(util_py_dir)
sys.path.append(f2py_py_dir)
sys.path.append(proj_py_dir)

from RunTM5 import RunTM5

start_time_tuple = tuple(args.start_time)
end_time_tuple = tuple(args.end_time)
r = RunTM5(start_time_tuple, end_time_tuple, args.dir_tag)

# no need to read gigantic arrays
# vars_to_exclude = ['modeled']
vars_to_exclude = []

# stuff very unlikely to change
r_std = 0.0112372 # PDB
comp_dict = dict(zlib=True, shuffle=True, complevel=6)

if '/ch4comp/' in r.output_dir:
    outdir_tot = r.output_dir
    outdir_13 = r.output_dir.replace('/ch4comp/', '/c13h4comp/')
elif '/c13h4comp/' in r.output_dir:
    outdir_13 = r.output_dir
    outdir_tot = r.output_dir.replace('/c13h4comp/', '/ch4comp/')

fn_12 = os.path.join(outdir_tot, 'ch4_obs_summary.nc')
fn_13 = os.path.join(outdir_13, 'ch4c13_obs_summary.nc')
fn_comp = os.path.join(outdir_13, 'c13_obs_summary.nc')

with nc4.Dataset(fn_12, 'r') as fid12, nc4.Dataset(fn_13, 'r') as fid13, nc4.Dataset(fn_comp, 'w') as fid1213:

    fid1213.createDimension("idate", 6)
    fid1213.createDimension('n_tracer', 11)

    setattr(fid1213, 'tracer_components', getattr(fid12, 'tracer_components'))

    for file_name_13, file_data in fid13.groups.items():
        site_name = file_data.site_name
        nobs = len(file_data.dimensions['n_obs'])

        # Read all data from the C13 group
        C13_data = {}
        for var_name, var_value in fid13.groups[file_name_13].variables.items():
            if not var_name in vars_to_exclude:
                C13_data[var_name] = var_value[:]
        evno13 = C13_data['event_number']

        file_name_12 = file_name_13.replace('ch4c13', 'ch4')
        if not file_name_12 in fid12.groups:
            print 'Warning: There is no %s group in %s corresponding to %s'%(file_name_12, fn_12, file_name_13)
            continue

        C_data = {}
        for var_name, var_value in fid12.groups[file_name_12].variables.items():
            if not var_name in vars_to_exclude:
                C_data[var_name] = var_value[:]
        evno12 = C_data['event_number']

        # Now match C13 and C, not assuming that all C13 obs have corresponding C obs
        indices_12 = numpy.where(evno13[:,None] == evno12[None,:])[1]
        indices_13 = numpy.where(evno13[:,None] == evno12[None,:])[0]
        nmatches = len(indices_12)

        if nmatches != nobs:
            print 'Warning: %s has %i C13 obs, but only %i matching C obs'%(file_name_13, nobs, nmatches)
            # Filter the C13 data by matched event numbers
            for k,v in C13_data.items():
                C13_data[k] = v[indices_13]
            # Make a list of missing event numbers
            evno13_matched = evno13[indices_13]
            evno13_left = evno13[~numpy.in1d(evno13, evno13_matched)]
            C13_data['event_numbers_missed'] = evno13_left

        if nmatches == 0:
            print 'Warning: None of the C13 obs in %s had matching event numbers in %s'%(file_name_13, file_name_12)
            continue

        for k,v in C_data.items():
            C_data[k] = v[indices_12]

        # Calculate delta-13C
        c12_mod = C_data['modeled_total'] - C13_data['modeled_total']
        c13_mod = C13_data['modeled_total']
        delta_13_mod = 1000.0 * ((c13_mod/c12_mod)/r_std - 1.0)

        # Create new group containing ch4 and c13ch4 for matching events
        file_name_1213 = file_name_12.replace('ch4', 'ch4-c13ch4')
        newgroup = fid1213.createGroup(file_name_1213)
        setattr(newgroup, 'site_name', site_name)
        newgroup.createDimension("n_obs", None)

        v = newgroup.createVariable("observed_ch4", "f8", ("n_obs",), **comp_dict)
        v[:] = C_data['observed']

        v = newgroup.createVariable("modeled_ch4", "f8", ("n_obs",), **comp_dict)
        v[:] = C_data['modeled_total']

        v = newgroup.createVariable("observed_d13ch4", "f8", ("n_obs",), **comp_dict)
        v[:] = C13_data['observed']

        v = newgroup.createVariable("modeled_d13ch4", "f8", ("n_obs",), **comp_dict)
        v[:] = delta_13_mod

        v = newgroup.createVariable("latitude", "f8", ("n_obs",), **comp_dict)
        v[:] = C13_data['latitude']

        v = newgroup.createVariable("longitude", "f8", ("n_obs",), **comp_dict)
        v[:] = C13_data['longitude']

        v = newgroup.createVariable("altitude", "f8", ("n_obs",), **comp_dict)
        v[:] = C13_data['altitude']

        v = newgroup.createVariable("event_number", "i4", ("n_obs",), **comp_dict)
        v[:] = C13_data['event_number']

        v = newgroup.createVariable("date_components", "i2", ("n_obs", "idate"), **comp_dict)
        v[:] = C13_data['date_components']

        v = newgroup.createVariable("date_decimal", "f8", ("n_obs",), **comp_dict)
        v[:] = C13_data['date_decimal']

        if 'modeled' in C_data:
            v = newgroup.createVariable('modeled_ch4_comps', 'f8', ('n_obs', 'n_tracer'), **comp_dict)
            v[:] = C_data['modeled']

            v = newgroup.createVariable('modeled_c13h4_comps', 'f8', ('n_obs', 'n_tracer'), **comp_dict)
            v[:] = C13_data['modeled']

        if 'event_numbers_missed' in C13_data:
            newgroup.createDimension('n_missed', len(C13_data['event_numbers_missed']))
            v = newgroup.createVariable('event_number_missed', numpy.int32, ('n_missed',), **comp_dict)
            v[:] = C13_data['event_numbers_missed']
