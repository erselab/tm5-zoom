#!/usr/bin/env python
# -*- coding: utf-8 -*-

import warnings
warnings.filterwarnings("ignore",category=DeprecationWarning)

import sys
sys.dont_write_bytecode = True

import argparse, os, rc, shutil
from collections import OrderedDict
from netCDF4 import Dataset
import numpy as np

parser = argparse.ArgumentParser(usage='Usage: %(prog)s <options> rc-file', formatter_class=lambda prog: argparse.HelpFormatter(prog,max_help_position=30,width=130))

parser.add_argument('rc_file', metavar='rc-file', help='Name of the rc file to run the model')

parser.add_argument('--start-year', '-s', type=int, default=1997, help='The first year of the individual stitched runs (default: %(default)i)')
parser.add_argument('--end-year', '-e', type=int, default=2017, help='The last year of the individual stitched runs (default: %(default)i)')
parser.add_argument('--tskip', type=int, default=3, help='The time difference in year between the start times of two segments (default: %(default)i)')
parser.add_argument('--period', type=int, default=5, help='The time period of each inversion, in years (default: %(default)i)')
parser.add_argument('--spinup', type=int, default=1, help='The spin-up period for each inversion, in years (default: %(default)i)')
parser.add_argument('--spindown', type=int, default=1, help='The spin-down period for each inversion, in years (default: %(default)i)')
parser.add_argument('--tag', '-t', dest='dir_tag', default='', metavar='Label', help='Optional folder tag to separate multiple runs with same start/end times')
parser.add_argument('--prior', dest='prior_emis', action='store_true', default=False, help='Stitch prior emissions instead of posterior (default: %(default)s)')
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

map_run_to_period = OrderedDict()
start_year = args.start_year
while start_year < args.end_year:
    end_year = start_year + args.period
    if start_year == args.start_year:
        map_run_to_period[(start_year, end_year)] = (start_year, end_year-args.spindown)
    elif end_year == args.end_year:
        map_run_to_period[(start_year, end_year)] = (start_year+args.spinup, end_year)
        break # reached end
    else:
        map_run_to_period[(start_year, end_year)] = (start_year+args.spinup, end_year-args.spindown)
    start_year += args.tskip

# for start_year in range(args.start_year, args.end_year-args.period+1, args.tskip):
    # end_year = start_year + args.period
    # if start_year == args.start_year:
        # map_run_to_period[(start_year, end_year)] = (start_year, end_year-args.spindown)
    # elif end_year == args.end_year:
        # map_run_to_period[(start_year, end_year)] = (start_year+args.spinup, end_year)
    # else:
        # map_run_to_period[(start_year, end_year)] = (start_year+args.spinup, end_year-args.spindown)

for k,v in map_run_to_period.items():
    print('Run from %i-%i will contribute flux from %i-%i'%(k+v))

from RunTM5 import RunTM5

# the folder where the stitched flux will go
r = RunTM5((args.start_year, 1, 1), (args.end_year, 1, 1), args.dir_tag)
restart_dir_tgt = os.path.join(r.output_dir, 'restart')
if not os.path.isdir(restart_dir_tgt):
    os.makedirs(restart_dir_tgt)
restart_file_tgt = os.path.join(restart_dir_tgt, 'TM5_restart_%04i01010000.nc'%args.start_year)
if os.path.exists(restart_file_tgt) or os.path.islink(restart_file_tgt):
    os.remove(restart_file_tgt)

# Both emissions and Delta need to be stitched
output_file_delta = os.path.join(r.output_dir, 'Delta.nc')
output_file_emis = os.path.join(r.output_dir, 'emission.nc4')

print('Writing output to %s and %s'%(output_file_emis, output_file_delta))

comp_dict = {'zlib': True, 'complevel': 9, 'shuffle': True}

with Dataset(output_file_emis, 'w') as ofid, Dataset(output_file_delta, 'w') as del_ofid:
    num_output_months = 12*(args.end_year-args.start_year)
    file_struct_made = False
    ofid.createDimension('itime', 6)
    del_ofid.createDimension('itime', 6)
    idx_out = 0

    for run_period, flux_period in map_run_to_period.items():
        r = RunTM5((run_period[0],1,1), (run_period[1],1,1), args.dir_tag)
        if args.prior_emis:
            input_file_emis = os.path.join(r.output_dir, 'emission_apri.nc4')
        else:
            input_file_emis = os.path.join(r.output_dir, 'emission_apos.nc4')
        input_file_delta = os.path.join(r.output_dir, 'Delta.nc')

        with Dataset(input_file_emis, 'r') as ifid, Dataset(input_file_delta, 'r') as del_ifid:

            if not file_struct_made:
                for region_name, igid in ifid.groups.items():
                    ogid = ofid.createGroup(region_name) # the emission file
                    for dim_name, dim_obj in igid.dimensions.items():
                        ogid.createDimension(dim_name, len(dim_obj))
                    for attr_name in igid.ncattrs():
                        setattr(ogid, attr_name, getattr(igid, attr_name))

                    del_ogid = del_ofid.createGroup(region_name) # the Delta file
                    del_igid = del_ifid.groups[region_name]
                    for dim_name, dim_obj in del_igid.dimensions.items():
                        del_ogid.createDimension(dim_name, len(dim_obj))
                    for attr_name in del_igid.ncattrs():
                        setattr(del_ogid, attr_name, getattr(del_igid, attr_name))

                    for tracer_name, itgid in igid.groups.items():
                        otgid = ogid.createGroup(tracer_name) # the emission file (Delta file does not have a tracer group)

                        for cat_name, icgid in itgid.groups.items():
                            ocgid = otgid.createGroup(cat_name) # the emission file

                            ocgid.createDimension('nt', num_output_months)
                            for attr_name in icgid.ncattrs():
                                setattr(ocgid, attr_name, getattr(icgid, attr_name))

                            for var_name, v_in in icgid.variables.items():
                                v_out = ocgid.createVariable(var_name, v_in.dtype, v_in.dimensions, **comp_dict)

                                for attr_name in v_in.ncattrs():
                                    setattr(v_out, attr_name, getattr(v_in, attr_name))

                            if tracer_name == 'CD13C':
                                del_ocgid = del_ogid.createGroup(cat_name) # the Delta file
                                del_icgid = del_igid.groups[cat_name]
                                del_ocgid.createDimension('nt', num_output_months)
                                for attr_name in del_icgid.ncattrs():
                                    setattr(del_ocgid, attr_name, getattr(del_icgid, attr_name))

                                for var_name, v_in in del_icgid.variables.items():
                                    v_out = del_ocgid.createVariable(var_name, v_in.dtype, v_in.dimensions, **comp_dict)

                                    for attr_name in v_in.ncattrs():
                                        setattr(v_out, attr_name, getattr(v_in, attr_name))

                restart_file_src = os.path.join(r.output_dir, 'restart', 'TM5_restart_%04i01010000.nc'%run_period[0])
                if os.path.islink(restart_file_src):
                    restart_file_src = os.path.realpath(restart_file_src)
                os.symlink(restart_file_src, restart_file_tgt)

                file_struct_made = True

            nt_in = 12*(flux_period[1]-flux_period[0])
            idx_in = 12*(flux_period[0]-run_period[0])

            for region_name, igid in ifid.groups.items():
                ogid = ofid.groups[region_name]
                del_igid = del_ifid.groups[region_name]
                del_ogid = del_ofid.groups[region_name]

                for tracer_name, itgid in igid.groups.items():
                    otgid = ogid.groups[tracer_name]
                    for cat_name, icgid in itgid.groups.items():
                        ocgid = otgid.groups[cat_name]
                        for var_name, v_in in icgid.variables.items():
                            v_out = ocgid.variables[var_name]
                            v_out[idx_out:idx_out+nt_in] = v_in[idx_in:idx_in+nt_in]
                        setattr(ocgid, 'index_%i-%i'%(idx_out,idx_out+nt_in), '%i-%i of %s'%(idx_in, idx_in+nt_in, input_file_emis))

                        if tracer_name == 'CD13C':
                            del_icgid = del_igid.groups[cat_name]
                            del_ocgid = del_ogid.groups[cat_name]
                            for var_name, v_in in del_icgid.variables.items():
                                v_out = del_ocgid.variables[var_name]
                                v_out[idx_out:idx_out+nt_in] = v_in[idx_in:idx_in+nt_in]
                            setattr(del_ocgid, 'index_%i-%i'%(idx_out,idx_out+nt_in), '%i-%i of %s'%(idx_in, idx_in+nt_in, input_file_delta))

            idx_out += nt_in

# Now verify if the variables have been stitched properly
with Dataset(output_file_emis, 'r') as emis_fid, Dataset(output_file_delta, 'r') as del_fid:
    for region_name in emis_fid.groups.keys():
        emis_reg_gid = emis_fid.groups[region_name]
        del_reg_gid = del_fid.groups[region_name]

        # first the emission file
        for tracer_name, emis_tr_gid in emis_reg_gid.groups.items():
            for cat_name in emis_tr_gid.groups.keys():
                emis_cat_gid = emis_tr_gid.groups[cat_name]

                # Read the indices
                index_dict = {}
                for attr_name in emis_cat_gid.ncattrs():
                    if attr_name.startswith('index_'):
                        attr_value = getattr(emis_cat_gid, attr_name)
                        dst_indices = (int(x) for x in attr_name.split('_')[1].split('-'))
                        src_indices = (int(x) for x in attr_value.split(' of ')[0].split('-'))
                        src_filename = attr_value.split(' of ')[1]
                        index_dict[dst_indices] = {'file': src_filename, 'indices': src_indices}

                for dst_indices in index_dict.keys():
                    i1,i2 = dst_indices
                    file_name = index_dict[dst_indices]['file']
                    j1,j2 = index_dict[dst_indices]['indices']

                    with Dataset(file_name, 'r') as ifid:
                        for var_name, v_dst in emis_cat_gid.variables.items():
                            v_src = ifid.groups[region_name].groups[tracer_name].groups[cat_name].variables[var_name]
                            max_diff = np.abs(v_dst[i1:i2] - v_src[j1:j2]).max()
                            if max_diff > 1.0E-12:
                                print("/%s/%s/%s/%s :: %.5g"%(region_name, tracer_name, cat_name, var_name, max_diff))

        # now the Delta file
        for cat_name in del_reg_gid.groups.keys():
            del_cat_gid = del_reg_gid.groups[cat_name]

            # Read the indices
            index_dict = {}
            for attr_name in del_cat_gid.ncattrs():
                if attr_name.startswith('index_'):
                    attr_value = getattr(del_cat_gid, attr_name)
                    dst_indices = (int(x) for x in attr_name.split('_')[1].split('-'))
                    src_indices = (int(x) for x in attr_value.split(' of ')[0].split('-'))
                    src_filename = attr_value.split(' of ')[1]
                    index_dict[dst_indices] = {'file': src_filename, 'indices': src_indices}

            for dst_indices in index_dict.keys():
                i1,i2 = dst_indices
                file_name = index_dict[dst_indices]['file']
                j1,j2 = index_dict[dst_indices]['indices']

                with Dataset(file_name, 'r') as ifid:
                    for var_name, v_dst in del_cat_gid.variables.items():
                        v_src = ifid.groups[region_name].groups[cat_name].variables[var_name]
                        max_diff = np.abs(v_dst[i1:i2] - v_src[j1:j2]).max()
                        if max_diff > 1.0E-12:
                            print("/%s/%s/%s :: %.5g"%(region_name, cat_name, var_name, max_diff))

if args.prior_emis:
    output_file_emis_copy = os.path.join(os.path.dirname(output_file_emis), 'emission_apri.nc4')
else:
    output_file_emis_copy = os.path.join(os.path.dirname(output_file_emis), 'emission_apos.nc4')
shutil.copy(output_file_emis, output_file_emis_copy)
