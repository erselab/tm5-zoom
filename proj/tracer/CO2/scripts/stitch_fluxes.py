# -*- coding: utf-8 -*-
from __future__ import print_function, division, unicode_literals

import warnings
warnings.filterwarnings("ignore",category=DeprecationWarning)

import sys
sys.dont_write_bytecode = True

import argparse, os, rc, shutil, codecs
from collections import OrderedDict
from netCDF4 import Dataset
import numpy as np
from dateutil.relativedelta import relativedelta
from datetime import datetime, timedelta

# For writing unicode strings
UTF8Writer = codecs.getwriter('utf8')
sys.stdout = UTF8Writer(sys.stdout)

parser = argparse.ArgumentParser(usage='Usage: %(prog)s <options> rc-file', formatter_class=lambda prog: argparse.HelpFormatter(prog,max_help_position=30,width=130))

parser.add_argument('rc_file', metavar='rc-file', help='Name of the rc file to run the model')

parser.add_argument('--start-date', '-s', nargs=3,  type=int, default=(1990,1,1), metavar=('Y','M','D'), help='The starting date of the first stitched run (default: %(default)s)')
parser.add_argument('--end-date'  , '-e', nargs=3,  type=int, default=(2019,7,1), metavar=('Y','M','D'), help='The ending date of the last stitched run (default: %(default)s)')
parser.add_argument('--tskip'     ,       nargs=2,  type=int, default=(4,0), metavar=('Y','M'), help='The time difference in (years, months) between the start times of two segments (default: %(default)s)')
parser.add_argument('--period'    , '-p', nargs=2,  type=int, default=(5,6), metavar=('Y','M'), help='The time period of each inversion, in (years, months) (default: %(default)s)')
parser.add_argument('--spin-up'   ,       nargs=2,  type=int, default=(1,0), metavar=('Y','M'), help='Spin up period of each inversion, in (years,months) (default: %(default)s)')
parser.add_argument('--tag'       , '-t', dest='dir_tag', default='', metavar='tag', help='Optional folder tag to separate multiple runs with same start/end times')
parser.add_argument('--prior'     ,       dest='prior_emis', action='store_true', default=False, help='Stitch prior emissions instead of posterior (default: %(default)s)')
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

# convert all the dates and times to python objects
start_date = datetime(*args.start_date)
end_date = datetime(*args.end_date)
tskip = relativedelta(years=args.tskip[0], months=args.tskip[1])
sim_period = relativedelta(years=args.period[0], months=args.period[1])
spin_up = relativedelta(years=args.spin_up[0], months=args.spin_up[1])
spin_down = sim_period - tskip - spin_up

# for each piece of the inversion, calculate the period over which its flux should be used
map_segment_to_run = OrderedDict()
cur_start = start_date
cur_end = cur_start + sim_period
while cur_end <= end_date:
    if cur_start == start_date:
        map_segment_to_run[(cur_start, cur_end-spin_down)] = {'dates': (cur_start, cur_end)}
    elif cur_end == end_date:
        map_segment_to_run[(cur_start+spin_up, cur_end)] = {'dates': (cur_start, cur_end)}
    else:
        map_segment_to_run[(cur_start+spin_up, cur_end-spin_down)] = {'dates': (cur_start, cur_end)}
    cur_start = cur_start + tskip
    cur_end = cur_start + sim_period

# Check that the segments neither overlap nor have gaps
seg_list = map_segment_to_run.keys()
num_segs = len(seg_list)
for iseg in range(num_segs-1):
    if seg_list[iseg][1] != seg_list[iseg+1][0]:
        raise RuntimeError('Segment %i ends on %s, while segment %i begins on %s'%(iseg, seg_list[iseg][1].strftime('%Y-%m-%d'), iseg+1, seg_list[iseg+1][0].strftime('%Y-%m-%d')))

from RunTM5 import RunTM5
from Emissions_base import Emissions

# Create the RunTM5 object for the full time
r = RunTM5(start_date.timetuple()[:3], end_date.timetuple()[:3], args.dir_tag)

# Create an empty emission structure
em = Emissions(args.start_date, args.end_date, args.dir_tag)
em.create_emission_structure()

# Now create a RunTM5 and an Emission structure for each of the smaller inversions, and read in their individual emissions
for k,v in map_segment_to_run.items():
    st_tuple = v['dates'][0].timetuple()[:3]
    en_tuple = v['dates'][1].timetuple()[:3]
    r_seg = RunTM5(st_tuple, en_tuple, args.dir_tag)
    em_seg = Emissions(st_tuple, en_tuple, args.dir_tag)
    em_seg.create_emission_structure()
    if args.prior_emis:
        input_file_emis = os.path.join(r_seg.output_dir, 'emission_apri.nc4')
    else:
        input_file_emis = os.path.join(r_seg.output_dir, 'emission_apos.nc4')
    em_seg.readEmission(input_file_emis)
    map_segment_to_run[k]['r'] = r_seg
    map_segment_to_run[k]['em'] = em_seg
    print("Read in emissions from %s"%os.path.dirname(input_file_emis))
print()

# Now fill the larger emission structure
for region in em.Emission['regions']:
    for tracer in em.Emission[region]['tracers']:
        # Hack to stop WriteEmissions from complaining
        em.Emission[tracer]['tf_bb_diurnal'] =  None
        for category in em.Emission[region][tracer]['categories']:
            # Even though the emissions should be zero to start with, make sure
            em.Emission[region][tracer][category]['emission_data'][:] = 0.0
            # Do we also need to read and write the errors from the emission file?
            sep_err = r.rcf.get('%s.%s.sep_error'%(tracer, category), 'bool', default=False)
            if sep_err:
                em.Emission[region][tracer][category]['emission_error'][:] = 0.0

            # Loop through each time inteval of the long run
            time_profile_full = em.Emission[region][tracer][category]['time_interval']
            for i_full, (t1_full,t2_full) in enumerate(zip(time_profile_full['time_start'], time_profile_full['time_end'])):
                # Which simulation(s) will supply the flux over this period (t1_full, t2_full)?
                segments = OrderedDict()
                full_dt = (t2_full-t1_full).total_seconds()
                for (seg_beg, seg_end), seg_data in map_segment_to_run.items():
                    if seg_beg >= t2_full or seg_end <= t1_full:
                        continue

                    # Now we know that (seg_beg, seg_end) should supply some flux to (t1_full, t2_full)
                    segments[(seg_beg,seg_end)] = {'index': [], 'frac': []}
                    # Calculate the time indices from the segment flux file, and the fractional overlaps
                    em_seg = seg_data['em']
                    time_profile_seg = em_seg.Emission[region][tracer][category]['time_interval']
                    for i_seg, (t1_seg, t2_seg) in enumerate(zip(time_profile_seg['time_start'], time_profile_seg['time_end'])):
                        # this segment is only supposed to provide fluxes between seg_beg and seg_end
                        if t1_seg >= seg_end or t2_seg <= seg_beg:
                            continue
                        # if (t1_seg,t2_seg) does not overlap with (t1_full,t2_full), don't bother
                        if t1_seg >= t2_full or t2_seg <= t1_full:
                            continue

                        # Now we know that (t1_seg,t2_seg) from this segment has a non-zero contribution to (t1_full,t2_full)
                        t_minus = max(t1_seg, t1_full, seg_beg)
                        t_plus = min(t2_seg, t2_full, seg_end)
                        seg_dt = (t_plus-t_minus).total_seconds()

                        segments[(seg_beg,seg_end)]['index'].append(i_seg)
                        segments[(seg_beg,seg_end)]['frac'].append(seg_dt/full_dt)

                # Check that the fractions all add up to 1, and that they're individually between 0 and 1
                frac_array = []
                for seg_tuple, seg_data in segments.items():
                    frac_array.extend(seg_data['frac'])
                frac_array = np.array(frac_array)
                if np.abs(frac_array.sum()-1.0) > 1.0E-10 or np.any(frac_array < 0.0) or np.any(frac_array > 1.0):
                    # print some debugging info then raise an error
                    print(u'For %s/%s/%s, time period %s \u2212 %s will be filled by:'%(region, tracer, category, t1_full.strftime('%Y-%m-%d'), t2_full.strftime('%Y-%m-%d')))
                    for seg_tuple, seg_data in segments.items():
                        em_seg = map_segment_to_run[seg_tuple]['em']
                        run_date_string = '%s-%s'%(map_segment_to_run[seg_tuple]['dates'][0].strftime('%Y-%m-%d'), map_segment_to_run[seg_tuple]['dates'][1].strftime('%Y-%m-%d'))
                        for i,f in zip(seg_data['index'], seg_data['frac']):
                            t1 = em_seg.Emission[region][tracer][category]['time_interval']['time_start'][i]
                            t2 = em_seg.Emission[region][tracer][category]['time_interval']['time_end'][i]
                            period_string = u'%s \u2212 %s'%(t1.strftime('%Y-%m-%d'), t2.strftime('%Y-%m-%d'))
                            print(u'    Run %s, emission between %s \u2715 %7.4f'%(run_date_string, period_string, f))
                    raise RuntimeError('Fractional weights invalid')

                # Now add fluxes from the relevant emission arrays
                for seg_tuple, seg_data in segments.items():
                    em_seg = map_segment_to_run[seg_tuple]['em']
                    for i,f in zip(seg_data['index'], seg_data['frac']):
                        em.Emission[region][tracer][category]['emission_data'][i_full] += (f*em_seg.Emission[region][tracer][category]['emission_data'][i])
                        if sep_err:
                            em.Emission[region][tracer][category]['emission_error'][i_full] += (f*em_seg.Emission[region][tracer][category]['emission_error'][i])

            print('%s/%s/%s emissions filled'%(region, tracer, category))

# Now write out the longer emission file
em.WriteEmissions()

# Make a copy of that final emission file
output_file_emis = em.emission_file_name
if args.prior_emis:
    output_file_emis_copy = os.path.join(os.path.dirname(output_file_emis), 'emission_apri.nc4')
else:
    output_file_emis_copy = os.path.join(os.path.dirname(output_file_emis), 'emission_apos.nc4')
shutil.copy(output_file_emis, output_file_emis_copy)
