#!/usr/bin/env python
# -*- coding: utf-8 -*-

import warnings
warnings.filterwarnings("ignore",category=DeprecationWarning)

import sys
sys.dont_write_bytecode = True

import os, glob, rc, time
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

# Import the correct postprocess class
pst_module = rcf.get('my.postprocess.class', default='Postprocess')
_temp = __import__('Postprocess', fromlist=[pst_module])
try:
    Postprocess = _temp.__dict__[pst_module]
except KeyError:
    sys.stderr.write("Class %s not defined in %s\n"%(pst_module,'Postprocess'))
    sys.exit()
except:
    sys.stderr.write("Unknown error importing %s\n"%pst_module)
    sys.exit()

start_time_tuple = tuple(args.start_time)
end_time_tuple = tuple(args.end_time)

r = RunTM5(start_time_tuple, end_time_tuple, args.dir_tag)
p = Postprocess(r)
r.PointDepartures()
p.Gather_CH4_point_samples()
