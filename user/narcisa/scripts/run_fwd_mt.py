#!/usr/bin/env python
# -*- coding: utf-8 -*-

# Temporary hack to catch the annoying deprecation warning
# 'ModuleDeprecationWarning: The oldnumeric module will be dropped in Numpy 1.9'
# I mean, jeez, I heard you the first 78 times!

import warnings
warnings.filterwarnings("ignore",category=DeprecationWarning)

# modules:
import sys, os, glob
from optparse import OptionParser, OptionGroup

# unexplained setting:
sys.dont_write_bytecode = True

# exit codes:
retcode_FAIL = -1
retcode_ERROR = 253

parser = OptionParser(usage='%prog [options] rc_file')
parser.add_option('-s', '--start', dest='startTime', help='Beginning of simulation time, in form Y,M,D,H', metavar='Y,M,D[,H]')
parser.add_option('-e', '--end', dest='endTime', help='End of simulation time, in form Y,M,D,H', metavar='Y,M,D[,H]')
parser.add_option('--tag', dest='dir_tag', default='', \
    help='Additional folder to create inside date-specific output folder', metavar='subdir_name')

# Should we generate emission?
parser.add_option('--emis', dest='emission', action="store_true", default=False, \
    help='Assemble emissions before running forward')

# Should we compile the model?
parser.add_option('--compile', dest='compile', action="store_true", default=False, \
    help='Compile the F90 code before running forward')
# new build ?
parser.add_option( '-n', '--new-build', dest='new_build', action="store_true", default=False, \
    help='Remove existing build before compilation.')
# number of build jobs:
parser.add_option( '-j', '--build-jobs', dest='build_jobs', action="store", default='', \
    help='Number of parallel build jobs that could be started.')

# Options to break forward run into several steps
fwd_group = OptionGroup(parser, 'Options for splitting a run')
fwd_group.add_option('--split', dest='split_spec', help='Split the total period into smaller chunks. P should be one of \
D (days), W (weeks), M (months) or Y (years). N is the number of days/weeks/months/years the \
largest chunk should be. If N is ommitted, it is assumed to be 1. If --step is ommitted, \
returns the number of chunks to stdout.', metavar='P[,N]')
fwd_group.add_option('--step', dest='step', type=int, help='Which step number to run?')
parser.add_option_group(fwd_group)

# parse arguments:
(options, args) = parser.parse_args()

# check arguments:
if len(args) != 1:
    sys.stderr.write('You must write one and exactly one rc file as argument\n')
    sys.exit(retcode_ERROR)
#endif

# extract rcfile name from first argument:
os.environ['pyshell.rc'] = os.path.realpath(args[0])


#
# * python paths
#

# base locations:
base_prefix = os.path.abspath( os.path.join( os.pardir, os.pardir, 'base' ) )
proj_prefix = os.path.abspath( os.path.join( os.pardir, os.pardir, 'proj' ) )
# location of f2py modules, might need to be build using '--f2py' flag:
f2py_prefix = os.path.join( base_prefix, 'f2py' )

# prepend the proper python paths
sys.path.insert( 0, os.path.join( base_prefix, 'py', 'main'   ) )
sys.path.insert( 0, os.path.join( base_prefix, 'py', 'helper' ) )
sys.path.insert( 0, os.path.join( f2py_prefix, 'lib'          ) )

# tools:
import rc

# read settings:
rcf = rc.RcFile(os.environ['pyshell.rc'])

# settings specific dirs:
sys.path.insert( 0, os.path.join( proj_prefix, 'tracer', rcf.get('my.tracer.name'), 'py') )


#
# * begin
#


mandatory = ['startTime','endTime']
opt_sufficient = True
for opt_req in mandatory:
    opt_sufficient = opt_sufficient and bool(options.__dict__[opt_req])

if not opt_sufficient:
    sys.stderr.write("Insufficient number of options specified\n")
    sys.exit(3)

d1 = options.startTime.split(',')
d2 = options.endTime.split(',')
d1 = tuple([int(x) for x in d1])
d2 = tuple([int(x) for x in d2])

# model:
from RunTM5 import RunTM5
from ToolChains import * 

r = RunTM5(d1, d2, options.dir_tag)

is_split = False

if options.split_spec != None:
    split_spec = options.split_spec.split(',')
    split_type = split_spec[0]
    if len(split_spec) > 1:
        split_period = int(split_spec[1])
    else:
        split_period = 1
    r.splitRunTime(split_type, split_period)
    n_split = r.split_run_periods['n_time']
    is_split = True
    run_step = (options.step != None)
#endif

# switch:
if not is_split:

    # The old-fashioned forward run
    
    # create emission files ?
    if options.emission : r.SetupEmissions()

    # setup point observations:
    r.SetupPointObservations()

    # setup satellite observations:
    r.SetupSatObservations()

    # build ?
    if options.compile : r.Compile( )

    # run forward model:
    r.RunForward()

    from Postprocess import Postprocess

    if rcf.get('optimize.postprocess', 'bool', default=False):
       pst_module = rcf.get('my.postprocess.class', default='Postprocess')
    _temp = __import__('Postprocess', fromlist=[pst_module])
    Postprocess = _temp.__dict__[pst_module]
    pst = Postprocess(r)
    pst.summarizeOutputs('first')


    # Adjoint test
    #ad=AdjointTest_preco(d1,d2)
    #ad()
    #sys.exit()

    # Gradient test
    #gr=GradientTest(d1,d2)
    #gr()
    #sys.exit()
else:

    # Forward run split over multiple chunks
    if run_step:
        # Yes, we need to run
        if options.step == 0:
            r.Compile( new_build=options.new_build, build_jobs=options.build_jobs )
            print 'after compile'
            # First step, so set up emission and/or compile model if necessary
            if options.emission : r.SetupEmissions()
            # setup point observations:
            r.SetupPointObservations()
            # setup satellite observations:
            r.SetupSatObservations()
            # build ?
            if options.compile : r.Compile( new_build=options.new_build, build_jobs=options.build_jobs )
        #endif  # first step
        # run forward model for this step:
        r.RunForward_step(options.step)
    else:
        # Do not run any step, exit and print the number of steps needed
        sys.stdout.write("%i\n"%n_split)
    #endif

#endif  # split
