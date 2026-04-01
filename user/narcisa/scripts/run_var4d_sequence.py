#!/usr/bin/env python
# -*- coding: utf-8 -*-

from dateutil.relativedelta import relativedelta

# modules:
import sys, os, glob, shutil
from optparse import OptionParser
sys.dont_write_bytecode = True


#
# * arguments
#

parser = OptionParser()
parser.add_option('-s', '--start', dest='startTime')
parser.add_option('-e', '--end', dest='endTime')
parser.add_option('-r', '--restart', action="store_true", dest='restart', default=False)
parser.add_option('--continue', action="store_true", dest='optim_prior', default=False)
parser.add_option('-m', '--modify', action="append", dest='rc_args')
(options, args) = parser.parse_args()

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

from RunTM5 import RunTM5
from Optimizer import conGrad as Optimizer

r = RunTM5(d1, d2)

r.SetupPointObservations()
r.SetupSatObservations()

# If rc entries have been modified, do it here
if options.rc_args:
    sys.stderr.write("WARNING :: Modifying rc keys, changes will not be propagated to inherited rc keys\n")
    for opt in options.rc_args:
        key, value = opt.split("=")
        r.rcf.replace(key, value)
        sys.stderr.write("rc key modified : %s\n"%opt)

key = 'optimize.gradient.norm.reduction'
value = 1e1
r.rcf.replace(key, value)
sys.stderr.write("rc key modified : %s %s\n"%(key,value))

opt = Optimizer(r)
opt.SetupOptimizer(restart=False, optimized_prior_state=options.optim_prior)
opt.Var4D()

shutil.copy(r.rcf.values['output.dir']+'/'+r.rcf.values['optimize.optimizedstate'], r.rcf.values['output.dir']+'/optimized_state_1.nc4')
shutil.copy(r.rcf.values['output.dir']+'/'+r.rcf.values['optimize.communication.file'], r.rcf.values['output.dir']+'/state_trajectory_1.nc4')

for i in range(2,5):
    key = 'optimize.gradient.norm.reduction'
    value = 10.0**i
    r.rcf.replace(key, value)
    sys.stderr.write("rc key modified : %s %s\n"%(key,value))

    opt = Optimizer(r)
    opt.SetupOptimizer(restart=True, optimized_prior_state=options.optim_prior)
    opt.Var4D()

    shutil.copy(r.rcf.values['output.dir']+'/'+r.rcf.values['optimize.optimizedstate'], r.rcf.values['output.dir']+'/optimized_state_'+str(i)+'.nc4')
    shutil.copy(r.rcf.values['output.dir']+'/'+r.rcf.values['optimize.communication.file'], r.rcf.values['output.dir']+'/state_trajectory_'+str(i)+'.nc4') 


