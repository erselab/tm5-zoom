#!/usr/bin/env python
#SBATCH -t 30:00:00
#SBATCH -n 20
####//#SBATCH -p staging -t 2:00:00
#######SBATCH -N 1 
# -*- coding: utf-8 -*-

import warnings
warnings.filterwarnings("ignore",category=DeprecationWarning)
import sys, os
sys.stderr = sys.stdout
sys.path.append('py')
sys.dont_write_bytecode = True
import runtools as rt
import ingos_tools as it
from datetime import *
import glob

options, args = rt.parse_options()
#options.noemis = True
#option.noobs = True

rcfile = args[0] 
os.environ['pyshell.rc'] = rcfile
rcf = rt.rcdat()
rcf.add('my.project',options.project)

print '----------------'
print 'Project:', options.project
print 'Rc-file:', rcfile
print '----------------'
print 'Additonal rc arguments:'
if options.rc_args:
    for opt in options.rc_args:
	rcf.setkey(opt.split('=')[0].strip(), opt.split('=')[1].strip())
	print opt.split('=')[0].strip(), opt.split('=')[1].strip()
print '----------------'

#rcf.setkey('start.2.iniconcfile','/home/gmonteil/input/start/ini_spinup_${my.zoom}.nc4')
rcf.ti = datetime.strptime(options.startTime, '%Y%m%d')
rcf.tf = datetime.strptime(options.endTime, '%Y%m%d')
rcf.readfile(rcfile)
rcf.substituteTimes()
rcf = it.propagate_emissions(rcf)

# check if this is a continued run:
if options.continued != None :
    rcf.setkey('istart','3')
    rcf.setkey('start.3.filename','%s/%s/save_%s.nc4'%(rcf.get('my.output.dir'),options.continued,rcf.ti.strftime('%Y%m%d%M%H')))
    print "Continue run from file %s"%rcf.get('start.3.filename')

# setup python paths and make dirs
rt.setup_environment(rcf)

# setup observations
print 'Setup observations:', not options.noobs
if not options.noobs:
    import setup_observations
    setup_observations.create_point_observations_d13c(rcf.get('my.input.dir'),rcf.get('output.point.infile'),rcf.ti,rcf.tf,int(rcf.get('point.noaa.ch4.sampling.strategy')))

# setup runtm5
from RunTM5 import RunTM5
r = RunTM5(rcf)

print 'Setup emissions:',not options.noemis
if not options.noemis:
    em = r.SetupEmissions(rcf)
    em.AdjustEmis(4.93, 51.97, 'd13C', -59.0)
    em.WriteEmissions()

# compile and run
print 'Compile:', not options.nocompile
if not options.nocompile: r.Compile()
print 'Run:', not options.norun
if not options.norun: r.RunForward()

# postprocess
if os.path.isfile(rcf.get('output.dir')+'/save_'+rcf.tf.strftime('%Y%m%d%H%M.nc4')): rt.archive(rcf, '/archive/gmonteil/ingos/')
