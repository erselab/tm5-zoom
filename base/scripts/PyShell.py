#!/usr/bin/env python
# -*- coding: utf-8 -*-

import warnings
warnings.filterwarnings("ignore",category=DeprecationWarning)

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os, time
from contextlib import contextmanager

os.environ['pyshell.rc'] = os.path.realpath(sys.argv[1])
# Add the proper python paths
rcf = rc.RcFile(os.environ['pyshell.rc'])
base_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'main')
util_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'helper')
f2py_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'f2py', 'lib')
proj_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.proj.root'), 'tracer', rcf.get('my.tracer.name'), 'py')
for folder in [base_py_dir, util_py_dir, f2py_py_dir, proj_py_dir]:
    sys.path.append(folder)

from RunTM5 import RunTM5
from Precon import Precon
from ToolChains import GradientTest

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

# Import the correct optimizer class
opt_module = rcf.get('my.optimizer.class', default='conGrad')
_temp = __import__('Optimizer', fromlist=[pst_module])
try:
    Optimizer = _temp.__dict__[opt_module]
except KeyError:
    sys.stderr.write("Class %s not defined in %s\n"%(opt_module,'Optimizer'))
    sys.exit()
except:
    sys.stderr.write("Unknown error importing %s\n"%opt_module)
    sys.exit()

@contextmanager
def TimeBlock(label):
    start = time.time()
    try:
        yield
    finally:
        end = time.time()
        print(('{0} : {1}'.format(label, end - start)))

# Use the TimeBlock function as:
#
# with TimeBlock("testing"):
#   some_function_tobe_timed()
