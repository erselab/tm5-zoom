#!/usr/bin/env python
# -*- coding: utf-8 -*-

# At some point we will need to transition to python 3... sigh!
from __future__ import division

import sys, os, glob
sys.dont_write_bytecode = True

import numpy as np

from PointObs_base import PointObs

class CH4_tot_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_tot_dep, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'

class CH4_C13_dep(PointObs):

    def __init__(self, *args, **kwargs):
        super(CH4_C13_dep, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'
