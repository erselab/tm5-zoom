#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True

from PointObs_base import PointObs

class dummyPoint(PointObs):

    def __init__(self, *args, **kwargs):
        super(dummyPoint, self).__init__(*args, **kwargs)
        self.tracer = 'dummy_tr'
