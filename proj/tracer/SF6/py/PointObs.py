#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True

from PointObs_base import PointObs as PointObs_base

class PointObs(PointObs_base):

    def __init__(self, *args):
        super(PointObs, self).__init__(*args)
        self.tracer = 'SF6'
