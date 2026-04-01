#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

from Satellite_base import ApplySatelliteObs
from Satellite_CH4 import TROPOMI_GSFC, TROPOMI_Bremen

class NoSatObs_d13C(ApplySatelliteObs):

    def __init__(self, *args, **kwargs):
        super(NoSatObs_d13C, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'

    def ApplyAveragingKernel(self, i_obs):
        return False
