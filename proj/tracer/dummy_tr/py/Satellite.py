#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

from Satellite_base import ApplySatelliteObs

class dummy_Satellite(ApplySatelliteObs):

    def __init__(self,tm5Obj):
        ApplySatelliteObs.__init__(self,tm5Obj,debug=False)
        self.at = self.AT
        self.bt = self.BT
