#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os, glob
sys.dont_write_bytecode = True

import warnings
warnings.simplefilter('always', UserWarning)

from collections import defaultdict, OrderedDict, Counter
from datetime import datetime, timedelta
import numpy as np
from Utilities import checkDir

from Observations_base import Observations
from helper_functions import isclose, my_Dataset, decimal_date
from Observations_CH4 import CH4_NOAA_IDS


class CH4_NOAA_IDS_wetlands(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_wetlands, self).__init__(*args, **kwargs)
        self.tracer = 'wetl'

class CH4_NOAA_IDS_geologic(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_geologic, self).__init__(*args, **kwargs)
        self.tracer = 'geo'

class CH4_NOAA_IDS_termite(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_termite, self).__init__(*args, **kwargs)
        self.tracer = 'onat'

class CH4_NOAA_IDS_oilgas(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_oilgas, self).__init__(*args, **kwargs)
        self.tracer = 'oilgas'

class CH4_NOAA_IDS_coal(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_coal, self).__init__(*args, **kwargs)
        self.tracer = 'coal'

class CH4_NOAA_IDS_waste(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_waste, self).__init__(*args, **kwargs)
        self.tracer = 'waste'

class CH4_NOAA_IDS_ruminant(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_ruminant, self).__init__(*args, **kwargs)
        self.tracer = 'rum'

class CH4_NOAA_IDS_rice(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_rice, self).__init__(*args, **kwargs)
        self.tracer = 'rice'

class CH4_NOAA_IDS_biomass(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_biomass, self).__init__(*args, **kwargs)
        self.tracer = 'bburn'

class CH4_NOAA_IDS_energy(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_energy, self).__init__(*args, **kwargs)
        self.tracer = 'indus'

class CH4_NOAA_IDS_biofuel(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_biofuel, self).__init__(*args, **kwargs)
        self.tracer = 'biof'

class CH4_NOAA_IDS_bg(CH4_NOAA_IDS):

    def __init__(self, *args, **kwargs):
        super(CH4_NOAA_IDS_bg, self).__init__(*args, **kwargs)
        self.tracer = 'bgrnd'
