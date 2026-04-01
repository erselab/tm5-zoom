#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

from Observations_base import Observations
from Observations_CO import CCGG_CO, IASI, Synthetic_CO_point
from Observations_CO2 import RemoTeC, CT2013_CO2, Synthetic_CO2_point, ObsPack_umbrella
