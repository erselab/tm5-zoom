#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True
if sys.version_info <= (3,5,0):
    raise RuntimeError('This python version is too old, please use python 3.5+')

from ToolChains_base import GradientTest, AdjointTest_preco, AdjointTest_model
