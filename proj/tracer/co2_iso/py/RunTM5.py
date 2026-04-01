#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from RunTM5_base import RunTM5 as RunTM5_base

class RunTM5(RunTM5_base):

    def __init__(self, *args, **kwargs):
        super(RunTM5, self).__init__(*args, **kwargs)
