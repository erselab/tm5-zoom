#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True

from RunTM5_base import RunTM5 as RunTM5_base
from helper_functions import my_Dataset

class RunTM5(RunTM5_base):

    def __init__(self, *args, **kwargs):
        super(RunTM5, self).__init__(*args, **kwargs)

    def StoreParameter(self, parameters, paramFile):
        # this is the method that's different from the base class, for optimizing OH
        if paramFile == None:
            raise NameError('RunTM5.StoreParameter :: no paramFile supplied')
        if not os.path.isfile(paramFile):
            raise RuntimeError('I need %s to already exist'%paramFile)

        with my_Dataset(paramFile, 'a') as fid:
            for k in ['global'] + self.species:
                if parameters[k]['n_param'] > 0:
                    gid = fid.groups[k]
                    v = gid.variables['params']
                    assert parameters[k]['n_param'] == len(v[:])
                    v[:] = parameters[k]['values']

            # now copy over the OH scalars to the parent group
            oh_scalar = parameters['global']['values']
            fid.variables['oh_scale'][:] = oh_scalar
