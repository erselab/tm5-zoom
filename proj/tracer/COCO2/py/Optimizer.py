#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

from Optimizer_base import Optimizer
from Optimizer_base import conGrad as conGrad_base
from datetime import datetime
from netCDF4 import Dataset
from numpy import *
from random import choice
import string, rc
import os, shutil 

class conGrad(conGrad_base):

    def scale_CO_Flux(self, start_time, region):
        cat = 'biomass burning'
        tracer_from = 'CO'
        times = self.tm5.Emission[region][tracer_from][cat]['time_interval']['time_start']
        # emission factors should be (at most) on monthly resolution
        time_index = times.index(datetime(start_time.year, start_time.month,1)) 
        ef = self.tm5.Emission[region]['EF'][cat]['ef_ratio_data'][time_index,:,:]
        emis_from = self.tm5.Emission[region][tracer_from][cat]['emission_data'][time_index,:,:]
        return emis_from * ef  

    def EvalFunc_pre(self, state_vector):
        self.iter += 1
        self.first_run = self.true_iter == 0
        # The idea is to create a function that returns a (f, g) tuple where f is the functional value and g is the gradient
        # First, the state vector has to be converted to model space and stored in the input file
        self.tm5.state_preco = state_vector
        if self.rcf.get('emissionfactor.ratio.use', default = 'F')=='T':
            for ireg, region in enumerate(self.tm5.region_names):
                cat =  self.rcf.get('emissionfactor.ratio.category')
                tracer_to =  self.rcf.get('emissionfactor.ratio.tracer_to')
                tracer_from =  self.rcf.get('emissionfactor.ratio.tracer_from')
                if self.rcf.get('emissionfactor.ratio.'+region, default = 'F')=='T':
                    for time_index, time in enumerate(self.tm5.Emission[region][tracer_from][cat]['time_interval']['time_mid']):
                        readFlux = getattr(self, 'scale_CO_Flux')
                        self.tm5.Emission[region][tracer_from][cat]['emission_data'][time_index,:,:] = self.scale_CO_Flux(time, region)
        # self.tm5.Emissions.
        self.tm5.StoreToStateFile(self.EmisFile,self.IniFile,self.ParamFile)
        # If we're running forward for the first time and this is not a restart, turn on all outputs to generate apri mismatches
        # If we're running forward for the last time after convergence, turn on all outputs to generate apos mismatches
        # However, we need to store the original values in a dictionary, to restore after the first iteration
        if (self.first_run or self.converged) and self.monitor_flag:
            self.original_outputs = {}
            for key_to_set in self.outputs_to_monitor:
                self.original_outputs[key_to_set] = self.rcf.get(key_to_set)
                self.tm5.rcf.replace(key_to_set, 'T')

    def Var4Dsetup_adj(self):
        # first adjoint run during Var4Dsetup
        self.EvalFunc_mid()
        self.EvalFunc_adj()
        self.EvalFunc_post()
        fid = Dataset(self.comm_file, 'w')
        fid.createDimension('n_state', len(self.state_vec))
        fid.createDimension('dim_x', 0)
        fid.createDimension('dim_g', 0)
        fid.iter_max = self.max_iter
        fid.iter_convergence = self.fixed_iterations
        fid.preduc = 1./self.grad_norm_reduc_factor
        fid.congrad_finished = 0
        for region in self.tm5.region_names:
            rgrp = fid.createGroup(region)
            for tracer in self.species:
                tgrp = rgrp.createGroup(tracer)
                tgrp.createDimension('n_iter', 0)
                var = tgrp.createVariable('J_sat', self.state_vec.dtype, ('n_iter'))
                var[0] = self.tm5.J_obs_dict['sat'][region][tracer]
                var = tgrp.createVariable('J_point', self.state_vec.dtype, ('n_iter'))
                var[0] = self.tm5.J_obs_dict['point'][region][tracer]
        fid.J_tot = self.cost_fn
        var = fid.createVariable('x_c', self.state_vec.dtype, ('n_state', 'dim_x'))
        var[:,0] = self.state_vec
        var = fid.createVariable('g_c', self.state_vec.dtype, ('n_state', 'dim_g'))
        var[:,0] = self.gradient_preco
        fid.close()
        self.initial_grad_norm_preco = linalg.norm(self.gradient_preco)

    def write_gc(self):
        with Dataset(self.comm_file, 'a') as fid:
            len_g = len(fid.dimensions['dim_g'])
            fid.variables['g_c'][:,len_g] = self.gradient_preco
            fid.J_tot = self.cost_fn
            for region in self.tm5.region_names:
                for tracer in self.species:
                    fid.groups[region].groups[tracer].variables['J_sat'][len_g] = self.tm5.J_obs_dict['sat'][region][tracer]
                    fid.groups[region].groups[tracer].variables['J_point'][len_g] = self.tm5.J_obs_dict['point'][region][tracer]

    def restoreFile(self, mode):
        print "restoreFile called with mode %i"%mode
        # mode=0 for interrupted run, mode=1 for finished but non-converged run, mode=2 for restart with stricter convergence criterion
        if mode == 0:
            # the run was interrupted
            # if the run was interrupted while running TM5, there will be one more state vector than gradient
            # we need to knock out that last state vector
            randString = ''.join(choice(string.ascii_letters + string.digits) for x in range(10))
            randFile = os.path.join(os.path.dirname(self.comm_file), randString+'.nc4')
            inFid = Dataset(self.comm_file, 'r')
            outFid = Dataset(randFile, 'w')
            # copy the attributes
            outFid.congrad_finished = 0
            # Sometimes we want to restart with either a stricter/looser convergence criterion, or a higher/lower
            # maximum number of iterations. So here we check if either is true, and update the state file accordingly.
            # iter_max is the number of iterations to do before giving up
            if self.max_iter != inFid.iter_max:
                outFid.iter_max = self.max_iter
            else:
                outFid.iter_max = inFid.iter_max
            # iter_convergence is the number of iterations at which to declare that we've converged
            if self.fixed_iterations != inFid.iter_convergence:
                outFid.iter_convergence = self.fixed_iterations
            else:
                outFid.iter_convergence = inFid.iter_convergence
            # grad norm reduction will be a bit tougher to match, because it's floating point
            tolerance = 1.0E-10 * 1./self.grad_norm_reduc_factor
            if abs(1./self.grad_norm_reduc_factor - inFid.preduc) > tolerance:
                outFid.preduc = 1./self.grad_norm_reduc_factor
            else:
                outFid.preduc = inFid.preduc

            for region in self.tm5.region_names:
                rgrp = outFid.createGroup(region)
                for tracer in self.species:
                    tgrp = rgrp.createGroup(tracer)
                    tgrp.createDimension('n_iter', 0)
                    var = tgrp.createVariable('J_sat', inFid.groups[region].groups[tracer].variables['J_sat'].dtype, ('n_iter'))
                    var[:] = inFid.groups[region].groups[tracer].variables['J_sat'][:]
                    var = tgrp.createVariable('J_point', inFid.groups[region].groups[tracer].variables['J_point'].dtype, ('n_iter'))
                    var[:] = inFid.groups[region].groups[tracer].variables['J_point'][:]

            outFid.J_tot = inFid.J_tot
            # copy the dimensions
            outFid.createDimension('n_state', len(inFid.dimensions['n_state']))
            outFid.createDimension('dim_x', 0)
            outFid.createDimension('dim_g', 0)
            # copy the variables
            dim_g = len(inFid.dimensions['dim_g'])
            v = outFid.createVariable('x_c', inFid.variables['x_c'].dtype, ('n_state','dim_x'))
            v[:] = inFid.variables['x_c'][:,:dim_g]
            v = outFid.createVariable('g_c', inFid.variables['g_c'].dtype, ('n_state','dim_g'))
            v[:] = inFid.variables['g_c'][:,:dim_g]
            outFid.close()
            inFid.close()
            print "Both x_c and g_c reduced to %i vectors"%dim_g
            shutil.move(randFile, self.comm_file)
        elif mode == 1:
            # max_iter was reached
            # we keep all the states and gradients (there are n each), but modify the necessary file attributes
            fid = Dataset(self.comm_file, 'a')
            fid.iter_max = self.max_iter
            fid.preduc = 1./self.grad_norm_reduc_factor
            fid.congrad_finished = int32(0)
            fid.close()
        elif mode == 2:
            # previous run converged
            # so now we either want to run with a stricter convergence
            # or we've stupidly deleted the optimized state file and want to regenerate it
            randString = ''.join(choice(string.ascii_letters + string.digits) for x in range(10))
            randFile = os.path.join(os.path.dirname(self.comm_file), randString+'.nc4')
            inFid = Dataset(self.comm_file, 'r')
            outFid = Dataset(randFile, 'w')
            # copy the attributes
            outFid.preduc = 1./self.grad_norm_reduc_factor
            outFid.iter_max = self.max_iter
            outFid.iter_convergence = self.fixed_iterations
            outFid.congrad_finished = int32(0)
            outFid.J_tot = inFid.J_tot
            # copy the dimensions
            outFid.createDimension('n_state', len(inFid.dimensions['n_state']))
            outFid.createDimension('dim_x', 0)
            outFid.createDimension('dim_g', 0)
            # and now the variables
            stricter_convergence = False # means we just want to run the optimizer through
            if inFid.preduc > outFid.preduc :
                stricter_convergence = True
            if inFid.iter_convergence < outFid.iter_convergence:
                stricter_convergence = True
            # are we looking for stricter convergence?
            if stricter_convergence:
                dim_g = len(inFid.dimensions['dim_g']) - 1 # skip the last state
            # or do we want to run the optimizer through?
            else:
                dim_g = len(inFid.dimensions['dim_g'])
                self.converged = True
                self.finished = True
                self.converged_eigvals = inFid.variables['eigenvalues'][:]
                self.converged_eigvecs = inFid.variables['eigenvectors'][:]
                self.cost_fn = inFid.J_tot
                self.state_vec = inFid.variables['x_c'][:,dim_g-1]

            for region in self.tm5.region_names:
                rgrp = outFid.createGroup(region)
                for tracer in self.species:
                    tgrp = rgrp.createGroup(tracer)
                    tgrp.createDimension('n_iter', 0)
                    var = tgrp.createVariable('J_sat', inFid.groups[region].groups[tracer].variables['J_sat'].dtype, ('n_iter'))
                    var[:] = inFid.groups[region].groups[tracer].variables['J_sat'][:]
                    var = tgrp.createVariable('J_point', inFid.groups[region].groups[tracer].variables['J_point'].dtype, ('n_iter'))
                    var[:] = inFid.groups[region].groups[tracer].variables['J_point'][:]

            v = outFid.createVariable('x_c', inFid.variables['x_c'].dtype, ('n_state','dim_x'))
            v[:] = inFid.variables['x_c'][:,:dim_g]
            v = outFid.createVariable('g_c', inFid.variables['g_c'].dtype, ('n_state','dim_g'))
            v[:] = inFid.variables['g_c'][:,:dim_g]
            outFid.close()
            inFid.close()
            shutil.move(randFile, self.comm_file)
