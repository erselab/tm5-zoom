#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import logging
logging.basicConfig(datefmt='%d %b %Y %H:%M:%S', format='%(asctime)s [%(levelname)s] %(message)s', level=logging.INFO)

import os, shutil, glob, pickle
from random import choice
import string
import numpy as np
from Utilities import *
from datetime import datetime
import subprocess as sbp

from Precon import Precon
from Emissions_base import TM5_emission
from helper_functions import Timer, my_Dataset

rcf = rc.RcFile(os.environ['pyshell.rc'])

# The postprocess module
if rcf.get('optimize.postprocess', 'bool', default=False):
    pst_module = rcf.get('my.postprocess.class', default='Postprocess')
    _temp = __import__('Postprocess', fromlist=[pst_module])
    try:
        Postprocess = _temp.__dict__[pst_module]
    except KeyError:
        sys.stderr.write("Class %s not defined in %s\n"%(pst_module,'Postprocess'))
        sys.exit()
    except:
        sys.stderr.write("Unknown error importing %s\n"%pst_module)
        sys.exit()

class Optim_Utils(object):

    def __init__(self, *args, **kwargs):
        super(Optim_Utils, self).__init__()

    def optim_state_file_name(self):
        optim_output_file = os.path.join(self.output_dir, self.rcf.get('optimize.optimizedstate'))
        return optim_output_file

    def TrimFile(self, shave_iters):
        # trim self.comm_file to a lower number of iterations
        comm_file = os.path.join(self.output_dir, os.path.basename(self.rcf.get('optimize.communication.file')))
        dir_name = os.path.dirname(comm_file)
        tmp_file = os.path.join(dir_name, 'state_tmp.nc')
        with my_Dataset(comm_file, 'r') as ifid, my_Dataset(tmp_file, 'w') as ofid:
            ofid.createDimension('n_state', len(ifid.dimensions['n_state']))
            ofid.createDimension('dim_x', len(ifid.dimensions['dim_x'])-shave_iters)
            ofid.createDimension('dim_g', len(ifid.dimensions['dim_g'])-shave_iters)

            v = ofid.createVariable('x_c', np.float64, ('n_state', 'dim_x'))
            v[:] = ifid.variables['x_c'][:,:-shave_iters]
            v = ofid.createVariable('g_c', np.float64, ('n_state', 'dim_g'))
            v[:] = ifid.variables['g_c'][:,:-shave_iters]

            for attr_name in ifid.ncattrs():
                setattr(ofid, attr_name, getattr(ifid, attr_name))

        shutil.move(comm_file, '%s.bak'%comm_file)
        shutil.move(tmp_file, comm_file)

    def writeOptimStateFromEmis(self):
        """
        Sometimes we want to take emission_apri.nc4 or emission_apos.nc4 or just plain emission.nc4 and write it out to
        an optimized state file. This is useful if we want to, say, use VPP to aggregate prior emissions without doing
        an optimization.
        """
        optim_state_file = self.optim_state_file_name()
        if os.path.exists(optim_state_file):
            os.remove(optim_state_file)
        # Check which of emission_apri, emission_apos and emission files exist
        apri_file = os.path.join(self.output_dir, 'emission_apri.nc4')
        if not os.path.exists(apri_file):
            apri_file = os.path.join(self.output_dir, 'emission.nc4')
        apos_file = os.path.join(self.output_dir, 'emission_apos.nc4')
        read_apri = os.path.isfile(apri_file)
        read_apos = os.path.isfile(apos_file)

        if read_apri:
            apri_fid = my_Dataset(apri_file, 'r')
            ref_fid = apri_fid
        if read_apos:
            apos_fid = my_Dataset(apos_file, 'r')
            ref_fid = apos_fid

        if not (read_apri or read_apos):
            raise ValueError('At least one emission file must exist')

        ofid = my_Dataset(optim_state_file, 'w')
        ofid.start_time = self.tm5.StartTime.strftime("%Y-%m-%d %H:%M:%S")
        ofid.end_time = self.tm5.EndTime.strftime("%Y-%m-%d %H:%M:%S")
        ofid.createDimension('itime', 6)
        for region in self.tm5.region_names:
            reg_gid = ofid.createGroup(region)
            reg_gid.createDimension('latitude', len(ref_fid.groups[region].dimensions['latitude']))
            reg_gid.createDimension('longitude', len(ref_fid.groups[region].dimensions['longitude']))
            for tracer in self.species:
                tra_gid = reg_gid.createGroup(tracer)
                # What are the categories for this tracer?
                categories = list(ref_fid.groups[region].groups[tracer].groups.keys())
                for category in categories:
                    cat_gid = tra_gid.createGroup(category)
                    ref_gid = ref_fid.groups[region].groups[tracer].groups[category]

                    nt = len(ref_gid.dimensions['nt'])
                    cat_gid.createDimension('nt', nt)

                    var = cat_gid.createVariable('time_start', np.int16, ('nt', 'itime'))
                    var[:] = ref_gid.variables['time_start'][:]

                    var = cat_gid.createVariable('time_end', np.int16, ('nt', 'itime'))
                    var[:] = ref_gid.variables['time_end'][:]

                    try:
                        time_mid_ref = ref_gid.variables['time_mid'][:]
                        var = cat_gid.createVariable('time_mid', np.int16, ('nt', 'itime'))
                        var[:] = time_mid_ref
                    except KeyError:
                        sys.stderr.write("WARNING: time_mid does not exist for %s/%s/%s, skipping\n"%(region, tracer, category))

                    cat_gid.time_resolution = ref_gid.time_resolution
                    cat_gid.optimize = ref_gid.optimize

                    if read_apri:
                        var = cat_gid.createVariable('prior_emission', np.float64, ('nt', 'latitude', 'longitude'))
                        var[:] = apri_fid.groups[region].groups[tracer].groups[category].variables['emission'][:]
                        var.unit = 'Kg %s/grid cell/second'%(tracer)

                    if read_apos:
                        var = cat_gid.createVariable('poste_emission', np.float64, ('nt', 'latitude', 'longitude'))
                        var[:] = apos_fid.groups[region].groups[tracer].groups[category].variables['emission'][:]
                        var.unit = 'Kg %s/grid cell/second'%(tracer)

        ofid.close()

        if read_apri:
            apri_fid.close()
        if read_apos:
            apos_fid.close()

    def moveFiles(self, prefix, postfix):
        # Move {prefix}*.nc4 to {prefix}_{postfix}*.nc4
        if prefix == 'stations':
            split_period = self.rcf.get('output.point.split.period', default='a')
        elif prefix == 'tccon':
            split_period = self.rcf.get('output.satellite.split.period', default='a')
        else:
            sys.stderr.write('Split period not defined for output type %s\n'%prefix)
            raise

        if split_period == 'a':
            src_files = [os.path.join(self.output_dir, prefix, '%s.nc4'%prefix)]
            dst_files = [os.path.join(self.output_dir, prefix, '%s_%s.nc4'%(prefix, postfix))]
        elif split_period in ['y', 'm', 'd']:
            if split_period == 'd':
                file_patt = os.path.join(self.output_dir, prefix, '%s_????????.nc4'%prefix)
            elif split_period == 'm':
                file_patt = os.path.join(self.output_dir, prefix, '%s_??????.nc4'%prefix)
            elif split_period == 'y':
                file_patt = os.path.join(self.output_dir, prefix, '%s_????.nc4'%prefix)
            src_files = glob.glob(file_patt)
            dst_files = []
            for src_file in src_files:
                dir_name = os.path.dirname(src_file)
                base_name = os.path.basename(src_file)
                pre, post = base_name.split('_')
                base_name = '_'.join([pre, postfix, post])
                dst_file = os.path.join(dir_name, base_name)
                dst_files.append(dst_file)

        # debug: because sometimes the OS misbehaves and glob doesn't return any results
        if len(src_files) == 0:
            sys.stderr.write("WARNING :: No files to be moved for prefix %s and postfix %s\n"%(prefix, postfix))

        for src_file, dst_file in zip(src_files, dst_files):
            try:
                shutil.move(src_file, dst_file)
            except IOError:
                sys.stderr.write("Failed to move %s to %s\n"%(src_file, dst_file))

    def save(self):
        with Timer('saving optimizer object') as t_save:
            state_dir = os.path.join(self.output_dir, 'state')
            # if the 'state' folder does not exist, create it
            if not os.path.isdir(state_dir):
                os.makedirs(state_dir)

            file_name = os.path.join(state_dir, 'Optimizer.state')
            if os.path.exists(file_name):
                os.remove(file_name)

            with open(file_name, 'wb') as fid:
                # Do not dump the entire self.__dict__ at once, that creates problems loading when it's really large
                for k, v in self.__dict__.items():

                    # If v is an instance of the RunTM5 class, invoke its own save() method
                    if k == 'tm5':
                        v.save()

                    # If v is a numpy array, save it as an npy file
                    elif isinstance(v, np.ndarray):
                        fname = os.path.join(state_dir, 'optimizer_%s.npy'%k)
                        np.save(fname, v)

                    # save the rc keys in a separate file
                    elif isinstance(v, rc.RcFile):
                        state_file = os.path.join(state_dir, 'optimizer_%s.rc'%k)
                        v.WriteFile(state_file)

                    # Otherwise, pickle it and save it
                    else:
                        pickle.dump((k, v), fid, pickle.HIGHEST_PROTOCOL)

    def load(self, cleanup=True, **kwargs):
        with Timer('loading optimizer object') as t_load:
            state_dir = os.path.join(self.output_dir, 'state')

            file_name = os.path.join(state_dir, 'Optimizer.state')
            if not os.path.exists(file_name):
                msg = '%s not found'%file_name
                logging.error(msg)
                raise RuntimeError(msg)

            # Load the non-RunTM5 and non-ndarray things first
            try:
                with open(file_name, 'rb') as fid:
                    try:
                        while True:
                            k,v = pickle.load(fid)
                            setattr(self, k, v)
                    except EOFError:
                        pass
                # Delete the state file
                if cleanup:
                    os.remove(file_name)
            except:
                print('Error loading %s'%file_name, file=sys.stderr)
                raise

            # Load the npy files
            npy_files = glob.glob(os.path.join(state_dir, 'optimizer_*.npy'))
            for file_name in npy_files:
                base_name = os.path.basename(file_name)
                obj_name = os.path.splitext(base_name)[0].split('_', 1)[1]
                try:
                    setattr(self, obj_name, np.load(file_name))
                except:
                    print('Error loading %s'%file_name, file=sys.stderr)
                    raise
                # Delete the npy file
                if cleanup:
                    os.remove(file_name)

            # Load the rc files
            rc_files = glob.glob(os.path.join(state_dir, 'optimizer_*.rc'))
            for file_name in rc_files:
                base_name = os.path.basename(file_name)
                obj_name = os.path.splitext(base_name)[0].split('_', 1)[1]
                try:
                    setattr(self, obj_name, rc.RcFile(file_name))
                except:
                    print('Error loading %s'%file_name, file=sys.stderr)
                    raise
                # delete the rc file
                if cleanup:
                    os.remove(file_name)

            # Load the RunTM5 object
            self.tm5.load(cleanup=cleanup, **kwargs)

        if 'refresh_rc' in kwargs and kwargs['refresh_rc']:
            self.rcf = rc.RcFile(os.environ['pyshell.rc'])

class Optimizer(Optim_Utils):

    def __init__(self, tm5Obj, resume=False, cleanup=False, **kwargs):
        super(Optimizer, self).__init__()

        self.output_dir = tm5Obj.output_dir
        self.tm5 = tm5Obj

        if resume:
            self.load(cleanup=cleanup, **kwargs)
            logging.debug("Loading previously saved Optimizer data")
        else:
            self.rcf = tm5Obj.rcf
            self.species = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
            self.ntracer = len(self.species)
            if tm5Obj.Optim_dict['emission']:
                self.EmisFile = tm5Obj.emission_file_name
            else:
                self.EmisFile = None
            self.ParamFile = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename')) if tm5Obj.Optim_dict['parameters'] else None
            self.IniFile = 'NotDoneYet.txt' if tm5Obj.Optim_dict['iniconc'] else None
            self.max_iter = self.rcf.get('optimize.maximum.iterations', 'int', default=200)
            self.iter = 0
            self.grad_norm_reduc_factor = self.rcf.get('optimize.gradient.norm.reduction', 'float', default=1.0E12)
            self.initial_grad_norm_preco = None
            self.converged_eigvals = None
            self.converged_eigvecs = None
            self.postprocess_flag = self.rcf.get('optimize.postprocess', 'bool', default=False)
            self.monitor_flag = self.rcf.get('optimize.monitor.outputs', 'bool', default=False)
            if self.monitor_flag:
                outputs_to_monitor = self.rcf.get('optimize.monitor.output.list')
                outputs_to_monitor = outputs_to_monitor.split()
                # Which ones have adjoint inputs as well as outputs?
                self.outputs_to_monitor = []
                for key in outputs_to_monitor:
                    self.outputs_to_monitor.append('output.' + key)
                    if 'adjoint.input.'+key in self.rcf:
                        self.outputs_to_monitor.append('adjoint.input.'+key)
            self.store_steps = self.rcf.get('optimize.store.indiv.steps', 'bool', default=False)
            if self.store_steps:
                self.step_num = 0

    def StoreStep(self):
        # Store the point outputs and departures, satellite outputs and departures, the emission and the adjoint emission files
        # in a sub-folder of self.output_dir. This is for debugging. I want to know why my Radiocarbon inversion with 2010
        # coverage and old convection gives NaNs.
        dir_name = os.path.join(self.output_dir, 'record_iter_%03i'%self.step_num)
        if not os.path.isdir(dir_name):
            os.makedirs(dir_name)

        # Make a list of all files to be copied
        file_list = [os.path.join(self.output_dir, 'emission.nc4'), os.path.join(self.output_dir, 'adj_emissions.nc4')]

        point_outs = glob.glob(os.path.join(self.output_dir, 'point', 'point_output*.nc4'))
        point_deps = glob.glob(os.path.join(self.output_dir, 'point', 'point_departures*.nc4'))
        for file_name in point_outs + point_deps:
            if os.path.exists(file_name):
                file_list.append(file_name)

        sat_outs = glob.glob(os.path.join(self.output_dir, 'satellite', 'sat-track*.nc4'))
        for file_name in sat_outs:
            if os.path.exists(file_name):
                file_list.append(file_name)

        for file_name in file_list:
            shutil.copy(file_name, dir_name)

        self.step_num += 1

    def read_eigsys(self):
        # This dummy routine has to be here to provide compatibility with congrad
        pass

    def cleanUpOldOptim(self):
        # clean up junk from old optimizer runs
        dir_names = ['mass', 'point', 'satellite', 'save', 'state', 'stations', 'timing'] # keep restart and jb
        for dir_name in dir_names:
            if os.path.isdir(os.path.join(self.output_dir, dir_name)):
                shutil.rmtree(os.path.join(self.output_dir, dir_name))

        file_names = glob.glob(os.path.join(self.output_dir, '*'))
        for file_name in file_names:
            if os.path.isfile(file_name):
                os.remove(file_name)

    def SetupOptimizer(self, debug=False, restart=False, optimized_prior_state=False):
        # Clean up prior adjoint states
        #self.tm5.cleanUpOldAdjoint()
        self.cleanUpOldOptim()
        # Now we need to write the apri emissions
        if optimized_prior_state:
            state_file_name = self.optim_state_file_name()
            self.tm5.SetupEmissions(True, state_file_name)
        else:
            self.tm5.SetupEmissions() # This writes the prior flux, i.e., the flux corresponding to x_c=0

        if self.tm5.Optim_dict['parameters']:
            self.tm5.ReadPriorBiasParameters() # needed for making the precon object

        # Create the preconditioner
        self.tm5.makePrecon()
        # write the temporal correlation to a file
        self.tm5.writeTemporalCorrelation()

        iniconc_init = 'NotDoneYet.txt' if self.tm5.Optim_dict['iniconc'] else None
        param_init = self.rcf.get('parameter.apri.filename') if self.tm5.Optim_dict['parameters'] else None
        # Set up the prior x_c to be 0, and of the same shape as the prior emission
        self.tm5.ReadPriorState(iniconc_init,param_init)

        if self.optim_type in ['m1qn3','conGrad']:
            exec_name = self.rcf.get('optimize.' + self.optim_type + '.exec')
            comm_file = os.path.join(self.output_dir, os.path.basename(self.rcf.get('optimize.communication.file')))
            if os.path.exists(comm_file) and not restart:
                os.remove(comm_file)
            self.comm_file = comm_file
            self.OptimCommand = [exec_name, '--state-file', comm_file]

        self.Restart = restart
        if restart:
            sys.stderr.write("Restarting optimization, check state_trajectory.nc4\n")
        # If we're restarting, 'touch' all files in the date-specific output folder, to prevent their deletion by the time the optimization converges
        for fileName in glob.glob(os.path.join(self.output_dir, '*')):
            if os.path.isfile(fileName):
                os.utime(fileName, None)

    def EvalFunc_pre(self, state_vector):
        self.iter += 1
        self.first_run = self.true_iter == 0
        # The idea is to create a function that returns a (f, g) tuple where f is the functional value and g is the gradient
        # First, the state vector has to be converted to model space and stored in the input file
        self.tm5.state_preco = state_vector
        self.tm5.StoreToStateFile(self.EmisFile,self.IniFile,self.ParamFile)
        # If we're running forward for the first time and this is not a restart, turn on all outputs to generate apri mismatches
        # If we're running forward for the last time after convergence, turn on all outputs to generate apos mismatches
        # However, we need to store the original values in a dictionary, to restore after the first iteration
        if self.monitor_flag:
            self.original_outputs = {}
            if (self.first_run or self.converged):
                for key_to_set in self.outputs_to_monitor:
                    self.original_outputs[key_to_set] = self.rcf.get(key_to_set)
                    self.tm5.rcf.replace(key_to_set, 'T')
            # For the last run, we need to write out additional outputs
            if self.converged:
                additional_outputs = ['output.'+key for key in self.rcf.get('optimize.additional.poste.outputs', default='').split()]
                for key_to_set in additional_outputs:
                    self.original_outputs[key_to_set] = self.rcf.get(key_to_set)
                    self.tm5.rcf.replace(key_to_set, 'T')

    def EvalFunc_fwd(self):
        # Now run the model forward to generate the cost function
        self.tm5.RunForward()

    def EvalFunc_mid(self):
        if self.converged:
            # If this run was after convergence, save stations.nc4 to stations_apos.nc4, and tccon.nc4 to tccon_apos.nc4
            if self.tm5.rcf.get('output.station.timeseries', 'bool'):
                self.moveFiles('stations', 'apos')
            if self.tm5.rcf.get('output.tccon', 'bool'):
                self.moveFiles('tccon', 'apos')
        elif self.first_run:
            # For the first run, rename stations.nc4 to stations_apri.nc4, and tccon.nc4 to tccon_apri.nc4
            if self.tm5.rcf.get('output.station.timeseries', 'bool'):
                self.moveFiles('stations', 'apri')
            if self.tm5.rcf.get('output.tccon', 'bool'):
                self.moveFiles('tccon', 'apri')
        # Store the model representation errors from the first run
        if self.rcf.get('adjoint.input.satellite', 'bool') or self.rcf.get('adjoint.input.point', 'bool'):
            if self.first_run:
                self.tm5.StoreModelReprErrors()
            else:
                self.tm5.RestoreModelReprErrors()
        if self.tm5.rcf.get('adjoint.input.satellite','bool'):
            self.tm5.SatDepartures()
        if self.tm5.rcf.get('adjoint.input.point', 'bool'):
            self.tm5.PointDepartures()
        if (self.first_run or self.converged) and self.postprocess_flag:
            pst = Postprocess(self.tm5)
            if self.first_run:
                pst.summarizeOutputs('first')
                # store the apri emission
                shutil.copy(self.EmisFile, os.path.join(self.output_dir, 'emission_apri.nc4'))
            elif self.converged:
                pst.summarizeOutputs('last')
                # store the apos emission
                shutil.copy(self.EmisFile, os.path.join(self.output_dir, 'emission_apos.nc4'))
        # If we had earlier set some outputs to true during the first run to generate apri/apos mismatches, restore them to their proper values
        if (self.first_run or self.converged) and self.monitor_flag:
            for key, value in self.original_outputs.items():
                self.tm5.rcf.replace(key, value)

    def EvalFunc_adj(self):
        # Run the model backward to generate the gradient
        self.tm5.RunBackward()

    def EvalFunc_post(self):
        # Read in the cost function
        self.CalculateCosts()
        sys.stderr.write('Cost function calculated\n')
        # Read in the gradient
        self.tm5.CalculateGradient()
        sys.stderr.write('Gradient calculated\n')
        # return the cost function and its gradient
        self.cost_fn = self.J_tot
        self.gradient_preco = self.tm5.adjoint_state_preco
        # Store the step in a folder, if required
        if self.store_steps:
            self.StoreStep()
            sys.stderr.write('Step stored\n')

    def OptimFunc(self, state_vector):
        # OptimFunc should set the values for self.cost_fn and self.gradient_preco
        self.EvalFunc_pre(state_vector) # before running TM5 forward
        self.EvalFunc_fwd() # the TM5 forward run
        self.EvalFunc_mid() # stuff to do between TM5 forward and adjoint runs
        self.EvalFunc_adj() # the TM5 adjoint run
        self.EvalFunc_post() # after running TM5 adjoint

    def writeOnlyPrior(self):
        """
        Sometimes we need to aggregate the prior errors with different correlation lengths, times and magnitudes.
        It's not necessary to run a 4DVAR for that, but we do need to write out the prior emissions and errors
        for the VPP routines to read. Hence this routine writes out an optimized state file a la self.WriteOptimizedStateFile,
        but without any information about posterior emissions.
        """
        optim_output_file = self.optim_state_file_name()
        if os.path.exists(optim_output_file):
            os.remove(optim_output_file)
        # Fill self.tm5 with zoom region info
        self.tm5.determine_children_etc()
        emission_model_prior, iniconc_model_prior, param_model_prior = self.tm5.preco.state2struct(self.tm5.state_prior_model)
        apri_std_emis, apri_std_iniconc, apri_std_param = self.tm5.preco.state2struct(self.tm5.preco.G_state, replace_field=self.tm5.preco.emis_dapri)
        with my_Dataset(optim_output_file, 'w') as outFid:
            outFid.start_time = self.tm5.StartTime.strftime("%Y-%m-%d %H:%M:%S")
            outFid.end_time = self.tm5.EndTime.strftime("%Y-%m-%d %H:%M:%S")
            outFid.createDimension('itime', 6)
            for reg_num, region in enumerate(self.tm5.region_names):
                reg_gid = outFid.createGroup(region)
                reg_gid.createDimension('latitude', self.tm5.region_jm[reg_num])
                reg_gid.createDimension('longitude', self.tm5.region_im[reg_num])
                for tracer in self.species:
                    tra_gid = reg_gid.createGroup(tracer)
                    for category in self.tm5.Emission[region][tracer]['categories']:
                        cat_gid = tra_gid.createGroup(category)
                        cat_data = self.tm5.Emission[region][tracer][category]
                        # We need to write the timing information from cat_data['time_interval']
                        n_time = len(cat_data['time_interval']['time_mid'])
                        cat_gid.createDimension('nt', n_time)
                        var = cat_gid.createVariable('time_start', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in cat_data['time_interval']['time_start']], np.int16)
                        var = cat_gid.createVariable('time_end', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in cat_data['time_interval']['time_end']], np.int16)
                        cat_gid.time_resolution = cat_data['time_resolution'].strip()
                        var = cat_gid.createVariable('prior_emission', emission_model_prior[region][tracer][category]['emission_data'].dtype, ('nt', 'latitude', 'longitude'))
                        var[:] = emission_model_prior[region][tracer][category]['emission_data']
                        var = cat_gid.createVariable('prior_emission_std', apri_std_emis[region][tracer][category]['emission_data'].dtype, ('nt', 'latitude', 'longitude'))
                        var[:] = apri_std_emis[region][tracer][category]['emission_data']

    def WriteOptimizedStateFile(self, optim_output_file):
        if os.path.exists(optim_output_file):
            os.remove(optim_output_file)
        # Fill self.tm5 with zoom region info
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: determining children... ') ; sys.stdout.flush()
        self.tm5.determine_children_etc()
        sys.stdout.write('done!\n') ; sys.stdout.flush()
        # Let's decide on what to write out in the output file:
        # The optimized state vector in the preco space, optimized emissions in the model space
        # The gradient in the preco space, whether iterations have converged or not
        # Number of iterations, the final value of the cost function
        # Convert the state vector to an emission structure
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: converting final state vector to model space... ') ; sys.stdout.flush()
        # At this point, self.state_vec_model is identical to self.tm5.state_model at the last iteration
        emission_model, iniconc_model, param_model = self.tm5.preco.state2struct(self.state_vec_model)

        # At this point, emission_model is identical to emissions in RunTM5_base/StoreToStateFile
        sys.stdout.write('done!\n') ; sys.stdout.flush()
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: converting initial state vector to model space... ') ; sys.stdout.flush()
        emission_model_prior, iniconc_model_prior, param_model_prior = self.tm5.preco.state2struct(self.tm5.state_prior_model)
        sys.stdout.write('done!\n') ; sys.stdout.flush()

        outFid = my_Dataset(optim_output_file, 'w')
        outFid.J_bg = self.J_bg
        outFid.J_obs = self.J_obs
        outFid.J_tot = self.J_tot
        outFid.start_time = self.tm5.StartTime.strftime("%Y-%m-%d %H:%M:%S")
        outFid.end_time = self.tm5.EndTime.strftime("%Y-%m-%d %H:%M:%S")
        if self.tm5.Optim_dict['emission']:
            outFid.createDimension('itime', 6)
            for reg_num, region in enumerate(self.tm5.region_names):
                reg_gid = outFid.createGroup(region)
                reg_gid.createDimension('latitude', self.tm5.region_jm[reg_num])
                reg_gid.createDimension('longitude', self.tm5.region_im[reg_num])
                for tracer in self.species:
                    t_gid = reg_gid.createGroup(tracer)
                    for category in self.tm5.Emission[region][tracer]['categories']:

                        cat_gid = t_gid.createGroup(category)
                        cat_data = self.tm5.Emission[region][tracer][category]
                        # We need to write the timing information from cat_data['time_interval']
                        n_time = len(cat_data['time_interval']['time_mid'])
                        cat_gid.createDimension('nt', n_time)

                        var = cat_gid.createVariable('time_start', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in cat_data['time_interval']['time_start']], np.int16)
                        var = cat_gid.createVariable('time_end', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in cat_data['time_interval']['time_end']], np.int16)
                        cat_gid.time_resolution = cat_data['time_resolution'].strip()

                        # Now write the prior and posterior emissions. The code below has to be a duplicate of
                        # RunTM5_base:StoreToStateFile, but I can't put the common part in a single subroutine
                        # because the file structure is different. If a category is not being optimized, then we
                        # do not need to perform this gymnastics with transformations, so we can just add that
                        # to the optim_type=1 category.
                        if not self.tm5.Emission[region][tracer][category]['optimize']:
                            optim_type = 1
                        else:
                            optim_type = self.tm5.preco.optim_type[tracer][category]

                        apos_var = cat_gid.createVariable('poste_emission', emission_model[region][tracer][category]['emission_data'].dtype, ('nt', 'latitude', 'longitude'))
                        apri_var = cat_gid.createVariable('prior_emission', emission_model_prior[region][tracer][category]['emission_data'].dtype, ('nt', 'latitude', 'longitude'))

                        if optim_type == 1:
                            apos_var[:] = emission_model[region][tracer][category]['emission_data']
                            apri_var[:] = emission_model_prior[region][tracer][category]['emission_data']

                        elif optim_type == 2: # SB's transformation
                            apos_var[:] = emission_model[region][tracer][category]['emission_data']
                            apri_var[:] = emission_model_prior[region][tracer][category]['emission_data']

                        elif optim_type == 3: # MK's transformation
                            emisx = emission_model[region][tracer][category]['emission_data']
                            positive_part = np.where(emisx >= 0.0, emisx, 0.0)
                            negative_part = np.where(emisx < 0.0, emisx, 0.0)
                            emisx = self.tm5.Prior_Emission[region][tracer][category]['emission_data'] * \
                                np.where(emisx < 0.0, np.exp(negative_part), 1.0+positive_part)
                            del positive_part, negative_part
                            apos_var[:] = emisx

                            emisx = emission_model_prior[region][tracer][category]['emission_data']
                            positive_part = np.where(emisx >= 0.0, emisx, 0.0)
                            negative_part = np.where(emisx < 0.0, emisx, 0.0)
                            emisx = self.tm5.Prior_Emission[region][tracer][category]['emission_data'] * \
                                np.where(emisx < 0.0, np.exp(negative_part), 1.0+positive_part)
                            del positive_part, negative_part
                            apri_var[:] = emisx

        if self.tm5.Optim_dict['parameters']:
            outGid = outFid.createGroup('bias_parameter')
            for key in ['global'] + self.species:
                N = param_model[key]['n_param']
                if N > 0:
                    outgid_tr = outGid.createGroup(key)
                    outgid_tr.createDimension('parameters', N)
                    v = outgid_tr.createVariable('poste_param', np.float64, ('parameters',))
                    v[:] = param_model[key]['values']
                    v = outgid_tr.createVariable('prior_param', np.float64, ('parameters',))
                    v[:] = param_model_prior[key]['values']

                    if self.converged_eigvals is not None:
                        v = outgid_tr.createVariable('poste_param_std', np.float64, ('parameters',))
                        v[:] = apos_std_param[key]['values']
                        v = outgid_tr.createVariable('prior_param_std', np.float64, ('parameters',))
                        v[:] = apri_std_param[key]['values']
                        v = outgid_tr.createVariable('eigenvectors', np.float64, ('eigenvalues', 'parameters'))
                        for j in range(len(self.converged_eigvals)):
                            v[j] = param_eigenvec_list[j][key]['values']

        outFid.func_calls = np.int32(self.true_iter)
        outFid.converged = np.int32(self.converged)
        outFid.close()
        del emission_model, emission_model_prior, iniconc_model, iniconc_model_prior, param_model, param_model_prior

    def repairOptimizedState(self):
        """
        It sometimes happens that the damn routine WriteOptimizedStateFile crashes, resulting in a corrupt optimized_state.nc4. In that case,
        we can at least fix the prior and posterior emissions by copying over the appropriate fields from emission_apri.nc4
        and emission_apos.nc4, although to fix the prior and posterior errors the inversion will have to be restarted.
        """
        emis_apos_file = os.path.join(self.output_dir, 'emission_apos.nc4')
        emis_apri_file = os.path.join(self.output_dir, 'emission_apri.nc4')
        optim_output_file = self.optim_state_file_name()
        fid_apri = my_Dataset(emis_apri_file,'r')
        fid_apos = my_Dataset(emis_apos_file,'r')
        fid_optim = my_Dataset(optim_output_file, 'a')
        for region_name, region_data in fid_apri.groups.items():
            for tracer, tracer_data in region_data.groups.items():
                for cat_name in tracer_data.groups.keys():
                    fid_optim.groups[region_name].groups[tracer].groups[cat_name].variables['prior_emission'][:] = \
                        fid_apri.groups[region_name].groups[tracer].groups[cat_name].variables['emission'][:]
                    fid_optim.groups[region_name].groups[tracer].groups[cat_name].variables['poste_emission'][:] = \
                        fid_apos.groups[region_name].groups[tracer].groups[cat_name].variables['emission'][:]
        fid_optim.close()
        fid_apos.close()
        fid_apri.close()

    def CalculateCosts(self):
        self.J_tot = self.tm5.CalculateCosts()
        self.J_bg = self.tm5.J_bg
        self.J_obs = self.tm5.J_obs

    def CleanTemporaryFiles(self):
        npy_files = glob.glob(os.path.join(self.output_dir, 'state', '*.npy'))
        h5_files = glob.glob(os.path.join(self.output_dir, 'state', '*.h5'))
        state_files = glob.glob(os.path.join(self.output_dir, 'state', '*.state'))
        all_files = npy_files + h5_files + state_files
        for file_name in all_files:
            os.remove(file_name)
            print('Removed %s'%file_name)

    def save_convergence(self):
        # Save the convergence status to a file in the output dir
        converged_rc = os.path.join(self.output_dir, 'convergence.state')
        with open(converged_rc, 'a'):
            os.utime(converged_rc, None)
        conv_rc = rc.RcFile(converged_rc)
        conv_rc.replace_add('converged', self.converged)
        conv_rc.replace_add('finished', self.finished)
        conv_rc.WriteFile(converged_rc)

    def load_convergence(self):
        # Load the convergence status from a previously saved file
        converged_rc = os.path.join(self.output_dir, 'convergence.state')
        with open(converged_rc, 'a'):
            os.utime(converged_rc, None)
        conv_rc = rc.RcFile(converged_rc)
        self.converged = conv_rc.get('converged', 'bool', default=False)
        self.finished = conv_rc.get('finished', 'bool', default=False)

class conGrad(Optimizer):

    def __init__(self, tm5Obj, resume=False, cleanup=False, **kwargs):
        super(conGrad, self).__init__(tm5Obj, resume=resume, cleanup=cleanup, **kwargs)

        if not resume:
            self.optim_type = 'conGrad'
            self.true_iter = 0
            self.fixed_iterations = self.rcf.get('optimize.fixed.iterations', 'int', default=1000)

    def Var4Dsetup_fwd(self):
        # first forward run during Var4Dsetup
        self.state_vec = self.tm5.state_preco
        self.EvalFunc_pre(self.state_vec)
        self.EvalFunc_fwd()

    def Var4Dsetup_adj(self):
        # first adjoint run during Var4Dsetup
        self.EvalFunc_adj()
        self.EvalFunc_post()
        with my_Dataset(self.comm_file, 'w') as fid:
            fid.createDimension('n_state', len(self.state_vec))
            fid.createDimension('dim_x', 0)
            fid.createDimension('dim_g', 0)
            fid.iter_max = self.max_iter
            fid.iter_convergence = self.fixed_iterations
            fid.preduc = 1./self.grad_norm_reduc_factor
            fid.congrad_finished = 0
            fid.J_tot = self.cost_fn
            var = fid.createVariable('x_c', self.state_vec.dtype, ('n_state', 'dim_x'))
            var[:,0] = self.state_vec
            var = fid.createVariable('g_c', self.state_vec.dtype, ('n_state', 'dim_g'))
            var[:,0] = self.gradient_preco
        self.initial_grad_norm_preco = np.linalg.norm(self.gradient_preco)

    def Var4Dsetup(self):
        self.converged = False
        self.finished = False
        if self.Restart:
            fid = my_Dataset(self.comm_file, 'r')
            congrad_finished = fid.congrad_finished
            fid.close()
            self.restoreFile(congrad_finished)
        else:
            # Should run self.OptimFunc(self.tm5.state_preco), but split it up into fwd and adj runs
            self.Var4Dsetup_fwd()
            self.Var4Dsetup_adj()

    def Var4Ddone(self):
        optim_output_file = self.optim_state_file_name()
        self.converged = int(self.converged)
        if self.converged == 1:
            # convert the optimized state to model space
            self.state_vec_model = self.tm5.preco.xc_to_x(self.state_vec, self.tm5.state_prior_model)
            print('Calling WriteOptimizedStateFile with %s'%optim_output_file)
            self.WriteOptimizedStateFile(optim_output_file, True)
            self.CleanTemporaryFiles()
            sys.stderr.write("VAR4D :: Optimization finished successfully\n")
        else:
            if self.finished:
                sys.stderr.write("VAR4D :: Optimization failed because max_iter was reached\n")
            else:
                sys.stderr.write("VAR4D :: Optimization failed for unknown reason, please investigate\n")
        sys.stderr.flush()

    def Var4Dstep_check(self):
        # decide where we are in the otimization process, and what to do
        # when the optimizer is called, there should be n gradients and n state vectors in the file
        self.checkStateFile(self.comm_file)
        sbp.check_call(self.OptimCommand)
        # After calling the optimizer, the number of state vectors in the file should have increased by 1,
        # whereas the number of gradients should not have changed. Check that.
        with my_Dataset(self.comm_file, 'r') as fid:
            len_x = len(fid.dimensions['dim_x'])
            len_g = len(fid.dimensions['dim_g'])

            if len_x != self.state_file_dims['x'] + 1:
                raise RuntimeError('The number of state vectors should have increased from %i to %i, instead it is %i'\
                    %(self.state_file_dims['x'], self.state_file_dims['x']+1, len_x))

            if len_g != self.state_file_dims['g']:
                raise RuntimeError('The number of gradients should have remained unchanged at %i, instead it is %i'\
                    %(self.state_file_dims['g'], len_g))

            self.state_file_dims['x'] = len_x
            self.state_file_dims['g'] = len_g

            # after the call to the optimizer, there are n gradients and n+1 state vectors in the file
            # the (n+1)th state vector is where the optimizer is asking for the gradient now
            self.true_iter = len_x - 1
            self.congrad_finished = fid.congrad_finished
        self.optim_finished = self.congrad_finished

    def check_last_run(self):
        # Has the last run been done? Set self.last_run_done accordingly.
        with my_Dataset(self.comm_file, 'r') as fid:
            len_x = len(fid.dimensions['dim_x'])
            len_g = len(fid.dimensions['dim_g'])
            n_eigen = len(fid.dimensions['n_eigen']) if 'n_eigen' in fid.dimensions else 0
            self.last_run_done = (len_x == len_g) and (len_x == n_eigen + 2)

    def read_xc(self):
        with my_Dataset(self.comm_file, 'r') as fid:
            len_x = len(fid.dimensions['dim_x'])
            self.state_vec = fid.variables['x_c'][:,len_x-1]
        # Has the last run also been done?
        self.check_last_run()
            # len_g = len(fid.dimensions['dim_g'])
            # n_eigen = len(fid.dimensions['n_eigen']) if 'n_eigen' in fid.dimensions else 0
            # self.last_run_done = (len_x == len_g) and (len_x == n_eigen + 2)

    def write_gc(self):
        with my_Dataset(self.comm_file, 'a') as fid:
            len_g = len(fid.dimensions['dim_g'])
            fid.variables['g_c'][:,len_g] = self.gradient_preco
            fid.J_tot = self.cost_fn

    def read_eigsys(self):
        with my_Dataset(self.comm_file, 'r') as fid:
            self.converged_eigvals = fid.variables['eigenvalues'][:]
            self.converged_eigvecs = fid.variables['eigenvectors'][:]

    def Var4Dstep(self):
        self.Var4Dstep_check()
        if self.congrad_finished == 0: # not yet converged and max_iter not reached
            self.read_xc()
            self.OptimFunc(self.state_vec)
            self.write_gc()
        elif self.congrad_finished == 1: # not converged but max_iter reached
            self.finished = True
        elif self.congrad_finished == 2: # converged, do the last run, then read the eigenvectors and eigenvalues
            self.converged = True
            self.finished = True
            self.read_xc()
            if not self.last_run_done:
                sys.stderr.write("Optimization complete, running forward and adjoint with final state vector\n")
                self.OptimFunc(self.state_vec)
                self.write_gc()
            else:
                print('Last run need not be done, simply reading the current state vector for finishing up')
            self.read_eigsys()

    def Var4D(self):
        self.Var4Dsetup()
        while (not self.converged) and (not self.finished):
            self.Var4Dstep()
        self.Var4Ddone()

    def WriteOptimizedStateFile(self, optim_output_file, use_eigen_file=False):
        if os.path.exists(optim_output_file):
            os.remove(optim_output_file)
        # Fill self.tm5 with zoom region info
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: determining children... ') ; sys.stdout.flush()
        self.tm5.determine_children_etc()
        sys.stdout.write('done!\n') ; sys.stdout.flush()
        # Let's decide on what to write out in the output file:
        # The optimized state vector in the preco space, optimized emissions in the model space
        # The gradient in the preco space, whether iterations have converged or not
        # Number of iterations, the final value of the cost function
        # Convert the state vector to an emission structure
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: converting final state vector to model space... ') ; sys.stdout.flush()
        emission_model, iniconc_model, param_model = self.tm5.preco.state2struct(self.state_vec_model)
        sys.stdout.write('done!\n') ; sys.stdout.flush()
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: converting initial state vector to model space... ') ; sys.stdout.flush()
        emission_model_prior, iniconc_model_prior, param_model_prior = self.tm5.preco.state2struct(self.tm5.state_prior_model)
        sys.stdout.write('done!\n') ; sys.stdout.flush()
        # If using conjugate gradients, estimate the posterior covariance matrix
        if self.converged_eigvals is not None:
            # create an emission structure filled with zeros
            sys.stdout.write('Optimizer.WriteOptimizedStateFile :: creating null_emission... ') ; sys.stdout.flush()
            null_emission = dict.fromkeys(self.tm5.region_names)
            for region in self.tm5.region_names:
                null_emission[region] = dict.fromkeys(self.species)
                for tracer in self.species:
                    null_emission[region][tracer] = dict.fromkeys(self.tm5.Emission[region][tracer]['categories'])
                    for category in self.tm5.Emission[region][tracer]['categories']:
                        null_emission[region][tracer][category] = {'emission_data': np.zeros_like(self.tm5.Emission[region][tracer][category]['emission_data'])}
            LE = np.zeros_like(self.converged_eigvecs)
            sys.stdout.write('done!\n') ; sys.stdout.flush()
            eigenvec_dict = {}
            param_eigenvec_list = []
            for i in range(len(self.converged_eigvals)):
                # If use_eigen_file is true, for each eigenvector, check first whether the file eigenvector_modelspace_%03i.nc
                # exists or not. If it does, read the eigenvector in model space from that file. Else, calculate the
                # eigenvector in model space and store it in such a file.
                t1 = datetime.now()
                sys.stdout.write('Optimizer.WriteOptimizedStateFile :: converting eigenvector %3i to model space... '%(i+1)) ; sys.stdout.flush()
                if use_eigen_file:
                    file_name = os.path.join(self.output_dir, 'eigenvector_modelspace_%03i.nc'%(i+1))
                    if os.path.exists(file_name):
                        # read the eigenvector from the file
                        with my_Dataset(file_name, 'r') as fid:
                            LE[:,i] = fid.variables['eigenvector'][:]
                    else:
                        LE[:,i] = self.tm5.preco.xc_to_x(self.converged_eigvecs[:,i], np.zeros_like(self.tm5.state_prior_model))
                        # store the eigenvector to the file
                        with my_Dataset(file_name, 'w') as fid:
                            fid.createDimension('n_state', LE.shape[0])
                            v = fid.createVariable('eigenvector', LE.dtype, ('n_state',))
                            v[:] = LE[:,i]
                else:
                    LE[:,i] = self.tm5.preco.xc_to_x(self.converged_eigvecs[:,i], np.zeros_like(self.tm5.state_prior_model))
                eigenvec_dict[i], junk_iniconc, param = self.tm5.preco.state2struct(LE[:,i], replace_field=null_emission)
                param_eigenvec_list.append(param)
                t2 = datetime.now()
                sys.stdout.write('done in %s\n'%str(t2-t1)) ; sys.stdout.flush()
                # eigenvec_dict[i] is now a dictionary with the same structure as emission_model and emission_model_prior

            Mat2 = 1.0/self.converged_eigvals - 1.0
            sys.stdout.write('Optimizer.WriteOptimizedStateFile :: calculating apos errors... ') ; sys.stdout.flush()
            apos_std_emis, apos_std_iniconc, apos_std_param = self.tm5.preco.state2struct(np.nan_to_num(np.sqrt(self.tm5.preco.G_state**2 + np.inner(LE**2, Mat2))), replace_field=self.tm5.preco.emis_dapri)
            sys.stdout.write('done!\n') ; sys.stdout.flush()
            sys.stdout.write('Optimizer.WriteOptimizedStateFile :: calculating apri errors... ') ; sys.stdout.flush()
            apri_std_emis, apri_std_iniconc, apri_std_param = self.tm5.preco.state2struct(self.tm5.preco.G_state, replace_field=self.tm5.preco.emis_dapri)
            sys.stdout.write('done!\n') ; sys.stdout.flush()
            # apos_std_emis and apri_std_emis now have the same structure as emission_model
            del LE, Mat2, null_emission

            # Delete the temporary eigenvector files
            if use_eigen_file:
                for i in range(len(self.converged_eigvals)):
                    file_name = os.path.join(self.output_dir, 'eigenvector_modelspace_%03i.nc'%(i+1))
                    if os.path.exists(file_name):
                        os.remove(file_name)

        outFid = my_Dataset(optim_output_file, 'w')
        outFid.J_bg = self.J_bg
        outFid.J_obs = self.J_obs
        outFid.J_tot = self.J_tot
        outFid.start_time = self.tm5.StartTime.strftime("%Y-%m-%d %H:%M:%S")
        outFid.end_time = self.tm5.EndTime.strftime("%Y-%m-%d %H:%M:%S")
        if self.tm5.Optim_dict['emission']:
            outFid.createDimension('itime', 6)
            if self.converged_eigvals is not None:
                outFid.createDimension('eigenvalues', len(self.converged_eigvals))
                var = outFid.createVariable('eigenvalues', self.converged_eigvals.dtype, ('eigenvalues',))
                var[:] = self.converged_eigvals
            for reg_num, region in enumerate(self.tm5.region_names):
                reg_gid = outFid.createGroup(region)
                reg_gid.createDimension('latitude', self.tm5.region_jm[reg_num])
                reg_gid.createDimension('longitude', self.tm5.region_im[reg_num])
                for tracer in self.species:
                    t_gid = reg_gid.createGroup(tracer)
                    for category in self.tm5.Emission[region][tracer]['categories']:
                        cat_gid = t_gid.createGroup(category)
                        cat_data = self.tm5.Emission[region][tracer][category]
                        # We need to write the timing information from cat_data['time_interval']
                        n_time = len(cat_data['time_interval']['time_mid'])
                        cat_gid.createDimension('nt', n_time)
                        var = cat_gid.createVariable('time_start', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in cat_data['time_interval']['time_start']], np.int16)
                        var = cat_gid.createVariable('time_end', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in cat_data['time_interval']['time_end']], np.int16)
                        cat_gid.time_resolution = cat_data['time_resolution'].strip()
                        # Now write the prior and posterior emissions, their errors, and the Lanczos eigenvectors
                        var = cat_gid.createVariable('poste_emission', np.float64, ('nt', 'latitude', 'longitude'))
                        var[:] = emission_model[region][tracer][category]['emission_data']
                        var = cat_gid.createVariable('prior_emission', np.float64, ('nt', 'latitude', 'longitude'))
                        var[:] = emission_model_prior[region][tracer][category]['emission_data']
                        if self.converged_eigvals is not None:
                            print("Writing eigenvectors and eigenvalues for region %s tracer %s category %s"%(region,tracer,category))
                            var = cat_gid.createVariable('poste_emission_std', np.float64, ('nt', 'latitude', 'longitude'))
                            var[:] = apos_std_emis[region][tracer][category]['emission_data']
                            var = cat_gid.createVariable('prior_emission_std', np.float64, ('nt', 'latitude', 'longitude'))
                            var[:] = apri_std_emis[region][tracer][category]['emission_data']
                            var = cat_gid.createVariable('eigenvectors', np.float64, ('eigenvalues', 'nt', 'latitude', 'longitude'))
                            for j in range(len(self.converged_eigvals)):
                                var[j] = eigenvec_dict[j][region][tracer][category]['emission_data']

        if self.tm5.Optim_dict['parameters']:
            outGid = outFid.createGroup('bias_parameter')
            for key in ['global'] + self.species:
                N = param_model[key]['n_param']
                if N > 0:
                    outgid_tr = outGid.createGroup(key)
                    outgid_tr.createDimension('parameters', N)
                    v = outgid_tr.createVariable('poste_param', np.float64, ('parameters',))
                    v[:] = param_model[key]['values']
                    v = outgid_tr.createVariable('prior_param', np.float64, ('parameters',))
                    v[:] = param_model_prior[key]['values']

                    if self.converged_eigvals is not None:
                        v = outgid_tr.createVariable('poste_param_std', np.float64, ('parameters',))
                        v[:] = apos_std_param[key]['values']
                        v = outgid_tr.createVariable('prior_param_std', np.float64, ('parameters',))
                        v[:] = apri_std_param[key]['values']
                        v = outgid_tr.createVariable('eigenvectors', np.float64, ('eigenvalues', 'parameters'))
                        for j in range(len(self.converged_eigvals)):
                            v[j] = param_eigenvec_list[j][key]['values']

        outFid.func_calls = np.int32(self.true_iter)
        outFid.converged = np.int32(self.converged)
        outFid.close()
        del emission_model, emission_model_prior, iniconc_model, iniconc_model_prior, param_model, param_model_prior
        if self.converged_eigvals is not None:
            del apos_std_emis, apri_std_emis, apos_std_iniconc, apri_std_iniconc, apos_std_param, apri_std_param, eigenvec_dict, param_eigenvec_list

    def checkStateFile(self, fileName):
        # The communication file, for example state_trajectory.nc4, should contain the same number of
        # gradients as state vectors when it is fed to the optimizer. Here we check if that is the
        # case or not. If that is not the case, we shave off some iterations, and issue a warning
        # message to the standard error.
        with my_Dataset(fileName, 'r') as fid:
            len_x = len(fid.dimensions['dim_x'])
            len_g = len(fid.dimensions['dim_g'])
        self.state_file_dims = {'x': len_x, 'g': len_g}

        if min(len_x, len_g) < 2 and self.Restart:
            sys.stderr.write("The state trajectory file %s seems to have at least one vector with no or very little data!\n"%fileName)
            sys.stderr.write("This is normal for a new run, but not for a restart\n")
            raise RuntimeError

        if len_x != len_g:
            min_len = min(len_x, len_g)
            sys.stderr.write("The state trajectory file %s did not have the same dimension for the state vector and the gradient\n"%fileName)
            sys.stderr.write("There were %i state vectors and %i gradients\n"%(len_x,len_g))
            sys.stderr.write("The file has been truncated to %i state vectors and gradients\n"%min_len)
            self.shaveOffIterations(min_len, min_len)
            self.state_file_dims = {'x': min_len, 'g': min_len}

    def restoreFile(self, mode):
        print("restoreFile called with mode %i"%mode)
        # mode=0 for interrupted run, mode=1 for finished but non-converged run, mode=2 for restart with stricter convergence criterion
        if mode == 0:
            # the run was interrupted
            # if the run was interrupted while running TM5, there will be one more state vector than gradient
            # we need to knock out that last state vector
            randString = ''.join(choice(string.ascii_letters + string.digits) for x in range(10))
            randFile = os.path.join(os.path.dirname(self.comm_file), randString+'.nc4')
            inFid = my_Dataset(self.comm_file, 'r')
            outFid = my_Dataset(randFile, 'w')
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
            print("Both x_c and g_c reduced to %i vectors"%dim_g)
            shutil.move(randFile, self.comm_file)
        elif mode == 1:
            # max_iter was reached
            # we keep all the states and gradients (there are n each), but modify the necessary file attributes
            fid = my_Dataset(self.comm_file, 'a')
            fid.iter_max = self.max_iter
            fid.preduc = 1./self.grad_norm_reduc_factor
            fid.congrad_finished = np.int32(0)
            fid.close()
        elif mode == 2:
            # previous run converged
            # so now we either want to run with a stricter convergence
            # or we've stupidly deleted the optimized state file and want to regenerate it
            randString = ''.join(choice(string.ascii_letters + string.digits) for x in range(10))
            randFile = os.path.join(os.path.dirname(self.comm_file), randString+'.nc4')
            inFid = my_Dataset(self.comm_file, 'r')
            outFid = my_Dataset(randFile, 'w')
            # copy the attributes
            outFid.preduc = 1./self.grad_norm_reduc_factor
            outFid.iter_max = self.max_iter
            outFid.iter_convergence = self.fixed_iterations
            outFid.congrad_finished = np.int32(0)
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
            v = outFid.createVariable('x_c', inFid.variables['x_c'].dtype, ('n_state','dim_x'))
            v[:] = inFid.variables['x_c'][:,:dim_g]
            v = outFid.createVariable('g_c', inFid.variables['g_c'].dtype, ('n_state','dim_g'))
            v[:] = inFid.variables['g_c'][:,:dim_g]
            outFid.close()
            inFid.close()
            shutil.move(randFile, self.comm_file)

    def shaveOffIterations(self, num_iters_x, num_iters_g=None):
        """
        Sometimes a 4DVAR run has gone awry, and we need to shave off a few iterations from the state trajectory.
        In that case, supply the number of iterations to keep for the state vector, and number of iterations to keep for the gradient.
        Remember that to restart, we need one more x_c than g_c.
        """
        if num_iters_g == None:
            num_iters_g = num_iters_x - 1
        comm_file = os.path.join(self.output_dir, os.path.basename(self.rcf.get('optimize.communication.file')))
        randString = ''.join(choice(string.ascii_letters + string.digits) for x in range(10))
        randFile = os.path.join(self.output_dir, randString+'.nc4')
        inFid = my_Dataset(comm_file,'r')
        outFid = my_Dataset(randFile, 'w')
        # copy the attributes
        outFid.congrad_finished = np.int32(0)
        outFid.iter_max = inFid.iter_max
        outFid.iter_convergence = inFid.iter_convergence
        outFid.preduc = inFid.preduc
        outFid.J_tot = inFid.J_tot
        # copy the dimensions
        outFid.createDimension('n_state', len(inFid.dimensions['n_state']))
        outFid.createDimension('dim_x', 0)
        outFid.createDimension('dim_g', 0)
        # copy the variables
        v = outFid.createVariable('x_c', inFid.variables['x_c'].dtype, ('n_state','dim_x'))
        v[:] = inFid.variables['x_c'][:,:num_iters_x]
        v = outFid.createVariable('g_c', inFid.variables['g_c'].dtype, ('n_state','dim_g'))
        v[:] = inFid.variables['g_c'][:,:num_iters_g]
        outFid.close()
        inFid.close()
        shutil.move(randFile, comm_file)

class conGrad_MC(conGrad):
    """
    This is a class to implement Frédéric Chevallier's approach to calculating posterior uncertainties.
    We start 4DVAR simulations with a bunch of different priors, all consistent with the prior flux
    PDF. Then we run a 4DVAR on each of them, and once they converge, we calculate the posterior PDF
    from the spread of the solutions. However, the prior PDF is always under-sampled due to the finite
    ensemble size. So what we do is calculate the uncertainty reduction as (posterior spread)/(prior spread),
    then multiply that by the prior uncertainty to get the posterior uncertainty.

    The way our jobs are set up, the optimizer doens't even have to know that it's a member of an ensemble.
    All we need is to initialize the optimizer away from the prior flux, in accordance with the prior PDF.
    """
    def Var4Dsetup_fwd(self):
        # first forward run during Var4Dsetup, to be done with a perturbed state vector
        perturb_flux_prior = self.rcf.get('mc.flux.perturb', 'bool', default=True)
        if perturb_flux_prior:
            self.state_vec = np.random.standard_normal(self.tm5.state_preco.shape)
        else:
            self.state_vec = np.zeros(self.tm5.state_preco.shape, np.float64)
        # Store this prior state vector
        self.tm5.state_prior_preco = np.zeros_like(self.state_vec)
        self.tm5.state_prior_preco[:] = self.state_vec

        self.EvalFunc_pre(self.state_vec)
        self.EvalFunc_fwd()

    def EvalFunc_mid(self):
        """
        This is identical to EvalFunc_mid of the class Optimizer, except that there is a facility to perturb
        the measurements according to their error statistics. This is achieved by creating the perturbations
        right after StoreModelReprErrors executed during the first iteration, and then during subsequent iterations
        right after RestoreModelReprErrors. The Optimizer class (or, in this case, conGrad_MC) should know nothing
        of the perturbations. The creation of the perturbations should be handled by RunTM5, and their application
        should be done by the point and satellite classes.
        """
        if self.converged:
            # If this run was after convergence, save stations.nc4 to stations_apos.nc4, and tccon.nc4 to tccon_apos.nc4
            if self.tm5.rcf.get('output.station.timeseries', 'bool'):
                self.moveFiles('stations', 'apos')
            if self.tm5.rcf.get('output.tccon', 'bool'):
                self.moveFiles('tccon', 'apos')
        elif self.first_run:
            # For the first run, rename stations.nc4 to stations_apri.nc4, and tccon.nc4 to tccon_apri.nc4
            if self.tm5.rcf.get('output.station.timeseries', 'bool'):
                self.moveFiles('stations', 'apri')
            if self.tm5.rcf.get('output.tccon', 'bool'):
                self.moveFiles('tccon', 'apri')

        # Store the model representation errors from the first run
        if self.rcf.get('adjoint.input.satellite', 'bool') or self.rcf.get('adjoint.input.point', 'bool'):
            if self.first_run:
                self.tm5.StoreModelReprErrors()
                # Begin modification for conGrad_MC
                self.tm5.CreateMeasurementPerturbations()
                # End modification for conGrad_MC
            else:
                self.tm5.RestoreModelReprErrors()

        if self.tm5.rcf.get('adjoint.input.satellite','bool'):
            self.tm5.SatDepartures()
        if self.tm5.rcf.get('adjoint.input.point', 'bool'):
            self.tm5.PointDepartures()

        if (self.first_run or self.converged) and self.postprocess_flag:
            pst = Postprocess(self.tm5)
            if self.first_run:
                pst.summarizeOutputs('first')
                # store the apri emission
                shutil.copy(self.EmisFile, os.path.join(self.output_dir, 'emission_apri.nc4'))
            elif self.converged:
                pst.summarizeOutputs('last')
                # store the apos emission
                shutil.copy(self.EmisFile, os.path.join(self.output_dir, 'emission_apos.nc4'))

        # If we had earlier set some outputs to true during the first run to generate apri/apos mismatches, restore them to their proper values
        if (self.first_run or self.converged) and self.monitor_flag:
            for key, value in self.original_outputs.items():
                self.tm5.rcf.replace(key, value)

    def WriteOptimizedStateFile(self, optim_output_file, use_eigen_file=False):
        """
        The only difference between the WriteOptimizedStateFile method in the base class and this one is that emission_model_prior
        corresponds to the perturbed initial state vector, not x_c=0. Also, we don't really need to convert the eigenvectors
        to model space, because they will not be used anyway.
        """
        if os.path.exists(optim_output_file):
            os.remove(optim_output_file)
        # Fill self.tm5 with zoom region info
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: determining children... ') ; sys.stdout.flush()
        self.tm5.determine_children_etc()
        sys.stdout.write('done!\n') ; sys.stdout.flush()
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: converting final state vector to model space... ') ; sys.stdout.flush()
        emission_model, iniconc_model, param_model = self.tm5.preco.state2struct(self.state_vec_model)
        sys.stdout.write('done!\n') ; sys.stdout.flush()
        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: converting initial state vector to model space... ') ; sys.stdout.flush()
        # Begin modification for conGrad_MC
        with my_Dataset(self.comm_file, 'r') as fid:
            state_vec = fid.variables['x_c'][:,0]
        state_model = self.tm5.preco.xc_to_x(state_vec, self.tm5.state_prior_model)
        emission_model_prior, iniconc_model_prior, param_model_prior = self.tm5.preco.state2struct(state_model)
        # End modification for conGrad_MC
        sys.stdout.write('done!\n') ; sys.stdout.flush()

        sys.stdout.write('Optimizer.WriteOptimizedStateFile :: calculating apri errors... ') ; sys.stdout.flush()
        apri_std_emis, apri_std_iniconc, apri_std_param = self.tm5.preco.state2struct(self.tm5.preco.G_state, \
            replace_field=self.tm5.preco.emis_dapri)
        sys.stdout.write('done!\n') ; sys.stdout.flush()

        outFid = my_Dataset(optim_output_file, 'w')
        outFid.J_bg = self.J_bg
        outFid.J_obs = self.J_obs
        outFid.J_tot = self.J_tot
        outFid.start_time = self.tm5.StartTime.strftime("%Y-%m-%d %H:%M:%S")
        outFid.end_time = self.tm5.EndTime.strftime("%Y-%m-%d %H:%M:%S")

        if self.tm5.Optim_dict['emission']:
            outFid.createDimension('itime', 6)
            if self.converged_eigvals is not None:
                outFid.createDimension('eigenvalues', len(self.converged_eigvals))
                var = outFid.createVariable('eigenvalues', self.converged_eigvals.dtype, ('eigenvalues',))
                var[:] = self.converged_eigvals
            for reg_num, region in enumerate(self.tm5.region_names):
                reg_gid = outFid.createGroup(region)
                reg_gid.createDimension('latitude', self.tm5.region_jm[reg_num])
                reg_gid.createDimension('longitude', self.tm5.region_im[reg_num])
                for tracer in self.species:
                    t_gid = reg_gid.createGroup(tracer)
                    for category in self.tm5.Emission[region][tracer]['categories']:
                        cat_gid = t_gid.createGroup(category)
                        cat_data = self.tm5.Emission[region][tracer][category]
                        # We need to write the timing information from cat_data['time_interval']
                        n_time = len(cat_data['time_interval']['time_mid'])
                        cat_gid.createDimension('nt', n_time)
                        var = cat_gid.createVariable('time_start', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in cat_data['time_interval']['time_start']], np.int16)
                        var = cat_gid.createVariable('time_end', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in cat_data['time_interval']['time_end']], np.int16)
                        cat_gid.time_resolution = cat_data['time_resolution'].strip()
                        # Now write the prior and posterior emissions, their errors, and the Lanczos eigenvectors
                        var = cat_gid.createVariable('poste_emission', emission_model[region][tracer][category]['emission_data'].dtype, ('nt', 'latitude', 'longitude'))
                        var[:] = emission_model[region][tracer][category]['emission_data']
                        var = cat_gid.createVariable('prior_emission', emission_model_prior[region][tracer][category]['emission_data'].dtype, ('nt', 'latitude', 'longitude'))
                        var[:] = emission_model_prior[region][tracer][category]['emission_data']

        if self.tm5.Optim_dict['parameters']:
            outGid = outFid.createGroup('bias_parameter')
            outGid.createDimension('parameters', self.tm5.preco.n_param)
            var = outGid.createVariable('poste_param', param_model.dtype, ('parameters',))
            var[:] = param_model
            var = outGid.createVariable('prior_param', param_model_prior.dtype, ('parameters',))
            var[:] = param_model_prior
            if self.converged_eigvals is not None:
                var = outGid.createVariable('poste_param_std', apos_std_param.dtype, ('parameters',))
                var[:] = apos_std_param
                var = outGid.createVariable('prior_param_std', apri_std_param.dtype, ('parameters',))
                var[:] = apri_std_param
            # write out the eigenvectors
            param_eigenvec_list = np.array(param_eigenvec_list, np.float64)
            var = outGid.createVariable('eigenvectors', np.float64, ('eigenvalues','parameters'))
            var[:] = param_eigenvec_list

        outFid.func_calls = np.int32(self.true_iter)
        outFid.converged = np.int32(self.converged)
        outFid.close()

        del emission_model, emission_model_prior, iniconc_model, iniconc_model_prior, param_model, param_model_prior, state_vec, state_model

class m1qn3(Optimizer):
    """
    The older m1qn3 class adapted for the multitracer 4DVAR by Sudhanshu Pandey and Maarten Krol. Efforts ongoing to adapt
    it to the more updated multitracer code of Sourish Basu.

    The exit codes for m1qn3 are different from those for congrad. The variable m1qn3_finished, written as an attribute
    of the state file, has the following values:

    3: finished because gradient norm converged
    """
    def __init__(self, tm5Obj, resume=False, cleanup=False, **kwargs):
        super(m1qn3, self).__init__(tm5Obj, resume=resume, cleanup=cleanup, **kwargs)

        if not resume:
            self.optim_type = 'm1qn3'
            self.true_iter = 0
            self.fixed_iterations = self.rcf.get('optimize.fixed.iterations', 'int', default=1000)

    def Var4Dsetup_fwd(self):
        # first forward run during Var4Dsetup
        self.state_vec = self.tm5.state_preco
        self.EvalFunc_pre(self.state_vec)
        self.EvalFunc_fwd()

    def Var4Dsetup_adj(self):
        # first adjoint run during Var4Dsetup
        self.EvalFunc_adj()
        self.EvalFunc_post()
        fid = my_Dataset(self.comm_file, 'w')
        fid.createDimension('n_state', len(self.state_vec))
        fid.createDimension('dim_x', 0)
        fid.createDimension('dim_g', 0)
        fid.createDimension('dim_f', 0)
        fid.iter_max = self.max_iter
        fid.iter_convergence = self.fixed_iterations
        fid.preduc = 1./self.grad_norm_reduc_factor
        fid.m1qn3_finished = 0
        var = fid.createVariable('J_tot', self.state_vec.dtype, ( 'dim_f'))
        var[0] = self.cost_fn
        var = fid.createVariable('x_c', self.state_vec.dtype, ('n_state', 'dim_x'))
        var[:,0] = self.state_vec
        var = fid.createVariable('g_c', self.state_vec.dtype, ('n_state', 'dim_g'))
        var[:,0] = self.gradient_preco
        fid.close()
        self.initial_grad_norm_preco = np.linalg.norm(self.gradient_preco)

    def Var4D(self):
        self.Var4Dsetup()
        while (not self.converged) and (not self.finished):
            self.Var4Dstep()
        self.Var4Ddone()

    def Var4Dstep_check(self):
        # decide where we are in the otimization process, and what to do
        # when the optimizer is called, there should be n gradients and n state vectors in the file
        self.checkStateFile(self.comm_file)
        sbp.check_call(self.OptimCommand)
        # after the call, there are n gradients and n+1 state vectors in the file
        # the (n+1)th state vector is where the optimizer is asking for the gradient now
        with my_Dataset(self.comm_file, 'r') as fid:
            self.true_iter = len(fid.dimensions['dim_x']) - 1
            self.optim_finished = fid.m1qn3_finished

    def check_last_run(self):
        # Has the last run been done? Set self.last_run_done accordingly.
        with my_Dataset(self.comm_file, 'r') as fid:
            len_x = len(fid.dimensions['dim_x'])
            len_g = len(fid.dimensions['dim_g'])
            self.last_run_done = (len_x == len_g)

    def read_xc(self):
        with my_Dataset(self.comm_file, 'r') as fid:
            len_x = len(fid.dimensions['dim_x'])
            self.state_vec = fid.variables['x_c'][:,len_x-1]
        # Has the last run also been done?
        self.check_last_run()
            # len_g = len(fid.dimensions['dim_g'])
            # self.last_run_done = (len_x == len_g)

    def write_gc(self):
        with my_Dataset(self.comm_file, 'a') as fid:
            len_g = len(fid.dimensions['dim_g'])
            fid.variables['g_c'][:,len_g] = self.gradient_preco
            len_f = len(fid.dimensions['dim_f'])
            fid.variables['J_tot'][len_f] = self.cost_fn
            fid.J_tot = self.cost_fn

    def Var4Dstep(self):
        self.Var4Dstep_check()
        if self.optim_finished == 0: # not yet converged and max_iter not reached
            self.read_xc()
            self.OptimFunc(self.state_vec)
            self.write_gc()
        elif self.optim_finished == 1: # not converged but max_iter reached
            self.finished = True
        elif self.optim_finished == 2: # converged
            self.converged = True
            self.finished = True
            self.read_xc()
            if not self.last_run_done:
                sys.stderr.write("Optimization complete, running forward with final state vector\n")
                self.OptimFunc(self.state_vec)
                self.write_gc()
            else:
                print('Last run need not be done, simply reading the current state vector for finishing up')

    def Var4Dsetup(self):
        self.converged = False
        self.finished = False
        if self.Restart:
            fid = my_Dataset(self.comm_file, 'r')
            m1qn3_finished = fid.m1qn3_finished
            fid.close()
            self.restoreFile(m1qn3_finished)
        else:
            # Should run self.OptimFunc(self.tm5.state_preco), but split it up into fwd and adj runs
            self.Var4Dsetup_fwd()
            self.Var4Dsetup_adj()

    def Var4Ddone(self):
        if self.converged:
            # convert the optimized state to model space
            self.state_vec_model = self.tm5.preco.xc_to_x(self.state_vec, self.tm5.state_prior_model)
            optim_output_file = self.optim_state_file_name()
            print('Calling WriteOptimizedStateFile with ', optim_output_file)
            self.WriteOptimizedStateFile(optim_output_file)
            self.CleanTemporaryFiles()
            sys.stderr.write("VAR4D :: Optimization finished successfully\n")
        else:
            if self.finished:
                sys.stderr.write("VAR4D :: Optimization failed because max_iter was reached\n")
            else:
                sys.stderr.write("VAR4D :: Optimization failed for unknown reason, please investigate\n")
        sys.stderr.flush()

    def checkStateFile(self, fileName):
        # The communication file, for example state_trajectory.nc4, should contain the same number of
        # gradients as state vectors when it is fed to the optimizer. Here we check if that is the
        # case or not. If that is not the case, we shave off some iterations, and issue a warning
        # message to the standard error.
        fid = my_Dataset(fileName, 'r')
        len_x = len(fid.dimensions['dim_x'])
        len_g = len(fid.dimensions['dim_g'])
        fid.close()
        if min(len_x, len_g) < 2 and self.Restart:
            sys.stderr.write("The state trajectory file %s seems to have at least one vector with no or very little data!\n"%fileName)
            sys.stderr.write("This is normal for a new run, but not for a restart\n")
        if len_x != len_g:
            min_len = min(len_x, len_g)
            self.shaveOffIterations(min_len, min_len)

            sys.stderr.write("The state trajectory file %s did not have the same dimension for the state vector and the gradient\n"%fileName)
            sys.stderr.write("There were %i state vectors and %i gradients\n"%(len_x,len_g))
            sys.stderr.write("The file has been truncated to %i state vectors and gradients\n"%min_len)

    def restoreFile(self, mode):
        # mode=0 for interrupted run, mode=1 for finished but non-converged run, mode=2 for restart with stricter convergence criterion
        if mode == 0:
            # the run was interrupted
            # if the run was interrupted while running TM5, there will be one more state vector than gradient
            # we need to knock out that last state vector
            randString = ''.join(choice(string.ascii_letters + string.digits) for x in range(10))
            randFile = os.path.join(os.path.dirname(self.OptimCommand[1]), randString+'.nc4')
            inFid = my_Dataset(self.comm_file, 'r')
            outFid = my_Dataset(randFile, 'w')
            # copy the attributes
            outFid.m1qn3_finished = 0
            outFid.iter_max = inFid.iter_max
            outFid.preduc = inFid.preduc
            outFid.iter_convergence = self.fixed_iterations
            # copy the dimensions
            outFid.createDimension('n_state', len(inFid.dimensions['n_state']))
            outFid.createDimension('dim_x', 0)
            outFid.createDimension('dim_g', 0)
            outFid.createDimension('dim_f', 0)
            # copy the variables
            dim_g = len(inFid.dimensions['dim_g'])
            v = outFid.createVariable('J_tot',  inFid.variables['J_tot'].dtype, ( 'dim_f'))
            v[:] = inFid.variables['J_tot'][:dim_g]
            v = outFid.createVariable('x_c', inFid.variables['x_c'].dtype, ('n_state','dim_x'))
            v[:] = inFid.variables['x_c'][:,:dim_g]
            v = outFid.createVariable('g_c', inFid.variables['g_c'].dtype, ('n_state','dim_g'))
            v[:] = inFid.variables['g_c'][:,:dim_g]
            outFid.close()
            inFid.close()
            print("Both x_c and g_c reduced to %i vectors"%dim_g)
            shutil.move(randFile, self.comm_file)
        elif mode == 1:
            # max_iter was reached
            # we keep all the states and gradients (there are n each), but modify the necessary file attributes
            fid = my_Dataset(self.comm_file, 'a')
            fid.iter_max = self.max_iter
            fid.preduc = 1./self.grad_norm_reduc_factor
            fid.m1qn3_finished = np.int32(0)
            outFid.iter_convergence = self.fixed_iterations
            fid.close()
        elif mode == 2:
            # previous run converged
            # so now we either want to run with a stricter convergence
            # or we've stupidly deleted the optimized state file and want to regenerate it
            randString = ''.join(choice(string.ascii_letters + string.digits) for x in range(10))
            randFile = os.path.join(os.path.dirname(self.OptimCommand[1]), randString+'.nc4')
            inFid = my_Dataset(self.comm_file, 'r')
            outFid = my_Dataset(randFile, 'w')
            # copy the attributes
            outFid.preduc = 1./self.grad_norm_reduc_factor
            outFid.iter_max = self.max_iter
            outFid.iter_convergence = self.fixed_iterations
            outFid.m1qn3_finished = 0
            # copy the dimensions
            outFid.createDimension('n_state', len(inFid.dimensions['n_state']))
            outFid.createDimension('dim_x', 0)
            outFid.createDimension('dim_g', 0)
            outFid.createDimension('dim_f', 0)
            # and now the variables
            # are we looking for stricter convergence?
            if inFid.preduc > outFid.preduc:
                dim_g = len(inFid.dimensions['dim_g']) - 1 # skip the last state
            # or do we want to run the optimizer through?
            else:
                dim_g = len(inFid.dimensions['dim_g'])
                self.converged = True
                self.finished = True
                self.state_vec = inFid.variables['x_c'][:,dim_g-1]
            v = outFid.createVariable('x_c', inFid.variables['x_c'].dtype, ('n_state','dim_x'))
            v[:] = inFid.variables['x_c'][:,:dim_g]
            v = outFid.createVariable('g_c', inFid.variables['g_c'].dtype, ('n_state','dim_g'))
            v[:] = inFid.variables['g_c'][:,:dim_g]
            v = outFid.createVariable('J_tot', inFid.variables['J_tot'].dtype, ('n_state','dim_f'))
            v[:] = inFid.variables['J_tot'][:dim_g]
            outFid.close()
            inFid.close()
            shutil.move(randFile, self.comm_file)

    def shaveOffIterations(self, num_iters_x, num_iters_g=None):
        """
        Sometimes a 4DVAR run has gone awry, and we need to shave off a few iterations from the state trajectory.
        In that case, supply the number of iterations to keep for the state vector, and number of iterations to keep for the gradient.
        Remember that to restart, we need one more x_c than g_c.
        """
        if num_iters_g == None:
            num_iters_g = num_iters_x - 1
        num_iters_f = num_iters_g
        comm_file = os.path.join(self.output_dir, os.path.basename(self.rcf.get('optimize.communication.file')))
        randString = ''.join(choice(string.ascii_letters + string.digits) for x in range(10))
        randFile = os.path.join(self.output_dir, randString+'.nc4')
        inFid = my_Dataset(comm_file,'r')
        outFid = my_Dataset(randFile, 'w')
        # copy the attributes
        outFid.m1qn3_finished = np.int32(0)
        outFid.iter_max = inFid.iter_max
        outFid.iter_convergence = inFid.iter_convergence
        outFid.preduc = inFid.preduc
        # copy the dimensions
        outFid.createDimension('n_state', len(inFid.dimensions['n_state']))
        outFid.createDimension('dim_x', 0)
        outFid.createDimension('dim_g', 0)
        outFid.createDimension('dim_f', 0)
        # copy the variables
        v = outFid.createVariable('J_tot', inFid.variables['J_tot'].dtype, ('dim_f',))
        v[:] = inFid.variables['J_tot'][:num_iters_f]
        v = outFid.createVariable('x_c', inFid.variables['x_c'].dtype, ('n_state','dim_x'))
        v[:] = inFid.variables['x_c'][:,:num_iters_x]
        v = outFid.createVariable('g_c', inFid.variables['g_c'].dtype, ('n_state','dim_g'))
        v[:] = inFid.variables['g_c'][:,:num_iters_g]
        outFid.close()
        inFid.close()
        shutil.move(randFile, comm_file)

class Random_SVD(Optim_Utils):
    """
    Steps to run a random SVD optimization:
    (1) Run once with prior fluxes, and store the model representation error. This run should be done without a tag, i.e., the output
        folder should end in '-YYYYMMDDHH'.
    (2) Set the measured values to zero using MakeZeroObs.
    (3) Run a whole bunch of random state vectors forward. Each run should have its own tag. One idea is to use the MPI ranks as tags.
        Within each tagged folder, write out the random vector that was used to run forward.
    (4) In parallel, compute the departures for all those runs. Before the departure calculation, representation_errors.nc4 should be
        symlinked from the untagged to the tagged output folders.
    (5) Run a whole bunch of adjoint models in parallel, and write out their adjoint emission states. Within each tagged folder, write
        out the result of the adjoint transport and preconditioning.
    """
    def __init__(self, tm5, resume=False, cleanup=True, **kwargs):
        super(Random_SVD, self).__init__()
        self.output_dir = tm5.output_dir
        self.tm5 = tm5

        if resume:
            self.load(cleanup=cleanup, **kwargs)
            logging.debug("Loading previously saved Optimizer data")

        else:
            self.rcf = tm5.rcf
            self.species = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
            self.ntracer = len(self.species)
            if tm5.Optim_dict['emission']:
                self.EmisFile = tm5.emission_file_name
            else:
                self.EmisFile = None
            self.ParamFile = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename')) if tm5.Optim_dict['parameters'] else None
            self.IniFile = 'NotDoneYet.txt' if tm5.Optim_dict['iniconc'] else None

            self.monitor_flag = self.rcf.get('optimize.monitor.outputs', 'bool', default=False)
            if self.monitor_flag:
                outputs_to_monitor = self.rcf.get('optimize.monitor.output.list')
                outputs_to_monitor = outputs_to_monitor.split()
                # Which ones have adjoint inputs as well as outputs?
                self.outputs_to_monitor = []
                for key in outputs_to_monitor:
                    self.outputs_to_monitor.append('output.' + key)
                    if 'adjoint.input.'+key in self.rcf:
                        self.outputs_to_monitor.append('adjoint.input.'+key)

    def Make_eta_uniform(self, iters):
        # Sometimes a parallel run is interrupted before all members can complete. This results in eta.nc that are not uniform across all members.
        # This is a routine that truncates eta.nc to "iters" iterations, so that the parallel run may be resubmitted.
        ip_file_name = os.path.join(self.output_dir, 'eta.nc')
        op_file_name = os.path.join(self.output_dir, 'eta_temp.nc')
        with my_Dataset(ip_file_name, 'r') as ifid, my_Dataset(op_file_name, 'w') as ofid:
            ofid.createDimension('n_state', len(ifid.dimensions['n_state']))
            if len(ifid.dimensions['n_iter']) < iters:
                raise ValueError('Cannot truncate %i iterations to %i in %s'%(len(ifid.dimensions['n_iter']), iters, ip_file_name))

            ofid.createDimension('n_iter', 0)

            v = ofid.createVariable('eta', np.float64, ('n_state',), zlib=True, complevel=1, shuffle=True)
            v[:] = ifid.variables['eta'][:]

            v = ofid.createVariable('adj_eta', np.float64, ('n_state', 'n_iter'), zlib=True, complevel=1, shuffle=True)
            v[:,:iters] = ifid.variables['adj_eta'][:,:iters]

            for i in range(iters):
                attr_name = 'adj_eta_%02i_written'%i
                attr_value = getattr(ifid, attr_name)
                setattr(ofid, attr_name, attr_value)

        os.remove(ip_file_name)
        shutil.move(op_file_name, ip_file_name)

    def SetupOptimizer(self):
        # Clean up prior adjoint states
        self.tm5.cleanUpOldAdjoint()
        # Now we need to write the apri emissions
        self.tm5.SetupEmissions() # This writes the prior flux, i.e., the flux corresponding to x_c=0

        if self.tm5.Optim_dict['parameters']:
            self.tm5.ReadPriorBiasParameters()

        # Create the preconditioner
        self.tm5.makePrecon()
        # write the temporal correlation to a file
        self.tm5.writeTemporalCorrelation()

        # Set up the prior x_c to be 0, and of the same shape as the prior emission
        iniconc_init = 'NotDoneYet.txt' if self.tm5.Optim_dict['iniconc'] else None
        param_init = self.rcf.get('parameter.apri.filename') if self.tm5.Optim_dict['parameters'] else None
        self.tm5.ReadPriorState(iniconc_init,param_init)

    def Postprocess_fwd_run(self, stage):
        # After running forward, either with the prior flux or the optimized flux, we need to do certain things like
        # aggregated the obs, calculate station mismatches, etc.

        # For the first run, rename stations.nc4 to stations_apri.nc4, and tccon.nc4 to tccon_apri.nc4. For the last
        # run, move them to *_apos.nc4.
        if self.tm5.rcf.get('output.station.timeseries', 'bool'):
            self.moveFiles('stations', stage.lower())
        if self.tm5.rcf.get('output.tccon', 'bool'):
            self.moveFiles('tccon', stage.lower())

        if self.tm5.rcf.get('adjoint.input.satellite','bool'):
            self.tm5.SatDepartures()
        if self.tm5.rcf.get('adjoint.input.point', 'bool'):
            self.tm5.PointDepartures()

        p = Postprocess(self.tm5)
        if stage.lower() == 'apri':
            p.summarizeOutputs('first')
            # store the apri emission
            shutil.copy(self.EmisFile, os.path.join(self.output_dir, 'emission_apri.nc4'))
        elif stage.lower() == 'apos':
            p.summarizeOutputs('last')
            # store the apos emission
            shutil.copy(self.EmisFile, os.path.join(self.output_dir, 'emission_apos.nc4'))

        # If we had earlier set some outputs to true during the first run to generate apri/apos mismatches, restore them to their proper values
        for key, value in self.original_outputs.items():
            self.tm5.rcf.replace(key, value)

    def First_fwd_and_dep(self):
        # This will run in the parent folder, i.e., without tags. This calculates M(x0, c), so the forward run below is with the prior emissions.
        # This is a forward run with prior fluxes, so we need to turn on all the outputs that we are supposed to monitor
        self.original_outputs = {}
        for key_to_set in self.outputs_to_monitor:
            self.original_outputs[key_to_set] = self.rcf.get(key_to_set)
            self.tm5.rcf.replace(key_to_set, 'T')

        # Now run forward
        self.tm5.RunForward()
        self.tm5.StoreModelReprErrors()

        #self.tm5.save()
        # Set the observations to zero, which we need at a later stage
        #self.tm5.MakeZeroObs()

    def Fwd_run_with_optim_flux(self):
        self.original_outputs = {}
        for key_to_set in self.outputs_to_monitor:
            self.original_outputs[key_to_set] = self.rcf.get(key_to_set)
            self.tm5.rcf.replace(key_to_set, 'T')
        # Additional outputs for the poste run
        additional_outputs = ['output.'+key for key in self.rcf.get('optimize.additional.poste.outputs', default='').split()]
        for key_to_set in additional_outputs:
            self.original_outputs[key_to_set] = self.rcf.get(key_to_set)
            self.tm5.rcf.replace(key_to_set, 'T')

        # Now run forward
        self.tm5.RunForward()

        self.tm5.RestoreModelReprErrors()
        if self.rcf.get('adjoint.input.satellite','bool'):
            self.tm5.SatDepartures()
        if self.rcf.get('adjoint.input.point', 'bool'):
            self.tm5.PointDepartures()

    def Load_relevant_TM5_objects(self):
        parent_dir = os.path.join(os.path.split(self.output_dir)[0], 'state')
        state_dir = os.path.join(self.output_dir, 'state')
        if not os.path.isdir(state_dir):
            os.makedirs(state_dir)

        # Load self.tm5.Emission
        self.tm5.Emission = TM5_emission()
        emis_file = os.path.join(parent_dir, 'emission_state.h5')
        self.tm5.Emission.load(emis_file, cleanup=False)

        # Load self.tm5.preco
        src_file = os.path.join(parent_dir, 'Precon.state')
        dst_file = os.path.join(state_dir, 'Precon.state')
        if os.path.exists(dst_file):
            os.remove(dst_file)
        os.symlink(src_file, dst_file)
        npy_files = glob.glob(os.path.join(parent_dir, 'precon_*.npy'))
        for src_file in npy_files:
            dst_file = os.path.join(state_dir, os.path.basename(src_file))
            if os.path.exists(dst_file):
                os.remove(dst_file)
            os.symlink(src_file, dst_file)
        self.tm5.preco = Precon(self.tm5, resume=True, cleanup=False)

        # Also load self.tm5.state_prior_* from the single (un-tagged) run.
        npy_files = glob.glob(os.path.join(parent_dir, 'runtm5_state_prior_*.npy'))
        for file_name in npy_files:
            base_name = os.path.basename(file_name)
            obj_name = os.path.splitext(base_name)[0].split('_', 1)[1]
            setattr(self.tm5, obj_name, np.load(file_name))

    def Generate_random_poste_flux(self, iter_num, add_to_poste=True):
        # This generates a single instance of the posterior flux consistent with the posterior PDF. This proceeds in two steps,
        # (a) generate a perturbation in flux space consistent with the PDF, (b) add that perturbation to the posterior flux
        # estimate. This does not run in a tagged folder because the number of random posterior flux estimates does not need
        # to be equal to the number of RSVD ensemble members.

        # First, restore parts of TM5 that are needed.
        self.tm5.load(cleanup=False)

        # Load v and lambda
        mat_file = os.path.join(self.output_dir, 'relevant_matrices.nc')
        with my_Dataset(mat_file, 'r') as fid:
            V = fid.variables['V'][:]
            Lambda = fid.variables['Lambda'][:]

        # Create a random perturbation in preco space (\xi_j from the writeup)
        xi = np.random.standard_normal(self.tm5.preco.G_state.shape)

        # Calculate the pertubation in preconditioned space
        n,k = V.shape
        pert = np.zeros(n, np.float64)
        for i in range(k):
            sc = np.dot(V[:,i], xi)/np.sqrt(1.0+Lambda[i])
            pert = pert + sc * V[:,i]

        # Transform pert to flux space and store in an emission file
        output_dir = os.path.join(self.output_dir, 'apos_ensemble')
        if not os.path.isdir(output_dir):
            os.makedirs(output_dir)
        emis_file = os.path.join(output_dir, 'emission_instance_%03i.nc'%iter_num)
        if self.ParamFile is not None:
            param_file = os.path.join(output_dir, 'parameter_instance_%03i.nc'%iter_num)
        else:
            param_file = self.ParamFile
        if self.IniFile is not None:
            ini_file = os.path.join(output_dir, 'iniconc_instance_%03i.nc'%iter_num)
        else:
            ini_file = self.IniFile
        self.tm5.state_preco = pert
        self.tm5.StoreToStateFile(emis_file, ini_file, param_file, add_prior=False)

        # Now add these perturbations to the posterior emission (and perhaps the posterior parameters)
        if add_to_poste:
            with my_Dataset(emis_file, 'a') as ofid, my_Dataset(os.path.join(self.output_dir, 'emission_apos.nc4'), 'r') as ifid:
                for region, region_data in ofid.groups.items():
                    for tracer, tracer_data in region_data.groups.items():
                        for cat, cat_data in tracer_data.groups.items():
                            for var_name in ['emission', 'emission_total']:
                                emis_apos = ifid.groups[region].groups[tracer].groups[cat].variables[var_name][:]
                                cat_data.variables[var_name][:] = cat_data.variables[var_name][:] + emis_apos
            if self.ParamFile is not None:
                with my_Dataset(param_file, 'a') as ofid, my_Dataset(self.ParamFile, 'r') as ifid:
                    for tracer, tracer_data in ofid.groups.items():
                        param_apos = ifid.groups[tracer].variables['params'][:]
                        tracer_data.variables['params'][:] = tracer_data.variables['params'][:] + param_apos

    def Precon_and_fwd_par(self, first):
        # This will run in a tagged folder, as one of many parallel TM5 runs. Therefore, we need to load the preconditioner
        # from the parent folder. To do that, we also need to load self.tm5.Emission from the parent folder.
        self.Load_relevant_TM5_objects()

        # Create a random perturbation in preco space (\eta_i from the writeup)
        self.state_vec = self.Get_eta(first)

        # Store this prior state vector
        #self.tm5.state_prior_preco = np.zeros_like(self.state_vec) # I see no reason to modify self.tm5.state_prior_preco
        #self.tm5.state_prior_preco[:] = self.state_vec
        if first:
            store_file = os.path.join(self.output_dir, 'eta.nc')
            with my_Dataset(store_file, 'w') as fid:
                fid.createDimension('n_state', len(self.state_vec))
                v = fid.createVariable('eta', np.float64, ('n_state',), zlib=True, complevel=1, shuffle=True)
                v[:] = self.state_vec

        self.tm5.state_preco = self.state_vec
        self.tm5.StoreToStateFile(self.EmisFile, self.IniFile, self.ParamFile, add_prior=True)
        # The above line calculates the fluxes x_i = L\eta_i + x0, writes them out to self.EmisFile (and optionally self.ParamFile)

        self.tm5.RunForward()
        #self.tm5.save_limited() # Do we really need this?

    def Calc_departures(self):
        # We need to implement calls to StoreModelReprErrors and RestoreModelReprErrors. So the sequence has to be (1) run with prior fluxes
        # and store the model representation errors, (2) use those for all the random runs. (1) has to be done elsewhere, when a prior run
        # is being executed. (2) has to be done here. If we assume that all the random runs have their own tags, then the model representation
        # errors can be stored in the untagged (parent) folder.
        parent_output_folder = os.path.split(self.output_dir)[0]
        src_file = os.path.join(parent_output_folder, 'representation_errors.nc4')
        dst_file = os.path.join(self.output_dir, 'representation_errors.nc4')
        if os.path.exists(dst_file):
            os.remove(dst_file)
        os.symlink(src_file, dst_file)

        self.tm5.RestoreModelReprErrors()
        if self.rcf.get('adjoint.input.satellite','bool'):
            self.tm5.SatDepartures()
        if self.rcf.get('adjoint.input.point', 'bool'):
            self.tm5.PointDepartures()

    def Calc_tangent_linear(self):
        # The tangent linear model needs to be evaluated as M(x_i, c) - M(x0, c). The x_i is the random emission corresponding to \eta_i,
        # while x0 is the prior emission. M(x_i, c) resides in this run's output folder, while M(x0, c) resides in the parent (tagless)
        # run's output folder. So we just have to subtract the modeled mole fractions (point and satellite) of the parent run from this
        # run. This has to be done before calling Calc_departures.
        parent_output_folder = os.path.split(self.output_dir)[0]

        if self.rcf.get('adjoint.input.point', 'bool'):
            point_files = glob.glob(os.path.join(self.output_dir, 'point', 'point_output*.nc4'))
            for point_file in point_files:
                prior_file = os.path.join(parent_output_folder, 'point', os.path.basename(point_file))
                with my_Dataset(point_file, 'a') as ofid, my_Dataset(prior_file, 'r') as pfid:
                    for region, region_data in ofid.groups.items():
                        for tracer, tracer_data in region_data.groups.items():
                            prior_mix = pfid.groups[region].groups[tracer].variables['mixing_ratio'][:]
                            this_mix = tracer_data.variables['mixing_ratio'][:]

                            if not this_mix.shape == prior_mix.shape:
                                raise RuntimeError('Tracer %s in region %s has different number of samples for file %s'%(tracer, region, point_file))
                            tracer_data.variables['mixing_ratio'][:] = this_mix - prior_mix

                print('Prior model taken out of %s'%point_file)

        if self.rcf.get('adjoint.input.satellite','bool'):
            sat_files = glob.glob(os.path.join(self.output_dir, 'satellite', 'sat-track_[0-9]*.nc4'))
            for sat_file in sat_files:
                prior_file = os.path.join(parent_output_folder, 'satellite', os.path.basename(sat_file))
                with my_Dataset(sat_file, 'a') as ofid, my_Dataset(prior_file, 'r') as pfid:
                    for region, region_data in ofid.groups.items():
                        for tracer, tracer_data in region_data.groups.items():
                            prior_mix = pfid.groups[region].groups[tracer].variables['profiles'][:]
                            this_mix = tracer_data.variables['profiles'][:]

                            if not this_mix.shape == prior_mix.shape:
                                raise RuntimeError('Tracer %s in region %s has different number of samples for file %s'%(tracer, region, point_file))
                            tracer_data.variables['profiles'][:] = this_mix - prior_mix

                            prior_mix = pfid.groups[region].groups[tracer].variables['model_column'][:]
                            this_mix = tracer_data.variables['model_column'][:]

                            if not this_mix.shape == prior_mix.shape:
                                raise RuntimeError('Tracer %s in region %s has different number of samples for file %s'%(tracer, region, point_file))
                            tracer_data.variables['model_column'][:] = this_mix - prior_mix

                print('Prior model taken out of %s'%sat_file)

    def Departure_and_adj_par(self):
        self.Calc_tangent_linear()

        # The departure calculation should assume all measurements to be zeros
        zero_mix_pt = self.rcf.get('output.point.mole_frac.zero', default='F')
        zero_mix_cl = self.rcf.get('output.satellite.mole_frac.zero', default='F')
        self.tm5.rcf.replace_add('output.point.mole_frac.zero', 'T')
        self.tm5.rcf.replace_add('output.satellite.mole_frac.zero', 'T')

        # Since we have already set the measurements to be read as zeros, calculating the departures now will
        # store R^{-1}HL\eta_i in the departure files
        self.Calc_departures()

        # Now set the rc keys back to their original values
        self.tm5.rcf.replace_add('output.point.mole_frac.zero', zero_mix_pt)
        self.tm5.rcf.replace_add('output.satellite.mole_frac.zero', zero_mix_cl)

        # Next we need to run the TM5 adjoint to calculate H^T R^{-1} HL\eta_i
        self.tm5.RunBackward()

        # Now we need to apply adjoint preconditioning on the adjoint emissions (and possibly parameters). For this, we
        # need to load self.tm5.Emission and self.tm5.preco first
        self.Load_relevant_TM5_objects()
        self.tm5.CalculateGradient(add_bg=False)
        # At this point, self.tm5.adjoint_state_preco is L^T H^T R^{-1} HL\eta_i, or \gamma_i from the writeup
        self.Write_adj_eta()

    def Write_adj_eta(self):
        store_file = os.path.join(self.output_dir, 'eta.nc')
        with my_Dataset(store_file, 'a') as fid:
            if 'adj_eta' in fid.variables:
                n_iter = len(fid.dimensions['n_iter'])
                v = fid.variables['adj_eta']
            else:
                fid.createDimension('n_iter', 0)
                v = fid.createVariable('adj_eta', np.float64, ('n_state', 'n_iter'), zlib=True, complevel=1, shuffle=True)
                n_iter = 0
            v[:,n_iter] = self.tm5.adjoint_state_preco
            # debug
            attr_name = 'adj_eta_%02i_written'%n_iter
            setattr(fid, attr_name, datetime.now().strftime('%a %d %b %Y %H:%M:%S'))

    def Get_eta(self, first):
        # Get the vector to multiply the Hessian. Could be random (if first is true), or could be from a previous iteration.
        if first:
            ret_vec = np.random.standard_normal(self.tm5.preco.G_state.shape)
            print('Generated random vector of length %i'%len(ret_vec)) # debug
        else:
            store_file = os.path.join(self.output_dir, 'eta.nc')
            with my_Dataset(store_file, 'r') as fid:
                n_iter = len(fid.dimensions['n_iter'])
                ret_vec = fid.variables['adj_eta'][:,n_iter-1]
            print('Read in preconditioned vector of length %i'%len(ret_vec)) # debug
        return ret_vec

    def Orthonormal_basis(self, A, verify=False):
        n_state, n_members = A.shape
        size_in_mem = n_members * n_state * 8 / 1024./1024./1024. # GB

        if size_in_mem < 20.0: # matrices less than 20 GB can generally be handled by np.linalg.qr
            Q, R = np.linalg.qr(A)
            n_indep = (np.abs(np.diag(R)) > 1.0E-12).sum()
            Q = Q[:,:n_indep]

        else:
            # Q, _, n_indep = matrices.orthonormal_basis(A, False) # for large matrices, passing them to an external function causes a segfault
            debug_file = os.path.join(self.output_dir, 'Y_and_omega.nc')
            comp_dict = dict(zlib=True, complevel=2, shuffle=True, chunksizes=(n_state, 1))
            with my_Dataset(debug_file, 'w') as fid:
                fid.createDimension('n_members', n_members)
                fid.createDimension('n_state', n_state)
                with Timer('saving Y') as t_:
                    v = fid.createVariable('Y', np.float64, ('n_state', 'n_members'), **comp_dict)
                    v[:] = A

            from rsvd_helper import matrices
            with Timer('calculating QR decomposition from file') as t_:
                _ = matrices.calc_qr_from_file(debug_file)

            with my_Dataset(debug_file, 'r') as fid:
                Q = fid.variables['Q'][:]
                n_indep = len(fid.dimensions['n_vec'])

        if verify:
            # Calculate if we can express all columns of A as linear combinations of columns of Q, i.e., how good is the orthonormal basis?
            with Timer("verifying orthonormal basis") as time_svd:
                # np.einsum is fast, but takes more memory
                if np.prod(A.shape) < 1.0E9:
                    coeffs = np.einsum('lj,li->ij', Q, A)
                    recons_A = np.einsum('jl,il->ij', coeffs, Q)
                else:
                    # A is n_state x n_members, Q is n_state x n_vectors. The assertion is that the n_vectors vectors in Q are sufficient
                    # to express all the vectors in A. How well do they do that job?
                    recons_A = np.zeros_like(A)
                    for ivec in range(A.shape[1]):
                        # A[:,ivec] = \sum c_i Q[:,i], or c_i = dot(Q[:,i], A[:,ivec])
                        coeffs = np.dot(Q.T, A[:,ivec]) # vector of length n_vectors
                        for icomp in range(len(coeffs)):
                            recons_A[:,ivec] += coeffs[icomp] * Q[:,icomp]

                res = recons_A - A

                # Save memory
                del recons_A, coeffs

                residuals = np.sqrt((res**2).mean(axis=0)) / np.sqrt((A**2).mean(axis=0))

        if verify:
            return Q, n_indep, residuals
        else:
            return Q, n_indep

    def Collect_iterations_block_lanczos(self, n_members):
        # This is the Block Lanczos version of Collect_iterations.
        save_file = os.path.join(self.output_dir, 'relevant_matrices.nc')
        eigval_file = os.path.join(self.output_dir, 'lambda.nc')

        sample_file = os.path.join(self.output_dir, '001', 'eta.nc')
        with my_Dataset(sample_file, 'r') as fid:
            n_state = len(fid.dimensions['n_state'])
            n_iter = len(fid.dimensions['n_iter'])

        # Should we save all intermediate matrices?
        save_all = self.rcf.get('optimize.rsvd.save_all', 'bool', default=False)
        # If the matrices are large, then do not save all, irrespective of the rc file setting
        size_in_mem = n_members * n_iter * n_state * 8 / 1024./1024./1024. # GB
        if size_in_mem >= 20.0:
            save_all = False

        Y = np.zeros((n_state, n_members*n_iter), np.float64)
        Omega = np.zeros((n_state, n_members*n_iter), np.float64)

        for i in range(n_members):
            file_name = os.path.join(self.output_dir, '%03i'%(i+1), 'eta.nc')
            with my_Dataset(file_name, 'r') as fid:
                for j in range(n_iter):
                    Y[:,n_members*j+i] = fid.variables['adj_eta'][:,n_iter-j-1]
                    if j < n_iter-1:
                        Omega[:,n_members*j+i] = fid.variables['adj_eta'][:,n_iter-j-2]
                    else:
                        Omega[:,n_members*j+i] = fid.variables['eta'][:]

        with Timer('calculating orthonormal basis for Y') as time_ortho:
            Q, n_indep = self.Orthonormal_basis(Y, verify=False)

        # There is no guarantee that Q will have as many vectors as Y, since the columns of Y are no longer guaranteed to be
        # linearly independent. If they are, we can proceed as before. If they're not, we need to do an SVD.
        with Timer("calculation of W") as time_svd:
            if Q.shape[1] == Y.shape[1]:
                W = np.dot(np.dot(Q.T, Y), np.linalg.inv(np.dot(Q.T, Omega)))
            else:
                M_left = np.matmul(Q.T, Y)
                M_right = np.matmul(Q.T, Omega)

                U, D, V = np.linalg.svd(M_right, full_matrices=False, compute_uv=True)
                m = len(D) # for now, use all singular values, but keep the option of truncating
                Vm = V[:m,:]
                Dm = D[:m]
                Um = U[:,:m]
                M_right_inv = np.matmul(Vm.T, np.matmul(np.diag(1.0/Dm), Um.T))
                W = np.matmul(M_left, M_right_inv)

            # make sure W is really symmetric
            W = 0.5*(W+W.T)

        if not save_all:
            # save memory
            del Y, Omega

        Lambda, Z = np.linalg.eigh(W)
        V = np.dot(Q, Z)

        with Timer("saving relevant matrices") as time_svd:
            comp_dict = dict(zlib=True, complevel=5, shuffle=True)
            with my_Dataset(save_file, 'w') as fid:
                fid.createDimension('n_vectors', n_members*n_iter)
                fid.createDimension('n_indep', n_indep)
                fid.createDimension('n_state', n_state)

                fid.createDimension('n_members', n_members)
                fid.createDimension('n_iter', n_iter)

                if save_all:
                    v = fid.createVariable('Omega', np.float64, ('n_state', 'n_vectors'), **comp_dict)
                    v[:] = Omega

                    v = fid.createVariable('Y', np.float64, ('n_state', 'n_vectors'), **comp_dict)
                    v[:] = Y

                    v = fid.createVariable('Q', np.float64, ('n_state', 'n_indep'), **comp_dict)
                    v[:] = Q

                v = fid.createVariable('W', np.float64, ('n_indep', 'n_indep'), **comp_dict)
                v[:] = W

                v = fid.createVariable('Lambda', np.float64, ('n_indep',), **comp_dict)
                v[:] = Lambda

                if save_all:
                    v = fid.createVariable('Z', np.float64, ('n_indep', 'n_indep'), **comp_dict)
                    v[:] = Z

                v = fid.createVariable('V', np.float64, ('n_state', 'n_indep'), **comp_dict)
                v[:] = V

                if Q.shape[1] != Y.shape[1]:
                    fid.createDimension('m_svd', m)

                    v = fid.createVariable('D', np.float64, ('m_svd',), **comp_dict)
                    v[:] = Dm

                    if save_all:
                        v = fid.createVariable('Um', np.float64, ('n_indep', 'm_svd'), **comp_dict)
                        v[:] = Um

                        v = fid.createVariable('Vm', np.float64, ('m_svd', 'n_vectors'), **comp_dict)
                        v[:] = Vm

                        v = fid.createVariable('M_left', np.float64, ('n_indep', 'n_vectors'), **comp_dict)
                        v[:] = M_left

                        v = fid.createVariable('M_right', np.float64, ('n_indep', 'n_vectors'), **comp_dict)
                        v[:] = M_right

            with my_Dataset(eigval_file, 'w') as fid:
                fid.createDimension('n_indep', n_indep)

                v = fid.createVariable('Lambda', np.float64, ('n_indep',), **comp_dict)
                v[:] = Lambda

    def Collect_iterations_simple(self, n_members):
        # We have \gamma_i = L^T H^T R^{-1} HL\eta_i from a bunch of ensemble members, so it's time to collect them and do the SVD.
        # This method will be called on a single processor. Also, this will be called on the parent folder, i.e., without a tag.
        sample_file = os.path.join(self.output_dir, '001', 'eta.nc')
        with my_Dataset(sample_file, 'r') as fid:
            n_state = len(fid.dimensions['n_state'])

        # Should we save all intermediate matrices?
        save_all = self.rcf.get('optimize.rsvd.save_all', 'bool', default=False)
        # If the matrices are large, then do not save all, irrespective of the rc file setting
        size_in_mem = n_members * n_state * 8 / 1024./1024./1024. # GB
        if size_in_mem >= 20.0:
            save_all = False

        # Algorithmically, it makes sense to populate Y and Omega together. However, finding the orthonormal basis of Y takes
        # a lot of transient memory for large Y. To save memory, it is better to first read Y, calculate Q, then read Omega,
        # so that by the time Omega is constructed the transient memory required for computing Q will have been freed up.
        Y = np.zeros((n_state, n_members), np.float64)
        with Timer("reading Y for %i members"%n_members) as time_read:
            for i in range(n_members):
                file_name = os.path.join(self.output_dir, '%03i'%(i+1), 'eta.nc')
                with my_Dataset(file_name, 'r') as fid:
                    n_iter = len(fid.dimensions['n_iter'])
                    Y[:,i] = fid.variables['adj_eta'][:,n_iter-1]

        with Timer('calculating orthonormal basis for Y') as time_ortho:
            Q, n_indep = self.Orthonormal_basis(Y, verify=False)

        # In case the rank of Y is smaller than n_members, check that here
        if n_indep < n_members:
            raise RuntimeError('Rank of Y is %i, smaller than the number of columns %i'%(n_indep, n_members))

        # Now populate Omega. On a machine with a lot of memory, Y and Omega can be populated by the same loop.
        Omega = np.zeros((n_state, n_members), np.float64)
        with Timer("reading Omega for %i members"%n_members) as time_read:
            for i in range(n_members):
                file_name = os.path.join(self.output_dir, '%03i'%(i+1), 'eta.nc')
                with my_Dataset(file_name, 'r') as fid:
                    n_iter = len(fid.dimensions['n_iter'])
                    if n_iter > 1:
                        Omega[:,i] = fid.variables['adj_eta'][:,n_iter-2]
                    else:
                        Omega[:,i] = fid.variables['eta'][:]

        with Timer('calculation of W') as time_w:
            # W = np.dot(np.dot(Q.T, Y), np.linalg.inv(np.dot(Q.T, Omega)))
            W = np.matmul(np.matmul(Q.T, Y), np.linalg.inv(np.matmul(Q.T, Omega)))
            # make sure W is really symmetric
            W = 0.5*(W+W.T)

        if not save_all:
            # save memory
            del Y, Omega

        Lambda, Z = np.linalg.eigh(W)
        V = np.dot(Q, Z)

        # Now store all these in a file
        with Timer("saving relevant matrices") as time_svd:
            save_file = os.path.join(self.output_dir, 'relevant_matrices.nc')
            eigval_file = os.path.join(self.output_dir, 'lambda.nc')

            comp_dict = dict(zlib=True, complevel=5, shuffle=True)
            with my_Dataset(save_file, 'w') as fid:
                fid.createDimension('n_members', n_members)
                fid.createDimension('n_state', n_state)
                fid.createDimension('n_iter', n_iter)

                if save_all:
                    v = fid.createVariable('Omega', np.float64, ('n_state', 'n_members'), chunksizes=(n_state,1), **comp_dict)
                    v[:] = Omega

                    v = fid.createVariable('Y', np.float64, ('n_state', 'n_members'), chunksizes=(n_state,1), **comp_dict)
                    v[:] = Y

                    v = fid.createVariable('Q', np.float64, ('n_state', 'n_members'), chunksizes=(n_state,1), **comp_dict)
                    v[:] = Q

                v = fid.createVariable('W', np.float64, ('n_members', 'n_members'), **comp_dict)
                v[:] = W

                v = fid.createVariable('Lambda', np.float64, ('n_members',), **comp_dict)
                v[:] = Lambda

                if save_all:
                    v = fid.createVariable('Z', np.float64, ('n_members', 'n_members'), **comp_dict)
                    v[:] = Z

                v = fid.createVariable('V', np.float64, ('n_state', 'n_members'), chunksizes=(n_state,1), **comp_dict)
                v[:] = V

            with my_Dataset(eigval_file, 'w') as fid:
                fid.createDimension('n_members', n_members)

                v = fid.createVariable('Lambda', np.float64, ('n_members',), **comp_dict)
                v[:] = Lambda

    def Collect_iterations(self, *args, **kwargs):
        rsvd_variant = self.rcf.get('optimize.random_svd.matrix_method', default='simple')
        if rsvd_variant == 'simple':
            self.Collect_iterations_simple(*args, **kwargs)
        elif rsvd_variant == 'block_lanczos':
            self.Collect_iterations_block_lanczos(*args, **kwargs)

    def Last_adj_and_poste(self):
        # Called on a single processor after Collect_iterations has been called. Calculate the posterior state vector.
        # First, restore parts of TM5 that are needed.
        self.tm5.load(cleanup=False)

        # The prior has been run already. So now calculate the departures M(x0,c) - y.
        self.tm5.RestoreModelReprErrors()
        if self.rcf.get('adjoint.input.satellite','bool'):
            self.tm5.SatDepartures()
        if self.rcf.get('adjoint.input.point', 'bool'):
            self.tm5.PointDepartures()

        # Run the adjoint model to calculate H^T R^{-1} (M(x0,c) - y)
        self.tm5.RunBackward()

        # Adjoint preconditioning
        self.tm5.CalculateGradient(add_bg=False)
        # At this point, self.tm5.adjoint_state_preco is L^T H^T R^{-1} (M(x0,c) - y)

        # Calculate the update vector. Normally we would just read V and lambda, and calculate the update, but we run
        # out of memory doing that for large V and lambda. So we need to read and apply iteration by iteration.
        save_file = os.path.join(self.output_dir, 'relevant_matrices.nc')
        with Timer("calculation of posterior state") as time_svd:
            with my_Dataset(save_file, 'r') as fid:
                n_state, n_iter = fid.variables['V'].shape
                update_vec = np.zeros(n_state, np.float64)
                Lambda = fid.variables['Lambda'][:]
                for i in range(n_iter):
                    Vi = fid.variables['V'][:,i]
                    beta = np.dot(Vi, self.tm5.adjoint_state_preco)
                    update_vec = update_vec + beta * Vi/(1.0+Lambda[i])

        # The posterior state is x0 - L update_vec (notice the minus sign)
        self.tm5.state_preco = -update_vec
        self.tm5.StoreToStateFile(self.EmisFile, self.IniFile, self.ParamFile, add_prior=True)

    def Last_adj(self):
        # Called on a single processor after Collect_iterations has been called.
        # First, restore parts of TM5 that are needed.
        self.tm5.load(cleanup=False)

        # The prior has been run already. So now calculate the departures M(x0,c) - y.
        self.tm5.RestoreModelReprErrors()
        if self.rcf.get('adjoint.input.satellite','bool'):
            self.tm5.SatDepartures()
        if self.rcf.get('adjoint.input.point', 'bool'):
            self.tm5.PointDepartures()

        # Run the adjoint model to calculate H^T R^{-1} (M(x0,c) - y)
        self.tm5.RunBackward()

        # Adjoint preconditioning
        self.tm5.CalculateGradient(add_bg=False)
        # At this point, self.tm5.adjoint_state_preco is L^T H^T R^{-1} (M(x0,c) - y)

        self.tm5.save_limited()

    def Calculate_poste(self):
        # The gradient from the last adjoint run has been calculated, and at this point self.tm5.adjoint_state_preco = L^T H^T R^{-1} (M(x0,c) - y)
        # First, restore parts of TM5 that are needed.
        self.tm5.load(cleanup=False)

        # Calculate the update vector. Normally we would just read V and lambda, and calculate the update, but we run
        # out of memory doing that for large V and lambda. So we need to read and apply iteration by iteration.
        save_file = os.path.join(self.output_dir, 'relevant_matrices.nc')
        with Timer("calculation of posterior state") as time_svd:
            with my_Dataset(save_file, 'r') as fid:
                n_state, n_iter = fid.variables['V'].shape
                update_vec = np.zeros(n_state, np.float64)
                Lambda = fid.variables['Lambda'][:]
                for i in range(n_iter):
                    with Timer('adding correction from eigenvector %3i to state vector'%(i+1)) as time_veci:
                        Vi = fid.variables['V'][:,i]
                        beta = np.dot(Vi, self.tm5.adjoint_state_preco)
                        update_vec = update_vec + beta * Vi/(1.0+Lambda[i])

        # The posterior state is x0 - L update_vec (notice the minus sign)
        self.tm5.state_preco = -update_vec
        self.tm5.StoreToStateFile(self.EmisFile, self.IniFile, self.ParamFile, add_prior=True)

        # write a file to denote success
        ok_file = os.path.join(self.output_dir, 'update.ok')
        with open(ok_file, 'w') as fid:
            fid.write('ok\n')
