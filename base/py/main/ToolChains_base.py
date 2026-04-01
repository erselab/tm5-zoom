#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import logging
logging.basicConfig(datefmt='%d %b %Y %H:%M:%S', format='%(asctime)s [%(levelname)s] %(message)s', level=logging.INFO)

import os, glob, pickle
from Utilities import *
import numpy as np
from datetime import datetime
from copy import deepcopy

from Precon import Precon
from RunTM5 import RunTM5
#from PointObs_base import Adjoint_dep
from PointObs_base import PointObs
from Satellite_base import ApplySatelliteObs
from helper_functions import my_Dataset, Timer

class GradientTest(object):
    """
    This class defines a set of methods for performing gradient tests.
    """
    def __init__(self, StartTime, EndTime, subdir_tag='', resume=False):
        self.StartTime = datetime(*StartTime)
        self.EndTime = datetime(*EndTime)
        self.subdir_tag = subdir_tag
        self.rcf = rc.RcFile(os.environ['pyshell.rc'])
        output_dir = self.rcf.get('output.dir')
        self.output_dir = self.putDateString(output_dir, False)
        # Monte Carlo estimation of posterior covariance or not?
        self.optim_mc = self.rcf.get('my.optimizer.class') in ['conGrad_MC', 'm1qn3_MC']
        if resume:
            self.load()
            logging.debug("Loading previously saved GradientTest data")
            print('loaded state')
        else:
            self.StoreErrors = False

    def putDateString(self, input_string, file=True):
        output_string = input_string
        for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
            for i, t in zip([1,2], [self.StartTime, self.EndTime]):
                rep_string = '<%1s%1i>'%(atom, i)
                form_string = '%%%1s'%atom
                output_string = output_string.replace(rep_string, t.strftime(form_string))
        # Now add the subdir_tag
        if file:
            dirname, filename = os.path.split(output_string)
            output_string = os.path.join(dirname, self.subdir_tag, filename)
        else:
            output_string = os.path.join(output_string, self.subdir_tag)
        return output_string

    def GradTest_init(self, init_condition):
        self.logFile = 'gradient_test.log'
        self.tm5 = RunTM5(self.StartTime.timetuple()[:6], self.EndTime.timetuple()[:6], subdir_tag=self.subdir_tag)
        # Clean up the old ajoint states
        self.tm5.cleanUpOldAdjoint()
        # decide whether storing and restoring errors is necessary
        self.StoreErrors = self.checkErrorStorage()
        self.tm5.SetupEmissions()
        if self.tm5.Optim_dict['parameters']:
            self.tm5.ReadPriorBiasParameters() # needed for making the precon object
        # Create the preconditioner
        self.tm5.makePrecon()
        # read the prior state
        self.ModifyPriorState('read')
        # Create a random state in preco-space, or a vector of ones for reproducibility
        if init_condition == 'ones':
            self.x0 = np.ones_like(self.tm5.state_prior_model)
        elif init_condition == 'zeros':
            self.x0 = np.zeros_like(self.tm5.state_prior_model)
        elif init_condition == 'random':
            self.x0 = np.random.standard_normal(self.tm5.state_prior_model.shape)
        else:
            sys.stderr.write('Invalid starting point specified for gradient test')
            sys.exit(31)

        # If we're testing the MC inversion, then we need to regularise towards a random prior, not a prior of zeros
        # However, the gradient will still be evaluated around self.x0, which will be different from the prior
        if self.optim_mc:
            self.tm5.state_prior_preco = np.random.standard_normal(self.x0.shape)

        self.tm5.state_preco = self.x0
        self.iter = 0

    def GradTest_dep(self):
        # store the model representation errors and set up observation objects depending on whether
        # we have, for example, satellite measurements
        if self.iter == 0:
            self.RepresentationErrors('store')
            # if we're testing the mc setup, perturb the observations
            if self.optim_mc:
                self.tm5.CreateMeasurementPerturbations()
        else:
            self.RepresentationErrors('restore')
        # create the departures
        self.ApplyObservations()
        # calculate the initial cost
        self.CalculateCosts()

    def GradTest_fwd(self):
        # store the emissions
        self.ModifyPriorState('write')
        self.tm5.RunForward()

    def GradTest_adj(self):
        self.tm5.RunBackward()

    def GradTest_init_after_adj(self):
        # Steps to do after the adjoint run and before entering the loop
        self.J_0 = self.J_tot
        # read the gradient
        self.tm5.CalculateGradient()
        self.DJ1 = self.tm5.adj_state_norm_preco**2
        self.alpha = 0.0
        self.DJ2 = 0.0
        # now open a log file for writing
        self.log_file_name = os.path.join(self.tm5.output_dir, self.logFile)
        checkDir(self.log_file_name)
        with open(self.log_file_name, 'w') as log_fid:
            log_fid.write('alpha'.rjust(8) + 'J_bg'.rjust(16) + 'J_obs'.rjust(16) + 'J_tot'.rjust(16) + 'DJ1'.rjust(16)
                + 'DJ2'.rjust(16) + 'DJ2/DJ1'.rjust(16) + '1-DJ2/DJ1'.rjust(16) + "\n")
            log_fid.write("%8.3g"%self.alpha + "%16.8e"%(0.5*sum(self.tm5.state_preco**2)) + "%16.8e"%self.J_obs +
                "%16.8e"%self.J_tot + "%16.8e"%self.DJ1 + "%16.8e"%self.DJ2 + "%16.8g"%(self.DJ2/self.DJ1) +
                "%16.8e"%(1.-self.DJ2/self.DJ1)+ "\n")
        # deviate from the initial point
        self.iter = 1
        self.alpha = self.rcf.get('optimize.alpha.start', 'float')
        self.alpha_step = self.rcf.get('optimize.alpha.decrement', 'float')
        self.alpha_min = self.rcf.get('optimize.alpha.minimum', 'float')
        self.converged = False # Did the gradient test succeed?
        self.finished = False # Should we keep looping?
        # If we're only calculating the background gradient, print some debug stuff
        self.print_debug = not (self.rcf.get('adjoint.input.satellite', 'bool') or self.rcf.get('adjoint.input.point', 'bool'))
        if self.print_debug:
            self.n_state = len(self.x0)

    def calculate_convergence(self):
        self.DJ2 = (self.J_0-self.J_tot)/self.alpha
        if self.print_debug:
            self.printDebugInfo(self.alpha, self.J_0, self.DJ1, self.DJ2)
        with open(self.log_file_name, 'a') as log_fid:
            log_fid.write("%8.3g"%self.alpha + "%16.8e"%(0.5*sum(self.tm5.state_preco**2)) + "%16.8e"%self.J_obs +
                "%16.8e"%self.J_tot + "%16.8e"%self.DJ1 + "%16.8e"%self.DJ2 + "%16.8g"%(self.DJ2/self.DJ1) +
                "%16.8e"%(1.-self.DJ2/self.DJ1)+ "\n")
        if self.iter != 1:
            if abs(1. - self.DJ2/self.DJ1) > abs(1. - self.old_ratio) and abs(1. - self.old_ratio) < 1.e-4 :
                self.converged = True
                self.finished = True
        else:
            self.old_ratio = self.DJ2/self.DJ1
        self.old_ratio = self.DJ2/self.DJ1
        self.iter += 1
        self.alpha = self.alpha * self.alpha_step
        if self.alpha < self.alpha_min:
            self.finished = True

    def GradTest_step(self):
        self.tm5.state_preco = self.x0 - self.alpha*self.tm5.adjoint_state_preco
        self.GradTest_fwd()
        self.calculate_convergence()

    def __call__(self, init_condition='ones'):
        # now get down to the serious business of creating initial error estimates, etc.
        self.GradTest_init(init_condition)
        self.GradTest_fwd() # run the model once forward
        self.GradTest_dep() # calculate departures
        self.GradTest_adj() # run the adjoint model once
        self.GradTest_init_after_adj() # this is where self.converged and self.finished are first set
        while not self.finished:
            # self.GradTest_step()
            self.tm5.state_preco = self.x0 - self.alpha*self.tm5.adjoint_state_preco
            self.GradTest_fwd()
            self.GradTest_dep()
            self.calculate_convergence()
        if self.converged:
            sys.stderr.write("Gradient test finished successfully\n")
        else:
            sys.stderr.write("Gradient test ended in vain\n")

    def printDebugInfo(self, alpha, J_0, DJ1, DJ2):
        write_line = "DEBUG :: n_state = %i, alpha = %.8g\n"%(self.n_state, alpha)
        # J_0 = n_state/2
        expec = self.n_state/2.0
        actual = J_0
        write_line += "DEBUG :: J_0 = %.8g, expected = %.8g, difference = %.8g\n"%(actual, expec, actual-expec)
        # DJ1 = n_state
        expec = self.n_state
        actual = DJ1
        write_line += "DEBUG :: DJ1 = %.8g, expected = %.8g, difference = %.8g\n"%(actual, expec, actual-expec)
        # x = x_0 - \alpha g_0 = (1-\alpha, 1-\alpha, ...)
        expec = self.n_state * (1.0 - alpha)
        actual = sum(self.tm5.state_preco)
        write_line += "DEBUG :: sum(x) = %.8g, expected = %.8g, difference = %.8g\n"%(actual, expec, actual-expec)
        expec = 0.0
        actual = abs(self.tm5.state_preco - (1.0-alpha)).max()
        write_line += "DEBUG :: max(abs(x-(1-alpha))) = %.8g, expected = %.8g, difference = %.8g\n"%(actual, expec, actual-expec)
        # g = (1, 1, 1, ...)
        expec = 0.0
        actual = abs(1.0 - self.tm5.adjoint_state_preco).max()
        write_line += "DEBUG :: max(abs(g-1)) = %.8g, expected = %.8g, difference = %.8g\n"%(actual, expec, actual-expec)
        # J_tot = J_bg = (n_state/2)*(1-alpha)**2
        expec = 0.5*self.n_state*(1.0-alpha)**2
        actual = self.J_tot
        write_line += "DEBUG :: J(alpha) = %.8g, expected = %.8g, difference = %.8g\n"%(actual, expec, actual-expec)
        # DJ2 = n_state * (1-alpha/2)
        expec = self.n_state * (1.0 - 0.5*alpha)
        actual = DJ2
        write_line += "DEBUG :: DJ2 = %.8g, expected = %.8g, difference = %.8g\n"%(actual, expec, actual-expec)
        # 1-DJ2/DJ1 = alpha/2
        expec = 0.5*alpha
        actual = 1.0-(DJ2/DJ1)
        write_line += "DEBUG :: 1-DJ2/DJ1 = %.8g, expected = %.8g, difference = %.8g\n"%(actual, expec, actual-expec)
        sys.stderr.write(write_line+'\n')
        sys.stderr.flush()

    def ModifyPriorState(self, action):
        emis_init = self.tm5.emission_file_name if self.tm5.Optim_dict['emission'] else None
        iniconc_init = 'NotDoneYet.txt' if self.tm5.Optim_dict['iniconc'] else None
        if action == 'read':
            param_init = self.rcf.get('parameter.apri.filename') if self.tm5.Optim_dict['parameters'] else None
            self.tm5.ReadPriorState(iniconc_init,param_init)
        elif action == 'write':
            param_init = os.path.join(self.tm5.output_dir, self.rcf.get('parameter.scratch.filename')) if self.tm5.Optim_dict['parameters'] else None
            self.tm5.StoreToStateFile(emis_init,iniconc_init,param_init)

    def InitiateObservations(self):
        if self.rcf.get('adjoint.input.satellite', 'bool'):
            self.sat = ApplySatelliteObs(self.tm5)
        if self.rcf.get('adjoint.input.point', 'bool'):
            self.point = PointObs(self.tm5)

    def ApplyObservations(self):
        if self.rcf.get('adjoint.input.satellite', 'bool'):
            self.tm5.SatDepartures()
        if self.rcf.get('adjoint.input.point', 'bool'):
            self.tm5.PointDepartures()

    def RepresentationErrors(self, mode):
        if mode == 'store':
            if self.StoreErrors:
                self.tm5.StoreModelReprErrors()
                if self.optim_mc:
                    self.tm5.CreateMeasurementPerturbations()
        elif mode == 'restore':
            if self.StoreErrors:
                self.tm5.RestoreModelReprErrors()

    def CalculateCosts(self):
        self.J_tot = self.tm5.CalculateCosts()
        self.J_obs = self.tm5.J_obs
        self.J_bg = self.tm5.J_bg

    def checkErrorStorage(self):
        return self.rcf.get('adjoint.input.point', 'bool') or self.rcf.get('adjoint.input.satellite', 'bool')

    def save(self):
        with Timer('saving GradientTest object') as t_save:
            state_dir = os.path.join(self.output_dir, 'state')
            # if the 'state' folder does not exist, create it
            if not os.path.isdir(state_dir):
                os.makedirs(state_dir)

            file_name = os.path.join(state_dir, 'GradientTest.state')
            if os.path.exists(file_name):
                os.remove(file_name)

            # Do not dump the entire self.__dict__ at once, that creates problems loading when it's really large
            with open(file_name, 'wb') as fid:
                for k, v in self.__dict__.items():

                    if isinstance(v, RunTM5):
                        v.save()

                    # If v is a numpy array, save it as an npy file
                    elif isinstance(v, np.ndarray):
                        fname = os.path.join(state_dir, 'gradienttest_%s.npy'%k)
                        np.save(fname, v)

                    # save the rc keys in a separate file
                    elif isinstance(v, rc.RcFile):
                        state_file = os.path.join(state_dir, 'gradienttest_%s.rc'%k)
                        v.WriteFile(state_file)

                    # Otherwise, pickle it and save it
                    else:
                        pickle.dump((k, v), fid, pickle.HIGHEST_PROTOCOL)

    def save_convergence(self):
        # Save the convergence status to a file in the output dir
        state_dir = os.path.join(self.output_dir, 'state')
        if not os.path.isdir(state_dir):
            os.makedirs(state_dir)
        converged_rc = os.path.join(state_dir, 'gradtest.state')
        with open(converged_rc, 'a'):
            os.utime(converged_rc, None)
        conv_rc = rc.RcFile(converged_rc)
        conv_rc.replace_add('converged', self.converged)
        conv_rc.replace_add('finished', self.finished)
        conv_rc.WriteFile(converged_rc)

    def load(self, cleanup=True, **kwargs):
        with Timer('loading GradientTest object') as t_load:
            state_dir = os.path.join(self.output_dir, 'state')

            file_name = os.path.join(state_dir, 'GradientTest.state')
            if not os.path.exists(file_name):
                logging.error('%s not found'%file_name)
                sys.exit()

            # Load the simple, pickled things first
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

            # Load the npy files
            npy_files = glob.glob(os.path.join(state_dir, 'gradienttest_*.npy'))
            for file_name in npy_files:
                base_name = os.path.basename(file_name)
                obj_name = os.path.splitext(base_name)[0].split('_', 1)[1]
                setattr(self, obj_name, np.load(file_name))
                # Delete the npy file
                if cleanup:
                    os.remove(file_name)

            # Load the rc files
            rc_files = glob.glob(os.path.join(state_dir, 'gradienttest_*.rc'))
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
            self.tm5 = RunTM5(self.StartTime.timetuple()[:6], self.EndTime.timetuple()[:6], subdir_tag=self.subdir_tag)
            self.tm5.load(cleanup=cleanup, **kwargs)

        if 'refresh_rc' in kwargs and kwargs['refresh_rc']:
            self.rcf = rc.RcFile(os.environ['pyshell.rc'])

    def load_convergence(self):
        # Load the convergence status from a previously saved file
        state_dir = os.path.join(self.output_dir, 'state')
        converged_rc = os.path.join(state_dir, 'gradtest.state')
        with open(converged_rc, 'a'):
            os.utime(converged_rc, None)
        conv_rc = rc.RcFile(converged_rc)
        self.converged = conv_rc.get('converged', 'bool', default=False)
        self.finished = conv_rc.get('finished', 'bool', default=False)

class AdjointTest_model(object):
    """
    Perform an adjoint test. An adjoint test verifies the equality (y, Hx) = (x, H^T y), where H and H^T are the forward and
    adjoint transport operators. To do this, we start from a random emission vector x and a random set of observations points
    where the model is to be sampled. Then in the track file, the set of points given by 'mixing_ratio' constitutes the vector
    Hx. Then, we construct a set of random measurements y, of the same length and structure as Hx, call them y. The inner
    product of y with Hx is the LHS. To get the RHS, we feed those random measurements y as forcings (the variable 'forcing'
    in the point departures file) to the adjoint transport model H^T. This results in an adjoint flux vector H^T y. The inner
    product of this with the previous random flux vector x gives us the RHS.
    """
    def __init__(self, StartTime, EndTime, subdir_tag='', resume=False):
        if resume:
            self.load()
            logging.debug("Loading previously saved AdjointTest data")
            print('loaded state')
        else:
            self.StartTime = datetime(*StartTime)
            self.EndTime = datetime(*EndTime)
            self.subdir_tag = subdir_tag
            self.rcf = rc.RcFile(os.environ['pyshell.rc'])
            output_dir = self.rcf.get('output.dir')
            self.output_dir = self.putDateString(output_dir, False)
            # How many times to repeat the test?
            self.repeat_cycles = self.rcf.get('repeat.adjoint.test', 'int', default=10)
            # What sampling methods to test?
            self.test_point = self.rcf.get('adjoint.input.point', 'bool')
            self.test_satellite = self.rcf.get('adjoint.input.satellite', 'bool')

    def __call__(self):
        self.AdjTest_init()
        for i in range(self.repeat_cycles):
            # Create random observations
            self.AdjTest_setup()
            # Run the model forward once with random flux
            self.AdjTest_fwd()
            # Store the random flux
            self.x1 = deepcopy(self.tm5.Emission)
            # And the resulting modeled mixing ratios
            self.y1 = self.readModelVector()
            # Now run the model forward with a different random flux
            self.AdjTest_fwd()
            # And store it as well
            self.x2 = deepcopy(self.tm5.Emission)
            # As well as the modeled mixing ratios
            self.y2 = self.readModelVector()
            # Create the departure files
            self.ApplyObservations()
            # Then overwrite them with random departures
            self.writeRandomDepartures()
            # And run the adjoint model on those departures
            self.AdjTest_adj()
            # Read the adjoint emissions from that adjoint run
            self.readAdjEmis()
            # Finally, calculate the two different inner products
            self.Calculate()

    def Calculate(self):
        """
        Test whether d^T (y1-y2) = (x1-x2)^T H^T d
        """
        LHS = 0.0
        for instr, instr_data in self.y1.items():
            for p_tuple, p_data in instr_data.items():
                for region, region_data in p_data.items():
                    for tracer, tracer_data in region_data.items():
                        d = self.rand_deps[instr][p_tuple][region][tracer]
                        dy = self.y1[instr][p_tuple][region][tracer] - self.y2[instr][p_tuple][region][tracer]
                        LHS = LHS + np.sum(d*dy)

        RHS = 0.0
        for region in self.x1['regions']:
            for tracer in self.x1[region]['tracers']:
                for category in self.x1[region][tracer]['categories']:
                    HTd = self.HTd[region][tracer][category]['emission_data']
                    dx = self.x1[region][tracer][category]['emission_data'] - self.x2[region][tracer][category]['emission_data']
                    RHS = RHS + np.sum(dx*HTd)

        print_line = 'LHS = %16.8e, RHS = %16.8e, relative difference = %16.8e\n'%(LHS, RHS, 2*(LHS-RHS)/(LHS+RHS))
        with open(self.logFile, 'a') as fid:
            fid.write(print_line)

        # Also print the result to the standard output
        sys.stderr.write(print_line)

    def readModelVector(self):
        """
        After running a forward model, read the modeled concentrations as a dictionary
        """
        ret_dict = {}

        if self.test_point:
            ret_dict['point'] = {}
            dp = PointObs(self.tm5)
            for p_tuple in dp.months:
                track_file = dp.getTrackFileName(p_tuple)
                if not os.path.exists(track_file):
                    continue
                with my_Dataset(track_file, 'r') as fid:
                    ret_dict['point'][p_tuple] = dict.fromkeys(list(fid.groups.keys())) # regions as keys
                    for region, region_data in fid.groups.items():
                        ret_dict['point'][p_tuple][region] = dict.fromkeys(list(region_data.groups.keys())) # tracers as keys
                        for tracer, tracer_data in region_data.groups.items():
                            ret_dict['point'][p_tuple][region][tracer] = tracer_data.variables['mixing_ratio'][:]

        if self.test_satellite:
            ret_dict['sat'] = {}
            dp = ApplySatelliteObs(self.tm5)
            for p_tuple in dp.months:
                if not dp.monthFileExists[p_tuple]:
                    continue
                track_file = dp.getTrackfileName(p_tuple)
                with my_Dataset(track_file, 'r') as fid:
                    ret_dict['sat'][p_tuple] = dict.fromkeys(list(fid.groups.keys())) # regions as keys
                    for region, region_data in fid.groups.items():
                        ret_dict['sat'][p_tuple][region] = dict.fromkeys(list(region_data.groups.keys())) # tracers as keys
                        for tracer, tracer_data in region_data.groups.items():
                            ret_dict['sat'][p_tuple][region][tracer] = tracer_data.variables['profiles'][:] # n_obs x n_lev

        return ret_dict

    def readAdjEmis(self):
        adj_emis_file = os.path.join(self.output_dir, 'adj_emissions.nc4')
        self.HTd = deepcopy(self.x1)
        with my_Dataset(adj_emis_file, 'r') as fid:
            for region in self.x1['regions']:
                for tracer in self.x1[region]['tracers']:
                    for category in self.x1[region][tracer]['categories']:
                        self.HTd[region][tracer][category]['emission_data'][:] = fid.groups[region].groups[tracer].groups[category].variables['adj_emis'][:]

    def writeRandomDepartures(self):
        """
        Create a vector of random departures, and write those to the departure files
        """
        # First make the random departures
        self.rand_deps = deepcopy(self.y1) # self.y1 are the modeled concentrations

        for instr_type, instr_data in self.rand_deps.items(): # instr_type is 'point' or 'sat'
            for p_tuple, p_data in instr_data.items():
                for region, region_data in p_data.items():
                    for tracer, tracer_data in region_data.items():
                        dep_shape = tracer_data.shape
                        self.rand_deps[instr_type][p_tuple][region][tracer] = np.random.standard_normal(dep_shape)

        # Now write them to file
        if self.test_point:
            dp = PointObs(self.tm5)
            for p_tuple in self.rand_deps['point'].keys():
                dep_file = dp.getMismatchFileName(p_tuple)
                with my_Dataset(dep_file, 'a') as fid:
                    for region, region_data in self.rand_deps['point'][p_tuple].items():
                        for tracer, tracer_data in region_data.items():
                            if np.size(tracer_data) > 0:
                                fid.groups[region].groups[tracer].variables['forcing'][:] = tracer_data

        if self.test_satellite:
            dp = ApplySatelliteObs(self.tm5)
            for p_tuple in self.rand_deps['sat'].keys():
                dep_file = dp.getDepartureFileName(p_tuple)
                with my_Dataset(dep_file, 'a') as fid:
                    for region, region_data in self.rand_deps['sat'][p_tuple].items():
                        for tracer, tracer_data in region_data.items():
                            if np.size(tracer_data) > 0:
                                fid.groups[region].groups[tracer].variables['departures'][:] = tracer_data

        logging.debug("Random departures written")

    def AdjTest_init(self):
        self.logFile = os.path.join(self.output_dir, 'adjoint_test.log')
        if os.path.exists(self.logFile):
            os.remove(self.logFile)
        # Instantiate a RunTM5 object
        self.tm5 = RunTM5(self.StartTime.timetuple()[:6], self.EndTime.timetuple()[:6], subdir_tag=self.subdir_tag)
        logging.debug("Instantiated a RunTM5 object")

    def testPointSampling(self, strategy=4):
        # Change the sampling strategy of point observations to arbitrary window lengths, makes the adjoint test harder
        point_input_dir = self.rcf.get('output.point.input.dir')
        point_files = glob.glob(os.path.join(point_input_dir, 'point_input*.nc4'))
        tracer_names = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
        for point_file in point_files:
            with my_Dataset(point_file, 'a') as fid:
                for tracer in tracer_names:
                    if not tracer in fid.groups:
                        continue

                    fid.groups[tracer].variables['sampling_strategy'][:] = strategy

                    if 'time_window_length' in fid.groups[tracer].variables:
                        tw_var = fid.groups[tracer].variables['time_window_length']
                    else:
                        tw_var = fid.groups[tracer].createVariable('time_window_length', int32, ('id',))

                    id = len(fid.groups[tracer].dimensions['id'])
                    tw_var[:] = np.random.random_integers(900, 86400, size=id)

    def AdjTest_setup(self):
        # Create a random set of sampling points
        if self.test_point:
            self.tm5.SetupPointObservations()
            #self.testPointSampling(4) # enable this if you want to really test the time-weighted sampling of point samples
            logging.debug("Point observations created")
        if self.test_satellite:
            self.tm5.SetupSatObservations()
            logging.debug("Satellite observations created")

    def AdjTest_fwd(self):
        # Create a random flux field
        self.tm5.SetupEmissions(randomize=True)
        logging.debug("Random emissions written")
        # Run the model forward with random fluxes and random sampling points
        self.tm5.RunForward()
        logging.debug("Forward run with random emissions completed")

    def AdjTest_adj(self):
        # Run the model backward with random forcing
        self.tm5.RunBackward()
        logging.debug("Adjoint run completed")

    def ApplyObservations(self):
        if self.test_satellite:
            self.tm5.SatDepartures()
        if self.test_point:
            self.tm5.PointDepartures()
        logging.debug("Departures from observations calculated")

    def putDateString(self, input_string, file=True):
        output_string = input_string
        for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
            for i, t in zip([1,2], [self.StartTime, self.EndTime]):
                rep_string = '<%1s%1i>'%(atom, i)
                form_string = '%%%1s'%atom
                output_string = output_string.replace(rep_string, t.strftime(form_string))
        # Now add the subdir_tag
        if file:
            dirname, filename = os.path.split(output_string)
            output_string = os.path.join(dirname, self.subdir_tag, filename)
        else:
            output_string = os.path.join(output_string, self.subdir_tag)
        return output_string

class AdjointTest_preco(AdjointTest_model):

    def __call__(self):
        self.AdjTest_init()
        for i in range(self.repeat_cycles):
            # Create random observations
            self.AdjTest_setup()
            # Run the model forward once with random flux
            self.x1 = np.random.standard_normal(self.tm5.state_preco.shape)
            self.tm5.state_preco = self.x1
            self.AdjTest_fwd()
            # Store the resulting modeled mixing ratios
            self.y1 = self.readModelVector()
            # Now run the model forward with a different random flux
            self.x2 = np.random.standard_normal(self.tm5.state_preco.shape)
            self.tm5.state_preco = self.x2
            self.AdjTest_fwd()
            # Store this modeled mixing ratio set as well
            self.y2 = self.readModelVector()
            # Create the departure files
            self.ApplyObservations()
            # Then overwrite them with random departures
            self.writeRandomDepartures()
            # And run the adjoint model on those departures
            self.AdjTest_adj()
            # Finally, calculate the two different inner products
            self.Calculate()

    def AdjTest_init(self):
        self.logFile = os.path.join(self.output_dir, 'adjoint_test.log')
        if os.path.exists(self.logFile):
            os.remove(self.logFile)
        # Instantiate a RunTM5 object
        self.tm5 = RunTM5(self.StartTime.timetuple()[:6], self.EndTime.timetuple()[:6], subdir_tag=self.subdir_tag)
        # Set up the prior emissions, just for the shape and for precon
        self.tm5.SetupEmissions()
        # And a preconditioner
        self.tm5.preco = Precon(self.tm5)
        # Read the emission values in, just to get the size
        self.ModifyPriorState('read')

    def AdjTest_fwd(self):
        self.ModifyPriorState('write')
        # Now run the forward model
        self.tm5.RunForward()

    def AdjTest_adj(self):
        # Run the model backward with random forcing
        self.tm5.RunBackward()
        # Read the gradient and convert it to preco space
        self.tm5.CalculateGradient(add_bg=False)
        self.HTd = self.tm5.adjoint_state_preco

    def Calculate(self):
        """
        Test whether d^T (y1-y2) = (x1-x2)^T H^T d, where x1, x1 and H^T d are in preco space
        """
        LHS = 0.0
        for instr, instr_data in self.y1.items():
            for p_tuple, p_data in instr_data.items():
                for region, region_data in p_data.items():
                    for tracer, tracer_data in region_data.items():
                        d = self.rand_deps[instr][p_tuple][region][tracer]
                        dy = self.y1[instr][p_tuple][region][tracer] - self.y2[instr][p_tuple][region][tracer]
                        LHS = LHS + np.sum(d*dy)

        RHS = 0.0
        dx = self.x1 - self.x2
        RHS = np.sum(dx*self.HTd)

        print_line = 'LHS = %16.8e, RHS = %16.8e, relative difference = %16.8e\n'%(LHS, RHS, 2*(LHS-RHS)/(LHS+RHS))
        with open(self.logFile, 'a') as fid:
            fid.write(print_line)
        sys.stdout.write(print_line)

    def ModifyPriorState(self, action):
        emis_init = self.tm5.emission_file_name if self.tm5.Optim_dict['emission'] else None
        iniconc_init = 'NotDoneYet.txt' if self.tm5.Optim_dict['iniconc'] else None
        if action == 'read':
            param_init = self.rcf.get('parameter.apri.filename') if self.tm5.Optim_dict['parameters'] else None
            self.tm5.ReadPriorState(iniconc_init,param_init)
        elif action == 'write':
            param_init = os.path.join(self.tm5.output_dir, self.rcf.get('parameter.scratch.filename')) if self.tm5.Optim_dict['parameters'] else None
            self.tm5.StoreToStateFile(emis_init,iniconc_init,param_init)
