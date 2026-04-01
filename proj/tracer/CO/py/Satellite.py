#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import re, os, rc
from dateutil.relativedelta import relativedelta
import numpy as np
from datetime import datetime
from collections import OrderedDict
from interpol import interpol_grid
from averaging_kernels import iasi, mopitt
from tm5_utils import interpolate_fields

from Satellite_base import ApplySatelliteObs, Multi_Sat_per_Tracer
from helper_functions import my_Dataset

class MOPITT(ApplySatelliteObs):

    def __init__(self, *args):
        super(MOPITT, self).__init__(*args)
        self.at = self.AT
        self.bt = self.BT
        self.tracer = 'CO'
        self.obs_error_only = self.rcf.get('satellite.CO.MOPITT.only.obs.error', 'bool')
        self.instr_num = self.rcf.get('CO.MOPITT.instrument.group', 'int')

    def MapAveragingKernel(self):
        obs_indices = np.arange(self.n_obs)
        return self.ApplyAllAveragingKernel(obs_indices)

    def ApplyAllAveragingKernel(self, obs_indices):
        model_profile = self.profiles[obs_indices]
        model_tc_err = self.modeled_column_avg_err[obs_indices]
        model_psurf = self.psurf_model[obs_indices]

        model_plevs = np.zeros((len(obs_indices), len(self.at)), np.float64)
        for i, ps in enumerate(model_psurf):
            model_plevs[i] = self.at + self.bt*ps

        input_idx = self.ind[obs_indices]
        instr_idx = self.instr_ind[obs_indices]
        instrument = self.instrument[input_idx]

        # Check that all obs belong to the same instrument
        if np.ptp(instrument) > 0.5:
            raise RuntimeError('This routine cannot handle multiple instruments')
        else:
            instrument = instrument[0]

        if instrument != self.instr_num:
            raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        measured_col = self.input_vars[instrument]['column_mixing'][instr_idx]
        sigma_obs = self.input_vars[instrument]['sigma_column_mixing'][instr_idx]

        # Should we assimilate MOPITT CO?
        assimilate = self.rcf.get('CO.satellite.assimilate.MOPITT', 'bool', default=True)
        if not assimilate:
            unassim_mdm = self.rcf.get('CO.satellite.unassimilate.mdm.MOPITT', 'float')
            sigma_obs = unassim_mdm * np.ones_like(sigma_obs)

        plevs_sat = self.input_vars[instrument]['pressure_levels'][instr_idx]
        ak = self.input_vars[instrument]['ak'][instr_idx]
        prior_prof = self.input_vars[instrument]['prior'][instr_idx]
        valid_layers = self.input_vars[instrument]['valid_layers'][instr_idx]

        if not self.obs_error_only:
            sigma_obs = np.sqrt(sigma_obs**2 + model_tc_err**2)

        self.J_obs_satellite, departures, mismatches, valid_deps = mopitt.applyaveragingkernel(
            model_profile, model_plevs, measured_col, sigma_obs, plevs_sat, valid_layers, prior_prof, ak
            )

        # # debug
        # dep_invalid = np.any(np.isnan(departures), axis=1)
        # if np.any(dep_invalid):
            # idx = np.where(dep_invalid)[0]
            # for i in idx:
                # print 'model profile = ', model_profile[i]
                # print 'model plevs = ', model_plevs[i]
                # print 'measured col = ', measured_col[i]
                # print 'sigma obs = ', sigma_obs[i]
                # print 'sat plevs = ', plevs_sat[i]
                # print 'valid layers = ', valid_layers[i]
                # print 'prior profile = ', prior_prof[i]
                # print 'averaging kernel = ', ak[i]
        # # end debug

        self.departures[obs_indices,:] = departures

        self.mismatches['input_index'].extend(input_idx)
        self.mismatches['modeled_column'].extend(mismatches[:,0])
        self.mismatches['measured_column'].extend(mismatches[:,1])
        self.mismatches['sigma_column'].extend(mismatches[:,2])
        self.mismatches['track_index'].extend(obs_indices)
        self.mismatches['instrument_index'].extend(instr_idx)
        self.mismatches['bias_correction'].extend(np.zeros(len(obs_indices), np.float64))
        del mismatches

        return valid_deps

    #def applySatelliteObs(self, ymd):
        #if not self.monthFileExists[ymd]:
            #if self.split_period == 'm':
                #dummy_date = datetime(ymd[0], ymd[1], 1)
                #sys.stderr.write(dummy_date.strftime("No track file for %b %Y\n"))
            #elif self.split_period == 'd':
                #dummy_date = datetime(ymd[0], ymd[1], ymd[2])
                #sys.stderr.write(dummy_date.strftime("No track file for %e %b %Y\n"))
            ## Set the number of observations to zero
            #for region in self.region_names:
                #self.SatDepartures[ymd][region][self.tracer]['n_obs'] = 0
                #self.SatDepartures[ymd][region][self.tracer]['J_obs_satellite'] = np.zeros(1, float64)
            #return
        #self.OpenInputFile(ymd)
        #fname   = self.getTrackfileName(ymd)
        #for region in self.region_names:
            #self.OpenSatelliteTrackFile(fname,region)
            #self.SatDepartures[ymd][region][self.tracer]['n_obs'] = self.n_obs
            #if self.n_obs == 0:
                #print 'No observations for region ', region, ' for tracer ', self.tracer
            #else:
                ## Create sigma_obs based on whether we want to add the model representation error or not
                #if self.obs_error_only:
                    #sigma_obs = self.input_vars[self.instr_num]['sigma_column_mixing']
                #else:
                    #sigma_obs = np.sqrt(self.input_vars[self.instr_num]['sigma_column_mixing']**2 + self.sigma_modeled_total_col**2)

                #measured_col = self.input_vars[self.instr_num]['column_mixing'][self.ind]
                #plevs_sat = self.input_vars[self.instr_num]['pressure_levels'][self.ind]
                #valid_layers = self.input_vars[self.instr_num]['valid_layers'][self.ind]
                #prior_prof = self.input_vars[self.instr_num]['prior'][self.ind]
                #ak = self.input_vars[self.instr_num]['ak'][self.ind]

                #J_obs_satellite, self.departures, self.mismatches, self.valid_deps = mopitt.applyaveragingkernel(
                    #self.profiles, self.plevs_model, measured_col, sigma_obs, plevs_sat, valid_layers, prior_prof, ak
                    #)
                #self.checkDepartures(region, ymd)

                ## Write departures for this region to structure
                #self.SatDepartures[ymd][region][self.tracer]['dimensions'] = {'n_obs': self.n_obs, 'n_lev': self.n_lev}
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes'] = OrderedDict()

                #self.SatDepartures[ymd][region][self.tracer]['J_obs_satellite'] = array([J_obs_satellite], float64)
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['J_obs_satellite'] = ('nJ',)

                #self.SatDepartures[ymd][region][self.tracer]['valid_departure'] = int8(self.valid_deps)
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['valid_departure'] = ('n_obs',)

                #self.SatDepartures[ymd][region][self.tracer]['input_index'] = int32(self.ind)
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['input_index'] = ('n_obs',)

                #self.SatDepartures[ymd][region][self.tracer]['modeled_column'] = float64(self.mismatches[:,0])
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['modeled_column'] = ('n_obs',)

                #self.SatDepartures[ymd][region][self.tracer]['measured_column'] = float64(self.mismatches[:,1])
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['measured_column'] = ('n_obs',)

                #self.SatDepartures[ymd][region][self.tracer]['sigma_column'] = float64(sqrt(self.mismatches[:,2]))
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['sigma_column'] = ('n_obs',)

                #if not self.obs_error_only:
                    ## Store the individual error components for reference
                    #self.SatDepartures[ymd][region][self.tracer]['sigma_column_meas'] = float64(self.sigma_measured_total_col)
                    #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['sigma_column_meas'] = ('n_obs',)

                    #self.SatDepartures[ymd][region][self.tracer]['sigma_column_model'] = float64(self.sigma_modeled_total_col)
                    #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['sigma_column_model'] = ('n_obs',)

                #self.SatDepartures[ymd][region][self.tracer]['departures'] = self.departures
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['departures'] = ('n_obs', 'n_lev')

                ## write variables from the input file
                #self.SatDepartures[ymd][region][self.tracer]['idate'] = int16(self.sample_times[self.ind])
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['idate'] = ('n_obs', 'date_components')

                #self.SatDepartures[ymd][region][self.tracer]['lat'] = float64(self.latitude[self.ind])
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['lat'] = ('n_obs',)

                #self.SatDepartures[ymd][region][self.tracer]['lon'] = float64(self.longitude[self.ind])
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['lon'] = ('n_obs',)

                #self.SatDepartures[ymd][region][self.tracer]['nsamples'] = self.nsamples
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['nsamples'] = ('n_obs',)

                #self.SatDepartures[ymd][region][self.tracer]['sampling_strategy'] = self.sampling_strategy
                #self.SatDepartures[ymd][region][self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)

        ## we need to clear the memory of all data for this month/period
        #self.cleanInputData()

class MOPITT_V7(MOPITT):

    def __init__(self, *args):
        super(MOPITT_V7, self).__init__(*args)

class MOPITT_V8(MOPITT):

    def __init__(self, *args):
        super(MOPITT_V8, self).__init__(*args)

class MOPITT_V5(MOPITT):
    """
    For evaluating the cost function and forcings, we need the prior profile, the averaging kernel, the pressure levels on
    which those profiles are defined, the modeled profile, the pressure boundaries for that profile.
    """
    def __init__(self, *args):
        super(MOPITT_V5, self).__init__(*args)

    def OpenSatelliteTrackFile(self,inputFileName,region):
        self.n_obs = 0 # default
        if os.path.isfile(inputFileName):
            f = my_Dataset(inputFileName,'r')
            if region in f.groups:
                # Group Dimensions
                g = f.groups[region]
                self.n_lev = len(g.dimensions['n_lev']) # the number of model levels
                if self.tracer in g.groups:
                    t = g.groups[self.tracer]
                    self.n_obs = len(t.dimensions['n_obs'])
                    # Variables
                    self.profiles  = t.variables['profiles'][:] if self.n_obs > 0 else None
                    self.ind = t.variables['input_positions'][:] - 1 if self.n_obs > 0 else None # indices are hereby converted to the pythonic numbering system
                    self.nsamples = t.variables['nsamples'][:] if self.n_obs > 0 else None
                    self.sampling_strategy = t.variables['sampling_strategy'][:] if self.n_obs > 0 else None
                    self.measured_total_col = t.variables['column_mixing'][:] if self.n_obs > 0 else None
                    self.sigma_measured_total_col = t.variables['sigma_column_mixing'][:] if self.n_obs > 0 else None
                    self.sigma_modeled_total_col = t.variables['sigma_model_column'][:] if self.n_obs > 0 else None
                    # Need to read pressure levels profiles for MOPITT
                    self.plevs_model = t.groups['meteo'].variables['pressure_grid'][:] if self.n_obs > 0 else None
            f.close()

    def OpenInputFile(self, month_tuple):
        sys.stderr.write("WARNING :: This routine is deprecated, please replace with new routine consistent with multiple instruments")
        if self.split_period == 'm':
            dummyDate = datetime(month_tuple[0],month_tuple[1],1)
            inputFileName = os.path.join(self.rcf.get('output.satellite.output.directory'), self.rcf.get('output.satellite.ipfile.prefix')+dummyDate.strftime("%Y%m.nc4"))
        elif self.split_period == 'd':
            dummyDate = datetime(month_tuple[0],month_tuple[1],month_tuple[2])
            inputFileName = os.path.join(self.rcf.get('output.satellite.output.directory'), self.rcf.get('output.satellite.ipfile.prefix')+dummyDate.strftime("%Y%m%d.nc4"))
        if os.path.isfile(inputFileName):
            f = my_Dataset(inputFileName,'r')
            g = f.groups[self.tracer]
            self.prior_profiles    = g.variables['prior'][:]
            self.AK                = g.variables['ak'][:]
            self.latitude          = g.variables['latitude'][:]
            self.longitude         = g.variables['longitude'][:]
            self.sample_times      = g.variables['cdate'][:]
            self.plevs_sat         = g.variables['pressure_levels'][:]
            self.valid_layers      = g.variables['valid_layers'][:]
            f.close()

    def cleanInputData(self):
        del self.prior_profiles, self.AK, self.latitude, self.longitude, self.sample_times, self.plevs_sat, self.valid_layers
        try:
            del self.profiles, self.ind, self.nsamples, self.sampling_strategy
            del self.measured_total_col, self.sigma_measured_total_col, self.plevs_model
        except AttributeError:
            print('Track variables not read in, so nothing to clean')

    def applySatelliteObs(self, month):
        if not self.monthFileExists[month]:
            if self.split_period == 'm':
                dummy_date = datetime(month[0], month[1], 1)
                sys.stderr.write(dummy_date.strftime("No track file for %b %Y\n"))
            elif self.split_period == 'd':
                dummy_date = datetime(month[0], month[1], month[2])
                sys.stderr.write(dummy_date.strftime("No track file for %e %b %Y\n"))
            # Set the number of observations to zero
            for region in self.region_names:
                self.SatDepartures[month][region][self.tracer]['n_obs'] = 0
                self.SatDepartures[month][region][self.tracer]['J_obs_satellite'] = zeros(1, float64)
            return
        self.OpenInputFile(month)
        fname   = self.getTrackfileName(month)
        for region in self.region_names:
            self.OpenSatelliteTrackFile(fname,region)
            self.SatDepartures[month][region][self.tracer]['n_obs'] = self.n_obs
            if self.n_obs == 0:
                print('No observations for region ', region, ' for tracer ', self.tracer)
            else:
                # Create sigma_obs based on whether we want to add the model representation error or not
                if self.obs_error_only:
                    sigma_obs = self.sigma_measured_total_col
                else:
                    sigma_obs = sqrt(self.sigma_measured_total_col**2 + self.sigma_modeled_total_col**2)

                J_obs_satellite, self.departures, self.mismatches, self.valid_deps = mopitt.applyaveragingkernel(self.profiles, \
                    self.plevs_model, self.measured_total_col, sigma_obs, self.plevs_sat[self.ind], \
                    self.valid_layers[self.ind], self.prior_profiles[self.ind], self.AK[self.ind])
                self.checkDepartures(region, month)

                # Write departures for this region to structure
                self.SatDepartures[month][region][self.tracer]['dimensions'] = {'n_obs': self.n_obs, 'n_lev': self.n_lev}
                self.SatDepartures[month][region][self.tracer]['variable_shapes'] = OrderedDict()

                self.SatDepartures[month][region][self.tracer]['J_obs_satellite'] = array([J_obs_satellite], float64)
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['J_obs_satellite'] = ('nJ',)

                self.SatDepartures[month][region][self.tracer]['valid_departure'] = int8(self.valid_deps)
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['valid_departure'] = ('n_obs',)

                self.SatDepartures[month][region][self.tracer]['input_index'] = int32(self.ind)
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['input_index'] = ('n_obs',)

                self.SatDepartures[month][region][self.tracer]['modeled_column'] = float64(self.mismatches[:,0])
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['modeled_column'] = ('n_obs',)

                self.SatDepartures[month][region][self.tracer]['measured_column'] = float64(self.mismatches[:,1])
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['measured_column'] = ('n_obs',)

                self.SatDepartures[month][region][self.tracer]['sigma_column'] = float64(sqrt(self.mismatches[:,2]))
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['sigma_column'] = ('n_obs',)

                if not self.obs_error_only:
                    # Store the individual error components for reference
                    self.SatDepartures[month][region][self.tracer]['sigma_column_meas'] = float64(self.sigma_measured_total_col)
                    self.SatDepartures[month][region][self.tracer]['variable_shapes']['sigma_column_meas'] = ('n_obs',)

                    self.SatDepartures[month][region][self.tracer]['sigma_column_model'] = float64(self.sigma_modeled_total_col)
                    self.SatDepartures[month][region][self.tracer]['variable_shapes']['sigma_column_model'] = ('n_obs',)

                self.SatDepartures[month][region][self.tracer]['departures'] = self.departures
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['departures'] = ('n_obs', 'n_lev')

                # write variables from the input file
                self.SatDepartures[month][region][self.tracer]['idate'] = int16(self.sample_times[self.ind])
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['idate'] = ('n_obs', 'date_components')

                self.SatDepartures[month][region][self.tracer]['lat'] = float64(self.latitude[self.ind])
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['lat'] = ('n_obs',)

                self.SatDepartures[month][region][self.tracer]['lon'] = float64(self.longitude[self.ind])
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['lon'] = ('n_obs',)

                self.SatDepartures[month][region][self.tracer]['nsamples'] = self.nsamples
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['nsamples'] = ('n_obs',)

                self.SatDepartures[month][region][self.tracer]['sampling_strategy'] = self.sampling_strategy
                self.SatDepartures[month][region][self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)

        # we need to clear the memory of all data for this month/period
        self.cleanInputData()

class IASI(ApplySatelliteObs):

    def __init__(self,tm5Obj):
        ApplySatelliteObs.__init__(self,tm5Obj)
        self.at = self.AT
        self.bt = self.BT
        self.tracer = 'CO'
        self.inflation = self.rcf.get('satellite.IASI.CO.error.inflation', 'float', default=1.0) # in case we want to inflate IASI reported errors
        self.obs_error_only = self.rcf.get('satellite.CO.IASI.only.obs.error', 'bool')
        self.instr_num = self.rcf.get('CO.IASI.instrument.group', 'int')

    def ApplyAllAveragingKernel(self, obs_indices):
        n_obs = len(obs_indices)
        # obs_indices is an array of indices indexing the variables in the track file
        model_profile = self.profiles[obs_indices]
        model_psurf = self.psurf_model[obs_indices]
        model_tc_err = self.modeled_column_avg_err[obs_indices]

        input_idx = self.ind[obs_indices] # self.ind is the variable 'input_postions' from the track file
        instr_index = self.instr_ind[obs_indices]
        instrument = self.instrument[input_idx]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        sigma_obs = self.inflation * self.input_vars[instrument]['sigma_column_mixing'][instr_index]

        # Are we supposed to assimilate IASI?
        assimilate = self.rcf.get('CO.satellite.assimilate.IASI', 'bool', default=True)
        if not assimilate:
            unassim_mdm = self.rcf.get('CO.satellite.unassimilate.mdm.IASI', 'float')
            sigma_obs = unassim_mdm * np.ones_like(sigma_obs)

        gph_profiles = self.gph[obs_indices]
        prior_profiles = self.input_vars[instrument]['prior'][instr_index].astype(np.float64) # [:, ::-1]
        col_ak = self.input_vars[instrument]['ak'][instr_index].astype(np.float64) # [:, ::-1]

        if not self.obs_error_only:
            sigma_obs = np.sqrt(sigma_obs**2 + model_tc_err**2)

        mismatches, self.J_obs_satellite, departures, valid_deps = iasi.applyaveragingkernel(
            model_profile, model_psurf, meas_tc, sigma_obs, gph_profiles, self.AT, self.BT, prior_profiles, col_ak)
        # the columns of mismatches are (i) modeled TC, (ii) measured TC, (iii) obs_indices

        bias = np.zeros_like(meas_tc)
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(input_idx)
        self.mismatches['modeled_column'].extend(mismatches[:,0])
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(sigma_obs**2) # even though the variable is called 'sigma_column', it is the variance, not the sigma (sorry!)
        self.mismatches['track_index'].extend(obs_indices)
        self.mismatches['instrument_index'].extend(instr_index)

        for i, i_obs in enumerate(obs_indices):
            self.departures[i_obs,:] = departures[i,:]

        return valid_deps

    def MapAveragingKernel(self):
        obs_indices = np.arange(self.n_obs)
        return self.ApplyAllAveragingKernel(obs_indices)

    #def applySatelliteObs(self, month):
        #if not self.monthFileExists[month]:
            #if self.split_period == 'm':
                #dummy_date = datetime(month[0], month[1], 1)
                #sys.stderr.write(dummy_date.strftime("No track file for %b %Y\n"))
            #elif self.split_period == 'd':
                #dummy_date = datetime(month[0], month[1], month[2])
                #sys.stderr.write(dummy_date.strftime("No track file for %e %b %Y\n"))
            ## Set the number of observations to zero
            #for region in self.region_names:
                #self.SatDepartures[month][region][self.tracer]['n_obs'] = 0
                #self.SatDepartures[month][region][self.tracer]['J_obs_satellite'] = zeros(1, float64)
            #return
        #self.OpenInputFile(month)
        #fname   = self.getTrackfileName(month)
        #for region in self.region_names:
            #self.OpenSatelliteTrackFile(fname,region)
            #self.SatDepartures[month][region][self.tracer]['n_obs'] = self.n_obs
            #if self.n_obs == 0:
                #print 'No observations for region ', region, ' for tracer ', self.tracer
            #else:
                #self.mismatches, J_obs_satellite, self.departures, self.valid_deps = iasi.applyaveragingkernel(self.profiles, \
                    #self.psurf_model, self.measured_total_col, sqrt(self.inflation)*self.sigma_measured_total_col, self.gph_profiles, \
                    #self.ind, self.AT, self.BT, self.prior_profiles, self.AK)
                #self.checkDepartures(region, month)

                ## Write departures for this region to structure
                #self.SatDepartures[month][region][self.tracer]['dimensions'] = {'n_obs': self.n_obs, 'n_lev': self.n_lev}
                #self.SatDepartures[month][region][self.tracer]['variable_shapes'] = OrderedDict()

                #self.SatDepartures[month][region][self.tracer]['J_obs_satellite'] = array([J_obs_satellite], float64)
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['J_obs_satellite'] = ('nJ',)

                #self.SatDepartures[month][region][self.tracer]['valid_departure'] = int8(self.valid_deps)
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['valid_departure'] = ('n_obs',)

                #self.SatDepartures[month][region][self.tracer]['input_index'] = int32(self.mismatches[:,0])
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['input_index'] = ('n_obs',)

                #self.SatDepartures[month][region][self.tracer]['modeled_column'] = float64(self.mismatches[:,1])
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['modeled_column'] = ('n_obs',)

                #self.SatDepartures[month][region][self.tracer]['measured_column'] = float64(self.mismatches[:,2])
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['measured_column'] = ('n_obs',)

                #self.SatDepartures[month][region][self.tracer]['sigma_column'] = float64(sqrt(self.mismatches[:,3]))
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['sigma_column'] = ('n_obs',)

                ## write variables from the input file
                #relevant_indices = int32(self.mismatches[:,0])
                #self.SatDepartures[month][region][self.tracer]['idate'] = int16(self.sample_times[relevant_indices])
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['idate'] = ('n_obs', 'date_components')

                #self.SatDepartures[month][region][self.tracer]['lat'] = float64(self.latitude[relevant_indices])
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['lat'] = ('n_obs',)

                #self.SatDepartures[month][region][self.tracer]['lon'] = float64(self.longitude[relevant_indices])
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['lon'] = ('n_obs',)

                #self.SatDepartures[month][region][self.tracer]['departures'] = self.departures
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['departures'] = ('n_obs', 'n_lev')

                #self.SatDepartures[month][region][self.tracer]['nsamples'] = self.nsamples
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['nsamples'] = ('n_obs',)

                #self.SatDepartures[month][region][self.tracer]['total_weight'] = self.total_weight
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['total_weight'] = ('n_obs',)

                #self.SatDepartures[month][region][self.tracer]['sampling_strategy'] = self.sampling_strategy
                #self.SatDepartures[month][region][self.tracer]['variable_shapes']['sampling_strategy'] = ('n_obs',)
        ## we need to clear the memory of all data for this month/period
        #self.cleanInputData()

    def latlon2grid(self,lat,lon):
        latbox = int(ceil(lat+90))-1
        lonbox = int(ceil(lon+180))-1
        return latbox, lonbox

    #def OpenSatelliteTrackFile(self,inputFileName,region):
        #self.n_obs = 0 # default
        #if os.path.isfile(inputFileName):
            #f = my_Dataset(inputFileName,'r')
            #if region in f.groups:
                ## Group Dimensions
                #g = f.groups[region]
                #self.n_lev = len(g.dimensions['n_lev'])
                #if self.tracer in g.groups:
                    #t = g.groups[self.tracer]
                    #self.n_obs = len(t.dimensions['n_obs'])
                    ## Variables
                    #self.profiles  = t.variables['profiles'][:] if self.n_obs > 0 else None
                    #self.std_profiles = t.variables['std_profiles'][:] if self.n_obs > 0 else None
                    #self.psurf_model = t.variables['psurf'][:] if self.n_obs > 0 else None
                    #self.ind = t.variables['input_positions'][:] - 1 if self.n_obs > 0 else None # indices are hereby converted to the pythonic numbering system
                    #self.measured_total_col = t.variables['column_mixing'][:] if self.n_obs > 0 else None
                    #self.sigma_measured_total_col = t.variables['sigma_column_mixing'][:] if self.n_obs > 0 else None
                    #self.sigma_modeled_total_col = t.variables['sigma_model_column'][:] if self.n_obs > 0 else None
                    #self.nsamples = t.variables['nsamples'][:] if self.n_obs > 0 else None
                    #self.sampling_strategy = t.variables['sampling_strategy'][:] if self.n_obs > 0 else None
                    ## Need to read GPH profiles for IASI
                    #self.gph_profiles = t.groups['meteo'].variables['geopotential_height'][:] if self.n_obs > 0 else None
                    #self.total_weight = t.variables['total_weight'][:] if 'total_weight' in t.variables else None
            #f.close()

    #def OpenInputFile(self, month_tuple):
        #sys.stderr.write("WARNING :: This routine is deprecated, please replace with new routine consistent with multiple instruments")
        #if self.split_period == 'm':
            #dummyDate = datetime(month_tuple[0],month_tuple[1],1)
            #inputFileName = os.path.join(self.rcf.get('output.satellite.output.directory'), self.rcf.get('output.satellite.ipfile.prefix')+dummyDate.strftime("%Y%m.nc4"))
        #elif self.split_period == 'd':
            #dummyDate = datetime(month_tuple[0],month_tuple[1],month_tuple[2])
            #inputFileName = os.path.join(self.rcf.get('output.satellite.output.directory'), self.rcf.get('output.satellite.ipfile.prefix')+dummyDate.strftime("%Y%m%d.nc4"))
        #if os.path.isfile(inputFileName):
            #f = my_Dataset(inputFileName,'r')
            #g = f.groups[self.tracer]
            #self.prior_profiles    = g.variables['prior'][:]
            #self.AK                = g.variables['ak'][:]
            #self.latitude          = g.variables['latitude'][:]
            #self.longitude         = g.variables['longitude'][:]
            ##self.sampling_strategy = g.variables['sampling_strategy'][:]
            #self.sample_times      = g.variables['cdate'][:]
            #f.close()

    #def cleanInputData(self):
        #del self.prior_profiles, self.AK, self.latitude, self.longitude, self.sample_times
        #try:
            #del self.profiles, self.std_profiles, self.psurf_model, self.ind, self.measured_total_col
            #del self.sigma_measured_total_col, self.nsamples, self.sampling_strategy, self.gph_profiles
        #except AttributeError:
            #print 'Track variables not read in, so nothing to clean'

    def check_levels_for_interpolation(self,levels_in,levels_out):
        use_it = True
        levels_from = 0
        if levels_out[1] < levels_in[0]:    # Note, new interpolation => NO upside down arrays...
            use_it = False
        if levels_in[0] < levels_out[0]:   # e.g., tm5[0] = 1800m and iasi[0] = 3000m
            levels_from = where(levels_in < levels_out[0])[0].max()
        return use_it, levels_from

    def interpol_L(self,old_grid,old_prof,new_grid):
        matr = zeros((len(new_grid)-1,len(old_grid)-1))
        for i in range(len(new_grid)-1):
            a1 = min(where(new_grid[i]<old_grid)[0])
            a2 = min(where(new_grid[i+1]<=old_grid)[0])
            if a1 == a2:
                matr[i,a1-1] = abs(new_grid[i+1]-new_grid[i])/(old_grid[a1]-old_grid[a1-1])
            else:
                for j in range(a1,a2):
                    c = abs(old_grid[j]-new_grid[i])/(old_grid[j]-old_grid[j-1])
                    if c > 1.:
                        matr[i,j-1] = 1
                    else:
                        matr[i,j-1] = c
                matr[i,a2-1] = (new_grid[i+1] - old_grid[a2-1])/(old_grid[a2]-old_grid[a2-1])
        new_prof = dot(matr,old_prof)
        return new_prof,matr

    def ApplyAveragingKernel(self, i_obs):
        # model_profile = sampled TM5 profile [ppb] interpolated to coordinates of IASI profile observation
        # model_psurf   = sampled TM5 surface pressure (Pa) interpolated to coordinates of IASI profile observation (Do we need this for IASI?)
        # ind           = array of input positions to find the corresponding prior/AK in the inputfile
        #                 (This will not be an array anymore as all profiles are separately treated)
        # meas_tc       = IASI total column [#molecules/cm2]
        # meas_dtc      = IASI standard deviation of total column [#molecules/cm2]
        # gph_grid      = vector (length = hybrid+1) with the modeled geopotential height [m] interpolated to coordinates of IASI profile observation
        # std_profile   = profile of model representativeness error [ppb] corresponding to this IASI observation
        # altitude grid for IASI (m) and other constants
        model_profile = self.profiles[i_obs,:]
        model_psurf   = self.psurf_model[i_obs]
        ind           = self.ind[i_obs]
        meas_tc       = self.measured_total_col[i_obs]
        meas_dtc      = self.sigma_measured_total_col[i_obs]
        gph_grid      = self.gph_profiles[i_obs,:]
        std_profile   = self.std_profiles[i_obs,:]
        IASI_alt_grid = arange(0.,18001.,1000.)   # = [0, 1000.,2000.,3000.,...,17000,18000]
        self.hy = len(model_profile)
        Mair    = 28.94e-3           # Molar mass of air in kg/mol
        N_a     = 6.02214e23         # Avogadro's constant in molecules/mol
        self.grav = 9.81
        ps      = model_psurf   # CMK corrected surface pressure in Pa = kg/m/s2
        dp      = -diff(self.at + ps*self.bt)  # pressure layer thicknesses (xx layers) in Pa
        lat     = self.latitude[ind]
        lon     = self.longitude[ind]
        # Find the surface height in the 1x1 box corresponding to this observation
        # Then 'squeeze' the model gph profile (like we did for MOPITT) from 6x4 to 1x1
        # Then do interpolation. We should test here though if the lowest IASI level
        # is higher than the model because the interpolation will fail if this is true
        latbox, lonbox = self.latlon2grid(lat,lon)
        gph_int = gph_grid
        dgph    = diff(gph_int)     # layer thicknesses in m
        # First check the levels of the IASI_altitude profile and the model_gph profile
        prior_IASI    = self.prior_profiles[ind,:]
        num_levels    = 19 - len(where(prior_IASI == -999)[0])
        input_levels  = gph_int
        output_levels = IASI_alt_grid[19-num_levels:]
        use_it, index_from = self.check_levels_for_interpolation(input_levels,output_levels)
        if use_it:
            model_profile = model_profile[index_from:]
            dp            = dp[index_from:]
            input_levels  = input_levels[index_from:]
            dummy         = eye(self.hy)
            F0            = dummy[index_from:,:]
            # Convert model_profile in "ppb" to units of "# molecules CO/cm2"
            input_profile = (1.e-9*model_profile*dp*N_a)/(self.grav*Mair*1.e4)
            F1            = diag( (1.e-9*dp*N_a)/(self.grav*Mair*1.e4) )
            # Do interpolation
            output_levels_app = array(list(output_levels)+[input_levels[-1]])
            # F2PY-Fortran interpolation
            mp_IASI, F3 = interpol_grid.redis_partialcol_altitude(input_levels,input_profile,output_levels_app)
            ak_IASI     = self.AK[ind,19-num_levels:]
            prior_IASI  = prior_IASI[19-num_levels:]
            pseudo_IASI = prior_IASI.sum() + dot(ak_IASI,(mp_IASI - prior_IASI))
            F5          = ak_IASI
            # In the end it should be this:
            modeled     = pseudo_IASI
            H           = dot(F5,dot(F3,dot(F1,F0)))
            observed    = meas_tc
            # Compute observation error (will be stored at end of CreateDepartureFile...)
            # Use std_profile (ppb) and make a total column from this... currently set to 0.
            sigma_model_new = 0.
            # Inflate the uncertainty part of the error and add the model error
            if self.obs_error_only:
                sigma_obs   = self.inflation*(meas_dtc**2)
            else:
                sigma_obs   = self.inflation*(meas_dtc**2) + sigma_model_new**2
            departure   = (modeled-observed)/sigma_obs
            J           = 0.5*departure*(modeled-observed)
            deps        = departure
        else:
            observed    = 0
            modeled     = 0
            sigma_obs   = 1.
            departure   = 0.
            J           = 0.
            deps        = 0.
            H           = 0.
        self.J_obs_satellite += J
        self.departures[i_obs,:] = H*deps
        self.mismatches.append([ind, modeled, observed, sigma_obs, i_obs])
        return use_it

class IASI_and_MOPITT(Multi_Sat_per_Tracer):

    def __init__(self, *args, **kwargs):
        super(IASI_and_MOPITT, self).__init__(*args, **kwargs)
        self.tracer = 'CO'
        self.instruments = self.rcf.get('%s.sat.instruments'%self.tracer).split()
        self.object_dict = OrderedDict()
        for instr in self.instruments:
            self.object_dict[instr] = self.get_class_from_name(self.rcf.get('%s.dep.%s.class'%(self.tracer,instr)))(*args, **kwargs)
            self.object_dict[instr].create_satdeparture_structure()
