#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True
if sys.version_info <= (3,5,0):
    raise RuntimeError('This python version is too old, please use python 3.5+')

import numpy as np
from helper_functions import my_Dataset
from datetime import datetime, timedelta
from tm5_utils import interpolate_fields
from scipy import interpolate
from collections import OrderedDict

from Satellite_base import ApplySatelliteObs, Multi_Sat_per_Tracer

from averaging_kernels import oco2

# from line_profiler import LineProfiler

class GOSAT_RemoTeC(ApplySatelliteObs):

    def __init__(self,tm5Obj):
        ApplySatelliteObs.__init__(self,tm5Obj)
        self.tracer = 'CO2'
        self.instr_num = self.rcf.get('RemoTeC.GOSAT.CO2.instrument.group', 'int')
        self.assimilate = self.rcf.get('GOSAT_RemoTeC.CO2.assimilate', 'bool', default=True)
        if not self.assimilate:
            self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')

    def MapAveragingKernel(self):
        obs_indices = np.arange(self.n_obs)
        return self.ApplyAllAveragingKernel(obs_indices)

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums) # obs_nums contains the indices of the region/tracer in the track file being processed, not consecutive when there are multiple instruments
        model_profile = self.profiles[obs_nums] # the modeled profiles from the track file
        model_psurf = self.psurf_model[obs_nums] # the modeled surface pressure from the track file

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments (we will barf later if this points to more than one instrument)
        instr_index = self.instr_ind[obs_nums] # self.instr_ind is instrument_positions from the track file
        instrument = self.instrument[obs_nums] # self.instrument is instrument from the input file

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index].astype(np.float64)  # ground to TOA
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index].astype(np.float64) # ground to TOA
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index].astype(np.float64) # ground to TOA
        # the pressure weights have to be calculated from the dry air mass layer
        dry_airmass = self.input_vars[instrument]['dry_airmass'][instr_index].astype(np.float64) # ground to TOA
        total_airmass = dry_airmass.sum(axis=1)
        pres_weights = dry_airmass/total_airmass[:,np.newaxis] # ground to TOA
        del dry_airmass, total_airmass # save memory

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels

        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        if self.add_model_error[self.tracer]:
            model_profile_error = self.std_profiles[obs_nums]
            mod_dtc = np.einsum('ij,ij->i', H**2, model_profile_error**2)
            # mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        if not self.assimilate:
            tot_dtc = self.unassim_mdm**2 * np.ones_like(tot_dtc)

        bias = np.zeros_like(meas_tc)
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class GOSAT_RemoTeC_land_ocean_bc(GOSAT_RemoTeC):
    """
    The latest RemoTeC retrievals from Univ. Heidelberg may have an overall land/ocean offset even after bias correction. So we will optimize
    a land/ocean offset as part of the inversion. There are just two bias parameters,
    land    : X' = X + b[0]
    ocean   : X' = X + b[1]
    """
    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums) # obs_nums contains the indices of the region/tracer in the track file being processed, not consecutive when there are multiple instruments
        model_profile = self.profiles[obs_nums] # the modeled profiles from the track file
        model_psurf = self.psurf_model[obs_nums] # the modeled surface pressure from the track file

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments (we will barf later if this points to more than one instrument)
        instr_index = self.instr_ind[obs_nums] # self.instr_ind is instrument_positions from the track file
        instrument = self.instrument[obs_nums] # self.instrument is instrument from the input file

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index].astype(np.float64)  # ground to TOA
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index].astype(np.float64) # ground to TOA
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index].astype(np.float64) # ground to TOA
        # the pressure weights have to be calculated from the dry air mass layer
        dry_airmass = self.input_vars[instrument]['dry_airmass'][instr_index].astype(np.float64) # ground to TOA
        total_airmass = dry_airmass.sum(axis=1)
        pres_weights = dry_airmass/total_airmass[:,np.newaxis] # ground to TOA
        del dry_airmass, total_airmass # save memory

        # # Construct the pressure thicknesses of the layers on the instrument grid
        # dP = -np.diff(instr_pres_levels, axis=1)
        # pres_weights = (dP.T/instr_pres_levels[:,0]).T # num_obs x num_layers

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        if self.add_model_error[self.tracer]:
            model_profile_error = self.std_profiles[obs_nums]
            mod_dtc = np.einsum('ij,ij->i', H**2, model_profile_error**2)
            # mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        if not self.assimilate:
            tot_dtc = self.unassim_mdm**2 * np.ones_like(tot_dtc)

        # Now add the land and ocean bias parameters
        bias_params = self.SatDepartures[self.tracer]['bias']['param']
        bias = np.zeros_like(meas_tc)
        LAND = self.input_vars[instrument]['glint'][instr_index] == 0
        OCEAN = self.input_vars[instrument]['glint'][instr_index] == 1
        bias[LAND] = bias_params[0]
        bias[OCEAN] = bias_params[1]
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        # Now add to the adjoint bias parameters.
        self.SatDepartures[self.tracer]['bias']['adj_param'][0]  += -1.0*deps[LAND].sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][1]  += -1.0*deps[OCEAN].sum()

        # debug
        # print('adj param 0 = ', self.SatDepartures[self.tracer]['bias']['adj_param'][0])
        # print('adj param 1 = ', self.SatDepartures[self.tracer]['bias']['adj_param'][1])
        # print('land soundings = ', LAND.sum())
        # print('ocean soundings = ', OCEAN.sum())
        # print('current bias parameters = ', bias_params)
        # end debug

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class RemoTeC(ApplySatelliteObs):
    """
    Routines common to all RemoTeC assimilations
    """
    def __init__(self,tm5Obj):
        ApplySatelliteObs.__init__(self,tm5Obj)
        self.tracer = 'CO2'
        self.only_obs_error = self.rcf.get('sat.%s.only.obs.error'%self.tracer, 'bool', default=False)
        self.optim_bias = self.rcf.get('GOSAT.CO2.remotec.optim.bias', 'bool')
        if self.optim_bias:
            self.parameter_scratch_file = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename'))
        self.instr_num = self.rcf.get('RemoTeC.GOSAT.CO2.instrument.group', 'int')

    def OpenInputFile(self, month_tuple):
        # month_tuple is something like (2010,11)
        if self.split_period == 'm':
            dummyDate = datetime(month_tuple[0],month_tuple[1],1)
            fileName = os.path.join(self.rcf.get('output.satellite.output.directory'), self.rcf.get('output.satellite.ipfile.prefix')+dummyDate.strftime("%Y%m.nc4"))
        elif self.split_period == 'd':
            dummyDate = datetime(month_tuple[0],month_tuple[1],month_tuple[2])
            fileName = os.path.join(self.rcf.get('output.satellite.output.directory'), self.rcf.get('output.satellite.ipfile.prefix')+dummyDate.strftime("%Y%m%d.nc4"))
        if os.path.isfile(fileName):
            with my_Dataset(fileName, 'r') as fid:
                gid = fid.groups[self.tracer]
                self.latitude   = gid.variables['latitude'][:]
                self.longitude  = gid.variables['longitude'][:]
                self.sample_times = gid.variables['cdate'][:]
                self.instrument = gid.variables['instrument'][:]

                # Input variables are specific to each instrument, so loop over instruments
                self.input_vars = {}
                for instr in range(1, len(gid.dimensions['instruments'])+1):
                    igid = gid.groups['instrument_%02i'%instr]
                    self.input_vars[instr] = {}

                    for var_name, var_value in igid.variables.items():
                        self.input_vars[instr][var_name] = var_value[:]

class RemoTeC_2_3_7(RemoTeC):

    def ApplyAveragingKernel(self, i_obs):
        model_profile = self.profiles[i_obs,:]
        std_model_profile = self.std_profiles[i_obs,:]
        model_psurf = self.psurf_model[i_obs]
        index = self.ind[i_obs]
        instr_index = self.instr_ind[i_obs]
        instrument = self.instrument[index]

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index] # ground to TOA
        pres_weights = self.input_vars[instrument]['p_weights'][instr_index]
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index]
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index]

        # Need to rebin modelled profile on to instrument levels
        model_pres_levels = (self.AT + self.BT*model_psurf).astype(np.float64)
        m = (instr_pres_levels[0] - instr_pres_levels[-1])/(model_pres_levels[0] - model_pres_levels[-1])
        c1 = instr_pres_levels[0] - m*model_pres_levels[0]
        c2 = instr_pres_levels[-1] - m*model_pres_levels[-1]
        c = 0.5*(c1+c2)
        model_pres_levels = m*model_pres_levels + c
        squeezed_model_profile, redistrib_matrix = interpolate_fields.inv_rebin(model_pres_levels, model_profile, instr_pres_levels[1:-1])

        model_tc = np.sum(pres_weights * prior_profile * (1.0-col_ak)) + \
            np.sum(pres_weights * col_ak * squeezed_model_profile)
        alpha_j = np.tensordot(pres_weights*col_ak, redistrib_matrix, axes=(0,0))
        mod_dtc = np.dot(std_model_profile**2, alpha_j**2)
        if self.only_obs_error:
            tot_dtc = meas_dtc
        else:
            tot_dtc = mod_dtc+meas_dtc

        # What is the bias to be added to the measured total column, if any?
        if self.optim_bias:
            aerosol_filter = self.input_vars[instrument]['aerosol_filter'][instr_index]
            glint = self.input_vars[instrument]['glint'][instr_index]
            gain = self.input_vars[instrument]['gain'][instr_index]

            if glint == 1:
                obs = meas_tc * self.bias_parameter[4]
            else:
                if gain == 0:
                    # high gain
                    obs = meas_tc * (self.bias_parameter[0] + self.bias_parameter[1] * aerosol_filter)
                else:
                    # medium gain
                    obs = meas_tc * (self.bias_parameter[2] + self.bias_parameter[3] * aerosol_filter)
        else:
            obs = meas_tc

        self.mismatches['input_index'].append(index)
        self.mismatches['modeled_column'].append(model_tc)
        self.mismatches['measured_column'].append(obs)
        self.mismatches['sigma_column'].append(tot_dtc)
        self.mismatches['track_index'].append(i_obs)
        self.mismatches['instrument_index'].append(instr_index)
        #self.mismatches.append([index, model_tc, obs, tot_dtc, i_obs, instr_index])

        deps = (model_tc - obs)/tot_dtc # scalar
        J = 0.5 * deps * (model_tc - obs)
        self.J_obs_satellite += J
        self.departures[i_obs,:] = alpha_j*deps

        # Now calculate the adjoint forcings on the parameters
        if self.optim_bias:
            if glint == 1:
                self.SatDepartures[self.tracer]['bias']['adj_param'][4] += -(model_tc - obs)*meas_tc/tot_dtc
            else:
                if gain == 0:
                    # high gain
                    self.SatDepartures[self.tracer]['bias']['adj_param'][0] += -(model_tc - obs)*meas_tc/tot_dtc
                    self.SatDepartures[self.tracer]['bias']['adj_param'][1] += -(model_tc - obs)*meas_tc*aerosol_filter/tot_dtc
                else:
                    # medium gain
                    self.SatDepartures[self.tracer]['bias']['adj_param'][2] += -(model_tc - obs)*meas_tc/tot_dtc
                    self.SatDepartures[self.tracer]['bias']['adj_param'][3] += -(model_tc - obs)*meas_tc*aerosol_filter/tot_dtc

        return True

class RemoTeC_2_11(RemoTeC):
    """
    Assimilate RemoTeC 2.11 XCO2 without optimizing the bias correction parameters.
    """

    def ApplyAveragingKernel(self, i_obs):
        model_profile = self.profiles[i_obs,:]
        std_model_profile = self.std_profiles[i_obs,:]
        model_psurf = self.psurf_model[i_obs]
        index = self.ind[i_obs]
        instr_index = self.instr_ind[i_obs]
        instrument = self.instrument[index]

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index, ::-1]

        nlev = len(model_profile)
        model_pres_levels = (self.AT + self.BT*model_psurf).astype(np.float64)
        instr_pres_levels = self.getRetrievalLevels(index, instrument).astype(np.float64)
        del_p = -np.diff(instr_pres_levels)/instr_pres_levels[0]
        AK_column_mix = del_p * self.input_vars[instrument]['avg_kernel'][instr_index, ::-1] # this is now a vector, \sum_i (\delta_i P/P_surf) A_{ij}
        m = (instr_pres_levels[0] - instr_pres_levels[-1])/(model_pres_levels[0] - model_pres_levels[-1])
        c1 = instr_pres_levels[0] - m*model_pres_levels[0]
        c2 = instr_pres_levels[-1] - m*model_pres_levels[-1]
        c = 0.5*(c1+c2)
        model_pres_levels = m*model_pres_levels + c
        squeezed_model_profile, redistrib_matrix = interpolate_fields.inv_rebin(model_pres_levels, model_profile, instr_pres_levels[1:-1])
        H = np.tensordot(AK_column_mix, redistrib_matrix, axes=(0,0))
        model_tc = np.dot(model_profile, H) + np.dot(del_p, prior_profile) - np.dot(AK_column_mix, prior_profile)
        mod_dtc = np.dot(std_model_profile**2, H**2)
        if self.only_obs_error:
            tot_dtc = meas_dtc
        else:
            tot_dtc = mod_dtc+meas_dtc

        self.mismatches['input_index'].append(index)
        self.mismatches['modeled_column'].append(model_tc)
        self.mismatches['measured_column'].append(meas_tc)
        self.mismatches['sigma_column'].append(tot_dtc)
        self.mismatches['track_index'].append(i_obs)
        self.mismatches['instrument_index'].append(instr_index)
        #self.mismatches.append([index, model_tc, meas_tc, tot_dtc, i_obs, instr_index])

        deps = (model_tc - meas_tc)/tot_dtc # scalar
        J = 0.5 * deps * (model_tc - meas_tc)
        self.J_obs_satellite += J
        self.departures[i_obs,:] = H*deps
        return True

class RemoTeC_2_11_biasOptim(ApplySatelliteObs):
    """
    The RemoTeC 2.11 retrievals have the following bias corrections:

    land M : X' = X*(b[0] + b[1]/size_parameter)
    land H : X' = X*(b[2] + b[3]/size_parameter)
    ocean  : X' = X*b[4]

    """
    def __init__(self,tm5Obj):
        ApplySatelliteObs.__init__(self,tm5Obj)
        self.tracer = 'CO2'
        self.parameter_scratch_file = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename'))
        self.only_obs_error = self.rcf.get('sat.%s.only.obs.error'%self.tracer, 'bool', default=False)
        self.instr_num = self.rcf.get('CO2.RemoTeC.instrument.group', 'int')

    def ApplyAveragingKernel(self, i_obs):
        """
        Does the same thing as GOSAT_SRON.ApplyAveragingKernel, except that now there is a bias correction. So the
        departures are modified using those biases. The vector self.bias_parameter has been copied over from
        self.SatDepartures[self.tracer] by self.applySatelliteObs, so it should be available here.
        """
        model_profile = self.profiles[i_obs,:]
        std_model_profile = self.std_profiles[i_obs,:]
        model_psurf = self.psurf_model[i_obs]
        index = self.ind[i_obs]
        instr_index = self.instr_ind[i_obs]
        instrument = self.instrument[index]

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index, ::-1]

        nlev = len(model_profile)
        model_pres_levels = (self.AT + self.BT*model_psurf).astype(np.float64)
        instr_pres_levels = self.getRetrievalLevels(index, instrument).astype(np.float64)
        del_p = -np.diff(instr_pres_levels)/instr_pres_levels[0]
        AK_column_mix = del_p * self.input_vars[instrument]['avg_kernel'][instr_index, ::-1] # this is now a vector, \sum_i (\delta_i P/P_surf) A_{ij}
        m = (instr_pres_levels[0] - instr_pres_levels[-1])/(model_pres_levels[0] - model_pres_levels[-1])
        c1 = instr_pres_levels[0] - m*model_pres_levels[0]
        c2 = instr_pres_levels[-1] - m*model_pres_levels[-1]
        c = 0.5*(c1+c2)
        model_pres_levels = m*model_pres_levels + c
        squeezed_model_profile, redistrib_matrix = interpolate_fields.inv_rebin(model_pres_levels, model_profile, instr_pres_levels[1:-1])
        H = np.tensordot(AK_column_mix, redistrib_matrix, axes=(0,0))
        model_tc = np.dot(model_profile, H) + np.dot(del_p, prior_profile) - np.dot(AK_column_mix, prior_profile)
        mod_dtc = np.dot(std_model_profile**2, H**2)
        if self.only_obs_error:
            tot_dtc = meas_dtc
        else:
            tot_dtc = mod_dtc+meas_dtc
        # what is the bias to be added to the measured total column?
        if self.input_vars[instrument]['glint'][instr_index] == 1:
            obs = meas_tc * self.bias_parameter[4]
        else:
            aer_size = self.input_vars[instrument]['aerosol_size'][instr_index]
            if self.input_vars[instrument]['gain'][instr_index] == 1:
                obs = meas_tc * (self.bias_parameter[0] + self.bias_parameter[1]/aer_size)
            else:
                obs = meas_tc * (self.bias_parameter[2] + self.bias_parameter[3]/aer_size)

        self.mismatches['input_index'].append(index)
        self.mismatches['modeled_column'].append(model_tc)
        self.mismatches['measured_column'].append(obs)
        self.mismatches['sigma_column'].append(tot_dtc)
        self.mismatches['track_index'].append(i_obs)
        self.mismatches['instrument_index'].append(instr_index)
        #self.mismatches.append([index, model_tc, obs, tot_dtc, i_obs, instr_index])

        deps = (model_tc - obs)/tot_dtc # scalar
        J = 0.5 * deps * (model_tc - obs)
        self.J_obs_satellite += J
        self.departures[i_obs,:] = H*deps

        # Now add to the adjoint bias parameters to the parent structure, self.SatDepartures
        # 'obs' is bias-corrected, 'meas_tc' is not
        if self.input_vars[instrument]['glint'][instr_index] == 1:
            self.SatDepartures[self.tracer]['bias']['adj_param'][4] += -(model_tc - obs)*meas_tc/tot_dtc
        else:
            if self.input_vars[instrument]['gain'][instr_index] == 1:
                self.SatDepartures[self.tracer]['bias']['adj_param'][0] += -meas_tc*(model_tc - obs)/tot_dtc
                self.SatDepartures[self.tracer]['bias']['adj_param'][1] += -meas_tc*(model_tc - obs)/aer_size/tot_dtc
            else:
                self.SatDepartures[self.tracer]['bias']['adj_param'][2] += -meas_tc*(model_tc - obs)/tot_dtc
                self.SatDepartures[self.tracer]['bias']['adj_param'][3] += -meas_tc*(model_tc - obs)/aer_size/tot_dtc
        return True

class TCCON(ApplySatelliteObs):

    def __init__(self, tm5):
        super(TCCON, self).__init__(tm5)
        self.tracer = 'CO2'
        self.instr_num = self.rcf.get('CO2.TCCON.instrument.group', 'int')
        self.assimilate = self.rcf.get('TCCON.CO2.assimilate', 'bool', default=True)
        if not self.assimilate:
            self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')

    def cleanInputData(self):
        # need to delete self.mole_frac_water, hence this method
        del self.latitude, self.instrument, self.longitude, self.sample_times, self.input_vars
        try:
            del self.profiles, self.std_profiles, self.psurf_model, self.ind, self.instr_ind
            del self.nsamples, self.sampling_strategy, self.mole_frac_water
        except AttributeError:
            print('Track variables not read in, so nothing to clean')

    def ApplyAllAveragingKernel(self, obs_nums):
        ret_array = np.zeros(len(obs_nums), bool)
        for i in range(len(obs_nums)):
            ret_array[i] = self.ApplyAveragingKernel(obs_nums[i])
        return ret_array

    def ApplyAveragingKernel(self, i_obs):
        model_profile       = self.profiles[i_obs,:]
        std_model_profile   = self.std_profiles[i_obs,:]
        water_mix_ratio     = self.mole_frac_water[i_obs,:]
        model_psurf         = self.psurf_model[i_obs]
        model_pres_levels   = (self.AT + self.BT*model_psurf).astype(np.float64)

        index               = self.ind[i_obs]
        instr_index         = self.instr_ind[i_obs]
        instrument          = self.instrument[index]

        if instrument != self.instr_num:
            raise ValueError('Observation %i is from instrument %i, not from this instrument (%i)'%(i_obs, instrument, self.instr_num))

        # in Josh Laughner's GGG2020 time averaged files, the AK pressure levels are the same for all obs
        if self.input_vars[instrument]['p_levels_ak'].ndim == 1:
            ak_pres_levels      = self.input_vars[instrument]['p_levels_ak'] # same for all obs
        elif self.input_vars[instrument]['p_levels_ak'].ndim == 2:
            ak_pres_levels      = self.input_vars[instrument]['p_levels_ak'][instr_index] # depends on obs
        prior_pres_levels   = self.input_vars[instrument]['p_levels_prior'][instr_index]
        full_ak             = self.input_vars[instrument]['avg_kernel'][instr_index]
        full_prior          = self.input_vars[instrument]['prior_mixing'][instr_index]
        tccon_psurf         = self.input_vars[instrument]['p_surf'][instr_index]
        meas_tc             = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc            = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation

        # We will first cut off everything at the TCCON surface pressure, then interpolate to the averaging kernel
        # levels above the TCCON surface pressure. First, create a pressure array where the lowest level is the TCCON
        # surface pressure, and other levels are the averaging kernel pressure levels. Do not modify ak_pres_levels, instead
        # make a copy, because numpy slices create views.
        if ak_pres_levels[0] <= tccon_psurf:
            # TCCON surface is below the lowest level of ak_pres_levels, so we can just extend ak_pres_levels to the TCCON surface
            instr_pres_levels = ak_pres_levels.copy()
            instr_pres_levels[0] = tccon_psurf
        else:
            # TCCON surface is above at least one level of ak_pres_levels
            instr_pres_levels = ak_pres_levels[ak_pres_levels < tccon_psurf] # only the levels that are *above* TCCON surface, will exclude TCCON surface
            instr_pres_levels = np.concatenate(([tccon_psurf], instr_pres_levels)) # add TCCON surface at position 0
        # calculate the pressure weights and mid-levels
        pres_weights = -np.diff(instr_pres_levels)/instr_pres_levels[0]
        mid_levels = 0.5*(instr_pres_levels[1:] + instr_pres_levels[:-1])

        # interpolate the averaging kernel to the mid-levels of instr_pres_levels
        try:
            spl = interpolate.InterpolatedUnivariateSpline(ak_pres_levels[::-1], full_ak[::-1], k=1)
        except ValueError:
            print('ak_pres_levels = ', ak_pres_levels)
            print('instr_pres_levels = ', instr_pres_levels)
            print('tccon psurf = ', tccon_psurf)
            print('min_idx = ', min_idx)
            raise
        part_ak = spl(mid_levels)

        # interpolate the prior profile to the mid-levels
        spl = interpolate.InterpolatedUnivariateSpline(prior_pres_levels[::-1], full_prior[::-1], k=1)
        part_prior = spl(mid_levels)

        # check if we also need to truncate the model
        if model_pres_levels[0] > tccon_psurf:
            model_min_idx = np.where(model_pres_levels > tccon_psurf)[0][-1]
        else:
            model_min_idx = 0
        if model_min_idx > 0:
            model_profile = model_profile[model_min_idx:]
            water_mix_ratio = water_mix_ratio[model_min_idx:]
            std_model_profile = std_model_profile[model_min_idx:]
            model_pres_levels = model_pres_levels[model_min_idx:]

        # make sure that the model profile lower boundary is the same as TCCON surface pressure
        model_pres_levels[0] = tccon_psurf # model_pres_levels created locally, so not screwing up anything here
        # The TCCON pressure levels max out at 6 Pa, while the last layer of TM5/tropo25 is from 95 Pa to 0 Pa. Even the original
        # ml60 has the last layer going from 20 Pa to 0 Pa. So there is never a complete model layer above the last TCCON level.
        # Nonetheless if some idiot decides to run with OD meteo at the full 91 levels, then the last layer is from 2 Pa to 0 Pa, the
        # one before that from 3.98 Pa to 2 Pa, so we will explicitly set all model pressure levels near the top to the topmost
        # TCCON pressure level, if they happen to be lower.
        model_pres_levels[model_pres_levels < instr_pres_levels[-1]] = instr_pres_levels[-1]

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix = interpolate_fields.inv_rebin(model_pres_levels, \
            model_profile, instr_pres_levels[1:-1])

        # Since the TCCON prior is given in wet air mixing ratios, we need to calculate the dry air prior.
        # For that, we first need the mole fraction of water on the retrieval levels
        squeezed_water_profile, _ = interpolate_fields.inv_rebin(model_pres_levels, \
            water_mix_ratio, instr_pres_levels[1:-1])

        # For TCCON, if the averaging kernel is a_i and the pressure weights are h_i, then
        # X^mod = \sum_i h_i a_i (x^mod_i - x^pri_i) + \sum_i h_i x^pri_i
        # It's expedient to define a vector W such that W_i = a_i h_i
        W = part_ak * pres_weights
        H = np.tensordot(W, redistrib_matrix, axes=(0,0))

        # The prior profile is given in wet air mixing ratios. We want dry air mixing ratios. The conversion is
        # dry air ratio = wet air ratio * (1 + mixing ratio of water)
        dry_air_prior = part_prior * (1.0 + squeezed_water_profile)
        model_tc = np.dot(W, squeezed_model_profile) + np.dot(pres_weights-W, dry_air_prior)

        #mod_dtc = np.dot(std_model_profile**2, H**2)
        mod_dtc = self.modeled_column_avg_err[i_obs]**2
        tot_dtc = mod_dtc+meas_dtc

        if not self.assimilate:
            tot_dtc = self.unassim_mdm**2

        self.mismatches['input_index'].append(index)
        self.mismatches['modeled_column'].append(model_tc)
        self.mismatches['measured_column'].append(meas_tc)
        self.mismatches['bias_correction'].append(0.0)
        self.mismatches['sigma_column'].append(tot_dtc)
        self.mismatches['track_index'].append(i_obs)
        self.mismatches['instrument_index'].append(instr_index)

        deps = (model_tc - meas_tc)/tot_dtc # scalar
        J = 0.5 * deps * (model_tc - meas_tc)
        self.J_obs_satellite += J
        if model_min_idx > 0:
            self.departures[i_obs,:] = 0.0
            self.departures[i_obs,model_min_idx:] = H*deps
        else:
            self.departures[i_obs,:] = H*deps
        # debug
        if np.any(np.isnan(self.departures[i_obs])):
            print('instr_pres_levels = ', instr_pres_levels)
            print('ak_pres_levels = ', ak_pres_levels)
            print('tccon_psurf = ', tccon_psurf)
            raise RuntimeError('departures have nan')
        # end debug
        return True

class OCO2_Pressure_Weighted(ApplySatelliteObs):

    def __init__(self, tm5):
        super(OCO2_Pressure_Weighted, self).__init__(tm5)
        self.tracer = 'CO2'
        self.only_obs_error = self.rcf.get('sat.CO2.only.obs.error', 'bool')
        self.instr_num = self.rcf.get('CO2.OCO2.instrument.group', 'int')

class ACOS(ApplySatelliteObs):
    """
    Some methods are specific to ACOS, and hence common to both OCO2 and GOSAT ACOS retrievals. Here, we collect
    those methods. If later we want specific methods for one satellite, we will create specific methods for that class.
    """
    def __init__(self, tm5, **kwargs):
        super(ACOS, self).__init__(tm5)
        self.tracer = 'CO2'

    def cleanInputData(self):
        try:
            del self.sample_times, self.latitude, self.longitude, self.instrument, self.input_vars
        except AttributeError:
            print('Input variables not read in, so nothing to clean')
        try:
            del self.profiles, self.std_profiles, self.psurf_model, self.ind, self.instr_ind
            del self.nsamples, self.sampling_strategy
        except AttributeError:
            print('Track variables not read in, so nothing to clean')

    def MapAveragingKernel(self):
        obs_indices = np.arange(self.n_obs)
        return self.ApplyAllAveragingKernel(obs_indices)
        # lp = LineProfiler()
        # lp.add_function(self.OpenInputFile)
        # lp_wrapper = lp(self.ApplyAllAveragingKernel)
        # ret_arr = lp_wrapper(obs_indices)
        # lp.print_stats()
        # return ret_arr

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums)
        # obs_num is an array of indices referring to the track file
        model_profile = self.profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums] # self.ind is input_positions from the input file
        instr_index = self.instr_ind[obs_nums] # self.instr_ind is instrument_positions from the track file
        instrument = self.instrument[obs_nums] # self.instrument is instrument from the input file

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation

        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index].astype(np.float64)
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index].astype(np.float64)
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index].astype(np.float64)
        # do the input quantities such as pressure levels, AK and prior profiles need flipping vertically?
        pres_min_index = instr_pres_levels[:,0].mean() # mean pressure of lowest index
        pres_max_index = instr_pres_levels[:,-1].mean() # mean pressure of highest index
        if pres_min_index < pres_max_index:
            # First index is TOA, need to flip to make first index ground
            instr_pres_levels = instr_pres_levels[:,::-1]
            col_ak = col_ak[:,::-1]
            prior_profile = prior_profile[:,::-1]

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(instr_pres_levels, axis=1)
        pres_weights = (dP.T/instr_pres_levels[:,0]).T # num_obs x num_layers

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        if self.add_model_error[self.tracer]:
            mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        if not self.assimilate:
            tot_dtc = self.unassim_mdm**2 * np.ones_like(tot_dtc)

        bias = np.zeros_like(meas_tc)
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class GOSAT_ACOS(ACOS):

    def __init__(self, *args, **kwargs):
        super(GOSAT_ACOS, self).__init__(*args, **kwargs)
        self.instr_num = self.rcf.get('ACOS.GOSAT.CO2.instrument.group', 'int')
        self.assimilate = self.rcf.get('GOSAT_ACOS.CO2.assimilate', 'bool', default=True)
        if not self.assimilate:
            self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')

class OCO2_F2PY(ACOS):

    def __init__(self, *args, **kwargs):
        super(OCO2_F2PY, self).__init__(*args, **kwargs)
        self.instr_num = self.rcf.get('CO2.OCO2.instrument.group', 'int')

    def ApplyAllAveragingKernel(self, obs_indices):
        model_profile = self.profiles[obs_indices]
        model_tc_err = self.modeled_column_avg_err[obs_indices]
        model_psurf = self.psurf_model[obs_indices]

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

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_idx]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_idx]
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_idx][:, ::-1]
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_idx][:, ::-1]
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_idx][:, ::-1]

        mismatches, self.J_obs_satellite, departures, valid_deps = \
            oco2.applyaveragingkernel(model_profile, model_tc_err, model_psurf, meas_tc, meas_dtc, self.AT, self.BT, \
            instr_pres_levels, col_ak, prior_profile, int(self.add_model_error[self.tracer]))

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

    def MapAveragingKernel(self):
        obs_indices = np.arange(self.n_obs)
        return self.ApplyAllAveragingKernel(obs_indices)

class OCO2_B9_acosBC(ACOS):
    """
    The official ACOS bias correction is:

    XCO2(LN,true) = b[0]*(XCO2(LN,ret) - fp_bias) + b[1] * dpfrac + b[2] * co2_grad_del + b[3] * DWS + b[4]
    XCO2(LG,true) = b[5]*(XCO2(LG,ret) - fp_bias) + b[6] * dpfrac + b[7] * co2_grad_del + b[8] * DWS + b[9]
    XCO2(OG,true) = b[10]*(XCO2(OG,ret) - fp_bias) + b[11] * dp_sco2 + b[12] * co2_grad_del + b[13], if co2_grad_del < -6
                  = b[10]*(XCO2(OG,ret) - fp_bias) + b[11] * dp_sco2,                               if co2_grad_del >= -6

    Chris O'Dell's values are:
    b[0] = 1.0046, b[1] = 0.9, b[2] = 0.029, b[3] = 9.0, b[4] = -0.437
    b[5] = 1.0046, b[6] = 0.9, b[7] = 0.029, b[8] = 9.0, b[9] = -0.437
    b[10] = 1.0047, b[11] = 0.2462, b[12] = -0.0904, b[13] = -0.5425

    Prior values of b[0], b[5] and b[10] will be 1, other prior values will be 0.
    """
    def __init__(self, *args, **kwargs):
        super(OCO2_20180831_acosBC, self).__init__(*args, **kwargs)
        self.parameter_scratch_file = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename'))
        self.instr_num = self.rcf.get('CO2.OCO2.instrument.group', 'int')

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums)
        # obs_num is an array of indices referring to the track file
        model_profile = self.profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index][:, ::-1].astype(np.float64)
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index][:, ::-1].astype(np.float64)
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index][:, ::-1].astype(np.float64)

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(instr_pres_levels, axis=1)
        pres_weights = (dP.T/instr_pres_levels[:,0]).T # num_obs x num_layers

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
        if self.add_model_error[self.tracer]:
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Variables for online bias correction
        surf_type = self.input_vars[instrument]['surface_type'][instr_index] # from the input file
        oper_mode = self.input_vars[instrument]['operation_mode'][instr_index]
        LN = np.logical_and(surf_type == 1, oper_mode == 0)
        OG = np.logical_and(surf_type == 0, oper_mode == 1)
        LG = np.logical_and(surf_type == 1, oper_mode == 1)

        dpfrac       = 1.0E12 * self.input_vars[instrument]['dpfrac'][instr_index].astype(np.float64) # also from the input file
        co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index].astype(np.float64)
        dws          = self.input_vars[instrument]['dws'][instr_index].astype(np.float64)
        dp_sco2      = self.input_vars[instrument]['dp_sco2'][instr_index].astype(np.float64)

        bias_params = self.SatDepartures[self.tracer]['bias']['param']

        bias = np.zeros_like(meas_tc)
        # land nadir
        # XCO2(LN,true) = b[0]*(XCO2(LN,ret) - fp_bias) + b[1] * dpfrac + b[2] * co2_grad_del + b[3] * DWS + b[4]
        bias[LN] = (bias_params[0]-1.0) * meas_tc[LN] + bias_params[1] * dpfrac[LN] + bias_params[2] * co2_grad_del[LN] + bias_params[3] * dws[LN] + bias_params[4]
        # land glint
        # XCO2(LG,true) = b[5]*(XCO2(LG,ret) - fp_bias) + b[6] * dpfrac + b[7] * co2_grad_del + b[8] * DWS + b[9]
        bias[LG] = (bias_params[5]-1.0) * meas_tc[LG] + bias_params[6] * dpfrac[LG] + bias_params[7] * co2_grad_del[LG] + bias_params[8] * dws[LG] + bias_params[9]
        # ocean glint
        # XCO2(OG,true) = b[10]*(XCO2(OG,ret) - fp_bias) + b[11] * dp_sco2 + b[12] * co2_grad_del + b[13], if co2_grad_del < -6
        #               = b[10]*(XCO2(OG,ret) - fp_bias) + b[11] * dp_sco2,                               if co2_grad_del >= -6
        OG_neg_grad = np.logical_and(OG, co2_grad_del < -6.0)
        OG_pos_grad = np.logical_and(OG, co2_grad_del >= -6.0)
        bias[OG_neg_grad] = (bias_params[10]-1.0) * meas_tc[OG_neg_grad] + bias_params[11] * dp_sco2[OG_neg_grad] + bias_params[12] * co2_grad_del[OG_neg_grad] + bias_params[13]
        bias[OG_pos_grad] = (bias_params[10]-1.0) * meas_tc[OG_pos_grad] + bias_params[11] * dp_sco2[OG_pos_grad]
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        # Now add to the adjoint bias parameters
        # land nadir
        self.SatDepartures[self.tracer]['bias']['adj_param'][0]  += -(meas_tc[LN]      * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][1]  += -(dpfrac[LN]       * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][2]  += -(co2_grad_del[LN] * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][3]  += -(dws[LN]          * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][4]  += -(1.0              * deps[LN]).sum()
        # land glint
        self.SatDepartures[self.tracer]['bias']['adj_param'][5]  += -(meas_tc[LG]      * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][6]  += -(dpfrac[LG]       * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][7]  += -(co2_grad_del[LG] * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][8]  += -(dws[LG]          * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][9]  += -(1.0              * deps[LG]).sum()
        # ocean glint
        self.SatDepartures[self.tracer]['bias']['adj_param'][10] += -(meas_tc[OG]      * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][11] += -(dp_sco2[OG]      * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][12] += -(co2_grad_del[OG_neg_grad] * deps[OG_neg_grad]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][13] += -(1.0                       * deps[OG_neg_grad]).sum()

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class OCO2_20161003_acosBC(ACOS):
    """
    The official ACOS bias correction is:

    XCO2(land nadir, true)  = XCO2(land nadir, retrieved) + b[0] + b[1] * dp + b[2] * logDWS + b[3] * co2_grad_del + b[4] * s31
    XCO2(land glint, true)  = XCO2(land glint, retrieved) + b[5] + b[6] * dp + b[7] * logDWS + b[8] * co2_grad_del + b[9] * s31
    XCO2(ocean glint, true) = XCO2(ocean glint, retrieved) + b[10] + b[11] * dp + b[12] * co2_grad_del

    Chris O'Dell's values are:
    b[0] = -0.3152, b[1] = 0.3000, b[2] = 0.6000, b[3] = 0.0280, b[4] = 7.0000
    b[5] = -0.3152, b[6] = 0.3000, b[7] = 0.6000, b[8] = 0.0280, b[9] = 7.0000
    b[10] = -0.8409, b[11] = 0.0800, b[12] = -0.0770

    All prior values will be 0.0. I thought about starting from Chris' estimated prior values, but might as well
    see how powerful my bias correction optimization is.
    """
    def __init__(self, *args, **kwargs):
        super(OCO2_20161003_acosBC, self).__init__(*args, **kwargs)
        self.parameter_scratch_file = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename'))
        self.instr_num = self.rcf.get('CO2.OCO2.instrument.group', 'int')

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums)
        # obs_num is an array of indices referring to the track file
        model_profile = self.profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index][:, ::-1].astype(np.float64)
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index][:, ::-1].astype(np.float64)
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index][:, ::-1].astype(np.float64)

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(instr_pres_levels, axis=1)
        pres_weights = (dP.T/instr_pres_levels[:,0]).T # num_obs x num_layers

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        #H = np.zeros((n_obs, redistrib_matrix.shape[2]), np.float64)
        #for i_obs in range(n_obs):
            #H[i_obs,:] = np.tensordot(W[i_obs], redistrib_matrix[i_obs], axes=(0,0))
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        #model_tc = np.zeros(n_obs, np.float64)
        #for i_obs in range(n_obs):
            #model_tc[i_obs] = np.dot(W[i_obs], squeezed_model_profile[i_obs]) + np.dot(pres_weights[i_obs] - W[i_obs], prior_profile[i_obs])
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
        if self.add_model_error[self.tracer]:
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Variables for online bias correction
        surf_type = self.input_vars[instrument]['surface_type'][instr_index] # from the input file
        oper_mode = self.input_vars[instrument]['operation_mode'][instr_index]
        LN = np.logical_and(surf_type == 1, oper_mode == 0)
        OG = np.logical_and(surf_type == 0, oper_mode == 1)
        LG = np.logical_and(surf_type == 1, oper_mode == 1)

        s31          = self.input_vars[instrument]['s31'][instr_index].astype(np.float64) # also from the input file
        co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index].astype(np.float64)
        dp           = self.input_vars[instrument]['dp'][instr_index].astype(np.float64)
        logDWS       = self.input_vars[instrument]['logDWS'][instr_index].astype(np.float64)

        bias_params = self.SatDepartures[self.tracer]['bias']['param']

        bias = np.zeros_like(meas_tc)
        # land nadir
        # # XCO2(land nadir, true)  = XCO2(land nadir, retrieved) + b[0] + b[1] * dp + b[2] * logDWS + b[3] * co2_grad_del + b[4] * s31
        bias[LN] = bias_params[0] + bias_params[1] * dp[LN] + bias_params[2] * logDWS[LN] + bias_params[3] * co2_grad_del[LN] + bias_params[4] * s31[LN]
        # land glint
        # XCO2(land glint, true)  = XCO2(land glint, retrieved) + b[5] + b[6] * dp + b[7] * logDWS + b[8] * co2_grad_del + b[9] * s31
        bias[LG] = bias_params[5] + bias_params[6] * dp[LG] + bias_params[7] * logDWS[LG] + bias_params[8] * co2_grad_del[LG] + bias_params[9] * s31[LG]
        # ocean glint
        # XCO2(ocean glint, true) = XCO2(ocean glint, retrieved) + b[10] + b[11] * dp + b[12] * co2_grad_del
        bias[OG] = bias_params[10] + bias_params[11] * dp[OG] + bias_params[12] * co2_grad_del[OG]
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        # Now add to the adjoint bias parameters
        # land nadir
        self.SatDepartures[self.tracer]['bias']['adj_param'][0]  += -(1.0              * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][1]  += -(dp[LN]           * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][2]  += -(logDWS[LN]       * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][3]  += -(co2_grad_del[LN] * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][4]  += -(s31[LN]          * deps[LN]).sum()
        # land glint
        self.SatDepartures[self.tracer]['bias']['adj_param'][5]  += -(1.0              * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][6]  += -(dp[LG]           * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][7]  += -(logDWS[LG]       * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][8]  += -(co2_grad_del[LG] * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][9]  += -(s31[LG]          * deps[LG]).sum()
        # ocean glint
        self.SatDepartures[self.tracer]['bias']['adj_param'][10] += -(1.0              * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][11] += -(dp[OG]           * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][12] += -(co2_grad_del[OG] * deps[OG]).sum()

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

    def ApplyAveragingKernel(self, i_obs):
        model_profile = self.profiles[i_obs,:]
        model_psurf = self.psurf_model[i_obs]

        index = self.ind[i_obs]
        instr_index = self.instr_ind[i_obs]
        instrument = self.instrument[index]

        if instrument != self.instr_num:
            raise ValueError('Observation %i is from instrument %i, not from this instrument (%i)'%(i_obs, instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index, ::-1]
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index, ::-1]
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index, ::-1]

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(self.input_vars[instrument]['p_levels'][instr_index, ::-1])
        pres_weights = dP/instr_pres_levels[0]

        # Variables for online bias correction
        surf_type = self.input_vars[instrument]['surface_type'][instr_index]
        oper_mode = self.input_vars[instrument]['operation_mode'][instr_index]
        land_nadir = surf_type == 1 and oper_mode == 0
        ocean_glint = surf_type == 0 and oper_mode == 1
        land_glint = surf_type == 1 and oper_mode == 1
        if land_nadir or land_glint:
            s31          = self.input_vars[instrument]['s31'][instr_index]
            co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index]
            dp           = self.input_vars[instrument]['dp'][instr_index]
            logDWS       = self.input_vars[instrument]['logDWS'][instr_index]
        if ocean_glint:
            dp           = self.input_vars[instrument]['dp'][instr_index]
            co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index]

        # squeeze the model profile into the instrumental grid
        model_pres_levels = (self.AT + self.BT*model_psurf).astype(np.float64)
        m = (instr_pres_levels[0] - instr_pres_levels[-1])/(model_pres_levels[0] - model_pres_levels[-1])
        c1 = instr_pres_levels[0] - m*model_pres_levels[0]
        c2 = instr_pres_levels[-1] - m*model_pres_levels[-1]
        c = 0.5*(c1+c2)
        model_pres_levels = m*model_pres_levels + c

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix = interpolate_fields.inv_rebin(model_pres_levels, \
            model_profile, instr_pres_levels[1:-1])
        W = col_ak * pres_weights
        H = np.tensordot(W, redistrib_matrix, axes=(0,0))
        model_tc = np.dot(W, squeezed_model_profile) + np.dot(pres_weights - W, prior_profile)

        mod_dtc = self.modeled_column_avg_err[i_obs]**2
        if self.add_model_error[self.tracer]:
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Do we need to subtract the bias from the measured total column?
        bias_params = self.SatDepartures[self.tracer]['bias']['param']

        if land_nadir:
            # XCO2(land nadir, true)  = XCO2(land nadir, retrieved) + b[0] + b[1] * dp + b[2] * logDWS + b[3] * co2_grad_del + b[4] * s31
            bias = bias_params[0] + bias_params[1] * dp + bias_params[2] * logDWS + bias_params[3] * co2_grad_del + bias_params[4] * s31
        elif land_glint:
            # XCO2(land glint, true)  = XCO2(land glint, retrieved) + b[5] + b[6] * dp + b[7] * logDWS + b[8] * co2_grad_del + b[9] * s31
            bias = bias_params[5] + bias_params[6] * dp + bias_params[7] * logDWS + bias_params[8] * co2_grad_del + bias_params[9] * s31
        elif ocean_glint:
            # XCO2(ocean glint, true) = XCO2(ocean glint, retrieved) + b[10] + b[11] * dp + b[12] * co2_grad_del
            bias = bias_params[10] + bias_params[11] * dp + bias_params[12] * co2_grad_del
        else:
            bias = 0.0
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].append(index)
        self.mismatches['modeled_column'].append(model_tc)
        self.mismatches['measured_column'].append(obs_tc)
        self.mismatches['bias_correction'].append(bias)
        self.mismatches['sigma_column'].append(tot_dtc)
        self.mismatches['track_index'].append(i_obs)
        self.mismatches['instrument_index'].append(instr_index)
        #self.mismatches.append([index, model_tc, obs_tc, tot_dtc, i_obs, instr_index])

        deps = (model_tc - obs_tc)/tot_dtc # scalar
        J = 0.5 * deps * (model_tc - obs_tc)
        self.J_obs_satellite += J
        self.departures[i_obs,:] = H*deps

        # Now add to the adjoint bias parameters
        if land_nadir:
            self.SatDepartures[self.tracer]['bias']['adj_param'][0]  += -1.0          * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][1]  += -dp           * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][2]  += -logDWS       * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][3]  += -co2_grad_del * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][4]  += -s31          * deps
        elif land_glint:
            self.SatDepartures[self.tracer]['bias']['adj_param'][5]  += -1.0          * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][6]  += -dp           * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][7]  += -logDWS       * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][8]  += -co2_grad_del * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][9]  += -s31          * deps
        elif ocean_glint:
            self.SatDepartures[self.tracer]['bias']['adj_param'][10] += -1.0          * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][11] += -dp           * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][12] += -co2_grad_del * deps

        return True

class OCO2_20161003_RFEBC(ACOS):
    """
    Using Lucas Mandrake's suggestion of using reverse feature elimination (RFE), I've identified yet another set of parameters to regress
    against. It's largely similar to what I had identified using the scatter plots, except for ocean glint. In order of importance:

    land: logDWS, co2_grad_del, dp
    ocean: co2_grad_del, logDWS, albedo_1

    We will see what we can do with only two parameters optimized for each mode. Which leaves us 9 parameters in total. Note that this is
    only valid for airmass < 2.4.

    XCO2(land nadir, true)  = XCO2(land nadir, retrieved)  + b[0] + b[1] * logDWS + b[2] * co2_grad_del
    XCO2(land glint, true)  = XCO2(land glint, retrieved)  + b[3] + b[4] * logDWS + b[5] * co2_grad_del
    XCO2(ocean glint, true) = XCO2(ocean glint, retrieved) + b[6] + b[7] * logDWS + b[8] * co2_grad_del

    All prior values will be 0.0. The prior errors will be the absolute values of slopes from the linear regression. Since the linear regression
    depends on the number of parameters, we will take the slopes when the relevant covariates are being fitted simultaneously.

    b[0] = -3.6309, b[1] = -0.6000, b[2] = -0.0186
    b[3] = -3.5149, b[4] = -0.5868, b[5] = -0.0128
    b[6] = -0.3533, b[7] = -0.0275, b[8] =  0.0503
    """
    def __init__(self, *args, **kwargs):
        super(OCO2_20161003_RFEBC, self).__init__(*args, **kwargs)
        self.parameter_scratch_file = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename'))
        self.instr_num = self.rcf.get('CO2.OCO2.instrument.group', 'int')

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums)
        # obs_num is an array of indices
        model_profile = self.profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums]
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index][:, ::-1].astype(np.float64)
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index][:, ::-1].astype(np.float64)
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index][:, ::-1].astype(np.float64)

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(instr_pres_levels, axis=1)
        pres_weights = (dP.T/instr_pres_levels[:,0]).T # num_obs x num_layers

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        #H = np.zeros((n_obs, redistrib_matrix.shape[2]), np.float64)
        #for i_obs in range(n_obs):
            #H[i_obs,:] = np.tensordot(W[i_obs], redistrib_matrix[i_obs], axes=(0,0))
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        #model_tc = np.zeros(n_obs, np.float64)
        #for i_obs in range(n_obs):
            #model_tc[i_obs] = np.dot(W[i_obs], squeezed_model_profile[i_obs]) + np.dot(pres_weights[i_obs] - W[i_obs], prior_profile[i_obs])
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        mod_dtc = self.modeled_column_avg_err[obs_nums]**2
        if self.add_model_error[self.tracer]:
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Variables for online bias correction
        surf_type = self.input_vars[instrument]['surface_type'][instr_index]
        oper_mode = self.input_vars[instrument]['operation_mode'][instr_index]
        LN = np.logical_and(surf_type == 1, oper_mode == 0)
        OG = np.logical_and(surf_type == 0, oper_mode == 1)
        LG = np.logical_and(surf_type == 1, oper_mode == 1)

        co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index].astype(np.float64)
        logDWS       = self.input_vars[instrument]['logDWS'][instr_index].astype(np.float64)

        bias_params = self.SatDepartures[self.tracer]['bias']['param']

        bias = np.zeros_like(meas_tc)
        # land nadir
        # XCO2(land nadir, true)  = XCO2(land nadir, retrieved)  + b[0] + b[1] * logDWS + b[2] * co2_grad_del
        bias[LN] = bias_params[0] + bias_params[1] * logDWS[LN] + bias_params[2] * co2_grad_del[LN]
        # land glint
        # XCO2(land glint, true)  = XCO2(land glint, retrieved)  + b[3] + b[4] * logDWS + b[5] * co2_grad_del
        bias[LG] = bias_params[3] + bias_params[4] * logDWS[LG] + bias_params[5] * co2_grad_del[LG]
        # ocean glint
        # XCO2(ocean glint, true) = XCO2(ocean glint, retrieved) + b[6] + b[7] * logDWS + b[8] * co2_grad_del
        bias[OG] = bias_params[6] + bias_params[7] * logDWS[OG] + bias_params[8] * co2_grad_del[OG]
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        # Now add to the adjoint bias parameters
        # land nadir
        self.SatDepartures[self.tracer]['bias']['adj_param'][0] += -(1.0              * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][1] += -(logDWS[LN]       * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][2] += -(co2_grad_del[LN] * deps[LN]).sum()
        # land glint
        self.SatDepartures[self.tracer]['bias']['adj_param'][3] += -(1.0              * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][4] += -(logDWS[LG]       * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][5] += -(co2_grad_del[LG] * deps[LG]).sum()
        # ocean glint
        self.SatDepartures[self.tracer]['bias']['adj_param'][6] += -(1.0              * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][7] += -(logDWS[OG]       * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][8] += -(co2_grad_del[OG] * deps[OG]).sum()

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class OCO2_20161003_myBC(ACOS):
    """
    After some staring at mismatches vs various parameters, I've come up with the following list of parameters that I need
    to bias correct against:

    land: albedo_2, co2_grad_del, dp, logDWS
    ocean: airmass, co2_grad_del, dp

    We will use separate coefficients for land nadir and land glint, because they *could* be different. So 14 parameters in total:

    XCO2(land nadir, true) = XCO2(land nadir, retrieved) + b[0] + b[1] * albedo_2 + b[2] * co2_grad_del + b[3] * dp + b[4] * logDWS
    XCO2(land glint, true) = XCO2(land glint, retrieved) + b[5] + b[6] * albedo_2 + b[7] * co2_grad_del + b[8] * dp + b[9] * logDWS
    XCO2(ocean glint, true) = XCO2(ocean glint, retrieved) + b[10] + b[11] * airmass + b[12] * co2_grad_del + b[13] * dp

    All prior values will be 0.0. The fitted values from my scatter plots are:
    b[0] = ~1.0, b[1] = 2.463, b[2] = 0.0215, b[3] = 0.1742, b[4] = -0.2537,
    b[5] = ~1.0, b[6] = 2.802, b[7] = 0.01395, b[8] = 0.2106, b[9] = -0.2529,
    b[10] = ~5.0, b[11] = -2.208, b[12] = -0.048, b[13] = 0.1058

    We will set prior uncertainties as the absolute value of these estimates.
    """
    def __init__(self, *args, **kwargs):
        super(OCO2_20161003_myBC, self).__init__(*args, **kwargs)
        self.parameter_scratch_file = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename'))
        self.instr_num = self.rcf.get('CO2.OCO2.instrument.group', 'int')

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums)
        # obs_num is an array of indices
        model_profile = self.profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums]
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index][:, ::-1].astype(np.float64)
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index][:, ::-1].astype(np.float64)
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index][:, ::-1].astype(np.float64)

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(instr_pres_levels, axis=1)
        pres_weights = (dP.T/instr_pres_levels[:,0]).T # num_obs x num_layers

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        #H = np.zeros((n_obs, redistrib_matrix.shape[2]), np.float64)
        #for i_obs in range(n_obs):
            #H[i_obs,:] = np.tensordot(W[i_obs], redistrib_matrix[i_obs], axes=(0,0))
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        #model_tc = np.zeros(n_obs, np.float64)
        #for i_obs in range(n_obs):
            #model_tc[i_obs] = np.dot(W[i_obs], squeezed_model_profile[i_obs]) + np.dot(pres_weights[i_obs] - W[i_obs], prior_profile[i_obs])
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        mod_dtc = self.modeled_column_avg_err[obs_nums]**2
        if self.add_model_error[self.tracer]:
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Variables for online bias correction
        surf_type = self.input_vars[instrument]['surface_type'][instr_index]
        oper_mode = self.input_vars[instrument]['operation_mode'][instr_index]
        LN = np.logical_and(surf_type == 1, oper_mode == 0)
        OG = np.logical_and(surf_type == 0, oper_mode == 1)
        LG = np.logical_and(surf_type == 1, oper_mode == 1)

        albedo_2     = self.input_vars[instrument]['albedo_2'][instr_index].astype(np.float64)
        co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index].astype(np.float64)
        dp           = self.input_vars[instrument]['dp'][instr_index].astype(np.float64)
        logDWS       = self.input_vars[instrument]['logDWS'][instr_index].astype(np.float64)
        airmass      = self.input_vars[instrument]['airmass'][instr_index].astype(np.float64)

        bias_params = self.SatDepartures[self.tracer]['bias']['param']

        bias = np.zeros_like(meas_tc)
        # land nadir
        # XCO2(land nadir, true) = XCO2(land nadir, retrieved) + b[0] + b[1] * albedo_2 + b[2] * co2_grad_del + b[3] * dp + b[4] * logDWS
        bias[LN] = bias_params[0] + bias_params[1] * albedo_2[LN] + bias_params[2] * co2_grad_del[LN] + bias_params[3] * dp[LN] + bias_params[4] * logDWS[LN]
        # land glint
        # XCO2(land glint, true) = XCO2(land glint, retrieved) + b[5] + b[6] * albedo_2 + b[7] * co2_grad_del + b[8] * dp + b[9] * logDWS
        bias[LG] = bias_params[5] + bias_params[6] * albedo_2[LG] + bias_params[7] * co2_grad_del[LG] + bias_params[8] * dp[LG] + bias_params[9] * logDWS[LG]
        # ocean glint
        # XCO2(ocean glint, true) = XCO2(ocean glint, retrieved) + b[10] + b[11] * airmass + b[12] * co2_grad_del + b[13] * dp
        bias[OG] = bias_params[10] + bias_params[11] * airmass[OG] + bias_params[12] * co2_grad_del[OG] + bias_params[13] * dp[OG]
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        # Now add to the adjoint bias parameters
        # land nadir
        self.SatDepartures[self.tracer]['bias']['adj_param'][0]  += -(1.0              * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][1]  += -(albedo_2[LN]     * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][2]  += -(co2_grad_del[LN] * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][3]  += -(dp[LN]           * deps[LN]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][4]  += -(logDWS[LN]       * deps[LN]).sum()
        # land glint
        self.SatDepartures[self.tracer]['bias']['adj_param'][5]  += -(1.0              * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][6]  += -(albedo_2[LG]     * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][7]  += -(co2_grad_del[LG] * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][8]  += -(dp[LG]           * deps[LG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][9]  += -(logDWS[LG]       * deps[LG]).sum()
        # ocean glint
        self.SatDepartures[self.tracer]['bias']['adj_param'][10] += -(1.0              * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][11] += -(airmass[OG]      * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][12] += -(co2_grad_del[OG] * deps[OG]).sum()
        self.SatDepartures[self.tracer]['bias']['adj_param'][13] += -(dp[OG]           * deps[OG]).sum()

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

    def ApplyAveragingKernel(self, i_obs):
        model_profile = self.profiles[i_obs,:]
        model_psurf = self.psurf_model[i_obs]

        index = self.ind[i_obs]
        instr_index = self.instr_ind[i_obs]
        instrument = self.instrument[index]

        if instrument != self.instr_num:
            raise ValueError('Observation %i is from instrument %i, not from this instrument (%i)'%(i_obs, instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index, ::-1]
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index, ::-1]
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index, ::-1]

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(self.input_vars[instrument]['p_levels'][instr_index, ::-1])
        pres_weights = dP/instr_pres_levels[0]

        # Variables for online bias correction
        surf_type = self.input_vars[instrument]['surface_type'][instr_index]
        oper_mode = self.input_vars[instrument]['operation_mode'][instr_index]
        land_nadir = surf_type == 1 and oper_mode == 0
        ocean_glint = surf_type == 0 and oper_mode == 1
        land_glint = surf_type == 1 and oper_mode == 1
        if land_nadir or land_glint:
            albedo_2     = self.input_vars[instrument]['albedo_2'][instr_index]
            co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index]
            dp           = self.input_vars[instrument]['dp'][instr_index]
            logDWS       = self.input_vars[instrument]['logDWS'][instr_index]
        if ocean_glint:
            airmass      = self.input_vars[instrument]['airmass'][instr_index]
            co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index]
            dp           = self.input_vars[instrument]['dp'][instr_index]

        # squeeze the model profile into the instrumental grid
        model_pres_levels = (self.AT + self.BT*model_psurf).astype(np.float64)
        m = (instr_pres_levels[0] - instr_pres_levels[-1])/(model_pres_levels[0] - model_pres_levels[-1])
        c1 = instr_pres_levels[0] - m*model_pres_levels[0]
        c2 = instr_pres_levels[-1] - m*model_pres_levels[-1]
        c = 0.5*(c1+c2)
        model_pres_levels = m*model_pres_levels + c

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix = interpolate_fields.inv_rebin(model_pres_levels, \
            model_profile, instr_pres_levels[1:-1])
        W = col_ak * pres_weights
        H = np.tensordot(W, redistrib_matrix, axes=(0,0))
        model_tc = np.dot(W, squeezed_model_profile) + np.dot(pres_weights - W, prior_profile)

        mod_dtc = self.modeled_column_avg_err[i_obs]**2
        if self.add_model_error[self.tracer]:
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Do we need to subtract the bias from the measured total column?
        bias_params = self.SatDepartures[self.tracer]['bias']['param']

        if land_nadir:
            # XCO2(land nadir, true) = XCO2(land nadir, retrieved) + b[0] + b[1] * albedo_2 + b[2] * co2_grad_del + b[3] * dp + b[4] * logDWS
            obs_tc = meas_tc \
                + bias_params[0] + bias_params[1] * albedo_2 + bias_params[2] * co2_grad_del \
                                 + bias_params[3] * dp       + bias_params[4] * logDWS
        elif land_glint:
            # XCO2(land glint, true) = XCO2(land glint, retrieved) + b[5] + b[6] * albedo_2 + b[7] * co2_grad_del + b[8] * dp + b[9] * logDWS
            obs_tc = meas_tc \
                + bias_params[5] + bias_params[6] * albedo_2 + bias_params[7] * co2_grad_del \
                                 + bias_params[8] * dp       + bias_params[9] * logDWS
        elif ocean_glint:
            # XCO2(ocean glint, true) = XCO2(ocean glint, retrieved) + b[10] + b[11] * airmass + b[12] * co2_grad_del + b[13] * dp
            obs_tc = meas_tc \
                + bias_params[10] + bias_params[11] * airmass + bias_params[12] * co2_grad_del + bias_params[13] * dp
        else:
            obs_tc = meas_tc

        self.mismatches['input_index'].append(index)
        self.mismatches['modeled_column'].append(model_tc)
        self.mismatches['measured_column'].append(obs_tc)
        self.mismatches['sigma_column'].append(tot_dtc)
        self.mismatches['track_index'].append(i_obs)
        self.mismatches['instrument_index'].append(instr_index)
        #self.mismatches.append([index, model_tc, obs_tc, tot_dtc, i_obs, instr_index])

        deps = (model_tc - obs_tc)/tot_dtc # scalar
        J = 0.5 * deps * (model_tc - obs_tc)
        self.J_obs_satellite += J
        self.departures[i_obs,:] = H*deps

        # Now add to the adjoint bias parameters
        if land_nadir:
            self.SatDepartures[self.tracer]['bias']['adj_param'][0]  += -1.0          * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][1]  += -albedo_2     * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][2]  += -co2_grad_del * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][3]  += -dp           * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][4]  += -logDWS       * deps
        elif land_glint:
            self.SatDepartures[self.tracer]['bias']['adj_param'][5]  += -1.0          * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][6]  += -albedo_2     * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][7]  += -co2_grad_del * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][8]  += -dp           * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][9]  += -logDWS       * deps
        elif ocean_glint:
            self.SatDepartures[self.tracer]['bias']['adj_param'][10] += -1.0          * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][11] += -airmass      * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][12] += -co2_grad_del * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][13] += -dp           * deps

        return True

class OCO2_test_biascorrection(ACOS):
    """
    To test our online bias correction, we have "applied" certain biases to perfect data. Now we will estimate the
    parameters in the following bias correction:

    XCO2(land nadir)  = XCO2(land nadir, true) + b[0] * co2_grad_del + b[1] * albedo_1 + b[2] * altitude + b[3] * aod_total
    XCO2(ocean glint) = XCO2(ocean glint, true) + b[4] * airmass + b[5] * logDWS + b[6] * dp + b[7] * albedo_1
    """
    def __init__(self, *args, **kwargs):
        super(OCO2_test_biascorrection, self).__init__(*args, **kwargs)
        self.parameter_scratch_file = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename'))
        self.instr_num = self.rcf.get('CO2.OCO2.instrument.group', 'int')

    def ApplyAveragingKernel(self, i_obs):
        model_profile = self.profiles[i_obs,:]
        model_psurf = self.psurf_model[i_obs]

        index = self.ind[i_obs]
        instr_index = self.instr_ind[i_obs]
        instrument = self.instrument[index]

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index]
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index, ::-1]
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index, ::-1]
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index, ::-1]

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(self.input_vars[instrument]['p_levels'][instr_index, ::-1])
        pres_weights = dP/instr_pres_levels[0]

        # Variables for online bias correction
        surf_type = self.input_vars[instrument]['surface_type'][instr_index]
        oper_mode = self.input_vars[instrument]['operation_mode'][instr_index]
        land_nadir = surf_type == 1 and oper_mode == 0
        ocean_glint = surf_type == 0 and oper_mode == 1
        if land_nadir:
            co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index]
            albedo_1     = self.input_vars[instrument]['albedo_1'][instr_index]
            altitude     = self.input_vars[instrument]['altitude'][instr_index]
            aod_total    = self.input_vars[instrument]['aod_total'][instr_index]
        if ocean_glint:
            airmass      = self.input_vars[instrument]['airmass'][instr_index]
            logDWS       = self.input_vars[instrument]['logDWS'][instr_index]
            dp           = self.input_vars[instrument]['dp'][instr_index]
            albedo_1     = self.input_vars[instrument]['albedo_1'][instr_index]

        # squeeze the model profile into the instrumental grid
        model_pres_levels = (self.AT + self.BT*model_psurf).astype(np.float64)
        m = (instr_pres_levels[0] - instr_pres_levels[-1])/(model_pres_levels[0] - model_pres_levels[-1])
        c1 = instr_pres_levels[0] - m*model_pres_levels[0]
        c2 = instr_pres_levels[-1] - m*model_pres_levels[-1]
        c = 0.5*(c1+c2)
        model_pres_levels = m*model_pres_levels + c

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix = interpolate_fields.inv_rebin(model_pres_levels, \
            model_profile, instr_pres_levels[1:-1])
        # For OCO-2, Chris provides normalized averaging kernels. Therefore, given a (squeezed) modeled profile, the modeled
        # column average X^mod is
        # X^mod = \sum_i h_i a_i x^mod_i + \sum_i h_i (1-a_i) x^pri_i
        # where h_i = \del_i P/Psurf is the pressure weighting function, and a_i is the normalized averaging kernel
        # It's expedient to define a vector W such that W_i = a_i h_i
        W = col_ak * pres_weights
        H = np.tensordot(W, redistrib_matrix, axes=(0,0))
        model_tc = np.dot(W, squeezed_model_profile) + np.dot(pres_weights - W, prior_profile)

        mod_dtc = self.modeled_column_avg_err[i_obs]**2
        if self.add_model_error[self.tracer]:
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Do we need to subtract the bias from the measured total column?
        bias_params = self.SatDepartures[self.tracer]['bias']['param']

        if land_nadir:
            # XCO2(land nadir)  = XCO2(land nadir, true) + b[0] * co2_grad_del + b[1] * albedo_1 + b[2] * altitude + b[3] * aod_total
            obs_tc = meas_tc \
                - bias_params[0] * co2_grad_del - bias_params[1] * albedo_1 \
                - bias_params[2] * altitude - bias_params[3] * aod_total
        elif ocean_glint:
            # XCO2(ocean glint) = XCO2(ocean glint, true) + b[4] * airmass + b[5] * logDWS + b[6] * dp + b[7] * albedo_1
            obs_tc = meas_tc \
                - bias_params[4] * airmass - bias_params[5] * logDWS \
                - bias_params[6] * dp - bias_params[7] * albedo_1
        else:
            obs_tc = meas_tc

        self.mismatches['input_index'].append(index)
        self.mismatches['modeled_column'].append(model_tc)
        self.mismatches['measured_column'].append(obs_tc)
        self.mismatches['sigma_column'].append(tot_dtc)
        self.mismatches['track_index'].append(i_obs)
        self.mismatches['instrument_index'].append(instr_index)
        #self.mismatches.append([index, model_tc, obs_tc, tot_dtc, i_obs, instr_index])

        deps = (model_tc - obs_tc)/tot_dtc # scalar
        J = 0.5 * deps * (model_tc - obs_tc)
        self.J_obs_satellite += J
        self.departures[i_obs,:] = H*deps

        # Now add to the adjoint bias parameters
        if land_nadir:
            self.SatDepartures[self.tracer]['bias']['adj_param'][0] += co2_grad_del * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][1] += albedo_1     * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][2] += altitude     * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][3] += aod_total    * deps
        elif ocean_glint:
            self.SatDepartures[self.tracer]['bias']['adj_param'][4] += airmass      * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][5] += logDWS       * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][6] += dp           * deps
            self.SatDepartures[self.tracer]['bias']['adj_param'][7] += albedo_1     * deps

        return True

class OCO(ACOS):

    def __init__(self, *args, **kwargs):
        super(OCO, self).__init__(*args, **kwargs)
        try:
            self.instrument_name = kwargs['instrument']
        except:
            raise RuntimeError("Unable to get instrument name from kwargs")
        self.instr_num = self.rcf.get('CO2.%s.instrument.group'%self.instrument_name, 'int')
        self.assimilate = self.rcf.get('%s.CO2.assimilate'%self.instrument_name, 'bool', default=True)
        if not self.assimilate:
            self.unassim_mdm = self.rcf.get('CO2.satellite.unassimilate.mdm', 'float')

class OCO2(OCO):

    def __init__(self, *args, **kwargs):
        super_kwargs = {} ; super_kwargs.update(kwargs)
        super_kwargs['instrument'] = 'OCO2'
        super(OCO2, self).__init__(*args, **super_kwargs)

class OCO3(OCO):

    def __init__(self, *args, **kwargs):
        super_kwargs = {} ; super_kwargs.update(kwargs)
        super_kwargs['instrument'] = 'OCO3'
        super(OCO3, self).__init__(*args, **super_kwargs)

class OCO2_optim_BC_with_AK_correction_v10(OCO2):
    """
    The OCO2 v10 bias correction is:

    land:  XCO2(bc) = ((XCO2-footprint_bias) + 0.855*(dpfrac + 0.0) + 0.0335*(co2_grad_del - 5.00) + 0.335*((logDWS>(-5.0)) + 5.00) - 5.20*(aod_fine - 0.0300))/0.99590
                    = b[0]*(XCO2 - footprint_bias) + b[1]*dpfrac + b[2]*co2_grad_del + b[3]*(logDWS>-5.0) + b[4]*aod_fine + b[5]
    ocean: XCO2(bc) = ((XCO2-footprint_bias) + 0.213*(dp_sco2 + 0.0) - 0.0870*((co2_grad_del<(0.)) + 6.00))/0.99500
                    = b[6]*(XCO2 - footprint_bias) + b[7]*dp_sco2 + b[8]*(co2_grad_del<0.) + b[9]

    Some of the bias parameters b1..b10 also change the column averaging kernel. Specifically,

    land:  AK(bc) = b0*AK + b1*AK_dpfrac + b2*AK_co2_grad_del + b3*AK_logDWS + b4*AK_aod_fine
    ocean: AK(bc) = b6*AK + b7*AK_dp_sco2 + b8*AK_co2_grad_del

    where AK_X is the slope of the column averaging kernel w.r.t. X stored in the AK correction files. We will optimize the parameters b1..b10 in addition to fluxes.
    The official values of the parameter are:
    b[0] = 1.00412e+00, b[1] = 8.58520e-01, b[2] = 3.36379e-02, b[3] =  3.36379e-01, b[4] = -5.22141e+00
    b[5] = 1.67035e+00, b[6] = 1.00503e+00, b[7] = 2.14070e-01, b[8] = -8.74372e-02, b[9] = -5.24623e-01

    or b = np.array([1.00412e+00, 8.58520e-01, 3.36379e-02, 3.36379e-01, -5.22141e+00, 1.67035e+00, 1.00503e+00, 2.14070e-01, -8.74372e-02, -5.24623e-01])
    """
    def __init__(self, *args, **kwargs):
        super(OCO2_optim_BC_with_AK_correction_v10, self).__init__(*args, **kwargs)
        self.parameter_scratch_file = os.path.join(self.output_dir, self.rcf.get('parameter.scratch.filename'))

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums)
        # obs_num is an array of indices referring to the track file
        model_profile = self.profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index][:, ::-1].astype(np.float64)
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index][:, ::-1].astype(np.float64)
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index][:, ::-1].astype(np.float64)

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(instr_pres_levels, axis=1)
        pres_weights = (dP.T/instr_pres_levels[:,0]).T # num_obs x num_layers

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        # We may have to correct the AK, so we need this here, earlier than usual
        bias_params = self.SatDepartures[self.tracer]['bias']['param']
        surf_type = self.input_vars[instrument]['surface_type'][instr_index] # from the input file
        LAND = surf_type == 1
        OCEAN = surf_type == 0

        # decide whether the change to AK due to the bias correction should also be accounted for
        include_ak_corr = self.rcf.get('CO2.OCO2.bias_corr.include_ak', 'bool', default=True)

        # change the column averaging kernel depending on the bias parameters
        col_ak_corrected = np.zeros_like(col_ak)
        if include_ak_corr:
            # over land, AK(bc) = b0*AK + b1*AK_dpfrac + b2*AK_co2_grad_del + b3*AK_logDWS + b4*AK_aod_fine
            col_ak_corrected[LAND] = bias_params[0]*col_ak[LAND] \
                + bias_params[1]*self.input_vars[instrument]['ak_corr_land_dpfrac'][LAND] + bias_params[2]*self.input_vars[instrument]['ak_corr_land_co2_grad_del'][LAND] \
                + bias_params[3]*self.input_vars[instrument]['ak_corr_land_dws'][LAND] + bias_params[4]*self.input_vars[instrument]['ak_corr_land_aod_fine'][LAND]
            # over ocean, AK(bc) = b6*AK + b7*AK_dp_sco2 + b8*AK_co2_grad_del
            col_ak_corrected[OCEAN] = bias_params[6]*col_ak[OCEAN] + \
                bias_params[7]*self.input_vars[instrument]['ak_corr_ocean_dp_sco2'][OCEAN] + bias_params[8]*self.input_vars[instrument]['ak_corr_ocean_co2_grad_del'][OCEAN]
        else:
            col_ak_corrected[:] = col_ak

        W = col_ak_corrected * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
        if self.add_model_error[self.tracer]:
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Variables for online bias correction from the input file
        dpfrac       = self.input_vars[instrument]['dpfrac'][instr_index].astype(np.float64)
        co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index].astype(np.float64)
        logDWS       = np.log(self.input_vars[instrument]['dws'][instr_index].astype(np.float64))
        dp_sco2      = self.input_vars[instrument]['dp_sco2'][instr_index].astype(np.float64)
        aod_fine     = self.input_vars[instrument]['aod_sulfate'][instr_index].astype(np.float64) + self.input_vars[instrument]['aod_oc'][instr_index].astype(np.float64)

        bias = np.zeros_like(meas_tc)
        # land
        # XCO2(true) = b[0]*(XCO2(ret) - footprint_bias) + b[1]*dpfrac + b[2]*co2_grad_del + b[3]*(logDWS > -5.0) + b[4]*aod_fine + b[5], if logDWS > -5
        #            = b[0]*(XCO2(ret) - footprint_bias) + b[1]*dpfrac + b[2]*co2_grad_del + b[4]*aod_fine + b[5],                        if logDWS <= -5
        LAND_dws = np.logical_and(LAND, logDWS > -5.0)
        LAND_nodws = np.logical_and(LAND, logDWS <= -5.0)
        bias[LAND_dws] = (bias_params[0]-1.0) * meas_tc[LAND_dws] + bias_params[1] * dpfrac[LAND_dws] + bias_params[2] * co2_grad_del[LAND_dws] + bias_params[3] * logDWS[LAND_dws] + bias_params[4] * aod_fine[LAND_dws] + bias_params[5]
        bias[LAND_nodws] = (bias_params[0]-1.0) * meas_tc[LAND_nodws] + bias_params[1] * dpfrac[LAND_nodws] + bias_params[2] * co2_grad_del[LAND_nodws] + bias_params[4] * aod_fine[LAND_nodws] + bias_params[5]
        # ocean
        # XCO2(true) = b[6]*(XCO2 - footprint_bias) + b[7]*dp_sco2 + b[8]*co2_grad_del + b[9], if co2_grad_del < 0.0
        #            = b[6]*(XCO2 - footprint_bias) + b[7]*dp_sco2 + b[9],                     if co2_grad_del >= 0.0
        OCEAN_neg = np.logical_and(OCEAN, co2_grad_del < 0.0)
        OCEAN_pos = np.logical_and(OCEAN, co2_grad_del >= 0.0)
        bias[OCEAN_neg] = (bias_params[6]-1.0) * meas_tc[OCEAN_neg] + bias_params[7] * dp_sco2[OCEAN_neg] + bias_params[8] * co2_grad_del[OCEAN_neg] + bias_params[9]
        bias[OCEAN_pos] = (bias_params[6]-1.0) * meas_tc[OCEAN_pos] + bias_params[7] * dp_sco2[OCEAN_pos] + bias_params[9]
        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        # Now add to the adjoint bias parameters.
        W_uncorr = col_ak * pres_weights # with uncorrected column AK
        del_ymod = np.einsum('il,il->i', W_uncorr, squeezed_model_profile-prior_profile) if include_ak_corr else np.zeros_like(meas_tc)
        # land, scaling term
        self.SatDepartures[self.tracer]['bias']['adj_param'][0]  += ((del_ymod[LAND] - meas_tc[LAND])*deps[LAND]).sum()
        # ocean, scaling term
        self.SatDepartures[self.tracer]['bias']['adj_param'][6]  += ((del_ymod[OCEAN] - meas_tc[OCEAN])*deps[OCEAN]).sum()
        # land, dpfrac
        del_ymod = np.einsum('il,il->i', pres_weights * self.input_vars[instrument]['ak_corr_land_dpfrac'], squeezed_model_profile-prior_profile) if include_ak_corr else np.zeros_like(meas_tc)
        self.SatDepartures[self.tracer]['bias']['adj_param'][1]  += ((del_ymod[LAND] - dpfrac[LAND])*deps[LAND]).sum()
        # land, co2_grad_del
        del_ymod = np.einsum('il,il->i', pres_weights * self.input_vars[instrument]['ak_corr_land_co2_grad_del'], squeezed_model_profile-prior_profile) if include_ak_corr else np.zeros_like(meas_tc)
        self.SatDepartures[self.tracer]['bias']['adj_param'][2]  += ((del_ymod[LAND] - co2_grad_del[LAND])*deps[LAND]).sum()
        # land, logDWS, which only enters the bias correction if logDWS > -5
        del_ymod = np.einsum('il,il->i', pres_weights * self.input_vars[instrument]['ak_corr_land_dws'], squeezed_model_profile-prior_profile) if include_ak_corr else np.zeros_like(meas_tc)
        self.SatDepartures[self.tracer]['bias']['adj_param'][3] += ((del_ymod[LAND_dws] - logDWS[LAND_dws])*deps[LAND_dws]).sum()
        # land, aod_fine
        del_ymod = np.einsum('il,il->i', pres_weights * self.input_vars[instrument]['ak_corr_land_aod_fine'], squeezed_model_profile-prior_profile) if include_ak_corr else np.zeros_like(meas_tc)
        self.SatDepartures[self.tracer]['bias']['adj_param'][4] += ((del_ymod[LAND] - aod_fine[LAND])*deps[LAND]).sum()
        # land, constant offset
        self.SatDepartures[self.tracer]['bias']['adj_param'][5]  += ((0.0 - 1.0)*deps[LAND]).sum()
        # ocean, dp_sco2
        del_ymod = np.einsum('il,il->i', pres_weights * self.input_vars[instrument]['ak_corr_ocean_dp_sco2'], squeezed_model_profile-prior_profile) if include_ak_corr else np.zeros_like(meas_tc)
        self.SatDepartures[self.tracer]['bias']['adj_param'][7] += ((del_ymod[OCEAN] - dp_sco2[OCEAN])*deps[OCEAN]).sum()
        # ocean, co2_grad_del, only contributes if co2_grad_del < 0
        del_ymod = np.einsum('il,il->i', pres_weights * self.input_vars[instrument]['ak_corr_ocean_co2_grad_del'], squeezed_model_profile-prior_profile) if include_ak_corr else np.zeros_like(meas_tc)
        self.SatDepartures[self.tracer]['bias']['adj_param'][8] += ((del_ymod[OCEAN_neg] - co2_grad_del[OCEAN_neg])*deps[OCEAN_neg]).sum()
        # ocean, constant offset
        self.SatDepartures[self.tracer]['bias']['adj_param'][9] += ((0.0 - 1.0)*deps[OCEAN]).sum()

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class OCO2_calc_AK_correction(OCO2):

    def OpenInputFile(self, month_tuple):
        """
        Besides opening the input file, also open files containing averaging kernel corrections
        """
        if self.split_period == 'd':
            dummyDate = datetime(month_tuple[0],month_tuple[1],month_tuple[2])
            fileName = os.path.join(self.rcf.get('output.satellite.output.directory'), self.rcf.get('output.satellite.ipfile.prefix')+dummyDate.strftime("%Y%m%d.nc4"))
            ak_filename = dummyDate.strftime(self.rcf.get('CO2.OCO2.avg_kernel.correction.file_patt'))
        else:
            raise RuntimeError("No other split period allowed for this class")

        if os.path.isfile(fileName):
            with my_Dataset(fileName, 'r') as fid:
                gid = fid.groups[self.tracer]
                self.latitude = gid.variables['latitude'][:]
                self.longitude = gid.variables['longitude'][:]
                self.sample_times = gid.variables['cdate'][:]
                self.instrument = gid.variables['instrument'][:]

                self.common_input_vars = ['latitude', 'longitude', 'sample_times', 'instrument']

                # Input variables are specific to each instrument, so loop over instruments
                self.input_vars = {}
                try:
                    instrument_nums = gid.variables['instrument_nums'][:]
                except KeyError:
                    instrument_nums = np.unique(gid.variables['instrument'][:])

                for instr in instrument_nums:
                    igid = gid.groups['instrument_%02i'%instr]
                    self.input_vars[instr] = {}

                    for var_name, var_value in igid.variables.items():
                        self.input_vars[instr][var_name] = var_value[:]

                    instr_name = getattr(igid, 'instrument_name')
                    if instr_name == 'OCO2 ACOS':
                        ip_sounding_id = self.input_vars[instr]['sounding_id']
                        with my_Dataset(ak_filename, 'r') as ak_f:
                            ak_sounding_id = ak_f.variables['sounding_id'][:]
                            # Now we need to find the order in which ak_sounding_id must be shuffled in order to match ip_sounding_id
                            sort_order_ak = np.argsort(ak_sounding_id)
                            sorted_ak_sounding_id = ak_sounding_id[sort_order_ak]
                            sorted_index = np.searchsorted(sorted_ak_sounding_id, ip_sounding_id)
                            ak_index = np.take(sort_order_ak, sorted_index, mode='clip')
                            mask = ak_sounding_id[ak_index] != ip_sounding_id
                            if np.any(mask):
                                print(('The following soundind_id in the input file %s were not found in %s'%(fileName, ak_filename)))
                                print(ip_sounding_id[mask])
                                raise RuntimeError
                            # need to interpolate the corrected AK to mid-levels
                            try:
                                ak_pres_levels = ak_f.variables['pres_levels'][:][ak_index]
                            except:
                                print(ak_filename)
                                raise
                            ak_pres_mid = 0.5*(ak_pres_levels[:,1:] + ak_pres_levels[:,:-1])
                            # for ak_var_name in ['col_ak_corrected', 'ak_corr_land_dpfrac', 'ak_corr_land_co2_grad_del', 'ak_corr_land_dws', 'ak_corr_ocean_dp_sco2', 'ak_corr_ocean_co2_grad_del']:
                            for ak_var_name in ['col_ak_corrected']:
                                temp_var = ak_f.variables[ak_var_name][:][ak_index]
                                self.input_vars[instr][ak_var_name] = np.zeros_like(ak_pres_mid)
                                for i in range(temp_var.shape[0]):
                                    spl = interpolate.InterpolatedUnivariateSpline(ak_pres_levels[i], temp_var[i], k=1)
                                    self.input_vars[instr][ak_var_name][i] = spl(ak_pres_mid[i])

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums)
        # obs_num is an array of indices referring to the track file
        model_profile = self.profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # the variance, not the standard deviation
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index][:, ::-1].astype(np.float64)
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index][:, ::-1].astype(np.float64)
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index][:, ::-1].astype(np.float64)
        # modification for AK correction
        col_ak_corr = self.input_vars[instrument]['col_ak_corrected'][instr_index][:, ::-1].astype(np.float64)

        # Construct the pressure thicknesses of the layers on the instrument grid
        dP = -np.diff(instr_pres_levels, axis=1)
        pres_weights = (dP.T/instr_pres_levels[:,0]).T # num_obs x num_layers

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        # modification for AK correction
        W_corr = col_ak_corr * pres_weights

        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)

        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)
        # modification for AK correction
        model_tc_corr = np.einsum('ij,ij->i', W_corr, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W_corr, prior_profile)

        if self.add_model_error[self.tracer]:
            mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        bias = np.zeros_like(meas_tc)
        obs_tc = meas_tc + bias

        # modification for AK correction
        # Instead of creating a new variable, store the different due to the AK correction in 'bias'
        bias = model_tc_corr - model_tc

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # vector
        J = 0.5 * deps * (model_tc - obs_tc) # vector
        self.J_obs_satellite += J.sum()
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = H[i,:]*deps[i] # H is num_obs x num_model_layers, deps is num_obs

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class OCO2_LMT_Kulawik_b10(OCO2):

    def __init__(self, *args, **kwargs):
        super(OCO2_LMT_Kulawik_b10, self).__init__(*args, **kwargs)
        self.write_debug_files = self.rcf.get('CO2.OCO2.write.sat_departure.arrays', 'bool', default=False)

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums)
        # obs_num is an array of indices referring to the track file
        model_profile = self.profiles[obs_nums]
        model_profile_err = self.std_profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # n_obs
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # n_obs (the variance, not the standard deviation)
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index].astype(np.float64) * 100.0 # is already surface to TOA, convert from hPa to Pa
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index].astype(np.float64) # n_obs x n_lay
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index].astype(np.float64) # n_obs x n_lay
        prior_col_avg = self.input_vars[instrument]['prior_XCO2'][instr_index].astype(np.float64) # n_obs

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # n_obs x n_lev_model, surface to TOA
        # debug: store the original model pressure levels
        store_model_levels = np.zeros_like(model_pres_levels)
        store_model_levels[:] = model_pres_levels[:]
        # end debug
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # n_obs x n_lev_model

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1])
        # redistrib_matrix is num_obs x out_layers x in_layers
        # squeezed_model_profile is num_obs x out_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        model_tc = prior_col_avg + np.einsum('ik,ik->i', col_ak, squeezed_model_profile - prior_profile) # n_obs

        if self.add_model_error[self.tracer]:
            S_ik = np.einsum('ikl,il->ik', redistrib_matrix**2, model_profile_err**2)
            mod_dtc = np.einsum('ik,ik->i', col_ak**2, S_ik) # n_obs
            tot_dtc = mod_dtc + meas_dtc # n_obs
        else:
            tot_dtc = meas_dtc # n_obs

        bias = np.zeros_like(meas_tc) # n_obs

        if self.rcf.get('CO2.OCO2.optim.bias_param', 'bool'):
            land_flag = self.input_vars[instrument]['land_flag'][instr_index] # from the input file
            land = (land_flag == 1)
            ocean = (land_flag == 0)

            co2_grad_del = self.input_vars[instrument]['co2_grad_del'][instr_index].astype(np.float64)
            dp_sco2      = self.input_vars[instrument]['dp_sco2'][instr_index].astype(np.float64)
            footprint    = self.input_vars[instrument]['footprint'][instr_index].astype(np.float64)
            deltat       = self.input_vars[instrument]['deltat'][instr_index].astype(np.float64)

            bias_params = self.SatDepartures[self.tracer]['bias']['param']

            bias[land]  = bias_params[0] + bias_params[1]*co2_grad_del[land]  + bias_params[2]*dp_sco2[land]  + bias_params[3]*footprint[land]  + bias_params[4]*deltat[land]
            bias[ocean] = bias_params[5] + bias_params[6]*co2_grad_del[ocean] + bias_params[7]*dp_sco2[ocean] + bias_params[8]*footprint[ocean] + bias_params[9]*deltat[ocean]

        obs_tc = meas_tc - bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # n_obs
        J = 0.5 * deps * (model_tc - obs_tc) # n_obs
        self.J_obs_satellite += J.sum()

        aT = np.einsum('ik,ikp->ip', col_ak, redistrib_matrix) # n_obs x n_lay_TM5
        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = deps[i] * aT[i,:]

        if self.rcf.get('CO2.OCO2.optim.bias_param', 'bool'):
            # land
            self.SatDepartures[self.tracer]['bias']['adj_param'][0] += (1.0                * deps[land]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][1] += (co2_grad_del[land] * deps[land]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][2] += (dp_sco2[land]      * deps[land]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][3] += (footprint[land]    * deps[land]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][4] += (deltat[land]       * deps[land]).sum()
            # ocean
            self.SatDepartures[self.tracer]['bias']['adj_param'][5] += (1.0                 * deps[ocean]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][6] += (co2_grad_del[ocean] * deps[ocean]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][7] += (dp_sco2[ocean]      * deps[ocean]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][8] += (footprint[ocean]    * deps[ocean]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][9] += (deltat[ocean]       * deps[ocean]).sum()

        if self.write_debug_files:
            # write out a bunch of arrays for debugging
            debug_file = os.path.join(self.output_dir, 'satellite', 'debug_files', 'departure_calculation_arrays_%04i%02i%02i.nc'%self.working_month)
            dir_name = os.path.dirname(debug_file)
            if not os.path.isdir(dir_name):
                os.makedirs(dir_name)

            comp_dict = dict(zlib=True, complevel=5, shuffle=True)
            with my_Dataset(debug_file, 'w') as dfid:
                dfid.createDimension('nobs', len(obs_nums))
                dfid.createDimension('idate', 6)
                dfid.createDimension('model_levels', model_pres_levels.shape[1])
                dfid.createDimension('instr_levels', instr_pres_levels.shape[1])
                dfid.createDimension('model_layers', model_profile.shape[1])
                dfid.createDimension('instr_layers', col_ak.shape[1])

                gid = dfid.createGroup('inputs')

                v = gid.createVariable('latitude', np.float32, ('nobs',), **comp_dict)
                v[:] = self.latitude[obs_nums]
                setattr(v, 'unit', 'degrees north')

                v = gid.createVariable('longitude', np.float32, ('nobs',), **comp_dict)
                v[:] = self.longitude[obs_nums]
                setattr(v, 'unit', 'degrees east')

                v = gid.createVariable('integer_date', np.int16, ('nobs', 'idate'), **comp_dict)
                v[:] = self.sample_times[obs_nums]
                setattr(v, 'description', 'sampling times in year/month/day/hour/minute/second')

                v = gid.createVariable('model_pressure_levels', np.float64, ('nobs', 'model_levels'), **comp_dict)
                v[:] = store_model_levels
                setattr(v, 'unit', 'Pa')
                setattr(v, 'comment', 'original model levels, surface to TOA')

                v = gid.createVariable('model_profile', np.float64, ('nobs', 'model_layers'), **comp_dict)
                v[:] = model_profile
                setattr(v, 'unit', 'ppm')
                setattr(v, 'comment', 'original model profile')

                v = gid.createVariable('model_profile_err', np.float64, ('nobs', 'model_layers'), **comp_dict)
                v[:] = model_profile_err
                setattr(v, 'unit', 'ppm')

                v = gid.createVariable('model_surface_pressure', np.float64, ('nobs',), **comp_dict)
                v[:] = model_psurf
                setattr(v, 'unit', 'Pa')

                v = gid.createVariable('measured_co2', np.float64, ('nobs',), **comp_dict)
                v[:] = meas_tc
                setattr(v, 'unit', 'ppm')

                v = gid.createVariable('measured_co2_err', np.float64, ('nobs',), **comp_dict)
                v[:] = np.sqrt(meas_dtc)
                setattr(v, 'unit', 'ppm')

                v = gid.createVariable('instrument_pressure_levels', np.float64, ('nobs', 'instr_levels'), **comp_dict)
                v[:] = instr_pres_levels
                setattr(v, 'unit', 'Pa')

                v = gid.createVariable('avg_kernel', np.float64, ('nobs', 'instr_layers'), **comp_dict)
                v[:] = col_ak

                v = gid.createVariable('prior_profile', np.float64, ('nobs', 'instr_layers'), **comp_dict)
                v[:] = prior_profile
                setattr(v, 'unit', 'ppm')

                v = gid.createVariable('prior_lmt_co2', np.float64, ('nobs',), **comp_dict)
                v[:] = prior_col_avg
                setattr(v, 'unit', 'ppm')

                if self.rcf.get('CO2.OCO2.optim.bias_param', 'bool'):
                    v = gid.createVariable('land_flag', np.int8, ('nobs',), **comp_dict)
                    v[:] = land_flag
                    setattr(v, 'description', '1 => land, 0 => ocean')

                gid = dfid.createGroup('calculated')

                v = gid.createVariable('model_pressure_levels', np.float64, ('nobs', 'model_levels'), **comp_dict)
                v[:] = model_pres_levels
                setattr(v, 'unit', 'Pa')
                setattr(v, 'comment', 'model levels sequeezed to fit into the instrument grid')

                v = gid.createVariable('model_profile', np.float64, ('nobs', 'instr_layers'), **comp_dict)
                v[:] = squeezed_model_profile
                setattr(v, 'unit', 'ppm')
                setattr(v, 'comment', 'model profile interpolated onto the instrument grid')

                v = gid.createVariable('modeled_co2', np.float64, ('nobs',), **comp_dict)
                v[:] = model_tc
                setattr(v, 'unit', 'ppm')
                setattr(v, 'comment', 'lmt co2 calculated from the model by convolving with AK and prior')

                v = gid.createVariable('total_error', np.float64, ('nobs',), **comp_dict)
                v[:] = np.sqrt(tot_dtc)
                setattr(v, 'unit', 'ppm')
                setattr(v, 'description', 'total error on the model-obs, combination of obs and model error')

                v = gid.createVariable('bias', np.float64, ('nobs',), **comp_dict)
                v[:] = bias
                setattr(v, 'unit', 'ppm')
                setattr(v, 'description', 'bias subtracted from retrieved lmt co2')

                v = gid.createVariable('observed_co2', np.float64, ('nobs',), **comp_dict)
                v[:] = obs_tc
                setattr(v, 'unit', 'ppm')
                setattr(v, 'description', 'measured-bias, the quantity to be compared to model')

                v = gid.createVariable('cost', np.float64, ('nobs',), **comp_dict)
                v[:] = J
                setattr(v, 'description', 'cost per observation, total cost is the sum')

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class OCO2_LMT_biascorrect_b9(OCO2):

    def ApplyAllAveragingKernel(self, obs_nums):
        # See comments in OCO2_LMT.ApplyAveragingKernel for the first part, before we get to bias corrections
        n_obs = len(obs_nums)
        # obs_num is an array of indices referring to the track file
        model_profile = self.profiles[obs_nums]
        model_profile_err = self.std_profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # n_obs x 2
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # n_obs x 2 (the variance, not the standard deviation)
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index].astype(np.float64) * 100.0 # is already surface to TOA, convert from hPa to Pa
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index].astype(np.float64) # n_obs x 2 x n_lay
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index].astype(np.float64) # n_obs x n_lay
        prior_col_avg = self.input_vars[instrument]['prior_XCO2'][instr_index].astype(np.float64) # n_obs x 2

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # n_obs x n_lev_model, surface to TOA
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # n_obs x n_lev_model

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1])
        # redistrib_matrix is num_obs x out_layers x in_layers
        # squeezed_model_profile is num_obs x out_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        model_tc = prior_col_avg + np.einsum('ijk,ik->ij', col_ak, squeezed_model_profile - prior_profile) # n_obs x 2

        if self.add_model_error[self.tracer]:
            S_ik = np.einsum('ikl,il->ik', redistrib_matrix**2, model_profile_err**2)
            mod_dtc = np.einsum('ijk,ik->ij', col_ak**2, S_ik) # n_obs x 2
            tot_dtc = mod_dtc + meas_dtc # n_obs x 2
        else:
            tot_dtc = meas_dtc # n_obs x 2

        # Variables for online bias correction
        try:
            surf_type = self.input_vars[instrument]['SURFACE_TYPE'][instr_index] # from the input file
            oper_mode = self.input_vars[instrument]['OPERATION_MODE'][instr_index]
        except KeyError:
            surf_type = self.input_vars[instrument]['surface_type'][instr_index] # from the input file
            oper_mode = self.input_vars[instrument]['operation_mode'][instr_index]

        LN = np.logical_and(surf_type == 1, oper_mode == 0)
        OG = np.logical_and(surf_type == 0, oper_mode == 1)
        LG = np.logical_and(surf_type == 1, oper_mode == 1)

        co2_grad_del = self.input_vars[instrument]['CO2_GRAD_DEL'][instr_index].astype(np.float64)
        co2_ratio    = self.input_vars[instrument]['CO2_RATIO'][instr_index].astype(np.float64)
        log_dws      = self.input_vars[instrument]['LOGDWS'][instr_index].astype(np.float64)
        dp_abp       = self.input_vars[instrument]['DP_ABP'][instr_index].astype(np.float64)

        bias_params = self.SatDepartures[self.tracer]['bias']['param']

        bias = np.zeros_like(meas_tc) # n_obs x 2
        # first index is LMT, second index is U
        for chan in range(2):
            block = chan * 11
            # land nadir
            # XCO2(LN, true) = XCO2(LN, retrieved) + b[0] + b[1] * co2_grad_del + b[2] * co2_ratio + b[3] * log_dws
            bias[LN,chan] = bias_params[0+block] + bias_params[1+block] * co2_grad_del[LN] + bias_params[2+block] * co2_ratio[LN] + bias_params[3+block] * log_dws[LN]
            # land glint
            # XCO2(LG, true) = XCO2(LG, retrieved) + b[4] + b[5] * co2_grad_del + b[6] * co2_ratio + b[7] * log_dws
            bias[LG,chan] = bias_params[4+block] + bias_params[5+block] * co2_grad_del[LG] + bias_params[6+block] * co2_ratio[LG] + bias_params[7+block] * log_dws[LG]
            # ocean glint
            # XCO2(OG, true) = XCO2(OG, retrieved) + b[8] + b[9] * co2_grad_del + b[10] * dp_abp
            bias[OG,chan] = bias_params[8+block] + bias_params[9+block] * co2_grad_del[OG] + bias_params[10+block] * dp_abp[OG]

        ## debug
        #print 'Average bias for LN = %10.4g  %10.4g'%tuple(bias[LN,:].mean(axis=0))
        #print 'Average bias for LG = %10.4g  %10.4g'%tuple(bias[LG,:].mean(axis=0))
        #print 'Average bias for OG = %10.4g  %10.4g'%tuple(bias[OG,:].mean(axis=0))
        ## end debug

        obs_tc = meas_tc + bias

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # n_obs x 2
        J = 0.5 * deps * (model_tc - obs_tc) # n_obs x 2
        self.J_obs_satellite += J.sum()

        aT = np.einsum('ijk,ikp->ijp', col_ak, redistrib_matrix) # n_obs x 2 x n_lay_TM5
        forcing = np.einsum('ij,ijp->ip', deps, aT) # n_obs x n_lay_TM5

        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = forcing[i]

        ## debug
        #if np.any(np.abs((model_tc-obs_tc)[LN,:].mean(axis=0)) > 1.0E-5):
            #print 'Average mismatch for  LN = %10.4g  %10.4g'%tuple((model_tc-obs_tc)[LN,:].mean(axis=0))
            #print 'Average departure for LN = %10.4g  %10.4g'%tuple(deps[LN,:].mean(axis=0))
        #if np.any(np.abs((model_tc-obs_tc)[LG,:].mean(axis=0)) > 1.0E-8):
            #print 'Average mismatch for  LG = %10.4g  %10.4g'%tuple((model_tc-obs_tc)[LG,:].mean(axis=0))
            #print 'Average departure for LG = %10.4g  %10.4g'%tuple(deps[LG,:].mean(axis=0))
        #if np.any(np.abs((model_tc-obs_tc)[OG,:].mean(axis=0)) > 1.0E-8):
            #print 'Average mismatch for  OG = %10.4g  %10.4g'%tuple((model_tc-obs_tc)[OG,:].mean(axis=0))
            #print 'Average departure for OG = %10.4g  %10.4g'%tuple(deps[OG,:].mean(axis=0))
        ## end debug

        # Now add to the adjoint bias parameters
        for chan in range(2):
            # land nadir
            self.SatDepartures[self.tracer]['bias']['adj_param'][0+chan*11]  += -(1.0              * deps[LN,chan]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][1+chan*11]  += -(co2_grad_del[LN] * deps[LN,chan]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][2+chan*11]  += -(co2_ratio[LN]    * deps[LN,chan]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][3+chan*11]  += -(log_dws[LN]      * deps[LN,chan]).sum()
            # land glint
            self.SatDepartures[self.tracer]['bias']['adj_param'][4+chan*11]  += -(1.0              * deps[LG,chan]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][5+chan*11]  += -(co2_grad_del[LG] * deps[LG,chan]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][6+chan*11]  += -(co2_ratio[LG]    * deps[LG,chan]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][7+chan*11]  += -(log_dws[LG]      * deps[LG,chan]).sum()
            # ocean glint
            self.SatDepartures[self.tracer]['bias']['adj_param'][8+chan*11]  += -(1.0              * deps[OG,chan]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][9+chan*11]  += -(co2_grad_del[OG] * deps[OG,chan]).sum()
            self.SatDepartures[self.tracer]['bias']['adj_param'][10+chan*11] += -(dp_abp[OG]       * deps[OG,chan]).sum()

            ## debug
            #print 'adj_param for channel %i = '%chan, self.SatDepartures[self.tracer]['bias']['adj_param'][chan*11:(chan+1)*11]
            ## end debug

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class OCO2_LMT_b9(OCO2):

    def ApplyAllAveragingKernel(self, obs_nums):
        """
        Instead of assimilating total columns, we need to assimilate profiles. We could either treat this as two separate instruments, or as a single
        instrument retrieving the profile with two pieces of information. The latter is more flexible, and may extend readily to other instruments.
        Therefore, we will do the latter.
        """
        n_obs = len(obs_nums)
        # obs_num is an array of indices referring to the track file
        model_profile = self.profiles[obs_nums]
        model_profile_err = self.std_profiles[obs_nums]
        model_psurf = self.psurf_model[obs_nums]

        index = self.ind[obs_nums] # index now refers to the input positions in the input file, across all instruments
        instr_index = self.instr_ind[obs_nums]
        instrument = self.instrument[obs_nums]

        if len(np.unique(instrument)) != 1:
            print('There should be exactly one instrument corresponding to the obs')
            print('Instead, I found instruments ', np.unique(instrument))
            raise RuntimeError
        else:
            instrument = np.unique(instrument)[0]
            if instrument != self.instr_num:
                raise ValueError('Observations are from instrument %i, not from this instrument (%i)'%(instrument, self.instr_num))

        meas_tc = self.input_vars[instrument]['column_mixing'][instr_index] # n_obs x 2
        meas_dtc = self.input_vars[instrument]['sigma_column_mixing'][instr_index]**2 # n_obs x 2 (the variance, not the standard deviation)
        instr_pres_levels = self.input_vars[instrument]['p_levels'][instr_index].astype(np.float64) * 100.0 # is already surface to TOA, convert from hPa to Pa
        col_ak = self.input_vars[instrument]['avg_kernel'][instr_index].astype(np.float64) # n_obs x 2 x n_lay
        prior_profile = self.input_vars[instrument]['prior_mixing'][instr_index].astype(np.float64) # n_obs x n_lay
        prior_col_avg = self.input_vars[instrument]['prior_XCO2'][instr_index].astype(np.float64) # n_obs x 2

        ## Construct the pressure thicknesses of the layers on the instrument grid
        #dP = -np.diff(instr_pres_levels, axis=1)
        #pres_weights = (dP.T/instr_pres_levels[:,0]).T # n_obs x n_lay

        # squeeze the model profile into the instrumental grid
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # n_obs x n_lev_model, surface to TOA
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # n_obs x n_lev_model

        # Now re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1])
        # redistrib_matrix is num_obs x out_layers x in_layers
        # squeezed_model_profile is num_obs x out_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        # Susan Kulawik's AKs already contain the pressure weightings, so no need to calculate pressure weights or multiply by them
        # Instead, the formula for constructing the total columns is
        #
        # X_ij = X^0_ij + \sum_k a_ijk (\sum_l T_ikl x^TM_il - x^0_ik)
        #
        # where i = obs index, j = 1,2 refers to LMT or U, a_ijk = Susan's pressure weighted AK, T_ikl = redistrib_matrix,
        # x^TM_il = TM5 profile for obs i, x^0_ik = prior profile for obs i, and X^0_ij = prior_col_avg for obs i for the two channels
        # We can simplify the above a little bit by noting
        #
        # X_ij = X^0_ij + \sum_k a_ijk (x^mod_ik - x^0_ik)
        #
        # where x^mod_ik = squeezed_model_profile for obs i, i.e., the model profile on the ACOS vertical grid.

        model_tc = prior_col_avg + np.einsum('ijk,ik->ij', col_ak, squeezed_model_profile - prior_profile) # n_obs x 2

        if self.add_model_error[self.tracer]:
            S_ik = np.einsum('ikl,il->ik', redistrib_matrix**2, model_profile_err**2)
            mod_dtc = np.einsum('ijk,ik->ij', col_ak**2, S_ik) # n_obs x 2
            tot_dtc = mod_dtc + meas_dtc # n_obs x 2
        else:
            tot_dtc = meas_dtc # n_obs x 2

        bias = np.zeros_like(meas_tc)
        obs_tc = meas_tc + bias # n_obs x 2

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(model_tc)
        self.mismatches['measured_column'].extend(obs_tc)
        self.mismatches['bias_correction'].extend(bias)
        self.mismatches['sigma_column'].extend(tot_dtc)
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)

        deps = (model_tc - obs_tc)/tot_dtc # n_obs x 2
        J = 0.5 * deps * (model_tc - obs_tc) # n_obs x 2
        self.J_obs_satellite += J.sum()

        aT = np.einsum('ijk,ikp->ijp', col_ak, redistrib_matrix) # n_obs x 2 x n_lay_TM5
        forcing = np.einsum('ij,ijp->ip', deps, aT) # n_obs x n_lay_TM5

        for i, i_obs in enumerate(obs_nums):
            self.departures[i_obs,:] = forcing[i]

        ret_array = np.zeros(n_obs, bool)
        ret_array[:] = True
        return ret_array

class OCO2_and_TCCON(Multi_Sat_per_Tracer):

    def __init__(self, *args, **kwargs):
        super(OCO2_and_TCCON, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        self.instruments = self.rcf.get('%s.sat.instruments'%self.tracer).split()
        self.object_dict = OrderedDict()
        for instr in self.instruments:
            self.object_dict[instr] = self.get_class_from_name(self.rcf.get('%s.dep.%s.class'%(self.tracer,instr)))(*args, **kwargs)
            self.object_dict[instr].create_satdeparture_structure()
