#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

from Satellite_base import ApplySatelliteObs
from tm5_utils import interpolate_fields
import numpy as np
from averaging_kernels import tropomi_ch4

class TROPOMI(ApplySatelliteObs):

    def __init__(self, *args, **kwargs):
        super(TROPOMI, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'
        self.instr_num = self.rcf.get('CH4.TROPOMI.instrument.group', 'int')
        self.assimilate = self.rcf.get('TROPOMI.CH4.assimilate', 'bool', default=True)
        self.unassim_mdm = self.rcf.get('CH4.satellite.unassimilate.mdm', 'float')
        self.mol_wt_air = 28.964 # g/mol, binas.F90
        self.grav = 9.80665 # m/s^2, binas.F90
        self.mol_wt_ch4 = 12.0115 + 4*1.0079 # g/mol, chem_param.F90

    def MapAveragingKernel(self):
        # ApplySatelliteObs.MapAveragingKernel calls ApplyAveragingKernel over all obs in sequence.
        # Since we've vectorized that operation, we need to call this class' ApplyAllAveragingKernel.
        obs_indices = np.arange(self.n_obs)
        return self.ApplyAllAveragingKernel(obs_indices)

class TROPOMI_Bremen(TROPOMI):

    def __init__(self, *args, **kwargs):
        super(TROPOMI_Bremen, self).__init__(*args, **kwargs)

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

        # Retrieved XCH4 and its precision are given in ppb
        xgas_var = self.rcf.get('satellite.CH4.TROPOMI.xgas_var')
        xgas_error_var = self.rcf.get('satellite.CH4.TROPOMI.xgas_error_var')
        meas_tc = self.input_vars[instrument][xgas_var][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument][xgas_error_var][instr_index]**2 # the variance, not the standard deviation

        # In the TROPOMI input files from Bremen, vertical ordering is surface to TOA
        instr_pres_levels = 100.0 * self.input_vars[instrument]['pressure_levels'][instr_index].astype(np.float64) # Pa, surface to TOA
        col_ak = self.input_vars[instrument]['xch4_averaging_kernel'][instr_index].astype(np.float64)
        pres_weights = self.input_vars[instrument]['pressure_weight'][instr_index].astype(np.float64)
        prior_profile = self.input_vars[instrument]['ch4_profile_apriori'][instr_index].astype(np.float64)

        # Squeeze the model profile onto the instrumental grid in two steps,
        # (1) Re-calculate the model pressure levels to have the same boundaries as the instrument pressure levels
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_model_levels, surface to TOA
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels
        # (2) Re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        # Now take the column average
        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_instr_layers
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix) # H is num_obs x num_model_layers
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile) # num_obs

        # Finally, do we assimilate?
        if self.assimilate:
            # Do we add a 'model error' to the retrieval precision?
            if self.add_model_error[self.tracer]:
                model_profile_error = self.std_profiles[obs_nums]
                mod_dtc = np.einsum('ij,ij->i', H**2, model_profile_error**2)
                # mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
                tot_dtc = mod_dtc+meas_dtc
            else:
                tot_dtc = meas_dtc
        else:
            tot_dtc = self.unassim_mdm**2 * np.ones_like(model_tc)

        # Filter here for assimilation criteria not available when inputs are prepared. E.g., check if modeled surface
        # pressure is off from instrument surface pressure by more than X mb.
        try:
            surf_pres_tolerance = self.rcf.get('satellite.CH4.TROPOMI.tolerance.surface_pressure', 'float') # Pa
            surf_pres_diff = np.abs(instr_pres_levels[:,0] - model_psurf)
            outside_tol = surf_pres_diff > surf_pres_tolerance
            if np.any(outside_tol):
                tot_dtc[outside_tol] = self.unassim_mdm**2
        except KeyError:
            outside_tol = np.zeros(len(tot_dtc), bool)
            outside_tol[:] = False # just to be sure

        # Finally, do we assimilate?
        if not self.assimilate:
            tot_dtc = self.unassim_mdm**2 * np.ones_like(tot_dtc)

        # We are not adding or correcting for bias, the following is to work with general code where we may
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

        ret_array = np.zeros(n_obs, bool) # valid departures
        ret_array[:] = True
        if np.any(outside_tol):
            ret_array[outside_tol] = False

        return ret_array

class TROPOMI_GSFC(TROPOMI):

    def __init__(self, *args, **kwargs):
        super(TROPOMI_GSFC, self).__init__(*args, **kwargs)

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

        # Retrieved XCH4 and its precision are given in ppb
        xgas_var = self.rcf.get('satellite.CH4.TROPOMI.xgas_var')
        xgas_error_var = self.rcf.get('satellite.CH4.TROPOMI.xgas_error_var')
        meas_tc = self.input_vars[instrument][xgas_var][instr_index] # from the instrument group of the input file
        meas_dtc = self.input_vars[instrument][xgas_error_var][instr_index]**2 # the variance, not the standard deviation
        # In the TROPOMI input file, vertical ordering is TOA to surface, opposite of TM5, so we need to flip all input layered variables
        # Instead of pressure levels, TROPOMI provides dry air subcolumns in mol/m^2
        dry_air_subcols = self.input_vars[instrument]['dry_air_subcolumns'][instr_index].astype(np.float64) # TOA to ground
        # The prior profile, in mol/m^2
        prior_profile = self.input_vars[instrument]['methane_profile_apriori'][instr_index].astype(np.float64) # TOA to ground
        # Convert the prior profile to ppb
        prior_profile = 1.0E9 * (prior_profile/dry_air_subcols) # ppb
        # Now convert the dry air subcolumns to Pa, the unit of choice in TM5
        dry_air_subcols = dry_air_subcols * self.mol_wt_air * 1.0E-3 * self.grav # Pa
        # The (unitless) column averaging kernel
        col_ak = self.input_vars[instrument]['column_averaging_kernel'][instr_index].astype(np.float64) # TOA to ground
        # Construct the TROPOMI pressure levels
        instr_pres_levels = np.zeros((dry_air_subcols.shape[0], dry_air_subcols.shape[1]+1), dtype=np.float64)
        instr_pres_levels[:,1:] = np.cumsum(dry_air_subcols, axis=1) # Pa, TOA to ground

        # Now flip all the input quantities
        instr_pres_levels = instr_pres_levels[:,::-1] # Pa, ground to TOA
        col_ak = col_ak[:,::-1] # ground to TOA
        dry_air_subcols = dry_air_subcols[:,::-1] # Pa, ground to TOA
        prior_profile = prior_profile[:,::-1] # ppb, ground to TOA

        # Construct the pressure weights
        total_dry_airmass = np.sum(dry_air_subcols, axis=1) # Pa
        pres_weights = dry_air_subcols/total_dry_airmass[:,np.newaxis] # ground to TOA
        del dry_air_subcols # save memory

        # Squeeze the model profile onto the instrumental grid in two steps,
        # (1) Re-calculate the model pressure levels to have the same boundaries as the instrument pressure levels
        model_pres_levels = np.outer(model_psurf, self.BT) + self.AT # num_obs x num_levels
        m = (instr_pres_levels[:,0] - instr_pres_levels[:,-1])/(model_pres_levels[:,0] - model_pres_levels[:,-1])
        c1 = instr_pres_levels[:,0] - m*model_pres_levels[:,0]
        c2 = instr_pres_levels[:,-1] - m*model_pres_levels[:,-1]
        c = 0.5*(c1+c2) # m and c are vectors of dimension num_obs
        model_pres_levels = model_pres_levels * m[:,np.newaxis] + c[:,np.newaxis] # num_obs x num_levels
        # (2) Re-bin the model profile onto the retrieval levels
        squeezed_model_profile, redistrib_matrix, status = interpolate_fields.inv_rebin_arr(
            model_pres_levels, model_profile, instr_pres_levels[:, 1:-1]) # redistrib_matrix is num_obs x out_layers x in_layers
        if status != 0:
            raise RuntimeError('Error from f2py routine')

        # Now take the column average
        W = col_ak * pres_weights # both col_ak and pres_weights are num_obs x num_layers
        H = np.einsum('ij,ijk->ik', W, redistrib_matrix)
        model_tc = np.einsum('ij,ij->i', W, squeezed_model_profile) + np.einsum('ij,ij->i', pres_weights - W, prior_profile)

        # Do we add a 'model error' to the retrieval precision?
        if self.add_model_error[self.tracer]:
            model_profile_error = self.std_profiles[obs_nums]
            mod_dtc = np.einsum('ij,ij->i', H**2, model_profile_error**2)
            # mod_dtc = self.modeled_column_avg_err[obs_nums]**2 # from the track file
            tot_dtc = mod_dtc+meas_dtc
        else:
            tot_dtc = meas_dtc

        # Filter here for assimilation criteria not available when inputs are prepared. E.g., check if modeled surface
        # pressure is off from instrument surface pressure by more than X mb.
        try:
            surf_pres_tolerance = self.rcf.get('satellite.CH4.TROPOMI.tolerance.surface_pressure', 'float') # Pa
            surf_pres_diff = np.abs(instr_pres_levels[:,0] - model_psurf)
            outside_tol = surf_pres_diff > surf_pres_tolerance
            if np.any(outside_tol):
                tot_dtc[outside_tol] = self.unassim_mdm**2
        except KeyError:
            outside_tol = np.zeros(len(tot_dtc), bool)
            outside_tol[:] = False # just to be sure

        # Finally, do we assimilate?
        if not self.assimilate:
            tot_dtc = self.unassim_mdm**2 * np.ones_like(tot_dtc)

        # We are not adding or correcting for bias, the following is to work with general code where we may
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
        if np.any(outside_tol):
            ret_array[outside_tol] = False

        return ret_array

class TROPOMI_GSFC_F2PY(TROPOMI):

    def __init__(self, *args, **kwargs):
        super(TROPOMI_GSFC_F2PY, self).__init__(*args, **kwargs)

    def ApplyAllAveragingKernel(self, obs_nums):
        n_obs = len(obs_nums) # obs_nums contains the indices of the region/tracer in the track file being processed, not consecutive when there are multiple instruments
        model_profile = self.profiles[obs_nums] # the modeled profiles from the track file
        model_psurf = self.psurf_model[obs_nums] # the modeled surface pressure from the track file
        model_profile_error = self.std_profiles[obs_nums] # stddev of modeled mole fraction (profile)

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

        # Now the input variables
        xgas_var = self.rcf.get('satellite.CH4.TROPOMI.xgas_var')
        xgas_error_var = self.rcf.get('satellite.CH4.TROPOMI.xgas_error_var')
        meas_tc = self.input_vars[instrument][xgas_var][instr_index] # ppb
        meas_dtc = self.input_vars[instrument][xgas_error_var][instr_index] # ppb
        dryair_partial_cols = self.input_vars[instrument]['dry_air_subcolumns'][instr_index].astype(np.float64) # mol/m^2, TOA to ground
        col_ak = self.input_vars[instrument]['column_averaging_kernel'][instr_index].astype(np.float64) # unitless, TOA to ground
        prior_profile = self.input_vars[instrument]['methane_profile_apriori'][instr_index].astype(np.float64) # mol/m^2, TOA to ground

        mismatches, J, departures, valid_deps = tropomi_ch4.applyaveragingkernel(
            model_profile, model_profile_error, model_psurf, meas_tc, meas_dtc, self.AT, self.BT,
            dryair_partial_cols, col_ak, prior_profile, int(self.add_model_error[self.tracer]))

        self.J_obs_satellite += J
        self.departures[obs_nums,:] = departures

        self.mismatches['input_index'].extend(index)
        self.mismatches['modeled_column'].extend(mismatches[:,0])
        self.mismatches['measured_column'].extend(mismatches[:,1])
        self.mismatches['sigma_column'].extend(mismatches[:,2])
        self.mismatches['track_index'].extend(obs_nums)
        self.mismatches['instrument_index'].extend(instr_index)
        self.mismatches['bias_correction'].extend(np.zeros(len(obs_nums), np.float64))
        del mismatches

        return valid_deps
