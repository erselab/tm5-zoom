#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True

from Satellite_base import ApplySatelliteObs

class OCO2_Odell_simul(ApplySatelliteObs):
    """
    This class creates departures for Chris O'Dell's OCO-2 orbit simulator, assuming a unit averaging kernel.
    """
    def __init__(self, tm5Obj):
        ApplySatelliteObs.__init__(self,tm5Obj)
        self.tracer = 'CO2'
        self.only_obs_error = self.rcf.get('sat.%s.only.obs.error'%self.tracer, 'bool', default=True)

    def ApplyAveragingKernel(self, i_obs):
        model_profile = self.profiles[i_obs,:]
        std_model_profile = self.std_profiles[i_obs,:]
        model_psurf = self.psurf_model[i_obs]
        index = self.ind[i_obs]
        meas_tc = self.measured_total_col[i_obs]
        meas_dtc = self.sigma_measured_total_col[i_obs]**2 # the variance, not the standard deviation
        model_pres_levels = float64(self.AT + self.BT*model_psurf)
        # We assume that the instrument's pressure levels are the same as the model's pressure levels
        pres_weights = -diff(model_pres_levels)/model_psurf
        # Also, since the averaging kernel is 1, no need for the prior profile
        model_tc = dot(pres_weights, model_profile)
        mod_dtc = dot(pres_weights**2, model_profile**2)
        if self.only_obs_error:
            tot_dtc = meas_dtc
        else:
            tot_dtc = mod_dtc+meas_dtc
        self.mismatches.append([index, model_tc, meas_tc, tot_dtc, i_obs])
        deps = (model_tc - meas_tc)/tot_dtc # scalar
        J = 0.5 * deps * (model_tc - meas_tc)
        self.J_obs_satellite += J
        self.departures[i_obs,:] = pres_weights*deps
        return True

    def cleanInputData(self):
        del self.sample_times, self.latitude, self.longitude
        try:
            del self.profiles, self.std_profiles, self.psurf_model, self.ind, self.measured_total_col
            del self.sigma_measured_total_col, self.nsamples, self.sampling_strategy
        except AttributeError:
            print 'Track variables not read in, so nothing to clean'
