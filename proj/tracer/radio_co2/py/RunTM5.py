#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from Utilities import checkDir
import os, glob, pickle
from datetime import datetime, timedelta
import numpy as np
from netCDF4 import Dataset
from dateutil.relativedelta import relativedelta

from RunTM5_base import RunTM5 as RunTM5_base
from RunTM5_base import Observations
from Emissions import Emissions
from helper_functions import my_Dataset

class RunTM5(RunTM5_base):
    """
    This class extends the capabilities of RunTM5 with the ability to add a constraint on flux totals. Each constraint is
    read in the form of an array with the same shape as the emission array, so that a dot product between the two gives
    the flux total. Also read in is the total that's supposed to be, and its uncertainty. Assume that we're doing this
    after a call to self.SetupEmission, so that the structure self.Emission is present. Also, instead of reading in a bunch
    of vectors to dot this with, we will construct the vectors from conditions such as 'total in 2005 for category X over
    regions defined by mask_arrays was Y with uncertainty Z'.
    """

    def __init__(self, *args, **kwargs):
        super(RunTM5, self).__init__(*args, **kwargs)
        # define some aircraft bins here
        self.aircraft_sample_bins = {
            'DND': {'DND1': (500., 750.), 'DND2': (3500., 4500.)},
            'WGC': {'WGC1': (160., 560.), 'WGC2': (2800., 3300.)},
            'LEF': {'LEF1': (550., 800.), 'LEF2': (2600., 3300.)},
            'ESP': {'ESP1': (150., 500.), 'ESP2': (3500., 4500.)},
            'CMA': {'CMA1': (150., 500.), 'CMA2': (1800., 2400.), 'CMA3': (3500., 4500.)},
            'NHA': {'NHA1': (150., 500.), 'NHA2': (1800., 2700.), 'CMA3': (3500., 4500.)},
            }

    def SetupSatObservations(self):
        sat_split_period = self.rcf.get('output.satellite.split.period')
        if sat_split_period == 'm':
            startTime = datetime(self.StartTime.year, self.StartTime.month, 1, 0, 0, 0)
            d_time = relativedelta(months=1)
        elif sat_split_period == 'd':
            startTime = datetime(self.StartTime.year, self.StartTime.month, self.StartTime.day, 0, 0, 0)
            d_time = timedelta(days=1)
        else:
            raise ValueError("Invalid split period %s specified"%sat_split_period)

        curTime = startTime
        while curTime < self.EndTime:
            StartTuple = curTime.timetuple()[:6]
            EndTuple = (curTime + d_time).timetuple()[:6]

            obs = Observations(StartTuple, EndTuple)
            obs.create_sat_observation_structure()
            # Since CO2_ff and CO2_nat will have the same obs, we can just read the obs once
            read_co2 = False
            for tracer in obs.species:
                obsfill=obs.get_class_from_name(obs.SatObservation[tracer]['obs_class'])(StartTuple, EndTuple)
                obsfill.SatObservation=obs.SatObservation
                if tracer in ['CO2_nat', 'CO2_ff']:
                    if not read_co2:
                        obsfill()
                        read_co2 = True
                        co2_tracer = tracer
                    else:
                        obsfill.SatObservation[tracer] = obsfill.SatObservation[co2_tracer]
                else:
                    obsfill()

            obs.writeSatFile()
            curTime = curTime + d_time

    def SetupPointObservations(self):

        point_split_period = self.rcf.get('output.point.split.period', default='a')
        if point_split_period == 'a':
            startTime = self.StartTime
            d_time = self.EndTime - self.StartTime
        elif point_split_period == 'y':
            startTime = datetime(self.StartTime.year, 1, 1, 0, 0, 0)
            d_time = relativedelta(years=1)
        elif point_split_period == 'm':
            startTime = datetime(self.StartTime.year, self.StartTime.month, 1, 0, 0, 0)
            d_time = relativedelta(months=1)
        elif point_split_period == 'd':
            startTime = datetime(self.StartTime.year, self.StartTime.month, self.StartTime.day, 0, 0, 0)
            d_time = timedelta(days=1)
        else:
            raise ValueError("Invalid split period %s specified"%point_split_period)

        curTime = startTime
        while curTime < self.EndTime:
            StartTuple = curTime.timetuple()[:6]
            EndTuple = (curTime+d_time).timetuple()[:6]

            obs = Observations(StartTuple, EndTuple)
            obs.create_point_observation_structure()
            # Since CO2_ff and CO2_nat will have the same obs, we can just read the obs once
            read_co2 = False
            for tracer in obs.species:
                obsfill=obs.get_class_from_name(obs.PointObservation[tracer]['obs_class'])(StartTuple, EndTuple)
                obsfill.PointObservation=obs.PointObservation

                # Do we create a new site dictionary or do we load a previous one?
                if point_split_period in ['y', 'm', 'd']:
                    new_site_dict = (curTime==startTime)
                else:
                    new_site_dict = True

                if tracer in ['CO2_nat', 'CO2_ff']:
                    if not read_co2:
                        obsfill(new_site_dict=new_site_dict)
                        read_co2 = True
                        co2_tracer = tracer
                    else:
                        obsfill.PointObservation[tracer] = obsfill.PointObservation[co2_tracer]
                else:
                    obsfill(new_site_dict=new_site_dict)

            obs.writePointFile()
            curTime = curTime + d_time

            # raw_input('Wrote file for %s, press Enter to go to next time interval '%(curTime-d_time).strftime('%Y-%m-d'))

    def constructConstraint(self, tracer, category_list, t_start, t_end, mask_arrays):
        """
        Construct a vector that imposes a constraint like 'the total flux from categories C1, C2 ... Cn between t_start and
        t_end over a region defined by mask_arrays[regions] should be X +/- Y'
        """
        if t_start < self.StartTime:
            sys.stderr.write("Warning: constraint is from %s, but simulation starts later, from %s\n"%(t_start.strftime("%c"), self.StartTime.strftime("%c")))
        if t_end > self.EndTime:
            sys.stderr.write("Warning: constraint is up to %s, but simulation ends earlier, at %s\n"%(t_end.strftime("%c"), self.EndTime.strftime("%c")))
        # First get a structure with all zeros in the shape of the emission vector
        alpha = self.Emission.zeros_like()
        for region in alpha['regions']:
            for category in alpha[region][tracer]['categories']:
                if not category in category_list:
                    continue
                start_times = alpha[region][tracer][category]['time_interval']['time_start']
                end_times = alpha[region][tracer][category]['time_interval']['time_end']
                for i, (t1, t2) in enumerate(zip(start_times, end_times)):
                    if t1 >= t_end or t2 <= t_start:
                        continue
                    t_lower = max(t1, t_start)
                    t_upper = min(t2, t_end)
                    overlap = (t_upper-t_lower).total_seconds()/(t2-t1).total_seconds()
                    # fluxes are specified in Kg tracer/gridcell/second, so alpha needs to have
                    # unit conversion to per time interval
                    dt = (t2-t1).total_seconds()
                    alpha[region][tracer][category]['emission_data'][i,:,:] = overlap * dt * mask_arrays[region]
        return alpha

    def readConstraints(self):
        self.num_constraints = self.rcf.get('emission.total.constraints', 'int', default=0)
        if self.num_constraints > 0:
            self.emis_constraints = dict()
        for i in range(1,self.num_constraints+1):
            tracer = self.rcf.get('emission.total.constraint.%02i.tracer'%i)
            cat_list = self.rcf.get('emission.total.constraint.%02i.categories'%i).split(',')
            t_start = datetime.strptime(self.rcf.get('emission.total.constraint.%02i.time.start'%i), '%Y-%m-%d')
            t_end   = datetime.strptime(self.rcf.get('emission.total.constraint.%02i.time.end'%i),   '%Y-%m-%d')
            file_name = self.rcf.get('emission.total.constraint.%02i.maskfile'%i)
            var_name = self.rcf.get('emission.total.constraint.%02i.varname'%i, default='T3_REGION')
            region_name = self.rcf.get('emission.total.constraint.%02i.region'%i)
            reg_list_attr = self.rcf.get('emission.total.constraint.%02i.regionlist'%i, default='REGION_NAMES')
            mask_dict = self.makeMaskArray(file_name, region_name, var_name, reg_list_attr)
            alpha = self.constructConstraint(tracer, cat_list, t_start, t_end, mask_dict)
            # If the constraint is specified over a time period which is not entirely contained
            # within the simulation time, calculate the fraction and use that total
            if t_start > self.EndTime or t_end < self.StartTime:
                tot_emis = 0.0
                err_emis = 1.0
            elif t_start < self.StartTime or t_end > self.EndTime:
                tmin = max(t_start, self.StartTime)
                tmax = min(t_end, self.EndTime)
                frac = (tmax-tmin).total_seconds()/(t_end-t_start).total_seconds()
                tot_emis = frac * self.rcf.get('emission.total.constraint.%02i.total'%i, 'float')
                err_emis = 0.01 * np.abs(tot_emis)
            else:
                tot_emis = self.rcf.get('emission.total.constraint.%02i.total'%i, 'float')
                err_emis = self.rcf.get('emission.total.constraint.%02i.error'%i, 'float')
            self.emis_constraints['constraint_%02i'%i] = {'alpha': alpha, 'total': tot_emis, 'error': err_emis}

    def ConstraintCost(self):
        if self.num_constraints == 0:
            return 0.0

        self.constraint_mismatches = np.zeros(self.num_constraints, np.float64) # (\alpha^T x - p) in the notes

        # read the current emissions, since self.Emission does not contain the current emissions
        emis = self.Emission.zeros_like()
        with my_Dataset(self.emission_file_name, 'r') as fid:
            for region in emis['regions']:
                for tracer in emis[region]['tracers']:
                    for category in emis[region][tracer]['categories']:
                        emis[region][tracer][category]['emission_data'] = \
                            fid.groups[region].groups[tracer].groups[category].variables['emission'][:]
        J_con = 0.0
        for i_con in range(self.num_constraints):
            con_name = 'constraint_%02i'%(i_con+1)
            constraint = self.emis_constraints[con_name]
            emis_total = 0.0
            for region in emis['regions']:
                for tracer in emis[region]['tracers']:
                    for category in emis[region][tracer]['categories']:
                        emis_total += sum( emis[region][tracer][category]['emission_data'] * \
                            constraint['alpha'][region][tracer][category]['emission_data'] )
            self.constraint_mismatches[i_con] = emis_total - constraint['total'] # (\alpha^T x - p)
            J_con += 0.5 * (self.constraint_mismatches[i_con]/constraint['error'])**2
        return J_con

    def ConstraintGradient(self):
        gradient = None
        for i in range(self.num_constraints):
            con_name = 'constraint_%02i'%(i+1)
            constraint = self.emis_constraints[con_name]
            alpha = constraint['alpha']
            vec_alpha = self.preco.struct2state(alpha, None, None)
            vec_alpha = vec_alpha * (self.constraint_mismatches[i]/constraint['error']**2)
            if gradient == None:
                gradient = self.preco.g_to_gc(vec_alpha)
            else:
                gradient += self.preco.g_to_gc(vec_alpha)
        return gradient

    def addConstraintGradient(self, adj_emis_model):
        # Adds the gradient due to constraints on the adjoint emissions in model space
        for i in range(self.num_constraints):
            con_name = 'constraint_%02i'%(i+1)
            constraint = self.emis_constraints[con_name]
            alpha = constraint['alpha']
            forcing = self.constraint_mismatches[i]/constraint['error']**2
            for region in self.region_names:
                for tracer in self.species:
                    categories = self.Emission[region][tracer]['categories']
                    for cat in categories:
                        adj_emis_model[region][tracer][cat]['emission_data'] += \
                            forcing * alpha[region][tracer][cat]['emission_data']
        return adj_emis_model

    def CalculateCosts(self):
        self.J_bg = 0.5*sum(self.state_preco*self.state_preco)
        self.J_obs = self.ObservationCost()
        self.J_con = self.ConstraintCost()
        self.J_tot = self.J_bg + self.J_obs + self.J_con
        return self.J_tot

    def CalculateGradient(self):
        adjoint_emission_model, adjoint_iniconc_model, adjoint_parameter_model = self.ReadAdjointState()
        adjoint_emission_model = self.addConstraintGradient(adjoint_emission_model)
        self.adjoint_state_model = self.preco.struct2state(adjoint_emission_model,adjoint_iniconc_model,adjoint_parameter_model)
        self.adj_state_norm = np.linalg.norm(self.adjoint_state_model) # Just the observations
        self.adjoint_state_preco = self.preco.g_to_gc(self.adjoint_state_model) # Convert g to preconditioned space (g_c)
        # This gradient is just the gradient of J_obs. To get the total gradient we have to add x_c
        self.adjoint_state_preco = self.adjoint_state_preco + self.state_preco
        # In addition, the gradient from emission constraints
        #if self.num_constraints > 0:
            #self.adjoint_state_preco = self.adjoint_state_preco + self.ConstraintGradient()
        self.adj_state_norm_preco = np.linalg.norm(self.adjoint_state_preco)

    def makeMaskArray(self, region_file, region_name, var_name, attr_name):
        """
        Given a mask on a global grid (like the masks used to sum up emissions in VPP), construct a mask array
        per region containing the fraction of each grid cell within the region.
        """
        with my_Dataset(region_file, 'r') as fid:
            region_names = [s.strip() for s in getattr(fid, attr_name).split(',')]
            idx = region_names.index(region_name)
            region_mask = float64(fid.variables[var_name][idx])
        nlat, nlon = region_mask.shape
        msk_dx = 360.0/nlon
        msk_dy = 180.0/nlat
        lat_bounds = np.linspace(-90.,90.,nlat+1)
        lon_bounds = np.linspace(-180.,180.,nlon+1)
        mask_array = {}
        for i_reg, region in enumerate(self.region_names):
            xbeg = self.xbeg[i_reg]
            xend = self.xend[i_reg]
            ybeg = self.ybeg[i_reg]
            yend = self.yend[i_reg]
            im = self.im[i_reg]
            jm = self.jm[i_reg]
            dx = (xend-xbeg)/im
            dy = (yend-ybeg)/jm
            lat_beg_idx = lat_bounds.searchsorted(ybeg)
            lat_end_idx = lat_bounds.searchsorted(yend)
            lon_beg_idx = lon_bounds.searchsorted(xbeg)
            lon_end_idx = lon_bounds.searchsorted(xend)
            sub_msk = region_mask[lat_beg_idx:lat_end_idx, lon_beg_idx:lon_end_idx]
            mask_array[region] = np.zeros((jm, im), float64)
            fine_lats = np.linspace(ybeg, yend, sub_msk.shape[0]+1)
            fine_lons = np.linspace(xbeg, xend, sub_msk.shape[1]+1)
            for i in range(im):
                for j in range(jm):
                    x1 = xbeg + i*dx
                    x2 = x1 + dx
                    y1 = ybeg + j*dy
                    y2 = y1 + dy
                    i1 = fine_lons.searchsorted(x1)
                    i2 = fine_lons.searchsorted(x2)
                    j1 = fine_lats.searchsorted(y1)
                    j2 = fine_lats.searchsorted(y2)
                    mask_array[region][j,i] = average(sub_msk[j1:j2, i1:i2])

        # now zero out regions in coarser regions that belong to finer regions
        for i_reg in range(self.nregions-1):
            c_reg = i_reg + 1 # child region
            xbeg = self.xbeg[i_reg]
            xend = self.xend[i_reg]
            ybeg = self.ybeg[i_reg]
            yend = self.yend[i_reg]
            im = self.im[i_reg]
            jm = self.jm[i_reg]
            lats = np.linspace(ybeg, yend, jm+1)
            lons = np.linspace(xbeg, xend, im+1)
            dx = (xend-xbeg)/im
            dy = (yend-ybeg)/jm
            # the child's limits
            c_xbeg = self.xbeg[c_reg] + dx
            c_xend = self.xend[c_reg] - dx
            c_ybeg = self.ybeg[c_reg] + dy
            c_yend = self.yend[c_reg] - dy
            i1 = lons.searchsorted(c_xbeg)
            i2 = lons.searchsorted(c_xend)
            j1 = lats.searchsorted(c_ybeg)
            j2 = lats.searchsorted(c_yend)
            mask_array[self.region_names[i_reg]][j1:j2, i1:i2] = 0.0

            # similarly, in the finer region the boundary cells come from the coarser region
            c_xbeg = self.xbeg[c_reg]
            c_xend = self.xend[c_reg]
            c_ybeg = self.ybeg[c_reg]
            c_yend = self.yend[c_reg]
            c_im = self.im[c_reg]
            c_jm = self.jm[c_reg]
            c_dx = (c_xend - c_xbeg)/c_im
            c_dy = (c_yend - c_ybeg)/c_jm
            xref = int(dx/c_dx)
            yref = int(dy/c_dy)
            mask_array[self.region_names[c_reg]][:yref, :] = 0.0
            mask_array[self.region_names[c_reg]][-yref:, :] = 0.0
            mask_array[self.region_names[c_reg]][:, :xref] = 0.0
            mask_array[self.region_names[c_reg]][:, -xref:] = 0.0

        return mask_array

    def GetMatchingPointPairs(self, input_file, output_file):
        # define the time, lat, lon and alt thresholds
        time_thresh = self.rcf.get('C14.CO2.obs_match.time.threshold', 'float', default=10.0) # seconds
        lat_thresh  = self.rcf.get('C14.CO2.obs_match.lat.threshold',  'float', default=0.25) # degrees
        lon_thresh  = self.rcf.get('C14.CO2.obs_match.lon.threshold',  'float', default=0.25) # degrees
        alt_thresh  = self.rcf.get('C14.CO2.obs_match.alt.threshold',  'float', default=100.0) # meters

        # define an arbitrary time origin for converting datetime objects to seconds
        time_origin = datetime(2000,1,1,0,0,0)

        # load the station IDs for C14
        station_id_file = os.path.join(self.rcf.get('output.point.input.dir'), 'C_D14C_site_codes.dict')
        with open(station_id_file, 'r') as fid:
            station_dict = pickle.load(fid)

        ret_dict = {}
        self.mismatched_samples = {}
        with my_Dataset(input_file, 'r') as ip_fid, my_Dataset(output_file, 'r') as op_fid:
            for region, region_gid in op_fid.groups.items():
                ret_dict[region] = {}
                self.mismatched_samples[region] = {}

                co2_ids = region_gid.groups['CO2_nat'].variables['id'][:] - 1
                cd14c_ids = region_gid.groups['C_D14C'].variables['id'][:] - 1

                co2_stat_ids = ip_fid.groups['CO2_nat'].variables['station_id'][:][co2_ids]
                cd14c_stat_ids = ip_fid.groups['C_D14C'].variables['station_id'][:][cd14c_ids]
                s1 = np.unique(co2_stat_ids)
                s2 = np.unique(cd14c_stat_ids)
                new_ids = np.array([this_id for this_id in s2 if not this_id in s1]) # are there C_D14C station ids that don't have CO2 obs?
                old_ids = np.array([this_id for this_id in s2 if     this_id in s1])

                if len(new_ids) > 0:
                    print("In region", region, "the following C_D14C station IDs are not in CO2_nat", new_ids)

                # Read the input times and lats/lons/alts
                co2_times = [datetime(*d) for d in ip_fid.groups['CO2_nat'].variables['date_components'][:][co2_ids]]
                co2_times = np.array([(d - time_origin).total_seconds() for d in co2_times])
                c14_times = [datetime(*d) for d in ip_fid.groups['C_D14C'].variables['date_components'][:][cd14c_ids]]
                c14_times = np.array([(d - time_origin).total_seconds() for d in c14_times])
                co2_lats = ip_fid.groups['CO2_nat'].variables['lat'][:][co2_ids]
                c14_lats = ip_fid.groups['C_D14C'].variables['lat'][:][cd14c_ids]
                co2_lons = ip_fid.groups['CO2_nat'].variables['lon'][:][co2_ids]
                c14_lons = ip_fid.groups['C_D14C'].variables['lon'][:][cd14c_ids]
                co2_alts = ip_fid.groups['CO2_nat'].variables['alt'][:][co2_ids]
                c14_alts = ip_fid.groups['C_D14C'].variables['alt'][:][cd14c_ids]

                # No sense in matching obs that are not going to be assimilated, so read the value for checking that
                c14_unassim_mdm = self.rcf.get('C_D14C.point.unassimilate.mdm', 'float')
                c14_obs_err = ip_fid.groups['C_D14C'].variables['mixing_ratio_error'][:][cd14c_ids]

                # Now match, looping through C14 station IDs
                matched = np.zeros(len(cd14c_ids), bool)
                matched[:] = False
                co2_to_c14 = np.zeros(len(co2_ids), np.int32)
                co2_to_c14[:] = -999
                # If a particular element of co2_to_c14 is i, then that c12 obs is paired with the i-th c14 obs
                c14_to_co2 = np.zeros(len(cd14c_ids), np.int32)
                c14_to_co2[:] = -999
                # If a particular element of c14_to_co2 is i, then that c14 obs is paired with the i-th c12 obs

                all_c14_stat_ids = old_ids # only those C14 obs which have corresponding C12 obs

                for stat_id in all_c14_stat_ids:
                    self.mismatched_samples[region][stat_id] = {
                        'time': 0, 'lat': 0, 'lon': 0, 'alt': 0, 'non_assim': 0,
                        'times': [], 'lats': [], 'lons': [], 'alts': [],
                        }

                    co2_idx = np.where(co2_stat_ids == stat_id)[0]
                    c14_idx = np.where(cd14c_stat_ids == stat_id)[0]

                    # create pointers to original arrays
                    to_orig_co2 = np.arange(len(co2_ids))[co2_idx]
                    to_orig_c14 = np.arange(len(cd14c_ids))[c14_idx]

                    co2_this_times = co2_times[co2_idx]
                    c14_this_times = c14_times[c14_idx]

                    for c14_i, t in enumerate(c14_this_times):
                        co2_i = np.argmin(np.abs(t-co2_this_times))

                        # Now check whether the times and locations really match
                        true_match = np.abs(t-co2_this_times[co2_i]) <= time_thresh
                        true_match = true_match and np.abs(co2_lats[co2_idx][co2_i] - c14_lats[c14_idx][c14_i]) <= lat_thresh
                        true_match = true_match and np.abs(co2_lons[co2_idx][co2_i] - c14_lons[c14_idx][c14_i]) <= lon_thresh
                        true_match = true_match and np.abs(co2_alts[co2_idx][co2_i] - c14_alts[c14_idx][c14_i]) <= alt_thresh

                        # Also whether this C14 obs is being assimilated, i.e., if we should even bother matching
                        true_match = true_match and c14_obs_err[c14_idx][c14_i] < c14_unassim_mdm/2.0

                        # Keep track of how many samples could not be matched for what reason
                        if np.abs(t-co2_this_times[co2_i]) > time_thresh:
                            t1 = time_origin + timedelta(seconds=t)
                            t2 = time_origin + timedelta(seconds=co2_this_times[co2_i])
                            self.mismatched_samples[region][stat_id]['times'].append((t1, t2))
                            self.mismatched_samples[region][stat_id]['time'] += 1

                        if np.abs(co2_lats[co2_idx][co2_i] - c14_lats[c14_idx][c14_i]) > lat_thresh:
                            self.mismatched_samples[region][stat_id]['lats'].append((c14_lats[c14_idx][c14_i], co2_lats[co2_idx][co2_i]))
                            self.mismatched_samples[region][stat_id]['lat'] += 1

                        if np.abs(co2_lons[co2_idx][co2_i] - c14_lons[c14_idx][c14_i]) > lon_thresh:
                            self.mismatched_samples[region][stat_id]['lons'].append((c14_lons[c14_idx][c14_i], co2_lons[co2_idx][co2_i]))
                            self.mismatched_samples[region][stat_id]['lon'] += 1

                        if np.abs(co2_alts[co2_idx][co2_i] - c14_alts[c14_idx][c14_i]) > alt_thresh:
                            self.mismatched_samples[region][stat_id]['alts'].append((c14_alts[c14_idx][c14_i], co2_alts[co2_idx][co2_i]))
                            self.mismatched_samples[region][stat_id]['alt'] += 1

                        if c14_obs_err[c14_idx][c14_i] >= c14_unassim_mdm/2.0:
                            self.mismatched_samples[region][stat_id]['non_assim'] += 1

                        if not true_match:
                            continue

                        # This is a bona fide match
                        orig_c14_idx = to_orig_c14[c14_i]
                        orig_co2_idx = to_orig_co2[co2_i]
                        co2_to_c14[orig_co2_idx] = orig_c14_idx
                        c14_to_co2[orig_c14_idx] = orig_co2_idx
                        matched[orig_c14_idx] = True

                if not np.all(matched):
                    unmatched_idx = np.where(~matched)[0]
                    unmatched_station_ids, unmatched_count = np.unique(cd14c_stat_ids[unmatched_idx], return_counts=True)
                    print("Stations IDs of unmatched indices")
                    print("=================================")

                    for un_id, un_ct in zip(unmatched_station_ids, unmatched_count):
                        try:
                            print('%5i --> %s/%s'%\
                                (un_id, station_dict[un_id]['type'], station_dict[un_id]['code']))
                        except KeyError:
                            print('%5i --> %s/%s'%\
                                (un_id, station_dict[un_id]['site_category'], station_dict[un_id]['site_code']))

                        if un_id in self.mismatched_samples[region]:
                            print("          %4i time, %4i lat, %4i lon, %4i alt, %4i non-assim, %4i total unmatched"%\
                            (self.mismatched_samples[region][un_id]['time'], self.mismatched_samples[region][un_id]['lat'], \
                            self.mismatched_samples[region][un_id]['lon'], self.mismatched_samples[region][un_id]['alt'], \
                            self.mismatched_samples[region][un_id]['non_assim'], un_ct))
                            try:
                                self.mismatched_samples[region][un_id]['code'] = station_dict[un_id]['code']
                            except KeyError:
                                self.mismatched_samples[region][un_id]['code'] = station_dict[un_id]['site_code']

                # Now check that the matches are really matches
                false_matches = []
                for c14_i, co2_i in enumerate(c14_to_co2):
                    if not matched[c14_i]:
                        continue

                    real_match = True
                    real_match = real_match and (np.abs(co2_lats[co2_i]-c14_lats[c14_i]) <= lat_thresh)
                    real_match = real_match and (np.abs(co2_lons[co2_i]-c14_lons[c14_i]) <= lon_thresh)
                    real_match = real_match and (np.abs(co2_alts[co2_i]-c14_alts[c14_i]) <= alt_thresh)
                    real_match = real_match and (np.abs(co2_times[co2_i]-c14_times[c14_i]) <= time_thresh)

                    if not real_match:
                        false_matches.append(c14_i)

                if len(false_matches) > 0:
                    raise RuntimeError("The following C14 indices were wrongly matched", false_matches)

                ret_dict[region] = {'12 to 14': co2_to_c14, '14 to 12': c14_to_co2, 'c14 station_id': cd14c_stat_ids, 'matched': matched}

        return ret_dict

    def VerifyMeasurementCorrelation(self):
        """
        We produce measurement perturbations to do Monte Carlo simulations. This routine is to check whether the perturbations that should
        be correlated are in fact correlated by the required amount. This routine will only work if RunTM5 is instantiated without a tag,
        because it will use glob to find all the different tags.
        """
        all_tags = glob.glob(os.path.join(self.output_dir, '*'))
        all_perturb_files = [os.path.join(d, 'measurement_perturbations.nc4') for d in all_tags]
        all_files_exist = np.array([os.path.exists(f) for f in all_perturb_files])
        if not np.all(all_files_exist):
            raise RuntimeError('Not all folders have measurement perturbation files')

        ret_dict = {}
        num_files = len(all_perturb_files)
        for i, file_name in enumerate(all_perturb_files):
            with Dataset(file_name, 'r') as fid:
                gid = fid.groups['point_perturbations'].groups['point_output.nc4']
                for region, region_data in gid.groups.items():
                    if not region in ret_dict:
                        valid_indices = (region_data.groups['C_D14C'].variables['correlated_c12_index'][:] >= 0)
                        num_c14 = valid_indices.sum()
                        ret_dict[region] = {
                            'corr': region_data.groups['C_D14C'].variables['correlation'][:][valid_indices],
                            'c12_pert': np.zeros((num_files, num_c14), np.float64),
                            'c14_pert': np.zeros((num_files, num_c14), np.float64),
                            'calc_corr': np.zeros(num_c14, np.float64),
                            }
                    ret_dict[region]['c14_pert'][i] = region_data.groups['C_D14C'].variables['random_vector'][:][valid_indices]
                    idx = region_data.groups['C_D14C'].variables['correlated_c12_index'][:][valid_indices]
                    ret_dict[region]['c12_pert'][i] = region_data.groups['CO2_nat'].variables['random_vector'][:][idx]

        # We have read all perturbations, now calculate correlation coefficients
        for region, reg_data in ret_dict.items():
            num_c14 = len(reg_data['calc_corr'])
            for i in range(num_c14):
                ret_dict[region]['calc_corr'][i] = np.corrcoef(reg_data['c12_pert'][:,i], reg_data['c14_pert'][:,i])[0,1]

        return ret_dict

    def GetPointFiles(self):
        ret_dict = {'input': [], 'output': []}
        split_period = self.rcf.get('output.point.split.period', default='a') # 'm' if files are split monthly, 'd' if split daily, 'a' if no split
        indir_point = self.rcf.get('output.point.input.dir')

        if split_period == 'a':
            op_file = os.path.join(self.output_dir, 'point', 'point_output.nc4')
            ip_file = os.path.join(indir_point, 'point_input.nc4')
            if os.path.exists(op_file) and os.path.exists(ip_file):
                ret_dict['input'].append(ip_file)
                ret_dict['output'].append(op_file)

        elif split_period == 'y':
            cur_time = self.StartTime
            while cur_time < self.EndTime:
                op_file = os.path.join(self.output_dir, 'point', cur_time.strftime('point_output_%Y.nc4'))
                ip_file = os.path.join(indir_point, cur_time.strftime('point_input_%Y.nc4'))
                if os.path.exists(op_file) and os.path.exists(ip_file):
                    ret_dict['input'].append(ip_file)
                    ret_dict['output'].append(op_file)
                cur_time += relativedelta(years=1)

        elif split_period == 'm':
            cur_time = self.StartTime
            while cur_time < self.EndTime:
                op_file = os.path.join(self.output_dir, 'point', cur_time.strftime('point_output_%Y%m.nc4'))
                ip_file = os.path.join(indir_point, cur_time.strftime('point_input_%Y%m.nc4'))
                if os.path.exists(op_file) and os.path.exists(ip_file):
                    ret_dict['input'].append(ip_file)
                    ret_dict['output'].append(op_file)
                cur_time += relativedelta(months=1)

        elif split_period == 'd':
            cur_time = self.StartTime
            while cur_time < self.EndTime:
                op_file = os.path.join(self.output_dir, 'point', cur_time.strftime('point_output_%Y%m%d.nc4'))
                ip_file = os.path.join(indir_point, cur_time.strftime('point_input_%Y%m%d.nc4'))
                if os.path.exists(op_file) and os.path.exists(ip_file):
                    ret_dict['input'].append(ip_file)
                    ret_dict['output'].append(op_file)
                cur_time += timedelta(months=1)

        return ret_dict

    def CreateMeasurementPerturbations(self):
        """
        To do a Monte Carlo simulation of uncertainties, we need to perturb measurements according to their errors. However, for the
        CO2 + 14CO2 system, the perturbations of CO2 and C_D14C may be correlated. This is missing in the CreateMeasurementPerturbations
        method of the base RunTM5 class. We will implement that here. We will also skip the satellite error creation, since it's unlikely
        that we'll ever do a run with radiocarbon and satellite data.
        """
        random_error_file = os.path.join(self.output_dir, 'measurement_perturbations.nc4')
        if os.path.exists(random_error_file):
            os.remove(random_error_file)
        correlation_file = self.rcf.get('mc.4dvar.radio_co2.obs_correlation')

        point_files = self.GetPointFiles()
        if len(point_files['output']) == 0 or not self.rcf.get('adjoint.input.point', 'bool'):
            raise RuntimeError('Either point files are missing, or we are not supposed to assimilate point measurements')

        # Read the station IDs
        station_id_file = os.path.join(self.rcf.get('output.point.input.dir'), 'C_D14C_site_codes.dict')
        with open(station_id_file, 'r') as fid:
            site_dict = pickle.load(fid)

        # Now read the pre-tabulated correlations
        correlation_table = {}
        with Dataset(correlation_file, 'r') as fid:
            # for stype, tgid in fid.groups.items():
                # correlation_table[stype] = {}
                # for scode, sgid in tgid.groups.items():
                    # correlation_table[stype][scode] = {} # e.g., ['FM']['NWR']
                    # for var_name in ['corr_day', 'corr_night', 'corr_allday']:
                        # correlation_table[stype][scode][var_name] = sgid.variables[var_name][:]
            for scode, sgid in fid.groups.items():
                correlation_table[scode] = {} # e.g., ['NWR']
                for var_name in ['corr_day', 'corr_night', 'corr_allday']:
                    correlation_table[scode][var_name] = sgid.variables[var_name][:]

        with my_Dataset(random_error_file, 'w') as fid:
            grp_id = fid.createGroup('point_perturbations')

            for point_input_file, point_track_file in zip(point_files['input'], point_files['output']):
                # Match the samples and which soundings should have correlated errors
                corr_dict = self.GetMatchingPointPairs(point_input_file, point_track_file)

                with my_Dataset(point_track_file, 'r') as track_fid, my_Dataset(point_input_file, 'r') as input_fid:

                    grp_month = grp_id.createGroup(os.path.basename(point_track_file))
                    for region, region_data in track_fid.groups.items():
                        grp_region = grp_month.createGroup(region)

                        # First, create an empty perturbation dictionary
                        perturb_dict = {}
                        for tracer, tracer_data in region_data.groups.items():
                            nsamples = len(tracer_data.dimensions['samples'])
                            perturb_dict[tracer] = {
                                'perturbation': np.zeros(nsamples, np.float64),
                                'perturbed': np.zeros(nsamples, bool)}
                            perturb_dict[tracer]['perturbed'][:] = False
                            if tracer == 'C_D14C':
                                # Just for C14, also store the C12 measurements that are correlated
                                perturb_dict['C_D14C']['correlated_c12_index'] = -999 * np.ones(nsamples, np.int32)
                                perturb_dict['C_D14C']['correlation'] = np.zeros(nsamples, np.float64)

                        # Read the C14 obs times, which will determine which sort of correlation to use
                        input_id = region_data.groups['C_D14C'].variables['id'][:]-1
                        obs_utc_times = [datetime(*d) for d in input_fid.groups['C_D14C'].variables['date_components'][:][input_id]]
                        obs_lons = input_fid.groups['C_D14C'].variables['lon'][:][input_id]
                        obs_local_times = [d+timedelta(hours=l/15.0) for d,l in zip(obs_utc_times, obs_lons)]
                        # Also read the altitudes, in case we want to bin aircraft samples
                        obs_alts = input_fid.groups['C_D14C'].variables['alt'][:][input_id]

                        # Now, loop through the C14 obs and perturb them and the corresponding CO2 obs
                        num_obs_14 = len(corr_dict[region]['14 to 12'])
                        for i_14 in range(num_obs_14):
                            site_id = corr_dict[region]['c14 station_id'][i_14]
                            site_type = site_dict[site_id]['type']
                            site_code = site_dict[site_id]['code']
                            if '.' in site_code: # new style, 'WGC.NOAA'
                                scode = site_code.split('.')[0]
                            else: # old style, 'CMA'
                                scode = site_code

                            if scode in self.aircraft_sample_bins and site_type == 'AR':
                                alt_c14 = obs_alts[i_14]
                                for bin_name, bin_ends in self.aircraft_sample_bins[scode].items():
                                    if alt_c14 >= bin_ends[0] and alt_c14 <= bin_ends[1]:
                                        corr_table = correlation_table[bin_name]
                                        break
                                else:
                                    print('**** Altitude %.1f does not fall within any bin defined for %s'%(alt_c14, scode))
                                    corr_dict[region]['matched'][i_14] = False # hack so that the CO2 and C14 are perturbed independently
                            else:
                                try:
                                    corr_table = correlation_table[scode]
                                except KeyError:
                                    print('**** Site %s not found in correlation table'%scode)
                                    corr_dict[region]['matched'][i_14] = False # hack so that the CO2 and C14 are perturbed independently

                            # for stype, stdata in correlation_table.items():
                                # if scode in stdata:
                                    # corr_table = stdata[scode]
                                    # break
                            # else:
                                # print('Site %s not found in correlation table'%scode)
                                # corr_dict[region]['matched'][i_14] = False # hack so that the CO2 and C14 are perturbed independently

                            if corr_dict[region]['matched'][i_14]:
                                i_12 = corr_dict[region]['14 to 12'][i_14]
                                i_month = obs_utc_times[i_14].month - 1
                                if obs_local_times[i_14].hour in [0,1,2,3,4,5]:
                                    r = corr_table['corr_night'][i_month]
                                elif obs_local_times[i_14].hour in [11,12,13,14,15,16]:
                                    r = corr_table['corr_day'][i_month]
                                else:
                                    r = corr_table['corr_allday'][i_month]

                                corr_mat = np.array([[1., r], [r, 1.]], np.float64)
                                perts = np.random.multivariate_normal([0., 0.], corr_mat)

                                perturb_dict['C_D14C']['perturbation'][i_14] = perts[0]
                                perturb_dict['CO2_nat']['perturbation'][i_12] = perts[1]
                                perturb_dict['CO2_ff']['perturbation'][i_12] = perts[1]
                                perturb_dict['C_D14C']['perturbed'][i_14] = True
                                perturb_dict['CO2_nat']['perturbed'][i_12] = True
                                perturb_dict['CO2_ff']['perturbed'][i_12] = True

                                perturb_dict['C_D14C']['correlated_c12_index'][i_14] = i_12
                                perturb_dict['C_D14C']['correlation'][i_14] = r

                            else:
                                # This C14 obs is not matched with a C12 obs. Doesn't happen when we design our own network (e.g., NRC5000), but happens in real life
                                perturb_dict['C_D14C']['perturbation'][i_14] = np.random.standard_normal()
                                perturb_dict['C_D14C']['perturbed'][i_14] = True

                        # The remaining CO2 obs can be perturbed at will
                        remaining_idx = np.where(~perturb_dict['CO2_nat']['perturbed'])[0]
                        perts = np.random.standard_normal(len(remaining_idx))
                        for tracer in ['CO2_nat', 'CO2_ff']:
                            perturb_dict[tracer]['perturbation'][remaining_idx] = perts
                            perturb_dict[tracer]['perturbed'][remaining_idx] = True

                        # Now write those perturbations to file
                        for tracer, tracer_data in perturb_dict.items():
                            grp_tracer = grp_region.createGroup(tracer)
                            grp_tracer.createDimension('samples', len(tracer_data['perturbation']))
                            var = grp_tracer.createVariable('random_vector', np.float64, ('samples'))
                            var[:] = tracer_data['perturbation']
                            if tracer == 'C_D14C':
                                var = grp_tracer.createVariable('correlated_c12_index', np.int32, ('samples',))
                                var[:] = perturb_dict[tracer]['correlated_c12_index']
                                var = grp_tracer.createVariable('correlation', np.float64, ('samples',))
                                var[:] = perturb_dict[tracer]['correlation']

    def SetupEmissions(self, randomize=False, zero=False, **kwargs):
        """
        This will either assemble the emissions (default), or read them from a file, depending on
        an rc key, emission.read.optimized.
        """
        t1 = datetime.now()

        emisFile = self.emission_file_name
        if os.path.exists(emisFile):
            os.remove(emisFile)
        checkDir(emisFile)

        # First, process the emissions and write the emissions file
        StartTuple = self.StartTime.timetuple()[:5]
        EndTuple = self.EndTime.timetuple()[:5]
        em = Emissions(StartTuple, EndTuple, self.subdir_tag)
        em.create_emission_structure()

        read_optim_emis = self.rcf.get('emission.read.optimized', 'bool', default=False)
        if read_optim_emis:
            perturb_optim_emis = self.rcf.get('emission.read.optimized.perturb', 'bool', default=False)
            optim_emis_file = self.rcf.get('emission.read.optimized.filename')
            em.readOptimFromFile(optim_emis_file, perturb_optim_emis)
        else:
            for tracer in em.species:
                emfill=em.get_class_from_name(em.Emission[tracer]['emi_class'])(StartTuple, EndTuple, self.subdir_tag)
                emfill.Emission=em.Emission
                emfill.LoopThroughPeriods(**kwargs)

        self.Emission = em(randomize, zero)   # Write emissions and keep them in memory

        for region in self.region_names:
            for tracer in self.species:
                categories = self.Emission[region][tracer]['categories']
                for cat in categories:
                    print(region, tracer, cat, self.Emission[region][tracer][cat]['time_resolution'], ' Optimize?:', \
                    self.Emission[region][tracer][cat]['optimize'],self.Emission[region][tracer][cat]['emission_data'].shape)
                for cat_key in self.Emission[tracer]['cat_list']:
                    re = self.Emission[tracer]['cat_opt'][cat_key]
                    print('========================================')
                    print('Tracer: ',tracer,'Category marked for optimization:', cat_key)
                    for rei in re:
                        print('----->region:', rei['region'], 'error:', rei['error'])
                    print('========================================')
        print('========================================')
        print('end info parsed from emission routine')
        print('========================================')

        # Modification for MC 4DVAR
        self.readConstraints()
        # End modification

        t2 = datetime.now()
        sys.stderr.write("Emission between %s and %s assembled in %s\n"%(self.StartTime.strftime("%c"), self.EndTime.strftime("%c"), str(t2-t1)))
