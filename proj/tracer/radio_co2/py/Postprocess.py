#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os, shutil
from glob import glob
import numpy as np
from datetime import datetime, timedelta
from collections import defaultdict
from scipy import interpolate
from netCDF4 import Dataset

from helper_functions import my_Dataset, get_tqdm_cols
from Postprocess_CO2 import ObsPack_OCO2_ACOS

# Optional module
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm
if sys.version_info > (3,3,0):
    tqdm_cols = None
else:
    tqdm_cols = get_tqdm_cols()

class Postprocess(ObsPack_OCO2_ACOS):
    """
    A class to post-process CO2 from the three-species inversion of CO2_nat, CO2_ff, and C.D14C. The chief
    difference is that CO2_nat + CO2_ff is one tracer, which has to be compared to measurements.
    """
    def __init__(self, *args, **kwargs):
        super(Postprocess, self).__init__(*args, **kwargs)
        self.tracer_comb = {'CO2': ['CO2_nat', 'CO2_ff'], 'C_D14C': ['C_D14C']}
        self.tracer_nums = {'CO2_nat': 0, 'CO2_ff': 1, 'C_D14C': 2}

    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        self.switchOutputs('on')

        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            self.ObsPackAircraftMDM('apri')

        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            self.ObsPackAircraftMDM('apos')

            outputs_to_monitor = self.rcf.get('optimize.monitor.output.list').split()
            make_station_comp = self.rcf.get('output.station.comparison', 'bool', default=('station.timeseries' in outputs_to_monitor))
            if make_station_comp:
                self.stationMismatches()

            self.Del_14C_by_site()

        self.switchOutputs('off')

    def ObsPackAircraftMDM(self, stage):
        """
        In case we're using ObsPack data as the primary CO2 data source, summarize all the profiles for aircraft-pfp and
        aircraft-flask data types. This is different from the vanilla ObsPackAircraftMDM in the parent class CustomMDMs
        because in the radiocarbon runs, we need to add the modelled CO2_nat and CO2_ff to get the modelled CO2.
        """
        self.createStationIdLookup()
        # Now self.obspack_type_dict[tracer] is a dictionary with keys such as 'aircraft-pfp', 'tower-insitu', etc. The
        # values are lists of site IDs belonging to each category.
        # self.station_id_dict[tracer] is a dictionary with site IDs as keys, and info about the sites as values.
        out_file = os.path.join(self.outputdir, 'obspack_aircraft_%s.nc4'%stage)
        if os.path.exists(out_file):
            os.remove(out_file)

        if stage == 'apri':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        elif stage == 'apos':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        else:
            raise KeyError('Invalid stage %s specified\n'%stage)

        with my_Dataset(obs_summary_file, 'r') as ifid, my_Dataset(out_file, 'w') as ofid:
            igid = ifid.groups['point']
            ofid.createDimension('idate', 6)

            for tracer, tracer_comps in self.tracer_comb.items():
                # tracer is e.g. CO2, tracer_comps is e.g. [CO2_nat, CO2_ff]
                # for this tracer, which site ids correspond to aircraft samples?
                tracer_0 = tracer_comps[0]
                site_ids = self.obspack_type_dict[tracer_0]['aircraft-flask'] + self.obspack_type_dict[tracer_0]['aircraft-pfp']
                if len(site_ids) > 0:
                    tgid = ofid.createGroup(tracer)

                for site_id in tqdm(site_ids, desc='Reading aircraft obs for %s'%tracer):
                    # which observations correspond to this site?
                    idx = np.where(igid.groups[tracer_0].variables['station_id'][:] == site_id)[0]
                    n_obs = len(idx)

                    if n_obs == 0:
                        continue

                    try:
                        obspack_filename = self.station_id_dict[tracer_0][site_id]['filename']
                    except KeyError:
                        continue

                    site_gid = tgid.createGroup(os.path.splitext(obspack_filename)[0]) # only unique attribute of a site code is the file name
                    # print('Reading obs for %s'%obspack_filename)

                    dates       = igid.groups[tracer_0].variables['times'][:][idx]
                    lat         = igid.groups[tracer_0].variables['latitude'][:][idx]
                    lon         = igid.groups[tracer_0].variables['longitude'][:][idx]
                    alt         = igid.groups[tracer_0].variables['altitude'][:][idx]
                    obs_mix     = igid.groups[tracer_0].variables['measurement'][:][idx]

                    # obspack_id is optional
                    obspack_id_exists = 'obspack_id' in igid.groups[tracer_0].variables.keys()
                    if obspack_id_exists:
                        obspack_id = igid.groups[tracer_0].variables['obspack_id'][:][idx] # optional

                    mod_mix = 0.0
                    for tracer_comp in tracer_comps:
                        mod_mix = mod_mix + igid.groups[tracer_comp].variables['model'][:][idx]

                    # now write to the output file
                    site_gid.createDimension('n_obs', n_obs)
                    var = site_gid.createVariable('dates', dates.dtype, ('n_obs', 'idate'))
                    var[:] = dates
                    var = site_gid.createVariable('lat', lat.dtype, ('n_obs',))
                    var[:] = lat
                    var = site_gid.createVariable('lon', lon.dtype, ('n_obs',))
                    var[:] = lon
                    var = site_gid.createVariable('alt', alt.dtype, ('n_obs',))
                    var[:] = alt
                    var = site_gid.createVariable('obs_mix', obs_mix.dtype, ('n_obs',))
                    var[:] = obs_mix
                    var = site_gid.createVariable('mod_mix', mod_mix.dtype, ('n_obs',))
                    var[:] = mod_mix

                    if obspack_id_exists:
                        try:
                            var = site_gid.createVariable('obspack_id', obspack_id.dtype, ('n_obs',))
                        except TypeError:
                            var = site_gid.createVariable('obspack_id', str, ('n_obs',))
                        var[:] = obspack_id

                    for key, value in self.station_id_dict[tracer_0][site_id].items():
                        # some elements do not have the type to be set as attributes
                        try:
                            setattr(site_gid, key, value)
                        except AttributeError:
                            site_gid.setncattr(key, value)
                        except TypeError:
                            pass

    def Del_14C_by_site(self, mem_map=False):
        """
        Group the 14CO2 measurements by site, and save the lat/lon/alt for each measurement. The postprocess code,
        specifically summarizeObservations, stores the station IDs and CO2 values for every C_D14C observation.
        Use those to construct the 14CO2 values at each site.
        """
        self.createStationIdLookup()
        prior_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        poste_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        stations_comp_file = os.path.join(self.outputdir, 'stations', 'stations_comp.nc4')
        if mem_map:
            tmpdir = self.rcf.get('my.memmap.tmpdir')
            comp_file = os.path.join(tmpdir, 'Del_14C_measurements.nc4')
        else:
            comp_file = os.path.join(self.outputdir, 'Del_14C_measurements.nc4')
        comp_dict = {'zlib': True, 'shuffle': True, 'complevel': 5}

        # keep track of how many 14C obs have been assimilated per site/dataset
        num_assim = {}
        unassim_mdm = self.rcf.get('C_D14C.point.unassimilate.mdm', 'float')

        if mem_map:
            with open(prior_file, 'rb') as fid:
                prior_bytes = fid.read()
            with open(poste_file, 'rb') as fid:
                poste_bytes = fid.read()
            with open(stations_comp_file, 'rb') as fid:
                comp_bytes = fid.read()
            print("Read in prior, poste and comparison files into memory")

        with my_Dataset(comp_file, 'w') as comp_fid:
            if mem_map:
                prior_fid = Dataset('_', 'r', memory=prior_bytes)
                poste_fid = Dataset('_', 'r', memory=poste_bytes)
                stat_fid = Dataset('_', 'r', memory=comp_bytes)
            else:
                prior_fid = my_Dataset(prior_file, 'r')
                poste_fid = my_Dataset(poste_file, 'r')
                stat_fid = my_Dataset(stations_comp_file, 'r')

            comp_fid.createDimension('time_components', 6)
            n_obs = len(poste_fid.groups['point'].groups['C_D14C'].dimensions['n_obs'])
            all_accounted_obs = 0
            station_ids = poste_fid.groups['point'].groups['C_D14C'].variables['station_id'][:]

            for stat_num, stat_data in tqdm(self.station_id_dict['C_D14C'].items(), desc=u'Summarizing \u0394\u00b9\u2074CO\u2082 obs'):
                stat_code = stat_data['code']
                stat_type = stat_data['type']
                msk = np.where(station_ids == stat_num)[0]
                if len(msk) == 0:
                    continue

                # read the modeled CO2 time series to convert C_D14C to D14C
                station_grp_name = 'station_%05i'%stat_num if stat_num >= 0 else 'station_M%04i'%(-stat_num)
                site_has_co2 = station_grp_name in stat_fid.groups['CO2'].groups.keys()
                if site_has_co2:
                    model_times = np.array([datetime(*d) for d in stat_fid.variables['date_midpoints'][:]])
                    model_times = self.decimal_date(model_times)
                    model_co2_apri = stat_fid.groups['CO2'].groups[station_grp_name].variables['apri_mix'][:]
                    model_co2_apos = stat_fid.groups['CO2'].groups[station_grp_name].variables['apos_mix'][:]

                    apri_spline = interpolate.InterpolatedUnivariateSpline(model_times, model_co2_apri, k=1)
                    apos_spline = interpolate.InterpolatedUnivariateSpline(model_times, model_co2_apos, k=1)

                    # read some site attributes to populate the comp file
                    site_attr_list = ['name', 'region', 'latitude', 'longitude', 'altitude']
                    site_attrs = {}
                    for attr_name in site_attr_list:
                        site_attrs[attr_name] = stat_fid.groups['CO2'].groups[station_grp_name].getncattr(attr_name)

                # create a new group in comp_fid for this station, noting that the same station type and code can
                # occur multiple times, e.g., if there are D14CO2 samples from multiple sampling heights
                stat_code_sanitized = stat_code.replace('/','.') if '/' in stat_code else stat_code
                if not stat_code_sanitized in comp_fid.groups:
                    g_ = comp_fid.createGroup(stat_code_sanitized)
                    num_assim[stat_code_sanitized] = {}
                else:
                    g_ = comp_fid.groups[stat_code_sanitized]
                if stat_type in g_.groups:
                    comp_gid = g_.groups[stat_type]
                    i_comp = len(comp_gid.dimensions['n_obs'])
                    grp_exists = True
                else:
                    comp_gid = g_.createGroup(stat_type)
                    num_assim[stat_code_sanitized][stat_type] = 0
                    for attr_name, attr_value in site_attrs.items():
                        comp_gid.setncattr(attr_name, attr_value)
                    i_comp = 0
                    grp_exists = False
                    comp_gid.createDimension('n_obs', None) # unlimited
                    comp_gid.createVariable('station_num', np.int32, ('n_obs',), **comp_dict)
                    setattr(comp_gid.variables['station_num'], 'description', 'Dataset or station number for this obs')

                all_accounted_obs += len(msk)
                n_comp = len(msk)
                vs = slice(i_comp,i_comp+n_comp)

                comp_gid.variables['station_num'][vs] = stat_num * np.ones(n_comp, dtype=np.int32)

                # define a list of variables to copy, and the files to copy them from
                rename_dict = {
                    'prior': {'model': 'prior_mix', 'sigma_mismatch': 'total_error'}, # key is name in aggregated_obs, value is name in Del_14C file
                    'poste': {
                        'latitude'   : 'latitude', 'longitude'        : 'longitude',     'altitude': 'altitude',
                        'measurement': 'obs_mix',  'measurement_error': 'obs_mix_error', 'model'   : 'poste_mix',
                        'co2'        : 'co2',      'event_num'        : 'event_num',     'times'   : 'times',
                        },
                    }

                for src_name, tgt_name in rename_dict['prior'].items():
                    src_var = prior_fid.groups['point'].groups['C_D14C'].variables[src_name]
                    if grp_exists:
                        v = comp_gid.variables[tgt_name]
                    else:
                        if src_var.dtype == str:
                            v = comp_gid.createVariable(tgt_name, src_var.dtype, src_var.dimensions)
                        else:
                            v = comp_gid.createVariable(tgt_name, src_var.dtype, src_var.dimensions, **comp_dict)
                    v[vs] = src_var[:][msk]

                for src_name, tgt_name in rename_dict['poste'].items():
                    src_var = poste_fid.groups['point'].groups['C_D14C'].variables[src_name]
                    if grp_exists:
                        v = comp_gid.variables[tgt_name]
                    else:
                        if src_var.dtype == str:
                            v = comp_gid.createVariable(tgt_name, src_var.dtype, src_var.dimensions)
                        else:
                            v = comp_gid.createVariable(tgt_name, src_var.dtype, src_var.dimensions, **comp_dict)
                    v[vs] = src_var[:][msk]
                    # count the number of obs assimilated
                    if src_name == 'measurement_error':
                        n_assim = (src_var[:][msk] < unassim_mdm/2).sum()
                        num_assim[stat_code_sanitized][stat_type] += n_assim

                setattr(comp_gid.variables['prior_mix'], 'description', 'Modeled prior CO₂×Δ¹⁴CO₂ (without 1000‰)')
                setattr(comp_gid.variables['prior_mix'], 'unit', 'ppm')
                setattr(comp_gid.variables['poste_mix'], 'description', 'Modeled posterior CO₂×Δ¹⁴CO₂ (without 1000‰)')
                setattr(comp_gid.variables['poste_mix'], 'unit', 'ppm')
                setattr(comp_gid.variables['obs_mix'], 'description', 'Observed CO₂×Δ¹⁴CO₂ (without 1000‰)')
                setattr(comp_gid.variables['obs_mix'], 'unit', 'ppm')
                setattr(comp_gid.variables['obs_mix_error'], 'description', 'Uncertainty in observed CO₂×Δ¹⁴CO₂ (without 1000‰)')
                setattr(comp_gid.variables['obs_mix_error'], 'unit', 'ppm')
                setattr(comp_gid.variables['total_error'], 'description', 'Total error assigned to model−obs of CO₂×Δ¹⁴CO₂ (without 1000‰)')
                setattr(comp_gid.variables['total_error'], 'unit', 'ppm')
                setattr(comp_gid.variables['latitude'], 'unit', '°N')
                setattr(comp_gid.variables['longitude'], 'unit', '°E')
                setattr(comp_gid.variables['altitude'], 'unit', 'meters above sea level')
                setattr(comp_gid.variables['co2'], 'description', 'Observed CO₂')
                setattr(comp_gid.variables['co2'], 'unit', 'ppm')
                setattr(comp_gid.variables['times'], 'description', 'Sampling time in year/month/day/hour/minute/second (UTC)')

                if grp_exists:
                    v = comp_gid.variables['D14C_obs']
                else:
                    v = comp_gid.createVariable('D14C_obs', np.float64, ('n_obs',), **comp_dict)
                    setattr(v, 'description', 'Observed Δ¹⁴CO₂')
                    setattr(v, 'unit', '\u2030')
                v[vs] = 1000.0 * comp_gid.variables['obs_mix'][vs]/comp_gid.variables['co2'][vs]

                if grp_exists:
                    v = comp_gid.variables['D14C_obs_error']
                else:
                    v = comp_gid.createVariable('D14C_obs_error', np.float64, ('n_obs',), **comp_dict)
                    setattr(v, 'description', 'Uncertainty in observed Δ¹⁴CO₂')
                    setattr(v, 'unit', '‰')
                v[vs] = 1000.0 * comp_gid.variables['obs_mix_error'][vs]/comp_gid.variables['co2'][vs]

                if grp_exists:
                    v = comp_gid.variables['times_decimal']
                else:
                    v = comp_gid.createVariable('times_decimal', np.float64, ('n_obs',), **comp_dict)
                    setattr(v, 'description', 'time of sampling in decimal year')
                v[vs] = self.decimal_date([datetime(*d) for d in comp_gid.variables['times'][vs]])

                if site_has_co2:
                    try:
                        time_window_length = poste_fid.groups['point'].groups['C_D14C'].variables['time_window_length'][:][msk]
                    except KeyError:
                        time_window_length = np.ones(n_comp, dtype=np.int32) # 1 second time window
                    obs_times = np.array([datetime(*d) for d in comp_gid.variables['times'][vs]])
                    if np.all(time_window_length > 10800.0): # long time window sampling
                        prior_model_co2 = np.zeros(len(obs_times), np.float64)
                        poste_model_co2 = np.zeros(len(obs_times), np.float64)
                        for iobs, obs_time in enumerate(obs_times):
                            t1 = self.decimal_date(obs_time - timedelta(seconds=int(time_window_length[iobs])))
                            t2 = self.decimal_date(obs_time + timedelta(seconds=int(time_window_length[iobs])))
                            prior_model_co2[iobs] = apri_spline.integral(t1, t2)/(t2-t1)
                            poste_model_co2[iobs] = apos_spline.integral(t1, t2)/(t2-t1)
                    else:
                        obs_times = self.decimal_date(obs_times)
                        prior_model_co2 = apri_spline(obs_times)
                        poste_model_co2 = apos_spline(obs_times)

                    prior_model_d14c = 1000.0 * comp_gid.variables['prior_mix'][vs]/prior_model_co2
                    poste_model_d14c = 1000.0 * comp_gid.variables['poste_mix'][vs]/poste_model_co2

                    if grp_exists:
                        v = comp_gid.variables['D14C_prior']
                    else:
                        v = comp_gid.createVariable('D14C_prior', np.float64, ('n_obs',), **comp_dict)
                        setattr(v, 'description', 'Modeled prior Δ¹⁴CO₂')
                        setattr(v, 'unit', '‰')
                    v[vs] = prior_model_d14c

                    if grp_exists:
                        v = comp_gid.variables['D14C_poste']
                    else:
                        v = comp_gid.createVariable('D14C_poste', np.float64, ('n_obs',), **comp_dict)
                        setattr(v, 'description', 'Modeled posterior Δ¹⁴CO₂')
                        setattr(v, 'unit', '‰')
                    v[vs] = poste_model_d14c

            # close all files that were being read
            prior_fid.close()
            poste_fid.close()
            stat_fid.close()
            if mem_map:
                del(prior_bytes, poste_bytes, comp_bytes)

            # go through all the groups in the Del file and store the number of 14C obs assimilated
            for stat_code, data_ in num_assim.items():
                for stat_type, n_assim in data_.items():
                    setattr(comp_fid.groups[stat_code].groups[stat_type], 'num_assim', np.int32(n_assim))

        if mem_map:
            final_comp_file = os.path.join(self.outputdir, 'Del_14C_measurements.nc4')
            shutil.copy(comp_file, final_comp_file)
            print('Copied Del_14C_measurements.nc4 to output folder')

        # all 14CO2 measurements should be accounted for, check that
        if all_accounted_obs != n_obs:
            sys.stderr.write('WARNING: aggregated_obs file contains %i observations\n'%n_obs)
            sys.stderr.write('WARNING: only %i accounted for\n'%all_accounted_obs)

    def stationMismatches(self):
        """
        Combine tracers according to self.tracer_comb. Among all the mixing ratios, combine the
        apri_mix, apos_mix and mod_mix. The obs_mix should be the same for each tracer within
        a tracer group, so just choose one, the first one.
        """
        if not self.rcf.get('output.station.timeseries', 'bool'):
            return
        self.createStationIdLookup()
        # Create a list of station apri and apos files
        stat_apri_files = []
        stat_apos_files = []
        if self.point_split_period == 'a':
            stat_apri_files.append(os.path.join(self.outputdir, 'stations', 'stations_apri.nc4'))
            stat_apos_files.append(os.path.join(self.outputdir, 'stations', 'stations_apos.nc4'))
        else:
            for ymd_tuple in self.point_ymd:
                if self.point_split_period == 'd':
                    stat_apri_files.append(os.path.join(self.outputdir, 'stations', 'stations_apri_%04i%02i%02i.nc4'%ymd_tuple))
                    stat_apos_files.append(os.path.join(self.outputdir, 'stations', 'stations_apos_%04i%02i%02i.nc4'%ymd_tuple))
                elif self.point_split_period == 'm':
                    stat_apri_files.append(os.path.join(self.outputdir, 'stations', 'stations_apri_%04i%02i.nc4'%ymd_tuple))
                    stat_apos_files.append(os.path.join(self.outputdir, 'stations', 'stations_apos_%04i%02i.nc4'%ymd_tuple))
                elif self.point_split_period == 'y':
                    stat_apri_files.append(os.path.join(self.outputdir, 'stations', 'stations_apri_%04i.nc4'%ymd_tuple))
                    stat_apos_files.append(os.path.join(self.outputdir, 'stations', 'stations_apos_%04i.nc4'%ymd_tuple))

        comp_file = os.path.join(self.outputdir, 'stations', 'stations_comp.nc4')
        if os.path.exists(comp_file):
            os.remove(comp_file)

        # Setup the compression specification
        comp_specs = {'zlib': True, 'complevel': 5, 'shuffle': True}

        with my_Dataset(comp_file, 'w') as comp_fid:
            # create the root level dimensions
            comp_fid.createDimension('samples', 0)
            comp_fid.createDimension('tracers', len(self.species))
            comp_fid.createDimension('date_components', 6)
            # create the root level variables
            comp_fid.createVariable('date_midpoints', np.int16, ('samples', 'date_components'))
            # get the group structure from any one apos/apri file and create it in the comp file
            sample_apri_file = stat_apri_files[0]
            with my_Dataset(sample_apri_file, 'r') as fid:
                for attr_name in fid.ncattrs():
                    # Things like 'starting_time', 'ending_time', etc.
                    setattr(comp_fid, attr_name, getattr(fid, attr_name))

                for uni_tracer, tracer_list in self.tracer_comb.items():
                    comp_tgid = comp_fid.createGroup(uni_tracer)
                    comp_tgid.createDimension('component_tracers', len(tracer_list))

                    for stat_string, stat_gid in tqdm(fid.groups.items(), desc='Creating groups for tracer %s'%uni_tracer, ncols=tqdm_cols): # stat_string is a string, e.g., 'station_00005'
                        comp_sgid = comp_tgid.createGroup(stat_string) # stations_comp.nc4/CO2/station_00005

                        station_attributes = {}
                        for attr_name in stat_gid.ncattrs():
                            # We need to invoke getncattr for the special attribute 'name', might as well use it for everything
                            station_attributes[attr_name] = stat_gid.getncattr(attr_name) # attributes like site name, latitude, longitude, etc.
                        # Now supplement with self.station_id_dict
                        try:
                            station_id = int(stat_string.split('_')[1])
                        except ValueError: # station_id is (-)ve, so stat_string is (e.g.) station_M005
                            station_id = -int(stat_string.split('_')[1][1:])

                        if station_id in self.station_id_dict[tracer_list[0]]:
                            station_attributes.update(self.station_id_dict[tracer_list[0]][station_id])

                        # Remove some redundant attributes
                        attr_name_duplicates = [('lat','latitude'), ('lon','longitude'), ('alt','altitude'), ('nobs','n_obs')]
                        for a1,a2 in attr_name_duplicates:
                            if a1 in station_attributes and a2 in station_attributes:
                                station_attributes.pop(a1)

                        # Set these attributes for comp_sgid now
                        for attr_name, attr_value in station_attributes.items():
                            if isinstance(attr_value, bool):
                                comp_sgid.setncattr(attr_name, int(attr_value))
                            else:
                                comp_sgid.setncattr(attr_name, attr_value)

                        # for each station, create the variables pertaining to the modeled time series
                        comp_sgid.createVariable('apri_mix', 'd', ('samples',), chunksizes=(2048,), **comp_specs)
                        comp_sgid.createVariable('apri_mix_err', 'd', ('samples',), chunksizes=(2048,), **comp_specs)
                        comp_sgid.createVariable('apos_mix', 'd', ('samples',), chunksizes=(2048,), **comp_specs)
                        comp_sgid.createVariable('apos_mix_err', 'd', ('samples',), chunksizes=(2048,), **comp_specs)

                # need the total number of stations for later
                num_stations = len(fid.groups.keys())

            # first, loop through the months/days and stitch together the modeled time series
            cur_idx = 0 # time slice beginning index
            # set up progressbar per tracer
            pbar = dict.fromkeys(self.tracer_comb.keys())
            total_iters = num_stations * len(stat_apri_files)
            for uni_tracer in self.tracer_comb.keys():
                pbar[uni_tracer] = tqdm(total=total_iters, desc='Filling model values for %s'%uni_tracer, ncols=tqdm_cols)

            for stat_file_num, (apri_file, apos_file) in enumerate(zip(stat_apri_files, stat_apos_files)):
                with my_Dataset(apri_file, 'r') as apri_fid, my_Dataset(apos_file, 'r') as apos_fid:
                    # first add the time steps
                    l = len(apri_fid.dimensions['samples'])
                    comp_fid.variables['date_midpoints'][cur_idx:cur_idx+l, :] = apri_fid.variables['date_midpoints'][:].astype(np.int16)

                    # now the individual station data
                    for uni_tracer, tracer_list in self.tracer_comb.items():
                        tracer_idx = np.array([self.tracer_nums[tracer] for tracer in tracer_list]) # e.g., for CO2, this will be [0,1]
                        for stat_string, apri_gid in apri_fid.groups.items():
                            comp_gid = comp_fid.groups[uni_tracer].groups[stat_string]

                            temp_var = np.sum(apri_gid.variables['mixing_ratio'][:][tracer_idx], axis=0) # 'mixing_ratio' is tracers x samples
                            comp_gid.variables['apri_mix'][cur_idx:cur_idx+l] = temp_var[:]

                            temp_var = np.sqrt(np.sum(apri_gid.variables['mixing_ratio_err'][:][tracer_idx]**2, axis=0))
                            comp_gid.variables['apri_mix_err'][cur_idx:cur_idx+l] = temp_var[:]

                            apos_gid = apos_fid.groups[stat_string]

                            temp_var = np.sum(apos_gid.variables['mixing_ratio'][:][tracer_idx], axis=0)
                            comp_gid.variables['apos_mix'][cur_idx:cur_idx+l] = temp_var[:]

                            temp_var = np.sqrt(np.sum(apos_gid.variables['mixing_ratio_err'][:][tracer_idx]**2, axis=0))
                            comp_gid.variables['apos_mix_err'][cur_idx:cur_idx+l] = temp_var[:]

                            pbar[uni_tracer].update()
                            # the rest come from observations

                cur_idx += l

            for uni_tracer in self.tracer_comb.keys():
                pbar[uni_tracer].close()

            # now gather the observations at each station
            apri_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
            apos_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
            # In these files, there will be one group for CO2_nat and one for CO2_ff. The observations will be identical,
            # but the models will need to be added to get the modeled CO2 concentration.
            for tracer, tgid in comp_fid.groups.items():
                for stat_name, sgid in tqdm(tgid.groups.items(), desc='Filling obs for %s'%tracer, ncols=tqdm_cols):
                    # self.station_code_dict[tracer] may contain all stations from the list of stations defined by the rc key
                    # input.station.filename, or it can contain only the stations which have observations for this particular
                    # tracer. The reason is that the observation class is supposed to write out a dictionary called
                    # $tracer_site_codes.dict in the point input folder. If self.createStationIdLookup reads that file, only
                    # stations which have observations for this tracer will exist in self.station_code_dict[tracer]. However,
                    # not all observation classes may write this dictionary, in which case all stations defined by the input
                    # list will have entries in self.station_code_dict[tracer]. Hence, at this stage we will have to check
                    # if (stat_type, stat_name) exists in self.station_code_dict[tracer].

                    # C_D14C has its own group, but CO2 needs to be translated to CO2_nat or CO2_ff
                    if tracer == 'C_D14C':
                        obs_tracer = 'C_D14C'
                    elif tracer == 'CO2':
                        # The station_code_dict does not have a CO2 key, only CO2_ff and CO2_nat, which are identical
                        obs_tracer = 'CO2_nat'

                    try:
                        stat_num = int(stat_name.split('_')[1])
                    except ValueError: # station_id is (-)ve, so stat_string is (e.g.) station_M005
                        stat_num = -int(stat_name.split('_')[1][1:])

                    if not stat_num in self.station_id_dict[obs_tracer]:
                        # this tracer must not have an observation at this site
                        continue

                    if tracer == 'C_D14C':
                        apri_mix, obs, apri_err, obs_err,     _ = self.getModeledPoint(apri_file, tracer, stat_num)
                        apos_mix,   _, apos_err,       _, dates = self.getModeledPoint(apos_file, tracer, stat_num)
                    elif tracer == 'CO2':
                        apri_mix_1, obs, apri_err_1, obs_err,     _ = self.getModeledPoint(apri_file, 'CO2_nat', stat_num)
                        apos_mix_1,   _, apos_err_1,       _, dates = self.getModeledPoint(apos_file, 'CO2_nat', stat_num)
                        apri_mix_2, obs, apri_err_2, obs_err,     _ = self.getModeledPoint(apri_file, 'CO2_ff', stat_num)
                        apos_mix_2,   _, apos_err_2,       _, dates = self.getModeledPoint(apos_file, 'CO2_ff', stat_num)
                        apri_mix = apri_mix_1 + apri_mix_2
                        apos_mix = apos_mix_1 + apos_mix_2
                        # We should not add the errors in quadrature, because the way the point observations and departures
                        # have been set up, the observation errors for CO2_nat and CO2_ff are identical. So we should just
                        # choose one. Let's just choose CO2_nat, or index 0.
                        apri_err = apri_err_1
                        apos_err = apos_err_1

                    n_obs = [len(apri_mix), len(apos_mix), len(apri_err), len(apos_err), len(obs), len(obs_err)]
                    if len(set(n_obs)) != 1:
                        print("  ERROR: %s/%s/%s has inconsistent numbers"%(tracer, stat_type, stat_name))
                        print("    len(apri_mix) = ", len(apri_mix))
                        print("    len(apri_err) = ", len(apri_err))
                        print("    len(apos_mix) = ", len(apos_mix))
                        print("    len(apos_err) = ", len(apos_err))
                        print("    len(obs)      = ", len(obs))
                        print("    len(obs_err)  = ", len(obs_err))
                        raise

                    n_obs = len(apri_mix)
                    if n_obs > 0:
                        sgid.createDimension('observations', n_obs)
                        v = sgid.createVariable('date_midpoints', np.int16, ('observations', 'date_components'))
                        v[:] = dates
                        v = sgid.createVariable('obs_mix', np.float64, ('observations',))
                        v[:] = obs
                        v = sgid.createVariable('obs_mix_err', np.float64, ('observations',))
                        v[:] = obs_err
                        v = sgid.createVariable('mod_mix_apri', np.float64, ('observations',))
                        v[:] = apri_mix
                        v = sgid.createVariable('mod_mix_apos', np.float64, ('observations',))
                        v[:] = apos_mix
                        v = sgid.createVariable('mod_mix_err', np.float64, ('observations',))
                        v[:] = apri_err

    def extendedFilesToArchive(self, mode):
        # Add the obspack_* files to the list of files to archive
        file_list = []
        missing_file_list = []

        if mode == 'i':
            target_dir = os.path.join(self.archive_folder, 'inputs')

            dir_name = self.rcf.get('output.point.input.dir')
            site_code_files = glob(os.path.join(dir_name, '*_site_codes.dict'))
            for file_name in site_code_files:
                file_list.append((file_name, target_dir))

            dir_name = self.rcf.get('input.dir')
            file_list.append((os.path.join(dir_name, 'atmospheric_Delta.nc'), target_dir))
            file_list.append((os.path.join(dir_name, 'cosmogenic_production.nc4'), target_dir))

        elif mode == 'o':
            target_dir = os.path.join(self.archive_folder, 'outputs')

            # The obspack aircraft points
            fname = os.path.join(self.outputdir, 'obspack_aircraft_apri.nc4')
            if os.path.exists(fname):
                file_list.append((fname, target_dir))
            else:
                missing_file_list.append(fname)
            fname = os.path.join(self.outputdir, 'obspack_aircraft_apos.nc4')
            if os.path.exists(fname):
                file_list.append((fname, target_dir))
            else:
                missing_file_list.append(fname)
            # 14CO2 measurements
            fname = os.path.join(self.outputdir, 'Del_14C_measurements.nc4')
            if os.path.exists(fname):
                file_list.append((fname, target_dir))
            else:
                missing_file_list.append(fname)

        if len(missing_file_list) > 0:
            sys.stderr.write("The following files should have been copied, but they do not exist:\n")
            for fname in missing_file_list:
                sys.stderr.write("    %s\n"%fname)

        return file_list

    def summarizePoint(self, ofid):
        ogid = ofid.createGroup('point')
        comp_dict = dict(zlib=True, shuffle=True, complevel=6)

        for tracer in self.species:
            latitudes = []
            times = []
            model = []
            measure = []
            sigma_mismatches = []
            measure_err = []
            longitudes = []
            altitudes = []
            station_id = []
            co2 = []
            obspack_id = []
            event_num = []
            tw_length = []

            for ymd_tuple in tqdm(self.point_ymd, desc='Summarizing point obs for tracer %s'%tracer, ncols=tqdm_cols):
                ret_dict = self.PointMismatch(ymd_tuple, tracer)
                if len(ret_dict.keys()) > 0:
                    times.extend(ret_dict['times'])
                    latitudes.extend(ret_dict['lats'])
                    longitudes.extend(ret_dict['lons'])
                    altitudes.extend(ret_dict['alts'])
                    model.extend(ret_dict['mod_mix'])
                    measure.extend(ret_dict['obs_mix'])
                    measure_err.extend(ret_dict['obs_err'])
                    sigma_mismatches.extend(ret_dict['sigma_mix'])
                    station_id.extend(ret_dict['station_id'])
                    if 'co2' in ret_dict:
                        co2.extend(ret_dict['co2'])
                    if 'obspack_id' in ret_dict:
                        obspack_id.extend(ret_dict['obspack_id'])
                    if 'event_num' in ret_dict:
                        event_num.extend(ret_dict['event_num'])
                    if 'time_window_length' in ret_dict:
                        tw_length.extend(ret_dict['time_window_length'])

            tgid = ogid.createGroup(tracer)
            tgid.createDimension('n_obs', len(model))
            var = tgid.createVariable('latitude', 'f', ('n_obs',), **comp_dict)
            var[:] = np.array(latitudes, np.float32)
            var = tgid.createVariable('longitude', 'f', ('n_obs',), **comp_dict)
            var[:] = np.array(longitudes, np.float32)
            var = tgid.createVariable('altitude', 'f', ('n_obs',), **comp_dict)
            var[:] = np.array(altitudes, np.float32)
            var = tgid.createVariable('times', 'h', ('n_obs', 'time_components'), **comp_dict)
            var[:] = np.array(times, np.int16)
            var = tgid.createVariable('model', 'd', ('n_obs',), **comp_dict)
            var[:] = np.array(model, np.float64)
            var = tgid.createVariable('measurement', 'd', ('n_obs',), **comp_dict)
            var[:] = np.array(measure, np.float64)
            var = tgid.createVariable('measurement_error', 'd', ('n_obs',), **comp_dict)
            var[:] = np.array(measure_err, np.float64)
            var = tgid.createVariable('sigma_mismatch', 'd', ('n_obs',), **comp_dict)
            var[:] = np.array(sigma_mismatches, np.float64)
            var = tgid.createVariable('station_id', 'i', ('n_obs',), **comp_dict)
            var[:] = np.array(station_id, np.int32)

            if len(co2) > 0:
                var = tgid.createVariable('co2', 'd', ('n_obs',), **comp_dict)
                var[:] = np.array(co2, np.float64)
            if len(obspack_id) > 0:
                obspack_id = np.array(obspack_id)
                var = tgid.createVariable('obspack_id', str, ('n_obs',)) # string arrays cannot be compressed
                var[:] = obspack_id
            if len(event_num) > 0:
                event_num = np.array(event_num)
                if event_num.dtype.type is np.str_:
                    var = tgid.createVariable('event_num', str, ('n_obs',)) # string arrays cannot be compressed
                else:
                    var = tgid.createVariable('event_num', event_num.dtype, ('n_obs',), **comp_dict)
                var[:] = event_num
            if len(tw_length) > 0:
                tw_length = np.array(tw_length)
                var = tgid.createVariable('time_window_length', tw_length.dtype, ('n_obs',), **comp_dict)
                var[:] = tw_length

    def PointMismatch(self, ymd_tuple, tracer, station_id=None):
        # Return the times, latitudes, longitudes, altitudes, model, measurement and the mismatch error
        # corresponding to a list of station_ids. If station_id is not supplied, return all data.

        dir_name = self.rcf.get('output.point.input.dir')
        if self.point_split_period == 'a':
            point_input_file = os.path.join(dir_name, 'point_input.nc4')
            point_dep_file = os.path.join(self.outputdir, 'point', 'point_departures.nc4')
            point_track_file = os.path.join(self.outputdir, 'point', 'point_output.nc4')
        elif self.point_split_period == 'm':
            point_input_file = os.path.join(dir_name, 'point_input_%04i%02i.nc4'%ymd_tuple)
            point_dep_file = os.path.join(self.outputdir, 'point', 'point_departures_%04i%02i.nc4'%ymd_tuple)
            point_track_file = os.path.join(self.outputdir, 'point', 'point_output_%04i%02i.nc4'%ymd_tuple)
        elif self.point_split_period == 'd':
            point_input_file = os.path.join(dir_name, 'point_input_%04i%02i%02i.nc4'%ymd_tuple)
            point_dep_file = os.path.join(self.outputdir, 'point', 'point_departures_%04i%02i%02i.nc4'%ymd_tuple)
            point_track_file = os.path.join(self.outputdir, 'point', 'point_output_%04i%02i%02i.nc4'%ymd_tuple)

        if (not os.path.exists(point_dep_file)) or (not os.path.exists(point_track_file)):
            return {}
        ret_dict = defaultdict(list)

        with my_Dataset(point_dep_file, 'r') as dep_fid, my_Dataset(point_input_file, 'r') as ip_fid, my_Dataset(point_track_file, 'r') as track_fid:

            for region, region_data in dep_fid.groups.items():
                # If there are no observations in this region, the tracer group will not exist
                if not tracer in region_data.groups:
                    continue

                dep_grp = region_data.groups[tracer]
                # check if we're to filter by station_id
                if station_id == None:
                    # station_id is in the output file but not in the departure file
                    valid_indices = np.arange(len(track_fid.groups[region].groups[tracer].dimensions['samples']))
                else:
                    valid_indices = np.where(track_fid.groups[region].groups[tracer].variables['station_id'][:] == station_id)[0]

                ret_dict['sigma_mix'].extend(list(dep_grp.variables['error'][:][valid_indices]))
                ret_dict['times'].extend(list(dep_grp.variables['date_components'][:][valid_indices]))
                ret_dict['lats'].extend(list(dep_grp.variables['lat'][:][valid_indices]))
                ret_dict['lons'].extend(list(dep_grp.variables['lon'][:][valid_indices]))
                ret_dict['alts'].extend(list(dep_grp.variables['alt'][:][valid_indices]))
                indices = track_fid.groups[region].groups[tracer].variables['id'][:][valid_indices] - 1
                ret_dict['obs_mix'].extend(list(ip_fid.groups[tracer].variables['mixing_ratio'][:][indices]))
                ret_dict['obs_err'].extend(list(ip_fid.groups[tracer].variables['mixing_ratio_error'][:][indices]))
                ret_dict['mod_mix'].extend(list(track_fid.groups[region].groups[tracer].variables['mixing_ratio'][:][valid_indices]))
                # get the station id and obspack number for each observation
                ret_dict['station_id'].extend(list(ip_fid.groups[tracer].variables['station_id'][:][indices]))
                if tracer == 'C_D14C':
                    ret_dict['co2'].extend(list(ip_fid.groups[tracer].variables['co2'][:][indices]))
                if 'obspack_id' in ip_fid.groups[tracer].variables:
                    ret_dict['obspack_id'].extend(list(ip_fid.groups[tracer].variables['obspack_id'][:][indices]))
                if 'event_num' in ip_fid.groups[tracer].variables:
                    ret_dict['event_num'].extend(list(ip_fid.groups[tracer].variables['event_num'][:][indices]))
                if 'time_window_length' in ip_fid.groups[tracer].variables:
                    ret_dict['time_window_length'].extend(list(ip_fid.groups[tracer].variables['time_window_length'][:][indices]))
                if 'meteo' in track_fid.groups[region].groups[tracer].groups:
                    try:
                        ret_dict['pressure'].extend(list(track_fid.groups[region].groups[tracer].groups['meteo'].variables['pressure'][:][valid_indices]))
                    except:
                        sys.stderr.write("Variable /%s/%s/meteo/pressure not found in %s\n"%(region,tracer,point_track_file))
                    try:
                        ret_dict['temperature'].extend(list(track_fid.groups[region].groups[tracer].groups['meteo'].variables['temperature'][:][valid_indices]))
                    except:
                        sys.stderr.write("Variable /%s/%s/meteo/temperature not found in %s\n"%(region,tracer,point_track_file))

        dtm_times = np.array([datetime(*t) for t in ret_dict['times']])
        sort_order = np.argsort(dtm_times)
        del dtm_times
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        return ret_dict

class Postprocess_with_OCO(Postprocess):

    def __init__(self, *args, **kwargs):
        super(Postprocess_with_OCO, self).__init__(*args, **kwargs)

    def daily_sat_summary_files(self, stage, **kwargs):
        # no need for the 'tracers' keyword because we will only do CO2
        tracer = 'CO2'
        tracer_comps = ['CO2_nat', 'CO2_ff']

        output_dir = os.path.join(self.outputdir, 'daily-sat-%s'%stage)
        if not os.path.isdir(output_dir):
            os.makedirs(output_dir)

        if not self.sat_split_period in ['d', 'm']:
            raise RuntimeError('This routine only works for daily or monthly files')

        sat_input_dir = self.rcf.get('output.satellite.output.directory')
        sat_input_pfx = self.rcf.get('output.satellite.ipfile.prefix')

        daily_file_pfx = self.rcf.get('satellite.summary.daily.file.prefix', default='TM5-4DVAR.histo_inputs.') # e.g., TM5-4DVAR.vCy3-1.4.histo_inputs.
        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}

        for ymd_tuple in tqdm(self.sat_ymd, desc='Creating daily satellite summary files', ncols=tqdm_cols):
            if self.sat_split_period == 'd':
                departure_file  = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i%02i.nc4'%ymd_tuple)
                input_file      = os.path.join(sat_input_dir, '%s%04i%02i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
                output_file     = os.path.join(output_dir, daily_file_pfx+'%04i%02i%02i.nc'%ymd_tuple)
            elif self.sat_split_period == 'm':
                departure_file  = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i.nc4'%ymd_tuple)
                input_file      = os.path.join(sat_input_dir, '%s%04i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
                output_file     = os.path.join(output_dir, daily_file_pfx+'%04i%02i.nc'%ymd_tuple)

            if not os.path.exists(departure_file):
                continue

            output_file_has_data = False

            with my_Dataset(output_file, 'w') as op_fid:
                # which instruments need to be summarized?
                instruments = self.rcf.get('satellite.%s.daily.summary.instruments'%tracer, default='').split()

                # determine which variables need to be copied
                online_bc = self.rcf.get('%s.optimize.sat.bias.parameter'%tracer, 'bool', default=False)
                if online_bc:
                    raise RuntimeError("Online bias correction along with radiocarbon not currently supported")

                model_error = not self.rcf.get('sat.%s.only.obs.error'%tracer, 'bool')

                for instrument in instruments:
                    instr_num = self.rcf.get('%s.%s.instrument.group'%(tracer, instrument), 'int')
                    ip_instr_grp_name = 'instrument_%02i'%instr_num
                    with my_Dataset(input_file, 'r') as ip_fid:
                        instr_exists = ip_instr_grp_name in ip_fid.groups[tracer_comps[0]].groups # can check either CO2_ff or CO2_nat group

                    if not instr_exists:
                        continue

                    aux_vars_to_add_ip = self.rcf.get('satellite.%s.%s.agg_file.aux_vars.input'%(tracer, instrument), default='').split()
                    # e.g., operation_mode surface_type sounding_id data_type
                    aux_vars_to_add_dep = self.rcf.get('satellite.%s.%s.agg_file.aux_vars.departure'%(tracer, instrument), default='').split()
                    # similar list from the departure files

                    if not tracer in op_fid.groups:
                        op_tgid = op_fid.createGroup(tracer)
                    else:
                        op_tgid = op_fid.groups[tracer]
                    op_gid = op_tgid.createGroup(instrument)

                    with my_Dataset(departure_file, 'r') as dep_fid, my_Dataset(input_file, 'r') as ip_fid:
                        # create the variables in the output file
                        op_gid.createDimension('n_obs', 0)

                        # Find the instrument group in the input file which corresponds to this instrument
                        ip_tracer_grp = ip_fid.groups[tracer_comps[0]] # any one tracer, CO2_ff or CO2_nat
                        ip_instr_grp = ip_tracer_grp.groups[ip_instr_grp_name]

                        _ = op_gid.createVariable('latitude',       np.float32,    ('n_obs',), **comp_args)
                        _ = op_gid.createVariable('longitude',      np.float32,    ('n_obs',), **comp_args)
                        _ = op_gid.createVariable('decimal_date',   np.float64,    ('n_obs',), **comp_args)

                        v = op_gid.createVariable('modeled_X%s'%tracer,   np.float64,    ('n_obs',), **comp_args)
                        v.description = 'Modeled column %s, including averaging kernel and prior'%tracer

                        v = op_gid.createVariable('modeled_raw',    np.float64,    ('n_obs',), **comp_args)
                        v.description = 'Modeled column %s, just pressure weighted (for most purposes, this is not the right variable to use)'%tracer

                        v = op_gid.createVariable('measured_X%s'%tracer,  np.float64,    ('n_obs',), **comp_args)
                        v.description = 'Measured column %s from %s'%(tracer, instrument)

                        v = op_gid.createVariable('sigma_X%s'%tracer,     np.float64,    ('n_obs',), **comp_args)
                        v.description = 'Total model data mismatch error in X%s'%tracer

                        if model_error:
                            v = op_gid.createVariable('sigma_measured_X%s'%tracer, np.float64, ('n_obs',), **comp_args)
                            v.description = 'Measurement error in X%s, which is a component of the total model data mismatch'%tracer

                        i_obs = 0 # this is for one tracer and instrument

                        for region_name in self.region_names:
                            if not region_name in dep_fid.groups:
                                continue

                            region_data = dep_fid.groups[region_name]
                            if not tracer_comps[0] in region_data.groups:
                                continue

                            dep_region_grp = region_data.groups[tracer_comps[0]] # choose one of CO2_nat and CO2_ff
                            if 'valid_departure' in dep_region_grp.variables:
                                valid_idx = (dep_region_grp.variables['valid_departure'][:] == 1) # boolean array of length '# of departures in dep file'
                            else:
                                n_dep_obs = len(dep_region_grp.dimensions['n_obs'])
                                valid_idx = np.zeros(n_dep_obs, np.bool)
                                valid_idx[:] = True
                            valid_idx = np.logical_and(valid_idx, dep_region_grp.variables['instrument'][:] == instr_num) # subselect for one instrument

                            n_obs = valid_idx.sum()
                            input_pos = dep_region_grp.variables['input_index'][:][valid_idx]
                            # input_pos refers to positions in the input file of variables common to all instruments for a tracer
                            # input_pos will be used to index variables such as latitude and longitude
                            instr_pos = dep_region_grp.variables['instrument_index'][:][valid_idx]
                            # instr_pos contains the indexing within a specific instrument, in the input file

                            op_gid.variables['latitude'][i_obs:i_obs+n_obs] = ip_tracer_grp.variables['latitude'][:][input_pos]
                            op_gid.variables['longitude'][i_obs:i_obs+n_obs] = ip_tracer_grp.variables['longitude'][:][input_pos]

                            # The times need conversion
                            utc_times = [datetime(*d) for d in ip_tracer_grp.variables['cdate'][:][input_pos]]
                            op_gid.variables['decimal_date'][i_obs:i_obs+n_obs] = self.decimal_date(utc_times)

                            # The 'measured_column' variable in the departure files is bias-corrected, if bias correction was optimized.
                            # The un-bias corrected values are in the input files. In case the bias correction was not optimized, those
                            # two sets of values would be identical
                            op_gid.variables['measured_X%s'%tracer][i_obs:i_obs+n_obs] = ip_instr_grp.variables['column_mixing'][:][instr_pos]
                            op_gid.variables['sigma_X%s'%tracer][i_obs:i_obs+n_obs] = dep_region_grp.variables['sigma_column'][:][valid_idx]
                            if model_error:
                                op_gid.variables['sigma_measured_X%s'%tracer][i_obs:i_obs+n_obs] = ip_instr_grp.variables['sigma_column_mixing'][:][instr_pos]

                            op_gid.variables['modeled_X%s'%tracer][i_obs:i_obs+n_obs] = dep_region_grp.variables['modeled_column'][:][valid_idx]
                            op_gid.variables['modeled_raw'][i_obs:i_obs+n_obs] = dep_region_grp.variables['raw_modeled_column'][:][valid_idx]

                            # Any additional variables we want to copy from the input files
                            for var_name in aux_vars_to_add_ip:
                                if not var_name in op_gid.variables:
                                    v_ = op_gid.createVariable(var_name, ip_instr_grp.variables[var_name].dtype, ('n_obs',), **comp_args)
                                    for attr_name in ip_instr_grp.variables[var_name].ncattrs():
                                        setattr(v_, attr_name, getattr(ip_instr_grp.variables[var_name], attr_name))
                                op_gid.variables[var_name][i_obs:i_obs+n_obs] = ip_instr_grp.variables[var_name][:][instr_pos]

                            # And any additional variables from the departure files
                            for var_name in aux_vars_to_add_dep:
                                if not var_name in op_gid.variables:
                                    v_ = op_gid.createVariable(var_name, dep_region_grp.variables[var_name].dtype, ('n_obs',), **comp_args)
                                    for attr_name in dep_region_grp.variables[var_name].ncattrs():
                                        setattr(v_, attr_name, getattr(dep_region_grp.variables[var_name], attr_name))
                                op_gid.variables[var_name][i_obs:i_obs+n_obs] = dep_region_grp.variables[var_name][:][valid_idx]

                            i_obs += n_obs

                        if i_obs > 0:
                            output_file_has_data = output_file_has_data or True

            if not output_file_has_data:
                os.remove(output_file)

    def extendedFilesToArchive(self, mode):
        super_list = super(ObsPack_OCO2_ACOS, self).extendedFilesToArchive(mode)

        file_list = []

        if mode == 'i':
            target_dir = os.path.join(self.archive_folder, 'inputs')

            dir_name = self.rcf.get('output.point.input.dir')
            site_code_files = glob(os.path.join(dir_name, '*_site_codes.dict'))
            for file_name in site_code_files:
                file_list.append((file_name, target_dir))

            dir_name = self.rcf.get('input.dir')
            file_list.append((os.path.join(dir_name, 'atmospheric_Delta.nc'), target_dir))
            file_list.append((os.path.join(dir_name, 'cosmogenic_production.nc4'), target_dir))

        if mode == 'o':
            arc_dir = os.path.join(self.archive_folder, 'outputs')
            for stage in ['apri', 'apos']:

                target_dir = os.path.join(arc_dir, 'daily-sat-%s'%stage)
                output_dir = os.path.join(self.outputdir, 'daily-sat-%s'%stage)
                source_files = glob.glob(os.path.join(output_dir, '*.nc'))
                for src_file in source_files:
                    file_list.append((src_file, target_dir))

                # TCCON comparisons
                fname = os.path.join(self.outputdir, 'tccon_comparison_%s.nc4'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, arc_dir))
                fname = os.path.join(self.outputdir, 'tccon_summary_%s.txt.gz'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, arc_dir))

                # Obspack aircraft comparisons
                fname = os.path.join(self.outputdir, 'obspack_aircraft_%s.nc4'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, arc_dir))

            src_file = os.path.join(self.outputdir, 'obspack_obs_comparison_CO2.nc')
            file_list.append((src_file, arc_dir))

            # 14CO2 measurement summary
            fname = os.path.join(self.outputdir, 'Del_14C_measurements.nc4')
            if os.path.exists(fname):
                file_list.append((fname, target_dir))

        super_list.extend(file_list)

        return super_list

    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        # did we add TCCON data?
        sat_instruments = self.rcf.get('CO2.sat.instruments', default='')
        tccon_data = 'TCCON' in sat_instruments

        self.switchOutputs('on')

        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            self.ObsPackAircraftMDM('apri')
            if tccon_data:
                self.summarizeTCCON('apri')

            # do we need to summarize satellite soundings into daily files?
            sat_summary_tracers = self.rcf.get('satellite.daily.summary.species', default='').split()
            if len(sat_summary_tracers) > 0:
                self.daily_sat_summary_files('apri', tracers=sat_summary_tracers)

        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            self.ObsPackAircraftMDM('apos')
            if tccon_data:
                self.summarizeTCCON('apos')

            outputs_to_monitor = self.rcf.get('optimize.monitor.output.list').split()
            make_station_comp = self.rcf.get('output.station.comparison', 'bool', default=('station.timeseries' in outputs_to_monitor))
            if make_station_comp:
                self.stationMismatches()

            # do we need to summarize satellite soundings into daily files?
            sat_summary_tracers = self.rcf.get('satellite.daily.summary.species', default='').split()
            if len(sat_summary_tracers) > 0:
                self.daily_sat_summary_files('apos', tracers=sat_summary_tracers)

            self.CreateObspackNum_table('CO2')
            self.Del_14C_by_site()

        self.switchOutputs('off')

    def CreateObspackNum_table(self, tracer):
        # An adaptation of the CreateObspackNum_table from Postprocess_CO2 for the fact that the modeled CO2
        # is the sum of CO2nat and CO2ff
        out_file = os.path.join(self.outputdir, 'obspack_obs_comparison_%s.nc'%tracer)

        if os.path.exists(out_file):
            os.remove(out_file)

        apri_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        apos_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')

        tracer_comps = self.tracer_comb[tracer]
        tr = tracer_comps[0] # just a sample tracer, for reading stuff that's common to all tracer components

        with my_Dataset(apri_file, 'r') as apri_fid, my_Dataset(apos_file, 'r') as apos_fid, my_Dataset(out_file, 'w') as ofid:
            apri_obsnum = apri_fid.groups['point'].groups[tr].variables['obspack_id'][:]
            apos_obsnum = apos_fid.groups['point'].groups[tr].variables['obspack_id'][:]

            if not np.all(apri_obsnum == apos_obsnum):
                raise RuntimeError('Ordering of obspack ids not identical between apri and apos files')

            apri_model = 0.0
            apos_model = 0.0
            for comp in tracer_comps:
                apri_model = apri_model + apri_fid.groups['point'].groups[comp].variables['model'][:]
                apos_model = apos_model + apos_fid.groups['point'].groups[comp].variables['model'][:]

            obs = apri_fid.groups['point'].groups[tr].variables['measurement'][:]
            obs_err = apri_fid.groups['point'].groups[tr].variables['measurement_error'][:]
            mdm = apri_fid.groups['point'].groups[tr].variables['sigma_mismatch'][:]

            comp_dict = {'zlib': True, 'shuffle': True, 'complevel': 6}

            ofid.createDimension('nobs', len(obs))

            v = ofid.createVariable('obspack_id', str, ('nobs',))
            v[:] = apos_obsnum
            setattr(v, 'long_name', 'ObsPack ID is an alphanumeric string that uniquely defines an in situ measurement')

            v = ofid.createVariable('observed', obs.dtype, ('nobs',), **comp_dict)
            v[:] = obs
            setattr(v, 'long_name', 'Observed %s mole fraction in ppm'%tracer)

            v = ofid.createVariable('observation_error', obs_err.dtype, ('nobs',), **comp_dict)
            v[:] = obs_err
            setattr(v, 'long_name', 'Measurement uncertainty only (ppm)')

            v = ofid.createVariable('model_prior', apri_model.dtype, ('nobs',), **comp_dict)
            v[:] = apri_model
            setattr(v, 'long_name', 'Modeled prior %s mole fraction in ppm'%tracer)

            v = ofid.createVariable('model_poste', apos_model.dtype, ('nobs',), **comp_dict)
            v[:] = apos_model
            setattr(v, 'long_name', 'Modeled posterior %s mole fraction in ppm'%tracer)

            v = ofid.createVariable('model_obs_mismatch', obs_err.dtype, ('nobs',), **comp_dict)
            v[:] = mdm
            setattr(v, 'long_name', 'Uncertainty assigned to measurement for assimilation (ppm)')
