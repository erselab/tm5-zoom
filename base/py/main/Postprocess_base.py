#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import numpy as np
from Utilities import *
from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta
from glob import glob
from random import choice
import os, shutil, string, subprocess, fnmatch, pickle
from collections import defaultdict

from helper_functions import my_Dataset, decimal_date, DateTime_funcs

# Optional module for progress bar
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm

# Optional module for multiprocessing
try:
    from mpire import WorkerPool
except ImportError:
    pass

# Stuff for debugging
#from inspect import currentframe, getframeinfo
#frameinfo = getframeinfo(currentframe()) ; print "%s -- %s"%(frameinfo.filename, frameinfo.lineno)

class Postprocess(DateTime_funcs):

    def __init__(self, tm5Obj):
        self.tm5Obj = tm5Obj
        self.rcf = rc.RcFile(os.environ['pyshell.rc'])
        self.species = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
        self.runid = self.rcf.get('runid')
        self.outputdir = tm5Obj.output_dir
        self.inputdir = self.rcf.get('input.dir')
        self.optim_output_file = os.path.join(self.outputdir, self.rcf.get('optimize.optimizedstate'))
        self.sat_split_period = self.rcf.get('output.satellite.split.period', default='m') # 'm' if files are split monthly, 'd' if split daily
        self.point_split_period = self.rcf.get('output.point.split.period', default='a')

        self.sat_ymd = []
        if self.sat_split_period == 'm':
            d = self.tm5Obj.StartTime.replace(day=1).replace(hour=0).replace(minute=10)
            while d <= self.tm5Obj.EndTime:
                self.sat_ymd.append((d.year, d.month))
                d += relativedelta(months=1)
        elif self.sat_split_period == 'd':
            d = self.tm5Obj.StartTime.replace(hour=0).replace(minute=10)
            while d <= self.tm5Obj.EndTime:
                self.sat_ymd.append((d.year,d.month,d.day))
                d += timedelta(days=1)
        elif self.sat_split_period == 'a':
            self.sat_ymd.append(None)

        self.point_ymd = []
        if self.point_split_period == 'y':
            d = self.tm5Obj.StartTime.replace(month=1).replace(day=1).replace(hour=0).replace(minute=10)
            while d <= self.tm5Obj.EndTime:
                self.point_ymd.append((d.year,))
                d += relativedelta(years=1)
        elif self.point_split_period == 'm':
            d = self.tm5Obj.StartTime.replace(day=1).replace(hour=0).replace(minute=10)
            while d <= self.tm5Obj.EndTime:
                self.point_ymd.append((d.year, d.month))
                d += relativedelta(months=1)
        elif self.point_split_period == 'd':
            d = self.tm5Obj.StartTime.replace(hour=0).replace(minute=10)
            while d <= self.tm5Obj.EndTime:
                self.point_ymd.append((d.year,d.month,d.day))
                d += timedelta(days=1)
        elif self.point_split_period == 'a':
            self.point_ymd.append(None)

        vpp_output_dir = self.rcf.get('vpp.output.dir') # Might contain <Y1>, <M2>, etc.
        vpp_input_dir = self.rcf.get('vpp.input.dir') # Might contain <Y1>, <M2>, etc.
        self.vpp_output_dir = tm5Obj.putDateString(vpp_output_dir)
        self.vpp_input_dir = tm5Obj.putDateString(vpp_input_dir)
        self.vpp_corr_dir = self.rcf.get('vpp.corr.dir')
        archive_folder = self.rcf.get('vpp.archive.dir')
        self.archive_folder = tm5Obj.putDateString(archive_folder)

        # Now put the folder tags
        self.vpp_input_dir = self.tm5Obj.putTag(self.vpp_input_dir, False)
        self.vpp_output_dir = self.tm5Obj.putTag(self.vpp_output_dir, False)
        self.archive_folder = self.tm5Obj.putTag(self.archive_folder, False)

        # The vpp.rc file should be tag-specific, so place it here
        self.vpp_rc_file = os.path.join(self.vpp_input_dir, 'vpp_in.rc')

        self.vpp_home_dir = self.rcf.get('vpp.home.dir')
        self.GetZoomRegions()
        outputs_to_monitor = self.rcf.get('optimize.monitor.output.list')
        self.outputs_to_monitor = ['output.'+key for key in outputs_to_monitor.split()]

    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        # Fake all outputs to be true
        self.switchOutputs('on')
        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            self.stationMismatches()
        # Set outputs to their proper values
        self.switchOutputs('off')

    def createStationIdLookup(self):
        # During the creation of point observations, a file such as CO2_site_codes.dict gets saved, one for each tracer.
        # It contains a mapping from the 'station_id' variable in the point obs input file to information about that station
        # or site. Here, we load that dictionary into self.station_id_dict. This is to eventually match the continuous
        # station time series with discrete point obs. The code here is very similar to Load_prev_site_ids of Observations_base,
        # except that there's a loop over tracers.
        site_id_save_file = dict.fromkeys(self.species)
        save_file = self.rcf.get('output.point.site_id.dict')
        for tracer in self.species:
            bname = os.path.basename(save_file)
            bname = '%s_%s'%(tracer, bname)
            site_id_save_file[tracer] = os.path.join(os.path.dirname(save_file), bname)

        self.station_id_dict = {}
        for tracer in self.species:
            self.station_id_dict[tracer] = {}

            if os.path.exists(site_id_save_file[tracer]):
                with open(site_id_save_file[tracer]) as fid:
                    self.station_id_dict[tracer] = pickle.load(fid)
            else:
                raise RuntimeError('Station ID lookup file %s does not exist'%site_id_save_file[tracer])

    def getModeledPoint(self, file_name, tracer, stat_id):
        """
        Return all modeled concentrations corresponding to a certain stat_id. In the vanilla version, this
        information is read from point_output and point_departure files. However, we can also read this
        information from aggregated_obs files. This is preferable in the case where the point files
        are split by day or month. So file_name should point to aggregated_obs_(prior/poste).nc4.
        """
        with my_Dataset(file_name, 'r') as fid:
            group_data = fid.groups['point'].groups[tracer]
            valid_indices = np.where(group_data.variables['station_id'][:] == stat_id)[0]
            mod_mix = group_data.variables['model'][:][valid_indices]
            obs_mix = group_data.variables['measurement'][:][valid_indices]
            mod_err = group_data.variables['sigma_mismatch'][:][valid_indices]
            obs_err = group_data.variables['measurement_error'][:][valid_indices]
            dates   = group_data.variables['times'][:][valid_indices]
        return mod_mix, obs_mix, mod_err, obs_err, dates

    def stationMismatches(self):
        if not self.rcf.get('output.station.timeseries', 'bool'):
            return
        self.createStationIdLookup()
        # At this point, self.station_id_dict is a dictionary storing, for each tracer, a mapping from the
        # site_id (numeric) to station info, which is another dictionary. E.g.,
        #
        # self.station_id_dict['CO2'][263] = {
        #     'lat' : 38.265003,
        #     'latitude' : 38.265003,
        #     'lon' : -121.491104,
        #     'longitude' : -121.491104,
        #     'alt' : 483.0,
        #     'altitude' : 483.0,
        #     'elevation' : 0.0,
        #     'name' : 'Walnut Grove, California (United States)',
        #     'country' : 'United States',
        #     'code' : 'WGC.NOAA',
        #     'type' : CM,
        #     'lab' : 'NOAA Global Monitoring Division',
        #     'lab_abbr' : 'NOAA',
        #     'n_obs' : 720,
        #     'nobs' : 720,
        #     'filename' : 'co2_wgc_tower-insitu_1_allvalid-483magl.nc',
        #     'static' : True,
        #     }
        #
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
        checkDir(comp_file)

        comp_dict = {'zlib': True, 'complevel': 5, 'shuffle': True}
        with my_Dataset(comp_file, 'w') as comp_fid:
            # create the root level dimensions
            comp_fid.createDimension('samples', None)
            comp_fid.createDimension('tracers', len(self.species))
            comp_fid.createDimension('date_components', 6)

            # create the root level variables
            comp_fid.createVariable('date_midpoints', np.int16, ('samples', 'date_components'), chunksizes=(2048,6), **comp_dict)

            # get the group structure from any one apos/apri file and create it in the comp file
            sample_apri_file = stat_apri_files[0] # e.g., stations_apri_20100302.nc4
            with my_Dataset(sample_apri_file, 'r') as fid:
                for attr_name in fid.ncattrs(): # e.g., 'starting time', 'tracer_names', ...
                    setattr(comp_fid, attr_name, getattr(fid, attr_name))

                for itr, tracer in enumerate(self.species):
                    comp_tgid = comp_fid.createGroup(tracer) # stations_comp.nc4/CO2

                    for stat_string, stat_gid in tqdm(list(fid.groups.items()), desc='Creating groups for tracer %s'%tracer): # stat_string is a string, e.g., 'station_00005'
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
                        if station_id in self.station_id_dict[tracer]:
                            station_attributes.update(self.station_id_dict[tracer][station_id])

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
                        comp_sgid.createVariable('apri_mix', np.float64, ('samples',), chunksizes=(2048,), **comp_dict)
                        comp_sgid.createVariable('apri_mix_err', np.float64, ('samples',), chunksizes=(2048,), **comp_dict)
                        comp_sgid.createVariable('apos_mix', np.float64, ('samples',), chunksizes=(2048,), **comp_dict)
                        comp_sgid.createVariable('apos_mix_err', np.float64, ('samples',), chunksizes=(2048,), **comp_dict)

            # first, loop through the months/days and stitch together the modeled time series
            cur_idx = 0

            for apri_file, apos_file in zip(stat_apri_files, stat_apos_files):
                with my_Dataset(apri_file, 'r') as apri_fid, my_Dataset(apos_file, 'r') as apos_fid:
                    # first add the time steps
                    l = len(apri_fid.dimensions['samples'])
                    comp_fid.variables['date_midpoints'][cur_idx:cur_idx+l, :] = apri_fid.variables['date_midpoints'][:].astype(np.int16)

                    # now the individual station data
                    for stat_string, apri_gid in tqdm(list(apri_fid.groups.items()), desc='Time series from %s'%os.path.basename(apri_file)):
                        apri_mixing_ratio = apri_gid.variables['mixing_ratio'][:]
                        apri_mixing_ratio_err = apri_gid.variables['mixing_ratio_err'][:]
                        apos_gid = apos_fid.groups[stat_string]
                        apos_mixing_ratio = apos_gid.variables['mixing_ratio'][:]
                        apos_mixing_ratio_err = apos_gid.variables['mixing_ratio_err'][:]

                        for itr, tracer in enumerate(self.species):
                            comp_gid = comp_fid.groups[tracer].groups[stat_string] # stat_string is 'stations_XXXXX' or 'stations_MXXXX'

                            comp_gid.variables['apri_mix'][cur_idx:cur_idx+l] = apri_mixing_ratio[itr]
                            comp_gid.variables['apri_mix_err'][cur_idx:cur_idx+l] = apri_mixing_ratio_err[itr]
                            comp_gid.variables['apos_mix'][cur_idx:cur_idx+l] = apos_mixing_ratio[itr]
                            comp_gid.variables['apos_mix_err'][cur_idx:cur_idx+l] = apos_mixing_ratio_err[itr]
                            # the rest come from observations

                cur_idx += l

            # now gather the observations at each station
            apri_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
            apos_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
            for tracer, tgid in comp_fid.groups.items():
                for stat_string, stgid in tqdm(list(tgid.groups.items()), desc='Filling in obs for %s'%tracer):
                    try:
                        station_id = int(stat_string.split('_')[1])
                    except ValueError: # station_id is (-)ve, so stat_string is (e.g.) station_M005
                        station_id = -int(stat_string.split('_')[1][1:])

                    if not station_id in self.station_id_dict[tracer]:
                        # this tracer does not have an observation at this site
                        continue

                    apri_mix, obs, apri_err, obs_err,     _ = self.getModeledPoint(apri_file, tracer, station_id)
                    apos_mix,   _, apos_err,       _, dates = self.getModeledPoint(apos_file, tracer, station_id)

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

                    if n_obs == 0:
                        continue

                    stgid.createDimension('observations', n_obs)

                    v = stgid.createVariable('date_midpoints', np.int16, ('observations', 'date_components'), **comp_dict)
                    v[:] = dates
                    v = stgid.createVariable('obs_mix', np.float64, ('observations',), **comp_dict)
                    v[:] = obs
                    v = stgid.createVariable('obs_mix_err', np.float64, ('observations',), **comp_dict)
                    v[:] = obs_err
                    v = stgid.createVariable('mod_mix_apri', np.float64, ('observations',), **comp_dict)
                    v[:] = apri_mix
                    v = stgid.createVariable('mod_mix_apos', np.float64, ('observations',), **comp_dict)
                    v[:] = apos_mix
                    v = stgid.createVariable('mod_mix_err', np.float64, ('observations',), **comp_dict)
                    v[:] = apri_err

    def Classify_by_local_date(self, utc_times, lons):
        # Given a set of UTC times and longitudes, group them by day according to local time. This is useful, e.g., when dealing
        # with aircraft profiles and organizing by day of flight.
        local_times = [t + timedelta(hours=l/15.0) for t,l in zip(utc_times, lons)]
        ret_dict = defaultdict(list)
        for i,t in enumerate(local_times):
            key = datetime(t.year, t.month, t.day)
            ret_dict[key].append(i)
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)
        return ret_dict

    def switchOutputs(self, switch):
        if switch == 'on':
            self.original_outputs = {}
            for key in self.outputs_to_monitor:
                # the key may not exist in the rc file, in which case F90 will take the default value of false
                self.original_outputs[key] = self.rcf.get(key, default='F')
                self.rcf.replace_add(key, 'T')
        elif switch == 'off':
            for key, value in self.original_outputs.items():
                self.rcf.replace_add(key, value)

    def GetZoomRegions(self):
        self.region_names = self.rcf.get('regions').split()
        self.zoom_dict = dict.fromkeys(self.region_names)
        for i_reg, region in enumerate(self.region_names):
            self.zoom_dict[region] = {}
            self.zoom_dict[region]['xbeg'] = self.rcf.get('region.'+region+'.xbeg','float')
            self.zoom_dict[region]['ybeg'] = self.rcf.get('region.'+region+'.ybeg','float')
            self.zoom_dict[region]['xend'] = self.rcf.get('region.'+region+'.xend','float')
            self.zoom_dict[region]['yend'] = self.rcf.get('region.'+region+'.yend','float')
            self.zoom_dict[region]['im'] = self.rcf.get('region.'+region+'.im','int')
            self.zoom_dict[region]['jm'] = self.rcf.get('region.'+region+'.jm','int')
            self.zoom_dict[region]['xref'] = self.rcf.get('region.'+region+'.xref','float')
            self.zoom_dict[region]['yref'] = self.rcf.get('region.'+region+'.yref','float')
            self.zoom_dict[region]['resol_lat'] = self.rcf.get('region.dy', 'float')/self.rcf.get('region.'+region+'.yref','float')
            self.zoom_dict[region]['resol_lon'] = self.rcf.get('region.dx', 'float')/self.rcf.get('region.'+region+'.xref','float')
            self.zoom_dict[region]['short_name'] = self.rcf.get('my.region%1is'%(i_reg+1))

    def readFile(self, inFile, emisType, monthIndex):
        with my_Dataset(inFile, 'r') as fid:
            # emisType should be one of 'posterior' or 'prior'
            if emisType == 'posterior':
                var_name = 'poste_emission'
                std_name = 'poste_emission_std'
            elif emisType == 'prior':
                var_name = 'prior_emission'
                std_name = 'prior_emission_std'
            out_emis_total = {}
            out_emis_std = {}
            for grp_name, grp in fid.groups.items():
                em = grp.variables[var_name][:, monthIndex]
                em = np.sum(em, axis=0)
                d_em = grp.variables[std_name][:, monthIndex]
                # sometimes the posterior emission uncertainty will be zero, which is an artifact
                if emisType == 'posterior':
                    d_pri_em = grp.variables['prior_emission_std'][:, monthIndex]
                    d_em = self.correctZeroPosterior(d_em, d_pri_em)
                d_em = np.sqrt(np.sum(d_em**2, axis=0))
                out_emis_total[grp_name] = em
                out_emis_std[grp_name] = d_em

        return out_emis_total, out_emis_std

    def summarizeEmissions(self):
        """
        This reads the emission_apos and emission_apri files, and reports the total prior and posterior
        emission from each category. Further, since VPP eventually applies a land sea mask on the emissions,
        we apply it here as well to calculate the effective emission from the land and the sea.
        """
        # What's the land sea mask?
        lsmask_file = os.path.join(self.vpp_home_dir, 'data', 't3_regions_extended.nc')
        with my_Dataset(lsmask_file, 'r') as fid:
            lsmask = fid.variables['LSMASK'][:].astype(np.float64) # 0.5 x 0.5 degree resolution, 360 x 720
        self.coarsenLSMask(lsmask)
        # Get all the categories
        self.category_sum = {'prior': {}, 'posterior': {}}
        fname = os.path.join(self.outputdir, 'emission_apri.nc4')
        with my_Dataset(fname, 'r') as fid:
            for region_name in self.region_names:
                reg_cats = list(fid.groups[region_name].groups.keys())
                for cat in reg_cats:
                    if not cat in self.category_sum['prior']:
                        self.category_sum['prior'][cat] = {'total': 0.0, 'land': 0.0, 'sea': 0.0}
                        self.category_sum['posterior'][cat] = {'total': 0.0, 'land': 0.0, 'sea': 0.0}
        # Now aggregate, starting with the prior
        fileName = os.path.join(self.outputdir, 'emission_apri.nc4')
        self.sumEmission(fileName, 'prior')
        fileName = os.path.join(self.outputdir, 'emission_apos.nc4')
        self.sumEmission(fileName, 'posterior')
        # Now print
        print("Prior emissions")
        print("===============")
        print()
        emis_type = 'prior'
        sea_total = 0.0
        land_total = 0.0
        for cat in self.category_sum[emis_type].keys():
            print(cat.ljust(15), " :: ", "Total = %10.5f"%self.category_sum[emis_type][cat]['total'], ", from land = %10.5f"%self.category_sum[emis_type][cat]['land'], ", from sea = %10.5f"%self.category_sum[emis_type][cat]['sea'])
            sea_total += self.category_sum[emis_type][cat]['sea']
            land_total += self.category_sum[emis_type][cat]['land']
        print()
        print('Global ocean'.ljust(15), " :: %10.5f"%sea_total)
        print('Global land'.ljust(15), " :: %10.5f"%land_total)
        print()
        print("Posterior emissions")
        print("===================")
        print()
        emis_type = 'posterior'
        sea_total = 0.0
        land_total = 0.0
        for cat in self.category_sum[emis_type].keys():
            print(cat.ljust(15), " :: ", "Total = %10.5f"%self.category_sum[emis_type][cat]['total'], ", from land = %10.5f"%self.category_sum[emis_type][cat]['land'], ", from sea = %10.5f"%self.category_sum[emis_type][cat]['sea'])
            sea_total += self.category_sum[emis_type][cat]['sea']
            land_total += self.category_sum[emis_type][cat]['land']
        print()
        print('Global ocean'.ljust(15), " :: %10.5f"%sea_total)
        print('Global land'.ljust(15), " :: %10.5f"%land_total)

    def sumEmission(self, fileName, emis_type):
        # emis_type is either 'prior' or 'posterior'
        fac = (12.017/44.01) * 1.0E-12 # factor to convert from Kg CO2 to Pg C
        with my_Dataset(fileName, 'r') as fid:
            for region in self.region_names:
                for category in fid.groups[region].groups.keys():
                    time_start = fid.groups[region].groups[category].variables['time_start'][:]
                    time_end   = fid.groups[region].groups[category].variables['time_end'][:]
                    emis_array = fid.groups[region].groups[category].variables['emission'][:]
                    emis_array = self.temporalTotal(emis_array, time_start, time_end) # from kg/per/gridbox to kg/gridbox
                    self.category_sum[emis_type][category]['total'] += np.sum(emis_array) * fac
                    self.category_sum[emis_type][category]['land'] += np.sum(emis_array * self.lsmasks[region]) * fac
                    self.category_sum[emis_type][category]['sea'] += np.sum(emis_array * (1.0-self.lsmasks[region])) * fac

    def temporalTotal(self, emis_array, time_start, time_end, tagg_start=datetime(2009,6,1), tagg_end=datetime(2010,6,1)):
        """
        Given a list of starting and ending times, and an input array of dimensions nt x ... x ...
        sum up the first axis with weights equal to the seconds in each time interval. The sum
        should reflect only emissions within a time window specified by tagg_start and tagg_end.
        """
        t_start = [datetime(*t) for t in time_start]
        t_end = [datetime(*t) for t in time_end]
        t_interv = [t_e - t_s for t_e,t_s in zip(t_end, t_start)]
        t_interv = np.array([dt.seconds + 86400.0 * dt.days for dt in t_interv])
        t_frac = np.zeros_like(t_interv)
        for i in range(len(t_frac)):
            dt = min(tagg_end, t_end[i]) - max(tagg_start, t_start[i])
            dt = dt.seconds + 86400.0 * dt.days
            if dt > 0.0:
                t_frac[i] = dt/t_interv[i]
        ret_array = np.zeros(shape(emis_array)[1:], emis_array.dtype)
        for i in range(emis_array.shape[0]):
            ret_array = ret_array + t_interv[i] * emis_array[i] * t_frac[i]
        return ret_array

    def coarsenLSMask(self, lsmask):
        """
        Given a high-resolution, global lsmask, create region-specific land-sea masks
        """
        self.lsmasks = dict.fromkeys(self.region_names)
        lsmask_im, lsmask_jm = lsmask.shape[1], lsmask.shape[0] # lsmask is nlat x nlon
        lsmask_xres = 360.0/lsmask_im
        lsmask_yres = 180.0/lsmask_jm
        for region in self.region_names:
            xbeg = self.zoom_dict[region]['xbeg']
            ybeg = self.zoom_dict[region]['ybeg']
            xend = self.zoom_dict[region]['xend']
            yend = self.zoom_dict[region]['yend']
            im   = self.zoom_dict[region]['im']
            jm   = self.zoom_dict[region]['jm']
            xres = self.zoom_dict[region]['resol_lon']
            yres = self.zoom_dict[region]['resol_lat']
            xlmp = int(xres/lsmask_xres)
            ylmp = int(yres/lsmask_yres)
            self.lsmasks[region] = np.zeros((jm,im), np.float64)
            for i in range(im):
                for j in range(jm):
                    x_idx = int((xbeg + xres * i + 180.0)/lsmask_xres)
                    y_idx = int((ybeg + yres * j + 90.0)/lsmask_yres)
                    self.lsmasks[region][j,i] = np.sum(lsmask[y_idx:y_idx+ylmp, x_idx:x_idx+xlmp]) /(xlmp*ylmp)

    def correctZeroPosterior(self, std_poste, std_prior):
        zero_indices = std_poste == 0.0
        std_poste[zero_indices] = std_prior[zero_indices]
        return std_poste

    def SatelliteMismatch(self, ymd_tuple, tracer, sandwichdir=''):
        # Do we want to summarize all satellite instruments? Sometimes, e.g., for OCO2 + TCCON CO2 inversions, we only want
        # to summarize TCCON soundings, since OCO2 soundings are summarized by Andy Jacobson's files anyway.
        try:
            instr_excl_list = [int(s) for s in self.rcf.get('output.satellite.summarize.instr.excl').split()]
        except KeyError:
            instr_excl_list = []

        ret_dict = defaultdict(list)
        var_props = {}

        sat_input_dir = self.rcf.get('output.satellite.output.directory')
        sat_input_pfx = self.rcf.get('output.satellite.ipfile.prefix')

        # Add some variables from inputfile_*.nc4 which may not exist in that form in the OCO2 lite files
        #aux_vars_to_add  = self.rcf.get('satellite.OCO2.ACOS.agg_file.aux_vars').split()

        if self.sat_split_period == 'm':
            departure_file = os.path.join(self.outputdir, 'satellite', sandwichdir, 'sat-track_departures_%04i%02i.nc4'%ymd_tuple)
            input_file = os.path.join(sat_input_dir, '%s%04i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
        elif self.sat_split_period == 'd':
            departure_file = os.path.join(self.outputdir, 'satellite', sandwichdir, 'sat-track_departures_%04i%02i%02i.nc4'%ymd_tuple)
            input_file = os.path.join(sat_input_dir, '%s%04i%02i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
        else:
            raise KeyError('Invalid split period %s specified for satellite data'%self.sat_split_period)

        if os.path.exists(departure_file):
            with my_Dataset(departure_file, 'r') as dep_fid, my_Dataset(input_file, 'r') as ip_fid:
                for region_name in self.region_names:
                    if not region_name in dep_fid.groups:
                        continue # no departures for this zoom region

                    region_data = dep_fid.groups[region_name]
                    if tracer in region_data.groups:
                        tracer_data = region_data.groups[tracer] # from departure file

                        if 'valid_departure' in tracer_data.variables:
                            valid_idx = (tracer_data.variables['valid_departure'][:] == 1)
                        else:
                            _N = len(tracer_data.dimensions['n_obs'])
                            valid_idx = np.zeros(_N, bool)
                            valid_idx[:] = True

                        # if instr_list is not empty, only accept soundings from the listed instruments
                        if len(instr_excl_list) > 0:
                            instr_idx = np.array([(i not in instr_excl_list) for i in tracer_data.variables['instrument'][:]])
                            valid_idx = np.logical_and(valid_idx, instr_idx)

                        #instrument_idx = tracer_data.variables['instrument_index'][:][valid_idx]

                        ret_dict['instrument'].extend( tracer_data.variables['instrument'][:][valid_idx] )
                        var_props['instrument'] = {'description': 'Instrument number'}

                        ret_dict['model'].extend( tracer_data.variables['modeled_column'][:][valid_idx] )
                        var_props['model'] = {'description': 'Modeled column average with retrieval averaging kernel and prior'}

                        ret_dict['measurement'].extend( tracer_data.variables['measured_column'][:][valid_idx] )
                        var_props['measurement'] = {'description': 'Observed column average'}

                        ret_dict['sigma_mismatch'].extend( tracer_data.variables['sigma_column'][:][valid_idx] )
                        var_props['sigma_mismatch'] = {'description': 'Total error in the model-obs mismatch'}

                        ret_dict['latitude'].extend( tracer_data.variables['lat'][:][valid_idx] )
                        var_props['latitude'] = {'unit': 'degrees north'}

                        ret_dict['longitude'].extend( tracer_data.variables['lon'][:][valid_idx] )
                        var_props['longitude'] = {'unit': 'degrees east'}

                        ret_dict['times'].extend( tracer_data.variables['idate'][:][valid_idx] )
                        var_props['times'] = {'description': 'sounding date and time (UTC)'}

                        # convert to seconds since something for ease of calculation
                        orig_time = datetime(2000,1,1)
                        float_times = [(datetime(*d) - orig_time).total_seconds() for d in tracer_data.variables['idate'][:][valid_idx]]
                        ret_dict['float_times'].extend( float_times )
                        var_props['float_times'] = {'description': 'seconds since %s'%orig_time.strftime("%Y-%m-%d %H:%M:%S")}

                        if 'raw_modeled_column' in tracer_data.variables:
                            ret_dict['raw_model'].extend( tracer_data.variables['raw_modeled_column'][:][valid_idx] )
                            var_props['raw_model'] = {'description': 'Modeled column average without retrieval averaging kernel'}

                        if 'raw_modeled_column_err' in tracer_data.variables:
                            ret_dict['raw_model_err'].extend( tracer_data.variables['raw_modeled_column_err'][:][valid_idx] )
                            var_props['raw_model_err'] = {'description': 'Error in the modeled column average (no averaging kernel)'}

            times = np.array([datetime(*t) for t in ret_dict['times']])
            sort_order = np.argsort(times)
            for k,v in ret_dict.items():
                ret_dict[k] = np.array(v)[sort_order]

        ret_dict['var_props'] = var_props

        return ret_dict

    def PointMismatch(self, ymd_tuple, tracer, station_id=None):
        # Return the times, latitudes, longitudes, altitudes, model, measurement and the mismatch error
        # corresponding to a list of station_ids. If station_id is not supplied, return all data.

        dir_name = self.rcf.get('output.point.input.dir')
        if self.point_split_period == 'a':
            point_input_file = os.path.join(dir_name, 'point_input.nc4')
            point_dep_file = os.path.join(self.outputdir, 'point', 'point_departures.nc4')
            point_track_file = os.path.join(self.outputdir, 'point', 'point_output.nc4')
        elif self.point_split_period == 'y':
            point_input_file = os.path.join(dir_name, 'point_input_%04i.nc4'%ymd_tuple)
            point_dep_file = os.path.join(self.outputdir, 'point', 'point_departures_%04i.nc4'%ymd_tuple)
            point_track_file = os.path.join(self.outputdir, 'point', 'point_output_%04i.nc4'%ymd_tuple)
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

        with my_Dataset(point_dep_file, 'r') as dep_fid, my_Dataset(point_input_file, 'r') as ip_fid, my_Dataset(point_track_file, 'r') as track_fid:

            ret_dict = defaultdict(list)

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
                if 'obspack_num' in ip_fid.groups[tracer].variables:
                    ret_dict['obspack_num'].extend(list(ip_fid.groups[tracer].variables['obspack_num'][:][indices]))
                if 'obspack_id' in ip_fid.groups[tracer].variables:
                    ret_dict['obspack_id'].extend(list(ip_fid.groups[tracer].variables['obspack_id'][:][indices]))
                ret_dict['station_id'].extend(list(ip_fid.groups[tracer].variables['station_id'][:][indices]))
                if 'meteo' in track_fid.groups[region].groups[tracer].groups:
                    for var_name, var_value in track_fid.groups[region].groups[tracer].groups['meteo'].variables.items():
                        ret_dict[var_name].extend(list(var_value[:][valid_indices]))

        dtm_times = np.array([datetime(*t) for t in ret_dict['times']])
        sort_order = np.argsort(dtm_times)
        del dtm_times
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        return ret_dict

    def summarizeSatellite(self, ofid):
        ogid = ofid.createGroup('satellite')
        comp_dict = {'zlib': True, 'complevel': 5, 'shuffle': True}

        for tracer in self.species:
            tgid = ogid.createGroup(tracer)

            i_obs = {}
            for ymd_tuple in self.sat_ymd:
                data_dict = self.SatelliteMismatch(ymd_tuple, tracer)
                if len(data_dict['latitude']) == 0:
                    continue

                # create times_decimal
                _t = [datetime(*d) for d in data_dict['times']]
                data_dict['times_decimal'] = decimal_date(_t)
                data_dict['var_props']['times_decimal'] = {'comment': 'Floating point year'}

                # Now classify according to instrument, if there are multiple instruments
                try:
                    sat_instruments = self.rcf.get('%s.sat.instruments'%tracer).split()
                    instr_dict = dict.fromkeys(sat_instruments)
                    for instr_name in sat_instruments:
                        instr_dict[instr_name] = self.rcf.get('%s.%s.instrument.group'%(tracer, instr_name), 'int')
                except KeyError:
                    unique_instr = np.unique(data_dict['instrument'])
                    if len(unique_instr) > 1:
                        raise RuntimeError('List of satellite instruments not defined in rc file, yet there appears to be %i instruments'%len(unique_instr))
                    else:
                        instr_num = unique_instr[0]
                        instr_dict = {'instrument_%02i'%instr_num: instr_num}

                for instrument, instr_num in instr_dict.items():
                    instr_idx = (data_dict['instrument'] == instr_num)
                    num_obs = instr_idx.sum()
                    if num_obs == 0:
                        continue

                    if instrument not in tgid.groups:
                        igid = tgid.createGroup(instrument)
                        igid.createDimension('n_obs', 0)
                        i_obs[instrument] = 0
                    else:
                        igid = tgid.groups[instrument]

                    var_names = list(data_dict['var_props'].keys())

                    # If we are assimilating profiles, the measurement will not just be the total column
                    # Note that this code currently assumes profiles/no-profiles for all instruments, so
                    # this needs to be fixed for the case when we have one profile and one total column.
                    if data_dict['model'].ndim == 2:
                        if 'n_channel' not in igid.dimensions:
                            n_channel = data_dict['model'].shape[1]
                            igid.createDimension('n_channel', n_channel)

                    for var_name in var_names:
                        var_value = data_dict[var_name][instr_idx]

                        # create the variable if it doesn't exist, and specify chunksizes to avoid a chunksize of 1, which increases storage and takes forever to read
                        if var_name not in igid.variables:
                            if var_name == 'times':
                                nc_var = igid.createVariable(var_name, var_value.dtype, ('n_obs', 'time_components'), chunksizes=(1024,6), **comp_dict)
                            else:
                                if var_value.ndim == 1:
                                    nc_var = igid.createVariable(var_name, var_value.dtype, ('n_obs',), chunksizes=(1024,), **comp_dict)
                                elif var_value.ndim == 2:
                                    nc_var = igid.createVariable(var_name, var_value.dtype, ('n_obs', 'n_channel'), chunksizes=(1024,n_channel), **comp_dict)
                                else:
                                    print('Do not know how to handle variable ', var_name)
                                    print('Variable has shape ', var_value.shape)
                                    raise RuntimeError

                            for attr_name, attr_value in data_dict['var_props'][var_name].items():
                                setattr(nc_var, attr_name, attr_value)

                        else:
                            nc_var = igid.variables[var_name]

                        # now put the values in
                        if var_value.ndim == 2:
                            nc_var[i_obs[instrument]:i_obs[instrument]+num_obs, :] = var_value
                        else:
                            nc_var[i_obs[instrument]:i_obs[instrument]+num_obs] = var_value

                    print('%i obs written for instrument %s on %s'%(num_obs, instrument, datetime(*ymd_tuple).strftime("%Y-%m-%d")))

                    i_obs[instrument] += num_obs

    def summarizePoint(self, ofid):
        ogid = ofid.createGroup('point')
        comp_dict = {'zlib': True, 'shuffle': True, 'complevel': 1, 'chunksizes': (262144,)}
        comp_dict_time = {'zlib': True, 'shuffle': True, 'complevel': 1, 'chunksizes': (262144,6)}

        for tracer in self.species:
            tgid = ogid.createGroup(tracer)
            tgid.createDimension('n_obs', None)
            i = 0

            for ymd_tuple in tqdm(self.point_ymd, desc='Summarizing point obs for tracer %s'%tracer):
                ret_dict = self.PointMismatch(ymd_tuple, tracer)
                if len(ret_dict.keys()) == 0:
                    continue

                N = len(ret_dict['lats'])

                if 'latitude' not in tgid.variables:
                    # create all the variables necessary
                    var = tgid.createVariable('latitude', np.float32, ('n_obs',), **comp_dict)
                    var.unit = 'degrees north'

                    var = tgid.createVariable('longitude', np.float32, ('n_obs',), **comp_dict)
                    var.unit = 'degrees east'

                    var = tgid.createVariable('altitude', np.float32, ('n_obs',), **comp_dict)
                    var.unit = 'meters above sea level'

                    var = tgid.createVariable('times', np.int16, ('n_obs', 'time_components'), **comp_dict_time)
                    var.comment = 'UTC time (year, month, day, hour, minute, second)'

                    var = tgid.createVariable('times_decimal', np.float64, ('n_obs',), **comp_dict)
                    var.comment = 'Floating point year'

                    _ = tgid.createVariable('model', np.float64, ('n_obs',), **comp_dict)
                    _ = tgid.createVariable('measurement', np.float64, ('n_obs',), **comp_dict)
                    _ = tgid.createVariable('measurement_error', np.float64, ('n_obs',), **comp_dict)
                    _ = tgid.createVariable('sigma_mismatch', np.float64, ('n_obs',), **comp_dict)
                    _ = tgid.createVariable('station_id', np.int32, ('n_obs',), **comp_dict)

                tgid.variables['latitude'][i:i+N] = np.array(ret_dict['lats'], np.float32)
                del ret_dict['lats']

                tgid.variables['longitude'][i:i+N] = np.array(ret_dict['lons'], np.float32)
                del ret_dict['lons']

                tgid.variables['altitude'][i:i+N] = np.array(ret_dict['alts'], np.float32)
                del ret_dict['alts']

                tgid.variables['times'][i:i+N] = np.array(ret_dict['times'], np.int16)
                _t = [datetime(*d) for d in ret_dict['times']]
                tgid.variables['times_decimal'][i:i+N] = decimal_date(_t)
                del ret_dict['times']

                tgid.variables['model'][i:i+N] = np.array(ret_dict['mod_mix'], np.float64)
                del ret_dict['mod_mix']

                tgid.variables['measurement'][i:i+N] = np.array(ret_dict['obs_mix'], np.float64)
                del ret_dict['obs_mix']

                tgid.variables['measurement_error'][i:i+N] = np.array(ret_dict['obs_err'], np.float64)
                del ret_dict['obs_err']

                tgid.variables['sigma_mismatch'][i:i+N] = np.array(ret_dict['sigma_mix'], np.float64)
                del ret_dict['sigma_mix']

                tgid.variables['station_id'][i:i+N] = np.array(ret_dict['station_id'], np.int32)
                del ret_dict['station_id']

                # Now write any other stuff that's not been already written out
                for k,v in ret_dict.items():
                    var_value = np.array(v)
                    if not k in tgid.variables:
                        if type(var_value[0]) is np.str_:
                            var = tgid.createVariable(k, str, ('n_obs',))
                        else:
                            var = tgid.createVariable(k, var_value.dtype, ('n_obs',), **comp_dict)
                    else:
                        var = tgid.variables[k]
                    var[i:i+N] = var_value

                del ret_dict
                i += N

    def summarizeObservations(self, outFile):
        outFile = os.path.join(self.outputdir, outFile)
        if os.path.exists(outFile):
            os.remove(outFile)

        summarize_point_obs = self.rcf.get('output.point', 'bool') and self.rcf.get('summary.includes.point.obs', 'bool', default=True)
        summarize_sat_obs = self.rcf.get('output.satellite', 'bool') and self.rcf.get('summary.includes.sat.obs', 'bool', default=True)

        with my_Dataset(outFile,'w') as ofid:
            ofid.createDimension('time_components', 6)

            # first the satellite observations
            if summarize_sat_obs:
                self.summarizeSatellite(ofid)

            if summarize_point_obs:
                self.summarizePoint(ofid)

    def create_daily_summary(self, ymd_tuple, stage, tracers_to_summarize):
        sat_input_dir = self.rcf.get('output.satellite.output.directory')
        sat_input_pfx = self.rcf.get('output.satellite.ipfile.prefix')
        output_dir = os.path.join(self.outputdir, 'daily-sat-%s'%stage)

        daily_file_pfx = self.rcf.get('satellite.summary.daily.file.prefix', default='TM5-4DVAR.histo_inputs.') # e.g., TM5-4DVAR.vCy3-1.4.histo_inputs.
        comp_args = {'zlib': True, 'complevel': 5, 'shuffle': True}

        if self.sat_split_period == 'd':
            departure_file  = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i%02i.nc4'%ymd_tuple)
            input_file      = os.path.join(sat_input_dir, '%s%04i%02i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
            output_file     = os.path.join(output_dir, daily_file_pfx+'%04i%02i%02i.nc'%ymd_tuple)
        elif self.sat_split_period == 'm':
            departure_file  = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i.nc4'%ymd_tuple)
            input_file      = os.path.join(sat_input_dir, '%s%04i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
            output_file     = os.path.join(output_dir, daily_file_pfx+'%04i%02i.nc'%ymd_tuple)

        output_file_has_data = False

        with my_Dataset(output_file, 'w') as op_fid:
            for tracer in tracers_to_summarize:
                # which instruments need to be summarized?
                instruments = self.rcf.get('satellite.%s.daily.summary.instruments'%tracer, default='').split()

                # determine which variables need to be copied
                online_bc = self.rcf.get('%s.optimize.sat.bias.parameter'%tracer, 'bool', default=False)
                model_error = not self.rcf.get('sat.%s.only.obs.error'%tracer, 'bool', default=False)

                for instrument in instruments:
                    instr_num = self.rcf.get('%s.%s.instrument.group'%(tracer, instrument), 'int')
                    ip_instr_grp_name = 'instrument_%02i'%instr_num
                    with my_Dataset(input_file, 'r') as ip_fid:
                        instr_exists = ip_instr_grp_name in ip_fid.groups[tracer].groups

                    if not instr_exists:
                        continue

                    # variables to add from input files, e.g., operation_mode surface_type sounding_id data_type
                    aux_vars_to_add_ip = self.rcf.get('satellite.%s.%s.agg_file.aux_vars.input'%(tracer, instrument), default='').split()
                    # similar list from the departure files
                    aux_vars_to_add_dep = self.rcf.get('satellite.%s.%s.agg_file.aux_vars.departure'%(tracer, instrument), default='').split()
                    # some satellite-specific rc keys
                    input_xgas_var = self.rcf.get('satellite.%s.%s.xgas_var'%(tracer, instrument))
                    input_xgas_error_var = self.rcf.get('satellite.%s.%s.xgas_error_var'%(tracer, instrument))

                    if not tracer in op_fid.groups:
                        op_tgid = op_fid.createGroup(tracer)
                    else:
                        op_tgid = op_fid.groups[tracer]
                    op_gid = op_tgid.createGroup(instrument)

                    with my_Dataset(departure_file, 'r') as dep_fid, my_Dataset(input_file, 'r') as ip_fid:
                        # create the variables in the output file
                        op_gid.createDimension('n_obs', 0)

                        # Find the instrument group in the input file which corresponds to this instrument
                        ip_tracer_grp = ip_fid.groups[tracer]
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

                        if online_bc:
                            v = op_gid.createVariable('corrected_X%s'%tracer, np.float64,    ('n_obs',), **comp_args)
                            v.description = 'If bias correction is estimated online, this is the measured X%s with online bias correction applied'%tracer
                            v = op_gid.createVariable('bias_corr_X%s'%tracer, np.float64,    ('n_obs',), **comp_args)
                            v.description = 'The online bias correction applied to %s X%s'%(instrument, tracer)

                        # _ = op_gid.createVariable('input_pos',      np.int32,      ('n_obs',), **comp_args)
                        # _ = op_gid.createVariable('instr_pos',      np.int32,      ('n_obs',), **comp_args)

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
                            if not tracer in region_data.groups:
                                continue

                            dep_region_grp = region_data.groups[tracer]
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
                            op_gid.variables['decimal_date'][i_obs:i_obs+n_obs] = decimal_date(utc_times)

                            # The 'measured_column' variable in the departure files is bias-corrected, if bias correction was optimized.
                            # The un-bias corrected values are in the input files. In case the bias correction was not optimized, those
                            # two sets of values would be identical
                            op_gid.variables['measured_X%s'%tracer][i_obs:i_obs+n_obs] = ip_instr_grp.variables[input_xgas_var][:][instr_pos]
                            if online_bc:
                                op_gid.variables['corrected_X%s'%tracer][i_obs:i_obs+n_obs] = dep_region_grp.variables['measured_column'][:][valid_idx]
                                op_gid.variables['bias_corr_X%s'%tracer][i_obs:i_obs+n_obs] = dep_region_grp.variables['bias_correction'][:][valid_idx]

                            op_gid.variables['sigma_X%s'%tracer][i_obs:i_obs+n_obs] = dep_region_grp.variables['sigma_column'][:][valid_idx]
                            if model_error:
                                op_gid.variables['sigma_measured_X%s'%tracer][i_obs:i_obs+n_obs] = ip_instr_grp.variables[input_xgas_error_var][:][instr_pos]

                            op_gid.variables['modeled_X%s'%tracer][i_obs:i_obs+n_obs] = dep_region_grp.variables['modeled_column'][:][valid_idx]
                            op_gid.variables['modeled_raw'][i_obs:i_obs+n_obs] = dep_region_grp.variables['raw_modeled_column'][:][valid_idx]
                            # op_gid.variables['input_pos'][i_obs:i_obs+n_obs] = input_pos # I don't see why this needs to be written
                            # op_gid.variables['instr_pos'][i_obs:i_obs+n_obs] = instr_pos # I don't see why this needs to be written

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

    def daily_sat_summary_files(self, stage, **kwargs):
        output_dir = os.path.join(self.outputdir, 'daily-sat-%s'%stage)
        if not os.path.isdir(output_dir):
            os.makedirs(output_dir)
        ok_file = os.path.join(output_dir, 'summary.ok')
        if os.path.exists(ok_file):
            os.remove(ok_file)

        if not self.sat_split_period in ['d', 'm']:
            raise RuntimeError('This routine only works for daily or monthly files')

        if 'tracers' in kwargs:
            tracers_to_summarize = kwargs['tracers']
        else:
            tracers_to_summarize = self.rcf.get('satellite.daily.summary.species', default='').split()

        # make a list of YMD tuples for which departure files exist
        ymd_with_departure = []
        for ymd_tuple in self.sat_ymd:
            if self.sat_split_period == 'd':
                departure_file  = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i%02i.nc4'%ymd_tuple)
            elif self.sat_split_period == 'm':
                departure_file  = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i.nc4'%ymd_tuple)

            if os.path.exists(departure_file):
                ymd_with_departure.append(ymd_tuple)

        # are we going to use multiprocessing or not?
        if 'num_jobs' in kwargs:
            num_jobs = kwargs['num_jobs']
        else:
            num_jobs = self.rcf.get('par.workers', 'int', default=1)
        do_par = (num_jobs > 1) and ('mpire' in sys.modules)

        if do_par:
            call_args = [(ymd_tuple, stage, tracers_to_summarize) for ymd_tuple in ymd_with_departure]
            with WorkerPool(n_jobs=num_jobs) as pool:
                ret_list = pool.map(
                    self.create_daily_summary, call_args, progress_bar=True,
                    progress_bar_options={'desc': 'Creating daily satellite summary files on %i processors'%(num_jobs)})
        else:
            for ymd_tuple in tqdm(ymd_with_departure, desc='Creating daily satellite summary files'):
                self.create_daily_summary(ymd_tuple, stage, tracers_to_summarize)

        with open(ok_file, 'w') as fid:
            pass

    def makeVPP_rcFile(self):
        # First, create a blank rc file
        self.vpp_rc = rc.RcFile('/dev/null')

        # copy the types of aggregations to perform
        all_modes = self.rcf.get('vpp.aggregation.modes').split(',')
        for mode in all_modes:
            key = 'vpp.%s'%(mode.strip())
            value = self.rcf.get(key, default='F')
            self.vpp_rc.add(key, value)

        self.vpp_rc.add('n_reg_rectangular', self.rcf.get('vpp.n_reg_rectangular', default='0'))
        self.vpp_rc.add('process_transcom_regions', self.rcf.get('vpp.process_transcom_regions', default='T'))

        # copy the aggregation region definitions
        msk_src = self.rcf.get('vpp.region.file')
        msk_dst = os.path.join(self.rcf.get('vpp.corr.dir'), os.path.basename(msk_src))
        if not os.path.isfile(msk_src):
            raise RuntimeError('Aggregation definition file %s does not exist'%msk_src)
        # if existing symlink is bad, delete it
        if os.path.islink(msk_dst) and not os.path.exists(os.readlink(msk_dst)):
            os.unlink(msk_dst)
        if not os.path.exists(msk_dst):
            os.symlink(msk_src, msk_dst)
        # Add the region file name to the VPP rc file
        self.vpp_rc.add('t3_region_file', msk_dst)

        # Add the list of correlation regions
        self.vpp_rc.add('correlation_regions', self.rcf.get('correlation_regions', default=''))

        # Add the list of rectangular grids
        n_grids = self.rcf.get('num.rectangular.grids', 'int')
        self.vpp_rc.add('num.rectangular.grids', '%i'%n_grids)
        for i in range(n_grids):
            key = 'grid_spec.%03i'%(i+1)
            value = self.rcf.get(key)
            self.vpp_rc.add(key, value)

        # Add keys needed to send completion email
        smtp_server = self.rcf.get('my.smtp.server', default='localhost')
        self.vpp_rc.add('my.smtp.server', smtp_server)
        sender = self.rcf.get('my.email.sender', default='%s@%s'%(os.environ['USER'], os.environ['HOSTNAME']))
        self.vpp_rc.add('my.email.sender', sender)
        for key in ['my.email', 'my.project']:
            self.vpp_rc.add(key, self.rcf.get(key))

        # We want to put some rc keys in the vpp_rc file which will help build VPP. These keys will be read by the run_vpp.py
        # script if invoked with the '--compile' option, and will be used to make the Makefile. In the Makefile,
        # FC = mpi.compiler.fc.openmp
        # FFLAGS_DEF = compiler.flags.default.fflags
        # FFLAGS_WP = compiler.flags.real8.fflags
        # FFLAGS_OPT = compiler.flags.optim-fast.fflags
        # FFLAGS_PAR = compiler.flags.openmp.fflags
        # FFLAGS_CHECK = compiler.flags.debug.fflags
        # INCS = compiler.lib.netcdf4.fflags
        # LIBS = compiler.lib.netcdf4.libs
        self.vpp_rc.add('FC', self.rcf.get('mpi.compiler.fc.openmp'))
        # Should we compile VPP in debug mode or production mode?
        vpp_build_debug = self.rcf.get('vpp.build.debug', 'bool', default=False)
        FFLAGS_DEF = self.rcf.get('compiler.flags.default.fflags')
        FFLAGS_WP  = self.rcf.get('compiler.flags.real8.fflags')
        FFLAGS_PAR = self.rcf.get('compiler.flags.openmp.fflags')

        FFLAGS_OPT = self.rcf.get('vpp.compiler.flags.fast')
        FFLAGS_CHECK = self.rcf.get('vpp.compiler.flags.debug')

        if vpp_build_debug:
            FFLAGS = ' '.join([FFLAGS_DEF, FFLAGS_WP, FFLAGS_CHECK, FFLAGS_PAR])
        else:
            FFLAGS = ' '.join([FFLAGS_DEF, FFLAGS_WP, FFLAGS_OPT, FFLAGS_PAR])

        self.vpp_rc.add('FFLAGS', FFLAGS)
        self.vpp_rc.add('INCS', self.rcf.get('compiler.lib.netcdf4.fflags'))
        # Library flags need to add netcdf4 and MPI libraries
        lib_flags = self.rcf.get('compiler.lib.netcdf4.libs') + ' ' + self.rcf.get('compiler.lib.mpi.libs')
        self.vpp_rc.add('LIBS', lib_flags)

        # run_vpp.py will also need to know the mpirun command
        self.vpp_rc.add('mpirun.command', self.rcf.get('vpp.mpirun.command'))

        # Set the VPP_SCRATCH folder
        self.vpp_rc.add('VPP_SCRATCH', self.rcf.get('vpp.scratch.dir'))
        # Set the input and output folders
        self.vpp_rc.add('run.dir', self.rcf.get('vpp.run.dir'))
        self.vpp_rc.add('var4d.data.dir', self.vpp_input_dir)
        self.vpp_rc.add('corr.data.dir', self.vpp_corr_dir)
        self.vpp_rc.add('output.dir', self.vpp_output_dir)
        # Set the optim file name
        self.vpp_rc.add('optim.state.filename', self.rcf.get('optimize.optimizedstate'))

        # Now get rid of the time lines and replace them with stuff specific to this inversion
        self.add_time_lines()
        if self.rcf.get('vpp.agg.zoom.reg', 'bool', default=False):
            # Also add the rectangular regions corresponding to the zoom regions
            self.add_rectangular_regions()
        # Now add the VAR4D info
        self.add_var4d_info()

        # Write the vpp rc file, in two steps, to make sure everything is resolved
        temp_name = ''.join(choice(string.ascii_letters) for x in range(8))
        self.vpp_rc.WriteFile(temp_name)
        self.vpp_rc = rc.RcFile(temp_name)
        self.vpp_rc.WriteFile(self.vpp_rc_file)
        os.remove(temp_name)
        print("Wrote %s"%self.vpp_rc_file)

    def copyVPPinputs(self, submit_job=False):
        # If we are calculating apos errors, we must calculate apri errors
        if self.rcf.get('vpp.APOSCOV', 'bool') and not self.rcf.get('vpp.APRICOV', 'bool'):
            raise RuntimeError('Prior errors must be calculated to calculate posterior errors')

        # Create a symlink within the input dir to point to the TM5 4DVAR run folder, and create the necessary directories
        if not os.path.isdir(self.vpp_input_dir):
            os.makedirs(self.vpp_input_dir)
            os.symlink(self.tm5Obj.output_dir, os.path.join(self.vpp_input_dir, '4dvar_run'))
        if not os.path.isdir(self.vpp_output_dir):
            os.makedirs(self.vpp_output_dir)
            os.symlink(self.tm5Obj.output_dir, os.path.join(self.vpp_output_dir, '4dvar_run'))
            # os.symlink(archive_dir_name, os.path.join(self.vpp_output_dir, 'archive'))
        if not os.path.isdir(self.vpp_corr_dir):
            os.makedirs(self.vpp_corr_dir)

        # the optimized state
        src_file = self.optim_output_file
        if not os.path.exists(src_file):
            raise OSError('File %s does not exist'%src_file)
        dst_file = os.path.join(self.vpp_input_dir, os.path.basename(src_file))
        if os.path.exists(dst_file) or os.path.islink(dst_file):
            os.remove(dst_file)
        os.symlink(src_file, dst_file)

        if self.rcf.get('vpp.APRICOV', 'bool'):
            src_file = os.path.join(self.outputdir, 'temporal_correlation.nc4')
            if not os.path.exists(src_file):
                raise OSError('File %s does not exist'%src_file)
            dst_file = os.path.join(self.vpp_input_dir, 'temporal_correlation.nc4')
            if os.path.exists(dst_file) or os.path.islink(dst_file):
                os.remove(dst_file)
            os.symlink(src_file, dst_file)

        # The zoomed file
        src_file = os.path.join(self.rcf.get('my.run.dir'), 'Zoomed.nc4')
        if not os.path.exists(src_file):
            raise OSError('File %s does not exist'%src_file)
        dst_file = os.path.join(self.vpp_input_dir, 'Zoomed.nc4')
        if os.path.exists(dst_file) or os.path.islink(dst_file):
            os.remove(dst_file)
        os.symlink(src_file, dst_file)

        # Now make modifications to the vpp rc file
        self.makeVPP_rcFile()

        # soft-link the correlation matrices
        corr_pattern = os.path.join(self.rcf.get('correlation.inputdir'), 'Bh:*.nc')
        file_list = glob(corr_pattern)
        for file_name in file_list:
            link_name = os.path.join(self.vpp_corr_dir, os.path.basename(file_name))
            if os.path.exists(link_name) and not os.path.islink(link_name):
                os.remove(link_name)
            if not os.path.exists(link_name):
                os.symlink(file_name, link_name)

        # write the job file
        self.makeVPPJobFile(submit_job)

    def makeVPPJobFile(self, submit_job):
        # Using a job file template was old school, here we make everything!
        job_lines = ['#!/bin/bash --login\n']
        # In PBS/qsub, each option has to be preceded by '#PBS'. In SLURM/sbatch, each option has to be
        # preceded by '#SBATCH'. We read this string. We also need to read the command to submit a job.
        queue_cmd = self.rcf.get('queue') # will be 'qsub' for theia, 'sbatch' for cartesius, etc.
        job_modifier = self.rcf.get('queue.%s.job_modifier'%queue_cmd) # will be '#PBS' for theia, '#SBATCH' for catresius, etc.

        # What are the PBS options to be passed? First read the common options, then the VPP-specific options
        job_options = [s.strip() for s in self.rcf.get('queue.%s.options.default'%queue_cmd).split()]
        vpp_options = [s.strip() for s in self.rcf.get('queue.%s.options.vpp'%queue_cmd, default='').split()]
        if len(vpp_options) == 0:
            print('WARNING :: No VPP-specific queue options specified, are you absolutely certain this is what you want?')
        for option in vpp_options:
            if option.startswith('-'): # options that may not apply to VPP, so need to be taken out
                rem_option = option.strip('-')
                job_options.remove(rem_option)
            else:
                if option not in job_options:
                    job_options.append(option)

        # add the output and error files
        out_file = os.path.join(self.vpp_output_dir, 'vpp.out')
        self.rcf.replace_add('queue.%s.option.o.vpp'%queue_cmd, out_file)
        err_file = os.path.join(self.vpp_output_dir, 'vpp.err')
        self.rcf.replace_add('queue.%s.option.e.vpp'%queue_cmd, err_file)

        job_dict = {}
        for option in job_options:
            if 'queue.%s.option.%s.vpp'%(queue_cmd, option) in self.rcf:
                key = 'queue.%s.option.%s.vpp'%(queue_cmd, option)
            elif 'queue.%s.option.%s'%(queue_cmd, option) in self.rcf:
                key = 'queue.%s.option.%s'%(queue_cmd, option)
            else:
                raise KeyError("Do not know what to do for %s option -%s for VPP"%(queue_cmd, option))
            value = self.rcf.get(key)
            job_dict[option] = value

        for option, value in job_dict.items():
            # need to distinguish between a long option and a short option
            if len(option) == 1:
                new_line = '%s -%s %s\n'%(job_modifier, option, value)
            else:
                new_line = '%s --%s %s\n'%(job_modifier, option, value)
            job_lines.append(new_line)

        # some options are not key/value pairs, e.g., '--exclusive'
        submit_options_default = set([s.strip() for s in self.rcf.get('queue.%s.submit.options'%queue_cmd, default='').split()])
        submit_options_vpp = set([s.strip() for s in self.rcf.get('queue.%s.submit.options.vpp'%queue_cmd, default='').split()])
        submit_options = submit_options_default.union(submit_options_vpp)
        for option in submit_options:
            job_lines.append('%s %s\n'%(job_modifier, option))

        job_lines.append('\n')
        # # VPP stores lots of temporary files, so increase the limit on the number of open files
        # job_lines.append('ulimit -n `ulimit -Hn`\n') # Should be in the VPP prolog file (below) if needed

        # additional modifications to the environment
        vpp_prolog = self.rcf.get('vpp.jobfile.prologue', default='').split(',')
        for element in vpp_prolog:
            job_lines.append('%s\n'%element)

        # Insert any additional machine-specific text
        machine_name = self.rcf.get('my.machine')
        header_key = 'queue.%s.%s.job.header.file'%(queue_cmd, machine_name)
        if header_key in self.rcf:
            file_name = self.rcf.get(header_key)
            job_lines.append('# header inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    job_lines.append(line)
            job_lines.append('\n')

        # On some machines there are no job options to export environment variables. So export OMP_NUM_THREADS here. If it is
        # also specified as (say) '-v OMP_NUM_THREADS=N' for PBS, no harm done.
        omp_threads = self.rcf.get('vpp.nthread', 'int')
        new_line = 'export OMP_NUM_THREADS=%i'%omp_threads
        job_lines.append('%s\n\n'%new_line)

        # now add the lines for changing the directory and executing run_vpp
        new_line = 'cd %s\n'%self.vpp_home_dir
        job_lines.append(new_line)
        new_line = './run-vpp.py run %s\n'%self.vpp_rc_file
        job_lines.append(new_line)
        # write out the job file
        job_file = os.path.join(self.vpp_input_dir, 'vpp.jb')
        with open(job_file, 'w') as fid:
            fid.writelines(job_lines)

        # Submit the job
        if submit_job:
            p = subprocess.Popen([queue_cmd, job_file], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_string, err_string = p.communicate()
            if p.returncode == 0:
                print("VPP job submitted")
                print(bytes.decode(out_string).strip())
            else:
                print("Unable to submit %s"%job_file)
                print("Error message: %s"%bytes.decode(err_string))
        else:
            print("Submit job using")
            print("%s %s"%(queue_cmd, job_file))

    def extendedFilesToArchive(self, mode):
        # Return a list of files to archive, different for different inversions. Mode is 'i' for input files,
        # 'o' for output files. This method should return an empty list. The species-specific postprocessing
        # classes should overload this method and return files they want to archive.
        return []

    def basicFilesToArchive(self, mode):
        # Return a list of files to archive, common to all inversions. Mode is 'i' for input files,
        # 'o' for output files. In fact, we will return a list of tuples, each tuple being
        # (source, destination), because we want to put files into folders such as 'satellite', 'point', etc.
        file_list = []

        if mode == 'i':
            target_dir = os.path.join(self.archive_folder, 'inputs')

            # The observations, points first
            point_dir = os.path.join(target_dir, 'point')
            dir_name = self.rcf.get('output.point.input.dir')
            split_period = self.rcf.get('output.point.split.period', default='a')
            if split_period == 'a':
                file_names = glob(os.path.join(dir_name, 'point_input.nc4'))
            elif split_period == 'y':
                file_names = glob(os.path.join(dir_name, 'point_input_????.nc4'))
            elif split_period == 'm':
                file_names = glob(os.path.join(dir_name, 'point_input_??????.nc4'))
            elif split_period == 'd':
                file_names = glob(os.path.join(dir_name, 'point_input_????????.nc4'))
            file_list.extend([(f, point_dir) for f in file_names])

            # Now there are tracer-specific dictionaries of sites
            for tracer in self.species:
                file_list.append((os.path.join(dir_name, '%s_site_codes.dict'%tracer), point_dir))
                file_list.append((os.path.join(dir_name, '%s_site_codes.txt'%tracer), point_dir))

            # Now satellites
            sat_dir = os.path.join(target_dir, 'satellite')
            dir_name = self.rcf.get('output.satellite.output.directory')
            split_period = self.rcf.get('output.satellite.split.period', default='m')
            if split_period == 'm':
                file_names = glob(os.path.join(dir_name, 'inputfile_??????.nc4'))
            elif split_period == 'd':
                file_names = glob(os.path.join(dir_name, 'inputfile_????????.nc4'))
            file_list.extend([(f, sat_dir) for f in file_names])

            # Bias correction parameters, if required
            if self.rcf.get('optimize.parameter', 'bool'):
                file_name = os.path.join(dir_name, 'parameter_apri.nc')
                file_list.append((file_name, sat_dir))

            # The VPP rc file
            file_list.append((self.vpp_rc_file, target_dir))
            # The emissions
            fname = os.path.join(self.outputdir, 'emission_apri.nc4')
            file_list.append((fname, target_dir))
            fname = os.path.join(self.outputdir, 'emission_apos.nc4')
            file_list.append((fname, target_dir))
            # The temporal correlation matrix
            fname = os.path.join(self.outputdir, 'temporal_correlation.nc4')
            file_list.append((fname, target_dir))

        elif mode == 'o':
            target_dir = os.path.join(self.archive_folder, 'outputs')
            # The optimized emission
            file_list.append((self.optim_output_file, target_dir))
            # The observations
            fname = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
            file_list.append((fname, target_dir))
            fname = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
            file_list.append((fname, target_dir))

            # representation errors
            fname = os.path.join(self.outputdir, 'representation_errors.nc4')
            file_list.append((fname, target_dir))

            # The optimization trajectory
            optim_class = self.rcf.get('my.optimizer.class')
            if optim_class == 'conGrad':
                fname = os.path.join(self.outputdir, 'congrad_debug.out')
            elif optim_class == 'm1qn3':
                fname = os.path.join(self.outputdir, 'm1qn3_debug.out')
            file_list.append((fname, target_dir))

            fname = os.path.join(self.outputdir, self.rcf.get('optimize.communication.file')) # state_trajectory
            file_list.append((fname, target_dir))

            flist_rc = self.rcf.get('archive.other.output.files', default='').split()
            for fname_rc in flist_rc:
                fname = os.path.join(self.outputdir, fname_rc)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))

            for bname in ['tm5var4d.log', 'forward_001.rc', 'backward_001.rc']:
                fname = os.path.join(self.outputdir, bname)
                file_list.append((fname, target_dir))

            # The station time series
            stat_dir = os.path.join(target_dir, 'stations')
            file_names = glob(os.path.join(self.outputdir, 'stations', 'stations_ap*.nc4'))
            file_list.extend([(f, stat_dir) for f in file_names])
            fname = os.path.join(self.outputdir, 'stations', 'stations_comp.nc4')
            file_list.append((fname, stat_dir))

            # Bias correction parameters, if required
            if self.rcf.get('optimize.parameter', 'bool'):
                file_name = os.path.join(self.outputdir, 'parameter_current.nc')
                file_list.append((file_name, target_dir))
                file_name = os.path.join(self.outputdir, 'adj_parameter_current.nc')
                file_list.append((file_name, target_dir))

            # The VPP output files
            if self.rcf.get('vpp.APOS', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_APOS.nc')
                file_list.append((fname, target_dir))
            if self.rcf.get('vpp.APRI', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_APRI.nc')
                file_list.append((fname, target_dir))
            if self.rcf.get('vpp.APOSCOV', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_COV_APOS.nc')
                file_list.append((fname, target_dir))
            if self.rcf.get('vpp.APRICOV', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_COV_APRI.nc')
                file_list.append((fname, target_dir))
            if self.rcf.get('vpp.grid', 'bool', default=True):
                fname = os.path.join(self.vpp_output_dir, 'VPP_GRID.nc')
                file_list.append((fname, target_dir))

        return file_list

    def archiveFileList(self, **kwargs):
        file_tuples = []

        file_tuples.extend(self.basicFilesToArchive('i'))
        file_tuples.extend(self.basicFilesToArchive('o'))
        file_tuples.extend(self.extendedFilesToArchive('i'))
        file_tuples.extend(self.extendedFilesToArchive('o'))

        if 'ignore_pattern' in kwargs:
            trimmed_ftuples = []
            for fname, fdest in file_tuples:
                ignore = False
                for patt in kwargs['ignore_pattern']:
                    ignore = ignore or fnmatch.fnmatch(os.path.basename(fname), patt)
                if not ignore:
                    trimmed_ftuples.append((fname, fdest))
            file_tuples = trimmed_ftuples

        if 'accept_pattern' in kwargs:
            trimmed_ftuples = []
            for fname, fdest in file_tuples:
                accept = False
                for patt in kwargs['accept_pattern']:
                    accept = accept or fnmatch.fnmatch(os.path.basename(fname), patt)
                if accept:
                    trimmed_ftuples.append((fname, fdest))
            file_tuples = trimmed_ftuples

        return file_tuples

    def makeArchive(self, del_src=False, **kwargs):
        file_tuples = self.archiveFileList(**kwargs)

        if del_src:
            copyOp = shutil.move
        else:
            copyOp = shutil.copy

        missing_files = []

        for src, dst in tqdm(file_tuples, desc='Archiving files'):
            if os.path.isfile(src):
                if not os.path.isdir(dst):
                    os.makedirs(dst)
                copyOp(src, dst)
            else:
                missing_files.append(src)

        if len(missing_files) > 0:
            sys.stderr.write('The following source files do not exist\n')
            for src in missing_files:
                sys.stderr.write('    %s\n'%src)
            sys.stderr.flush()

        self.rcf.WriteFile(os.path.join(self.archive_folder, 'inputs', 'tm5.rc'))

    def combineData(self, obsObject, datafile_list):
        # only needs to work for in-situ data
        station_ID_list = set()
        for dataFile in datafile_list:
            station_ID = os.path.basename(dataFile).split('_')[1].upper()
            station_ID_list.add(station_ID)
        for station_ID in station_ID_list:
            obsObject.eventData[station_ID] = {'mix': [], 'mix_err': [], 'idate': []}
        for dataFile in datafile_list:
            station_ID = os.path.basename(dataFile).split('_')[1].upper()
            obsObject.eventData[station_ID]['mix'].extend(obsObject.eventData[dataFile]['mix'])
            obsObject.eventData[station_ID]['mix_err'].extend(obsObject.eventData[dataFile]['mix_err'])
            obsObject.eventData[station_ID]['idate'].extend(obsObject.eventData[dataFile]['idate'])
            del obsObject.eventData[dataFile]

    def copyComparativeData(self, apri_gid, apos_gid, comp_gid, in_dict, stat_key):
        # in_dict will have the keys 'mix', 'mix_err' and 'idate', at least
        if len(in_dict['mix']) == 0: return
        apri_stat_gid = apri_gid.groups[stat_key]
        apos_stat_gid = apos_gid.groups[stat_key]
        comp_stat_gid = comp_gid.createGroup(stat_key)
        # copy all attributes
        for attr_name in apri_stat_gid.ncattrs():
            setattr(comp_stat_gid, attr_name, getattr(apri_stat_gid, attr_name))
        # copy the modeled concentrations
        ip_var = apri_stat_gid.variables['mixing_ratio']
        var = comp_stat_gid.createVariable('apri_mix', ip_var.dtype, ip_var.dimensions)
        var[:] = ip_var[:]
        ip_var = apri_stat_gid.variables['mixing_ratio_err']
        var = comp_stat_gid.createVariable('apri_mix_err', ip_var.dtype, ip_var.dimensions)
        var[:] = ip_var[:]
        ip_var = apos_stat_gid.variables['mixing_ratio']
        var = comp_stat_gid.createVariable('apos_mix', ip_var.dtype, ip_var.dimensions)
        var[:] = ip_var[:]
        ip_var = apos_stat_gid.variables['mixing_ratio_err']
        var = comp_stat_gid.createVariable('apos_mix_err', ip_var.dtype, ip_var.dimensions)
        var[:] = ip_var[:]
        # now write the observed concentrations
        dates = np.array([datetime(*t) for t in in_dict['idate']])
        sort_order = np.argsort(dates)
        comp_stat_gid.createDimension('observations', len(dates))
        dates = np.array(in_dict['idate'], np.int32)[sort_order]
        var = comp_stat_gid.createVariable('date_midpoints', dates.dtype, ('observations', 'date_components'))
        var[:] = dates
        data = np.array(in_dict['mix'], np.float64)[sort_order]
        var = comp_stat_gid.createVariable('obs_mix', data.dtype, ('observations',))
        var[:] = data
        data = np.array(in_dict['mix_err'], np.float64)[sort_order]
        var = comp_stat_gid.createVariable('obs_mix_err', data.dtype, ('observations',))
        var[:] = data
        del dates, data

    def add_time_lines(self):
        # Construct a set of lines such as "agg_time_02 : 2009-09-01 2009-12-01"
        for tracer in self.species:
            # How many time sections are there?
            n_time_secs = self.rcf.get('%s.vpp.time.sections'%tracer, 'int')
            list_index = 0
            for i_time in range(1,n_time_secs+1):
                dt = self.rcf.get('%s.vpp.spinup.time.%02i'%(tracer,i_time)).split(',')
                d = {}
                for sl in dt:
                    time_unit = sl.split(' ')[1]
                    time_num = int(sl.split(' ')[0])
                    d[time_unit] = time_num
                start_buffer = relativedelta(**d)
                dt = self.rcf.get('%s.vpp.spindown.time.%02i'%(tracer,i_time)).split(',')
                d = {}
                for sl in dt:
                    time_unit = sl.split(' ')[1]
                    time_num = int(sl.split(' ')[0])
                    d[time_unit] = time_num
                end_buffer = relativedelta(**d)
                dt = self.rcf.get('%s.vpp.granularity.%02i'%(tracer,i_time)).split(',')
                d = {}
                for sl in dt:
                    time_unit = sl.split(' ')[1]
                    time_num = int(sl.split(' ')[0])
                    d[time_unit] = time_num
                time_granule = relativedelta(**d)
                end_time = self.tm5Obj.EndTime - end_buffer
                cur_date = self.tm5Obj.StartTime + start_buffer
                while cur_date < end_time:
                    next_date = cur_date + time_granule
                    key_name = '%s.agg_time_%03i'%(tracer,list_index+1)
                    key_value = cur_date.strftime("%Y-%m-%d") + ' ' + next_date.strftime("%Y-%m-%d")
                    self.vpp_rc.add(key_name, key_value)
                    list_index += 1
                    cur_date = next_date
            self.vpp_rc.add('%s.n_agg_times'%tracer, list_index)

            # Do we evaluate within-tracer correlations?
            if self.vpp_rc.get('vpp.COV', 'bool'):
                # We will typically not want to evaluate cross-tracer correlations across many time steps, because
                # those evaluations are costly. So in the rc file (self.rcf), we will explicitly define the periods
                # over which we want to evaluate within-tracer correlations.
                key_name = '%s.n_corr_times'%tracer
                n_corr_times = self.rcf.get(key_name, 'int', default=0)
                self.vpp_rc.add(key_name, n_corr_times)
                for i_corr in range(1, n_corr_times+1):
                    key_name = '%s.corr_time_%02i'%(tracer,i_corr)
                    self.vpp_rc.add(key_name, self.rcf.get(key_name))

        # Do we evaluate cross-tracer areas?
        if self.vpp_rc.get('vpp.crosstracer', 'bool'):
            n_time_secs = self.rcf.get('vpp.crosstrac.time.sections', 'int')
            list_index = 0
            for i_time in range(1, n_time_secs+1):
                dt = self.rcf.get('vpp.crosstrac.spinup.time.%02i'%(i_time)).split(',')
                d = {}
                for sl in dt:
                    time_unit = sl.split(' ')[1]
                    time_num = int(sl.split(' ')[0])
                    d[time_unit] = time_num
                start_buffer = relativedelta(**d)
                dt = self.rcf.get('vpp.crosstrac.spindown.time.%02i'%(i_time)).split(',')
                d = {}
                for sl in dt:
                    time_unit = sl.split(' ')[1]
                    time_num = int(sl.split(' ')[0])
                    d[time_unit] = time_num
                end_buffer = relativedelta(**d)
                dt = self.rcf.get('vpp.crosstrac.granularity.%02i'%(i_time)).split(',')
                d = {}
                for sl in dt:
                    time_unit = sl.split(' ')[1]
                    time_num = int(sl.split(' ')[0])
                    d[time_unit] = time_num
                time_granule = relativedelta(**d)
                end_time = self.tm5Obj.EndTime - end_buffer
                cur_date = self.tm5Obj.StartTime + start_buffer
                while cur_date < end_time:
                    next_date = cur_date + time_granule
                    key_name = 'crosstracer.agg_time_%02i'%(list_index+1)
                    key_value = cur_date.strftime("%Y-%m-%d") + ' ' + next_date.strftime("%Y-%m-%d")
                    self.vpp_rc.add(key_name, key_value)
                    list_index += 1
                    cur_date = next_date
            self.vpp_rc.add('crosstracer.n_agg_times', list_index)

    def add_rectangular_regions(self):
        # Construct a set of lines such as "reg_rectangular.01  : Globe    ; -90.0  ;  -180.0  ;  90.0  ;  180.0"
        rect_num = 0
        for region_name, region_data in self.zoom_dict.items():
            atoms = [region_name, "%8.1f"%region_data['ybeg'], "%8.1f"%region_data['xbeg'], "%8.1f"%region_data['yend'], "%8.1f"%region_data['xend']]
            key_value = ' ;'.join(atoms)
            key_name = 'reg_rectangular.%03i'%(rect_num+1)
            self.vpp_rc.add(key_name, key_value)
            rect_num += 1
        self.vpp_rc.replace('n_reg_rectangular', rect_num)

    def add_var4d_info(self):
        # add the tracer names
        self.vpp_rc.add('num.tracers', len(self.species))
        for itr, tracer in enumerate(self.species):
            self.vpp_rc.add('tracer.name.%1i'%(itr+1), tracer)
        for reg_num, region in enumerate(self.region_names):
            self.vpp_rc.add('region.name.%1i'%(reg_num+1), region) # add, for example, "region.name.1 : glb600x400"
            for tracer in self.species:
                n_cat = self.rcf.get("emission.%s.%s.categories"%(tracer,region), 'int')
                self.vpp_rc.add("emission.%s.%s.categories"%(tracer,region), n_cat)
                for i_cat in range(1, n_cat+1):
                    key_name = "emission.%s.%s.category%1i"%(tracer,region,i_cat)
                    key_value = self.rcf.get(key_name)
                    self.vpp_rc.add(key_name, key_value)

    def splitOptimFile(self, emis_instance):
        """
        For some strange reason, one of my emission_apos.nc4 files is corrupt, so I need
        to re-create it from the optimized state file. Let's write a general routine to
        split the optimized state file into emission_apri and emission_apos files. We also
        need to pass an instance of the Emissions class to figure out which categories need
        optimizing. Strictly speaking, we don't need this, but all normally created
        emission_apri/apos files have this attribute.
        """
        apri_file = os.path.join(self.outputdir, 'emission_apri.nc4')
        apos_file = os.path.join(self.outputdir, 'emission_apos.nc4')
        for file_name in [apri_file, apos_file]:
            if os.path.exists(file_name):
                os.remove(file_name)
        emis_var_names = ['prior_emission', 'poste_emission']
        for file_name, var_name in zip([apri_file, apos_file], emis_var_names):
            with my_Dataset(self.optim_output_file, 'r') as ifid, my_Dataset(file_name, 'w') as ofid:
                ofid.createDimension('itime', 6)
                for reg_name, reg_data in ifid.groups.items(): # the zoom regions
                    rgid = ofid.createGroup(reg_name)
                    rgid.createDimension('latitude', len(reg_data.dimensions['latitude']))
                    rgid.createDimension('longitude', len(reg_data.dimensions['longitude']))
                    for cat_name, cat_data in reg_data.groups.items(): # the different emission categories
                        cgid = rgid.createGroup(cat_name)
                        cgid.createDimension('nt', len(cat_data.dimensions['nt']))
                        # the time variables
                        var = cgid.createVariable('time_start', np.int16, ('nt','itime'))
                        var[:] = cat_data.variables['time_start'][:]
                        var = cgid.createVariable('time_end', np.int16, ('nt','itime'))
                        var[:] = cat_data.variables['time_end'][:]
                        # the emission variable
                        var = cgid.createVariable('emission', np.float64, ('nt','latitude','longitude'))
                        var[:] = cat_data.variables[var_name][:]
                        cgid.time_resolution = cat_data.time_resolution
                        cgid.optimize = emis_instance.Emission[reg_name][cat_name]['optimize'] # Just for this line, we need to pass emis_instance
