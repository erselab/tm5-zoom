#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import rc, os, shutil, string, pickle
from glob import glob
from random import choice
from numpy import *
from netCDF4 import Dataset
from datetime import datetime, timedelta
from collections import defaultdict
from dateutil.relativedelta import relativedelta

from Postprocess_base import Postprocess as Postprocess_base

class CO_summary_routines(Postprocess_base):

    def __init__(self, *args, **kwargs):
        super(CO_summary_routines, self).__init__(*args, **kwargs)

    def Aircraft_profile_summary(self, stage, tracer):
        # First, get a list of all profiling sites
        site_id_file = os.path.join(self.rcf.get('output.point.input.dir'), '%s_site_codes.dict'%tracer)
        with open(site_id_file, 'r') as fid:
            site_dict = pickle.load(fid)
        aircraft_sites = [k for k,v in site_dict.items() if v['type'].upper() == 'AR']

        out_file = os.path.join(self.outputdir, '%s_aircraft_profiles_%s.nc'%(tracer, stage))
        if os.path.exists(out_file):
            os.remove(out_file)

        if stage == 'apri':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        elif stage == 'apos':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        else:
            raise KeyError('Invalid stage %s specified\n'%stage)

        with Dataset(obs_summary_file, 'r') as ifid, Dataset(out_file, 'w') as ofid:
            igid = ifid.groups['point'].groups[tracer]
            ofid.createDimension('date_components', 6)

            for site_id in aircraft_sites:
                site_code = site_dict[site_id]['code'].upper()
                site_idx = igid.variables['station_id'][:] == site_id

                if site_idx.sum() == 0:
                    continue

                site_info = {}
                for var_name, var_value in igid.variables.items():
                    site_info[var_name] = var_value[:][site_idx]

                ogid = ofid.createGroup(site_code)

                # Classify according to local date, and store in one group per day
                comp_dict = {'zlib': True, 'complevel': 6, 'shuffle': True}
                utc_times = [datetime(*d) for d in site_info['times']]
                local_dates = self.Classify_by_local_date(utc_times, site_info['longitude'])

                for d in sorted(local_dates.keys()):
                    gid = ogid.createGroup(d.strftime('local-date-%Y-%m-%d'))
                    idx = local_dates[d]
                    gid.createDimension('n_obs', len(idx))

                    for var_name, var_value in site_info.items():
                        if var_name in ['times']:
                            v = gid.createVariable(var_name, var_value.dtype, ('n_obs', 'date_components'), **comp_dict)
                        else:
                            v = gid.createVariable(var_name, var_value.dtype, ('n_obs',), **comp_dict)
                        v[:] = var_value[idx]

class Postprocess_CCGG_CO(CO_summary_routines):
    """
    A class to postprocess observations and model simulations for CO inversions.
    """
    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        # gatti_data = self.rcf.get('CO.add.gatti.data', 'bool', default=False)
        # ccg_aircraft = self.rcf.get('CO.add.ccg_aircraft', 'bool', default=False)
        # carve_aircraft = self.rcf.get('CO.add.CARVE.aircraft', 'bool', default=False)
        # insitu_aircraft = self.rcf.get('CO.add.ccgg.insitu.aircraft', 'bool', default=False)

        # Fake all outputs to be true
        self.switchOutputs('on')

        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            if self.rcf.get('output.point', 'bool'):
                for tracer in self.species:
                    self.Aircraft_profile_summary('apri', tracer)
        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            if self.rcf.get('output.point', 'bool'):
                for tracer in self.species:
                    self.Aircraft_profile_summary('apos', tracer)
                self.stationMismatches()

        # Set outputs to their proper values
        self.switchOutputs('off')

    def CARVEAircraftMDM(self, stage):
        carve_id = self.rcf.get('CO.CARVE.aircraft.site_id', 'int')

        out_file = os.path.join(self.outputdir, 'CARVE_aircraft_%s.nc4'%stage)
        if os.path.exists(out_file):
            os.remove(out_file)

        if stage == 'apri':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        elif stage == 'apos':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        else:
            raise KeyError('Invalid stage %s specified\n'%stage)

        ifid = Dataset(obs_summary_file, 'r')
        igid = ifid.groups['point']
        ofid = Dataset(out_file, 'w')
        ofid.createDimension('idate', 6)

        for tracer in self.species:

            idx = where(igid.groups[tracer].variables['station_id'][:] == carve_id)[0]
            n_obs = len(idx)

            if n_obs > 0:
                dates       = igid.groups[tracer].variables['times'][:][idx]
                lat         = igid.groups[tracer].variables['latitude'][:][idx]
                lon         = igid.groups[tracer].variables['longitude'][:][idx]
                alt         = igid.groups[tracer].variables['altitude'][:][idx]
                obs_mix     = igid.groups[tracer].variables['measurement'][:][idx]
                mod_mix     = igid.groups[tracer].variables['model'][:][idx]

                # now write to the output file
                tgid = ofid.createGroup(tracer)
                tgid.createDimension('n_obs', n_obs)
                var = tgid.createVariable('dates', dates.dtype, ('n_obs', 'idate'))
                var[:] = dates
                var = tgid.createVariable('lat', lat.dtype, ('n_obs',))
                var[:] = lat
                var = tgid.createVariable('lon', lon.dtype, ('n_obs',))
                var[:] = lon
                var = tgid.createVariable('alt', alt.dtype, ('n_obs',))
                var[:] = alt
                var = tgid.createVariable('obs_mix', obs_mix.dtype, ('n_obs',))
                var[:] = obs_mix
                var = tgid.createVariable('mod_mix', mod_mix.dtype, ('n_obs',))
                var[:] = mod_mix

        ofid.close()
        ifid.close()

    def InsituAircraftMDM(self, stage):
        """
        If we've added insitu CO aircraft data like ACG, create profiles for those
        """
        point_split_period = self.rcf.get('output.point.split.period', default='a')
        if point_split_period == 'a':
            point_patt = 'point_input.nc4'
        elif point_split_period == 'm':
            point_patt = 'point_input_??????.nc4'
        elif point_split_period == 'd':
            point_patt = 'point_input_????????.nc4'
        point_list = glob(os.path.join(self.rcf.get('output.point.input.dir'), point_patt))

        if len(point_list) == 0:
            return

        ref_file = point_list[0]
        site_id_dict = dict.fromkeys(self.species)

        with Dataset(ref_file, 'r') as fid:
            for tracer in self.species:
                site_id_dict[tracer] = {}
                attr_string = fid.groups[tracer].variables['station_id'].Aircraft_insitu_site_indices
                atoms = attr_string.split(', ')

                for atom in atoms:
                    nucleons = atom.split('=>') # ['-450', 'ACG insitu']
                    site_id_dict[tracer][nucleons[1].split()[0]] = int(nucleons[0])

        out_file = os.path.join(self.outputdir, 'insitu_aircrafts_%s.nc4'%stage)
        if os.path.exists(out_file):
            os.remove(out_file)

        if stage == 'apri':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        elif stage == 'apos':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        else:
            raise KeyError('Invalid stage %s specified\n'%stage)

        ifid = Dataset(obs_summary_file, 'r')
        igid = ifid.groups['point']
        ofid = Dataset(out_file, 'w')
        ofid.createDimension('idate', 6)

        for tracer in self.species:
            ogid = ofid.createGroup(tracer)
            for site_code, site_id in site_id_dict[tracer].items():
                idx = where(igid.groups[tracer].variables['station_id'][:] == site_id)[0]
                n_obs = len(idx)

                if n_obs > 0:
                    dates       = igid.groups[tracer].variables['times'][:][idx]
                    lat         = igid.groups[tracer].variables['latitude'][:][idx]
                    lon         = igid.groups[tracer].variables['longitude'][:][idx]
                    alt         = igid.groups[tracer].variables['altitude'][:][idx]
                    obs_mix     = igid.groups[tracer].variables['measurement'][:][idx]
                    mod_mix     = igid.groups[tracer].variables['model'][:][idx]

                    # now write to the output file
                    tgid = ogid.createGroup(site_code)
                    tgid.createDimension('n_obs', n_obs)
                    var = tgid.createVariable('dates', dates.dtype, ('n_obs', 'idate'))
                    var[:] = dates
                    var = tgid.createVariable('lat', lat.dtype, ('n_obs',))
                    var[:] = lat
                    var = tgid.createVariable('lon', lon.dtype, ('n_obs',))
                    var[:] = lon
                    var = tgid.createVariable('alt', alt.dtype, ('n_obs',))
                    var[:] = alt
                    var = tgid.createVariable('obs_mix', obs_mix.dtype, ('n_obs',))
                    var[:] = obs_mix
                    var = tgid.createVariable('mod_mix', mod_mix.dtype, ('n_obs',))
                    var[:] = mod_mix

        ofid.close()
        ifid.close()

    # def NOAAAircraftMDM(self, stage):
        # """
        # If we have added NOAA aircraft data, we need to create prior and posterior profiles per day
        # """
        # # First, get a mapping from aircraft site to site id
        # point_split_period = self.rcf.get('output.point.split.period', default='a')
        # if point_split_period == 'a':
            # point_patt = 'point_input.nc4'
        # elif point_split_period == 'm':
            # point_patt = 'point_input_??????.nc4'
        # elif point_split_period == 'd':
            # point_patt = 'point_input_????????.nc4'
        # point_list = glob(os.path.join(self.rcf.get('output.point.input.dir'), point_patt))

        # if len(point_list) == 0:
            # return

        # ref_file = point_list[0]
        # site_id_dict = dict.fromkeys(self.species)

        # with Dataset(ref_file, 'r') as fid:
            # for tracer in self.species:
                # site_id_dict[tracer] = {}
                # attr_string = fid.groups[tracer].variables['station_id'].CCGG_aircraft_indices
                # atoms = attr_string.split(', ')

                # for atom in atoms:
                    # nucleons = atom.split('=>')
                    # site_id_dict[tracer][nucleons[1].strip()] = int(nucleons[0])

        # out_file = os.path.join(self.outputdir, 'noaa_aircrafts_%s.nc4'%stage)
        # if os.path.exists(out_file):
            # os.remove(out_file)

        # if stage == 'apri':
            # obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        # elif stage == 'apos':
            # obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        # else:
            # raise KeyError('Invalid stage %s specified\n'%stage)

        # ifid = Dataset(obs_summary_file, 'r')
        # igid = ifid.groups['point']
        # ofid = Dataset(out_file, 'w')
        # ofid.createDimension('idate', 6)

        # for tracer in self.species:
            # ogid = ofid.createGroup(tracer)
            # for site_code, site_id in site_id_dict[tracer].items():
                # idx = where(igid.groups[tracer].variables['station_id'][:] == site_id)[0]
                # n_obs = len(idx)

                # if n_obs > 0:
                    # dates       = igid.groups[tracer].variables['times'][:][idx]
                    # lat         = igid.groups[tracer].variables['latitude'][:][idx]
                    # lon         = igid.groups[tracer].variables['longitude'][:][idx]
                    # alt         = igid.groups[tracer].variables['altitude'][:][idx]
                    # obs_mix     = igid.groups[tracer].variables['measurement'][:][idx]
                    # mod_mix     = igid.groups[tracer].variables['model'][:][idx]

                    # # now write to the output file
                    # tgid = ogid.createGroup(site_code)
                    # tgid.createDimension('n_obs', n_obs)
                    # var = tgid.createVariable('dates', dates.dtype, ('n_obs', 'idate'))
                    # var[:] = dates
                    # var = tgid.createVariable('lat', lat.dtype, ('n_obs',))
                    # var[:] = lat
                    # var = tgid.createVariable('lon', lon.dtype, ('n_obs',))
                    # var[:] = lon
                    # var = tgid.createVariable('alt', alt.dtype, ('n_obs',))
                    # var[:] = alt
                    # var = tgid.createVariable('obs_mix', obs_mix.dtype, ('n_obs',))
                    # var[:] = obs_mix
                    # var = tgid.createVariable('mod_mix', mod_mix.dtype, ('n_obs',))
                    # var[:] = mod_mix

        # ofid.close()
        # ifid.close()

    # def GattiMDM(self, stage):
        # """
        # If we had added Gatti's CO2 data, create a gatti_point_{stage}.nc4 file containing the modeled
        # and measured values.
        # """
        # # First, create a mapping between site ID and site name
        # site_file = self.rcf.get('gatti.co.site_names')
        # site_rc = rc.RcFile(site_file)
        # site_list = self.rcf.get('gatti.co.profile.sites').split()
        # site_offset = self.rcf.get('gatti.co.site_id.offset', 'int')
        # site_id_dict = {}
        # for i_site, site_code in enumerate(site_list):
            # site_id_dict[site_code] = site_offset - i_site

        # out_file = os.path.join(self.outputdir, 'gatti_points_%s.nc4'%stage)
        # if os.path.exists(out_file):
            # os.remove(out_file)

        # if stage == 'apri':
            # obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        # elif stage == 'apos':
            # obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        # else:
            # raise KeyError('Invalid stage %s specified\n'%stage)

        # ifid = Dataset(obs_summary_file, 'r')
        # igid = ifid.groups['point']
        # ofid = Dataset(out_file, 'w')
        # ofid.createDimension('idate', 6)

        # for site_code in site_list:
            # site_id = site_id_dict[site_code]
            # site_gid = ofid.createGroup(site_code)
            # site_gid.long_name = site_rc.get(site_code)
            # for tracer in self.species:
                # # which observations correspond to this site?
                # idx = where(igid.groups[tracer].variables['station_id'][:] == site_id)[0]
                # n_obs = len(idx)
                # if n_obs > 0:
                    # dates       = igid.groups[tracer].variables['times'][:][idx]
                    # lat         = igid.groups[tracer].variables['latitude'][:][idx]
                    # lon         = igid.groups[tracer].variables['longitude'][:][idx]
                    # alt         = igid.groups[tracer].variables['altitude'][:][idx]
                    # obs_mix     = igid.groups[tracer].variables['measurement'][:][idx]
                    # mod_mix     = igid.groups[tracer].variables['model'][:][idx]

                    # # now write to the output file
                    # tgid = site_gid.createGroup(tracer)
                    # tgid.createDimension('n_obs', n_obs)
                    # var = tgid.createVariable('dates', dates.dtype, ('n_obs', 'idate'))
                    # var[:] = dates
                    # var = tgid.createVariable('lat', lat.dtype, ('n_obs',))
                    # var[:] = lat
                    # var = tgid.createVariable('lon', lon.dtype, ('n_obs',))
                    # var[:] = lon
                    # var = tgid.createVariable('alt', alt.dtype, ('n_obs',))
                    # var[:] = alt
                    # var = tgid.createVariable('obs_mix', obs_mix.dtype, ('n_obs',))
                    # var[:] = obs_mix
                    # var = tgid.createVariable('mod_mix', mod_mix.dtype, ('n_obs',))
                    # var[:] = mod_mix

        # ofid.close()
        # ifid.close()

    def extendedFilesToArchive(self, mode):
        # Add the gatti_* files to the list of files to archive
        gatti_data = self.rcf.get('CO.add.gatti.data', 'bool', default=False)
        ccg_aircraft = self.rcf.get('CO.add.ccg_aircraft', 'bool', default=False)
        carve_aircraft = self.rcf.get('CO.add.CARVE.aircraft', 'bool', default=False)
        acg_aircraft = self.rcf.get('CO.add.ccgg.insitu.aircraft', 'bool', default=False)

        file_list = []
        missing_file_list = []

        if mode == 'i':
            pass

        elif mode == 'o':
            target_dir = os.path.join(self.archive_folder, 'outputs')
            for stage in ['apri', 'apos']:
                fname = os.path.join(self.outputdir, 'CO_aircraft_profiles_%s.nc'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))
                else:
                    missing_file_list.append(fname)
                # # Gatti's aircraft measurements
                # if gatti_data:
                    # fname = os.path.join(self.outputdir, 'gatti_points_%s.nc4'%stage)
                    # if os.path.exists(fname):
                        # file_list.append((fname, target_dir))
                    # else:
                        # missing_file_list.append(fname)
                # if ccg_aircraft:
                    # fname = os.path.join(self.outputdir, 'noaa_aircrafts_%s.nc4'%stage)
                    # if os.path.exists(fname):
                        # file_list.append((fname, target_dir))
                    # else:
                        # missing_file_list.append(fname)
                if carve_aircraft:
                    fname = os.path.join(self.outputdir, 'CARVE_aircraft_%s.nc4'%stage)
                    if os.path.exists(fname):
                        file_list.append((fname, target_dir))
                    else:
                        missing_file_list.append(fname)
                if acg_aircraft:
                    fname = os.path.join(self.outputdir, 'insitu_aircrafts_%s.nc4'%stage)
                    if os.path.exists(fname):
                        file_list.append((fname, target_dir))
                    else:
                        missing_file_list.append(fname)

        if len(missing_file_list) > 0:
            sys.stderr.write("The following files should have been copied, but they do not exist:\n")
            for fname in missing_file_list:
                sys.stderr.write("    %s\n"%fname)

        return file_list
