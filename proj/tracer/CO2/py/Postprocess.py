#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os, shutil, calendar, gzip, glob, pickle
import numpy as np
from netCDF4 import chartostring, stringtochar
from datetime import datetime
from collections import defaultdict

from Postprocess_base import Postprocess as Postprocess_base
from helper_functions import my_Dataset, decimal_date

# Optional module
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm
from helper_functions import tqdm_cols

class CustomMDMs(Postprocess_base):
    """
    This class is being defined so that different projects can use the same procedures for generating prior
    and posterior model data mismatch files, such as Gatti's observations and ObsPack observations.
    """
    def createStationIdLookup(self):
        """
        Use a file such as site_codes.dict, created by the Observations class, one for each tracer. Create a lookup
        table mapping station IDs to names, and station type/code to IDs.
        """
        self.station_id_dict   = dict.fromkeys(self.species)
        self.obspack_type_dict = dict.fromkeys(self.species)

        site_id_save_file = dict.fromkeys(self.species)
        save_file = self.rcf.get('output.point.site_id.dict')
        for tracer in self.species:
            bname = os.path.basename(save_file)
            bname = '%s_%s'%(tracer, bname)
            site_id_save_file[tracer] = os.path.join(os.path.dirname(save_file), bname)

        for tracer in self.species:
            self.station_id_dict[tracer]   = {}
            self.obspack_type_dict[tracer] = defaultdict(list)

            with open(site_id_save_file[tracer], 'rb') as fid:
                self.station_id_dict[tracer] = pickle.load(fid)

            for i, stat_info in self.station_id_dict[tracer].items():
                # if 'code' in stat_info and 'type' in stat_info:
                    # stat_code = stat_info['code']
                    # stat_type = stat_info['type']
                    # self.station_code_dict[tracer][(stat_type,stat_code)] = i

                if 'site_category' in stat_info:
                    self.obspack_type_dict[tracer][stat_info['site_category']].append(i)

    def TCCON_summary_textfile(self, nc_file, text_file, tracer):
        if not os.path.exists(nc_file):
            return

        write_lines = []
        write_lines.append('#' + 'sounding_id'.rjust(19) + 'measured_XCO2'.rjust(15) + 'modeled_XCO2'.rjust(15) + '\n')
        temp_dict = defaultdict(list)

        with my_Dataset(nc_file, 'r') as fid:
            for grp_name, grp_data in fid.groups[tracer].groups.items():
                temp_dict['id'].extend(grp_data.variables['obs_num'][:])
                temp_dict['measured'].extend(grp_data.variables['measured_column'][:])
                temp_dict['modeled'].extend(grp_data.variables['modeled_column'][:])

        sort_order = np.argsort(temp_dict['id'])
        for k,v in temp_dict.items():
            temp_dict[k] = np.array(v)[sort_order]

        n_obs = len(temp_dict['id'])
        for i in range(n_obs):
            write_line = '%20i %14.4f %14.4f\n'%(temp_dict['id'][i], temp_dict['measured'][i], temp_dict['modeled'][i])
            write_lines.append(write_line)

        with gzip.open(text_file, 'wt') as fid:
            fid.writelines(write_lines)

    def TCCON_MDM(self, ymd_tuple, tracer):
        ret_dict = {}
        stat_id_to_name = {}
        orig_time = datetime(2000,1,1)

        sat_input_dir = self.rcf.get('output.satellite.output.directory')
        sat_input_pfx = self.rcf.get('output.satellite.ipfile.prefix')

        if self.sat_split_period == 'm':
            departure_file = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i.nc4'%ymd_tuple)
            input_file = os.path.join(sat_input_dir, '%s%04i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
        elif self.sat_split_period == 'd':
            departure_file = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i%02i.nc4'%ymd_tuple)
            input_file = os.path.join(sat_input_dir, '%s%04i%02i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
        else:
            raise KeyError('Invalid split period %s specified for satellite data'%self.sat_split_period)

        if os.path.exists(departure_file):
            with my_Dataset(departure_file, 'r') as dep_fid, my_Dataset(input_file, 'r') as ip_fid:
                # Which instrument number does TCCON correspond to?
                instr_num = self.rcf.get('CO2.TCCON.instrument.group', 'int')
                instr_grp = 'instrument_%02i'%instr_num

                if instr_grp in ip_fid.groups[tracer].groups:
                    instr_gid = ip_fid.groups[tracer].groups[instr_grp]
                    zoom_regions = self.rcf.get('regions').split()
                    for region_name in zoom_regions:
                        if not region_name in dep_fid.groups:
                            continue

                        region_data = dep_fid.groups[region_name]
                        if tracer in region_data.groups:
                            tracer_grp = region_data.groups[tracer]
                            if 'valid_departure' in tracer_grp.variables:
                                valid_idx = (tracer_grp.variables['valid_departure'][:] == 1)
                            else:
                                valid_idx = np.zeros(len(tracer_grp.dimensions['n_obs']), bool)
                                valid_idx[:] = True

                            # Only take soundings for the TCCON instrument
                            valid_idx = np.logical_and(valid_idx, tracer_grp.variables['instrument'][:] == instr_num)

                            input_pos = tracer_grp.variables['input_index'][:][valid_idx]
                            instr_pos = tracer_grp.variables['instrument_index'][:][valid_idx]

                            # what are the valid station IDs?
                            station_ids = np.unique(instr_gid.variables['station_id'][:][instr_pos])
                            for id in station_ids:
                                attr_name = 'station_%03i'%id
                                stat_name = getattr(instr_gid.variables['station_id'], attr_name)
                                if not stat_name in ret_dict:
                                    ret_dict[stat_name] = defaultdict(list)
                                    stat_id_to_name[id] = stat_name

                            # Read in all the stuff to be added, classify later
                            dep_times = tracer_grp.variables['idate'][:][valid_idx]
                            dep_lats  = tracer_grp.variables['lat'][:][valid_idx]
                            dep_lons  = tracer_grp.variables['lon'][:][valid_idx]
                            modelled  = tracer_grp.variables['modeled_column'][:][valid_idx]
                            measured  = tracer_grp.variables['measured_column'][:][valid_idx]
                            sigma_col = tracer_grp.variables['sigma_column'][:][valid_idx]
                            raw_model = tracer_grp.variables['raw_modeled_column'][:][valid_idx]
                            # Now stuff from the input file
                            stat_ids  = instr_gid.variables['station_id'][:][instr_pos]
                            obs_nums  = instr_gid.variables['obs_num'][:][instr_pos]

                            # Now classify by station
                            for i, stat_id in enumerate(stat_ids):
                                stat_name = stat_id_to_name[stat_id]

                                ret_dict[stat_name]['times'].append(dep_times[i])
                                ret_dict[stat_name]['latitude'].append(dep_lats[i])
                                ret_dict[stat_name]['longitude'].append(dep_lons[i])
                                ret_dict[stat_name]['modeled_column'].append(modelled[i])
                                ret_dict[stat_name]['measured_column'].append(measured[i])
                                ret_dict[stat_name]['sigma_column'].append(sigma_col[i])
                                ret_dict[stat_name]['raw_model'].append(raw_model[i])
                                ret_dict[stat_name]['obs_num'].append(obs_nums[i])

                                # floating point time
                                float_time = (datetime(*dep_times[i]) - orig_time).total_seconds()
                                ret_dict[stat_name]['float_times'].append(float_time)

            # sort by time, for each station
            for stat_name, stat_info in ret_dict.items():
                sort_order = np.argsort(stat_info['float_times'])
                for var_name, var_value in stat_info.items():
                    ret_dict[stat_name][var_name] = np.array(var_value)[sort_order]

        # also make a dictionary of variable attributes, to make our job easier later
        var_props = {'times': 'sounding times (UTC)', 'latitude': 'station latitude (degrees north)',
            'longitude': 'station longitude (degrees east)',
            'modeled_column': 'Modeled column average with retrieval averaging kernel and prior',
            'measured_column': 'Observed column average',
            'sigma_column': 'Total error in the model-obs mismatch',
            'raw_model': 'Modeled column average without retrieval averaging kernel',
            'float_times': 'seconds since %s'%orig_time.strftime("%Y-%m-%d %H:%M:%S"),
            'obs_num': 'Unique identifier for each sounding, YYYYmmddHHMMSSII, where II is the station code/identifier'
            }

        return ret_dict, var_props

    def summarizeTCCON(self, stage):
        out_file = os.path.join(self.outputdir, 'tccon_comparison_%s.nc4'%stage)

        with my_Dataset(out_file, 'w') as ofid:
            ofid.createDimension('idate', 6)
            for tracer in self.species:
                tgid = ofid.createGroup(tracer)

                for ymd_tuple in self.sat_ymd:
                    data_dict, var_props = self.TCCON_MDM(ymd_tuple, tracer)

                    # Now write out the variables per station
                    for stat_name, stat_info in data_dict.items():
                        if not stat_name in tgid.groups:
                            sgid = tgid.createGroup(stat_name)
                            sgid.createDimension('n_obs', 0)
                        else:
                            sgid = tgid.groups[stat_name]

                        n_existing_obs = len(sgid.dimensions['n_obs'])
                        n_new_obs = len(stat_info['latitude'])

                        if n_new_obs > 0:
                            # Do not write latitudes and longitudes, since they'll be the same for all obs
                            if 'latitude' not in sgid.ncattrs():
                                setattr(sgid, 'latitude', np.average(stat_info['latitude']))
                            if 'longitude' not in sgid.ncattrs():
                                setattr(sgid, 'longitude', np.average(stat_info['longitude']))

                            del stat_info['latitude'], stat_info['longitude']

                            for var_name, var_value in stat_info.items():
                                if not var_name in sgid.variables:
                                    if var_name == 'times':
                                        nc_var = sgid.createVariable(var_name, var_value.dtype, ('n_obs', 'idate'))
                                    else:
                                        nc_var = sgid.createVariable(var_name, var_value.dtype, ('n_obs',))
                                    setattr(nc_var, 'comment', var_props[var_name])
                                else:
                                    nc_var = sgid.variables[var_name]

                                nc_var[n_existing_obs:n_existing_obs+n_new_obs] = var_value

        text_file = os.path.join(self.outputdir, 'tccon_summary_%s.txt.gz'%stage)
        self.TCCON_summary_textfile(out_file, text_file, 'CO2')

    def Jena_towers_MDM(self, stage):
        """
        If data from ATTO and ZOTTO towers have been added, make files called atto_tower_{stage}.nc4 and
        zotto_tower_{stage}.nc4.
        """
        instr_dict = {'zotto': 'ZOTTO_CO2', 'atto': 'ATTO_CO2'}

        for site, method in instr_dict.items():
            # did we create the obs for this site?
            if not method in self.rcf.get('CO2.point.validate.methods').split():
                continue

            # what is the site id?
            base_site_id = self.rcf.get('%s.co2.site_id.offset'%site, 'int')

            out_file = os.path.join(self.outputdir, '%s_tower_%s.nc'%(site.lower(), stage))
            if stage == 'apri':
                obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
            elif stage == 'apos':
                obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
            else:
                raise KeyError('Invalid stage %s specified\n'%stage)

            with my_Dataset(obs_summary_file, 'r') as ifid, my_Dataset(out_file, 'w') as ofid:
                igid = ifid.groups['point']
                ofid.createDimension('itime', 6)
                ofid.createDimension('idate', 3)

                for tracer in self.species:
                    # which obs correspond to this site?
                    idx = np.where(igid.groups[tracer].variables['station_id'][:] == site_id)[0]
                    n_obs = len(idx)
                    if n_obs > 0:
                        dates       = igid.groups[tracer].variables['times'][:][idx]
                        lat         = igid.groups[tracer].variables['latitude'][:][idx]
                        lon         = igid.groups[tracer].variables['longitude'][:][idx]
                        alt         = igid.groups[tracer].variables['altitude'][:][idx]
                        obs_mix     = igid.groups[tracer].variables['measurement'][:][idx]
                        mod_mix     = igid.groups[tracer].variables['model'][:][idx]
                        if self.rcf.get('output.point.meteo', 'bool'):
                            temperature = igid.groups[tracer].variables['temperature'][:][idx]
                            spec_hum    = igid.groups[tracer].variables['specific_humidity'][:][idx]

                        # calculate a floating point date as well for plotting convenience
                        fp_date = np.zeros(n_obs, np.float64)
                        for i,(Y,m,d,H,M,S) in enumerate(dates):
                            dt = (datetime(Y,m,d,H,M,S) - datetime(Y,1,1)).total_seconds()
                            secs_in_year = 86400.0 * (365.0 + calendar.isleap(Y))
                            fp_date[i] = Y + (dt/secs_in_year)

                        # now write to the output file
                        tgid = ofid.createGroup(tracer)
                        tgid.latitude = np.average(lat)
                        tgid.longitude = np.average(lon)
                        tgid.createDimension('n_obs', n_obs)

                        var = tgid.createVariable('times', dates.dtype, ('n_obs', 'itime'))
                        var[:] = dates
                        var = tgid.createVariable('decimal_year', fp_date.dtype, ('n_obs',))
                        var[:] = fp_date
                        var = tgid.createVariable('alt', alt.dtype, ('n_obs',), zlib=True)
                        var[:] = alt
                        var = tgid.createVariable('obs_mix', obs_mix.dtype, ('n_obs',))
                        var[:] = obs_mix
                        var = tgid.createVariable('mod_mix', mod_mix.dtype, ('n_obs',))
                        var[:] = mod_mix

                        if self.rcf.get('output.point.meteo', 'bool'):
                            var = tgid.createVariable('model_temp', temperature.dtype, ('n_obs',))
                            var[:] = temperature + 273.15
                            var.unit = 'Celcius'
                            var.description = 'Modelled temperature at sampling point'
                            var = tgid.createVariable('model_sphu', spec_hum.dtype, ('n_obs',))
                            var[:] = spec_hum
                            var.unit = 'grams/gram'
                            var.description = 'Modelled specific humidity at sampling point'

                        # For later convenience, also create daily averages
                        daily_avg_mod = defaultdict(list)
                        daily_avg_obs = defaultdict(list)
                        utc_times = [datetime(*d) for d in dates]
                        for d,m,o in zip(utc_times, mod_mix, obs_mix):
                            key = d.date()
                            daily_avg_obs[key].append(o)
                            daily_avg_mod[key].append(m)
                        for d in daily_avg_obs.keys():
                            daily_avg_obs[d] = np.average(daily_avg_obs[d])
                            daily_avg_mod[d] = np.average(daily_avg_mod[d])
                        daily_avg_list = []
                        for d in daily_avg_obs.keys():
                            daily_avg_list.append([d, daily_avg_obs[d], daily_avg_mod[d]])
                        daily_avg_list.sort(key=lambda x: x[0])

                        tgid.createDimension('n_days', len(daily_avg_list))

                        daily_avg_dates = np.array([d[0].timetuple()[:3] for d in daily_avg_list], np.int16)
                        var = tgid.createVariable('daily_avg_dates', np.int16, ('n_days', 'idate'))
                        var[:] = daily_avg_dates

                        var = tgid.createVariable('daily_avg_obs', np.float64, ('n_days',))
                        var[:] = np.array([d[1] for d in daily_avg_list], np.float64)

                        var = tgid.createVariable('daily_avg_mod', np.float64, ('n_days',))
                        var[:] = np.array([d[2] for d in daily_avg_list], np.float64)

    def GattiMDM(self, stage):
        """
        If we had added Gatti's CO2 data, create a gatti_point_{stage}.nc4 file containing the modeled
        and measured values.
        """
        # First, create a mapping between site ID and site name
        site_file = self.rcf.get('gatti.co2.site_names')
        site_rc = rc.RcFile(site_file)
        site_list = self.rcf.get('gatti.co2.profile.sites').split()
        site_offset = self.rcf.get('gatti.co2.site_id.offset', 'int')
        site_id_dict = {}
        for i_site, site_code in enumerate(site_list):
            site_id_dict[site_code] = site_offset - i_site

        out_file = os.path.join(self.outputdir, 'gatti_points_%s.nc4'%stage)
        if os.path.exists(out_file):
            os.remove(out_file)

        if stage == 'apri':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        elif stage == 'apos':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        else:
            raise KeyError('Invalid stage %s specified\n'%stage)

        ifid = my_Dataset(obs_summary_file, 'r')
        igid = ifid.groups['point']
        ofid = my_Dataset(out_file, 'w')
        ofid.createDimension('idate', 6)

        for site_code in site_list:
            site_id = site_id_dict[site_code]
            site_gid = ofid.createGroup(site_code)
            site_gid.long_name = site_rc.get(site_code)
            for tracer in self.species:
                # which observations correspond to this site?
                idx = np.where(igid.groups[tracer].variables['station_id'][:] == site_id)[0]
                n_obs = len(idx)
                if n_obs > 0:
                    dates       = igid.groups[tracer].variables['times'][:][idx]
                    lat         = igid.groups[tracer].variables['latitude'][:][idx]
                    lon         = igid.groups[tracer].variables['longitude'][:][idx]
                    alt         = igid.groups[tracer].variables['altitude'][:][idx]
                    obs_mix     = igid.groups[tracer].variables['measurement'][:][idx]
                    mod_mix     = igid.groups[tracer].variables['model'][:][idx]

                    # now write to the output file
                    tgid = site_gid.createGroup(tracer)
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

    def ObsPackAircraftMDM(self, stage):
        """
        In case we're using ObsPack data as the primary CO2 data source, summarize all the profiles for aircraft-pfp and
        aircraft-flask data types.
        """
        self.createStationIdLookup()
        # Now self.obspack_type_dict[tracer] is a dictionary with keys such as 'aircraft-pfp', 'tower-insitu', etc. The
        # values are lists of site IDs belonging to each category.
        # self.station_id_dict[tracer] is a dictionary with site IDs as keys, and info about the sites as values.
        out_file = os.path.join(self.outputdir, 'obspack_aircraft_obs_%s.nc'%stage)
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

            for tracer in self.species:
                # Which site IDs correspond to aircraft profiles? Also build the group names here.
                site_ids = []
                for platform_type, sid_list in self.obspack_type_dict[tracer].items():
                    if platform_type.startswith('aircraft'): # could be aircraft-flask, aircraft-pfp, etc
                        site_ids.extend(sid_list)

                if len(site_ids) > 0:
                    tgid = ofid.createGroup(tracer)
                else:
                    continue # not really needed, but put here for clarity

                for site_id in site_ids:
                    # which observations correspond to this site?
                    idx = np.where(igid.groups[tracer].variables['station_id'][:] == site_id)[0]
                    n_obs = len(idx)

                    if n_obs == 0:
                        continue

                    obspack_filename = self.station_id_dict[tracer][site_id]['filename']
                    site_gid = tgid.createGroup(os.path.splitext(obspack_filename)[0]) # only unique attribute of a site code is the file name
                    print('Reading obs for %s'%obspack_filename)

                    dates       = igid.groups[tracer].variables['times'][:][idx]
                    lat         = igid.groups[tracer].variables['latitude'][:][idx]
                    lon         = igid.groups[tracer].variables['longitude'][:][idx]
                    alt         = igid.groups[tracer].variables['altitude'][:][idx]
                    obs_mix     = igid.groups[tracer].variables['measurement'][:][idx]
                    mod_mix     = igid.groups[tracer].variables['model'][:][idx]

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

                    for key, value in self.station_id_dict[tracer][site_id].items():
                        # some elements do not have the type to be set as attributes
                        try:
                            setattr(site_gid, key, value)
                        except AttributeError:
                            site_gid.setncattr(key, value)
                        except TypeError:
                            pass

    def CreateObspackNum_table(self, tracer):
        # For the OCO2 MIP, Andy wants a table of obspack numbers, model priors and posteriors
        out_file = os.path.join(self.outputdir, 'obspack_obs_comparison_%s.nc'%tracer)

        if os.path.exists(out_file):
            os.remove(out_file)

        apri_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        apos_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')

        with my_Dataset(apri_file, 'r') as apri_fid, my_Dataset(apos_file, 'r') as apos_fid, my_Dataset(out_file, 'w') as ofid:
            apri_obsnum = apri_fid.groups['point'].groups[tracer].variables['obspack_id'][:]
            apos_obsnum = apos_fid.groups['point'].groups[tracer].variables['obspack_id'][:]

            if not np.all(apri_obsnum == apos_obsnum):
                raise RuntimeError('Ordering of obspack ids not identical between apri and apos files')

            apri_model = apri_fid.groups['point'].groups[tracer].variables['model'][:]
            apos_model = apos_fid.groups['point'].groups[tracer].variables['model'][:]

            obs = apri_fid.groups['point'].groups[tracer].variables['measurement'][:]
            obs_err = apri_fid.groups['point'].groups[tracer].variables['measurement_error'][:]
            mdm = apri_fid.groups['point'].groups[tracer].variables['sigma_mismatch'][:]

            comp_dict = {'zlib': True, 'shuffle': True, 'complevel': 6}

            ofid.createDimension('nobs', len(obs))

            v = ofid.createVariable('obspack_id', str, ('nobs',))
            v[:] = apos_obsnum
            setattr(v, 'long_name', 'ObsPack ID is an alphanumeric string that uniquely defines an in situ measurement')

            v = ofid.createVariable('observed', obs.dtype, ('nobs',), **comp_dict)
            v[:] = obs
            setattr(v, 'long_name', 'Observed CO2 mole fraction in ppm')

            v = ofid.createVariable('observation_error', obs_err.dtype, ('nobs',), **comp_dict)
            v[:] = obs_err
            setattr(v, 'long_name', 'Measurement uncertainty only (ppm)')

            v = ofid.createVariable('model_prior', apri_model.dtype, ('nobs',), **comp_dict)
            v[:] = apri_model
            setattr(v, 'long_name', 'Modeled prior CO2 mole fraction in ppm')

            v = ofid.createVariable('model_poste', apos_model.dtype, ('nobs',), **comp_dict)
            v[:] = apos_model
            setattr(v, 'long_name', 'Modeled posterior CO2 mole fraction in ppm')

            v = ofid.createVariable('model_obs_mismatch', obs_err.dtype, ('nobs',), **comp_dict)
            v[:] = mdm
            setattr(v, 'long_name', 'Uncertainty assigned to measurement for assimilation (ppm)')

    def AmdarMDM(self, stage):
        """
        Unlike other aircraft campaigns, for AMDAR we have tail numbers for the different flights. Therefore
        we will separate the model data mismatches by tail number.
        """
        out_file = os.path.join(self.outputdir, 'amdar_points_%s.nc4'%stage)

        if os.path.exists(out_file):
            os.remove(out_file)

        if stage == 'apri':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        elif stage == 'apos':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        else:
            raise KeyError('Invalid stage %s specified\n'%stage)

        ifid = my_Dataset(obs_summary_file, 'r')
        igid = ifid.groups['point']
        ofid = my_Dataset(out_file, 'w')
        ofid.createDimension('idate', 6)

        for tracer in self.species:
            # which observations correspond to AMDAR?
            idx = np.where(igid.groups[tracer].variables['tail_num'][:] > 0)[0]
            n_obs = len(idx)
            if n_obs > 0:
                dates       = igid.groups[tracer].variables['times'][:][idx]
                lat         = igid.groups[tracer].variables['latitude'][:][idx]
                lon         = igid.groups[tracer].variables['longitude'][:][idx]
                alt         = igid.groups[tracer].variables['altitude'][:][idx]
                obs_mix     = igid.groups[tracer].variables['measurement'][:][idx]
                mod_mix     = igid.groups[tracer].variables['model'][:][idx]
                tail_num    = igid.groups[tracer].variables['tail_num'][:][idx]

                unique_tail_nums = unique(tail_num)
                n_unique = len(unique_tail_nums)
                num_tail_nums = zeros(n_unique, np.int32)
                for i_tail, tail in enumerate(unique_tail_nums):
                    num_tail_nums[i_tail] = count_nonzero(tail_num == tail)
                # Sort the tail numbers according to frequency
                sort_order = np.argsort(-num_tail_nums)
                unique_tail_nums = unique_tail_nums[sort_order]
                num_tail_nums = num_tail_nums[sort_order]

                # now write to output file
                tgid = ofid.createGroup(tracer)
                tgid.createDimension('n_obs', n_obs)
                tgid.createDimension('n_unique', n_unique)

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
                var = tgid.createVariable('tail_num', tail_num.dtype, ('n_obs',))
                var[:] = tail_num

                var = tgid.createVariable('unique_tail_nums', unique_tail_nums.dtype, ('n_unique',))
                var[:] = unique_tail_nums
                var = tgid.createVariable('obs_per_tail_num', num_tail_nums.dtype, ('n_unique',))
                var[:] = num_tail_nums

        ofid.close()
        ifid.close()

    def AircraftCampaignMDM(self, stage, campaign_id, campaign_name):
        """
        If we have added IAGOS, CONTRAIL or HIPPO data to our OSSE, summarize those.
        """

        out_file = os.path.join(self.outputdir, '%s_points_%s.nc4'%(campaign_name, stage))
        if os.path.exists(out_file):
            os.remove(out_file)

        if stage == 'apri':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_prior.nc4')
        elif stage == 'apos':
            obs_summary_file = os.path.join(self.outputdir, 'aggregated_obs_poste.nc4')
        else:
            raise KeyError('Invalid stage %s specified\n'%stage)

        ifid = my_Dataset(obs_summary_file, 'r')
        igid = ifid.groups['point']
        ofid = my_Dataset(out_file, 'w')
        ofid.createDimension('idate', 6)

        for tracer in self.species:
            # which observations correspond to IAGOS?
            idx = np.where(igid.groups[tracer].variables['station_id'][:] == campaign_id)[0]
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

class Postprocess_ObsPack(CustomMDMs):
    """
    A class to postprocess CO2 inversions, with ObsPack measurements.
    """
    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        # The Gatti data could have been added directly in an assimilation
        gatti_data = self.rcf.get('CO2.add.gatti.data', 'bool', default=False)
        # or as part of the "truth" in an OSSE over the Amazon
        gatti_data = gatti_data or self.rcf.get('amazon.osse.truth.gatti', 'bool', default=False)
        # did we assimilate TCCON data?
        tccon_data = self.rcf.get('TCCON.CO2.assimilate', 'bool', default=False)

        self.switchOutputs('on')
        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            self.ObsPackAircraftMDM('apri')
            if gatti_data:
                self.GattiMDM('apri')
            if tccon_data:
                self.summarizeTCCON('apri')
        elif stage == 'last':
            print('Last summarization')
            self.summarizeObservations('aggregated_obs_poste.nc4')
            print('summarized')
            self.ObsPackAircraftMDM('apos')
            print('aircraft done')
            if gatti_data:
                self.GattiMDM('apos')
            if tccon_data:
                self.summarizeTCCON('apos')

            self.stationMismatches()
        self.switchOutputs('off')

    def extendedFilesToArchive(self, mode):
        # Did we assimilate TCCON data? Never mind, look for the file anyway, and add if it exists.
        #tccon_data = self.rcf.get('TCCON.CO2.assimilate', 'bool', default=False)

        file_list = []

        if mode == 'i':
            pass

        elif mode == 'o':
            target_dir = os.path.join(self.archive_folder, 'outputs')

            for stage in ['apri', 'apos']:
                # Gatti's aircraft measurements
                fname = os.path.join(self.outputdir, 'gatti_points_%s.nc4'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))

                # ObsPack aircraft measurements
                fname = os.path.join(self.outputdir, 'obspack_aircraft_obs_%s.nc'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))

                # TCCON comparisons
                #if tccon_data:
                fname = os.path.join(self.outputdir, 'tccon_comparison_%s.nc4'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))
                fname = os.path.join(self.outputdir, 'tccon_summary_%s.txt.gz'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))

        return file_list

class OCO2_Validate(CustomMDMs):

    def extendedFilesToArchive(self, mode):
        file_list = []

        if mode == 'i':
            pass

        elif mode == 'o':
            target_dir = os.path.join(self.archive_folder, 'outputs')

            for stage in ['apri', 'apos']:
                # ObsPack aircraft measurements
                fname = os.path.join(self.outputdir, 'obspack_aircraft_obs_%s.nc'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))

                # TCCON comparisons
                fname = os.path.join(self.outputdir, 'tccon_comparison_%s.nc4'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))
                fname = os.path.join(self.outputdir, 'tccon_summary_%s.txt.gz'%stage)
                if os.path.exists(fname):
                    file_list.append((fname, target_dir))

                # MPI Jena tower measurements
                for site in ['atto', 'zotto']:
                    fname = os.path.join(self.outputdir, '%s_tower_%s.nc'%(site, stage))
                    if os.path.exists(fname):
                        file_list.append((fname, target_dir))

        return file_list

    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            self.summarizeTCCON('apri')
            self.Jena_towers_MDM('apri')
        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            self.summarizeTCCON('apos')
            self.Jena_towers_MDM('apos')

    def makeOCO2_TCCON_Comp_summary(self, stage):
        out_file = os.path.join(self.outputdir, 'TCCON.TM5Var4D.%s.nc'%stage)
        skel_file = os.path.join(self.rcf.get('TCCON.CO2.folder'), 'TCCON.skeleton.nc')
        shutil.copy(skel_file, out_file)

        sat_input_dir = self.rcf.get('output.satellite.output.directory')
        sat_input_pfx = self.rcf.get('output.satellite.ipfile.prefix')

        with my_Dataset(out_file, 'a') as ofid:
            dummy_mod_xco2 = ofid.variables['modelled_XCO2'][:]
            dummy_mod_times = ofid.variables['itime'][:]
            dummy_complete_xco2 = np.zeros_like(dummy_mod_xco2)
            dummy_complete_xco2[:] = dummy_mod_xco2[:]

            for ymd_tuple in self.sat_ymd:

                if self.sat_split_period == 'm':
                    departure_file = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i.nc4'%ymd_tuple)
                    input_file = os.path.join(sat_input_dir, '%s%04i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
                elif self.sat_split_period == 'd':
                    departure_file = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i%02i.nc4'%ymd_tuple)
                    input_file = os.path.join(sat_input_dir, '%s%04i%02i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
                else:
                    raise KeyError('Invalid split period %s specified for satellite data'%self.sat_split_period)

                if not os.path.isfile(departure_file):
                    continue

                with my_Dataset(departure_file, 'r') as dfid, my_Dataset(input_file, 'r') as ifid:
                    igid = ifid.groups['CO2']
                    for region in self.region_names:
                        dgid = dfid.groups[region].groups['CO2']

                        # Now find the positions in dummy_mod_xco2 to modify
                        input_idx = dgid.variables['input_index'][:]
                        obs_num = igid.variables['obs_num'][:][input_idx]

                        # check the times, to be certain
                        dep_file_times = dgid.variables['idate'][:]
                        if not np.all(dep_file_times == dummy_mod_times[obs_num]):
                            raise RuntimeError('Sounding times do not match between departure file and skeleton file')

                        dummy_mod_xco2[obs_num] = dgid.variables['raw_modeled_column'][:]
                        dummy_complete_xco2[obs_num] = dgid.variables['modeled_column'][:]

            # Now write out the modified XCO2 arrays
            ofid.variables['modelled_XCO2'][:] = dummy_mod_xco2

            v = ofid.createVariable('modelled_XCO2_with_AK', np.float32, ('n_obs',))
            v[:] = dummy_complete_xco2
            v.comment = 'Modelled XCO2 with averaging kernel and TCCON prior (ppm)'

class ObsPack_OCO2_ACOS(Postprocess_ObsPack):

    def extendedFilesToArchive(self, mode):
        super_list = super(ObsPack_OCO2_ACOS, self).extendedFilesToArchive(mode)

        # Add daily satellite summary files to the list of output files to be archived
        file_list = []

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

        # Also the obspack num table
        if mode == 'o':
            src_file = os.path.join(self.outputdir, 'obspack_obs_comparison_CO2.nc')
            file_list.append((src_file, os.path.join(self.archive_folder, 'outputs')))

        super_list.extend(file_list)

        return super_list

    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        # The Gatti data could have been added directly in an assimilation
        gatti_data = self.rcf.get('CO2.add.gatti.data', 'bool', default=False)
        # or as part of the "truth" in an OSSE over the Amazon
        gatti_data = gatti_data or self.rcf.get('amazon.osse.truth.gatti', 'bool', default=False)
        # did we add TCCON data?
        sat_instruments = self.rcf.get('CO2.sat.instruments', default='')
        tccon_data = 'TCCON' in sat_instruments

        self.switchOutputs('on')

        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            if self.rcf.get('output.point', 'bool'):
                self.ObsPackAircraftMDM('apri')
            if gatti_data:
                self.GattiMDM('apri')
            if tccon_data:
                self.summarizeTCCON('apri')

            # do we need to summarize satellite soundings into daily files?
            sat_summary_tracers = self.rcf.get('satellite.daily.summary.species', default='').split()
            if len(sat_summary_tracers) > 0:
                self.daily_sat_summary_files('apri', tracers=sat_summary_tracers)

        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            if self.rcf.get('output.point', 'bool'):
                self.ObsPackAircraftMDM('apos')
            if gatti_data:
                self.GattiMDM('apos')
            if tccon_data:
                self.summarizeTCCON('apos')

            if self.rcf.get('output.station.timeseries', 'bool'):
                self.stationMismatches()

            # do we need to summarize satellite soundings into daily files?
            sat_summary_tracers = self.rcf.get('satellite.daily.summary.species', default='').split()
            if len(sat_summary_tracers) > 0:
                self.daily_sat_summary_files('apos', tracers=sat_summary_tracers)

            self.CreateObspackNum_table('CO2') # This is another addition

        self.switchOutputs('off')

    def avgKernelIntercomp(self, year, month, day):
        output_dir = os.path.join(self.outputdir, 'andyj-avg_kernel-intercomp')
        if not os.path.isdir(output_dir):
            os.makedirs(output_dir)

        tracer = 'CO2'

        sat_input_dir = self.rcf.get('output.satellite.output.directory')
        sat_input_pfx = self.rcf.get('output.satellite.ipfile.prefix')

        if not self.sat_split_period == 'd':
            raise RuntimeError('This routine only works for daily files')

        departure_file  = os.path.join(self.outputdir, 'satellite', 'sat-track_departures_%04i%02i%02i.nc4'%(year, month, day))
        track_file      = os.path.join(self.outputdir, 'satellite', 'sat-track_%04i%02i%02i.nc4'%(year, month, day))
        input_file      = os.path.join(sat_input_dir, '%s%04i%02i%02i.nc4'%(sat_input_pfx, year, month, day))
        output_file     = os.path.join(output_dir, 'sounding.sourish.%04i%02i%02i.nc'%(year, month, day))

        if not os.path.exists(departure_file):
            return 'Departure file for this day does not exist'

        with my_Dataset(departure_file, 'r') as dep_fid, my_Dataset(input_file, 'r') as ip_fid, my_Dataset(track_file, 'r') as tr_fid, my_Dataset(output_file, 'w') as op_fid:
            # create the variables in the output file
            op_fid.createDimension('n_obs', 0)
            op_fid.createDimension('n_lev_acos', 20)
            op_fid.createDimension('n_lev_tm5', 25)

            # variables from the departure file
            _ = op_fid.createVariable('modeled_XCO2',   np.float64,    ('n_obs',))

            # variables from the track file
            _ = op_fid.createVariable('TM5_profile',    np.float64,    ('n_obs', 'n_lev_tm5'))
            _ = op_fid.createVariable('TM5_psurf',      np.float64,    ('n_obs',))

            # variables from the input file
            _ = op_fid.createVariable('sounding_id',    np.uint64,     ('n_obs',))
            _ = op_fid.createVariable('ACOS_XCO2',      np.float64,    ('n_obs',))

            i_obs = 0

            for region_name, region_data in dep_fid.groups.items():
                region = region_data.groups[tracer]
                if 'valid_departure' in region.variables:
                    valid_idx = np.where(region.variables['valid_departure'][:] == 1)[0]
                else:
                    valid_idx = np.arange(len(region.dimensions['n_obs']))

                n_obs = len(valid_idx)
                input_pos = region.variables['input_index'][:][valid_idx]

                op_fid.variables['modeled_XCO2'][i_obs:i_obs+n_obs] = region.variables['modeled_column'][:][valid_idx]

                op_fid.variables['TM5_profile'][i_obs:i_obs+n_obs] = tr_fid.groups[region_name].groups[tracer].variables['profiles'][:][valid_idx]
                op_fid.variables['TM5_psurf'][i_obs:i_obs+n_obs] = tr_fid.groups[region_name].groups[tracer].variables['psurf'][:][valid_idx]

                op_fid.variables['sounding_id'][i_obs:i_obs+n_obs] = ip_fid.groups[tracer].variables['sounding_id'][:][input_pos]
                op_fid.variables['ACOS_XCO2'][i_obs:i_obs+n_obs] = ip_fid.groups[tracer].variables['column_mixing'][:][input_pos]

                i_obs += n_obs

class ObsPack_RemoTeC(Postprocess_ObsPack):

    def SatelliteMismatch(self, ymd_tuple, tracer, sandwichdir=''):
        """
        Extend the default SatelliteMismatch routine by reading in the glint and gain flags for RemoTeC. Also returns a
        dictionary instead of a tuple of lists, because that's more portable.
        """
        ret_dict = defaultdict(list)
        sat_input_dir = self.rcf.get('output.satellite.output.directory')
        sat_input_pfx = self.rcf.get('output.satellite.ipfile.prefix')

        if self.sat_split_period == 'm':
            departure_file = os.path.join(self.outputdir, 'satellite', sandwichdir, 'sat-track_departures_%04i%02i.nc4'%ymd_tuple)
            input_file = os.path.join(sat_input_dir, '%s%04i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
        elif self.sat_split_period == 'd':
            departure_file = os.path.join(self.outputdir, 'satellite', sandwichdir, 'sat-track_departures_%04i%02i%02i.nc4'%ymd_tuple)
            input_file = os.path.join(sat_input_dir, '%s%04i%02i%02i.nc4'%((sat_input_pfx,) + ymd_tuple))
        else:
            raise KeyError('Invalid split period %s specified for satellite data'%self.sat_split_period)
        if os.path.exists(departure_file):
            dep_fid = my_Dataset(departure_file, 'r')
            ip_fid = my_Dataset(input_file, 'r')
            for region_name, region_data in dep_fid.groups.items():
                if tracer in region_data.groups:
                    region = region_data.groups[tracer]
                    if 'valid_departure' in region.variables:
                        valid_idx = np.where(region.variables['valid_departure'][:] == 1)[0]
                    else:
                        valid_idx = np.arange(len(region.dimensions['n_obs']))
                    ret_dict['model'].extend( region.variables['modeled_column'][:][valid_idx] )
                    ret_dict['measure'].extend( region.variables['measured_column'][:][valid_idx] )
                    ret_dict['sigma_mismatch'].extend( region.variables['sigma_column'][:][valid_idx] )
                    ret_dict['lat'].extend( region.variables['lat'][:][valid_idx] )
                    ret_dict['lon'].extend( region.variables['lon'][:][valid_idx] )
                    ret_dict['times'].extend( region.variables['idate'][:][valid_idx] )
                    input_pos = region.variables['input_index'][:][valid_idx]
                    ret_dict['sample_id'].extend( input_pos )
                    # add glint and surface type information from the input file
                    ret_dict['glint'].extend( ip_fid.groups[tracer].variables['glint'][:][input_pos] )
                    ret_dict['medium_gain'].extend( ip_fid.groups[tracer].variables['gain'][:][input_pos] )

            times = np.array([datetime(*t) for t in ret_dict['times']])
            sort_order = np.argsort(times)
            for k,v in ret_dict.items():
                ret_dict[k] = np.array(v)[sort_order]
            dep_fid.close()
            ip_fid.close()
        return ret_dict

    def summarizeSatellite(self, ofid):
        ogid = ofid.createGroup('satellite')
        for tracer in self.species:
            write_dict = defaultdict(list)
            for ymd_tuple in self.sat_ymd:
                data_dict = self.SatelliteMismatch(ymd_tuple, tracer)
                for k, v in data_dict.items():
                    write_dict[k].extend(list(v))

            tgid = ogid.createGroup(tracer)
            tgid.createDimension('n_obs', len(write_dict['model']))
            var = tgid.createVariable('latitude', 'f', ('n_obs',))
            var[:] = np.array(write_dict['lat'], dtype=np.float32)
            var = tgid.createVariable('longitude', 'f', ('n_obs',))
            var[:] = np.array(write_dict['lon'], dtype=np.float32)
            var = tgid.createVariable('times', 'h', ('n_obs', 'time_components'))
            var[:] = np.array(write_dict['times'], dtype=np.int16)
            var = tgid.createVariable('model', 'd', ('n_obs',))
            var[:] = np.array(write_dict['model'], dtype=np.float64)
            var = tgid.createVariable('measurement', 'd', ('n_obs',))
            var[:] = np.array(write_dict['measure'], dtype=np.float64)
            var = tgid.createVariable('sigma_mismatch', 'd', ('n_obs',))
            var[:] = np.array(write_dict['sigma_mismatch'], dtype=np.float64)
            var = tgid.createVariable('glint', np.int8, ('n_obs',))
            var[:] = np.array(write_dict['glint'], dtype=np.int8)
            var = tgid.createVariable('medium_gain', np.int8, ('n_obs',))
            var[:] = np.array(write_dict['medium_gain'], dtype=np.int8)

class Postprocess_CT2013(Postprocess_ObsPack):
    """
    A class to postprocess standard CO2 inversions, with CT2013 point measurements.
    """
    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        # The Gatti data could have been added directly in an assimilation
        gatti_data = self.rcf.get('CO2.add.gatti.data', 'bool', default=False)
        # or as part of the "truth" in an OSSE over the Amazon
        gatti_data = gatti_data or self.rcf.get('amazon.osse.truth.gatti', 'bool', default=False)

        obspack_data = self.rcf.get('CO2.add.obspack.data', 'bool', default=True)

        self.switchOutputs('on')
        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            if obspack_data:
                self.ObsPackMDM_CT2013('apri')
            if gatti_data:
                self.GattiMDM('apri')
        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            if obspack_data:
                self.ObsPackMDM_CT2013('apos')
            if gatti_data:
                self.GattiMDM('apos')
            self.stationMismatches()
        self.switchOutputs('off')

    def archiveFileList(self):
        # Add the obspack_* and gatti_* files to the list of files to archive
        input_file_list = self.basicFilesToArchive('i')
        output_file_list = self.basicFilesToArchive('o')

        # The site ID map
        dir_name = self.rcf.get('output.point.input.dir')
        input_file_list.append(os.path.join(dir_name, 'ct2013_site_codes.dict'))

        # The obspack aircraft points
        input_file_list.append(os.path.join(dir_name, 'obspack_site_codes.dict'))
        fname = os.path.join(self.outputdir, 'obspack_points_apri.nc4')
        output_file_list.append(fname)
        fname = os.path.join(self.outputdir, 'obspack_points_apos.nc4')
        output_file_list.append(fname)

        # Gatti's aircraft measurements
        fname = os.path.join(self.outputdir, 'gatti_points_apri.nc4')
        output_file_list.append(fname)
        fname = os.path.join(self.outputdir, 'gatti_points_apos.nc4')
        output_file_list.append(fname)

        return input_file_list, output_file_list

class Postprocess_AMDAR(CustomMDMs):
    """
    A class to postprocess observations and model simulations for AMDAR OSSEs.
    """
    def PointMismatch(self, ymd_tuple, tracer, station_id=None):
        """
        Return the times, latitudes, longitudes, altitudes, model, measurement and the mismatch error
        corresponding to a list of station_ids. If station_id is not supplied, return all data. The only
        difference with the vanilla version is that this returns tail_num as well, so that variable had
        better be there in the input files.
        """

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
        dep_fid = my_Dataset(point_dep_file, 'r')
        ip_fid = my_Dataset(point_input_file, 'r')
        track_fid = my_Dataset(point_track_file, 'r')

        ret_dict = defaultdict(list)

        for region, region_data in dep_fid.groups.items():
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
            # get the station id and tail number for each observation
            ret_dict['station_id'].extend(list(ip_fid.groups[tracer].variables['station_id'][:][indices]))
            ret_dict['tail_num'].extend(list(ip_fid.groups[tracer].variables['tail_num'][:][indices]))
            if 'meteo' in track_fid.groups[region].groups[tracer].groups:
                try:
                    ret_dict['pressure'].extend(list(track_fid.groups[region].groups[tracer].groups['meteo'].variables['pressure'][:][valid_indices]))
                except:
                    sys.stderr.write("Variable /%s/%s/meteo/pressure not found in %s\n"%(region,tracer,point_track_file))
                try:
                    ret_dict['temperature'].extend(list(track_fid.groups[region].groups[tracer].groups['meteo'].variables['temperature'][:][valid_indices]))
                except:
                    sys.stderr.write("Variable /%s/%s/meteo/temperature not found in %s\n"%(region,tracer,point_track_file))

        dep_fid.close()
        ip_fid.close()
        track_fid.close()

        dtm_times = np.array([datetime(*t) for t in ret_dict['times']])
        sort_order = np.argsort(dtm_times)
        del dtm_times
        for k,v in ret_dict.items():
            ret_dict[k] = np.array(v)[sort_order]

        return ret_dict

    def summarizePoint(self, ofid):
        # The only addition to the vanilla version is that this now records the tail numbers as well
        ogid = ofid.createGroup('point')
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
            tail_num = []
            for ymd_tuple in self.point_ymd:
                ret_dict = self.PointMismatch(ymd_tuple, tracer)
                times.extend(ret_dict['times'])
                latitudes.extend(ret_dict['lats'])
                longitudes.extend(ret_dict['lons'])
                altitudes.extend(ret_dict['alts'])
                model.extend(ret_dict['mod_mix'])
                measure.extend(ret_dict['obs_mix'])
                measure_err.extend(ret_dict['obs_err'])
                sigma_mismatches.extend(ret_dict['sigma_mix'])
                station_id.extend(ret_dict['station_id'])
                tail_num.extend(ret_dict['tail_num'])
            tgid = ogid.createGroup(tracer)
            tgid.createDimension('n_obs', len(model))
            var = tgid.createVariable('latitude', 'f', ('n_obs',))
            var[:] = np.array(latitudes, np.float32)
            var = tgid.createVariable('longitude', 'f', ('n_obs',))
            var[:] = np.array(longitudes, np.float32)
            var = tgid.createVariable('altitude', 'f', ('n_obs',))
            var[:] = np.array(altitudes, np.float32)
            var = tgid.createVariable('times', 'h', ('n_obs', 'time_components'))
            var[:] = np.array(times, np.int16)
            var = tgid.createVariable('model', 'd', ('n_obs',))
            var[:] = np.array(model, np.float64)
            var = tgid.createVariable('measurement', 'd', ('n_obs',))
            var[:] = np.array(measure, np.float64)
            var = tgid.createVariable('measurement_error', 'd', ('n_obs',))
            var[:] = np.array(measure_err, np.float64)
            var = tgid.createVariable('sigma_mismatch', 'd', ('n_obs',))
            var[:] = np.array(sigma_mismatches, np.float64)
            var = tgid.createVariable('station_id', 'i', ('n_obs',))
            var[:] = np.array(station_id, np.int32)
            var = tgid.createVariable('tail_num', 'i', ('n_obs',))
            var[:] = np.array(tail_num, np.int32)

    def summarizeOutputs(self, stage):
        """
        During the first or last run of 4DVAR, we need to organize outputs into convenient files. That is the
        job, for example, of summarizeObservations. Individual tracer projects might have more that they need
        to do. Therefore, this routine calls everything that needs to be called after the first or last run.
        'stage' can either be 'first' or 'last'.
        """
        # First, we need to figure out which aircraft campaign outputs need to be summarized
        gatti_data = self.rcf.get('osse.amdar.sample.ct2013', 'bool') and self.rcf.get('CO2.add.gatti.data', 'bool')
        obspack_data = self.rcf.get('osse.amdar.sample.ct2013', 'bool') and self.rcf.get('CO2.add.obspack.data', 'bool')
        iagos_data = self.rcf.get('osse.amdar.sample.iagos', 'bool')
        hippo_data = self.rcf.get('osse.amdar.sample.cont_hippo', 'bool')
        contrail_data = self.rcf.get('osse.amdar.sample.cont_hippo', 'bool')
        amdar_data = self.rcf.get('osse.amdar.sample.amdar', 'bool')

        if iagos_data:
            iagos_id = self.rcf.get('IAGOS.track.station.id', 'int')
        if hippo_data:
            hippo_id = self.rcf.get('cont_hippo.hippo.station.id', 'int')
        if contrail_data:
            contrail_id = self.rcf.get('cont_hippo.contrail.station.id', 'int')

        self.switchOutputs('on')
        if stage == 'first':
            self.summarizeObservations('aggregated_obs_prior.nc4')
            if obspack_data:
                self.ObsPackMDM_CT2013('apri')
            if gatti_data:
                self.GattiMDM('apri')
            if iagos_data:
                self.AircraftCampaignMDM('apri', iagos_id, 'iagos')
            if hippo_data:
                self.AircraftCampaignMDM('apri', hippo_id, 'hippo')
            if contrail_data:
                self.AircraftCampaignMDM('apri', contrail_id, 'contrail')
            if amdar_data:
                self.AmdarMDM('apri')
        elif stage == 'last':
            self.summarizeObservations('aggregated_obs_poste.nc4')
            if obspack_data:
                self.ObsPackMDM_CT2013('apos')
            if gatti_data:
                self.GattiMDM('apos')
            if iagos_data:
                self.AircraftCampaignMDM('apos', iagos_id, 'iagos')
            if hippo_data:
                self.AircraftCampaignMDM('apos', hippo_id, 'hippo')
            if contrail_data:
                self.AircraftCampaignMDM('apos', contrail_id, 'contrail')
            if amdar_data:
                self.AmdarMDM('apos')
            self.stationMismatches()
        self.switchOutputs('off')

    def archiveFileList(self):
        # Add the obspack_* and gatti_* files to the list of files to archive
        input_file_list = self.basicFilesToArchive('i')
        output_file_list = self.basicFilesToArchive('o')

        # The site ID map
        dir_name = self.rcf.get('output.point.input.dir')
        input_file_list.append(os.path.join(dir_name, 'ct2013_site_codes.dict'))

        # The obspack aircraft points
        input_file_list.append(os.path.join(dir_name, 'obspack_site_codes.dict'))
        fname = os.path.join(self.outputdir, 'obspack_points_apri.nc4')
        output_file_list.append(fname)
        fname = os.path.join(self.outputdir, 'obspack_points_apos.nc4')
        output_file_list.append(fname)

        # The different aircraft campaign measurements
        for campaign in ['iagos', 'hippo', 'contrail', 'amdar', 'gatti']:
            for stage in ['apri', 'apos']:
                fname = '%s_points_%s.nc4'%(campaign, stage)
                if os.path.exists(fname):
                    output_file_list.append(fname)

        return input_file_list, output_file_list

class Validate_points(CustomMDMs):

    def Validate_one_off_sites(self, site, stage):
        point_op_file   = os.path.join(self.outputdir, 'point', 'point_output.nc4')
        point_ip_file   = os.path.join(self.rcf.get('output.point.input.dir'), 'point_input.nc4')
        mismatch_file   = os.path.join(self.outputdir, '%s_obs_%s.nc'%(site, stage))

        site_id = self.rcf.get('%s.co2.site_id'%site, 'int')
        data_dict = defaultdict(list)

        with my_Dataset(point_ip_file, 'r') as ip_fid, my_Dataset(point_op_file, 'r') as op_fid:
            for region, region_data in op_fid.groups.items():
                tracer_data = region_data.groups['CO2']

                idx = tracer_data.variables['station_id'][:] == site_id # choose measurements for this site
                if not np.any(idx):
                    continue

                input_idx = tracer_data.variables['id'][:][idx] - 1

                data_dict['model_mix'].extend(tracer_data['mixing_ratio'][:][idx])
                data_dict['model_err'].extend(tracer_data['mixing_ratio_sigma'][:][idx])

                data_dict['obs_mix'].extend(ip_fid.groups['CO2'].variables['mixing_ratio'][:][input_idx])
                data_dict['obs_err'].extend(ip_fid.groups['CO2'].variables['mixing_ratio_error'][:][input_idx])
                data_dict['date_components'].extend(ip_fid.groups['CO2'].variables['date_components'][:][input_idx])
                data_dict['lat'].extend(ip_fid.groups['CO2'].variables['lat'][:][input_idx])
                data_dict['lon'].extend(ip_fid.groups['CO2'].variables['lon'][:][input_idx])
                data_dict['alt'].extend(ip_fid.groups['CO2'].variables['alt'][:][input_idx])

        utc_times = np.array([datetime(*d) for d in data_dict['date_components']])
        sort_order = np.argsort(utc_times)
        for k,v in data_dict.items():
            data_dict[k] = np.array(v)[sort_order]

        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}
        with my_Dataset(mismatch_file, 'w') as fid:
            fid.createDimension('idate_comp', 6)
            fid.createDimension('n_obs', len(data_dict['lat']))

            for var_name, var_value in data_dict.items():
                if var_name == 'date_components':
                    v = fid.createVariable(var_name, np.int16, ('n_obs', 'idate_comp'), **comp_args)
                    v[:] = var_value
                else:
                    v = fid.createVariable(var_name, var_value.dtype, ('n_obs',), **comp_args)
                    v[:] = var_value

    def Validation_Jena_towers(self, stage):
        point_op_file   = os.path.join(self.outputdir, 'point', 'point_output.nc4')
        point_ip_file   = os.path.join(self.rcf.get('output.point.input.dir'), 'point_input.nc4')

        for site in ['zotto', 'atto']:
            mismatch_file = os.path.join(self.outputdir, 'jena_%s_obs_%s.nc'%(site, stage))
            data_dict = {}
            base_site_id = self.rcf.get('%s.co2.site_id.offset'%site, 'int')

            with my_Dataset(point_ip_file, 'r') as ip_fid, my_Dataset(point_op_file, 'r') as op_fid:
                for offset in range(1,10):
                    site_id = base_site_id + offset
                    level = 'level_%02i'%offset
                    data_dict[level] = defaultdict(list)

                    for region, region_data in op_fid.groups.items():
                        tracer_data = region_data.groups['CO2']

                        idx = tracer_data.variables['station_id'][:] == site_id # choose measurements for this site
                        if not np.any(idx):
                            continue

                        input_idx = tracer_data.variables['id'][:][idx] - 1

                        data_dict[level]['model_mix'].extend(tracer_data['mixing_ratio'][:][idx])
                        data_dict[level]['model_err'].extend(tracer_data['mixing_ratio_sigma'][:][idx])

                        data_dict[level]['obs_mix'].extend(ip_fid.groups['CO2'].variables['mixing_ratio'][:][input_idx])
                        data_dict[level]['obs_err'].extend(ip_fid.groups['CO2'].variables['mixing_ratio_error'][:][input_idx])
                        data_dict[level]['date_components'].extend(ip_fid.groups['CO2'].variables['date_components'][:][input_idx])
                        data_dict[level]['lat'].extend(ip_fid.groups['CO2'].variables['lat'][:][input_idx])
                        data_dict[level]['lon'].extend(ip_fid.groups['CO2'].variables['lon'][:][input_idx])
                        data_dict[level]['alt'].extend(ip_fid.groups['CO2'].variables['alt'][:][input_idx])

            for level in data_dict.keys():
                if len(data_dict[level]['model_mix']) == 0:
                    data_dict.pop(level)
                else:
                    utc_times = np.array([datetime(*d) for d in data_dict[level]['date_components']])
                    sort_order = np.argsort(utc_times)
                    for k,v in data_dict[level].items():
                        data_dict[level][k] = np.array(v)[sort_order]

            comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}
            with my_Dataset(mismatch_file, 'w') as fid:
                fid.createDimension('idate_comp', 6)
                for level in sorted(data_dict.keys()):
                    level_data = data_dict[level]
                    gid = fid.createGroup(level)
                    gid.createDimension('n_obs', len(level_data['lat']))

                    for var_name, var_value in level_data.items():
                        if var_name == 'date_components':
                            v = gid.createVariable(var_name, np.int16, ('n_obs', 'idate_comp'), **comp_args)
                            v[:] = var_value
                        else:
                            v = gid.createVariable(var_name, var_value.dtype, ('n_obs',), **comp_args)
                            v[:] = var_value

    def Validation_JR_Stations(self, stage):
        point_op_file   = os.path.join(self.outputdir, 'point', 'point_output.nc4')
        point_ip_file   = os.path.join(self.rcf.get('output.point.input.dir'), 'point_input.nc4')
        mismatch_file   = os.path.join(self.outputdir, 'jr_station_obs_%s.nc'%stage)

        instruments = self.rcf.get('jr_station.co2.instruments').split()
        data_dict = {}

        for instr in instruments:
            sites = self.rcf.get('jr_station.%s.sites'%instr).split()
            for site_code in sites:
                site = '%s_%s'%(instr, site_code)
                site_id = self.rcf.get('jr_station.%s.%s.site_id'%(instr, site_code), 'int')
                data_dict[site] = defaultdict(list)

                with my_Dataset(point_ip_file, 'r') as ip_fid, my_Dataset(point_op_file, 'r') as op_fid:
                    for region, region_data in op_fid.groups.items():
                        tracer_data = region_data.groups['CO2']

                        idx = tracer_data.variables['station_id'][:] == site_id # choose measurements for this instrument and platform
                        if not np.any(idx):
                            continue

                        input_idx = tracer_data.variables['id'][:][idx] - 1

                        data_dict[site]['model_mix'].extend(tracer_data['mixing_ratio'][:][idx])
                        data_dict[site]['model_err'].extend(tracer_data['mixing_ratio_sigma'][:][idx])

                        data_dict[site]['obs_mix'].extend(ip_fid.groups['CO2'].variables['mixing_ratio'][:][input_idx])
                        data_dict[site]['obs_err'].extend(ip_fid.groups['CO2'].variables['mixing_ratio_error'][:][input_idx])
                        data_dict[site]['date_components'].extend(ip_fid.groups['CO2'].variables['date_components'][:][input_idx])
                        data_dict[site]['lat'].extend(ip_fid.groups['CO2'].variables['lat'][:][input_idx])
                        data_dict[site]['lon'].extend(ip_fid.groups['CO2'].variables['lon'][:][input_idx])
                        data_dict[site]['alt'].extend(ip_fid.groups['CO2'].variables['alt'][:][input_idx])

        for site in data_dict.keys():
            if len(data_dict[site]['model_mix']) == 0:
                data_dict.pop(site)
            else:
                utc_times = np.array([datetime(*d) for d in data_dict[site]['date_components']])
                sort_order = np.argsort(utc_times)
                for k,v in data_dict[site].items():
                    data_dict[site][k] = np.array(v)[sort_order]

        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}
        with my_Dataset(mismatch_file, 'w') as fid:
            fid.createDimension('idate_comp', 6)
            for site, site_data in data_dict.items():
                gid = fid.createGroup(site)
                gid.createDimension('n_obs', len(site_data['lat']))

                for var_name, var_value in site_data.items():
                    if var_name == 'date_components':
                        v = gid.createVariable(var_name, np.int16, ('n_obs', 'idate_comp'), **comp_args)
                        v[:] = var_value
                    else:
                        v = gid.createVariable(var_name, var_value.dtype, ('n_obs',), **comp_args)
                        v[:] = var_value

    def ValidationACT_NA(self, stage):
        point_op_file   = os.path.join(self.outputdir, 'point', 'point_output.nc4')
        point_ip_file   = os.path.join(self.rcf.get('output.point.input.dir'), 'point_input.nc4')
        mismatch_file   = os.path.join(self.outputdir, 'act_obs_%s.nc'%stage)

        act_instruments = self.rcf.get('act_na.co2.instruments').split()
        act_aircrafts = self.rcf.get('act_na.co2.aircrafts').split()
        data_dict = {}

        for instr in act_instruments:
            for craft in act_aircrafts:
                site = '%s_%s'%(instr, craft)
                data_dict[site] = defaultdict(list)
                site_id = self.rcf.get('act_na.%s.%s.site_id'%(instr, craft), 'int')

                with my_Dataset(point_ip_file, 'r') as ip_fid, my_Dataset(point_op_file, 'r') as op_fid:
                    for region, region_data in op_fid.groups.items():
                        tracer_data = region_data.groups['CO2']

                        idx = tracer_data.variables['station_id'][:] == site_id # choose measurements for this instrument and platform
                        if not np.any(idx):
                            continue

                        input_idx = tracer_data.variables['id'][:][idx] - 1

                        data_dict[site]['model_mix'].extend(tracer_data['mixing_ratio'][:][idx])
                        data_dict[site]['model_err'].extend(tracer_data['mixing_ratio_sigma'][:][idx])

                        data_dict[site]['obs_mix'].extend(ip_fid.groups['CO2'].variables['mixing_ratio'][:][input_idx])
                        data_dict[site]['obs_err'].extend(ip_fid.groups['CO2'].variables['mixing_ratio_error'][:][input_idx])
                        data_dict[site]['date_components'].extend(ip_fid.groups['CO2'].variables['date_components'][:][input_idx])
                        data_dict[site]['lat'].extend(ip_fid.groups['CO2'].variables['lat'][:][input_idx])
                        data_dict[site]['lon'].extend(ip_fid.groups['CO2'].variables['lon'][:][input_idx])
                        data_dict[site]['alt'].extend(ip_fid.groups['CO2'].variables['alt'][:][input_idx])

        for site in data_dict.keys():
            if len(data_dict[site]['model_mix']) == 0:
                data_dict.pop(site)
            else:
                utc_times = np.array([datetime(*d) for d in data_dict[site]['date_components']])
                sort_order = np.argsort(utc_times)
                for k,v in data_dict[site].items():
                    data_dict[site][k] = np.array(v)[sort_order]

        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}
        with my_Dataset(mismatch_file, 'w') as fid:
            fid.createDimension('idate_comp', 6)
            for site, site_data in data_dict.items():
                gid = fid.createGroup(site)
                gid.createDimension('n_obs', len(site_data['lat']))

                for var_name, var_value in site_data.items():
                    if var_name == 'date_components':
                        v = gid.createVariable(var_name, np.int16, ('n_obs', 'idate_comp'), **comp_args)
                        v[:] = var_value
                    else:
                        v = gid.createVariable(var_name, var_value.dtype, ('n_obs',), **comp_args)
                        v[:] = var_value

    def ValidationIPEN(self, stage):
        point_op_file   = os.path.join(self.outputdir, 'point', 'point_output.nc4')
        point_ip_file   = os.path.join(self.rcf.get('output.point.input.dir'), 'point_input.nc4')
        mismatch_file   = os.path.join(self.outputdir, 'ipen_obs_%s.nc'%stage)

        ipen_sites = self.rcf.get('ipen.co2.sites').split()
        data_dict = {}

        for site in ipen_sites:
            data_dict[site] = defaultdict(list)
            site_id = self.rcf.get('ipen.co2.%s.site_id'%site, 'int')

            with my_Dataset(point_ip_file, 'r') as ip_fid, my_Dataset(point_op_file, 'r') as op_fid:
                for region, region_data in op_fid.groups.items():
                    tracer_data = region_data.groups['CO2']

                    idx = tracer_data.variables['station_id'][:] == site_id # choose measurements for this site
                    if not np.any(idx):
                        continue

                    input_idx = tracer_data.variables['id'][:][idx] - 1

                    data_dict[site]['model_mix'].extend(tracer_data['mixing_ratio'][:][idx])
                    data_dict[site]['model_err'].extend(tracer_data['mixing_ratio_sigma'][:][idx])

                    data_dict[site]['obs_mix'].extend(ip_fid.groups['CO2'].variables['mixing_ratio'][:][input_idx])
                    data_dict[site]['obs_err'].extend(ip_fid.groups['CO2'].variables['mixing_ratio_error'][:][input_idx])
                    data_dict[site]['date_components'].extend(ip_fid.groups['CO2'].variables['date_components'][:][input_idx])
                    data_dict[site]['lat'].extend(ip_fid.groups['CO2'].variables['lat'][:][input_idx])
                    data_dict[site]['lon'].extend(ip_fid.groups['CO2'].variables['lon'][:][input_idx])
                    data_dict[site]['alt'].extend(ip_fid.groups['CO2'].variables['alt'][:][input_idx])

        for site in ipen_sites:
            if len(data_dict[site]['model_mix']) == 0:
                data_dict.pop(site)
            else:
                utc_times = np.array([datetime(*d) for d in data_dict[site]['date_components']])
                sort_order = np.argsort(utc_times)
                for k,v in data_dict[site].items():
                    data_dict[site][k] = np.array(v)[sort_order]

        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}
        with my_Dataset(mismatch_file, 'w') as fid:
            fid.createDimension('idate_comp', 6)
            for site, site_data in data_dict.items():
                gid = fid.createGroup(site)
                gid.createDimension('n_obs', len(site_data['lat']))

                for var_name, var_value in site_data.items():
                    if var_name == 'date_components':
                        v = gid.createVariable(var_name, np.int16, ('n_obs', 'idate_comp'), **comp_args)
                        v[:] = var_value
                    else:
                        v = gid.createVariable(var_name, var_value.dtype, ('n_obs',), **comp_args)
                        v[:] = var_value

    def ValidationObspack(self, instrument, stage):
        # instrument is, e.g., 'ascends' or 'attrex', and stage is 'apri' or 'apos'
        point_op_file   = os.path.join(self.outputdir, 'point', 'point_output.nc4')
        point_ip_file   = os.path.join(self.rcf.get('output.point.input.dir'), 'point_input.nc4')
        obspack_file    = self.rcf.get('%s.co2.obspack.filename'%instrument)
        mismatch_file   = os.path.join(self.outputdir, '%s_obs_%s.nc'%(instrument, stage))
        site_id         = self.rcf.get('%s.co2.site_id'%instrument, 'int')
        extra_vars      = self.rcf.get('%s.co2.extra.variables'%instrument, default='').split()

        data_dict = defaultdict(list)
        with my_Dataset(point_ip_file, 'r') as ip_fid, my_Dataset(point_op_file, 'r') as op_fid, my_Dataset(obspack_file, 'r') as ob_fid:
            for region, region_data in op_fid.groups.items():
                tracer_data = region_data.groups['CO2']
                idx = tracer_data.variables['station_id'][:] == site_id # choose measurements for this campaign
                input_idx = tracer_data.variables['id'][:][idx] - 1

                data_dict['model_mix'].extend(tracer_data['mixing_ratio'][:][idx])
                data_dict['model_err'].extend(tracer_data['mixing_ratio_sigma'][:][idx])

                data_dict['obs_mix'].extend(ip_fid.groups['CO2'].variables['mixing_ratio'][:][input_idx])
                data_dict['obs_err'].extend(ip_fid.groups['CO2'].variables['mixing_ratio_error'][:][input_idx])
                data_dict['date_components'].extend(ip_fid.groups['CO2'].variables['date_components'][:][input_idx])
                data_dict['lat'].extend(ip_fid.groups['CO2'].variables['lat'][:][input_idx])
                data_dict['lon'].extend(ip_fid.groups['CO2'].variables['lon'][:][input_idx])
                data_dict['alt'].extend(ip_fid.groups['CO2'].variables['alt'][:][input_idx])
                data_dict['obspack_id'].extend(ip_fid.groups['CO2'].variables['obspack_id'][:][input_idx])

                obspack_id = ip_fid.groups['CO2'].variables['obspack_id'][:][input_idx]
                orig_obspack_id = ob_fid.variables['obspack_id'][:]
                # find the indices of orig_obspack_id that correspond to obspack_id
                sorter = np.argsort(orig_obspack_id)
                obs_idx = sorter[np.searchsorted(orig_obspack_id, obspack_id, sorter=sorter)]
                if not np.all(orig_obspack_id[obs_idx] == obspack_id):
                    raise RuntimeError('Could not match all obspack ids in %s to indices in %s'%(point_ip_file, obspack_file))

                for var_name in extra_vars:
                    # sometimes some variables are stored as character arrays in the obspack file, even though they are integers
                    obspack_var = ob_fid.variables[var_name][:][obs_idx]
                    if obspack_var.dtype.char == 'S':
                        obspack_var = chartostring(obspack_var)
                        try:
                            obspack_var = obspack_var.astype(np.int32)
                        except ValueError:
                            pass
                    data_dict[var_name].extend(obspack_var)

        utc_times = np.array([datetime(*d) for d in data_dict['date_components']])
        sort_order = np.argsort(utc_times)
        for k,v in data_dict.items():
            data_dict[k] = np.array(v)[sort_order]

        # We need to figure out how many of the variables are strings, and what their max lengths are
        string_vars = {}
        for k,v in data_dict.items():
            if v.dtype.char == 'S':
                max_len = max([len(s) for s in v])
                fmt_string = 'S%i'%max_len
                data_dict[k] = stringtochar(np.array(v, fmt_string))
                string_vars[k] = max_len

        comp_args = {'zlib': True, 'complevel': 1, 'shuffle': True}
        with my_Dataset(mismatch_file, 'w') as fid:
            fid.createDimension('n_obs', len(data_dict['lat']))
            fid.createDimension('idate_comp', 6)

            for k, v in string_vars.items():
                dim_name = 'string_%i_chars'%v
                if not dim_name in fid.dimensions:
                    fid.createDimension(dim_name, v)

            for var_name, var_value in data_dict.items():
                if var_name in string_vars:
                    v = fid.createVariable(var_name, 'S1', ('n_obs', 'string_%i_chars'%string_vars[var_name]), **comp_args)
                    v[:] = var_value
                elif var_name == 'date_components':
                    v = fid.createVariable(var_name, np.int16, ('n_obs', 'idate_comp'), **comp_args)
                    v[:] = var_value
                else:
                    v = fid.createVariable(var_name, var_value.dtype, ('n_obs',), **comp_args)
                    v[:] = var_value

            setattr(fid, 'obspack_file', os.path.basename(obspack_file))
