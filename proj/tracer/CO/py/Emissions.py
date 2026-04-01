#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import re, os.path, shutil, rc
from dateutil.relativedelta import relativedelta
import calendar, string
import numpy as np
from Utilities import checkDir
from datetime import datetime, timedelta
from collections import defaultdict, OrderedDict
import h5py
from tm5_utils import redistrib_flux

from Emissions_base import Emissions
from helper_functions import my_Dataset

class CO_Emissions(Emissions):
    """
    Maarten's CO emission class, modified to my class hierarchy
    """
    def __init__(self, *args, **kwargs):
        super(CO_Emissions, self).__init__(*args, **kwargs)
        # For combining GFED emissions with other emissions, we need to add a global 0.5x0.5 grid to self.lat_grid and self.lon_grid
        # For GFED4, a global 0.25x0.25 grid may also be needed
        self.lat_grid['glb050x050'] = np.linspace(-90.,90.,360+1)
        self.lon_grid['glb050x050'] = np.linspace(-180.,180.,720+1)
        self.lat_grid['glb025x025'] = np.linspace(-90.,90.,720+1)
        self.lon_grid['glb025x025'] = np.linspace(-180.,180.,1440+1)
        self.tracer = 'CO'

        bb_time_factor = self.rcf.get('%s.emission.bb.time_factor'%self.tracer, default='None')
        if bb_time_factor == 'hodzic2007':
            tf_bb_diurnal = self.BB_diurnal_timefactors()   # %/hour: sum = 100%
            tf_bb_diurnal = np.array(tf_bb_diurnal)
            tf_bb_diurnal /= tf_bb_diurnal.sum()
            print('tf_bb_diurnal (fraction/hour):', tf_bb_diurnal)
            self.tf_bb_diurnal = tf_bb_diurnal
        elif bb_time_factor == 'None':
            self.tf_bb_diurnal = None
        else:
            print("Warning: time factor not found: ", bb_time_factor)
            print("Set to None")
            self.tf_bb_diurnal = None
        self.output_dir = os.path.dirname(self.emission_file_name)
        # Factor to convert from moles CO to Kg CO
        self.MolarMass = (12.01115 + 15.9994)/1000.0
        self.MolarMass_air = 28.94/1000.0

    def readGFED4Partitioning(self, fid, part_node):
        part_dict = dict.fromkeys(self.gfed4_emis_factors.keys())
        for part in part_dict.keys():
            node_name = os.path.join(part_node, part)
            part_dict[part] = np.flipud(fid.getNode(node_name).read().astype(np.float64))
        # make sure that the total across all partitions is either zero or one
        tot_arr = np.zeros_like(list(part_dict.values())[0])
        for part in part_dict.values():
            tot_arr += part
        # If the total is zero, do not divide by that, divide by 1 instead
        tot_arr = np.where(tot_arr < 1.0E-3, 1.0, tot_arr)
        for categ, part in part_dict.items():
            part_dict[categ] = part/tot_arr
        return part_dict

    def EDGARv4(self, ts, te, region):
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        with my_Dataset(os.path.join(self.dirStub,'EDGAR4_CO_1x1_total.nc'),'r') as fid:
            ff_emissions = fid.variables['ANT_CO'][:].astype(np.float64) # Kg CO/grid cell/sec

        ip_lats = np.linspace(-90., 90., 181)
        ip_lons = np.linspace(-180., 180., 361)
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,ff_emissions/self.dS_m2[(180,360)],False) # in Kg CO/gridbox/sec
        return return_arr

    def EDGARv42(self, ts, te, region):
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        file_name = os.path.join(self.dirStub, 'EDGARv4.2', 'EDGARv4.2_anthro_CO_1970-2008_24897.nc')
        with my_Dataset(file_name, 'r') as fid:
            # The time axis is yearly, with 1970 as year 1
            ov_dict = self.makeOverlap(ts, te, 'year')
            emis = np.zeros((360,720), np.float64)
            for year, frac in ov_dict.items():
                year_index = year-1970
                # EDGAVv4.2 emissions put the S Pole at the top, so we need to flip them
                emis += frac * np.flipud(fid.variables['EDGARv4'][year_index,:,:].astype(np.float64)) # Kg CO/m^2/sec
        # convert to per gridcell emission and regrid for region
        ip_lats = np.linspace(-90., 90., 361)
        ip_lons = np.linspace(-180., 180., 721)
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # now in Kg CO/grid cell/sec
        return return_arr

    def MACCity(self, ts, te, region):
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        file_name = self.rcf.get("CO.emission.MACCity.file")
        with my_Dataset(file_name, 'r') as fid:
            # The time axis is monthly, from 2000 to 2020 (inclusive)
            ov_dict = self.makeOverlap(ts, te, 'month')
            emis = np.zeros((360,720), np.float64)
            for (year, month), frac in ov_dict.items():
                month_index = 12*(year-2000) + (month-1)
                # MACCity emissions put the S Pole at the top, so we need to flip them
                emis += frac * np.flipud(fid.variables['MACCity'][month_index,:,:].astype(np.float64)) # Kg CO/m^2/sec
        # convert to per gridcell emission and regrid for the region
        ip_lats = np.linspace(-90., 90., 361)
        ip_lons = np.linspace(-180., 180., 721)
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg CO/gridbox/sec
        return return_arr

    def Anthropogenic(self, ts, te, region):
        if self.antVersion == 'EDGAR4':
            return_arr = self.EDGARv4(ts, te, region)
        elif self.antVersion == 'MACCity':
            return_arr = self.MACCity(ts, te, region)
        elif self.antVersion == 'EDGAR4.2':
            return_arr = self.EDGARv42(ts, te, region)
        else:
            sys.stderr.write('Anthropogenic version %s not known\n'%self.antVersion)
            raise KeyError

        # Maarten keeps saying that the anthropogenic emission is too low in all inventories, so as an experiment
        # we scale it by a certain factor, to see how sensitive measurements are to this scaling.
        anthro_scale_factor = self.rcf.get('CO.anthropogenic.scale.factor', 'float', default=1.0)

        return anthro_scale_factor * return_arr # Kg CO/grid cell/second

    def AnthropogenicError(self, ts, te, region):
        # The error in the anthropogenic emission could (or should) be proportional to the spread between GFED4.2 and MACCity
        ff_unc_avg = self.rcf.get('CO.anthropogenic.unc.factor.avg', 'float')
        ff_unc_dif = self.rcf.get('CO.anthropogenic.unc.factor.diff', 'float')
        edgar = self.EDGARv42(ts, te, region)
        maccity = self.MACCity(ts, te, region)
        emis_unc = np.fmax(ff_unc_avg*0.5*(edgar+maccity), ff_unc_dif*abs(edgar-maccity))
        return emis_unc

    def GFED41s_3hourly(self, ts, region):
        if not 'gfed4_emis_factors' in dir(self):
            self.gfed4_emis_factors = {}
        if not 'gfed4_cur_ym' in dir(self):
            self.gfed4_cur_ym = None

        if len(self.gfed4_emis_factors.keys()) == 0:
            file_name = self.rcf.get('GFED41s.CO.emission_factors')
            subs_types = [s.strip() for s in self.rcf.get('GFED41s.CO.subs_types').split()]
            self.parseGFED4EmisFactors(file_name, subs_types) # grams CO/Kg dry matter

        total_emis = 0.0
        gfed_file = ts.strftime(self.rcf.get('GFED41s.CO.dry_matter.file'))
        with h5py.File(gfed_file, 'r') as fid:
            dm_var = ts.strftime('/emissions/%m/DM')
            day_frac_var = ts.strftime('/emissions/%m/daily_fraction/day_%-d')
            hr_idx = ts.hour//3
            utc_start_hr = 3*(ts.hour//3)
            utc_end_hr = utc_start_hr + 3
            hr_frac_var = os.path.join(ts.strftime('/emissions/%m/diurnal_cycle'), 'UTC_%i-%ih'%(utc_start_hr, utc_end_hr))
            for source in self.gfed4_emis_factors.keys():
                part_var = os.path.join(ts.strftime('/emissions/%m/partitioning'), 'DM_%s'%source)
                source_contrib = fid[dm_var][:] * fid[day_frac_var][:] * fid[hr_frac_var][:] * fid[part_var][:] * self.gfed4_emis_factors[source]
                # gCO/m^2/3hr  = Kg DM/m^2/month  frac. on this day      frac. in 3hr window   frac. from source  g CO/Kg DM
                total_emis = total_emis + source_contrib

        total_emis = total_emis/10800.0/1000.0 # Kg CO/m^2/sec
        # GFED grid cells start at the north pole, so flip
        total_emis = np.flipud(total_emis)

        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def GFED41s(self, ts, te, region):
        if not 'gfed4_emis_factors' in dir(self):
            self.gfed4_emis_factors = {}
        if not 'gfed4_cur_ym' in dir(self):
            self.gfed4_cur_ym = None

        if len(self.gfed4_emis_factors.keys()) == 0:
            file_name = self.rcf.get('GFED41s.CO.emission_factors')
            subs_types = [s.strip() for s in self.rcf.get('GFED41s.CO.subs_types').split()]
            self.parseGFED4EmisFactors(file_name, subs_types) # grams CO/Kg dry matter

        total_emis = 0.0
        cur_time = ts
        num_days = 0.0
        while cur_time < te:
            gfed_file = cur_time.strftime(self.rcf.get('GFED41s.CO.dry_matter.file'))
            with h5py.File(gfed_file, 'r') as fid:
                dm_var = cur_time.strftime('/emissions/%m/DM')
                day_frac_var = cur_time.strftime('/emissions/%m/daily_fraction/day_%-d')
                for source in self.gfed4_emis_factors.keys():
                    part_var = cur_time.strftime('/emissions/%m/partitioning/') + 'DM_%s'%source # this is the fraction of the dry matter for this month from this fire type
                    source_contrib = fid[dm_var][:] * fid[day_frac_var][:] * fid[part_var][:] * self.gfed4_emis_factors[source]
                    # gCO/m^2/day  = Kg DM/m^2/month  frac. on this day      frac. from source  g CO/Kg DM
                    total_emis = total_emis + source_contrib
            num_days += 1.0
            cur_time += timedelta(days=1)

        total_emis = total_emis/num_days/86400.0/1000.0 # Kg CO/m^2/sec
        # GFED grid cells start at the north pole, so flip
        total_emis = np.flipud(total_emis)

        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def BiomassBurning_GFED4(self, ts, te, region):
        """
        GFED4 emissions are not specified like GFED3 emissions. The GFED4 emissions consist of
        (a) GFED4_emissions_BETA_YYYY.hdf5, which contains the dry matter burnt per 0.25x0.25 grid box in g DM/m^2/month,
            for each month. The files also apparently contain burnt carbon, but we should not use those (it seems).
        (b) The partitioning of the burnt dry matter into categories DEFO, BORF, AGRI, TEMF, GRAS, PEAT and DEGR. These are
            mass fractions which sum up to 1 or 0 for each pixel.
        (c) For each species (including CO), an emission factor for each of the above categories, giving grams of the species
            emitted per Kg of dry matter burned.
        """
        if not 'gfed4_emis_factors' in dir(self):
            self.gfed4_emis_factors = {}
        if not 'gfed4_cur_ym' in dir(self):
            self.gfed4_cur_ym = None

        if len(self.gfed4_emis_factors.keys()) == 0:
            file_name = self.rcf.get('GFED4.CO.emission_factors')
            subs_types = [s.strip() for s in self.rcf.get('GFED4.CO.subs_types').split()]
            self.parseGFED4EmisFactors(file_name, subs_types) # grams CO/Kg dry matter

        array_dict = {}
        cur_time = ts
        while cur_time < te:
            if (cur_time.year, cur_time.month) != self.gfed4_cur_ym:
                month_file = cur_time.strftime(self.GFED4_DM_file)
                fid = openFile(month_file, 'r')
                node_name = cur_time.strftime('/fire/DM/%m/DM_emissions')
                dry_matter = np.flipud(fid.getNode(node_name).read())/1000.0 # 720x1440 array, Kg DM/m^2/month
                node_name = cur_time.strftime('/fire/DM/partitioning/%m')
                part_dict = self.readGFED4Partitioning(fid, node_name) # contains fraction per category, 720x1440
                fid.close()
                self.month_emis = 0.0
                for category, ef in self.gfed4_emis_factors.items():
                    self.month_emis = self.month_emis + dry_matter * part_dict[category] * ef # grams CO/m^2/month
                num_days_in_month = calendar.monthrange(cur_time.year, cur_time.month)[1]
                self.month_emis = self.month_emis/num_days_in_month/1000.0
                self.gfed4_cur_ym = (cur_time.year, cur_time.month)
            # at this point, self.month_emis is in Kg CO/m^2/day
            array_dict[cur_time] = self.month_emis
            cur_time += timedelta(days=1)

        total_emis = np.zeros(self.month_emis.shape, np.float64)
        for emis in array_dict.values():
            total_emis += emis
        # total_emis is now the total Kg CO/m^2
        num_secs = te-ts
        num_secs = num_secs.days * 86400.0 + num_secs.seconds
        total_emis = total_emis/num_secs # now in Kg CO/m^2/second
        del array_dict

        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def BiomassBurning_hybrid(self, ts, te, region):
        """
        When using nonlinear emissions, pixels with zero emission pose a problem because if a pixel has zero emission, then
        it will never get a non-zero emission, irrespective of the error setting. So in this routine, we calculate the average
        emission from a host of priors.
        """
        # What are the routines which need to be averaged to create prior emissions?
        emis_routines = [s.strip() for s in self.rcf.get('CO.emission.bb.priors').split(',')]
        nlat = len(self.lat_grid[region]) - 1
        nlon = len(self.lon_grid[region]) - 1
        ret_emis = np.zeros((nlat, nlon), np.float64)
        num_emis = 0.0
        for routine in emis_routines:
            bb_emis_method = getattr(self, routine)
            ret_emis += bb_emis_method(ts, te, region)
            num_emis += 1.0
        ret_emis /= num_emis
        return ret_emis

    def BiomassBurning_GFED(self, ts, te, region):
        """
        Return the biomass burning emission between ts and te, in units
        of (kg CO/gridbox/second), over a 1x1 grid, from GFED 3.1.
        """
        month_file_patt = self.rcf.get('CO.emission.gfed3.monthly.file')
        day_file_patt = self.rcf.get('CO.emission.gfed3.daily.file')
        array_dict = {}
        cur_time = ts
        num_secs = 0.0
        # I used to use the variables self.monthly_fire_file and self.month_emis, but that creates conflict with
        # BiomassBurning_hybrid_3hourly, since it also wants to use those. So just ensure that during a single
        # invocation of this method, the monthly file is not read multiple times.
        init_ym_tuple = (-999, -99)
        while cur_time < te:
            ym_tuple = (cur_time.year, cur_time.month)
            if ym_tuple != init_ym_tuple:
                # monthly emission needs to be read in
                month_file = cur_time.strftime(month_file_patt)
                month_emis = 1.0E-3 * np.flipud(np.loadtxt(month_file))
                # month_emis in the file has units g CO/m^2/month, month_emis is in Kg CO/m^2/month
                init_ym_tuple = ym_tuple

            day_file = cur_time.strftime(day_file_patt)
            with my_Dataset(day_file,'r') as fid:
                frac_emis = fid.variables['Fraction_of_Emissions'][:] # Over one month, frac_emis sums up to 1.0
                # get rid of values over non-GFED areas
                data_source = fid.variables['DataSources'][:]
                frac_emis[data_source < 0.5] = 0.0
                # and get rid of invalid pixels, which should contain -999.0
                frac_emis[frac_emis < -1.0] = 0.0
            if np.any(frac_emis < -0.1):
                print('%s has negative values for GFED pixels'%day_file)
                raise

            day_emis = month_emis * frac_emis # emission in Kg CO/m^2/day, for this day
            array_dict[cur_time] = day_emis
            cur_time = cur_time + timedelta(days=1)
            num_secs = num_secs + 86400.0

        lats, lons = day_emis.shape
        total_emis = np.zeros((lats,lons), np.float64)
        for emis in array_dict.values():
            total_emis = total_emis + emis
        # total_emis is in Kg CO/m^2 over the entire period (ts, te)
        total_emis = total_emis / num_secs
        # now total_emis is in Kg CO/m^2/sec
        del array_dict

        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def BiomassBurning_AKFED(self, ts, te, region, input_array):
        # The new AKFED emissions are defined within (58N, 71.5N) and (168.5W, 102W). This crosses our aka100x100 region boundary,
        # so we need to write a new routine.
        cur_time = ts
        num_days = 0.0
        akfed_relevant = False
        akfed_total = 0.0

        if 'yearly_akfed_file' not in dir(self):
            self.yearly_akfed_file = None
        if 'akfed_total_CO' not in dir(self):
            self.akfed_total_CO = dict.fromkeys(self.zoom_regions_names, 0.0)

        akfed_fire_file = self.rcf.get('AKFED.CO.burned_area.file')

        while cur_time < te:
            year_file = cur_time.strftime(akfed_fire_file)
            if year_file != self.yearly_akfed_file:
                with my_Dataset(year_file, 'r') as fid:
                    self.akfed_emis = fid.variables['CO_%04i'%cur_time.year][:] # WARNING: for any given day, need to do np.flipud(transpose())
                    # filter those for negative emissions, which are invalid entries
                    self.akfed_emis = np.maximum(self.akfed_emis, 0.0)
                    self.akfed_doy = fid.variables['DOY'][:]
                    nlat = len(fid.dimensions['row'])
                    nlon = len(fid.dimensions['col'])
                    lat_min = fid.variables['lat'][:].min() - 0.25
                    lat_max = fid.variables['lat'][:].max() + 0.25
                    lon_min = fid.variables['lon'][:].min() - 0.25
                    lon_max = fid.variables['lon'][:].max() + 0.25
                    self.akfed_lats = np.linspace(lat_min, lat_max, nlat+1)
                    self.akfed_lons = np.linspace(lon_min, lon_max, nlon+1)
                    self.akfed_dS = self.diffArea(lat_min, lat_max, nlat, lon_min, lon_max, nlon)
                    add_totals_to_file = 'CO_total_emis' not in fid.variables.keys()

                if add_totals_to_file:
                    ndays = self.akfed_emis.shape[0]
                    akfed_daily_totals = np.zeros(ndays, np.float64)
                    for iday in range(ndays):
                        akfed_daily_totals[iday] = self.MolarMass * (np.flipud(self.akfed_emis[iday].T) * self.akfed_dS).sum()

                    with my_Dataset(year_file, 'a') as fid:
                        v = fid.createVariable('CO_total_emis', np.float64, ('day',))
                        v[:] = akfed_daily_totals
                        v.comment = 'Total CO emission over the AKFED domain for each day'
                        v.unit = 'Kg CO/day'
                        v.total = '%.8f Tg CO'%(1.0E-9 * akfed_daily_totals.sum())

                self.yearly_akfed_file = year_file

            cur_doy = cur_time.timetuple().tm_yday

            if self.akfed_doy.min() <= cur_doy <= self.akfed_doy.max():
                day_idx = self.akfed_doy.searchsorted(cur_doy)
                day_emis = np.flipud(self.akfed_emis[day_idx].T) # moles CO/m^2/day
                day_emis = self.MolarMass * day_emis # Kg CO/m^2/day
                akfed_total = akfed_total + day_emis
                akfed_relevant = True

            cur_time += timedelta(days=1)
            num_days += 1.0

        if not akfed_relevant:
            return input_array

        # akfed_total now contains the total CO emission in Kg CO/m^2 over (ts, te)
        # Swap out the portion of the input array covered by self.akfed_lats and self.akfed_lons
        # First, we need to convert the input array to 0.5 x 0.5 degrees
        nlat_ip = len(self.lat_grid[region])-1
        nlon_ip = len(self.lon_grid[region])-1
        ip_area = self.diffArea(self.lat_grid[region].min(), self.lat_grid[region].max(), nlat_ip, \
            self.lon_grid[region].min(), self.lon_grid[region].max(), nlon_ip)
        ip_per_area = input_array/ip_area # Kg CO/m^2/sec
        op_lats = np.arange(-90., 90.+0.1, 0.5)
        op_lons = np.arange(-180., 180.+0.1, 0.5)
        ip_half_by_half = redistrib_flux.regrid_fluxes(self.lat_grid[region], self.lon_grid[region], op_lats, op_lons, ip_per_area, True)
        # ip_half_by_half is now the input array, over a 0.5x0.5 global grid, in units of Kg CO/m^2/sec

        min_lat_idx = op_lats.searchsorted(self.akfed_lats[0]-0.00001)
        max_lat_idx = op_lats.searchsorted(self.akfed_lats[-1]-0.00001)
        min_lon_idx = op_lons.searchsorted(self.akfed_lons[0]-0.00001)
        max_lon_idx = op_lons.searchsorted(self.akfed_lons[-1]-0.00001)
        akfed_per_sec = akfed_total/(te-ts).total_seconds() # Kg CO/m^2/sec
        ip_half_by_half[min_lat_idx:max_lat_idx, min_lon_idx:max_lon_idx] = akfed_per_sec

        # Now coarsen to the region definition
        output_array = redistrib_flux.regrid_flux_submul(op_lats, op_lons, self.lat_grid[region], self.lon_grid[region], \
            ip_half_by_half, False) # now in Kg CO/grid cell/sec

        # Print the total emission being put in for the sake of diagnostics
        if self.akfed_lats[0] < self.lat_grid[region][0]:
            min_lat_idx = self.akfed_lats.searchsorted(self.lat_grid[region][0] - 0.00001)
        else:
            min_lat_idx = 0
        if self.akfed_lats[-1] > self.lat_grid[region][-1]:
            max_lat_idx = self.akfed_lats.searchsorted(self.lat_grid[region][-1] - 0.00001)
        else:
            max_lat_idx = len(self.akfed_lats)-1
        if self.akfed_lons[0] < self.lon_grid[region][0]:
            min_lon_idx = self.akfed_lons.searchsorted(self.lon_grid[region][0] - 0.00001)
        else:
            min_lon_idx = 0
        if self.akfed_lons[-1] > self.lon_grid[region][-1]:
            max_lon_idx = self.akfed_lons.searchsorted(self.lon_grid[region][-1] - 0.00001)
        else:
            max_lon_idx = len(self.akfed_lons)-1
        total_CO = np.sum((self.akfed_dS*akfed_total)[min_lat_idx:max_lat_idx, min_lon_idx:max_lon_idx]) / 1.0E9 # Tg CO over time period
        self.akfed_total_CO[region] += total_CO

        return output_array

    def FINN_daily(self, ts, region):
        finn_fire_file = self.rcf.get('FINN.CO.emission.file')
        if 'yearly_fire_file' not in dir(self):
            self.yearly_fire_file = None

        year_file = ts.strftime(finn_fire_file)
        if year_file != self.yearly_fire_file:
            with my_Dataset(year_file, 'r') as fid:
                self.year_emis = np.roll(fid.variables['fire'][:], 360, axis=2) # Kg CO/day/m^2
            self.yearly_fire_file = year_file

        doy = ts.timetuple().tm_yday - 1
        tot_emis = self.year_emis[doy]

        tot_emis = tot_emis/86400.0 # in Kg CO/sec/m^2
        nlat, nlon = tot_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, tot_emis, False) # now in Kg CO/grid cell/sec

        return return_arr

    def BiomassBurning_FINN(self, ts, te, region):
        """
        FINN is given by Christine Wiedinmyer as daily CO emission fields
        """
        finn_fire_file = self.rcf.get('FINN.CO.emission.file')
        finn_add_trash = self.rcf.get('FINN.CO.add.trash.emission', 'bool', default=False)
        if finn_add_trash:
            if 'finn_trash_emis' not in dir(self):
                self.readFINNTrashEmis()
        if 'yearly_fire_file' not in dir(self):
            self.yearly_fire_file = None

        cur_time = ts
        num_days = 0.0
        tot_emis = 0.0
        while cur_time < te:
            year_file = cur_time.strftime(finn_fire_file)
            if year_file != self.yearly_fire_file:
                with my_Dataset(year_file, 'r') as fid:
                    self.year_emis = np.roll(fid.variables['fire'][:], 360, axis=2) # Kg CO/day/m^2
                self.yearly_fire_file = year_file
            doy = cur_time.timetuple().tm_yday - 1
            tot_emis += self.year_emis[doy]
            num_days += 1.0
            cur_time += timedelta(days=1)

        tot_emis = tot_emis/num_days/86400.0 # in Kg CO/sec/m^2
        nlat, nlon = tot_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, tot_emis, False) # now in Kg CO/grid cell/sec
        if finn_add_trash:
            # Add the trash burning emission and return
            return return_arr+self.finn_trash_emis[region]
        else:
            return return_arr

    def readFINNTrashEmis(self):
        finn_trash_file = self.rcf.get('FINN.CO.trash_burning.file')
        with my_Dataset(finn_trash_file, 'r') as fid:
            co_trash = np.flipud(fid.variables['COgrid'][:].astype(np.float64)) # in Gg CO/year
        # There are some NaNs, convert them to zeros
        co_trash[np.isnan(co_trash)] = 0.0
        ## This array is huge, so convert to 0.5x0.5 degree
        #co_trash = np.zeros((360,720), np.float64)
        #for i in range(360):
            #for j in range(720):
                #co_trash[i,j] = np.sum(co_trash_fine[i*5:(i+1)*5, j*5:(j+1)*5]) # in Gg CO/year over 0.5x0.5 grid cells
        #del co_trash_fine

        # Convert to Kg CO/m^2/second
        num_seconds = 365.25*86400.0
        nlat, nlon = co_trash.shape
        area_m2 = self.dS_m2[(nlat, nlon)]
        co_trash = 1.0E6*co_trash/num_seconds/area_m2 # Now Kg CO/m^2/sec

        ip_lats = np.linspace(-90.,90.,nlat+1)
        ip_lons = np.linspace(-180.,180.,nlon+1)
        self.finn_trash_emis = {}
        # We may need the trash emissions on global 0.5x0.5 as well as the TM5 zoom regions
        for region in self.zoom_regions_names + ['glb050x050']:
            op_lats = self.lat_grid[region]
            op_lons = self.lon_grid[region]
            self.finn_trash_emis[region] = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, co_trash, False) # now in Kg CO/grid cell/sec

        del co_trash, area_m2

    def BiomassBurning_GFAS(self, ts, te, region):
        gfas_file = self.rcf.get('GFAS.CO.emission.file')
        # Emissions are once per day, and we will assume that ts and te are at day boundaries
        with my_Dataset(gfas_file, 'r') as fid:
            date_origin = datetime.strptime(fid.variables['date'].units, "days since %Y-%m-%d")
            t_idx_beg = (ts - date_origin).days
            t_idx_end = t_idx_beg + (te-ts).days
            emis = fid.variables['GFAS'][t_idx_beg:t_idx_end,:,:] # CO emission in Kg/m^2/sec
        emis = np.average(emis, axis=0) # Average emission in Kg/m^2/sec over the period (ts, te)
        emis = np.flipud(emis) # GFAS starts from the N Pole, so flip

        nlat, nlon = emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def GFASv12_daily(self, ts, region):
        gfas_file = ts.strftime(self.rcf.get('GFAS.v12.emission.file'))
        with my_Dataset(gfas_file, 'r') as fid:
            co_emis = fid.variables['cofire'][:]
            contrib_area = fid.variables['contrib_area'][:]
            co_emis = co_emis * contrib_area # Kg CO/grid cell/second
            # If co_emis is a masked array, fill the masked elements with zero
            if isinstance(co_emis, np.ma.MaskedArray):
                co_emis = co_emis.filled(0.0)

        nlat, nlon = co_emis.shape
        co_emis = co_emis/self.dS_m2[(nlat,nlon)] # total_emis is in Kg CO/m^2/sec
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, co_emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def BiomassBurning_GFASv12(self, ts, te, region):
        # Emissions are once per day, and we will assume that ts and te are at day boundaries
        total_emis = 0.0
        num_days = 0.0
        cur_date = ts
        while cur_date < te:
            gfas_file = cur_date.strftime(self.rcf.get('GFAS.v12.emission.file'))
            with my_Dataset(gfas_file, 'r') as fid:
                co_emis = fid.variables['cofire'][:]
                contrib_area = fid.variables['contrib_area'][:]
                co_emis = co_emis * contrib_area # Kg CO/grid cell/second
                # If co_emis is a masked array, fill the masked elements with zero
                if isinstance(co_emis, np.ma.MaskedArray):
                    co_emis = co_emis.filled(0.0)
                total_emis = total_emis + co_emis
            num_days += 1.0
            cur_date += timedelta(days=1)
        total_emis = total_emis / num_days # now total_emis is in Kg CO/grid cell/sec

        nlat, nlon = total_emis.shape
        total_emis = total_emis/self.dS_m2[(nlat,nlon)] # total_emis is in Kg CO/m^2/sec
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def BiomassBurning_error(self, ts, te, region):
        """
        This method creates a prior uncertainty on biomass burning based on the absolute spread across multiple priors.
        The different prior methods are passed in a key called 'CO.biomass burning.err.routines'.
        error_method = self.rcf.get('%s.%s.err.routine'%(self.tracer, cat))
        """
        # As an experiment, we can assign, for the biomass burning emission, uncertainty = factor * spread between priors.
        # However, on plotting GFAS and GFED, it seems that that might be too low over fire hotspots. So, we will construct
        # the uncertainty as max(a1*(gfas+gfed)/2, a2*abs(gfas-gfed)), where a1 and a2 are provided in the rc file.
        bb_unc_factor_avg = self.rcf.get('CO.biomass.unc.factor.avg', 'float')
        bb_unc_factor_dif = self.rcf.get('CO.biomass.unc.factor.diff', 'float')

        error_routines = [s.strip() for s in self.rcf.get('CO.biomass burning.err.routines').split()]
        emis_dict = dict.fromkeys(error_routines)
        for routine in error_routines:
            emis_dict[routine] = getattr(self, routine)(ts, te, region)

        # choose a random key to get the shape
        random_key = error_routines[0]
        nlat, nlon = emis_dict[random_key].shape
        num_routines = len(error_routines)
        stack_arr = np.zeros((num_routines+1, nlat, nlon), np.float64)

        for ir, key in enumerate(error_routines):
            stack_arr[ir] = emis_dict[key]
        stack_arr[num_routines] = self.BiomassBurning_AKFED(ts, te, region, stack_arr[0])

        emis_unc = np.fmax(bb_unc_factor_avg*np.average(stack_arr, axis=0), bb_unc_factor_dif*np.ptp(stack_arr, axis=0))
        return emis_unc

    def BiomassBurning_hybrid_spread(self, ts, te, region):
        # As an experiment, we can assign, for the biomass burning emission, uncertainty = factor * spread between priors.
        # However, on plotting GFAS and GFED, it seems that that might be too low over fire hotspots. So, we will construct
        # the uncertainty as max(a1*(gfas+gfed)/2, a2*abs(gfas-gfed)), where a1 and a2 are provided in the rc file.
        emis_routines = self.rcf.get('CO.bb.err_spread.routines').split()
        bb_unc_factor_avg = self.rcf.get('CO.biomass.unc.factor.avg', 'float')
        bb_unc_factor_dif = self.rcf.get('CO.biomass.unc.factor.diff', 'float')

        nlat = len(self.lat_grid[region]) - 1
        nlon = len(self.lon_grid[region]) - 1
        stack_arr = np.zeros((len(emis_routines), nlat, nlon), np.float64)
        for i, routine_name in enumerate(emis_routines):
            stack_arr[i] = getattr(self, routine_name)(ts, te, region)
            # debug
            total_co = stack_arr[i].sum() * (te-ts).total_seconds() * 1.0E-9
            print('    Biomass burning from %s in region %s between %s and %s = %10.4g'%(
                routine_name.ljust(25), region, ts.strftime('%d-%m-%Y'), te.strftime('%d-%m-%Y'), total_co))
            # end debug

        emis_unc = np.fmax(bb_unc_factor_avg*np.average(stack_arr, axis=0), bb_unc_factor_dif*np.ptp(stack_arr, axis=0))
        return emis_unc

    def BiomassBurning_hybrid_3hourly(self, ts, region):
        """
        The routine BiomassBurning_GFED_3hourly returns the 3 hourly GFED flux by taking the monthly flux and scaling it down
        using GFED time factors. When using nonlinear emissions, this is a problem because if a pixel has zero emission, then
        it will never get a non-zero emission, irrespective of the error setting. So we can calculate the monthly emission not
        just from GFED, but as an average of multiple biomass burning priors, and scale it according to the GFED time factors.
        However, that way we lose any sub-monthly information from priors such as GFAS and FINN, since they do provide emissions
        at daily time steps, unlike the monthly GFED product. Therefore, we will construct daily averages across priors, then
        scale them according to the GFED diurnal time factors.
        """
        if 'hybrid_emis_day' not in dir(self):
            self.hybrid_emis_day = None
        if 'hourly_fire_file' not in dir(self):
            self.hourly_fire_file = None

        # What are the routines which need to be averaged to create prior emissions?
        emis_routines = [s.strip() for s in self.rcf.get('CO.emission.bb.priors').split(',')]
        cur_day = ts.date()

        if cur_day != self.hybrid_emis_day:
            # Average emissions from different priors to create a daily emission
            day_start = datetime(ts.year, ts.month, ts.day)
            day_end = day_start + timedelta(days=1)
            # GFED time factors are defined on a 0.5x0.5 grid, so all emissions have to be scaled to that
            self.day_emis = np.zeros((360,720), np.float64)
            i_emis = 0.0
            for routine in emis_routines:
                bb_emis_method = getattr(self, routine)
                day_emis = bb_emis_method(day_start, day_end, 'glb050x050') # Kg CO/grid cell/sec
                self.day_emis += day_emis
                i_emis += 1.0
            self.day_emis /= i_emis
            # Now self.monthly_emis is in Kg CO/gridcell/sec
            self.hybrid_emis_day = cur_day

            # For later use, it's better to convert the daily emission to Kg CO/m^2/day
            area_m2 = self.dS_m2[(360,720)]
            self.day_emis = 86400.0 * self.day_emis/area_m2

        hour_file = ts.strftime(self.rcf.get('CO.emission.gfed3.hourly.file'))
        if hour_file != self.hourly_fire_file:
            with my_Dataset(hour_file, 'r') as fid:
                self.hour_frac = fid.variables['Fraction_of_Emissions'][:].astype(np.float64)
                self.gfed_data_source = fid.variables['DataSources'][:]
            # get rid of values outside of the GFED regions
            nt = self.hour_frac.shape[0]
            for i in range(nt):
                self.hour_frac[i][self.gfed_data_source < 0.5] = 0.0
            if np.any(self.hour_frac < -0.1):
                print('%s has negative values for valid GFED pixels'%hour_file)
                raise
            # Where hour_frac is positive, they don't always sum up to one (go figure), so ensure that
            # the sum of hour_frac is either zero or one.
            sum_frac = np.sum(self.hour_frac, axis=0)
            for i in range(nt):
                # set small elements to zero
                self.hour_frac[i][sum_frac < 0.1] = 0.0
                # and large elements to sum to one
                self.hour_frac[i][sum_frac > 0.5] = self.hour_frac[i][sum_frac > 0.5]/sum_frac[sum_frac > 0.5]
            self.hourly_fire_file = hour_file

        idx_in_day = ts.hour//3
        fine_emis = self.hour_frac[idx_in_day] * self.day_emis # Kg CO/m^2/(3 hours)
        fine_emis = fine_emis/(3.0*3600.0) # Kg CO/m^2/sec

        lats, lons = fine_emis.shape
        ip_lats = np.linspace(-90., 90., lats+1)
        ip_lons = np.linspace(-180., 180., lons+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, fine_emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def BiomassBurning_GFED_3hourly(self, ts, region):
        if 'monthly_fire_file' not in dir(self):
            self.monthly_fire_file = None
        if 'daily_fire_file' not in dir(self):
            self.daily_fire_file = None
        if 'hourly_fire_file' not in dir(self):
            self.hourly_fire_file = None

        # Returns the biomass burning flux over three hours starting at ts
        newday = False
        month_file = ts.strftime(self.rcf.get('CO.emission.gfed3.monthly.file'))
        if month_file != self.monthly_fire_file:
            self.month_emis = 1.0E-3 * np.flipud(np.loadtxt(month_file, dtype=np.float64)) # Kg CO/m^2/month
            self.monthly_fire_file = month_file
        day_file = ts.strftime(self.rcf.get('CO.emission.gfed3.daily.file'))
        if day_file != self.daily_fire_file:
            with my_Dataset(day_file, 'r') as fid:
                self.day_frac = fid.variables['Fraction_of_Emissions'][:] # Over one month, frac_emis sums up to 1.0
                # get rid of values over non-GFED areas
                self.gfed_data_source = fid.variables['DataSources'][:]
                self.day_frac[self.gfed_data_source < 0.5] = 0.0
                # also mask invalid pixels
                self.day_frac[self.day_frac < -1.0] = 0.0
            if np.any(self.day_frac < -0.1):
                print('%s has negative values for GFED pixels'%day_file)
                raise
            self.daily_fire_file = day_file
            newday = True
        hour_file = ts.strftime(self.rcf.get('CO.emission.gfed3.hourly.file'))
        if hour_file != self.hourly_fire_file:
            with my_Dataset(hour_file, 'r') as fid:
                self.hour_frac = fid.variables['Fraction_of_Emissions'][:].astype(np.float64)
            # GFED3 has different DataSources masks for the 3-hourly and daily files, so use the one from daily files
            nt = self.hour_frac.shape[0]
            for i in range(nt):
                self.hour_frac[i][self.gfed_data_source < 0.5] = 0.0
            if np.any(self.hour_frac < -0.1):
                print('%s has negative values for valid GFED pixels'%hour_file)
                raise
            # Where hour_frac is positive, they don't always sum up to one (go figure), so ensure that
            # the sum of hour_frac is either zero or one.
            sum_frac = np.sum(self.hour_frac, axis=0)
            for i in range(nt):
                # set small elements to zero
                self.hour_frac[i][sum_frac < 0.1] = 0.0
                # and large elements to sum to one
                self.hour_frac[i][sum_frac > 0.5] = self.hour_frac[i][sum_frac > 0.5]/sum_frac[sum_frac > 0.5]
            self.hourly_fire_file = hour_file

        # There is one more problem. If you look at fraction_emissions_20080103.nc/Fraction_of_Emissions[234,165], it has
        # a value of 0.032258. fraction_emissions_20080103.nc/DataSources[234,165] has a value of 3, so it is a valid GFED
        # pixel and should be used. The monthly emission at that pixel is 0.00016894 Kg CO/m^2. However, if you now look at
        # the hourly distribution at that pixel, fraction_emissions_200801.nc/Fraction_of_Emissions[:,234,165], they are
        # all zeros, even though fraction_emissions_200801.nc/DataSources[234,165] is 3 (the same as in the daily file).
        # That is, there is a valid GFED pixel with non-zero emission, where the hourly profile is an array of zeros. So
        # if I construct 3-hourly emissions and sum them up, the emission from that pixel is suppressed. The fix is to
        # check whether, at any pixel where data_source is positive, the sum of hour_frac is zero. If it is, set the
        # hour_frac at that pixel to 1/8 at all hours. Even though the hourly fractions change only every month, we need to
        # do this check every day, because the daily mask changes at that frequency. So we have defined a variable newday,
        # and for each day we will define an hourly fraction called self.hour_frac_today (ugly hack until GFED3 is fixed).
        if newday:
            self.hour_frac_today = np.zeros_like(self.hour_frac)
            self.hour_frac_today[:] = self.hour_frac
            sum_frac = np.sum(self.hour_frac_today, axis=0)
            # which pixels have valid, i.e., positive, emissions for this day?
            valid_day_emis = ma.masked_greater(self.day_frac * self.month_emis, 1.0E-9).mask
            # and which pixels have hourly fractions that sum to zero?
            invalid_sum_frac = ma.masked_less(sum_frac, 0.5).mask
            # these two sets should be mutually exclusive
            n_problem_pixels = np.sum(valid_day_emis & invalid_sum_frac)
            if n_problem_pixels > 0:
                print('********* WARNING :: %s has %i pixels with nonzero emission but zero hourly fractions'%(ts.strftime("%Y-%m-%d"),n_problem_pixels))
                lat_idx, lon_idx = np.where(invalid_sum_frac & valid_day_emis)
                for i,j in zip(lat_idx, lon_idx):
                    self.hour_frac_today[:,i,j] = 1.0/8.0


        idx_in_day = ts.hour//3
        fine_emis = self.hour_frac_today[idx_in_day] * self.day_frac * self.month_emis # Kg CO/m^2/3 hours
        fine_emis = fine_emis/(3.0*3600.0) # Kg CO/m^2/sec

        lats, lons = fine_emis.shape
        ip_lats = np.linspace(-90., 90., lats+1)
        ip_lons = np.linspace(-180., 180., lons+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, fine_emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def NMVOC_TM5(self, ts, te, region):
        # Use Maarten's produced CO production fields, assuming that production is same every year as in 2006
        nmhc_has_methane = self.rcf.get('CO.NMVOC.contains.CH4','bool')
        ov_dict = self.makeOverlap(ts, te, 'month')
        ret_co = np.zeros((90,120), np.float64)
        input_dir = self.rcf.get('NMVOC.TM5.profile.inputdir')
        for (year, month), frac in ov_dict.items():
            file_name = os.path.join(input_dir, 'co_production_2006%02i.nc'%month)
            with my_Dataset(file_name, 'r') as fid:
                if nmhc_has_methane:
                    nat_co = fid.variables['co_prod'][:]
                else:
                    nat_co = fid.variables['co_prod'][:] - fid.variables['co_ch4'][:]
                # nat_co is now 8x60x90x120, unit is mole CO/grid cell for this entire month, cut up in 3-hour periods
            nat_co = np.sum(nat_co, axis=0) # now 60x90x120, moles CO/grid cell/month
            # How many seconds are there in this month?
            num_secs = calendar.monthrange(2006, month)[1] * 86400.0
            nat_co = self.MolarMass * nat_co / num_secs # nat_co now in Kg CO/grid cell/second
            nat_co = np.sum(nat_co, axis=0) # nat_co now in Kg CO/2D gridbox/second for the entire period within this month
            ret_co += frac * nat_co

        # At this point, ret_co is in Kg CO/grid box/sec
        nlat, nlon = ret_co.shape
        ret_co = ret_co/self.dS_m2[(nlat, nlon)] # in Kg CO/m^2/sec
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_fluxes(ip_lats, ip_lons, op_lats, op_lons, ret_co, False) # now in Kg CO/grid cell/sec
        return return_arr

    def NMVOC_ECPL(self, ts, te, region):
        # Assume production is same every year
        ov_dict = self.makeOverlap(ts, te, 'month')
        ret_co = np.zeros((45,60), np.float64)
        ecpl_file = self.rcf.get('CO.emission.ECPL.file')

        with my_Dataset(ecpl_file, 'r') as fid:
            for (year, month), frac in ov_dict.items():
                nat_co = fid.variables['nmvocpco'][:][month-1,:,:] # nmvocpco is in kg/gridbox/s
                # Due to a bug of unknown origin, nat_co[0,0] is two to four orders of magnitude higher than its neighbors, which is
                # hard to imagine in the middle of Antarctica. We will therefore set it to the average of all the other grid cells
                # with the same latitude.
                nat_co[0,0] = np.average(nat_co[0,1:])
                ret_co += frac * nat_co

        # At this point, nat_co is in Kg CO/grid box/sec
        nlat, nlon = ret_co.shape
        ret_co = ret_co/self.dS_m2[(nlat, nlon)] # in Kg CO/m^2/sec
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_fluxes(ip_lats, ip_lons, op_lats, op_lons, ret_co, False) # now in Kg CO/grid cell/sec
        return return_arr

    def Oceanic(self, ts, te, region):
        file_name = self.rcf.get('CO.oceanic.POET.file')
        ov_dict = self.makeOverlap(ts, te, 'month')
        emis = 0.0
        with my_Dataset(file_name, 'r') as fid:
            for (year,month), frac in ov_dict.items():
                # frac is the fraction of (ts,te) that is covered by (year,month)
                emis = emis + frac * fid.variables['POET'][month-1,:,:]
        emis = emis[::-1,:] # POET starts at the NP, not SP
        # emis is now the average emission over (ts,te) in Kg CO/m^2/sec
        nlat,nlon = emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def Biogenic(self, ts, te, region):
        file_name = self.rcf.get('CO.biogenic.MEGANv2.file')
        ov_dict = self.makeOverlap(ts, te, 'month')
        emis = 0.0
        with my_Dataset(file_name, 'r') as fid:
            for (year,month), frac in ov_dict.items():
                # frac is the fraction of (ts,te) that is covered by (year,month)
                emis = emis + frac * fid.variables['MEGAN'][month-1,:,:]
        emis = emis[::-1,:] # MEGAN starts at the NP, not SP
        # emis is now the average emission over (ts,te) in Kg CO/m^2/sec
        nlat,nlon = emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, emis, False) # now in Kg CO/grid cell/sec
        return return_arr

    def Surface_other(self, ts, te, region):
        emis_ocean = self.Oceanic(ts, te, region)
        emis_biogenic = self.Biogenic(ts, te, region)

        # Debug
        num_secs = (te-ts).total_seconds()
        print("%17s = %.4g Tg"%('Oceanic'.rjust(17), emis_ocean.sum()*num_secs*1.0E-9))
        print("%17s = %.4g Tg"%('Biogenic'.rjust(17), emis_biogenic.sum()*num_secs*1.0E-9))
        # End debug

        return emis_ocean + emis_biogenic

    def CO_prod_IMAGES(self, ts, region):
        # The production numbers will be passed in chunks of one day, so no need for 'te'
        file_patt = self.rcf.get('CO.IMAGES.production.file')
        file_name = ts.strftime(file_patt)
        with my_Dataset(file_name, 'r') as fid:
            co_prod = fid.variables['CO_Production'][ts.day-1] # lev x lat x lon, v/v s^-1
            at = fid.variables['hyai'][:]
            bt = fid.variables['hybi'][:]
            psurf = fid.variables['Surface_pressure'][:] # lat x lon, Pa
        nlev, nlat, nlon = co_prod.shape
        # latitudes run NP to SP, reverse
        co_prod = co_prod[:,::-1,:]
        psurf = psurf[::-1,:]
        # longitudes run 0 to 360, roll
        co_prod = np.roll(co_prod, nlon//2, axis=2)
        psurf = np.roll(psurf, nlon//2, axis=1)
        grav = 9.806 # m/s^2

        prod_mass = np.zeros(co_prod.shape, np.float64)
        for i in range(nlev):
            p_thick = at[i] - at[i+1] + (bt[i] - bt[i+1]) * psurf
            prod_mass[i] = co_prod[i] * (self.MolarMass/self.MolarMass_air) * p_thick / grav # Kg/m^2/sec in layer i
        prod_mass = prod_mass.sum(axis=0) # Kg/m^2/sec throughout the column

        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        return_arr = redistrib_flux.regrid_fluxes(ip_lats, ip_lons, op_lats, op_lons, prod_mass, False) # now in Kg CO/grid cell/sec

        return return_arr

    def Global_surface(self, ts, te, region):
        # Surface emissions are fossil fuel, biomass burning, biogenic and ocean
        # Fossil fuel
        ff_routine = self.rcf.get('CO.fossil fuel.routine')
        emis_ff = getattr(self, ff_routine)(ts, te, region)

        # Biomass burning
        bb_routine = self.rcf.get('CO.bb.agg.routine')
        emis_bb = getattr(self, bb_routine)(ts, te, region)

        # Biogenic and ocean
        natura_routine = self.rcf.get('CO.natural.routine')
        emis_other = getattr(self, natura_routine)(ts, te, region)

        emis = emis_ff + emis_bb + emis_other

        # Debug
        num_secs = (te-ts).total_seconds()
        print("%17s = %.4g Tg"%('Fossil fuel'.rjust(17), emis_ff.sum()*num_secs*1.0E-9))
        #print "%17s = %.4g Tg"%('Natural'.rjust(17), emis_other.sum()*num_secs*1.0E-9)
        print("%17s = %.4g Tg"%('Biomass burning'.rjust(17), emis_bb.sum()*num_secs*1.0E-9))
        # End debug

        return emis

    def TotalEmission(self, ts, te, region):
        flux_routine = self.rcf.get('CO.anthropogenic.routine')
        emis_anthro = getattr(self, flux_routine)(ts, te, region) # kg CO/gridbox/sec

        # Maarten keeps saying that the anthropogenic emission is too low in all inventories, so as an experiment
        # we scale it by a certain factor, to see how sensitive measurements are to this scaling.
        if self.rcf.has_key('CO.anthropogenic.scale.factor'):
            anthro_scale_factor = self.rcf.get('CO.anthropogenic.scale.factor', 'float')
            emis_anthro = anthro_scale_factor * emis_anthro

        flux_routine = self.rcf.get("CO.natural.routine")
        emis_natura = getattr(self, flux_routine)(ts, te, region) # kg CO/gridbox/month

        flux_routine = self.rcf.get('CO.biomass burning.routine')
        emis_biomas = getattr(self, flux_routine)(ts, te, region) # kg CO/gridbox/sec
        # substitute AKFED if required
        akfed_substitute = self.rcf.get('AKFED.CO.substitute', 'bool', default=False)
        if akfed_substitute:
            emis_biomas = self.BiomassBurning_AKFED(ts, te, region, emis_biomas)

        emis = emis_anthro + emis_natura + emis_biomas

        # Debug
        num_secs = (te-ts).total_seconds()
        print("    Anthropogenic = %.4g Tg"%(emis_anthro.sum()*num_secs*1.0E-9))
        print("          Natural = %.4g Tg"%(emis_natura.sum()*num_secs*1.0E-9))
        print("  Biomass burning = %.4g Tg"%(emis_biomas.sum()*num_secs*1.0E-9))
        # End debug

        return emis

    def BB_diurnal_timefactors(self):
        """
        Diel profile of BB emissions based on Hodzic, A., Madronich, S., Bohn, B., Massie, S., Menut, L., & Wiedinmyer, C. (2007).
        Wildfire particulate matter in Europe during summer 2003: meso-scale modeling of smoke emissions, transport and radiative effects.
        Atmos. Chem. Phys, 7,(2), 4043-4064
        """
        return [ 0.43,  0.43,  0.43,  0.43, 0.43, 0.43, 0.43, 0.43, 0.43, 3.00, 6.00, 10.00, \
            14.00, 17.00, 14.00, 12.00, 9.00, 6.00, 3.00, 0.43, 0.43, 0.43, 0.43, 0.43]

    def LoopThroughPeriods(self):
        self.dailycycle_dates = set()
        akfed_substitute = self.rcf.get('AKFED.CO.substitute', 'bool', default=False)
        subdaily_var = False

        self.Emission[self.tracer]['tf_bb_diurnal'] =  self.tf_bb_diurnal
        for region in self.zoom_regions_names:
            categories = self.Emission[region][self.tracer]['categories']
            for icat, cat in enumerate(categories):
                flux_routine = self.rcf.get('%s.%s.routine'%(self.tracer, cat))
                readFlux = getattr(self, flux_routine)
                dcycle = self.rcf.get('%s.%s.dailycycle'%(self.tracer, cat),'bool',default=False)
                subdaily_var = subdaily_var or dcycle
                if dcycle:
                    # What is the temporal resolution of this flux?
                    cat_granularity_sec = self.rcf.get('%s.%s.source.resolution.temporal'%(self.tracer, cat), 'int')
                    cat_granularity = timedelta(seconds=cat_granularity_sec)
                    time_steps_per_day = 86400//cat_granularity_sec

                for time_index, time_mid in enumerate(self.Emission[region][self.tracer][cat]['time_interval']['time_mid']):
                    time_start = self.Emission[region][self.tracer][cat]['time_interval']['time_start'][time_index]
                    time_end   = self.Emission[region][self.tracer][cat]['time_interval']['time_end'][time_index]
                    num_secs   = (time_end-time_start).total_seconds()

                    if dcycle:
                        chunks_in_period = int(num_secs/cat_granularity_sec)
                        nlat, nlon = len(self.lat_grid[region]) - 1, len(self.lon_grid[region]) - 1
                        emission_fine = np.zeros((chunks_in_period, nlat, nlon), np.float64)
                        emis = np.zeros((nlat, nlon), np.float64) # this one will hold the total emission over this time period
                        i_time = 0
                        cur_time = time_start
                        while cur_time < time_end:
                            emission_fine[i_time] = readFlux(cur_time, region) # Kg CO/grid box/sec
                            i_time += 1
                            cur_time += cat_granularity
                        # What is the total emission?
                        emis[:] = 0.0
                        for emis_granule in emission_fine:
                            emis += (emis_granule * cat_granularity_sec)
                        # Convert back to per second
                        emis = emis/num_secs # Kg CO/grid box/sec

                    else:
                        emis = readFlux(time_start, time_end, region)

                    if cat == 'biomass burning' and akfed_substitute:
                        emis = self.BiomassBurning_AKFED(time_start, time_end, region, emis)

                    # Maarten keeps saying that the anthropogenic emission is too low in all inventories, so as an experiment
                    # we scale it by a certain factor, to see how sensitive measurements are to this scaling.
                    if cat == 'anthropogenic' and self.rcf.has_key('CO.anthropogenic.scale.factor'):
                        anthro_scale_factor = self.rcf.get('CO.anthropogenic.scale.factor', 'float')
                        emis = anthro_scale_factor * emis

                    self.Emission[region][self.tracer][cat]['emission_data'][time_index,:,:] = emis
                    print("%s/%s/%s, between %s and %s, %.3g Tg"%(self.tracer, region, cat, time_start.strftime("%Y-%m-%d"), \
                        time_end.strftime("%Y-%m-%d"), emis.sum()*num_secs*1.0E-9))

                    # Fill up the emission error structure, if needed
                    sep_error = self.rcf.get('%s.%s.sep_error'%(self.tracer, cat), 'bool', default=False)
                    if sep_error:
                        error_method = self.rcf.get('%s.%s.err.routine'%(self.tracer, cat))
                        self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:] = \
                            getattr(self, error_method)(time_start, time_end, region)

                    # Do we need to apply masks with lower/higher errors?
                    num_scales = self.rcf.get('emission.error.%s.%s.num_scales'%(self.tracer, cat), 'int', default=0)
                    if num_scales > 0:
                        self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:] = \
                            self.DisError(self.Emission[region][self.tracer][cat]['emission_error'][time_index,:,:], region, cat)

                    # Now write out the daily cycle, if needed
                    if dcycle:
                        # take the average out of emission_fine
                        emission_fine = emission_fine - np.average(emission_fine, axis=0)
                        cur_time = time_start
                        i_time = 0
                        while cur_time < time_end:
                            t_idx_1 = i_time * time_steps_per_day
                            t_idx_2 = (i_time+1) * time_steps_per_day
                            file_name = os.path.join(self.output_dir, \
                                'dailycycle_temp_%s_cat%i_%s.nc'%(region,icat,cur_time.strftime("%Y%m%d")))
                            self.dailycycle_dates.add(cur_time)
                            if os.path.exists(file_name):
                                os.remove(file_name)
                            checkDir(file_name)

                            with my_Dataset(file_name, 'w') as fid:
                                fid.createDimension('nt', time_steps_per_day)
                                fid.createDimension('nlat', emission_fine.shape[1])
                                fid.createDimension('nlon', emission_fine.shape[2])
                                v = fid.createVariable('emission_anomaly', np.float64, ('nt','nlat','nlon'))
                                v[:] = emission_fine[t_idx_1:t_idx_2]

                            i_time += 1
                            cur_time += timedelta(days=1)
                        # free up memory
                        del emission_fine

        if subdaily_var:
            self.consolidateDailyCycles()

        if akfed_substitute:
            for region, tot in self.akfed_total_CO.items():
                print("Total AKFED emission for region %s = %f Tg CO"%(region, tot))

    #def consolidateDailyCycles(self):
        #"""
        #Takes the individual dailycycle_temp_* files written out by LoopThroughPeriods and creates one
        #daily cycle file per day
        #"""
        #for cur_time in self.dailycycle_dates:
            #output_filename = os.path.join(self.rcf.get('dailycycle.folder'), cur_time.strftime("%Y/%m"), \
                #self.rcf.get('%s.dailycycle.prefix'%self.tracer)+cur_time.strftime("%Y%m%d.nc4"))
            #if os.path.exists(output_filename):
                ## just delete the temp files
                #for ireg, region in enumerate(self.zoom_regions_names):
                    #categories = self.Emission[region][self.tracer]['categories']
                    #for cat in categories:
                        #input_filename = os.path.join(self.output_dir, 'dailycycle_temp_%s_%s_%s.nc'%\
                            #(region,cat,cur_time.strftime("%Y%m%d")))
                        #if os.path.exists(input_filename):
                            #os.remove(input_filename)
            #else:
                #checkDir(output_filename)
                #with my_Dataset(output_filename, 'w') as ofid:
                    #for ireg, region in enumerate(self.zoom_regions_names):
                        #ogid_reg = ofid.createGroup(region)
                        #ogid_reg.createDimension('latitude', self.zoom_regions_lat[ireg][2])
                        #ogid_reg.createDimension('longitude', self.zoom_regions_lon[ireg][2])
                        #categories = self.Emission[region][self.tracer]['categories']
                        #for cat in categories:
                            ## only create a category in the output file if the category has subdaily variations
                            #write_cycle = self.rcf.get('CO.%s.dailycycle'%cat, 'bool', default=False)
                            #if write_cycle:
                                #input_filename = os.path.join(self.output_dir, 'dailycycle_temp_%s_%s_%s.nc'%\
                                    #(region,cat,cur_time.strftime("%Y%m%d")))
                                #with my_Dataset(input_filename, 'r') as ifid:
                                    #nt = len(ifid.dimensions['nt'])
                                    #emis = ifid.variables['emission_anomaly'][:]
                                #ogid_cat = ogid_reg.createGroup(cat)
                                #ogid_cat.createDimension('timesteps', nt)
                                #v = ogid_cat.createVariable('emission_anomaly', np.float64, ('timesteps','latitude','longitude'))
                                #v[:] = emis
                                #os.remove(input_filename)

class Sander_CH4:
    """
    A class to convert Sander's posterior CH4 fields from the old mmix format to the new mix format.
    """
    def __init__(self):
        self.rcf = rc.RcFile(os.environ['pyshell.rc'])
        self.start_date = datetime(2003,1,1)
        self.end_date = datetime(2009,1,1)
        self.input_dir = self.rcf.get('ch4.inputdir')
        self.input_file_pattern = 'mmix_APOS_glb6x4_%Y%m%d.nc'
        self.output_dir = self.rcf.get('ch4.inputdir')
        self.output_file_pattern = 'mix_%Y%m%d.nc4'

    def convert_date(self, date_time):
        # Convert a certain date's CH4 fields from the old to the new format
        read_date = date_time + timedelta(days=1)
        input_file = os.path.join(self.input_dir, read_date.strftime(self.input_file_pattern))
        output_file = os.path.join(self.output_dir, date_time.strftime(self.output_file_pattern))

        if os.path.exists(output_file):
            os.remove(output_file)

        with my_Dataset(input_file, 'r') as ip_fid, my_Dataset(output_file, 'w') as op_fid:
            op_fid.createDimension('times', 1)
            op_fid.createDimension('tracers', 1)
            op_fid.createDimension('idate', 6)
            op_fid.createDimension('levels', 25)
            op_fid.createDimension('boundaries', 26)
            setattr(op_fid, 'nregions', np.int32(1))
            setattr(op_fid, 'dx', 6.0)
            setattr(op_fid, 'dy', 4.0)
            setattr(op_fid, 'xref', np.array([1,1], dtype=np.int32))
            setattr(op_fid, 'yref', np.array([1,1], dtype=np.int32))
            setattr(op_fid, 'tref', np.array([1,1], dtype=np.int32))
            setattr(op_fid, 'comment', 'Created from %s'%input_file)
            op_gid = op_fid.createGroup('glb600x400')
            op_gid.createDimension('latitude', 45)
            op_gid.createDimension('longitude', 60)
            v = op_gid.createVariable('mix', np.float64, ('tracers', 'times', 'levels', 'latitude', 'longitude'))
            v[0,0] = ip_fid.variables['CH4'][:].astype(np.float64)
            setattr(v, 'long_name', 'CH4 mixing ratio')
            setattr(v, 'unit', 'parts per billion (ppb)')
            at = ip_fid.at
            bt = ip_fid.bt
            pres_arr = np.zeros((26, 45, 60), np.float64)
            surf_pres = ip_fid.variables['presm'][:]
            for i in range(26):
                pres_arr[i] = at[i] + bt[i] * surf_pres
            v = op_gid.createVariable('pressure', np.float64, ('times', 'boundaries', 'latitude', 'longitude'))
            v[0] = pres_arr
            setattr(v, 'long_name', 'pressure at the level boundaries')
            setattr(v, 'unit', 'Pascals (Pa)')
            del pres_arr, surf_pres
            setattr(op_gid, 'im', np.int32(60))
            setattr(op_gid, 'jm', np.int32(45))
            setattr(op_gid, 'xbeg', -180.0)
            setattr(op_gid, 'ybeg', -90.0)
            setattr(op_gid, 'xend', 180.0)
            setattr(op_gid, 'yend', 90.0)

    def __call__(self):
        cur_date = self.start_date
        while cur_date < self.end_date:
            self.convert_date(cur_date)
            print("%s converted to new format"%cur_date.strftime("%Y-%m-%d"))
            cur_date += timedelta(days=1)
