# -*- coding: utf-8 -*-
import sys, os, calendar, rc, shutil
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import numpy as np
from datetime import datetime
from tm5_utils import redistrib_flux

from Emissions_ch4comp import Schwietzke_emis
from Emissions_CH4 import CH4_Emission_Components
from Emissions_base import Emissions as Emissions_base
from helper_functions import my_Dataset, debug_print
from Utilities import checkDir

class IDS_Emis(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(IDS_Emis, self).__init__(*args, **kwargs)

    def ReadIsotopeSig(self, file_name):
        # The isotope signatures are either (a) a scalar, or (b) an array of 180 numbers, corresponding to a latitudinal distribution, or
        # (c) a 180x360 array. In any case, we need to convert it into a 180x360 array.
        iso = np.loadtxt(file_name)
        if iso.ndim == 0:
            ret_iso = iso * np.ones((180, 360), np.float64)
        elif iso.ndim == 1:
            ret_iso = np.ones((180, 360), np.float64)
            for i,d in enumerate(iso):
                ret_iso[i,:] = d * ret_iso[i]
        elif iso.ndim == 2:
            ret_iso = iso
        # Now convert from little delta to big delta
        little_del = ret_iso/1000.0
        big_del = (1.0+little_del)/(1.0+self.r_std*(1.0+little_del)) - 1.0 # big_del = (13C/C)/r_std - 1

        return big_del

class Emissions(Emissions_base):

    def __init__(self, *args, **kwargs):
        super(Emissions, self).__init__(*args, **kwargs)

    def WriteEmissions(self):
        outFile = self.emission_file_name
        checkDir(outFile)
        if os.path.exists(outFile):
            os.remove(outFile)

        with my_Dataset(outFile, 'w') as fid:
            fid.createDimension('itime',6)
            for region, xlims, ylims in zip(self.zoom_regions_names, self.zoom_regions_lon, self.zoom_regions_lat):
                group = fid.createGroup(region)
                group.createDimension('latitude', ylims[2])
                group.createDimension('longitude', xlims[2])
                group.latmin = ylims[0]
                group.latmax = ylims[1]
                group.lonmin = xlims[0]
                group.lonmax = xlims[1]
                # write the surface area for debugging
                v = group.createVariable('area', np.float64, ('latitude', 'longitude'))
                v[:] = self.dS_m2[(ylims[2], xlims[2])]
                setattr(v, 'units', 'm^2')
                setattr(v, 'long_name', 'grid cell area')
                for tracer in self.species:
                    # small but nonzero CH4 emissions mess up the calculation of d13C, so set all emissions below a certain threshold to zero
                    emission_thresh = self.rcf.get('emission.%s.round_below'%tracer, 'float')

                    tgroup = group.createGroup(tracer)
                    categories = self.Emission[region][tracer]['categories']
                    for cat in categories:
                        cgroup = tgroup.createGroup(cat)
                        cgroup.createDimension('nt', self.Emission[region][tracer][cat]['emission_data'].shape[0])
                        cgroup.time_resolution =  self.Emission[region][tracer][cat]['time_resolution']
                        cgroup.optimize =  np.int32(self.Emission[region][tracer][cat]['optimize'])

                        var = cgroup.createVariable('time_start', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in self.Emission[region][tracer][cat]['time_interval']['time_start']], np.int16)

                        var = cgroup.createVariable('time_end', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in self.Emission[region][tracer][cat]['time_interval']['time_end']], np.int16)

                        var = cgroup.createVariable('time_mid', np.int16, ('nt', 'itime'))
                        var[:] = np.array([d.timetuple()[:6] for d in self.Emission[region][tracer][cat]['time_interval']['time_mid']], np.int16)

                        self.Emission[region][tracer][cat]['emission_data'] = np.where( # cut off small emissions
                            np.abs(self.Emission[region][tracer][cat]['emission_data']) < emission_thresh, 0.0,
                            self.Emission[region][tracer][cat]['emission_data'])
                        var = cgroup.createVariable('emission', self.Emission[region][tracer][cat]['emission_data'].dtype, ('nt', 'latitude', 'longitude'))
                        var[:] = self.Emission[region][tracer][cat]['emission_data']
                        var.unit = 'Kg %s/grid box/second'%tracer
                        var.comment = 'emissions below %.4g have been set to zero'%emission_thresh

                        write_err = self.rcf.get('%s.%s.sep_error'%(tracer, cat), 'bool', default=False)
                        if write_err:
                            var = cgroup.createVariable('emission_error', self.Emission[region][tracer][cat]['emission_error'].dtype, ('nt', 'latitude', 'longitude'))
                            var[:] = self.Emission[region][tracer][cat]['emission_error']

                        # Write the total emissions per category per zoom region per timestep, for possible debugging
                        # The emissions are in Kg tracer/grid cell/sec
                        nt = self.Emission[region][tracer][cat]['emission_data'].shape[0]
                        emis_totals = np.zeros(nt, np.float64)
                        time_intervals = np.zeros(nt, np.float64)
                        for i in range(nt):
                            t1 = self.Emission[region][tracer][cat]['time_interval']['time_start'][i]
                            t2 = self.Emission[region][tracer][cat]['time_interval']['time_end'][i]
                            dt = (t2-t1).total_seconds()
                            emis_totals[i] = self.Emission[region][tracer][cat]['emission_data'][i].sum() * dt
                            time_intervals[i] = dt

                            # # debug
                            # if cat == 'pyrogenic':
                                # if i == 0:
                                    # lat_indices = [58,74]; lon_indices = [55,97]
                                # elif i == 1:
                                    # lat_indices = [44,79]; lon_indices = [92,95]
                                # for lat_idx, lon_idx in zip(lat_indices, lon_indices):
                                    # debug_print('%s %s emission for time %i at %i,%i = %.5g'%(
                                        # cat, tracer, i, lat_idx, lon_idx,
                                        # self.Emission[region][tracer][cat]['emission_data'][i,lat_idx,lon_idx]), indent=1)
                            # # end debug

                        var = cgroup.createVariable('emission_total', emis_totals.dtype, ('nt',))
                        var[:] = emis_totals
                        var.comment = 'Total emission for region %s and category %s'%(region, cat)
                        var.unit = 'Kg %s/time step'%tracer

                        var = cgroup.createVariable('time_step_length', time_intervals.dtype, ('nt',))
                        var[:] = time_intervals
                        var.comment = 'Length of time period (seconds)'

                        del emis_totals, time_intervals

        # print emission totals for debugging
        self.print_emission_totals()

        # Modification specific to this tracer combination, write Delta in a separate file
        dir_name = os.path.dirname(self.emission_file_name)
        del_file = os.path.join(dir_name, 'Delta.nc')
        with my_Dataset(del_file, 'w') as fid:
            fid.createDimension('itime',6)
            for region, xlims, ylims in zip(self.zoom_regions_names, self.zoom_regions_lon, self.zoom_regions_lat):
                group = fid.createGroup(region)
                group.createDimension('latitude', ylims[2])
                group.createDimension('longitude', xlims[2])
                categories = self.Emission[region]['CD13C']['categories']
                for cat in categories:
                    nt = self.Emission[region]['CD13C'][cat]['emission_data'].shape[0]
                    cgroup = group.createGroup(cat)
                    cgroup.createDimension('nt', nt)

                    CH4_tot_emis = self.Emission[region]['CH4'][cat]['emission_data']
                    CH4_c13_emis = self.Emission[region]['CD13C'][cat]['emission_data']

                    # Calculate big delta for points where the CH4 emission is non-zero
                    ch4_emis_thresh = self.rcf.get('emission.CH4.round_below', 'float')
                    cd13c_emis_thresh = self.rcf.get('emission.CD13C.round_below', 'float')
                    big_delta = -np.ones_like(CH4_tot_emis)

                    for i,(ch4_emis,cd13c_emis) in enumerate(zip(CH4_tot_emis, CH4_c13_emis)):
                        non_zero_idx = np.logical_and(np.abs(ch4_emis) >= ch4_emis_thresh, np.abs(cd13c_emis) >= cd13c_emis_thresh)
                        big_delta_t = np.empty_like(ch4_emis)
                        big_delta_t[non_zero_idx] = cd13c_emis[non_zero_idx]/ch4_emis[non_zero_idx]
                        # debug_print('category %s, time index %i, big_delta is between %.3f and %.3f'%(cat, i, big_delta_t[non_zero_idx].min(), big_delta_t[non_zero_idx].max()), indent=2)
                        # for the other indices, fill with a mean big delta
                        mean_big_del = cd13c_emis[non_zero_idx].sum()/ch4_emis[non_zero_idx].sum()
                        big_delta_t[~non_zero_idx] = mean_big_del
                        big_delta[i] = big_delta_t
                        # print('location of minimum delta for %s = '%cat, np.unravel_index(big_delta[i].argmin(), big_delta[i].shape))
                        # print('location of maximum delta for %s = '%cat, np.unravel_index(big_delta[i].argmax(), big_delta[i].shape))

                    var = cgroup.createVariable('Delta', big_delta.dtype, ('nt', 'latitude', 'longitude'))
                    var[:] = big_delta
                    var.comment = 'Big delta (without per mille), with zeros where CH4 emissions are zero (or very small)'

class CH4_emis_GSFC(CH4_Emission_Components, IDS_Emis):

    def __init__(self, *args, **kwargs):
        super(CH4_emis_GSFC, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'
        self.prior_scales = {}
        for cat in ['fossil', 'microbial', 'pyrogenic']:
            self.prior_scales[cat] = self.rcf.get('scale.%s.prior'%cat, 'float', default=1.0)
        self.construct_soil_sink()
        oh_var = self.rcf.get('oh.timevar', 'bool', default=False)
        if oh_var:
            self.write_ohvar_init_file()

    def write_ohvar_init_file(self):
        oh_file = self.rcf.get('oh.timevar.init.file')
        oh_dir = os.path.dirname(oh_file)
        if not os.path.isdir(oh_dir):
            os.makedirs(oh_dir)

        min_year = self.rcf.get('oh.timevar.min_year', 'int', default=2000)
        max_year = self.rcf.get('oh.timevar.max_year', 'int', default=2025)

        num_years = max_year-min_year+1 # inclusive
        ymd_tuples = np.zeros((12*num_years, 2), dtype=np.int32)
        oh_scale = np.ones(12*num_years, dtype=np.float64)
        for iy, year in enumerate(range(min_year, max_year+1)):
            ymd_tuples[12*iy:12*(iy+1),0] = year
            ymd_tuples[12*iy:12*(iy+1),1] = np.arange(1,13)
            # for testing, write some non-one scaling factors
            # oh_scale[12*iy:12*(iy+1)] = 1.0 + 0.1*(-1)**np.arange(12) # alternate months have 0.9 and 1.1
            # oh_scale[12*iy:12*(iy+1)] = 1.0 + 0.1*(-1)**year # even years have 1.1, odd years have 0.9
            oh_scale[12*iy:12*(iy+1)] = 1.0 # scaling of 1 for all years

        with my_Dataset(oh_file, 'w') as fid:
            fid.createDimension('months', 12*num_years)
            fid.createDimension('ym_tuple', 2)

            v = fid.createVariable('months', np.int32, ('months', 'ym_tuple'))
            v[:] = ymd_tuples
            setattr(v, 'description', 'year-month tuple')

            v = fid.createVariable('oh_scale', np.float64, ('months',))
            v[:] = oh_scale
            setattr(v, 'description', 'scale to apply to OH for each month')

            # now create the structure needed for the optimization to work
            gid = fid.createGroup('global')
            v = gid.createVariable('params', np.float64, ('months',))
            v[:] = oh_scale
            setattr(v, 'description', 'copy of oh_scale in order for RunTM5 and other methods to work')

            # write the prior correlation, let's make annual OH variations the default
            corr_matrix = np.eye(12*num_years) # ones along the diagonal
            sub_matrix = np.zeros((12,12), np.float64)
            for i in range(12):
                for j in range(12):
                    sub_matrix[i,j] = 0.9999**abs(i-j)
            for iy in range(num_years):
                corr_matrix[12*iy:12*(iy+1), 12*iy:12*(iy+1)] = sub_matrix
            v = gid.createVariable('corr', np.float64, ('months', 'months'))
            v[:] = corr_matrix
            setattr(v, 'description', 'correlation matrix between monthly OH variations')

            # write the prior uncertainty in the OH scalar
            v = gid.createVariable('param_errs', np.float64, ('months',))
            v[:] = 0.05 * np.ones(12*num_years, dtype=np.float64)
            setattr(v, 'description', 'uncertainty in OH scalar')

        # copy over this file to the output directory
        dst_file = self.rcf.get('oh.timevar.file') # full path
        dst_file = os.path.basename(dst_file)
        dst_dir = os.path.dirname(self.emission_file_name)
        if not os.path.isdir(dst_dir):
            os.makedirs(dst_dir)
        shutil.copy(oh_file, os.path.join(dst_dir, dst_file))

    def construct_soil_sink(self):
        for region in self.zoom_regions_names:
            soil_sink_file = os.path.join(self.rcf.get('input.dir'), 'soil_sink_map_%s.nc'%region)
            if os.path.exists(soil_sink_file):
                continue

            clim_years = self.rcf.get('climatological.soilsink.average.years').split()
            min_year = int(clim_years[0])
            max_year = int(clim_years[1]) # inclusive
            soil_sink_source = os.path.join(self.rcf.get('climatological.soilsink.input.folder'), 'soil_sink_map_%s.nc'%region)
            soil_sink = 0.0
            with my_Dataset(soil_sink_source, 'r') as fid:
                for year in range(min_year,max_year+1):
                    soil_sink += fid.groups['year_%04i'%year].variables['sink'][:]
                soil_sink /= (max_year-min_year+1)

            soil_sink_min_year = self.rcf.get('ch4.soil_sink.min_year', 'int')
            soil_sink_max_year = self.rcf.get('ch4.soil_sink.max_year', 'int')
            soil_sink_years = np.arange(soil_sink_min_year, soil_sink_max_year+1)

            with my_Dataset(soil_sink_file, 'w') as fid:
                fid.createDimension('lats', soil_sink.shape[1])
                fid.createDimension('lons', soil_sink.shape[2])
                fid.createDimension('periods', len(soil_sink_years))

                v = fid.createVariable('year', np.int16, ('periods',))
                v[:] = soil_sink_years

                for year in soil_sink_years:
                    gid = fid.createGroup('year_%04i'%(year))
                    gid.createDimension('sub_period', 12)

                    v = gid.createVariable('sink', np.float64, ('sub_period','lats','lons'), zlib=True, complevel=1, shuffle=True)
                    v[:] = soil_sink

    def Microbial(self, start_time, region):
        # microbial = rice + ruminant + waste + wetland + termite (ruminants include wild ones)
        rice_rum_waste = self.Read_EDGAR_2024_monthly(start_time, region, 'ch4_agwaste')
        self.log_message(self.emis_log_file, '%s rice+cows+waste = %.3f Tg/year'%(
            start_time.strftime('%Y-%m-%d'), rice_rum_waste.sum()*86400*365.25*1.0E-9), False)
        wetlands = self.Read_LPJ_EOSIM(start_time, region)
        self.log_message(self.emis_log_file, '%s wetlands = %.3f Tg/year'%(
            start_time.strftime('%Y-%m-%d'), wetlands.sum()*86400*365.25*1.0E-9), False)
        ids_emis = 0.0
        for cat in ['wildanimals', 'termite']:
            self.ReadPattern(cat) # this fills up self.flux_pattern, self.isotope_pattern and self.scale
            for flux_pattern, scale in zip(self.flux_pattern, self.scale):
                flux_file = os.path.join(self.ids_flux_folder, start_time.strftime(flux_pattern))
                this_flux = scale * self.ReadFile(flux_file, None, region, start_time.year)
                self.log_message(self.emis_log_file, '%s %s = %.3f Tg/year'%(
                    start_time.strftime('%Y-%m-%d'), cat, this_flux.sum()*86400*365.25*1.0E-9), False)
                ids_emis = ids_emis + this_flux

        ret_arr = self.prior_scales['microbial'] * (rice_rum_waste + wetlands + ids_emis)
        return ret_arr

    def Fossil(self, start_time, region):
        # fossil = coal + oilgas + energy + geologic
        fuel = self.Read_EDGAR_2024_monthly(start_time, region, 'ch4_fossil')
        self.log_message(self.emis_log_file, '%s fossil fuels = %.3f Tg/year'%(
            start_time.strftime('%Y-%m-%d'), fuel.sum()*86400*365.25*1.0E-9), False)
        ids_emis = 0.0
        self.ReadPattern('geologic')
        for flux_pattern, scale in zip(self.flux_pattern, self.scale):
            flux_file = os.path.join(self.ids_flux_folder, start_time.strftime(flux_pattern))
            ids_emis = ids_emis + scale * self.ReadFile(flux_file, None, region, start_time.year)
        self.log_message(self.emis_log_file, '%s geologic = %.3f Tg/year'%(
            start_time.strftime('%Y-%m-%d'), ids_emis.sum()*86400*365.25*1.0E-9), False)

        ret_arr = self.prior_scales['fossil'] * (fuel + ids_emis)
        return ret_arr

    def Pyrogenic(self, start_time, region):
        # pyrogenic = biofuel + biomass burning
        biofuel = self.Read_EDGAR_2024_monthly(start_time, region, 'ch4_biofuel')
        self.log_message(self.emis_log_file, '%s biofuel = %.3f Tg/year'%(
            start_time.strftime('%Y-%m-%d'), biofuel.sum()*86400*365.25*1.0E-9), False)
        gfed4 = self.Read_GFED41s_climatology(start_time, region)
        self.log_message(self.emis_log_file, '%s wildfires = %.3f Tg/year'%(
            start_time.strftime('%Y-%m-%d'), gfed4.sum()*86400*365.25*1.0E-9), False)

        ret_arr = self.prior_scales['pyrogenic'] * (gfed4 + biofuel)
        return ret_arr

class CD13C_emis_GSFC(CH4_Emission_Components, IDS_Emis):

    def __init__(self, *args, **kwargs):
        super(CD13C_emis_GSFC, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'
        self.partition = {}
        # add 'glb100x100' lat and lon grids
        self.lat_grid['glb100x100'] = np.linspace(-90.,90.,181)
        self.lon_grid['glb100x100'] = np.linspace(-180.,180.,361)
        # scales for the prior
        self.prior_scales = {}
        for cat in ['fossil', 'microbial', 'pyrogenic']:
            self.prior_scales[cat] = self.rcf.get('scale.%s.prior'%cat, 'float', default=1.0)

    def Read_IDS_Flux(self, flux_file, isotope_file, region, year):
        # This assumes that emissions are in units of mass/yr/cell. The mass could be Kg, g, Tg, doesn't matter.
        # We do need to input the year, in order to convert from per year to per second.
        emis = np.loadtxt(flux_file) # This is mass of CH4, not mass of C
        if np.any(np.isnan(emis)):
            emis[np.isnan(emis)] = 0.0

        big_del = self.ReadIsotopeSig(isotope_file)
        # print('max and min delta for %s is %.3f and %.3f'%(os.path.basename(isotope_file), big_del.max(), big_del.min()))
        # check that big_del is NaN only where the fluxes are zero
        nan_indices = np.isnan(big_del)
        if np.any(nan_indices):
            if np.abs(emis[nan_indices]).max() > 1.0E-10:
                raise RuntimeError('Non-zero emission in %s where isotope signature is NaN in %s'%(flux_file, isotope_file))
            # calculate a mean delta to fill in
            mean_del = (emis[~nan_indices]*big_del[~nan_indices]).sum()/emis[~nan_indices].sum()
            # print('filling del 13 of %s with %.3f'%(os.path.basename(isotope_file), mean_del))
            big_del[nan_indices] = mean_del

        emis = emis * big_del

        nlat, nlon = emis.shape
        dS = self.dS_m2[(nlat,nlon)]
        emis = emis/dS # now mass/yr/m^2

        num_seconds = 86400.0 * (365.0 + calendar.isleap(year))
        emis = emis/num_seconds # now mass/sec/m^2

        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]

        new_emis = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in mass/cell/sec
        return new_emis

    def Calculate_EDGAR2024_fraction(self, start_time, region, sector_list):
        edgar_folder = self.rcf.get('EDGAR.2024.annual.folder')
        ret_dict = dict.fromkeys(sector_list)
        for sector in sector_list:
            ret_dict[sector] = self.Read_EDGAR_2024_annual(start_time, region, sector) # kg CH4/grid cell/second
        eg_sector = sector_list[0]
        total_emis = np.zeros_like(ret_dict[eg_sector])
        for sector in sector_list:
            total_emis += ret_dict[sector]
        mask = np.isclose(total_emis, 0.0)
        total_emis = np.ma.masked_array(total_emis, mask=mask)
        for sector in sector_list:
            ret_dict[sector] = (ret_dict[sector]/total_emis).filled(0.0)
        return ret_dict

    def calculate_emis_del_product(self, emis_arr, del_category, start_time):
        isotope_file = os.path.join(self.ids_isotope_folder, start_time.strftime(self.rcf.get('schwietzke.ids.%s.isotope'%del_category)))
        bigdel_13c = self.ReadIsotopeSig(isotope_file)
        # print('max and min delta for %s is %.3f and %.3f'%(del_category, bigdel_13c.max(), bigdel_13c.min()))
        assert emis_arr.shape == bigdel_13c.shape, "Emission and signature arrays are not of the same shape for category %s"%del_category
        # are there values of bigdel_13c that need to be filled?
        to_fill = np.isnan(bigdel_13c)
        if np.any(to_fill):
            nlat, nlon = bigdel_13c.shape
            mean_bigdel = (bigdel_13c[~to_fill]*emis_arr[~to_fill]).sum()/emis_arr[~to_fill].sum()
            bigdel_13c[to_fill] = mean_bigdel
            # print('filling del 13 of %s with %.3f'%(del_category, mean_bigdel))
        # self.summary_stat(bigdel_13c, '%s signature'%del_category)
        # self.check_zero_nonzero(emis_arr, bigdel_13c, del_category, 'big delta')
        # self.check_zero_nonzero(emis_arr, bigdel_13c*emis_arr, del_category, 'CD13C from CED')
        # nonzero_emis = ~np.isclose(emis_arr, 0.0, atol=1.0E-14)
        # nonzero_emis_zero_cd13c = np.isclose((emis_arr*bigdel_13c)[nonzero_emis], 0.0, atol=1.0E-14)
        # if nonzero_emis_zero_cd13c.sum() > 0:
            # print('%i pixels have nonzero %s emis but zero cd13c'%(nonzero_emis_zero_cd13c.sum(), del_category))
            # print('emis = ', emis_arr[nonzero_emis][nonzero_emis_zero_cd13c])
            # print('cd13c = ', (emis_arr*bigdel_13c)[nonzero_emis][nonzero_emis_zero_cd13c])
        return bigdel_13c*emis_arr

    def Microbial(self, start_time, region):
        # microbial = rice + ruminant + waste + wetland + termite (ruminants include wild ones)
        rice_rum_waste = self.Read_EDGAR_2024_monthly(start_time, 'glb100x100', 'ch4_agwaste')
        # calculate the partition between ruminants, waste and rice
        if 'agwaste' not in self.partition:
            self.partition['agwaste'] = {'year': None, 'part_dict': None}
        if self.partition['agwaste']['year'] != start_time.year:
            self.partition['agwaste']['part_dict'] = self.Calculate_EDGAR2024_fraction(start_time, 'glb100x100',
                ['ENF', 'MNM', 'SWD_LDF', 'WWT', 'AGS'])
        part = self.partition['agwaste']['part_dict'] # shortcut for convenience
        rice = part['AGS'] * rice_rum_waste
        ruminant = (part['ENF']+part['MNM']) * rice_rum_waste
        waste = (part['SWD_LDF']+part['WWT']) * rice_rum_waste
        total_emis = (self.calculate_emis_del_product(rice, 'rice', start_time) +
            self.calculate_emis_del_product(ruminant, 'ruminant', start_time) +
            self.calculate_emis_del_product(waste, 'waste', start_time))
        # debug: calculate delta so far
        nonzero_pixels = np.abs(rice+ruminant+waste) > 1.0E-6
        delta_so_far = total_emis[nonzero_pixels]/(rice+ruminant+waste)[nonzero_pixels]
        # print('delta so far is between %.3f and %.3f'%(delta_so_far.min(), delta_so_far.max()))
        # read wetland fluxes
        wetland = self.Read_LPJ_EOSIM(start_time, 'glb100x100')
        total_emis = total_emis + self.calculate_emis_del_product(wetland, 'wetland', start_time)
        # debug: calculate delta so far
        nonzero_pixels = np.abs(rice+ruminant+waste+wetland) > 1.0E-6
        delta_so_far = total_emis[nonzero_pixels]/(rice+ruminant+waste+wetland)[nonzero_pixels]
        # print('delta so far is between %.3f and %.3f'%(delta_so_far.min(), delta_so_far.max()))
        # read wild animals and termites
        for cat in ['wildanimals', 'termite']:
            self.ReadPattern(cat) # this fills up self.flux_pattern, self.isotope_pattern and self.scale
            for flux_pattern, isotope_pattern, scale in zip(self.flux_pattern, self.isotope_pattern, self.scale):
                flux_file = os.path.join(self.ids_flux_folder, start_time.strftime(flux_pattern))
                isotope_file = os.path.join(self.ids_isotope_folder, start_time.strftime(isotope_pattern))
                total_emis = total_emis + scale * self.Read_IDS_Flux(flux_file, isotope_file, 'glb100x100', start_time.year)
        # now convert to region
        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        total_emis = total_emis/self.dS_m2[(180,360)] # convert to kg/m^2/s
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in kg/grid cell/s

        return self.prior_scales['microbial']*return_arr

    def Fossil(self, start_time, region):
        # fossil = coal + oilgas + energy + geologic
        fossil = self.Read_EDGAR_2024_monthly(start_time, 'glb100x100', 'ch4_fossil')
        # calculate the partition between different fossil sources
        if 'fossil' not in self.partition:
            self.partition['fossil'] = {'year': None, 'part_dict': None}
        if self.partition['fossil']['year'] != start_time.year:
            self.partition['fossil']['part_dict'] = self.Calculate_EDGAR2024_fraction(start_time, 'glb100x100',
                ['ENE', 'REF_TRF', 'IND', 'TNR_Aviation_CDS', 'TNR_Aviation_CRS', 'TNR_Aviation_LTO', 'TNR_Aviation_SPS', 'TRO', 'TNR_Other',
                'TNR_Ship', 'RCO', 'CHE', 'IRO', 'PRO_COAL', 'PRO_OIL', 'PRO_GAS'])
        part = self.partition['fossil']['part_dict'] # shortcut
        energy = fossil * (part['ENE'] + part['REF_TRF'] + part['IND'] + part['TNR_Aviation_CDS'] + part['TNR_Aviation_CRS'] +
            part['TNR_Aviation_LTO'] + part['TNR_Aviation_SPS'] + part['TRO'] + part['TNR_Other'] + part['TNR_Ship'] + part['RCO'] +
            part['CHE'] + part['IRO'])
        oilgas = fossil * (part['PRO_OIL'] + part['PRO_GAS'])
        coal = fossil * part['PRO_COAL']
        # read the isotope signatures and calculate total so far
        total_emis = (self.calculate_emis_del_product(energy, 'energy', start_time) +
            self.calculate_emis_del_product(oilgas, 'oilgas', start_time) +
            self.calculate_emis_del_product(coal, 'coal', start_time))
        # add geologic sources
        for cat in ['geologic']:
            self.ReadPattern(cat) # this fills up self.flux_pattern, self.isotope_pattern and self.scale
            for flux_pattern, isotope_pattern, scale in zip(self.flux_pattern, self.isotope_pattern, self.scale):
                flux_file = os.path.join(self.ids_flux_folder, start_time.strftime(flux_pattern))
                isotope_file = os.path.join(self.ids_isotope_folder, start_time.strftime(isotope_pattern))
                total_emis = total_emis + scale * self.Read_IDS_Flux(flux_file, isotope_file, 'glb100x100', start_time.year)
        # now convert to region
        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        total_emis = total_emis/self.dS_m2[(180,360)] # convert to kg/m^2/s
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in kg/grid cell/s

        return self.prior_scales['fossil']*return_arr

    def Pyrogenic(self, start_time, region):
        # pyrogenic = biofuel + biomass burning
        biofuel = self.Read_EDGAR_2024_monthly(start_time, 'glb100x100', 'ch4_biofuel')
        total_emis = self.calculate_emis_del_product(biofuel, 'biofuel', start_time)
        # debug: calculate delta so far
        nonzero_pixels = np.abs(biofuel) > 1.0E-6
        delta_so_far = total_emis[nonzero_pixels]/biofuel[nonzero_pixels]
        # print('delta so far is between %.3f and %.3f'%(delta_so_far.min(), delta_so_far.max()))
        gfed4 = self.Read_GFED41s_climatology(start_time, 'glb100x100')
        total_emis = total_emis + self.calculate_emis_del_product(gfed4, 'biomass', start_time)
        # debug: calculate delta so far
        nonzero_pixels = np.abs(biofuel+gfed4) > 1.0E-6
        delta_so_far = total_emis[nonzero_pixels]/(biofuel+gfed4)[nonzero_pixels]
        # print('delta so far is between %.3f and %.3f'%(delta_so_far.min(), delta_so_far.max()))
        # now convert to region
        nlat, nlon = total_emis.shape
        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        total_emis = total_emis/self.dS_m2[(180,360)] # convert to kg/m^2/s
        return_arr = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_emis, False) # now in kg/grid cell/s

        return self.prior_scales['pyrogenic']*return_arr

class CH4_tot_emis(IDS_Emis):

    def __init__(self, *args, **kwargs):
        super(CH4_tot_emis, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'
        self.soil_sink_written = {}
        for region in self.region_names:
            self.soil_sink_written[region] = False
        # Nothing changes faster than monthly, so we could save some time by not reading in new files unless it's a new month
        self.cur_ym = {'microbial': None, 'fossil': None, 'pyrogenic': None}

    def Total_CH4_emis(self, start_time, region, cat_list):
        # cat_list is e.g., ['wetl', 'waste', 'rum']
        emis = 0.0
        for cat in cat_list:
            self.ReadPattern(cat) # this fills up self.flux_pattern, self.isotope_pattern and self.scale
            for flux_pattern, scale in zip(self.flux_pattern, self.scale):
                flux_file = os.path.join(self.flux_folder, start_time.strftime(flux_pattern))
                emis = emis + scale * self.ReadFile(flux_file, None, region, start_time.year)
        return emis

    def ReadEmis_microbial(self, start_time, region):
        # We need this call somewhere
        if not self.soil_sink_written[region]:
            self.WriteSoilSinkMap(region, overwrite=False)
            self.soil_sink_written[region] = True

        ym_tuple = (start_time.year, start_time.month)
        if ym_tuple != self.cur_ym['microbial']:
            cat_list = self.rcf.get('microbial.source.categories').split()
            self.micro_emis = self.Total_CH4_emis(start_time, region, cat_list)
            self.cur_ym['microbial'] = (start_time.year, start_time.month)

        return self.micro_emis

    def ReadEmis_fossil(self, start_time, region):
        ym_tuple = (start_time.year, start_time.month)
        if ym_tuple != self.cur_ym['fossil']:
            cat_list = self.rcf.get('fossil.source.categories').split()
            self.fossil_emis = self.Total_CH4_emis(start_time, region, cat_list)
            self.cur_ym['fossil'] = (start_time.year, start_time.month)

        return self.fossil_emis

    def ReadEmis_pyrogenic(self, start_time, region):
        ym_tuple = (start_time.year, start_time.month)
        if ym_tuple != self.cur_ym['pyrogenic']:
            cat_list = self.rcf.get('pyrogenic.source.categories').split()
            self.pyro_emis = self.Total_CH4_emis(start_time, region, cat_list)
            self.cur_ym['pyrogenic'] = (start_time.year, start_time.month)

        return self.pyro_emis

class CH4_C13_emis(IDS_Emis):

    def __init__(self, *args, **kwargs):
        super(CH4_C13_emis, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'
        # Nothing changes faster than monthly, so we could save some time by not reading in new files unless it's a new month
        self.cur_ym = {'microbial': None, 'fossil': None, 'pyrogenic': None}

    def ReadFile(self, flux_file, isotope_file, region, year):
        # This assumes that emissions are in units of mass/yr/cell. The mass could be Kg, g, Tg, doesn't matter.
        # We do need to input the year, in order to convert from per year to per second.
        emis = np.loadtxt(flux_file) # This is mass of CH4, not mass of C
        if np.any(np.isnan(emis)):
            emis[np.isnan(emis)] = 0.0

        big_del = self.ReadIsotopeSig(isotope_file)
        # check that big_del is NaN only where the fluxes are zero
        if np.any(np.isnan(big_del)):
            nan_indices = np.isnan(big_del)
            if np.abs(emis[nan_indices]).max() > 1.0E-10:
                raise RuntimeError('Non-zero emission in %s where isotope signature is NaN in %s'%(flux_file, isotope_file))
            big_del[nan_indices] = -1.0

        emis = emis * big_del

        nlat, nlon = emis.shape
        dS = self.dS_m2[(nlat,nlon)]
        emis = emis/dS # now mass/yr/m^2

        num_seconds = 86400.0 * (365.0 + calendar.isleap(year))
        emis = emis/num_seconds # now mass/sec/m^2

        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]

        new_emis = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in mass/cell/sec
        return new_emis

    def Total_CD13C_emis(self, start_time, region, cat_list):
        # cat_list is e.g., ['wetl', 'waste', 'rum']
        emis = 0.0
        for cat in cat_list:
            self.ReadPattern(cat) # this fills up self.flux_pattern, self.isotope_pattern and self.scale
            for flux_pattern, isotope_pattern, scale in zip(self.flux_pattern, self.isotope_pattern, self.scale):
                flux_file = os.path.join(self.flux_folder, start_time.strftime(flux_pattern))
                isotope_file = os.path.join(self.isotope_folder, start_time.strftime(isotope_pattern))
                emis = emis + scale * self.ReadFile(flux_file, isotope_file, region, start_time.year)
        return emis

    def ReadEmis_microbial(self, start_time, region):
        ym_tuple = (start_time.year, start_time.month)
        if ym_tuple != self.cur_ym['microbial']:
            cat_list = self.rcf.get('microbial.source.categories').split()
            self.micro_emis = self.Total_CD13C_emis(start_time, region, cat_list)
            self.cur_ym['microbial'] = (start_time.year, start_time.month)
        return self.micro_emis

    def ReadEmis_fossil(self, start_time, region):
        ym_tuple = (start_time.year, start_time.month)
        if ym_tuple != self.cur_ym['fossil']:
            cat_list = self.rcf.get('fossil.source.categories').split()
            self.fossil_emis = self.Total_CD13C_emis(start_time, region, cat_list)
            self.cur_ym['fossil'] = (start_time.year, start_time.month)
        return self.fossil_emis

    def ReadEmis_pyrogenic(self, start_time, region):
        ym_tuple = (start_time.year, start_time.month)
        if ym_tuple != self.cur_ym['pyrogenic']:
            cat_list = self.rcf.get('pyrogenic.source.categories').split()
            self.pyro_emis = self.Total_CD13C_emis(start_time, region, cat_list)
            self.cur_ym['pyrogenic'] = (start_time.year, start_time.month)
        return self.pyro_emis

class CH4_climatology(Emissions):

    def __init__(self, *args, **kwargs):
        super(CH4_climatology, self).__init__(*args, **kwargs)
        # construct an empty structure
        self.clim_emis = {}
        for region in self.zoom_regions_names:
            self.clim_emis[region] = {}
        self.construct_soil_sink()

    def construct_soil_sink(self):
        for region in self.zoom_regions_names:
            soil_sink_file = os.path.join(self.rcf.get('input.dir'), 'soil_sink_map_%s.nc'%region)
            if os.path.exists(soil_sink_file):
                continue

            clim_years = self.rcf.get('climatological.emis.average.years').split()
            min_year = int(clim_years[0])
            max_year = int(clim_years[1]) # inclusive
            soil_sink_source = os.path.join(self.rcf.get('climatological.emis.input.folder'), 'soil_sink_map_%s.nc'%region)
            soil_sink = 0.0
            with my_Dataset(soil_sink_source, 'r') as fid:
                for year in range(min_year,max_year+1):
                    soil_sink += fid.groups['year_%04i'%year].variables['sink'][:]
                soil_sink /= (max_year-min_year+1)

            soil_sink_min_year = self.rcf.get('ch4.soil_sink.min_year', 'int')
            soil_sink_max_year = self.rcf.get('ch4.soil_sink.max_year', 'int')
            soil_sink_years = np.arange(soil_sink_min_year, soil_sink_max_year+1)

            with my_Dataset(soil_sink_file, 'w') as fid:
                fid.createDimension('lats', soil_sink.shape[1])
                fid.createDimension('lons', soil_sink.shape[2])
                fid.createDimension('periods', len(soil_sink_years))

                v = fid.createVariable('year', np.int16, ('periods',))
                v[:] = soil_sink_years

                for year in soil_sink_years:
                    gid = fid.createGroup('year_%04i'%(year))
                    gid.createDimension('sub_period', 12)

                    v = gid.createVariable('sink', np.float64, ('sub_period','lats','lons'), zlib=True, complevel=1, shuffle=True)
                    v[:] = soil_sink

    def construct_clim_emis(self, start_time, region, category):
        if category not in self.clim_emis[region]:
            emis_file_basename = self.rcf.get('climatological.emis.source.file', default='emission_apri.nc4')
            input_emis_file = os.path.join(self.rcf.get('climatological.emis.output.folder'), emis_file_basename)
            clim_years = self.rcf.get('climatological.emis.average.years').split()
            min_year = int(clim_years[0])
            max_year = int(clim_years[1]) # inclusive
            self.clim_emis[region][category] = 0.0
            with my_Dataset(input_emis_file, 'r') as fid:
                gid = fid.groups[region].groups[self.tracer].groups[category]
                start_times = [datetime(*d) for d in gid.variables['time_start'][:]]
                # find the first index, assuming that emissions are stored monthly
                start_idx = start_times.index(datetime(min_year,1,1))
                for year in range(min_year,max_year+1):
                    self.clim_emis[region][category] += gid.variables['emission'][start_idx:start_idx+12]
                    start_idx += 12
                self.clim_emis[region][category] /= (max_year-min_year+1)

        # self.clim_emis[region][category] should contain the emission in kg tracer/grid cell/sec
        return self.clim_emis[region][category][start_time.month-1]

    def ReadEmis_microbial(self, start_time, region):
        return self.construct_clim_emis(start_time, region, 'microbial')

    def ReadEmis_fossil(self, start_time, region):
        return self.construct_clim_emis(start_time, region, 'fossil')

    def ReadEmis_pyrogenic(self, start_time, region):
        return self.construct_clim_emis(start_time, region, 'pyrogenic')

class CH4_tot_climatology(CH4_climatology):

    def __init__(self, *args, **kwargs):
        super(CH4_tot_climatology, self).__init__(*args, **kwargs)
        self.tracer = 'CH4'

class CH4_C13_climatology(CH4_climatology):

    def __init__(self, *args, **kwargs):
        super(CH4_C13_climatology, self).__init__(*args, **kwargs)
        self.tracer = 'CD13C'
