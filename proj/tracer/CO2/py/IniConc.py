#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import numpy as np
from helper_functions import my_Dataset
from datetime import datetime
from tm5_utils import interpolate_fields, redistrib_flux
import calendar, os

from IniConc_base import InitialConcentration

class CarbonTracker(InitialConcentration):
    # Generic class to read in CT mole fraction files
    def __init__(self, *args, **kwargs):
        super(CarbonTracker, self).__init__(*args, **kwargs)
        self.tracer = 'CO2'
        # What is the latest date for which CT has mole fraction files?
        max_date = datetime.strptime(self.rcf.get('iniconc.CO2.maximum.date'), '%Y-%m-%d %H:%M')
        min_date = datetime.strptime(self.rcf.get('iniconc.CO2.minimum.date'), '%Y-%m-%d %H:%M')
        if self.inidate > max_date:
            raise RuntimeError('Asked to create field for %s, but CT fields only available till %s'%(self.inidate.strftime('%Y-%m-%d %H:%M'), max_date.strftime('%Y-%m-%d %H:%M')))
        if self.inidate < min_date:
            self.ref_date = min_date # CO2 field from this date will be read in and scaled globally
            print('CT field does not exist for %s, field for %s will be scaled according to the MBL average'%(self.inidate.strftime('%Y-%m-%d %H:%M'), min_date.strftime('%Y-%m-%d %H:%M')))
        else:
            self.ref_date = self.inidate

    def GetAvgCO2(self, date_time):
        target_co2_fname = self.rcf.get('CO2.MBL.surface.file')
        temp = np.loadtxt(target_co2_fname)
        years = temp[:,0]
        co2 = temp[:,1:]

        # choose the nearest time
        frac_year = (date_time - datetime(date_time.year, 1, 1)).total_seconds() / ((365.0 + calendar.isleap(date_time.year)) * 86400.0)
        decimal_year = date_time.year + frac_year
        year_idx = np.argmin(np.abs(decimal_year - years))
        co2 = (co2[year_idx]).mean() # allowed, since the latitude grid is in sine latitudes

        return co2

    def Read_CT_molefrac(self):
        ret_dict = dict.fromkeys(self.region_names)
        # Location of mole fraction files
        input_dir = self.rcf.get('iniconc.CO2.input.folder')
        # Which time step to read?
        hour_index = self.ref_date.hour//3 # it seems that in python 2.7.x '//' means integer division, like Py3k
        # The file names always have the zoom region 'nam1x1' or 'glb3x2' in them. For this reason, we can't
        # just read a 'filename pattern' but must read a prefix and postfix.
        filename_pre = self.ref_date.strftime(self.rcf.get('iniconc.CO2.filename.pre'))
        filename_post = self.ref_date.strftime(self.rcf.get('iniconc.CO2.filename.post'))
        for ireg, region in enumerate(self.region_names):
            ret_dict[region] = {}

            shortname = self.rcf.get('my.region%1is'%(ireg+1)) # e.g., glb3x2 instead of glb300x200
            file_name = filename_pre + shortname + filename_post
            file_name = os.path.join(input_dir, file_name)
            # If the file_name contains a datetime pattern, resolve it
            file_name = self.ref_date.strftime(file_name)

            if os.path.exists(file_name):
                # mixing ratio for this region already exists, just read it in
                with my_Dataset(file_name, 'r') as fid:
                    ret_dict[region]['mixing_ratio'] = fid.variables['co2'][hour_index]
                    ret_dict[region]['pressure_boundaries'] = fid.variables['pressure'][hour_index]
                    ret_dict[region]['shape'] = fid.variables['co2'][hour_index].shape
            else:
                # If mole fraction field is not available from CT for a region, which region do we fall back to?
                ref_region = self.rcf.get('iniconc.CO2.ref.region')
                file_name = filename_pre + ref_region + filename_post
                file_name = os.path.join(input_dir, file_name)
                with my_Dataset(file_name, 'r') as fid:
                    ip_pres_levels = fid.variables['pressure'][hour_index]
                    orig_mix_ratio = fid.variables['co2'][hour_index]
                    nlev, nlat, nlon = orig_mix_ratio.shape

                # we assume reference region is global at some sort of resolution
                orig_lats = np.linspace(-90., 90., nlat+1)
                orig_lons = np.linspace(-180., 180., nlon+1)

                new_lats = self.lat_grid[region]
                new_lons = self.lon_grid[region]
                # we can use redistrib_flux.regrid_fluxes, because just like fluxes defined per unit area, both the surface
                # pressure and the mixing ratio need to be distributed with the surface area of the grid cells as weights
                sp = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, ip_pres_levels[0], True)
                op_pres_levels = np.zeros((nlev+1, sp.shape[0], sp.shape[1]), np.float64)
                for l in range(nlev+1):
                    op_pres_levels[l] = self.AT[l] + self.BT[l] * sp

                mix_ratio = np.zeros((nlev, self.zoom_info[region]['jm'], self.zoom_info[region]['im']), np.float64)
                for ilev in range(nlev):
                    mix_ratio[ilev] = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, orig_mix_ratio[ilev], True)

                ret_dict[region]['mixing_ratio'] = mix_ratio
                ret_dict[region]['pressure_boundaries'] = op_pres_levels
                ret_dict[region]['shape'] = mix_ratio.shape

        # Do we need to scale, because our inidate is earlier than the earliest CT field available?
        if self.ref_date != self.inidate:
            # What is the MBL average on the inidate?
            co2_mbl_inidate = self.GetAvgCO2(self.inidate)

            # What is the MBL average of the CT field on the reference date?
            ref_region = self.rcf.get('iniconc.CO2.ref.region')
            file_name = os.path.join(input_dir, filename_pre + ref_region + filename_post)
            with my_Dataset(file_name, 'r') as fid:
                ip_pres_levels = fid.variables['pressure'][hour_index] # on the boundaries
                orig_mix_ratio = fid.variables['co2'][hour_index]
                _, nlat, nlon = orig_mix_ratio.shape

            dS = self.diffArea(-90., 90., nlat, -180., 180., nlon)
            nlev_avg = orig_mix_ratio.shape[0]//4 # lowest fourth of the layers gives us ca. 160 hPa, which is good enough
            avg_mixing_pacific = np.average(orig_mix_ratio[:nlev_avg,:,0], weights=-np.diff(ip_pres_levels[:nlev_avg+1,:,0], axis=0), axis=0) # the column mixing
            avg_mixing_pacific = np.average(avg_mixing_pacific, weights=(ip_pres_levels[0,:,0]-ip_pres_levels[nlev_avg,:,0])*dS[:,0])
            avg_pres_thickness = np.average(ip_pres_levels[0,:,0]-ip_pres_levels[nlev_avg,:,0])

            print('Global MBL average CO2 mole fraction on %s was %.2f ppb'%(self.inidate.strftime('%d-%b-%Y'), co2_mbl_inidate))
            print('CT mole fraction field on %s, averaged over the lowest %.2f hPa over the Pacific = %.2f ppm'%(self.ref_date.strftime('%d-%b-%Y'), avg_pres_thickness/100.0, avg_mixing_pacific))
            print('Scaling CO2 field by %.5f to match'%(co2_mbl_inidate/avg_mixing_pacific))

            for region in self.region_names:
                ret_dict[region]['mixing_ratio'] = (co2_mbl_inidate/avg_mixing_pacific) * ret_dict[region]['mixing_ratio']

        return ret_dict

    def AssembleIniconc(self):
        """
        We need to fill the structure self.IniConc. Specifically, the following elements for all regions:
        self.IniConc[region][self.tracer]['mixing_ratio'] = mix_ratio
        self.IniConc[region][self.tracer]['pressure_boundaries'] = ip_pres_levels
        self.IniConc[region]['shape'] = mix_ratio.shape
        and one element globally:
        self.IniConc['type'] = 'mix'
        """
        data = self.Read_CT_molefrac()
        for region in self.region_names:
            self.IniConc[region][self.tracer]['mixing_ratio'] = data[region]['mixing_ratio']
            self.IniConc[region][self.tracer]['pressure_boundaries'] = data[region]['pressure_boundaries']
            self.IniConc[region]['shape'] = data[region]['shape']

        self.IniConc['type'] = 'mix'

    def AssembleIniconc_old(self):
        """
        We need to fill the structure self.IniConc. Specifically, the following elements for all regions:
        self.IniConc[region][self.tracer]['mixing_ratio'] = mix_ratio
        self.IniConc[region][self.tracer]['pressure_boundaries'] = ip_pres_levels
        self.IniConc[region]['shape'] = mix_ratio.shape
        and one element globally:
        self.IniConc['type'] = 'mix'
        """
        # Location of mole fraction files
        input_dir = self.rcf.get('iniconc.CO2.input.folder')
        # Which time step to read?
        hour_index = self.ref_date.hour//3 # it seems that in python 2.7.x '//' means integer division, like Py3k
        # The file names always have the zoom region 'nam1x1' or 'glb3x2' in them. For this reason, we can't
        # just read a 'filename pattern' but must read a prefix and postfix.
        filename_pre = self.ref_date.strftime(self.rcf.get('iniconc.CO2.filename.pre'))
        filename_post = self.ref_date.strftime(self.rcf.get('iniconc.CO2.filename.post'))
        for ireg, region in enumerate(self.region_names):
            shortname = self.rcf.get('my.region%1is'%(ireg+1)) # e.g., glb3x2 instead of glb300x200
            file_name = filename_pre + shortname + filename_post
            file_name = os.path.join(input_dir, file_name)
            if os.path.exists(file_name):
                # mixing ratio for this region already exists, just read it in
                with my_Dataset(file_name, 'r') as fid:
                    self.IniConc[region][self.tracer]['mixing_ratio'] = fid.variables['co2'][hour_index]
                    self.IniConc[region][self.tracer]['pressure_boundaries'] = fid.variables['pressure'][hour_index]
                    self.IniConc[region]['shape'] = fid.variables['co2'][hour_index].shape
            else:
                # If mole fraction field is not available from CT for a region, which region do we fall back to?
                ref_region = self.rcf.get('iniconc.CO2.ref.region')
                file_name = filename_pre + ref_region + filename_post
                file_name = os.path.join(input_dir, file_name)
                with my_Dataset(file_name, 'r') as fid:
                    ip_pres_levels = fid.variables['pressure'][hour_index]
                    orig_mix_ratio = fid.variables['co2'][hour_index]
                    nlev, nlat, nlon = orig_mix_ratio.shape

                # we assume reference region is global at some sort of resolution
                orig_lats = np.linspace(-90., 90., nlat+1)
                orig_lons = np.linspace(-180., 180., nlon+1)

                new_lats = self.lat_grid[region]
                new_lons = self.lon_grid[region]
                # we can use redistrib_flux.regrid_fluxes, because just like fluxes defined per unit area, both the surface
                # pressure and the mixing ratio need to be distributed with the surface area of the grid cells as weights
                sp = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, ip_pres_levels[0], True)
                op_pres_levels = np.zeros((nlev+1, sp.shape[0], sp.shape[1]), np.float64)
                for l in range(nlev+1):
                    op_pres_levels[l] = self.AT[l] + self.BT[l] * sp

                mix_ratio = np.zeros((nlev, self.zoom_info[region]['jm'], self.zoom_info[region]['im']), np.float64)
                for ilev in range(nlev):
                    mix_ratio[ilev] = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, orig_mix_ratio[ilev], True)

                self.IniConc[region][self.tracer]['mixing_ratio'] = mix_ratio
                self.IniConc[region][self.tracer]['pressure_boundaries'] = op_pres_levels
                self.IniConc[region]['shape'] = mix_ratio.shape

        # Do we need to scale, because our inidate is earlier than the earliest CT field available?
        if self.ref_date != self.inidate:
            # What is the MBL average on the inidate?
            co2_mbl_inidate = self.GetAvgCO2(self.inidate)

            # What is the MBL average of the CT field on the reference date?
            ref_region = self.rcf.get('iniconc.CO2.ref.region')
            file_name = os.path.join(input_dir, filename_pre + ref_region + filename_post)
            with my_Dataset(file_name, 'r') as fid:
                ip_pres_levels = fid.variables['pressure'][hour_index] # on the boundaries
                orig_mix_ratio = fid.variables['co2'][hour_index]
                _, nlat, nlon = orig_mix_ratio.shape

            dS = self.diffArea(-90., 90., nlat, -180., 180., nlon)
            nlev_avg = orig_mix_ratio.shape[0]//4 # lowest fourth of the layers gives us ca. 160 hPa, which is good enough
            avg_mixing_pacific = np.average(orig_mix_ratio[:nlev_avg,:,0], weights=-np.diff(ip_pres_levels[:nlev_avg+1,:,0], axis=0), axis=0) # the column mixing
            avg_mixing_pacific = np.average(avg_mixing_pacific, weights=(ip_pres_levels[0,:,0]-ip_pres_levels[nlev_avg,:,0])*dS[:,0])
            avg_pres_thickness = np.average(ip_pres_levels[0,:,0]-ip_pres_levels[nlev_avg,:,0])

            print('Global MBL average CO2 mole fraction on %s was %.2f ppb'%(self.inidate.strftime('%d-%b-%Y'), co2_mbl_inidate))
            print('CT mole fraction field on %s, averaged over the lowest %.2f hPa over the Pacific = %.2f ppm'%(self.ref_date.strftime('%d-%b-%Y'), avg_pres_thickness/100.0, avg_mixing_pacific))
            print('Scaling CO2 field by %.5f to match'%(co2_mbl_inidate/avg_mixing_pacific))

            for region in self.region_names:
                self.IniConc[region][self.tracer]['mixing_ratio'] = (co2_mbl_inidate/avg_mixing_pacific) * self.IniConc[region][self.tracer]['mixing_ratio']

        self.IniConc['type'] = 'mix'

class Miller_CO2(InitialConcentration):
    """
    This class creates the initial concentration field from CT2013 prior fields as produced by John Miller
    for the tracer CO2. John's files are all on 34 levels, while I want to use 25 levels, and I don't
    know how to regrid slopes. Therefore, I will convert John's masses into mixing ratios and then rebin.
    """
    def __init__(self, IniDate):
        InitialConcentration.__init__(self, IniDate)
        # The filename pattern can be, e.g., ${tm5.data.input.dir}/starting_fields/Miller/TM5_restart_%Y%m%d_%H%M_
        # It will be understood that we need to add something like '_glb3x2.nc' or '_nam1x1.nc' after it.
        self.iniconc_filePattern = self.rcf.get('iniconc.CO2.miller.input.filename')
        self.tracer_bg_name = self.rcf.get('iniconc.CO2.miller.CO2.bg.name')
        self.tracer_names = self.rcf.get('iniconc.CO2.miller.CO2.tracers').split()
        self.tracer = 'CO2'
        self.fscale = 657578.57

    def readFile(self, pick_time):
        file_prefix = pick_time.strftime(self.iniconc_filePattern)
        for i_reg,region in enumerate(self.region_names):
            reg_shortname = self.rcf.get('my.region%1is'%(i_reg+1))
            file_postfix = '%s.nc'%reg_shortname
            file_name = file_prefix + file_postfix
            # John's files exist for glb3x2 and nam1x1, so if we want a different region, e.g., nam3x2,
            # glb6x4 or eur1x1, we need to construct it from glb3x2
            if os.path.exists(file_name):
                with my_Dataset(file_name, 'r') as fid:
                    tracer_names = fid.variables['names'][:]
                    tracer_names = [''.join(t).strip() for t in tracer_names]
                    tracer_bg_index = tracer_names.index(self.tracer_bg_name)
                    bg = fid.variables['rm'][tracer_bg_index]
                    tracer_mass = zeros_like(bg)
                    tracer_mass += bg
                    print("Added index %i (tracer %s) as background"%(tracer_bg_index, tracer_names[tracer_bg_index]))
                    for tracer in self.tracer_names:
                        idx = tracer_names.index(tracer)
                        tracer_mass += (fid.variables['rm'][idx] - bg)
                        print("Added index %i (tracer %s) to background"%(idx, tracer_names[idx]))
                    print()
                    # read the airmass, which is not tracer-specific
                    airmass = fid.variables['m'][:]
                    # calculate the mixing ratio
                    mix_ratio = self.fscale * tracer_mass / airmass
                    # calculate the input pressure levels
                    at = fid.variables['at'][:]
                    bt = fid.variables['bt'][:] # first index is the surface
                    sp = fid.variables['sp'][:]
            else:
                # construct the mixing ratio from the glb3x2 field
                basename = os.path.basename(file_name)
                all_parts = basename.split('_')
                all_parts[-1] = 'glb3x2.nc'
                basename = '_'.join(all_parts)
                file_name = os.path.join(os.path.dirname(file_name), basename)
                with my_Dataset(file_name, 'r') as fid:
                    tracer_names = fid.variables['names'][:]
                    tracer_names = [''.join(t).strip() for t in tracer_names]
                    tracer_bg_index = tracer_names.index(self.tracer_bg_name)
                    bg = fid.variables['rm'][tracer_bg_index]
                    tracer_mass = zeros_like(bg)
                    tracer_mass += bg
                    for tracer in self.tracer_names:
                        idx = tracer_names.index(tracer)
                        tracer_mass += (fid.variables['rm'][idx] - bg)
                    # read the airmass, which is not tracer-specific
                    airmass = fid.variables['m'][:]
                    # calculate the mixing ratio
                    orig_mix_ratio = self.fscale * tracer_mass / airmass
                    # calculate the input pressure levels
                    at = fid.variables['at'][:]
                    bt = fid.variables['bt'][:] # first index is the surface
                    orig_sp = fid.variables['sp'][:]
                # now mix_ratio and sp are at global 3x2 resolution, select the relevation lateral section
                orig_lats = linspace(-90., 90., 91)
                orig_lons = linspace(-180., 180., 121)
                # we can use redistrib_flux.regrid_fluxes, because just like fluxes defined per unit area,
                # both the surface pressure and the mixing ratio need to be distributed with the surface area
                # of the grid cells as weights
                new_lats = self.lat_grid[region]
                new_lons = self.lon_grid[region]
                sp = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, orig_sp, True)
                mix_ratio = zeros((orig_mix_ratio.shape[0], self.zoom_info[region]['jm'], self.zoom_info[region]['im']), float64)
                for ilev in range(mix_ratio.shape[0]):
                    mix_ratio[ilev] = redistrib_flux.regrid_fluxes(orig_lats, orig_lons, new_lats, new_lons, orig_mix_ratio[ilev], True)

            # now rebin vertically, if needed
            if len(at) != len(self.AT):
                rebinv = True
            else:
                rebinv = (abs(at - self.AT).max() > 0.1) and (abs(bt - self.BT).max() > 1.0e-6)

            if rebinv:
                print("Different vertical grid, rebinning needed")

            ip_pres_levels = zeros((at.shape[0], sp.shape[0], sp.shape[1]), float64)
            for l in range(at.shape[0]):
                ip_pres_levels[l] = at[l] + bt[l] * sp
            # now calculate the output pressure levels
            op_pres_levels = zeros((self.nlev+1, sp.shape[0], sp.shape[1]), float64)
            for l in range(self.nlev+1):
                op_pres_levels[l] = self.AT[l] + self.BT[l] * sp
            orig_surface = average(mix_ratio, weights=-diff(ip_pres_levels, axis=0), axis=0)
            # now rebin the mixing ratio onto the new grid
            if rebinv:
                mix_ratio = interpolate_fields.rebin_3d( ip_pres_levels[::-1], mix_ratio[::-1], \
                    op_pres_levels[1:-1][::-1] )[::-1]
            # check the error made in rebinning
            new_surface = average(mix_ratio, weights=-diff(op_pres_levels, axis=0), axis=0)
            print('%s CO2 : Max rebinning difference = %12.5e'%(region, abs(orig_surface-new_surface).max()))
            self.IniConc[region][self.tracer]['mixing_ratio'] = mix_ratio
            if rebinv:
                self.IniConc[region][self.tracer]['pressure_boundaries'] = op_pres_levels
            else:
                self.IniConc[region][self.tracer]['pressure_boundaries'] = ip_pres_levels
            self.IniConc[region]['shape'] = mix_ratio.shape
        self.IniConc['type'] = 'mix'

    def AssembleIniconc(self):
        self.readFile(self.inidate)
