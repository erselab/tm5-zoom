#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import rc, os, glob, shutil, rc_arjo, string
from numpy import *
from random import choice
from netCDF4 import Dataset
from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta

from Postprocess_base import Postprocess
from Postprocess_CO2 import ObsPack_OCO2_ACOS

class Postprocess_NOAA_CO(Postprocess):

    def __init__(self, tm5Obj):
        Postprocess.__init__(self, tm5Obj)
        self.co_station_list = self.rcf.get('point.noaa.co.station.list')
        self.point_obs_file = self.rcf.get('output.point.infile')
        self.vpp_skeleton_file = self.rcf.get('vpp.skeleton.file')
        vpp_output_dir = self.rcf.get('vpp.output.dir')
        vpp_input_dir = self.rcf.get('vpp.input.dir')
        self.vpp_corr_dir = self.rcf.get('vpp.corr.dir')
        # Add something like 'CO/equatorial_asia/ml60/tropo25/IASI/2009120100/2010100100/' to the paths to make it unique
        unique_string = os.path.join(self.rcf.get('my.tracer.name'), self.rcf.get('my.zoom'),\
            self.rcf.get('ECLEVS'), self.rcf.get('LEVS'),\
            self.rcf.get('my.project'), self.tm5Obj.StartTime.strftime("%Y%m%d%H"),\
            self.tm5Obj.EndTime.strftime("%Y%m%d%H"))
        self.vpp_output_dir = os.path.join(vpp_output_dir, unique_string)
        self.vpp_input_dir = os.path.join(vpp_input_dir, unique_string)

    def copyVPPinputs(self, from_archive=False):
        """
        For CO inversions, for example over Boreal Eurasia, Equatorial Asia, or South East Asia, we want to aggregate
        over three-day periods, or maybe weekly periods. In that case, it's not efficient to put all those times by
        hand. Therefore, we write a new copyVPPinputs method to automate that process. There are also a few keys
        needed in the rc file. Therefore, we will copy vpp.rc into vpp_co.rc and add those keys.
        """
        archive_dir_name = self.archive_folder

        # Create a symlink within the input dir to point to the TM5 4DVAR run folder, and create the necessary directories
        if not os.path.isdir(self.vpp_input_dir):
            os.makedirs(self.vpp_input_dir)
            os.symlink(self.tm5Obj.output_dir, os.path.join(self.vpp_input_dir, '4dvar_run'))
        if not os.path.isdir(self.vpp_output_dir):
            os.makedirs(self.vpp_output_dir)
            os.symlink(self.tm5Obj.output_dir, os.path.join(self.vpp_output_dir, '4dvar_run'))
            os.symlink(archive_dir_name, os.path.join(self.vpp_output_dir, 'archive'))
        if not os.path.isdir(self.vpp_corr_dir):
            os.makedirs(self.vpp_corr_dir)

        # files can be copied from the run dir or the archive of results
        # the optimized state
        if from_archive:
            optim_output_file = os.path.join(archive_dir_name, 'outputs', os.path.basename(self.optim_output_file))
        else:
            optim_output_file = self.optim_output_file
        shutil.copy(optim_output_file, os.path.join(self.vpp_input_dir, os.path.basename(optim_output_file)))
        # The temporal correlation file
        if from_archive:
            temp_corr_file = os.path.join(archive_dir_name, 'inputs', 'temporal_correlation.nc4')
        else:
            temp_corr_file = os.path.join(self.outputdir, 'temporal_correlation.nc4')
        shutil.copy(temp_corr_file, os.path.join(self.vpp_input_dir, 'temporal_correlation.nc4'))
        # The zoomed and vec2ll files
        shutil.copy(os.path.join(self.rcf.get('my.run.dir'), 'Zoomed.nc4'), os.path.join(self.vpp_input_dir, 'Zoomed.nc4'))
        #vec2ll_files = glob.glob(os.path.join(self.rcf.get('my.run.dir'), 'vec2ll_*.nc'))
        #for infilename in vec2ll_files:
            #shutil.copy(infilename, self.vpp_input_dir)

        # Now make modifications to vpp.rc
        # First, read the rc file
        self.vpp_rc = rc_arjo.RcFile(self.vpp_skeleton_file, raw=True)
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
        # Also add the rectangular regions corresponding to the two inner zoom regions
        self.add_rectangular_regions()
        # Now add the VAR4D info
        self.add_var4d_info()

        # Write the vpp rc file, in two steps, to make sure everything is resolved
        temp_name = ''.join(choice(string.ascii_letters) for x in range(8))
        self.vpp_rc.WriteFile(temp_name)
        self.vpp_rc = rc_arjo.RcFile(temp_name)
        self.vpp_rc.WriteFile(self.vpp_rc_file)
        os.remove(temp_name)
        # soft-link the correlation matrices
        corr_pattern = os.path.join(self.rcf.get('correlation.inputdir'), 'Bh:*.nc')
        file_list = glob.glob(corr_pattern)
        for file_name in file_list:
            link_name = os.path.join(self.vpp_corr_dir, os.path.basename(file_name))
            if os.path.exists(link_name) and not os.path.islink(link_name):
                os.remove(link_name)
            if not os.path.exists(link_name):
                os.symlink(file_name, link_name)
        # copy the aggregation region definitions
        for mask_filename in ['t3_regions.nc', 't3_regions_extended.nc', 't3_regions_landsea.nc', 'country_masks.nc', 't3_regions_comprehensive.nc']:
            if os.path.isfile(os.path.join(self.vpp_home_dir, 'data', mask_filename)):
                shutil.copy(os.path.join(self.vpp_home_dir, 'data', mask_filename), os.path.join(self.vpp_corr_dir, mask_filename))

class Postprocess_CT2011(Postprocess):

    def __init__(self, tm5Obj):
        Postprocess.__init__(self, tm5Obj)
        self.tracer = 'CO2'
        self.vpp_skeleton_file = self.rcf.get('vpp.skeleton.file')
        vpp_output_dir = self.rcf.get('vpp.output.dir')
        vpp_input_dir = self.rcf.get('vpp.input.dir')
        self.vpp_corr_dir = self.rcf.get('vpp.corr.dir')
        # Add something like 'CO/equatorial_asia/ml60/tropo25/IASI/2009120100/2010100100/' to the paths to make it unique
        unique_string = os.path.join(self.rcf.get('my.tracer'), self.rcf.get('my.zoom'),\
            self.rcf.get('ECLEVS'), self.rcf.get('LEVS'),\
            self.rcf.get('my.project'), self.tm5Obj.StartTime.strftime("%Y%m%d%H"),\
            self.tm5Obj.EndTime.strftime("%Y%m%d%H"))
        self.vpp_output_dir = os.path.join(vpp_output_dir, unique_string)
        self.vpp_input_dir = os.path.join(vpp_input_dir, unique_string)

    def copyVPPinputs(self, from_archive=False):
        """
        For CO2 inversions, for example with RemoTeC 2.1 and surface flasks, we want to aggregate over
        monthly periods. It's not efficient to put all those times by hand in the VPP rc file. Therefore,
        we write a new copyVPPinputs method to automate that process. There are also a few keys
        needed in the rc file. Therefore, we will copy vpp.rc into vpp_co2.rc and add those keys.
        """
        # Create a symlink within the input dir to point to the TM5 4DVAR run folder
        if not os.path.isdir(self.vpp_input_dir):
            os.makedirs(self.vpp_input_dir)
        symlink_name = os.path.join(self.vpp_input_dir, '4dvar_run')
        if os.path.exists(symlink_name) or os.path.islink(symlink_name):
            os.remove(symlink_name)
        os.symlink(self.tm5Obj.output_dir, symlink_name)
        if not os.path.isdir(self.vpp_output_dir):
            os.makedirs(self.vpp_output_dir)
        symlink_name = os.path.join(self.vpp_output_dir, '4dvar_run')
        if os.path.exists(symlink_name) or os.path.islink(symlink_name):
            os.remove(symlink_name)
        os.symlink(self.tm5Obj.output_dir, symlink_name)
        if not os.path.isdir(self.vpp_corr_dir):
            os.makedirs(self.vpp_corr_dir)
        # files can be copied from the run dir or the archive of results
        # the optimized state
        if from_archive:
            optim_output_file = os.path.join(self.archive_folder, 'outputs', os.path.basename(self.optim_output_file))
        else:
            optim_output_file = self.optim_output_file
        shutil.copy(optim_output_file, os.path.join(self.vpp_input_dir, os.path.basename(optim_output_file)))
        # The temporal correlation file
        if from_archive:
            temp_corr_file = os.path.join(self.archive_folder, 'inputs', 'temporal_correlation.nc4')
        else:
            temp_corr_file = os.path.join(self.outputdir, 'temporal_correlation.nc4')
        shutil.copy(temp_corr_file, os.path.join(self.vpp_input_dir, 'temporal_correlation.nc4'))
        # The zoomed and vec2ll files
        shutil.copy(os.path.join(self.rcf.get('my.run.dir'), 'Zoomed.nc4'), os.path.join(self.vpp_input_dir, 'Zoomed.nc4'))
        #vec2ll_files = glob.glob(os.path.join(self.rcf.get('my.run.dir'), 'vec2ll_*.nc'))
        #for infilename in vec2ll_files:
            #shutil.copy(infilename, self.vpp_input_dir)

        # Now make modifications to vpp.rc
        # First, read the rc file
        self.vpp_rc = rc_arjo.RcFile(self.vpp_skeleton_file, raw=True)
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
        # Now add the VAR4D info
        self.add_var4d_info()
        # Write the vpp rc file, in two steps, to make sure everything is resolved
        temp_name = ''.join(choice(string.ascii_letters) for x in range(8))
        self.vpp_rc.WriteFile(temp_name)
        self.vpp_rc = rc_arjo.RcFile(temp_name)
        self.vpp_rc.WriteFile(self.vpp_rc_file)
        os.remove(temp_name)
        # soft-link the correlation matrices
        corr_pattern = os.path.join(self.rcf.get('correlation.inputdir'), 'Bh:*.nc')
        file_list = glob(corr_pattern)
        for file_name in file_list:
            link_name = os.path.join(self.vpp_corr_dir, os.path.basename(file_name))
            if os.path.exists(link_name) and not os.path.islink(link_name):
                os.remove(link_name)
            if not os.path.exists(link_name):
                os.symlink(file_name, link_name)
        # copy the aggregation region definitions
        for mask_filename in ['t3_regions.nc', 't3_regions_extended.nc', 't3_regions_landsea.nc', 'country_masks.nc', 't3_regions_comprehensive.nc']:
            if os.path.isfile(os.path.join(self.vpp_home_dir, 'data', mask_filename)):
                shutil.copy(os.path.join(self.vpp_home_dir, 'data', mask_filename), os.path.join(self.vpp_corr_dir, mask_filename))
