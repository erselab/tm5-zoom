#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import os.path 

from numpy import *
from datetime import timedelta
from calendar import monthrange
from contextlib import contextmanager
from tm5_utils import redistrib_flux
from tables import openFile
import calendar

from Emissions_base import Emissions  

@contextmanager
def nested_break():
    class NestedBreakException(Exception):
        pass
    try:
        yield NestedBreakException
    except NestedBreakException:
        pass

class Emission_Factor_Ratio(Emissions):
    """
    Class that deals with emission conversion factors between species. For now it is defined to convert biomass burning CO to CO2. 
    COemis = CarbonBurned x CO_EmissionFactor and CO2emis = CarbonBurned x CO2_EmissionFactor
    Here we define the emission factor ratio = CO2_EmissionFactor / CO_EmissionFactor that allows us to convert CO to CO2 emissions.
    CO and CO2 emission factors depend on many environmental parameters and are in general anticorelated (see Thijs van Leeuwen, 2011).
    Biomass burning inventories generally use fixed factors per biome.
    For now implemented GFED4 emission factors. Warning - they are only available when and where CarbonBurned is not 0, so they should only be used with GFED4 emissions.
    """
    def __init__(self,tfr,tto,categ,StartTime, EndTime):
        Emissions.__init__(self, StartTime, EndTime)
        self.categ = categ
        self.tracer_from = tfr
        self.tracer_to = tto
        self.GFED4_DM_file = self.rcf.get('GFED4.dry_matter.file')
        self.GFED4_emission_factor_file = self.rcf.get('GFED4.emission_factors')
        self.gfed4_emis_factors = {}
        self.gfed4_cur_ym = None

    def parseGFED4EmisFactors(self,tracer):
        with open(self.GFED4_emission_factor_file, 'r') as fid:
            # first two lines are junk
            _ = fid.readline() ; _ = fid.readline()
            header = fid.readline()
            all_lines = fid.readlines()
            categories = header.split()[1:]
            correct_line = ''
            for line in all_lines:
                if line.split()[0] == tracer:
                    correct_line = line
            factors = correct_line.split()[1:]
        gfed4_emis_factors = {}
        for c,f in zip(categories, factors):
            gfed4_emis_factors[c] = float(f)
        return gfed4_emis_factors

    def readGFED4Partitioning(self, fid, part_node):
        part_dict = dict.fromkeys(self.gfed4_emis_factors['CO2'].keys())
        for part in part_dict.keys():
            node_name = os.path.join(part_node, part)
            part_dict[part] = float64(flipud(fid.getNode(node_name).read()))
        # make sure that the total across all partitions is either zero or one
        tot_arr = zeros_like(part_dict.values()[0])
        for part in part_dict.values():
            tot_arr += part
        # If the total is zero, do not divide by that, divide by 1 instead
        tot_arr = where(tot_arr < 1.0E-3, 1.0, tot_arr)
        for categ, part in part_dict.items():
            part_dict[categ] = part/tot_arr
        return part_dict

    def ratioBiomassBurning_GFED4(self, ts, te, region):
        """
        GFED4 emissions consist of
        (a) GFED4_emissions_BETA_YYYY.hdf5, which contains the dry matter burnt per 0.25x0.25 grid box in g DM/m^2/month,
            for each month. The files also apparently contain burnt carbon, but we should not use those (it seems).
        (b) The partitioning of the burnt dry matter into categories DEFO, BORF, AGRI, TEMF, GRAS, PEAT and DEGR. These are
            mass fractions which sum up to 1 or 0 for each pixel.
        (c) For each species (including CO), an emission factor for each of the above categories, giving grams of the species
            emitted per Kg of dry matter burned.
        Read here (b) and (c), and build grid-scale emission ratios of CO2/CO
        """
        if len(self.gfed4_emis_factors.keys()) == 0:
            self.gfed4_emis_factors[self.tracer_from] = self.parseGFED4EmisFactors(self.tracer_from) # grams CO/Kg dry matter
            self.gfed4_emis_factors[self.tracer_to] = self.parseGFED4EmisFactors(self.tracer_to) # grams CO/Kg dry matter

        array_dict = {}
        cur_time = ts
        while cur_time < te:
            if (cur_time.year, cur_time.month) != self.gfed4_cur_ym:
                month_file = cur_time.strftime(self.GFED4_DM_file)
                fid = openFile(month_file, 'r')
                node_name = cur_time.strftime('/fire/DM/partitioning/%m')
                part_dict = self.readGFED4Partitioning(fid, node_name) # contains fraction per category, 720x1440
                fid.close()
                self.month_ef = {}
                for tracer in [self.tracer_from, self.tracer_to]:
                    self.month_ef[tracer] = 0.0
                    for category, ef in self.gfed4_emis_factors[tracer].items():
                        self.month_ef[tracer] = self.month_ef[tracer] + part_dict[category] * ef # grams CO or CO2 / Kg dry matter
                self.gfed4_cur_ym = (cur_time.year, cur_time.month)
            num_days_in_month = monthrange(cur_time.year, cur_time.month)[1]
            array_dict[cur_time] = [self.month_ef[self.tracer_from]*num_days_in_month* 86400.0,self.month_ef[self.tracer_to]*num_days_in_month* 86400.0] # for averaging later
            cur_time += timedelta(days=1)

        total_ef_from = zeros(self.month_ef[self.tracer_to].shape, float64)
        total_ef_to = zeros(self.month_ef[self.tracer_to].shape, float64)
        for emis in array_dict.values():
            total_ef_from += emis[0]
            total_ef_to += emis[1]
        # mean EF is now the total 
        num_secs = te-ts
        num_secs = num_secs.days * 86400.0 + num_secs.seconds
        total_ef_to = total_ef_to/num_secs 
        total_ef_from = total_ef_from/num_secs 
        del array_dict

        nlat, nlon = total_ef_to.shape
        ip_lats = linspace(-90., 90., nlat+1)
        ip_lons = linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]
        regr_ef_to = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_ef_to, True) # now in Kg CO/grid cell/sec
        regr_ef_from = redistrib_flux.regrid_flux_submul(ip_lats, ip_lons, op_lats, op_lons, total_ef_from, True) # now in Kg CO/grid cell/sec
        #regr_ef_to2 = where(regr_ef_to < 1.0E-3, 0., regr_ef_to)
        regr_ef_from2 = where(regr_ef_from < 1.0E-3, 1., regr_ef_from)

        return regr_ef_to/regr_ef_from2

