#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

from Emissions_base import Emissions
from helper_functions import my_Dataset
from tm5_utils import redistrib_flux
import numpy as np
import calendar

class SF6_NOAA(Emissions):

    def __init__(self, *args, **kwargs):
        super(SF6_NOAA, self).__init__(*args, **kwargs)
        self.tracer = 'SF6'
        self.monthly_emis = dict.fromkeys(self.zoom_regions_names)
        self.cur_month = None

    def Monthly_SF6(self, start_time, region):
        if (start_time.year, start_time.month) != self.cur_month:
            file_patt = self.rcf.get('SF6.monthly.file.NOAA')
            file_name = start_time.strftime(file_patt)
            var_name = 'edgarpattern_noaatotal_%i'%start_time.month

            with my_Dataset(file_name, 'r') as fid:
                emis = fid.variables[var_name][:] # Kg SF6/grid cell/month

            nlat, nlon = emis.shape
            emis = emis/self.dS_m2[(nlat,nlon)] # Kg SF6/m^2/month

            total_seconds = calendar.monthrange(start_time.year, start_time.month)[1] * 86400.0
            emis = emis/total_seconds # Kg SF6/m^2/sec

            ip_lats = np.linspace(-90., 90., nlat+1)
            ip_lons = np.linspace(-180., 180., nlon+1)
            for reg in self.zoom_regions_names:
                op_lats = self.lat_grid[reg]
                op_lons = self.lon_grid[reg]
                self.monthly_emis[reg] = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in Kg SF6/cell/sec

            self.cur_month = (start_time.year, start_time.month)

        return self.monthly_emis[region]

class SF6_GMAO(Emissions):

    def __init__(self, *args, **kwargs):
        super(SF6_GMAO, self).__init__(*args, **kwargs)
        self.tracer = 'SF6'
        self.monthly_emis = dict.fromkeys(self.zoom_regions_names)
        self.cur_month = None

    def LatEdges(self, nlat):
        dlat = 180.0/(nlat-1) # spacing in the bulk of the grid
        edge_sp = -90.0 - dlat/2.0
        edge_np = 90.0 + dlat/2.0
        lat_edges = np.linspace(edge_sp, edge_np, nlat+1)
        lat_edges[0] = -90.0
        lat_edges[-1]= 90.0
        return lat_edges

    def Monthly_SF6(self, start_time, region):
        if (start_time.year, start_time.month) != self.cur_month:
            file_patt = self.rcf.get('SF6.monthly.file.GMAO')
            file_name = start_time.strftime(file_patt)

            with my_Dataset(file_name, 'r') as fid:
                emis = fid.variables['sf6'][start_time.month] # Kg SF6/m^2/sec
                nlat_in = len(fid.dimensions['lat'])
                nlon_in = len(fid.dimensions['lon'])

            ip_lats = self.LatEdges(nlat_in)

            # The lon_edges will take a bit of work, because the Greenwich meridian passes through the middle of grid cells
            ip_lons = np.linspace(-180., 180., nlon_in+1)
            # Now the 'emis' array will have to be massaged to shift the emissions by half a grid spacing zonally
            new_emis = np.zeros_like(emis)
            # new_emis[:,0] should be 0.5*(emis[:,0] + emis[:,1])
            # new_emis[:,1] should be 0.5*(emis[:,1] + emis[:,2])
            # ...
            # new_emis[:,-1] should be 0.5*(emis[:,-1] + emis[:,0])
            for i in range(-1,nlon_in-1):
                new_emis[:,i] = 0.5*(emis[:,i] + emis[:,i+1])

            for reg in self.zoom_regions_names:
                op_lats = self.lat_grid[reg]
                op_lons = self.lon_grid[reg]
                self.monthly_emis[reg] = redistrib_flux.regrid_fluxes(ip_lats,ip_lons,op_lats,op_lons,new_emis,False) # in Kg SF6/cell/sec

            self.cur_month = (start_time.year, start_time.month)

        return self.monthly_emis[region]
