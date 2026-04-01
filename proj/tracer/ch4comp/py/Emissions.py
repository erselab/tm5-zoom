# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

from Emissions_base import Emissions
from helper_functions import my_Dataset
from tm5_utils import redistrib_flux
import numpy as np
import calendar, os
from datetime import datetime
from netCDF4 import Dataset

class Schwietzke_emis(Emissions):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_emis, self).__init__(*args, **kwargs)
        self.ids_flux_folder = self.rcf.get('schwietzke.ids.flux.folder') # should point to, e.g., /discover/nobackup/projects/tm5var4d/tm5_inputs/fluxes/CH4/IDS/fluxes/v1
        self.ids_isotope_folder = self.rcf.get('schwietzke.ids.isotope.folder')
        self.H_at_wt = 1.0079
        self.r_std = self.rcf.get('r_std.c13h4.to.c12h4', 'float')
        # Are we creating emissions of 12CH4 or 13CH4?
        self.iso_is_c13 = self.rcf.get('my.tracer.name').lower().startswith('c13')
        self.region_names = self.rcf.get('regions').split()

    def WriteSoilSinkMap(self, region, overwrite=True):
        soil_sink_file = os.path.join(self.rcf.get('input.dir'), 'soil_sink_map_%s.nc'%region)
        if os.path.exists(soil_sink_file) and (not overwrite):
            print("Not overwriting existing soil sink map %s"%soil_sink_file)
            return

        dir_name = os.path.dirname(soil_sink_file)
        if not os.path.isdir(dir_name):
            os.makedirs(dir_name)

        nlat_out = len(self.lat_grid[region])-1
        nlon_out = len(self.lon_grid[region])-1

        soil_sink_type = self.rcf.get('ch4.soil_sink.type') # 'lori' or 'qianlai'
        soil_sink_patt = self.rcf.get('ch4.soil_sink.pattern')

        if soil_sink_type == 'lori':
            months = list(range(1,13))
            sink_data = dict.fromkeys(months)
            for month in months:
                num_days = calendar.monthrange(2012, month)[1]
                sink_data[month] = np.zeros((num_days, nlat_out, nlon_out), np.float64)
                for day in range(1, num_days+1):
                    file_name = datetime(2012, month, day).strftime(soil_sink_patt)

                    emis = np.loadtxt(file_name) # Kg/cell/day
                    nlat, nlon = emis.shape
                    dS = self.dS_m2[(nlat,nlon)]
                    emis = 1000.0 * emis/dS # now grams/m^2/day

                    ip_lats = np.linspace(-90., 90., nlat+1)
                    ip_lons = np.linspace(-180., 180., nlon+1)
                    op_lats = self.lat_grid[region]
                    op_lons = self.lon_grid[region]

                    new_emis = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,True) # in grams/m^2/day
                    sink_data[month][day-1] = new_emis

            group_var = {'name': 'month', 'value': months}

        elif soil_sink_type == 'qianlai':
            min_year = self.rcf.get('ch4.soil_sink.qianlai.min_year', 'int')
            max_year = self.rcf.get('ch4.soil_sink.qianlai.max_year', 'int')
            years = list(range(min_year, max_year+1))
            sink_data = dict.fromkeys(years)
            for year in years:
                sink_data[year] = np.zeros((12, nlat_out, nlon_out), np.float64)
                for month in range(1,13):
                    file_name = datetime(year, month, 1).strftime(soil_sink_patt)

                    emis = np.loadtxt(file_name) # Tg/cell/month
                    nlat, nlon = emis.shape
                    dS = self.dS_m2[(nlat,nlon)]
                    emis = 1.0E12 * 12 * emis/dS/365.25 # now grams/m^2/day

                    ip_lats = np.linspace(-90., 90., nlat+1)
                    ip_lons = np.linspace(-180., 180., nlon+1)
                    op_lats = self.lat_grid[region]
                    op_lons = self.lon_grid[region]

                    new_emis = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,True) # in grams/m^2/day
                    sink_data[year][month-1] = new_emis

            group_var = {'name': 'year', 'value': years}

        with my_Dataset(soil_sink_file, 'w') as fid:
            fid.createDimension('lats', nlat_out)
            fid.createDimension('lons', nlon_out)
            fid.createDimension('periods', len(group_var['value']))

            v = fid.createVariable(group_var['name'], np.int16, ('periods',))
            v[:] = group_var['value']

            for granule in group_var['value']:
                group_name = '%s_%04i'%(group_var['name'], granule)
                gid = fid.createGroup(group_name)
                gid.createDimension('sub_period', sink_data[granule].shape[0])

                v = gid.createVariable('sink', np.float64, ('sub_period', 'lats', 'lons'), zlib=True, complevel=6, shuffle=True)
                v[:] = sink_data[granule]

        print('Soil sink map for region %s written to %s'%(region, soil_sink_file))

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
        return ret_iso

    def ReadPattern(self, cat_name):
        self.flux_pattern = self.rcf.get('schwietzke.ids.%s.pattern'%cat_name).split()
        self.isotope_pattern = self.rcf.get('schwietzke.ids.%s.isotope'%cat_name).split()
        if len(self.flux_pattern) != len(self.isotope_pattern):
            raise RuntimeError('Number of isotope patterns and flux patterns do not match for category %s'%cat_name)
        num_patterns = len(self.flux_pattern)
        if 'schwietzke.ids.%s.scale'%cat_name in self.rcf:
            scales = self.rcf.get('schwietzke.ids.%s.scale'%cat_name).split()
            self.scale = [float(s) for s in scales]
        else:
            self.scale = np.ones(num_patterns, np.float64)

    def ReadFile(self, flux_file, isotope_file, region, year):
        # This assumes that emissions are in units of mass/yr/cell. The mass could be Kg, g, Tg, doesn't matter.
        # We do need to input the year, in order to convert from per year to per second.
        emis = np.loadtxt(flux_file) # This is mass of CH4, not mass of C
        if np.any(np.isnan(emis)):
            emis[np.isnan(emis)] = 0.0

        if self.iso_is_c13 and isotope_file is not None:
            iso = self.ReadIsotopeSig(isotope_file) / 1000.0 # get rid of the factor of 1000
            # debug
            if self.tracer == 'oilgas':
                print('Isotope signature corresponding to %s is %.2f'%(os.path.basename(flux_file), iso.mean()*1000.0))
            # end debug
            if np.any(np.isnan(iso)):
                # check if the isotope signature is zero only where emissions are zero
                nan_iso = np.isnan(iso)
                if np.abs(emis[nan_iso]).max() > 1.0E-10:
                    raise RuntimeError('Non-zero emission in %s where isotope signature is NaN in %s'%(flux_file, isotope_file))
                iso[nan_iso] = -1.0
            R = self.r_std * (iso + 1.0) # C13/C12 molar ratio
            m_c12h4 = 12.0 + 4.0*self.H_at_wt
            m_c13h4 = 13.0 + 4.0*self.H_at_wt
            R = R * m_c13h4/m_c12h4 # C13H4/C12H4 mass ratio
            emis = emis * R / (R+1.0) # just C13H4 now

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

    def ReadEmis(self, start_time, region):
        emis = 0.0
        for flux_pattern, isotope_pattern, scale in zip(self.flux_pattern, self.isotope_pattern, self.scale):
            flux_file = os.path.join(self.ids_flux_folder, start_time.strftime(flux_pattern))
            isotope_file = os.path.join(self.isotope_folder, start_time.strftime(isotope_pattern))
            emis = emis + scale * self.ReadFile(flux_file, isotope_file, region, start_time.year)
        return emis

class Schwietzke_bg(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_bg, self).__init__(*args, **kwargs)
        self.tracer = 'bgrnd'

    def ReadEmis(self, start_time, region):
        nlat = len(self.lat_grid[region])-1
        nlon = len(self.lon_grid[region])-1
        return np.zeros((nlat, nlon), np.float64)

class Schwietzke_oilgas(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_oilgas, self).__init__(*args, **kwargs)
        self.tracer = 'oilgas'
        self.ReadPattern('oilgas')

class Schwietzke_coal(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_coal, self).__init__(*args, **kwargs)
        self.tracer = 'coal'
        self.ReadPattern('coal')

class Schwietzke_biomass(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_biomass, self).__init__(*args, **kwargs)
        self.tracer = 'bburn'
        self.ReadPattern('biomass')

class Schwietzke_geologic(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_geologic, self).__init__(*args, **kwargs)
        self.tracer = 'geo'
        self.ReadPattern('geologic')

class Schwietzke_rice(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_rice, self).__init__(*args, **kwargs)
        self.tracer = 'rice'
        self.ReadPattern('rice')

class Schwietzke_ruminant(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_ruminant, self).__init__(*args, **kwargs)
        self.tracer = 'rum'
        self.ReadPattern('ruminant')

class Schwietzke_biofuel(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_biofuel, self).__init__(*args, **kwargs)
        self.tracer = 'biof'
        self.ReadPattern('biofuel')

class Schwietzke_termite(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_termite, self).__init__(*args, **kwargs)
        self.tracer = 'onat'
        self.ReadPattern('termite')

class Schwietzke_waste(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_waste, self).__init__(*args, **kwargs)
        self.tracer = 'waste'
        self.ReadPattern('waste')

class Schwietzke_wetland(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_wetland, self).__init__(*args, **kwargs)
        self.tracer = 'wetl'
        self.ReadPattern('wetland')
        self.soil_sink_written = {}
        for region in self.region_names:
            self.soil_sink_written[region] = False

    def ReadEmis(self, start_time, region):
        if not self.soil_sink_written[region]:
            self.WriteSoilSinkMap(region)
            self.soil_sink_written[region] = True

        emis = 0.0
        for flux_pattern, isotope_pattern, scale in zip(self.flux_pattern, self.isotope_pattern, self.scale):
            flux_file = os.path.join(self.ids_flux_folder, start_time.strftime(flux_pattern))
            isotope_file = os.path.join(self.isotope_folder, start_time.strftime(isotope_pattern))
            emis = emis + scale * self.ReadFile(flux_file, isotope_file, region, start_time.year)
        return emis

class Schwietzke_wetland_perturbed(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_wetland_perturbed, self).__init__(*args, **kwargs)
        self.tracer = 'wetl'
        self.ReadPattern('wetland')
        self.soil_sink_written = {}
        for region in self.region_names:
            self.soil_sink_written[region] = False

    def ReadEmis(self, start_time, region):
        if not self.soil_sink_written[region]:
            self.WriteSoilSinkMap(region)
            self.soil_sink_written[region] = True

        emis = 0.0
        for flux_pattern, isotope_pattern, scale in zip(self.flux_pattern, self.isotope_pattern, self.scale):
# zip lets you iterate over multiple interators together,  stuff being interated needs to match up
#            print(start_time.strftime(flux_pattern),start_time.year,start_time.strftime(flux_pattern)[21:25])
            flux_file = os.path.join(self.ids_flux_folder, start_time.strftime(flux_pattern))
            isotope_file = os.path.join(self.isotope_folder, start_time.strftime(isotope_pattern))
            emis = emis + scale * self.ReadFile(flux_file, isotope_file, region, start_time.year)

            nlat,nlon=np.shape(emis)
            lat,dxy = self.Geometry(nlat,nlon)

            emis2=np.zeros([nlat,nlon])
            newfilestring=start_time.strftime(flux_pattern).replace(str(start_time.year),"1986")
            newfilestring2=start_time.strftime(isotope_pattern).replace(str(start_time.year),"1986")
            flux_file = os.path.join(self.ids_flux_folder, newfilestring)
            isotope_file = os.path.join(self.isotope_folder, newfilestring2)
# read in repeating year: 1986
            emis2 = emis2 + scale * self.ReadFile(flux_file, isotope_file, region, 1986)
#        print(np.shape(emis))

## Perturbation:  Quadruple emissions in Arctic, subtract this equally from non-Arctic latitudes
#  Perturbation:  hold emissions constant to 1986
## units:  mass(kg,Tg, or g)/ sec/gridcell
# for this run, p is where arctic wetland emissions are constant, the rest of world will vary as in control run
        tot_arctic=0.0
        tot_arctic_p=0.0
        tot_rest=0.0
        tot_rest_p=0.0
        for i in range(nlat):
           if (lat[i] >= 60.):
             tot_arctic=tot_arctic+np.sum(emis[i,:])*86400.*365.*1.e-9
#             emis[i,:]=emis[i,:]*3.
             emis[i,:]=emis2[i,:]
# zero out arctic emissions
             emis[i,:]=0.0
             tot_arctic_p=tot_arctic_p+np.sum(emis[i,:])*86400.*365.*1.e-9
           if (lat[i] < 60.):
            tot_rest=tot_rest+np.sum(emis[i,:])*86400.*365.*1.e-9

## what is the emission difference?
        d_arctic=(tot_arctic_p-tot_arctic)/12.
#        print(tot_arctic/12.,tot_arctic_p/12.,d_arctic,tot_rest/12.,d_arctic/(tot_rest/12.))
#        print(d_arctic)
# subtract Arctic increase from rest of world
#        for i in range(nlat):
#           if (lat[i] < 60.):
#             emis[i,:]=emis[i,:]-emis[i,:]*d_arctic/(tot_rest/12.)
#             tot_rest_p=tot_rest_p+np.sum(emis[i,:])*86400.*365.*1.e-9
#
#        print(tot_rest_p/12.)

        return emis

    def Geometry(self,nlat,nlon):
        dlat=180//nlat
        dlon=360//nlon
        lat=np.zeros(nlat)
        for i in range(nlat):
          lat[i]=-90+dlat/2.+i*dlat
#          print('center lat',i,lat[i])
        radius=6.371e6  # the earth radius in meters
        pi=3.14159265358979
        deg2rad=pi/180.
        lat1=-90.0*deg2rad
        dx=dlon*deg2rad
        dy=dlat*deg2rad
        dxy=np.zeros(nlat)
        tot_area=0.0
        for j in range(nlat):
           dxy[j] = dx * (np.sin(lat1+dy)-np.sin(lat1))*radius**2
           lat1 = lat1+dy
           tot_area = tot_area + dxy[j]*nlon
#           print(j,dxy[j],tot_area)
        return lat,dxy


class Schwietzke_wetland_trend(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(Schwietzke_wetland_trend, self).__init__(*args, **kwargs)
        self.tracer = 'wetl'
        self.ReadPattern('wetland')
        self.soil_sink_written = {}
        for region in self.region_names:
            self.soil_sink_written[region] = False

    def ReadEmis(self, start_time, region):
        if not self.soil_sink_written[region]:
            self.WriteSoilSinkMap(region)
            self.soil_sink_written[region] = True

        emis = 0.0
        for flux_pattern, isotope_pattern, scale in zip(self.flux_pattern, self.isotope_pattern, self.scale):
# zip lets you iterate over multiple interators together,  stuff being interated needs to match up
#            print(start_time.strftime(flux_pattern),start_time.year,start_time.strftime(flux_pattern)[21:25])
            flux_file = os.path.join(self.ids_flux_folder, start_time.strftime(flux_pattern))
            isotope_file = os.path.join(self.isotope_folder, start_time.strftime(isotope_pattern))
            emis = emis + scale * self.ReadFile(flux_file, isotope_file, region, start_time.year)

            nlat,nlon=np.shape(emis)
            lat,dxy = self.Geometry(nlat,nlon)

            emis2=np.zeros([nlat,nlon])
            newfilestring=start_time.strftime(flux_pattern).replace(str(start_time.year),"1986")
            newfilestring2=start_time.strftime(isotope_pattern).replace(str(start_time.year),"1986")
            flux_file = os.path.join(self.ids_flux_folder, newfilestring)
            isotope_file = os.path.join(self.isotope_folder, newfilestring2)
# read in repeating year: 1986
            emis2 = emis2 + scale * self.ReadFile(flux_file, isotope_file, region, 1986)
#        print(np.shape(emis))

# Step 1:  Hold emissions constant at 1986 levels.
## units:  mass(kg,Tg, or g)/ sec/gridcell
# for this run, p is where arctic wetland emissions are constant, the rest of world will vary as in control run
        tot_arctic=0.0
        tot_arctic_p=0.0
        tot_rest=0.0
        tot_rest_p=0.0
        for i in range(nlat):
           if (lat[i] >= 60.):
             tot_arctic=tot_arctic+np.sum(emis[i,:])*86400.*365.*1.e-9
#             emis[i,:]=emis[i,:]*3.
             emis[i,:]=emis2[i,:]
# zero out arctic emissions
             tot_arctic_p=tot_arctic_p+np.sum(emis[i,:])*86400.*365.*1.e-9
           if (lat[i] < 60.):
            tot_rest=tot_rest+np.sum(emis[i,:])*86400.*365.*1.e-9

## what is the emission difference?
        d_arctic=(tot_arctic_p-tot_arctic)/12.
#        print(tot_arctic/12.,tot_arctic_p/12.,d_arctic,tot_rest/12.,d_arctic/(tot_rest/12.))
#        print(d_arctic)
# subtract Arctic increase from rest of world
#        for i in range(nlat):
#           if (lat[i] < 60.):
#             emis[i,:]=emis[i,:]-emis[i,:]*d_arctic/(tot_rest/12.)
#             tot_rest_p=tot_rest_p+np.sum(emis[i,:])*86400.*365.*1.e-9
#
#        print(tot_rest_p/12.)

#Step 2: Add a trend
#        emitot=0.0
#        for j in range(nlat):
#          if (lat[j] >= 60.):
#            for i in range(nlon):
#              emitot=emitot+emis[j,i]*86400.*365.*1.e-9/12.
#        print('total before trend=',emitot)
#        xtrend=0.2*(start_time.year-1984.0)
        xtrend=0.5*(start_time.year-1984.0)
#        print('xtrend=',xtrend,start_time.year,start_time.month)
#        xtrend=xtrend*1.e9/(86400.*365.)
        xtrend=xtrend*1.e9/(86400.*122.)
        warea=0.0

        if (start_time.month >= 5) and (start_time.month < 10.):
           for j in range(nlat):
             if (lat[j] >= 60.):
                for i in range(nlon):
                   if (emis[j,i] > 0.0): warea=warea+dxy[j]

# spread extra ch4 emissions evenly over arctic during growing season

           for j in range(nlat):
             if (lat[j] >= 60.):
              for i in range(nlon):
                if (emis[j,i] > 0.0): emis[j,i]=emis[j,i]+xtrend*dxy[j]/warea

#        emitot=0.0
#        for j in range(nlat):
#          if (lat[j] >= 60.):
#            for i in range(nlon):
#              emitot=emitot+emis[j,i]*86400.*365.*1.e-9/12.
#
#        print('total after trend=',emitot)


        return emis

    def Geometry(self,nlat,nlon):
        dlat=180//nlat
        dlon=360//nlon
        lat=np.zeros(nlat)
        for i in range(nlat):
          lat[i]=-90+dlat/2.+i*dlat
#          print('center lat',i,lat[i])
        radius=6.371e6  # the earth radius in meters
        pi=3.14159265358979
        deg2rad=pi/180.
        lat1=-90.0*deg2rad
        dx=dlon*deg2rad
        dy=dlat*deg2rad
        dxy=np.zeros(nlat)
        tot_area=0.0
        for j in range(nlat):
           dxy[j] = dx * (np.sin(lat1+dy)-np.sin(lat1))*radius**2
           lat1 = lat1+dy
           tot_area = tot_area + dxy[j]*nlon
#           print(j,dxy[j],tot_area)
        return lat,dxy


class gcp_wetland(Schwietzke_emis):

    def __init__(self, *args, **kwargs):
        super(gcp_wetland, self).__init__(*args, **kwargs)
        self.gcp_flux_folder = self.rcf.get('gcp.flux.folder')
        self.tracer = 'wetl'
        self.ReadPattern('wetland')

    def ReadPattern(self, cat_name):
        self.flux_pattern = self.rcf.get('gcp.%s.pattern'%cat_name).split()
        self.isotope_pattern = self.rcf.get('gcp.%s.isotope'%cat_name).split()
        if len(self.flux_pattern) != len(self.isotope_pattern):
            raise RuntimeError('Number of isotope patterns and flux patterns do not match for category %s'%cat_name)
        num_patterns = len(self.flux_pattern)
        if 'gcp.%s.scale'%cat_name in self.rcf:
            scales = self.rcf.get('gcp.%s.scale'%cat_name).split()
            self.scale = [float(s) for s in scales]
        else:
            self.scale = np.ones(num_patterns, np.float64)

    def ReadEmis(self, start_time, region):
        # Add stuff about writing out the soil sink in a netcdf file
        soil_sink_file = os.path.join(self.rcf.get('input.dir'), 'soil_sink_map_%s.nc'%region)
        if not os.path.exists(soil_sink_file):
            nlat_out = len(self.lat_grid[region])-1
            nlon_out = len(self.lon_grid[region])-1

            dir_name = os.path.dirname(soil_sink_file)
            if not os.path.isdir(dir_name):
                os.makedirs(dir_name)

# This section is all about reading the soil sink and being able to write it to the emission.nc4 file

            soil_sink_type = self.rcf.get('ch4.soil_sink.type') # 'lori' or 'qianlai'
            soil_sink_patt = self.rcf.get('ch4.soil_sink.pattern')
            if soil_sink_type == 'lori':
                months = list(range(1,13))
                sink_data = dict.fromkeys(months)
                for month in months:
                    num_days = calendar.monthrange(2012, month)[1]
                    sink_data[month] = np.zeros((num_days, nlat_out, nlon_out), np.float64)
                    for day in range(1, num_days+1):
                        file_name = datetime(2012, month, day).strftime(soil_sink_patt)
                        print('soil filename = %s'%file_name)

                        emis = np.loadtxt(file_name) # Kg/cell/day
                        nlat, nlon = emis.shape
                        dS = self.dS_m2[(nlat,nlon)]
                        emis = 1000.0 * emis/dS # now grams/m^2/day

                        ip_lats = np.linspace(-90., 90., nlat+1)
                        ip_lons = np.linspace(-180., 180., nlon+1)
                        op_lats = self.lat_grid[region]
                        op_lons = self.lon_grid[region]

                        new_emis = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,True) # in grams/m^2/day
                        sink_data[month][day-1] = new_emis

                group_var = {'name': 'month', 'value': months}
            elif soil_sink_type == 'qianlai':
                min_year = self.rcf.get('ch4.soil_sink.qianlai.min_year', 'int')
                max_year = self.rcf.get('ch4.soil_sink.qianlai.max_year', 'int')
                years = list(range(min_year, max_year+1))
                sink_data = dict.fromkeys(years)
                for year in years:
                    sink_data[year] = np.zeros((12, nlat_out, nlon_out), np.float64)
                    for month in range(1,13):
                        file_name = datetime(year, month, 1).strftime(soil_sink_patt)

                        emis = np.loadtxt(file_name) # Tg/cell/month
                        nlat, nlon = emis.shape
                        dS = self.dS_m2[(nlat,nlon)]
                        emis = 1.0E12 * 12 * emis/dS/365.25 # now grams/m^2/day

                        ip_lats = np.linspace(-90., 90., nlat+1)
                        ip_lons = np.linspace(-180., 180., nlon+1)
                        op_lats = self.lat_grid[region]
                        op_lons = self.lon_grid[region]

                        new_emis = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,True) # in grams/m^2/day
                        sink_data[year][month-1] = new_emis

                group_var = {'name': 'year', 'value': years}
            with my_Dataset(soil_sink_file, 'w') as fid:
                fid.createDimension('lats', nlat_out)
                fid.createDimension('lons', nlon_out)
                fid.createDimension('periods', len(group_var['value']))

                v = fid.createVariable(group_var['name'], np.int16, ('periods',))
                v[:] = group_var['value']

                for granule in group_var['value']:
                    group_name = '%s_%04i'%(group_var['name'], granule)
                    gid = fid.createGroup(group_name)
                    gid.createDimension('sub_period', sink_data[granule].shape[0])

                    v = gid.createVariable('sink', np.float64, ('sub_period', 'lats', 'lons'), zlib=True, complevel=6, shuffle=True)
                    v[:] = sink_data[granule]
# end of soil sink reading
# Read emission/isotope files
        emis = 0.0
        for flux_pattern, isotope_pattern, scale in zip(self.flux_pattern, self.isotope_pattern, self.scale):
            flux_file = os.path.join(self.gcp_flux_folder, start_time.strftime(flux_pattern))
            isotope_file = os.path.join(self.isotope_folder, start_time.strftime(isotope_pattern))
            print('flux_file = %s'%flux_file)
            print('isotope_file = %s'%isotope_file)
            emis = emis + scale * self.ReadFile(flux_file, isotope_file, region, start_time.year, start_time.month, start_time.day)
        return emis

    def ReadFile(self, flux_file, isotope_file, region, year, month, day):
        # This assumes that emissions are in units of mass/yr/cell. The mass could be Kg, g, Tg, doesn't matter.
        # We do need to input the year, in order to convert from per year to per second.

        e1 = Dataset(flux_file,'r')
        time_in = e1.variables['time']
        year1=int(time_in.long_name[12:16])
        month1=int(time_in.long_name[17:19])
        day1=int(time_in.long_name[20:22])
        print(year,month,day)
        print(year1,month1,day1)
#       if year is less than start year of emissions, set to start year of emissions
        if (year < year1): year=year1
        print(year,month,day)
#       which 2 months will we read?
        num_days = calendar.monthrange(year, month)[1]
        m1=(year-year1)*12+month-(month1-1)
        mid_mon=round(num_days/2.)
        if day >= mid_mon:
           m1=(year-year1)*12+month-(month1-1)-1
           m2=m1+1
           month2=month+1
           year2=year
           if (month2 > 12):
             month2=1
             year2=year+1
#### add cycling
# number of days in current monthly interval
           num_days2=calendar.monthrange(year2,month2)[1]
           ndays=(num_days-mid_mon)+round(num_days2/2.)
           dm=(day-mid_mon)/ndays
           print(m1,m2,ndays,dm)
        else:
           m2=(year-year1)*12+month-(month1-1)-1
           m1=m2-1
           month2=month-1
           year2=year
           if (month2 <= 0):
             month2=12
             m1=12
             year2=year-1
             if (year2 <= year1): year2=year1
# number of days in current monthly interval
           num_days2=calendar.monthrange(year2,month2)[1]
           ndays=(num_days-mid_mon)+round(num_days2/2.)
           dm=(day+round(num_days2/2.))/ndays
           print(m1,m2,ndays,dm)
#interpolate
# read timesteps m1,m2 from file
        emis_in1 = e1.variables['mch4'][:,:,m1]
        emis_in2 = e1.variables['mch4'][:,:,m2]
        emis=emis_in1[:,:]+(emis_in2[:,:]-emis_in1[:,:])/dm
        e1.close()
        nlat, nlon = emis.shape
        if np.any(np.isnan(emis)):
            emis[np.isnan(emis)] = 0.0
# convert from g/m^2/month to g/m^2/day
        emis=emis/(num_days*86400.)

        if self.iso_is_c13:
            iso = self.ReadIsotopeSig(isotope_file) / 1000.0 # get rid of the factor of 1000
            if np.any(np.isnan(iso)):
                # check if the isotope signature is zero only where emissions are zero
                nan_iso = np.isnan(iso)
                if np.abs(emis[nan_iso]).max() > 1.0E-10:
                    raise RuntimeError('Non-zero emission in %s where isotope signature is NaN in %s'%(flux_file, isotope_file))
                iso[nan_iso] = -1.0
            R = self.r_std * (iso + 1.0) # C13/C12 molar ratio
            m_c12h4 = 12.0 + 4.0*self.H_at_wt
            m_c13h4 = 13.0 + 4.0*self.H_at_wt
            R = R * m_c13h4/m_c12h4 # C13H4/C12H4 mass ratio
            emis = emis * R / (R+1.0) # just C13H4 now

        ip_lats = np.linspace(-90., 90., nlat+1)
        ip_lons = np.linspace(-180., 180., nlon+1)
        op_lats = self.lat_grid[region]
        op_lons = self.lon_grid[region]

        new_emis = redistrib_flux.regrid_flux_submul(ip_lats,ip_lons,op_lats,op_lons,emis,False) # in mass/cell/sec
        print('emissions (Tg/yr)=',np.sum(new_emis)*86400.*365.*1.e-12)
        return new_emis
