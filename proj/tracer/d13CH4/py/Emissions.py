#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

from Emissions_base import Emissions as Embase
from Emissions_base import TM5_emission, defaultdict
from File_Tools import n4todict
from numpy import *
from datetime import datetime
from dateutil.relativedelta import relativedelta
from source_scenario import select_scenario
import ingos_tools as it
from copy import deepcopy

def pic2dic(picfile):
    import cPickle
    a = open(picfile,'r')
    b = cPickle.load(a)
    a.close()
    return b

class Emissions(Embase):
    def __init__(self, rcf):
	os.environ['pyshell.rc'] = rcf.filename
	Embase.__init__(self, rcf.ti.timetuple()[:6], rcf.tf.timetuple()[:6], '')

    def create_emission_structure(self):
	# create dictionary to contain emission info to be read from rc file:
	self.Emission = TM5_emission.fromkeys(self.zoom_regions_names)
	self.Emission['regions'] = self.zoom_regions_names
	for region in self.zoom_regions_names:
	    self.Emission[region] = dict.fromkeys(self.species)
	    self.Emission[region]['tracers'] = self.species
	for tracer in self.species:
	    cat_opt = defaultdict(list)
	    cat_list  = []
	    optim_cat_names = []
	    self.Emission[tracer] = {}
	    for region, xlims, ylims in zip(self.zoom_regions_names, self.zoom_regions_lon, self.zoom_regions_lat):
		self.Emission[region][tracer] = {}
		ncat = self.rcf.get('emission.'+tracer+'.'+region+'.categories','int')
		categories = []
                for icat in arange(ncat):
                    infoline = self.rcf.get('emission.'+tracer+'.'+region+'.category%1i'%(icat+1))
                    categ = infoline[:infoline.find(';')].strip()
                    categories.append(categ)
                    error = float64(infoline.split(';')[1])
                    corr  = infoline.split(';')[2]
                    tcorr = infoline.split(';')[3]
                    time_res = infoline.split(';')[3]
                    res_key = time_res.split('-')[2]
                    optimize = int(infoline.split(';')[4])
                    remarks = infoline.split(';')[5].strip()
                    time_interval = self.split_time_interval( self.StartDate, self.EndDate, res_key)
                    nt = len(time_interval['time_start'])
                    self.Emission[region][tracer][categ] = {'emission_data'  : zeros((nt,int(ylims[2]),int(xlims[2])), float64), \
                        'time_resolution': res_key,      \
                        'time_interval'  : time_interval, \
                        'error'          : error, \
                        'corr'           : corr, \
                        'tcorr'          : tcorr, \
                        'optimize'       : optimize, \
                        'remarks'        : remarks}
                    # sometimes we want to specify the errors in emissions separately, instead of as a single fraction of the emission
                    sep_err = self.rcf.get('%s.%s.sep_error'%(tracer, categ), 'bool', default=False)
                    if sep_err:
                        self.Emission[region][tracer][categ]['emission_error'] = zeros((nt,int(ylims[2]),int(xlims[2])), float64)
                    # create library with tuple as key:
                    if optimize == 1:
                        tup = (categ,corr,tcorr)
                        cat_opt[tup].append({'region':region, 'error':error})
                        if tup not in cat_list:
                            cat_list.append(tup)
                        if categ not in optim_cat_names:
                            optim_cat_names.append(categ)
                self.Emission[region][tracer]['categories'] = categories
            self.Emission[tracer]['cat_list'] = cat_list
            self.Emission[tracer]['cat_opt'] = cat_opt
            self.Emission[tracer]['optim_cat_names'] = optim_cat_names


    def reademis_preprocessed(self, tracer, cat, ti, tf, path):
	tti = datetime(ti.year, ti.month, 1)
	ttf = datetime(tf.year, tf.month, 1)
	if ttf == tti: ttf = ttf+relativedelta(months=1)
	data = pic2dic(path+'/'+tracer+'_'+cat+tti.strftime('_%Y%m%d-')+ttf.strftime('%Y%m%d.pickle'))
	return data

    def setzero(self, rcf, em, region):
        """ Set to zero emissions in one region"""
	# reads the region definition
	xbeg = float(rcf.get('region.'+region+'.xbeg'))
	xend = float(rcf.get('region.'+region+'.xend'))
	ybeg = float(rcf.get('region.'+region+'.ybeg'))
	yend = float(rcf.get('region.'+region+'.yend'))

	# generate the coordinate of em
	lonb = linspace(-180,179,360)
	latb = linspace(-90,89,180)
	lone,late = lonb+1,latb+1

	# make filters
	filterlat = arange(180)[(latb>=ybeg)*(late<=yend)]
	filterlon = arange(360)[(lonb>=xbeg)*(lone<=xend)]
	ilatmin, ilatmax = filterlat[0], filterlat[-1]+1
	ilonmin, ilonmax = filterlon[0], filterlon[-1]+1

	# apply
	em[ilatmin:ilatmax,ilonmin:ilonmax] = 0.
	return em

    def apply_random_perturbation(self, rcf, tracer, categ, region):
	emc13 = self.Emission[region]['C13CH4'][categ]['emission_data']
	emch4 = self.Emission[region]['CH4'][categ]['emission_data']
	d13c = it.d13c(emch4,emc13)
	hcorlen = float(rcf.copy_from_parent([tracer,region,categ],'emission.category','hcorlen'))
	hcortype = rcf.copy_from_parent([tracer,region,categ],'emission.category','hcortype')
	tcorlen = float(rcf.copy_from_parent([tracer,region,categ],'emission.category','tcorlen'))
	error = float(rcf.copy_from_parent([tracer,region,categ],'emission.category','uncertainty'))
	tres = rcf.copy_from_parent([tracer,region,categ],'emission.category','tres')
	tint = self.Emission[region][tracer][categ]['time_interval']['dt']
	if tracer == 'CH4':
	    error = emch4*error/100.
	    # calculate perturbation
	    newch4 = it.apply_random_perturbation(error,hcorlen,hcortype,tcorlen,tres,tint,region,rcf)
	    # propagate to c13
	    newc13 = it.d13c_to_c13(d13c, newch4)
	    self.Emission[region]['CH4'][categ]['emission_data'] += newch4
	    self.Emission[region]['C13CH4'][categ]['emission_data'] += newc13
	elif tracer == 'C13CH4':
	    error = d13c*0.+error/2.
            error[isnan(error)] = 0.
	    newd13c = d13c+it.apply_random_perturbation(error,hcorlen,hcortype,tcorlen,tres,tint,region,rcf)
	    newc13 = it.d13c_to_c13(newd13c, emch4)
	    self.Emission[region]['C13CH4'][categ]['emission_data'] = newc13

    def AdjustEmis(self, lon, lat, tracer, value, region=None):
	if region == None :
	    # loop over regions
	    for region in self.Emission['regions']:
		self.AdjustEmis(lon, lat, tracer, value, region)

	# get coordinates
	lons = self.lon_grid[region]
	lats = self.lat_grid[region]
	dlon = lons[1]-lons[0]
	dlat = lats[1]-lats[0]
	lon0, lon1 = amin(lon)-dlon/2., amax(lon)+dlon/2.
	lat0, lat1 = amin(lat)-dlat/2., amax(lat)+dlat/2.
	if lon >= lon0 and lon <= lon1 and lat >= lat0 and lat <= lat1 :
	    ilat = argmin(abs(lats-lat))-1
	    ilon = argmin(abs(lons-lon))-1
	    if tracer == 'd13C':
		for cat in self.Emission[region]['C13CH4']['categories']:
		    ch4 = self.Emission[region]['CH4'][cat]['emission_data'][:,ilat,ilon]
		    c13 = it.d13c_to_c13(value, ch4)
		    self.Emission[region]['C13CH4'][cat]['emission_data'][:,ilat,ilon] = c13
	    else :
		for cat in self.Emission[region][tracer]['categories']:
		    self.Emission[region][tracer][cat]['emission_data'][:,ilat,ilon] = value

    def copy(self):
	return deepcopy(self)
