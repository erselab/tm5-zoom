#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

import re, os, shutil, tempfile, hashlib, glob, rc, subprocess
from dateutil.relativedelta import relativedelta
from numpy import *
from Utilities import *
from datetime import datetime, timedelta
from netCDF4 import Dataset
import cPickle as pickle
# Might want to replace later by 'import dill as pickle'
from copy import deepcopy

from Observations import Observations
from PointObs import PointObs
from Satellite import ApplySatelliteObs
from Emissions import Emissions
from IniConc import InitialConcentration
from RunTM5_base import RunTM5

class RunTM5(RunTM5):
    def __init__(self, rcf, subdir_tag=''):
        """
        The times are given as tuples (year,month,day,hour) with hour optional. The subdir_tag is meant to create a
        subdir within which the output will go. For example, if normally the output would have gone to

        /scratch/shared/sbasu/var4d/CO2/glb/ml60/tropo25/carbonsat_unbiased/output/2008100100-2008101100/

        then with a subdir_tag of 'no_slopes', they end up in

        /scratch/shared/sbasu/var4d/CO2/glb/ml60/tropo25/carbonsat_unbiased/output/2008100100-2008101100/no_slopes/

        This allows multiple forward/adjoint runs over the same period and using the same input data, but perhaps with
        subtle changes in parameters.
        """
	self.rcf = rcf
	self.StartTime = rcf.ti
	self.EndTime = rcf.tf
        # The key 'my.tracer' is a comma-separated list of tracer, whereas the key 'my.tracer.name' is a name for the
        # combination. For example, my.tracer could be 'CO,CO2' and my.tracer.name could be 'COCO2'.
        self.species = [s.strip() for s in self.rcf.get('my.tracer').split(',')]
        self.ntracer = len(self.species)
        self.runid = self.rcf.get('runid')
        self.subdir_tag = subdir_tag
        self.rcf.add('my.year1','%4.4i'%self.StartTime.year)
        self.rcf.add('my.month1','%2.2i'%self.StartTime.month)
        self.rcf.add('my.day1','%2.2i'%self.StartTime.day)
        self.rcf.add('my.hour1','%2.2i'%self.StartTime.hour)
        self.rcf.add('my.year2','%4.4i'%self.EndTime.year)
        self.rcf.add('my.month2','%2.2i'%self.EndTime.month)
        self.rcf.add('my.day2','%2.2i'%self.EndTime.day)
        self.rcf.add('my.hour2','%2.2i'%self.EndTime.hour)
        self.rcf.add('my.date1','%4.4i%2.2i%2.2i%2.2i'%(self.StartTime.timetuple()[:4]))
        self.rcf.add('my.date2','%4.4i%2.2i%2.2i%2.2i'%(self.EndTime.timetuple()[:4]))
        self.rcf.add('timerange.start', self.StartTime.strftime("%Y-%m-%d %H:%M:%S"))
        self.rcf.add('timerange.end', self.EndTime.strftime("%Y-%m-%d %H:%M:%S"))
        self.J_bg = 0.0
        self.J_obs = 0.0
        self.J_tot = self.J_bg + self.J_obs
        self.Optim_dict = {'emission': 'optimize.emission', 'iniconc': 'optimize.initialconcentration', 'parameters': 'optimize.parameter'}
	for k,v in self.Optim_dict.items():
	    try :
		self.Optim_dict[k] = self.rcf.get(v, 'bool')
	    except :
		if self.rcf.get('my.runmode', 'int') == 1 :
		    print "key"+k+"not found in rc file"
		else :
		    raise
        self.months = []
        d = self.StartTime.replace(day=1).replace(hour=0).replace(minute=10)
        while d <= self.EndTime:
            self.months.append(d.strftime('%Y%m'))
            d += relativedelta(months=1)
        # Substitute all date-dependent keys with the right dates
        self.substituteTimes()
        # Add the subdir tag to necessary keys
        self.output_dir = self.putTag(self.rcf.get('output.dir'), False)
        self.rcf.replace('output.dir', self.output_dir)
        self.region_names = self.rcf.get('regions').split()
        self.nregions = len(self.region_names)
        # get the emission file name and add the subdir tag
        self.emission_file_name = self.putTag(self.rcf.get('PyShell.em.filename'), True)
        self.rcf.replace('PyShell.em.filename', self.emission_file_name)
        # delete all the tm5-pyshell.*.rc files in the output directory
        files_to_delete = glob.glob(os.path.join(self.rcf.get('my.run.dir'), self.rcf.get('my.basename')+'.*.rc'))
        for fileName in files_to_delete:
            try:
                os.remove(fileName)
            except:
                print 'File ', fileName, ' has been already deleted!'
        self.GetZoomRegions()


    def SetupEmissions(self, rcf):
	""" This function reads emissions preprocessed on 1x1 grid for each tracer, and fill in the Emission structure
	    A few simple functionalities such as setting emissions to zero in one region, or scaling them up can be implemented
	    Everything more fancy is meant to be done in the preprocessing
	    Implemented: setting emissions in zoom region to zero
	    To implement (when needed): recycling, (de)seasonalize
	    Might be implemented (if needed): scaling, averaging
	    """

	# get emission file name and remove old one if existing
        emisFile = rcf.get('PyShell.em.filename')
        if os.path.exists(emisFile): os.remove(emisFile)
        checkDir(emisFile)

        # create emission structure
        em = Emissions(rcf)
        em.create_emission_structure()

	# determine what else to do:
	setz = False
	if 'emission.setzero' in rcf.keys():
	    if rcf.get('emission.setzero') != None :
		setz = True
		setzcat = rcf.get('emission.setzero')
		setzti = datetime.strptime(rcf.get('emission.setzero.beg'),'%Y%m%d')
		setztf = datetime.strptime(rcf.get('emission.setzero.end'),'%Y%m%d')

	# fill in CH4 and C13CH4 emissions:
	regions = em.Emission['regions']
	for tracer in em.species:
	    for cat in em.Emission[regions[0]][tracer]['categories']:
		tini = em.Emission[regions[0]][tracer][cat]['time_interval']['time_start']
		tend = em.Emission[regions[0]][tracer][cat]['time_interval']['time_end']
		tres = em.Emission[regions[0]][tracer][cat]['time_resolution']
		tmid = em.Emission[regions[0]][tracer][cat]['time_interval']['time_mid']
		for it,(ti,tf,tm) in enumerate(zip(tini, tend, tmid)):
		    empp = em.reademis_preprocessed(tracer, cat, ti, tf, rcf.get('emission.dir'))
		    if setz :
			if (cat in setzcat or setzcat == 'all') and ti >= setzti and tf <= setztf :
			    empp = em.setzero(rcf, empp, regions[-1])
		    for region in regions:
			emi = em.CoarsenEmissionsByZoom(empp)
			em.Emission[region][tracer][cat]['emission_data'][it,:,:] = emi[region]
			print '>>',region, tracer, cat, ti.date(),'to',tf.date(), sum(em.Emission[region][tracer][cat]['emission_data'][it,:,:])*1e-9*(tf-ti).total_seconds()
    #    em.WriteEmissions()
	return em

    def SetupEmissions_empa(self, rcf):
        import ingos_tools as ingt
	""" This function reads emissions preprocessed on 1x1 grid for each tracer, and fill in the Emission structure
	    A few simple functionalities such as setting emissions to zero in one region, or scaling them up can be implemented
	    Everything more fancy is meant to be done in the preprocessing
	    Implemented: setting emissions in zoom region to zero
	    To implement (when needed): recycling, (de)seasonalize
	    Might be implemented (if needed): scaling, averaging
	    """

	# get emission file name and remove old one if existing
        emisFile = rcf.get('PyShell.em.filename')
        if os.path.exists(emisFile): os.remove(emisFile)
        checkDir(emisFile)

        # create emission structure
        em = Emissions(rcf)
        em.create_emission_structure()

	# determine what else to do:
	setz = False
	if 'emission.setzero' in rcf.keys():
	    if rcf.get('emission.setzero') != None :
		setz = True
		setzcat = rcf.get('emission.setzero')
		setzti = datetime.strptime(rcf.get('emission.setzero.beg'),'%Y%m%d')
		setztf = datetime.strptime(rcf.get('emission.setzero.end'),'%Y%m%d')

	# fill in CH4 and C13CH4 emissions:
	regions = em.Emission['regions']
        #area = em.createDifferentialArea()
	area = em.dS_m2[(180,360)] 
	for tracer in em.species:
	    for cat in em.Emission[regions[0]][tracer]['categories']:
		tini = em.Emission[regions[0]][tracer][cat]['time_interval']['time_start']
		tend = em.Emission[regions[0]][tracer][cat]['time_interval']['time_end']
		tres = em.Emission[regions[0]][tracer][cat]['time_resolution']
		tmid = em.Emission[regions[0]][tracer][cat]['time_interval']['time_mid']
		for it,(ti,tf,tm) in enumerate(zip(tini, tend, tmid)):
		    empp = em.reademis_preprocessed(tracer, cat, ti, tf, rcf.get('emission.dir'))
                    if cat in ['oil_combustion', 'road_transport','oil_production','coal','rice','manure','waste_waters']:
                        em2 = zeros((36, 66)) 
                    elif cat == 'gas' :
                        d1 = Dataset('/home/gmonteil/input/emissions/originals/empa_eur1x1/CH4_SNAP70_TM5_2014.nc')
                        em2 = d1.variables['CH4_D1_A_E'][0,:,:]
                        d1.close()
                        d1 = Dataset('/home/gmonteil/input/emissions/originals/empa_eur1x1/CH4_SNAP1_TM5_2014.nc')
                        em2 = em2+d1.variables['CH4_D1_A_E'][0,:,:]
                        d1.close()
                        d1 = Dataset('/home/gmonteil/input/emissions/originals/empa_eur1x1/CH4_SNAP34_TM5_2014.nc')
                        em2 = em2+d1.variables['CH4_D1_A_E'][0,:,:]
                        d1.close()
                        d1 = Dataset('/home/gmonteil/input/emissions/originals/empa_eur1x1/CH4_SNAP68_TM5_2014.nc')
                        em2 = em2+d1.variables['CH4_D1_A_E'][0,:,:]
                        d1.close()
                        d1 = Dataset('/home/gmonteil/input/emissions/originals/empa_eur1x1/CH4_SNAP5_TM5_2014.nc')
                        em2 = em2+d1.variables['CH4_D1_A_E'][0,:,:]
                        d1.close()
                        if tracer == 'C13CH4' : em2 = ingt.d13c_to_c13(-42., em2)
                    elif cat == 'enteric_fermentation' :
                        d1 = Dataset('/home/gmonteil/input/emissions/originals/empa_eur1x1/CH4_SNAP10_TM5_2014.nc')
                        em2 = d1.variables['CH4_D1_A_E'][0,:,:]
                        d1.close()
                        if tracer == 'C13CH4' : em2 = ingt.d13c_to_c13(-64., em2)
                    elif cat == 'landfills' :
                        d1 = Dataset('/home/gmonteil/input/emissions/originals/empa_eur1x1/CH4_SNAP9_TM5_2014.nc')
                        em2 = d1.variables['CH4_D1_A_E'][0,:,:]
                        d1.close()
                        if tracer == 'C13CH4' : em2 = ingt.d13c_to_c13(-54., em2)
                    elif cat == 'residential' :
                        d1 = Dataset('/home/gmonteil/input/emissions/originals/empa_eur1x1/CH4_SNAP2_TM5_2014.nc')
                        em2 = d1.variables['CH4_D1_A_E'][0,:,:]
                        d1.close()
                        if tracer == 'C13CH4' : em2 = ingt.d13c_to_c13(-32., em2)
		    else :
			em2 = empp/area
		    em2 = em2[15:30,10:35]*area[135:150,169:194]
                    empp[135:150,169:194] = em2

		    for region in regions:
			emi = em.CoarsenEmissionsByZoom(empp)
			em.Emission[region][tracer][cat]['emission_data'][it,:,:] = emi[region]
			print '>>',region, tracer, cat, ti.date(),'to',tf.date(), sum(em.Emission[region][tracer][cat]['emission_data'][it,:,:])*1e-9*(tf-ti).total_seconds()
    #    em.WriteEmissions()
	return em

    def PointDepartures(self):
	dp = PointObs(self)
	dp.create_pointdeparture_structure()
	for tracer in ['CH4','C13CH4']:
	    dp.applyPointObs(tracer)
	dp.writePointDepartureFile()

    def substituteTimes(self):
	"""
	The rc file is allowed to have character combinations such as <Y1> and <m2>, which mean,
	respectively, the starting year and the ending month. This routine goes through all the
	rc keys and makes the necessary substitutions.
	"""
	match_string = []
	for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
	    for i in range(1,3):
		rep_string = '<%1s%1i>'%(atom, i)
		match_string.append(rep_string)
	    match_string = '|'.join(match_string)
	    match_pattern = re.compile(match_string)
	    for key in self.rcf.keys():
		value = self.rcf.get(key)
		if type(value) == str :
		    if match_pattern.search(value):
			value = self.putDateString(value)
			self.rcf.replace(key, value)
