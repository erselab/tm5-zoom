#!/usr/bin/env python

# this is mostly a copy of things in RunTM5.py, which I am trying to stop using
# since I would like the different components or RunTM5 to be totally independent

from rc import RcFile
import re
from numpy import *
from itertools import permutations
import glob, os

class rcdat(RcFile):
    def __init__(self, filename=None, silent=False, marks=('${','}')):
	RcFile.__init__(self, filename, silent, marks)
	self.replace_add = self.setkey
	self.filename=filename

    def substituteTimes(self, StartTime=None, EndTime=None):
	"""
	The rc file is allowed to have character combinations such as <Y1> and <m2>, which mean,
	respectively, the starting year and the ending month. This routine goes through all the
	rc keys and makes the necessary substitutions.
	"""
	if StartTime == None :
	    try :
		StartTime = self.ti
	    except AttributeError :
		raise
	if EndTime == None :
	    try :
		EndTime = self.tf
	    except AttributeError :
		raise
	match_string = []
	for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
	    for i in range(1,3):
		rep_string = '<%1s%1i>'%(atom, i)
		match_string.append(rep_string)
	match_string = '|'.join(match_string)
	match_pattern = re.compile(match_string)
	for key in self.keys():
	    value = self.get(key)
	    if type(value) == str :
		if match_pattern.search(value):
		    value = putDateString(StartTime, EndTime, value)
		    self.replace(key, value)
    def copy(self):
	from copy import deepcopy
	return deepcopy(self)
    def setkey(self, key, val):
	if self.has_key(key):
	    self.replace(key, val)
	else :
	    self.add(key, val)
    def save(self, path='./rcf.pic'):
	import pickle
	file_name = path
	with open(file_name, 'wb') as fid:
	    pickle.dump(self, fid, pickle.HIGHEST_PROTOCOL)

#    def propagate(self, par, prefix='',suffix='',delimiter='.'):
#	for p in par :
#	    rck = (prefix+delimiter+p+delimiter+suffix).strip(delimiter)
#	    if not self.has_key(rck):
#		self.setkey(rck, self.get((prefix+delimiter+suffix).strip(delimiter)))

    def copy_from_parent(self, params, prefix='', suffix='', delimiter='.',return_value=True, shuffle=True, setkey=True, totype=''):
	""" look for the value of the key prefix.par1.par2...parN.suffix. If the key exists, returns its value, else it looks for the value of the parent (prefix.par1.par2...parM.suffix, till a parent is found. If a parent is found, its value is copied to the child key, and returned.
	This allows for using a "parent" key as default, and set keys in the rc file only for "childs" that differ (ex: em.err = 50, em.err.cat1 = 30) """
	def makekey(params, prefix, suffix, delimiter):
	    if type(params) == str : params = [params]
	    parstring = delimiter.join([x for x in params])
	    if parstring == '' :
		key = (prefix+delimiter+suffix).strip(delimiter)
	    else :
		key = (prefix+delimiter+parstring+delimiter+suffix).strip(delimiter)
	    return key 

	key0 = makekey(params, prefix, suffix, delimiter)
	keyset = False
	trials = []
	if not shuffle :
	    while not keyset :
		key = makekey(params, prefix, suffix, delimiter)
		trials.append(key)
		if self.has_key(key):
		    if setkey: self.setkey(key0, self.get(key, totype=''))
		    keyset = True
		else : params = params[:-1]
	else :
	    while not keyset :
		k,v = [],[]
		for pars in [x for x in permutations(params)]:
		    key = makekey(pars, prefix, suffix, delimiter)
		    trials.append(key)
		    if self.has_key(key):
			k.append(key)
			v.append(self.get(key, totype=''))
		if len(k) == 1:
		    if setkey: self.setkey(key0, v[0])
		    keyset = True
		elif len(k) > 1 :
		    print "ERROR: multiple key found:"
		    for (kk,vv) in zip(k,v): print kk,vv
		    raise NotImplementedError
		else : params = params[:-1]
		if pars == () and not keyset : 
		    print "ERROR: key not found. Keys tried:"
		    for k in trials: print k
		    print ""
		    raise NotImplementedError
	if keyset and return_value : return self.get(key0, totype='')

def putDateString(StartTime, EndTime, input_string, file=True):
    output_string = input_string
    for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
	for i, t in zip([1,2], [StartTime, EndTime]):
	    rep_string = '<%1s%1i>'%(atom, i)
	    form_string = '%%%1s'%atom
	    output_string = output_string.replace(rep_string, t.strftime(form_string))
    return output_string

def postprocess_point_obs(rcf, input='/home/gmonteil/input/point_input.nc4'):
    from datetime import datetime
    from tools import n4todict, dic2pic
    import os

    path = rcf.get('output.dir')
    reg = rcf.get('my.region1')
    output = rcf.get('my.savedir')
    try :
	os.makedirs(output)
    except :
	pass

    inp = n4todict(input)
    print path+'/point_output.nc4'
    outp = n4todict(path+'/point_output.nc4')

    Rstd = float(rcf.get('d13C.R_vpdb'))

    #1) filter negative CH4 values:
    filter_ch4 = inp['CH4']['mixing_ratio']>0.

    # create site/lats/index correspondance:
    dates = array([datetime(*x) for x in inp['CH4']['date_components'][filter_ch4]])
    sitecodes = array([''.join([x for x in y]).strip() for y in inp['CH4']['site_identifier'][filter_ch4]])
    data = {}

    # loop over individual sites:
    print 'Read CH4'
    for site in unique(sitecodes) :
	obs = inp['CH4']['mixing_ratio'][filter_ch4][sitecodes == site]
	lats = inp['CH4']['lat'][filter_ch4][sitecodes == site]
	lons = inp['CH4']['lon'][filter_ch4][sitecodes == site]
	time = dates[sitecodes == site]
	if not site in data : data[site] = {}
	if not 'CH4' in data[site]: data[site]['CH4'] = {}
	data[site]['CH4']['time'] = time
	data[site]['CH4']['model'] = outp[reg]['CH4']['mixing_ratio'][filter_ch4][sitecodes == site]
	data[site]['CH4']['obs'] = obs
	if std(lats) <= 0.01 :
	    data[site]['CH4']['lat'] = round(lats[0],2)
	    data[site]['CH4']['lon'] = round(lons[0],2)
	else :
	    data[site]['CH4']['lats'] = around(lats,2)
	    data[site]['CH4']['lons'] = around(lons,2)


    # create site/lats/index correspondance:
    dates = array([datetime(*x) for x in inp['C13CH4']['date_components']])
    sitecodes = array([''.join([x for x in y]).strip() for y in inp['C13CH4']['site_identifier']])
    ch4m = outp[reg]['CH4']['mixing_ratio']
    c13m = outp[reg]['C13CH4']['mixing_ratio']
    id_ch4 = outp[reg]['CH4']['id']
    id_c13 = outp[reg]['C13CH4']['id']

    print 'Read C13CH4'
    for site in unique(sitecodes):
	obs = inp['C13CH4']['mixing_ratio'][sitecodes == site]
	lats = inp['C13CH4']['lat'][sitecodes == site]
	lons = inp['C13CH4']['lon'][sitecodes == site]
	time = dates[sitecodes == site]
	iobs = inp['C13CH4']['id'][sitecodes == site]
	# reconstruct d13C-CH4:
	model = array([])
	for id in iobs:
	    model = append(model,(c13m[id_c13 == id]/(ch4m[id_ch4 == id]-c13m[id_c13 == id])/Rstd-1)*1000.)
	if not site in data : data[site] = {}
	if not 'd13C' in data[site]: data[site]['d13C'] = {}
	data[site]['d13C']['time'] = time
	data[site]['d13C']['model'] = model
	data[site]['d13C']['obs'] = obs
	if std(lats) <=0.01 :
	    data[site]['d13C']['lat'] = round(lats[0],2)
	    data[site]['d13C']['lon'] = round(lons[0],2)
	else :
	    data[site]['d13C']['lats'] = around(lats,2)
	    data[site]['d13C']['lons'] = around(lons,2)

    # add tracer-independent site data:
    print 'Calculate site-coordinates'
    for site in data:
	mobile = False
	try :
	    if 'lats' in data[site]['CH4']: 
		mobile = True
	except :
	    pass
	try :
	    if 'lats' in data[site]['d13C']: mobile = True
	except :
	    pass
	data[site]['mobile'] = mobile 
	if not mobile :
	    if 'CH4' in data[site] and 'd13C' in data[site]:
		if data[site]['CH4']['lat'] == data[site]['d13C']['lat'] : 
		    data[site]['lat'] = data[site]['CH4']['lat']
		    data[site]['lon'] = data[site]['CH4']['lon']
		else :
		    print 'lats for site '+site+' do not match[argsort(lats)]'
		    print data[site]['CH4']['lat'], data[site]['d13C']['lat']
		    print data[site]['CH4']['lon'], data[site]['d13C']['lon']
		    data[site]['lat'] = (data[site]['CH4']['lat'], data[site]['d13C']['lat'])
		    data[site]['lon'] = (data[site]['CH4']['lon'], data[site]['d13C']['lon'])
	    elif 'CH4' in data[site] :
		data[site]['lat'] = data[site]['CH4']['lat']
		data[site]['lon'] = data[site]['CH4']['lon']
	    elif 'd13C' in data[site] :
		data[site]['lat'] = data[site]['d13C']['lat']
		data[site]['lon'] = data[site]['d13C']['lon']

    dic2pic(data, output+'/stations.pickle')

def setup_environment(rcf):
    import sys, os
    # Add the proper python paths
    base_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'main')
    util_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'helper')
    f2py_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'f2py', 'lib')
    proj_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.proj.root'), 'tracer', rcf.get('my.tracer.name'), 'py')
    sys.path.append(base_py_dir)
    sys.path.append(util_py_dir)
    sys.path.append(f2py_py_dir)
    sys.path.append(proj_py_dir)
    os.environ['pyshell.rc'] = rcf.filename

    # create missing directories
    if rcf.get('chemistry.save',totype='bool') or rcf.get('output.chemistry',totype='bool') and not os.path.isdir(rcf.get('chemistry.savedir')):
	if not os.path.exists(rcf.get('chemistry.savedir')): os.makedirs(rcf.get('chemistry.savedir'))

def parse_options():
    from optparse import OptionParser, OptionGroup
    parser = OptionParser(usage='%prog [options] rc_file')
    parser.add_option('-s', '--start', dest='startTime')
    parser.add_option('-e', '--end', dest='endTime')
    parser.add_option('-c', '--continue', dest='continued')
    parser.add_option('--tag', dest='dir_tag', default='')
    parser.add_option('--nosetupemis', dest='noemis', action="store_true", default=False)
    parser.add_option('--nocompile', dest='nocompile', action="store_true", default=False)
    parser.add_option('--nosetupobs', dest='noobs', action='store_true', default=False)
    parser.add_option('--norun', dest='norun', action='store_true', default=False)
    parser.add_option('-m', '--modify', action="append", dest='rc_args')
    parser.add_option('-p','--project', dest='project')
    (options, args) = parser.parse_args()
    return options, args

def archive(rcf, archivepath):
    def recursive_file_search(basepath):
	searchline = basepath+'/*'
	fl1 = []
	fl2 = glob.glob(searchline)
	while fl2 != []:
	    fl1.extend(fl2)
	    searchline += '/*'
	    print searchline
	    fl2 = glob.glob(searchline)
        return fl1
    rcf.save(rcf.get('my.run.dir')+'/rc.picle')
    import tarfile
    f = tarfile.open(rcf.get('my.run.dir')+rcf.ti.strftime('%Y%m%d-')+rcf.tf.strftime('%Y%m%d.tar'), mode='w')
    flist = []
    flist.extend(glob.glob(rcf.get('my.run.dir')+'/*'))
    flist.extend(recursive_file_search(rcf.get('my.run.dir')+'/build'))
    flist.extend(recursive_file_search(rcf.get('output.dir')))
    for ff in flist : f.add(ff)
    f.close()
    os.system('cp '+f.name+' '+archivepath)
