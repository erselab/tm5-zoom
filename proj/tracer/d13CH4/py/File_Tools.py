#!/usr/bin/env python
# -*- coding: utf-8 -*-

from numpy import *
from netCDF4 import Dataset
import datetime
#import tables

def pic2dic(picfile):
    import cPickle
    a = open(picfile,'r')
    b = cPickle.load(a)
    a.close()
    return b

def dic2pic(dic, picfile):
    import cPickle
    a = open(picfile, 'w')
    cPickle.dump(dic,a)
    a.close()

#def h5todict(h5file):
#    """ reads a dictionary from a hdf5 file.
#        if _islist in variable attributes, variable will be converted into a list
#        if _isdtime in variable attributes, variable will be converted into a datetime array (or list)"""
#    def h52d(t1):
#	dint = {}
#	itemlist = t1.__members__
#	for ii in itemlist:
#	    v1 = getattr(t1,ii)
#	    if type(v1) == tables.group.Group:
#		dint[ii] = h52d(v1)
#		if v1._v_attrs._v_attrnamesuser != [] :
#		    dint['_attrs'] = {}
#		    for jj in v1._v_attrs._v_attrnamesuser:
#		        dint['_attrs'][jj] = getattr(v1._v_attrs,jj)
#	    else:
#		dint[ii] = v1[:]
#		if '_isdtime' in v1._v_attrs._v_attrnamesuser:
#		    if v1._v_attrs._isdtime :
#		        dint[ii] = array([datetime.datetime(*x) for x in dint[ii]])
#		if '_islist' in v1._v_attrs._v_attrnamesuser:
#		    if v1._v_attrs._islist :
#		        dint[ii] = list(dint[ii])
#	return dint
#	
#    # open the h5 file into a pyTables object
#    f1 = tables.openFile(h5file,mode='r')
#    
#    # parse the root group:
#    d1 = h52d(f1.root)
#    
#    # search for attributes
#    if f1.root._v_attrs._v_attrnamesuser != []:
#        d1['_attrs'] = {}
#        for ii in f1.root._v_attrs._v_attrnamesuser:
#	    d1['_attrs'][ii] = getattr(f1.root._v_attrs,ii)
#    f1.close()
#    return d1
    
#def dict2h5(dd,fname,title='',attr=None):
#    """ recursively converts a dictionary to a pytables class. Then write to hdf
#        d1: current working variable
#        t1: current variable name in parent dictionary
#        f1: python tables class object
#        g1: current working group in f1"""
#    def write_attrs(g1,dattrs):
#        for ii in dattrs.keys():
#	    setattr(getattr(g1,'_v_attrs'),ii,dattrs[ii])
#    def dict_walk(d1,t1,f1,g1):
#	if type(d1) == dict :
#	    if t1 == '_attrs':
#	        write_attrs(g1,d1)
#	    else :
#	        g2 = f1.createGroup(g1,t1)
#	        for ii in d1.keys():
#		    dict_walk(d1[ii],ii,f1,g2)
#	else :
#	    # converts the data in an array writable by pyTables
#	    islist,isdtime = False,False
#	    if size(d1) != 0:
#		if type(d1) != ndarray:
#		    d1 = array(d1)
#		    islist = True
#		if d1.shape == ():
#		    d1 = array([d1])
#		attr_content = type(d1[0])
#		if type(d1[0]) in [datetime.datetime,datetime.date]:
#		    d1 = array([x.timetuple()[:6] for x in d1])
#		    isdtime = True
#		f1.createArray(g1,t1,d1)
#		if isdtime: setattr(getattr(g1,t1)._v_attrs,'_isdtime',True)
#    
#    # opens the hdf file for writing
#    f1 = tables.openFile(fname,mode='w',title=title)
#    
#    # walk on the dictionary elements:
#    for ii in dd.keys():
#	dict_walk(dd[ii],ii,f1,f1.root)
#
#    # possibility of global dataset attributes ==> automatic if '_attrs' in 1st level dictionary keys.
#    if attr != None :
#        write_attrs(f1.root,attr)
#    f1.close()

def n4todict(n4file):
    def n42d(g1):
	dint = {}
	varlist = g1.variables.keys()
	grplist = g1.groups.keys()
	for ii in varlist:
	    dint[ii] = g1.variables[ii][:]
	for jj in grplist:
	    dint[jj] = n42d(g1.groups[jj])
	return dint

    # open the n4 file into a Dataset object
    f1 = Dataset(n4file,mode='r')

    # parse the root group
    d1 = n42d(f1)
    f1.close()
    return d1

def dict2n4(dd, fname, title='', attr=None):
    def add_var(v1, vname, g1, ndim):
	dims = shape(v1)
	dimsx = []
	for ii in range(len(dims)):
	    g1.createDimension('fakedim%i'%ndim, size=dims[ii])
	    dimsx.append('fakedim%i'%ndim)
	    ndim+=1
	if dims == ():
	    g1.createVariable(vname,array(v1).dtype.str)
	else :
	    print v1.dtype.str.replace('<','')
	    dt = v1.dtype.str.replace('<','')
	    print dimsx, tuple(dimsx), dt, vname
	    g1.createVariable(vname,dt,tuple(dimsx))
	g1.variables[key][:] = v1
	return ndim

    def dict_walk(d1, g1):
	ndim = 0
	for key in d1.keys():
	    if type(d1[key]) == dict :
		g2 = g1.createGroup(key)
		dict_walk(d1[key],g2)
	    else :
		ndim = add_var(d1[key], key, g1, ndim)

    # opens the n4 file for writing
    ndim = 0
    f1 = Dataset(fname, mode='w', title=title)

    # walk on the dictionary elements:
    for ii in dd.keys():
	if type(dd[ii]) == dict :
	    dict_walk(dd[ii], f1)
	else :
	    ndim = add_var(dd[ii], ii, f1, ndim)

    f1.close()
