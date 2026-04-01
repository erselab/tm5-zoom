#!/usr/bin/python
from numpy import *
from netCDF4 import Dataset
from datetime import *
import glob, cPickle

class observations:
    class tracer:
	def __init__(self) :
	    self.time = array([])
	    self.lat = array([])
	    self.lon = array([])
	    self.alt = array([])
	    self.mix = array([])
	    self.err = array([])
	    self.code = array([])
	    self.id = array([])
	    self.stat_id = array([])

	def extend(self, dictionary):
	    for key in self.__dict__:
		self.__dict__[key] = append(self.__dict__[key], dictionary[key])

    def __init__(self, ti, tf, path_in, file_out) :
	self.tracers = []
	self.ti = ti
	self.tf = tf
	self.path_in = path_in
	self.file_out = file_out
	self.idmax = 0

    def add_tracer(self, tracername):
	setattr(self, tracername, self.tracer())
	self.tracers.append(tracername)

    def sort(self):
	for tracer in self.tracers:
	    order = argsort(getattr(self,tracer).time)
	    for key in getattr(self, tracer).__dict__.keys():
		self.__dict__[tracer].__dict__[key] = self.__dict__[tracer].__dict__[key][order]

    def convert_dates(self):
	for tracer in self.tracers:
	    dates = array([x.timetuple()[:6] for x in getattr(self, tracer).time], dtype=int16)
	    self.__dict__[tracer].time = dates

    def write(self):
	fid = Dataset(self.file_out, 'w')
	fid.createDimension('idate', 6)
	for tracer in self.tracers :
	    gid = fid.createGroup(tracer)
	    dat = getattr(self, tracer)
	    gid.createDimension('id', len(dat.id))
	    gid.createDimension('site_chars', 6)
	    v = gid.createVariable('id', 'i', ('id',))
	    v[:] = dat.id
	    v = gid.createVariable('lat', 'd', ('id',))
	    v[:] = dat.lat
	    v = gid.createVariable('lon', 'd', ('id',))
	    v[:] = dat.lon
	    v = gid.createVariable('alt', 'd', ('id',))
	    v[:] = dat.alt
	    v = gid.createVariable('mixing_ratio', 'd', ('id',))
	    v[:] = dat.mix
	    v = gid.createVariable('mixing_ratio_error', 'd', ('id',))
	    v[:] = dat.err
	    v = gid.createVariable('date_components', 'h', ('id', 'idate'))
	    v[:] = dat.time
	    v = gid.createVariable('sampling_strategy', 'h', ('id',))
	    v[:] = dat.sampling_strategy
	    v = gid.createVariable('station_id', 'i', ('id',))
	    v[:] = dat.stat_id
	    v = gid.createVariable('site_identifier', 'S1', ('id','site_chars'))
	    dat.code = ['%6s'%x for x in dat.code]
	    dat.code = array([(x[0],x[1],x[2],x[3],x[4],x[5]) for x in dat.code])
	    #codes[:,:] = [[x[i] for x in dat.code] for i in xrange(6)]
	    v[:] = dat.code
	fid.close()


    def read_pickled(self, tracer):
	if not hasattr(self, tracer): self.add_tracer(tracer)
	flist =  sorted(glob.glob(self.path_in+'/observations/pickle/'+tracer+'/surface/*.pickle'))
	statcodes = ['nostat']
	statid = [-1]
	for ifile, file in enumerate(flist):
            print "Reading observation file", file
	    f = open(file,'r')
	    odat = cPickle.load(f)
	    f.close()
            filter = (odat['time']>=self.ti)*(odat['time']<=self.tf)
            for key in odat :
                if not key in ['code', 'filename']: odat[key] = odat[key][filter]
	        if key == 'code' : 
		    if shape(odat[key]) == shape(filter) : 
			odat[key] = odat[key][filter]
		    elif shape(odat[key]) == (1,) or type(odat[key]) in [str,string_] :
			odat[key] = array([odat[key]]*sum(filter))
		    else :
			print "Shape mismatch between odat[code] and filer:"
			print "shape(odat[code]:", shape(odat[key])
			print "shape(filter):", shape(filter)
			print "Value \""+odat[key][0]+"\" used."
			odat[key] = array([odat[key][0]]*sum(filter))
	    if not 'err' in odat : 
		print "No error estimate provided for station, negative uncertainty used"
		odat['err'] = odat['mix']*0.-1
            if len(odat['code']) > 0 :
                if not odat['code'][0] in statcodes :
                    statcodes.append(odat['code'][0])
                    statid.append(statid[-1]+1)
                odat['stat_id'] = ones(len(odat['code']))*statid[statcodes.index(odat['code'][0])]
                # create one unique index per obs
                indices = arange(self.idmax, self.idmax+len(odat['time']))
                odat['id'] = indices
                getattr(self, tracer).extend(odat)
                # for C13: create corresponding invalid CH4 data, with the same indices:
                if tracer == 'C13CH4' : 
                    odat['mix'][:] = -1
                    odat['err'][:] = -1
                    self.CH4.extend(odat)
                # increase index for next iterations
                self.idmax = self.idmax+len(indices)
                    
		    
def create_point_observations_d13c(path_in, file_out, ti, tf, sampling_strategy):
    obs = observations(ti, tf, path_in, file_out)
    obs.read_pickled('CH4')
    obs.read_pickled('C13CH4')
    obs.sort()
    obs.convert_dates()
    obs.CH4.sampling_strategy = ones(len(obs.CH4.id), dtype=int16)*sampling_strategy
    obs.C13CH4.sampling_strategy = ones(len(obs.C13CH4.id), dtype=int16)*sampling_strategy
    obs.write()


#def import_noaa_ch4_file(file, ti, tf):
    #print "Reading observation file "+file
    #file = open(file)
    #lines = file.readlines()
    #file.close()
    #header = [l for l in lines if l.startswith('#')]
    #fields = header[-1].replace('# data_fields:','').strip().split()
    #data = [l for l in lines if not l.startswith('#')]
    #data = array([l.split() for l in data])
    #lats = array(data[:,fields.index('sample_latitude')], dtype=float64)
    #lons = array(data[:,fields.index('sample_longitude')], dtype=float64)
    #alts = array(data[:,fields.index('sample_altitude')], dtype=float64)
    #mix = array(data[:,fields.index('analysis_value')], dtype=float64)
    #err = array(data[:,fields.index('analysis_uncertainty')], dtype=float64)
    #flag = data[:,fields.index('analysis_flag')]
    #code = data[:,fields.index('sample_site_code')]
    #date = array([datetime(int(yy),int(mm),int(dd),int(hh),int(MM),int(ss)) for (yy,mm,dd,hh,MM,ss) in zip(data[:,fields.index('sample_year')],data[:,fields.index('sample_month')],data[:,fields.index('sample_day')],data[:,fields.index('sample_hour')],data[:,fields.index('sample_minute')],data[:,fields.index('sample_seconds')])])
    ## filter
    #filter = (flag == '...')*(date>=ti)*(date<=tf)
    #return {'date':date[filter],'lats':lats[filter],'lons':lons[filter],'alts':alts[filter],'mix':mix[filter],'err':err[filter],'code':code[filter]}
    
#def import_pickled_obs(file, ti, tf):
    #print "Reading observation file ", file
    #data = pic2dic(file)
    #filter = (data['date']>=ti)*(data['date']<=tf)
    #for key in data:
        #if not key in ['code', 'file']:
            #data[key] = data[key][filter]
    #return data
