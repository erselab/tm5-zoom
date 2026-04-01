#!/usr/bin/env python
# dirty tools for InGOS

from File_Tools import *

def propagate_emissions(rcf):
    #### TO BE USED ONLY FOR FORWARD SIMULATIONS!!!
    """ Calculate missing rc keys for emissions """
    regions = rcf.get('regions').split()
    tracers = rcf.get('my.tracer').split(',')
    categories = rcf.get('emission.category.names').split(',')
    ncat = len(categories)
    for ireg,region in enumerate(regions) :
	for itrac,tracer in enumerate(tracers) :
	    rcf.copy_from_parent([tracer,region],'emission','category.names')
	    rcf.setkey('emission.'+tracer+'.'+region+'.categories', ncat)
	    for icat,cat in enumerate(categories) :
		# reconstruct legacy keys:
		err = float(rcf.copy_from_parent([tracer,region,cat],'emission.category','uncertainty'))
		hcorlen = float(rcf.copy_from_parent([tracer,region,cat],'emission.category','hcorlen'))
		hcortype = rcf.copy_from_parent([tracer,region,cat],'emission.category','hcortype')
		tcorlen = float(rcf.copy_from_parent([tracer,region,cat],'emission.category','tcorlen'))
		tcortype = rcf.copy_from_parent([tracer,region,cat],'emission.category','tcortype')
		tres = rcf.copy_from_parent([tracer,region,cat],'emission.category','tres')
		optimize = int(rcf.copy_from_parent([tracer,region,cat],'emission.category','optimize'))

		fmt = '%-30s; %.1f ; %.1f-%s ; %.1f-%s-%s ; %i ; def-def-0000'
		value = fmt%(cat,err,hcorlen,hcortype,tcorlen,tcortype,tres,optimize)
		rcf.setkey('%s.region%i.category%i'%(tracer,ireg+1,icat+1),value)
		rcf.setkey('emission.%s.%s.category%i'%(tracer,region,icat+1),value)

	for icat, cat in enumerate(categories):
	    # overwrite d13C errors with d13C ones
	    d13c,ed13c=rcf.copy_from_parent([cat,region],'emission.category','d13C').split()
	    rcf.setkey('emission.category.C13CH4.'+region+'.'+cat+'.uncertainty',float(ed13c))
    return rcf

def interpolate_zoom_ini(rcf, file_out):
    """ adds zoomed regions in a coarse grid mix file by linear interpolation of a 6x4 region.
        use for initializing TM5 with zoom when only coarse mix fields are available """
    from scipy.interpolate import RectBivariateSpline
    print 'Interpolate zoom regions in 6x4 mix file'
    inif = n4todict(rcf.get('start.2.iniconcfile'))
    regions = rcf.get('regions').split()
    try :
	regions.remove('glb600x400')
    except ValueError :
	print "A glb600x400 region is needed"
	#raise
    glb6x4 = inif['glb600x400']['mix']
    cgx = linspace(-177,177,60)
    cgy = linspace(-88,88,45)
    for region in regions:
	print region
	# Refine region globally
	dx = 6/int(rcf.get('region.'+region+'.xref'))
	dy = 4/int(rcf.get('region.'+region+'.yref'))
	nx = 360/dx
	ny = 180/dy
	glo = zeros([glb6x4.shape[0], glb6x4.shape[1], glb6x4.shape[2],ny,nx])
	for tracer in xrange(glb6x4.shape[0]):
	    print 'Tracer',tracer
	    for tstep in xrange(glb6x4.shape[1]):
		print 'Time step',tstep
		for lev in xrange(glb6x4.shape[2]):
		    refine = RectBivariateSpline(cgy,cgx,glb6x4[tracer, tstep, lev,:,:],kx=1,ky=1)
		    for ilat in xrange(ny):
			for ilon in xrange(nx):
			    glo[tracer,tstep,lev,ilat,ilon] = refine(ilat*dy+dy/2.-90, ilon*dx+dx/2.-180)
	# select just the part we need
	xbeg, xend = int(rcf.get('region.'+region+'.xbeg')), int(rcf.get('region.'+region+'.xend'))
	ybeg, yend = int(rcf.get('region.'+region+'.ybeg')), int(rcf.get('region.'+region+'.yend'))
	ixbeg, ixend = (xbeg+180)/dx, (xend+180)/dx
	iybeg, iyend = (ybeg+90)/dy, (yend+90)/dy
	inif[region] = {'mix':glo[:,:,:,iybeg:iyend,ixbeg:ixend]}

    #save
    out = Dataset(file_out, 'w')
    out.createDimension('times', size=glb6x4.shape[1])
    out.createDimension('tracers', size=glb6x4.shape[0])
    out.createDimension('idate', size=6)
    out.createDimension('levels', size=glb6x4.shape[2])
    out.createDimension('boundaries', size=glb6x4.shape[2]+1)
    for region in inif.keys():
	reg = out.createGroup(region)
	reg.createDimension('latitude', size=inif[region]['mix'].shape[3])
	reg.createDimension('longitude', size=inif[region]['mix'].shape[4])
	mix = reg.createVariable('mix', 'f8', ['tracers','times','levels','latitude','longitude'])
	mix[:] = inif[region]['mix'][:]
    out.setncattr('nregions', int32(len(inif.keys())))
    out.setncattr('index_CH4', int32(1))
    out.setncattr('index_C13CH4', int32(2))
    print 'finished'

    #return inif

def d13c(ch4, c13, Rstd=0.0112372):
    return (c13/(ch4-c13)/Rstd-1)*1000.

def d13c_to_c13(d13c, ch4, Rstd=0.0112372):
    x = (d13c/1000.+1)*Rstd
    c13 = x*ch4/(1+x)
    if not isscalar(c13):
	c13[isnan(c13)] = 0.
    return c13

def em2vec(emis, vec2llf):
    nt = emis.shape[0]
    vec = array([])
    vec2ll = n4todict(vec2llf)
    ilon = vec2ll['vec2ll_i']-1
    ilat = vec2ll['vec2ll_j']-1
    for itim in xrange(nt):
	vec = append(vec, emis[itim,ilat,ilon])
    return vec

def vec2em(vec, vec2llf, check=False):
    vec2ll = n4todict(vec2llf)
    ilon = vec2ll['vec2ll_i']-1
    ilat = vec2ll['vec2ll_j']-1
    nt = len(vec)/len(ilon)
    lon_margin = amin(ilon)
    lat_margin = amin(ilat)
    emis = zeros([nt, amax(ilat)+lat_margin+1, amax(ilon)+lon_margin+1])
    vec = vec.reshape(nt, len(unique(ilat)), len(unique(ilon)))
    emis[:, lat_margin:-lat_margin, lon_margin:-lon_margin] = vec
    if check :
	emis2 = emis*0
	vec = vec.reshape(nt,-1)
	for tt in range(nt):
	    for ii in ilon:
		for jj in ilat:
		    emis2[tt,jj,ii] = vec[tt, (ilon==ii)*(ilat==jj)]
	if sum(emis-emis2) != 0 :
	    print "Error, both methods should give the same answer"
	else :
	    print "No error found"
    return emis

def setup_corr(hor_cor_file, dt, nt, tcorr):
    f = Dataset(hor_cor_file)
    P_h = f.variables['P'][:].transpose()
    D_h = f.variables['sqrt_lam'][:]
    f.close()
    Hor_L = P_h*D_h
    P_t, D_t = calc_temp_corr(tcorr, dt, nt)
    Temp_L = dot(P_t, D_t)
    return Hor_L, Temp_L

def calc_temp_corr(corlen, dt, n):
    A = zeros((n,n))
    P = zeros((n,n))
    D = zeros((n,n))
    lam = zeros(n)
    if corlen<1.e-20:
	A, P, D = eye(n), eye(n), eye(n)
	lam = ones(n)
    else :
	dummy_X, dummy_Y = meshgrid(arange(n), arange(n))
	A = exp(-abs(dummy_X-dummy_Y)*dt/corlen)
	P,D = matrix_square_root(A)
    return P, D

def matrix_square_root(B):
    # Given a real symmetric matrix B, calculate L such that LL^T = B
    # Actually, calculate L as the product of a unitary matrix and a diagonal matrix
    lam,P = linalg.eigh(B)
    # Sort eigenvalues and switch columns of P accordingly
    sort_order = argsort(lam)
    lam = lam[sort_order]
    lam[lam<0.0] = 0.0
    P = P[:, sort_order]
    D = diag(sqrt(lam))
    # Make sure that the elements in the top row of P are non-negative
    col_sign = where(P[0]<0.0, -1.0, 1.0)
    P = P*col_sign
    return P, D

def xc_to_x(errvec, adjvec, nt, dt, tcorlen, hcorfile):
    """ errvec : emission uncertainty (in percentage)
	adjvec : adjoint vector
	nt : number of time steps in emissions
	dt : time resolution
	tcorlen : temporal correlation lenght (in months)
	hcorfile : horizontal correlation matrix (singular vectors and values). Determine the horizontal correlation length"""
    nhor = len(errvec)/nt
    print hcorfile
    hcorl,tcorl = setup_corr(hcorfile, dt, nt, tcorlen)
    emvec = 0*errvec
    for ii in xrange(nt):
	for jj in xrange(nt):
	    emvec[ii*nhor:(ii+1)*nhor] += errvec[ii*nhor:(ii+1)*nhor]*dot(tcorl[ii,jj]*hcorl, adjvec[jj*nhor:(jj+1)*nhor])
    return emvec 

def apply_random_perturbation(error, hcorlen, hcortype, tcorlen, tres, tint, region, rcf):
    # calculate time step
    if 'monthly' in tres : dt = tint.months
    if 'daily' in tres : dt = tint.days/30.
    nt = error.shape[0]

    # find the correlation files
    corrpath = rcf.get('correlation.inputdir')
    vec2llf = corrpath+'/vec2ll_'+region+'.nc'
    hcorfile = '%s/Bh:%s:%s_%5.5i_%s.nc'%(rcf.get('correlation.inputdir'),rcf.get('my.zoom'),region,hcorlen,hcortype)

    # convert emission array to a vector, and compute the uncertainty
    errvec = em2vec(error, vec2llf)

    # generate a random perturbation vector
    adjvec = random.uniform(-1., 1., len(errvec))

    # calculate the new emissions
    newvec = xc_to_x(errvec, adjvec, nt, dt, tcorlen, hcorfile)

    # convert back to array shape, and save.
    return vec2em(newvec, vec2llf)
