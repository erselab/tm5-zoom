#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os
sys.dont_write_bytecode = True

from numpy import *
from datetime import datetime
from collections import defaultdict

import pickle
from copy import deepcopy
from netCDF4 import Dataset

from tm5_utils import precon
from Precon_base import Precon as Precon_base

"""
We will try to implement nonlinear emissions, properly this time.
"""

# configure numpy so that divide by zero raises an error
seterr(divide='raise', over='raise')

class Precon(Precon_base):

    def __init__(self, *args, **kwargs):
        super(Precon, self).__init__(*args, **kwargs)
        self.blockIndices()
        self.temp_corr_inv = defaultdict(dict)
        self.calculateInvTempCorr()
        self.hor_choices_with_zero_eigvals = ['r'] # maintain a list of correlation choices which may give identically zero eigenvalues

    def logCosh(self, xinput):
        """
        log(cosh(x)) overflows for large x because of the cosh function, even though its log is perfectly well bounded.
        So we use the asymptotic behavior of log(cosh(x)). As x --> +inf, log(cosh(x)) --> x-log(2). As x --> -inf,
        log(cosh(x)) --> -x-log(2). Basically, for large x, log(cosh(x)) --> abs(x) - log(2).
        """
        return np.array([abs(x)-np.log(2) if abs(x) > 50.0 else np.log(np.cosh(x)) for x in xinput], xinput.dtype)

    def matrix_square_root(self, B):
        # Given a real symmetric matrix B, calculate L such that LL^T = B
        # Actually, calculate L as the product of a unitary matrix and a diagonal matrix
        # This version avoids zero eigenvalues
        eig_tol = 1.0E-10

        lam,P = np.linalg.eigh(B)
        # Sort eigenvalues and switch columns of P accordingly
        sort_order = np.argsort(lam)
        lam = lam[sort_order]
        lam = np.where(lam<eig_tol, eig_tol, lam)
        P = P[:, sort_order]
        D = np.diag(sqrt(lam))
        # Make sure that the elements in the top row of P are non-negative
        col_sign = np.where(P[0]<0.0, -1.0, 1.0)
        P = P*col_sign
        return P, D

    def calculateInvTempCorr(self):
        for tracer in self.species:
            for cat_key in self.Emission[tracer]['cat_list']:
               tcorr = cat_key[2]  # time-correlation key 9.50-e-monthly
               cat = cat_key[0]
               re = self.Emission[tracer]['cat_opt'][cat_key]  # info about regions and errors
               region = re[0]['region']   # this info is same for possible other regions...
               time_interval = self.Emission[region][tracer][cat]['time_interval']
               res_key       = self.Emission[region][tracer][cat]['time_resolution']
               temp_corlen   = float(tcorr[:4].strip())    # actually unit is month:
               if res_key.find('monthly') != -1:
                  dt = time_interval['dt'].months
               elif res_key.find('daily') != -1:
                  dt = time_interval['dt'].days/30.0   # assumes 30 day in a month
               else:
                  print("invalid time resolution:", res_key)
                  sys.exit()
               nt = len(time_interval['time_start'])
               Temp_L  = np.zeros((nt,nt))
               P_t, D_t = self.calc_temp_corr(temp_corlen,dt,nt)
               Temp_L = P_t*(1.0/np.diag(D_t))
               self.temp_corr_inv[tracer][cat] = Temp_L

    def readInvHorCorr(self, tracer, category):
        file_name = self.hor_corr_files[tracer][category]
        P_h, D_h = self.read_latlon(file_name)
        # For certain correlation choices such as 'r', some of the eigenvalues are identically zero
        if self.hor_corr_choices[tracer][category] in self.hor_choices_with_zero_eigvals:
            # I want to use 'where(abs(D_h) < 1.0E-6, 0.0, 1.0/D_h)', but numpy evaluation is not deferred, i.e.,
            # it tries to calculate 1/D_h even when D_h is zero. So I use list comprehension.
            inv_D = np.array([0.0 if abs(zeta) < 1.0E-6 else 1.0/zeta for zeta in D_h], np.float64)
        else:
            inv_D = 1.0/D_h
        Hor_L = P_h * inv_D
        return Hor_L

    def mult_MT(self, v, tracer, categ):
        Temp_L = np.transpose(self.temp_corr_inv[tracer][categ])
        Hor_L = np.transpose(self.readInvHorCorr(tracer, categ))
        ipos = self.block_dict[tracer][categ]['ipos']
        cat_blk = self.block_dict[tracer][categ]['cat_blk']
        G_state = self.G_state[ipos:ipos+cat_blk]
        G_mask = (abs(G_state) > 1.0E-10)
        v_trans = precon.mult_MT(G_state, G_mask, Temp_L, Hor_L, v, self.max_threads)
        return v_trans

    def mult_M(self, v, tracer, categ):
        Temp_L = self.temp_corr_inv[tracer][categ]
        Hor_L = self.readInvHorCorr(tracer, categ)
        ipos = self.block_dict[tracer][categ]['ipos']
        cat_blk = self.block_dict[tracer][categ]['cat_blk']
        G_state = self.G_state[ipos:ipos+cat_blk]
        G_mask = (abs(G_state) > 1.0E-10)
        v_trans = precon.mult_M(G_state, G_mask, Temp_L, Hor_L, v, self.max_threads)
        return v_trans

    def xc_to_x(self, x_c, x_prior):
        # xc_to_c converts the preconditioned space to normal space
        x = zeros_like(x_prior)
        if self.Optim_dict['emission']:
            t1 = datetime.now()
            ipos = 0
            for tracer in self.species:
                for c,cat_key in enumerate(self.Emission[tracer]['cat_list']):
                    nt =    self.Emission[tracer]['cat_nt'][c]
                    n_hor = self.Emission[tracer]['cat_n_hor'][c]
                    Hor_L  = self.Emission[tracer]['cat_Hor_L'][c]
                    Temp_L = self.Emission[tracer]['cat_Temp_L'][c]
                    cat_name = cat_key[0]
                    cat_blk = nt*n_hor
                    if self.optim_type[tracer][cat_name] == 2:
                        xc_slice = x_c[ipos:ipos+cat_blk]
                        x[ipos:ipos+cat_blk] = x_prior[ipos:ipos+cat_blk] * ((self.logCosh(xc_slice) + xc_slice)/np.log(2) + 1.0)
                    else:
                        # The following only adds to elements between ipos and ipos+cat_blk
                        x[ipos:ipos+cat_blk] += \
                            precon.xc_to_x(self.G_state,Temp_L,Hor_L,x_c,ipos,self.max_threads)[ipos:ipos+cat_blk]
                        # Add the prior
                        x[ipos:ipos+cat_blk] += x_prior[ipos:ipos+cat_blk]
                    ipos += cat_blk
            t2 = datetime.now()
            sys.stderr.write("Emission preconditioned in %s\n"%str(t2-t1))

        if self.Optim_dict['iniconc']:
            print('Iniconc preconditioning is not implemented yet in xc_to_x in class Precon...')
            sys.exit(0)

        if self.Optim_dict['parameters']:
            x[-self.n_param:] += self.G_state[-self.n_param:]*dot(self.Bias_L,x_c[-self.n_param:])

        return x

    def g_to_gc(self, g):
        g_c = zeros_like(g)
        if self.Optim_dict['emission']:
            t1 = datetime.now()
            ipos = 0
            for tracer in self.species:
                for c,cat_key in enumerate(self.Emission[tracer]['cat_list']):
                    nt =    self.Emission[tracer]['cat_nt'][c]
                    n_hor = self.Emission[tracer]['cat_n_hor'][c]
                    Hor_Lt = transpose(self.Emission[tracer]['cat_Hor_L'][c])
                    Temp_Lt = transpose(self.Emission[tracer]['cat_Temp_L'][c])
                    cat_name = cat_key[0]
                    cat_blk = nt*n_hor
                    if self.optim_type[tracer][cat_name] == 2:
                        xc_slice = self.tm5.state_preco[ipos:ipos+cat_blk]
                        q = (np.tanh(xc_slice) + 1.0)/np.log(2)
                        g_c[ipos:ipos+cat_blk] = q * self.tm5.state_prior_model[ipos:ipos+cat_blk] * g[ipos:ipos+cat_blk]
                    else:
                        g_c[ipos:ipos+cat_blk] += \
                            precon.g_to_gc(self.G_state,Temp_Lt,Hor_Lt,g,ipos,self.max_threads)[ipos:ipos+cat_blk]
                    ipos += cat_blk
                    del Hor_Lt # save memory

            t2 = datetime.now()
            sys.stderr.write("Adjoint emission preconditioned in %s\n"%str(t2-t1))

        if self.Optim_dict['iniconc']:
            print('Iniconc preconditioning is not implemented yet in g_to_gc in class Precon...')
            sys.exit(0)

        if self.Optim_dict['parameters']:
            g_c[-self.n_param:] = dot(self.Bias_Lt,self.G_state[-self.n_param:]*g[-self.n_param:])

        return g_c

    def blockIndices(self):
        # Calculate ipos and cat_blk for all tracers and categories
        self.block_dict = dict.fromkeys(self.species)
        ipos = 0
        for tracer in self.species:
            self.block_dict[tracer] = dict()
            for c,cat_key in enumerate(self.Emission[tracer]['cat_list']):
                nt =    self.Emission[tracer]['cat_nt'][c]
                n_hor = self.Emission[tracer]['cat_n_hor'][c]
                cat_name = cat_key[0]
                cat_blk = nt*n_hor
                self.block_dict[tracer][cat_name] = {'cat_num': c, 'nt': nt, 'n_hor': n_hor, 'ipos': ipos, 'cat_blk': cat_blk}
                ipos += cat_blk

    def state2struct(self,state, replace_field = None):
        emis = None
        iniconc = None
        parameters = None
        ipos = 0

        if self.Optim_dict['emission']:
            emis = dict.fromkeys(self.region_names)
            # start with the base emissions:
            for region in self.region_names:
                emis[region] = dict.fromkeys(self.species)
                for tracer in self.species:
                    categories = self.Emission[region][tracer]['categories']
                    emis[region][tracer] = dict.fromkeys(categories)
                    for cat in categories:
                        if replace_field == None:
                            emstore = deepcopy(self.tm5.Prior_Emission[region][tracer][cat]['emission_data'])
                        else:
                            emstore = deepcopy(replace_field[region][tracer][cat]['emission_data'])
                        emis[region][tracer][cat] = {'emission_data': emstore}

            # replace the part that has been optimized:
            for tracer in self.species:
                for c, cat_key in enumerate(self.Emission[tracer]['cat_list']):
                    cat         = cat_key[0]
                    re          = self.Emission[tracer]['cat_opt'][cat_key]
                    corr_file   = self.Emission[tracer]['cat_Bh_file'][c]
                    nt          = self.Emission[tracer]['cat_nt'][c]
                    vec2ll_file = self.Emission[tracer]['cat_vec2ll_file'][c]

                    if os.path.isfile(vec2ll_file):
                        with Dataset(vec2ll_file,'r') as f:
                            n_hor = len(f.dimensions['n_hor'])
                            # note: switch here to python count....
                            vec2ll_i = f.variables['vec2ll_i'][:] - 1
                            vec2ll_j = f.variables['vec2ll_j'][:] - 1
                            vec2ll_region = f.variables['vec2ll_region'][:] - 1
                            # note: switch here to python count....
                            vec2ll_lon = f.variables['vec2ll_lon'][:]
                            vec2ll_lat = f.variables['vec2ll_lat'][:]
                            vec2ll_enter_region = f.variables['vec2ll_enter_region'][:]
                            vec2ll_leave_region = f.variables['vec2ll_leave_region'][:]
                    else:
                        print('vec2ll file not yet created. Done in forward run => do this first')
                        sys.exit(2)

                    for it in range(nt):
                        for i_hor in range(n_hor):
                            if vec2ll_enter_region[i_hor] == 1:
                                iregion = vec2ll_region[i_hor]
                                region = self.region_names[iregion]
                            i = vec2ll_i[i_hor]
                            j = vec2ll_j[i_hor]
                            emis[region][tracer][cat]['emission_data'][it,j,i] = state[ipos]
                            ipos += 1

            del emstore

        if self.Optim_dict['iniconc']:
            pass

        if self.Optim_dict['parameters']:
            parameters = zeros(self.n_param)
            for i in range(self.n_param):
                parameters[i] = state[ipos]
                ipos += 1

        return emis, iniconc, parameters
