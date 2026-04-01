#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
sys.dont_write_bytecode = True

from numpy import *
# configure numpy so that divide by zero raises an error
seterr(divide='raise', over='raise')

from RunTM5_base import RunTM5 as RunTM5_base

class RunTM5(RunTM5_base):

    def logCosh(self, xinput):
        """
        log(cosh(x)) overflows for large x because of the cosh function, even though its log is perfectly well bounded.
        So we use the asymptotic behavior of log(cosh(x)). As x --> +inf, log(cosh(x)) --> x-log(2). As x --> -inf,
        log(cosh(x)) --> -x-log(2). Basically, for large x, log(cosh(x)) --> abs(x) - log(2).
        """
        return array([abs(x)-log(2) if abs(x) > 50.0 else log(cosh(x)) for x in xinput], xinput.dtype)

    def backgroundCost(self):
        """
        Calculate the background cost, but account for possible nonlinear emissions. In the absence of nonlinear emissions,
        J_bg = 0.5*sum(self.state_preco*self.state_preco). In the presence of nonlinear emissions, for categories with linear
        emissions, the contribution to the cost function is still 0.5*sum(state_preco*state_preco), where state_preco is the
        part of self.state_preco for that category. If a category has non-linear emissions, then

        J_bg = 0.5 * [M x_0 f(xi)]^T [M x_0 f(xi)]

        where B^(-1) = M^T M and x-x_0 = x_0 f(xi).
        """

        J_bg = 0.0
        for tracer in self.species:
            for c,cat_key in enumerate(self.Emission[tracer]['cat_list']):
                categ = cat_key[0]
                ipos = self.preco.block_dict[tracer][categ]['ipos']
                cat_blk = self.preco.block_dict[tracer][categ]['cat_blk']
                xi = self.state_preco[ipos:ipos+cat_blk]

                if self.preco.optim_type[tracer][categ] == 2:
                    x0 = self.state_prior_model[ipos:ipos+cat_blk]
                    emis = x0 * (self.logCosh(xi) + xi)/log(2)
                    emis = self.preco.mult_MT(emis, tracer, categ)
                    J_bg += 0.5*sum(emis*emis)

                else:
                    J_bg += 0.5*sum(xi*xi)

        return J_bg

    def backgroundGradient(self):
        """
        For categories with nonlinear (type 2) emission, the gradient of the background cost function with respect
        to the control parameter in preco space is

        \partial J_bg/\partial xi = x_0 q(xi) . [M M^T x_0 f(xi)]

        where "." denotes an element-wise multiplication.
        """
        #self.preco.blockIndices() # calculate ipos and cat_blk for all categories

        grad_Jbg = zeros_like(self.state_preco)
        for tracer in self.species:
            for c,cat_key in enumerate(self.Emission[tracer]['cat_list']):
                categ = cat_key[0]
                ipos = self.preco.block_dict[tracer][categ]['ipos']
                cat_blk = self.preco.block_dict[tracer][categ]['cat_blk']

                if self.preco.optim_type[tracer][categ] == 2:
                    xi = self.state_preco[ipos:ipos+cat_blk]
                    q = (tanh(xi)+1.0)/log(2)
                    prevec = q * self.state_prior_model[ipos:ipos+cat_blk]
                    f = (self.logCosh(xi) + xi)/log(2)
                    postvec = f * self.state_prior_model[ipos:ipos+cat_blk]
                    # Now multiply by MM^T
                    postvec = self.preco.mult_MT(postvec, tracer, categ)
                    postvec = self.preco.mult_M(postvec, tracer, categ)
                    grad_Jbg[ipos:ipos+cat_blk] = prevec * postvec

                else:
                    grad_Jbg[ipos:ipos+cat_blk] = self.state_preco[ipos:ipos+cat_blk]

        return grad_Jbg
