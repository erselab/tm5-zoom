#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os, shutil, glob, calendar
import numpy as np
from Utilities import *
from datetime import datetime, timedelta
from tarfile import open as TarFile
from dateutil.relativedelta import relativedelta
from collections import defaultdict
import tempfile

# Optional module
from helper_functions import get_tqdm_cols
try:
    from tqdm import tqdm
except ImportError:
    from helper_functions import Dummy_TQDM as tqdm
tqdm_cols = get_tqdm_cols()

class LevelDefinitions(object):
    """
    Both the InitialConcentration and ApplySatelliteObs classes use level definitions from
    ECMWF for their pressure boundaries. We define them here, to be derived by any class that
    wants to use them.
    """
    def __init__(self):
        super(LevelDefinitions, self).__init__()
        self.AT_coeffs = {} # in Pascals
        self.BT_coeffs = {}
        # 25 layer ERA5 TM5
        self.AT_coeffs['ml137/tropo25a'] = np.array([
            0.00000000e+00, 2.28359380e+01, 2.02484375e+02, 9.26507813e+02, 1.96150000e+03, 3.95596094e+03, 6.16853125e+03, 8.88045312e+03,
            1.19013398e+04, 1.41733242e+04, 1.68886875e+04, 1.89174609e+04, 2.00870859e+04, 2.03618164e+04, 1.98593906e+04, 1.79016211e+04,
            1.55082568e+04, 1.22115479e+04, 8.60852539e+03, 6.15607422e+03, 3.91149048e+03, 1.72944898e+03, 7.29744141e+02, 3.16420746e+02,
            1.07415741e+02, 0.00000000e+00,
            ])
        self.BT_coeffs['ml137/tropo25a'] = np.array([
            1.00000000e+00, 9.91984000e-01, 9.80072000e-01, 9.49064000e-01, 9.11448000e-01, 8.43881000e-01, 7.70798000e-01, 6.80643000e-01,
            5.76692000e-01, 4.93800000e-01, 3.84363000e-01, 2.85354000e-01, 2.03491000e-01, 1.68910000e-01, 7.79580000e-02, 3.21760000e-02,
            1.18060000e-02, 1.99200000e-03, 5.90000000e-05, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
             0.00000000e+00, 0.00000000e+00,
            ])
        # 34 layer ERA5 TM5
        self.AT_coeffs['ml137/tropo34a'] = np.array([
            0.00000000e+00, 2.28359380e+01, 2.02484375e+02, 9.26507813e+02, 1.96150000e+03, 3.95596094e+03, 6.16853125e+03,
            8.88045312e+03, 1.19013398e+04, 1.41733242e+04, 1.68886875e+04, 1.80069258e+04, 1.89174609e+04, 1.96085723e+04,
            2.00870859e+04, 2.03618164e+04, 2.04123086e+04, 2.02196641e+04, 1.98593906e+04, 1.90312891e+04, 1.79016211e+04,
            1.70087891e+04, 1.55082568e+04, 1.38813311e+04, 1.22115479e+04, 1.05846318e+04, 8.60852539e+03, 7.31186914e+03,
            6.15607422e+03, 3.91149048e+03, 1.72944898e+03, 7.29744141e+02, 3.16420746e+02, 1.07415741e+02, 0.00000000e+00,
            ])
        self.BT_coeffs['ml137/tropo34a'] = np.array([
            1.00000000e+00, 9.91984000e-01, 9.80072000e-01, 9.49064000e-01, 9.11448000e-01, 8.43881000e-01, 7.70798000e-01,
            6.80643000e-01, 5.76692000e-01, 4.93800000e-01, 3.84363000e-01, 3.32939000e-01, 2.85354000e-01, 2.42244000e-01,
            2.03491000e-01, 1.68910000e-01, 1.24448000e-01, 9.94620000e-02, 7.79580000e-02, 5.17730000e-02, 3.21760000e-02,
            2.23550000e-02, 1.18060000e-02, 5.37800000e-03, 1.99200000e-03, 5.62000000e-04, 5.90000000e-05, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            ])
        # 25 layer EI TM5
        self.AT_coeffs['ml60/tropo25'] = np.array([
            0.00000000e+00, 7.36774300e+00, 2.10393890e+02, 8.55361755e+02, 2.06377979e+03, 3.85091333e+03, 6.14431494e+03, 8.80235644e+03,
            1.16327588e+04, 1.44111240e+04, 1.68994688e+04, 1.88647500e+04, 2.00974023e+04, 2.04298633e+04, 1.97551094e+04, 1.80451836e+04,
            1.53798057e+04, 1.20774463e+04, 8.76505371e+03, 6.01801953e+03, 3.96029150e+03, 1.68064026e+03, 7.13218079e+02, 2.98495789e+02,
            9.56369630e+01, 0.00000000e+00,
            ])
        self.BT_coeffs['ml60/tropo25'] = np.array([
            1.00000000e+00, 9.94019450e-01, 9.79662720e-01, 9.51821510e-01, 9.07883880e-01, 8.47374920e-01, 7.71596610e-01, 6.83268610e-01,
            5.86168410e-01, 4.84771580e-01, 3.83892150e-01, 2.88322960e-01, 2.02475900e-01, 1.30022510e-01, 7.35338300e-02, 3.41211600e-02,
            1.11429100e-02, 1.81516000e-03, 7.58200000e-05, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00,
            ])

        # 34 layer EI TM5
        self.AT_coeffs['ml60/tropo34'] = np.array([
            0.00000000e+00, 7.36774300e+00, 2.10393890e+02, 8.55361755e+02, 2.06377979e+03, 3.85091333e+03, 6.14431494e+03, 8.80235644e+03,
            1.16327588e+04, 1.44111240e+04, 1.68994688e+04, 1.79613574e+04, 1.88647500e+04, 1.95843301e+04, 2.00974023e+04, 2.03844805e+04,
            2.04298633e+04, 2.02222051e+04, 1.97551094e+04, 1.90276953e+04, 1.80451836e+04, 1.68194746e+04, 1.53798057e+04, 1.37753252e+04,
            1.20774463e+04, 1.03761270e+04, 8.76505371e+03, 7.30663135e+03, 6.01801953e+03, 3.96029150e+03, 1.68064026e+03, 7.13218079e+02,
            2.98495789e+02, 9.56369630e+01, 0.00000000e+00
            ])
        self.BT_coeffs['ml60/tropo34'] = np.array([
            1.0000000e+00, 9.9401945e-01, 9.7966272e-01, 9.5182151e-01, 9.0788388e-01, 8.4737492e-01, 7.7159661e-01, 6.8326861e-01,
            5.8616841e-01, 4.8477158e-01, 3.8389215e-01, 3.3515489e-01, 2.8832296e-01, 2.4393314e-01, 2.0247590e-01, 1.6438432e-01,
            1.3002251e-01, 9.9674690e-02, 7.3533830e-02, 5.1690410e-02, 3.4121160e-02, 2.0677880e-02, 1.1142910e-02, 5.0811200e-03,
            1.8151600e-03, 4.6139000e-04, 7.5820000e-05, 0.0000000e+00, 0.0000000e+00, 0.0000000e+00, 0.0000000e+00, 0.0000000e+00,
            0.0000000e+00, 0.0000000e+00, 0.0000000e+00
            ])

        # 36 layer EI TM5 (experimental)
        self.AT_coeffs['ml60/tropo36'] = np.array([
            0.00000000e+00, 0.00000000e+00, 7.36774300e+00, 2.10393890e+02, 4.67333588e+02, 8.55361755e+02, 2.06377979e+03, 2.88769653e+03,
            3.85091333e+03, 6.14431494e+03, 7.43880322e+03, 8.80235644e+03, 1.16327588e+04, 1.30432188e+04, 1.44111240e+04, 1.68994688e+04,
            1.79613574e+04, 1.88647500e+04, 2.00974023e+04, 2.03844805e+04, 2.04298633e+04, 1.97551094e+04, 1.90276953e+04, 1.80451836e+04,
            1.53798057e+04, 1.37753252e+04, 1.20774463e+04, 8.76505371e+03, 6.01801953e+03, 3.96029150e+03, 2.57988867e+03, 1.68064026e+03,
            7.13218079e+02, 4.64618134e+02, 2.98495789e+02, 9.56369630e+01, 0.00000000e+00,
            ])
        self.BT_coeffs['ml60/tropo36'] = np.array([
            1.00000000e+00, 9.97630000e-01, 9.94019000e-01, 9.79663000e-01, 9.67645000e-01, 9.51822000e-01, 9.07884000e-01, 8.79657000e-01,
            8.47375000e-01, 7.71597000e-01, 7.28786000e-01, 6.83269000e-01, 5.86168000e-01, 5.35710000e-01, 4.84772000e-01, 3.83892000e-01,
            3.35155000e-01, 2.88323000e-01, 2.02476000e-01, 1.64384000e-01, 1.30023000e-01, 7.35340000e-02, 5.16900000e-02, 3.41210000e-02,
            1.11430000e-02, 5.08100000e-03, 1.81500000e-03, 7.60000000e-05, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            ])

        # full 60 layers of EI
        self.AT_coeffs['ml60/tropo60'] = np.array([
            0.00000000e+00, 0.00000000e+00, 7.36774300e+00, 6.58892440e+01, 2.10393890e+02, 4.67333588e+02, 8.55361755e+02, 1.38591260e+03,
            2.06377979e+03, 2.88769653e+03, 3.85091333e+03, 4.94177832e+03, 6.14431494e+03, 7.43880322e+03, 8.80235644e+03, 1.02095010e+04,
            1.16327588e+04, 1.30432188e+04, 1.44111240e+04, 1.57064473e+04, 1.68994688e+04, 1.79613574e+04, 1.88647500e+04, 1.95843301e+04,
            2.00974023e+04, 2.03844805e+04, 2.04298633e+04, 2.02222051e+04, 1.97551094e+04, 1.90276953e+04, 1.80451836e+04, 1.68194746e+04,
            1.53798057e+04, 1.37753252e+04, 1.20774463e+04, 1.03761270e+04, 8.76505371e+03, 7.30663135e+03, 6.01801953e+03, 4.90670850e+03,
            3.96029150e+03, 3.19642163e+03, 2.57988867e+03, 2.08227393e+03, 1.68064026e+03, 1.35647461e+03, 1.09483472e+03, 8.83660522e+02,
            7.13218079e+02, 5.75651001e+02, 4.64618134e+02, 3.73971924e+02, 2.98495789e+02, 2.34779053e+02, 1.80584351e+02, 1.34483307e+02,
            9.56369630e+01, 6.36478040e+01, 3.84253430e+01, 2.00000000e+01, 0.00000000e+00,
            ])
        self.BT_coeffs['ml60/tropo60'] = np.array([
            1.00000000e+00, 9.97630120e-01, 9.94019450e-01, 9.88270100e-01, 9.79662720e-01, 9.67645230e-01, 9.51821510e-01, 9.31940320e-01,
            9.07883880e-01, 8.79656910e-01, 8.47374920e-01, 8.11253430e-01, 7.71596610e-01, 7.28785810e-01, 6.83268610e-01, 6.35547460e-01,
            5.86168410e-01, 5.35709920e-01, 4.84771580e-01, 4.33962940e-01, 3.83892150e-01, 3.35154890e-01, 2.88322960e-01, 2.43933140e-01,
            2.02475900e-01, 1.64384320e-01, 1.30022510e-01, 9.96746900e-02, 7.35338300e-02, 5.16904100e-02, 3.41211600e-02, 2.06778800e-02,
            1.11429100e-02, 5.08112000e-03, 1.81516000e-03, 4.61390000e-04, 7.58200000e-05, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            ])

        self.AT_coeffs['ml60/ml60']    = self.AT_coeffs['ml60/tropo60']
        self.BT_coeffs['ml60/ml60']    = self.BT_coeffs['ml60/tropo60']

        # 25 layer OD TM5
        self.AT_coeffs['ml91/tropo25'] = np.array([
            0.00000000e+00, 6.57562800e+00, 1.62043427e+02, 8.95193542e+02, 2.35620264e+03, 3.74346436e+03, 6.35392090e+03, 8.35625293e+03,
            1.15431670e+04, 1.46656455e+04, 1.65445859e+04, 1.87988223e+04, 2.01070312e+04, 2.04341582e+04, 1.95875137e+04, 1.81910293e+04,
            1.56380537e+04, 1.19826621e+04, 8.56462402e+03, 6.19983936e+03, 3.76719605e+03, 1.71370960e+03, 7.01813354e+02, 2.71356506e+02,
            1.08715561e+02, 0.00000000e+00,
            ])
        self.BT_coeffs['ml91/tropo25'] = np.array([
            1.00000000e+00, 9.94204000e-01, 9.82238000e-01, 9.50274000e-01, 8.97767000e-01, 8.50950000e-01, 7.64679000e-01, 6.98224000e-01,
            5.89317000e-01, 4.75016000e-01, 3.99205000e-01, 2.91993000e-01, 2.01520000e-01, 1.31935000e-01, 6.73160000e-02, 3.62270000e-02,
            1.25080000e-02, 1.70100000e-03, 5.50000000e-05, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00,
            ])

        # 34 layer OD TM5
        self.AT_coeffs['ml91/tropo34'] = np.array([
            0.00000000e+00, 6.57562800e+00, 3.36772369e+02, 1.29765613e+03, 3.01014697e+03, 5.42280273e+03, 8.35625293e+03, 1.15431670e+04,
            1.46656455e+04, 1.73855957e+04, 1.93487754e+04, 2.03190117e+04, 2.03489160e+04, 1.99197969e+04, 1.91845449e+04, 1.81910293e+04,
            1.69906230e+04, 1.56380537e+04, 1.41920098e+04, 1.27138975e+04, 1.12624844e+04, 9.87356055e+03, 8.56462402e+03, 7.34146973e+03,
            6.19983936e+03, 4.66377637e+03, 3.35842578e+03, 2.29215552e+03, 1.46316394e+03, 8.57945801e+02, 4.50685791e+02, 2.04637451e+02,
            7.61676560e+01, 2.14136120e+01, 0.00000000e+00,
            ])
        self.BT_coeffs['ml91/tropo34'] = np.array([
            1.00000000e+00, 9.94204000e-01, 9.73466000e-01, 9.35157000e-01, 8.75518000e-01, 7.95385000e-01, 6.98224000e-01, 5.89317000e-01,
            4.75016000e-01, 3.62203000e-01, 2.59554000e-01, 1.76091000e-01, 1.12979000e-01, 8.07770000e-02, 5.54740000e-02, 3.62270000e-02,
            2.21890000e-02, 1.25080000e-02, 6.32200000e-03, 2.76500000e-03, 1.00000000e-03, 2.79000000e-04, 5.50000000e-05, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            ])

        # full 91 layers of OD
        self.AT_coeffs['ml91/ml91'] = np.array([
            0.00000000e+00, 3.16000000e-03, 6.57562800e+00, 5.42083360e+01, 1.62043427e+02, 3.36772369e+02, 5.76314148e+02, 8.95193542e+02,
            1.29765613e+03, 1.78485461e+03, 2.35620264e+03, 3.01014697e+03, 3.74346436e+03, 4.55021582e+03, 5.42280273e+03, 6.35392090e+03,
            7.33516455e+03, 8.35625293e+03, 9.40522266e+03, 1.04713105e+04, 1.15431670e+04, 1.26083838e+04, 1.36532197e+04, 1.46656455e+04,
            1.56335664e+04, 1.65445859e+04, 1.73855957e+04, 1.81412969e+04, 1.87988223e+04, 1.93487754e+04, 1.97853574e+04, 2.01070312e+04,
            2.03190117e+04, 2.04262188e+04, 2.04341582e+04, 2.03489160e+04, 2.01753945e+04, 1.99197969e+04, 1.95875137e+04, 1.91845449e+04,
            1.87169688e+04, 1.81910293e+04, 1.76132812e+04, 1.69906230e+04, 1.63295605e+04, 1.56380537e+04, 1.49226855e+04, 1.41920098e+04,
            1.34532256e+04, 1.27138975e+04, 1.19826621e+04, 1.12624844e+04, 1.05588818e+04, 9.87356055e+03, 9.20830566e+03, 8.56462402e+03,
            7.94292627e+03, 7.34146973e+03, 6.75972705e+03, 6.19983936e+03, 5.66315625e+03, 5.15085986e+03, 4.66377637e+03, 4.20241650e+03,
            3.76719605e+03, 3.35842578e+03, 2.97630225e+03, 2.62089844e+03, 2.29215552e+03, 1.98987439e+03, 1.71370960e+03, 1.46316394e+03,
            1.23758545e+03, 1.03616650e+03, 8.57945801e+02, 7.01813354e+02, 5.66519226e+02, 4.50685791e+02, 3.52824493e+02, 2.71356506e+02,
            2.04637451e+02, 1.50986023e+02, 1.08715561e+02, 7.61676560e+01, 5.17466010e+01, 3.39528580e+01, 2.14136120e+01, 1.29083190e+01,
            7.38718600e+00, 3.98083200e+00, 2.00004000e+00, 0.00000000e+00,
            ])
        self.BT_coeffs['ml91/ml91']    = np.array([
            1.00000000e+00, 9.97630000e-01, 9.94204000e-01, 9.89153000e-01, 9.82238000e-01, 9.73466000e-01, 9.63007000e-01, 9.50274000e-01,
            9.35157000e-01, 9.17651000e-01, 8.97767000e-01, 8.75518000e-01, 8.50950000e-01, 8.24185000e-01, 7.95385000e-01, 7.64679000e-01,
            7.32224000e-01, 6.98224000e-01, 6.62934000e-01, 6.26559000e-01, 5.89317000e-01, 5.51458000e-01, 5.13280000e-01, 4.75016000e-01,
            4.36906000e-01, 3.99205000e-01, 3.62203000e-01, 3.26329000e-01, 2.91993000e-01, 2.59554000e-01, 2.29315000e-01, 2.01520000e-01,
            1.76091000e-01, 1.52934000e-01, 1.31935000e-01, 1.12979000e-01, 9.59640000e-02, 8.07770000e-02, 6.73160000e-02, 5.54740000e-02,
            4.51460000e-02, 3.62270000e-02, 2.86100000e-02, 2.21890000e-02, 1.68600000e-02, 1.25080000e-02, 9.03500000e-03, 6.32200000e-03,
            4.26700000e-03, 2.76500000e-03, 1.70100000e-03, 1.00000000e-03, 5.48000000e-04, 2.79000000e-04, 1.31000000e-04, 5.50000000e-05,
            1.40000000e-05, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            ])

        # Dave Baker's PCTM has 40 layers
        self.AT_coeffs['ml60/tropo40'] = 100.0 * np.array([ # David Baker gave me the values in hPa, so convert to Pa here
            0.00000000e+00, 4.80483000e-02, 6.59375000e+00, 1.31348000e+01, 1.96131000e+01, 2.60920000e+01, 3.25708000e+01, 3.89820000e+01,
            4.53390000e+01, 5.16961000e+01, 5.80532000e+01, 6.43626000e+01, 7.06220000e+01, 7.88342000e+01, 8.90999000e+01, 9.93652000e+01,
            1.09182000e+02, 1.18959000e+02, 1.28696000e+02, 1.42910000e+02, 1.56260000e+02, 1.69609000e+02, 1.81619000e+02, 1.93097000e+02,
            2.03259000e+02, 2.12150000e+02, 2.18776000e+02, 2.23898000e+02, 2.24363000e+02, 2.16865000e+02, 2.01192000e+02, 1.76930000e+02,
            1.50393000e+02, 1.27837000e+02, 1.08663000e+02, 7.85123000e+01, 5.63879000e+01, 3.38100000e+01, 1.64571000e+01, 6.21680000e+00,
            1.00000000e-02,
            ])
        self.BT_coeffs['ml60/tropo40'] = np.array([
            1.00000000e+00, 9.84952000e-01, 9.63406000e-01, 9.41865000e-01, 9.20387000e-01, 8.98908000e-01, 8.77429000e-01, 8.56018000e-01,
            8.34661000e-01, 8.13304000e-01, 7.91947000e-01, 7.70638000e-01, 7.49378000e-01, 7.21166000e-01, 6.85900000e-01, 6.50635000e-01,
            6.15818000e-01, 5.81042000e-01, 5.46304000e-01, 4.94590000e-01, 4.43740000e-01, 3.92891000e-01, 3.43381000e-01, 2.94403000e-01,
            2.46741000e-01, 2.00350000e-01, 1.56224000e-01, 1.13602000e-01, 6.37201000e-02, 2.80100000e-02, 6.96003000e-03, 8.17541000e-09,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00,
            ])

        # Frederic Chevallier's LMDZ has 39 layers
        self.AT_coeffs['ml60/tropo39'] = np.array([
            0.00000000e+00, 2.81706853e+02, 6.36375367e+02, 1.13641559e+03, 1.84944737e+03, 2.83792804e+03, 4.15750870e+03, 5.85226418e+03,
            7.94482760e+03, 1.04197321e+04, 1.31995402e+04, 1.61168386e+04, 1.88925506e+04, 2.11427862e+04, 2.24468782e+04, 2.24977595e+04,
            2.12894514e+04, 1.91864449e+04, 1.67260167e+04, 1.42966075e+04, 1.20455252e+04, 1.00080700e+04, 8.19530688e+03, 6.60957735e+03,
            5.24606242e+03, 4.09397070e+03, 3.13787111e+03, 2.35906748e+03, 1.73692080e+03, 1.25004413e+03, 8.77317766e+02, 5.98695185e+02,
            3.95791432e+02, 2.52262963e+02, 1.54001062e+02, 8.91691758e+01, 4.81183368e+01, 2.32150838e+01, 8.61367138e+00, 0.00000000e+00,
            ])
        self.BT_coeffs['ml60/tropo39'] = np.array([
            1.00000000e+00, 9.88762999e-01, 9.74701633e-01, 9.55030181e-01, 9.27265687e-01, 8.89271183e-01, 8.39314287e-01, 7.76176963e-01,
            6.99355001e-01, 6.09380930e-01, 5.08279180e-01, 4.00093029e-01, 2.91276045e-01, 1.90505974e-01, 1.07270902e-01, 4.88076380e-02,
            1.63000325e-02, 3.44452583e-03, 3.64568302e-04, 1.32673501e-05, 8.94025964e-08, 3.93038386e-11, 1.85617184e-16, 3.81418692e-25,
            9.62385916e-40, 4.52066022e-65, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            ])

        # Prabir Patra's ACTM has 32 or 67 layers
        self.AT_coeffs['ml60/tropo32'] = np.zeros(33, np.float64)
        self.BT_coeffs['ml60/tropo32'] = np.array([
            1.00000000e+00, 9.90000000e-01, 9.70000000e-01, 9.30000000e-01, 8.70000000e-01, 7.90000000e-01, 7.00000000e-01, 6.15275000e-01,
            5.36552000e-01, 4.66975000e-01, 4.06420000e-01, 3.53718000e-01, 3.07849000e-01, 2.67929000e-01, 2.33184000e-01, 2.02946000e-01,
            1.76629000e-01, 1.53725000e-01, 1.33791000e-01, 1.16441000e-01, 1.01342000e-01, 8.82002000e-02, 7.67628000e-02, 6.68086000e-02,
            5.81451000e-02, 5.04747000e-02, 4.34621000e-02, 3.69174000e-02, 3.03840000e-02, 2.29266000e-02, 1.45262000e-02, 7.00000000e-03,
            0.00000000e+00,
            ])
        self.AT_coeffs['ml60/tropo67'] = np.zeros(68, np.float64)
        self.BT_coeffs['ml60/tropo67'] = np.array([
            1.00000000e+00, 9.90000000e-01, 9.70000000e-01, 9.30000000e-01, 8.70000000e-01, 7.90000000e-01, 7.00000000e-01, 6.16000000e-01,
            5.41000000e-01, 4.81000000e-01, 4.32000000e-01, 3.92000000e-01, 3.58000000e-01, 3.29000000e-01, 3.03000000e-01, 2.80000000e-01,
            2.59000000e-01, 2.40000000e-01, 2.22000000e-01, 2.05000000e-01, 1.89000000e-01, 1.75000000e-01, 1.62000000e-01, 1.50000000e-01,
            1.38000000e-01, 1.28000000e-01, 1.18000000e-01, 1.09000000e-01, 1.01000000e-01, 9.33000000e-02, 8.63000000e-02, 7.98000000e-02,
            7.37000000e-02, 6.82000000e-02, 6.30000000e-02, 5.83000000e-02, 5.39000000e-02, 4.98000000e-02, 4.60000000e-02, 4.25000000e-02,
            3.93000000e-02, 3.64000000e-02, 3.36000000e-02, 3.11000000e-02, 2.87000000e-02, 2.66000000e-02, 2.45000000e-02, 2.25000000e-02,
            2.05000000e-02, 1.86000000e-02, 1.67000000e-02, 1.49000000e-02, 1.31000000e-02, 1.13000000e-02, 9.56000000e-03, 7.72000000e-03,
            5.97000000e-03, 4.36000000e-03, 3.01000000e-03, 1.96000000e-03, 1.21000000e-03, 7.23000000e-04, 4.20000000e-04, 2.36000000e-04,
            1.28000000e-04, 6.54000000e-05, 3.09000000e-05, 0.00000000e+00,
            ])

        # Junjie Liu's GEOS Chem has 47 layers
        self.AT_coeffs['ml60/tropo47'] = np.array([
            0.00000000e+00, 4.80482600e+00, 6.59375200e+02, 1.31348000e+03, 1.96131100e+03, 2.60920100e+03, 3.25708100e+03, 3.89820100e+03,
            4.53390100e+03, 5.16961100e+03, 5.80532100e+03, 6.43626400e+03, 7.06219800e+03, 7.88342200e+03, 8.90999200e+03, 9.93652100e+03,
            1.09181700e+04, 1.18958600e+04, 1.28695900e+04, 1.42910000e+04, 1.56260000e+04, 1.69609000e+04, 1.81619000e+04, 1.93097000e+04,
            2.03259000e+04, 2.12150000e+04, 2.18776000e+04, 2.23898000e+04, 2.24363000e+04, 2.16865000e+04, 2.01192000e+04, 1.76930000e+04,
            1.50393000e+04, 1.27837000e+04, 1.08663000e+04, 9.23657200e+03, 7.85123100e+03, 5.63879100e+03, 4.01754100e+03, 2.83678100e+03,
            1.97916000e+03, 9.29294200e+02, 4.07657100e+02, 1.65079000e+02, 6.16779100e+01, 2.11349000e+01, 6.60000100e+00, 1.00000000e+00,
            ])
        self.BT_coeffs['ml60/tropo47'] = np.array([
            1.00000000e+00, 9.84952000e-01, 9.63406000e-01, 9.41865000e-01, 9.20387000e-01, 8.98908000e-01, 8.77429000e-01, 8.56018000e-01,
            8.34660900e-01, 8.13303900e-01, 7.91946900e-01, 7.70637500e-01, 7.49378200e-01, 7.21166000e-01, 6.85899900e-01, 6.50634900e-01,
            6.15818400e-01, 5.81041500e-01, 5.46304200e-01, 4.94590200e-01, 4.43740200e-01, 3.92891100e-01, 3.43381100e-01, 2.94403100e-01,
            2.46741100e-01, 2.00350100e-01, 1.56224100e-01, 1.13602100e-01, 6.37200600e-02, 2.80100400e-02, 6.96002500e-03, 8.17541300e-09,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
            ])

        rcf = rc.RcFile(os.environ['pyshell.rc'])
        level_key = '/'.join([rcf.get('ECLEVS'), rcf.get('LEVS')])
        self.AT = self.AT_coeffs[level_key]
        self.BT = self.BT_coeffs[level_key]

class Meteo(object):

    def __init__(self, tm5Obj):
        super(Meteo, self).__init__()
        self.startDate = tm5Obj.StartTime.date()
        self.endDate = tm5Obj.EndTime.date()
        self.rcf = rc.RcFile(os.environ['pyshell.rc'])
        self.MissingFiles = []
        self.permanent_scratch = self.rcf.get('my.meteo.source.dir')

    def getTarFiles(self):
        meteo_archive_dir = self.rcf.get('my.meteo.archive')
        prelim_file_list = dirWalk(['*.tar'], meteo_archive_dir)
        prelim_file_list = [x for x in prelim_file_list if len(os.path.basename(x).split('_')) > 1] # filter out oro.tar and lsm.tar
        # filter by month
        # first, construct all the months as strings
        self.month_string_list = []
        curDate = self.startDate.replace(day=1)
        while curDate <= self.endDate.replace(day=1):
            self.month_string_list.append(curDate.strftime("%Y%m"))
            curDate = curDate + relativedelta(months=1)
        final_file_list = []
        for filename in prelim_file_list:
            if os.path.basename(filename).split('_')[1][:6] in self.month_string_list:
                final_file_list.append(filename)
        return final_file_list

    def decompressTarFile(self, tar_file):
        arc_file = TarFile(tar_file, 'r')
        members = arc_file.getnames()
        if self.overwrite:
            arc_file.extractall(path=self.permanent_scratch)
            print("Success: all files in %s extracted to %s"%(tar_file, self.permanent_scratch))
        else:
            for member in members:
                if (not os.path.exists(os.path.join(self.permanent_scratch, member))):
                    try:
                        arc_file.extract(member, path=self.permanent_scratch)
                        print("Success: extracted %s"%(os.path.join(self.permanent_scratch, member)))
                    except:
                        print("Failure: error extracting %s"%(os.path.join(self.permanent_scratch, member)))
                else:
                    print("Warning: %s exists and I wasn't asked to overwrite"%(os.path.join(self.permanent_scratch, member)))
        arc_file.close()

    def necessaryFiles(self):
        # Get a list of glb100x100 files that are needed for this run
        basename_patterns = []
        resol_names = self.rcf.get('my.meteo.field.keys').split()
        for resol_name in resol_names:
            field_names = self.rcf.get('my.meteo.'+resol_name+'.names').split()
            temp_resol = self.rcf.get('my.meteo.'+resol_name+'.resol')
            for field_name in field_names:
                basename_patterns.append('ec-ei-' + resol_name + '-glb100x100-' + field_name + '_%Y%m%d_' + temp_resol + '.hdf')
        cur_date = self.startDate - timedelta(days=1)
        end_date = self.endDate + timedelta(days=1)
        ret_list = []
        while cur_date <= end_date:
            for base_patt in basename_patterns:
                ret_list.append(os.path.join(self.permanent_scratch, cur_date.strftime(base_patt)))
            cur_date = cur_date + timedelta(days=1)
        return ret_list

    def checkCoarsenedFiles(self):
        """
        For this run, if we're going to run with coarsened meteo, check that all the coarsened meteo are there.
        If not, print a summary of the meteo files that are missing.
        """
        # What are the 3D fields needed? Don't add 'diffus' just yet.
        # Also remember that 'sp' needs to exist one day before and after.
        check_fields = ['cld', 'convec', 'mfuv', 'mfw', 'q', 'sp', 'sub', 't']
        # File names are , e.g., sp_19981231_00p03.hdf
        region_names = self.rcf.get('regions').split()
        meteo_dir = self.rcf.get('my.meteo.dir') # /scratch2/portfolios/BMC/co2/Sourish.Basu/var4d-mt/tm5_meteo_out/ct_nam
        ecclass_ecl = self.rcf.get('my.ecclass_ecl') # ei
        mlevs = self.rcf.get('my.mlevs') # tropo25
        big_missing_dict = dict.fromkeys(region_names)
        for region in region_names:
            src_dir = os.path.join(meteo_dir, 'ec', ecclass_ecl, 'fc012up2tr3', mlevs, region)
            missing_dict = defaultdict(list)
            cur_date = self.startDate
            while cur_date < self.endDate:
                for field in check_fields:
                    file_name = cur_date.strftime("%Y/%m/") + field + cur_date.strftime("_%Y%m%d_00p03.hdf")
                    file_name = os.path.join(src_dir, file_name)
                    if not os.path.exists(file_name):
                        missing_dict[(cur_date.year, cur_date.month)].append(file_name)
                cur_date += timedelta(days=1)
            # now print out the missing files
            print("For region %s, the following files are missing"%region)
            print("========================================================")
            for year, month in sorted(missing_dict.keys()):
                print("%04i/%02i"%(year,month))
                print("-------")
                for file_name in sorted(missing_dict[(year,month)]):
                    print(file_name)
                print()
            big_missing_dict[region] = missing_dict
        return big_missing_dict

    def checkGlobalFiles(self):
        # Check whether all glb100x100 files are present, and return a list of missing files
        required_files = self.necessaryFiles()
        ret_list = []
        for fname in required_files:
            if not os.path.exists(fname):
                ret_list.append(fname)
        return ret_list

    def __call__(self, overwrite=False):
        self.overwrite = overwrite
        file_list = self.getTarFiles()
        for file_name in file_list:
            self.decompressTarFile(file_name)

class MoveMeteo(object):
    """
    With the move from huygens to cartesius, the permanent scratch with all the meteo files have a new
    folder. This is a good time to reorganize the files a bit, instead of having ~100,000 files in one
    folder. The idea is that, for example, a file called

    /projects/huygens_projects/tm5meteo/mcn1/FILESET/fileset_mt5meteo/ec-ei-fc012up2tr3-ml60-glb100x100-t_20080101_00p03.hdf

    will become

    /project/tm5meteo/tmm/ec/ei/fc012up2tr3/ml60/glb100x100/2008/01/t_20080101_00p03.hdf
    """
    def __init__(self):
        super(MoveMeteo, self).__init__()
        self.rcf = rc.RcFile(os.environ['pyshell.rc'])
        self.source_folder = '/projects/huygens_projects/tm5meteo/mcn1/FILESET/fileset_mt5meteo'
        self.target_folder = self.rcf.get('my.meteo.source.dir') # permanent scratch for 1x1 meteo
        self.meteo_archive = self.rcf.get('my.meteo.archive')
        # construct the dictionary of variables for glb100x100 files
        self.var_dict = dict.fromkeys(self.rcf.get('my.meteo.time.resolution').split(','))
        for tkey in self.var_dict:
            self.var_dict[tkey] = dict.fromkeys(self.rcf.get('my.meteo.grids.'+tkey).split(','))
            for grid in self.var_dict[tkey]:
                self.var_dict[tkey][grid] = self.rcf.get('my.meteo.vars.'+tkey+'.'+grid).split(',')
        self.coarsened_archive = '/archive/sbasu/meteo/tm5_meteo_out'
        self.coarsened_scratch = self.rcf.get('tmm.output.dir')
        self.coarsened_levels = self.rcf.get('LEVS')
        self.scratch_folder = self.rcf.get('my.scratch_dir')
        self.meteo_class = self.rcf.get('my.meteo.class')

    def list_glb100x100_hdf_files(self, start_date, end_date, mode='all'):
        # List all the glb100x100 hdf files that should be present in the permanent scratch, between two dates
        startdate = datetime(*start_date)
        finaldate = datetime(*end_date)
        this_date = startdate
        file_list = []
        missing_dict = defaultdict(list)
        while this_date < finaldate:
            for base_name in self.build_hdf_file_names(this_date):
                fname = os.path.join(self.target_folder, 'ec', self.meteo_class, base_name)
                if mode == 'all':
                    file_list.append(fname)
                elif mode == 'missing':
                    if not os.path.isfile(fname):
                        missing_dict[(this_date.year, this_date.month)].append(fname)
            this_date += timedelta(days=1)
        if mode == 'all':
            return file_list
        elif mode == 'missing':
            return missing_dict

    def list_glb100x100_tar_files(self, start_date, end_date, mode='all', select_vars=None):
        # List all the glb100x100 tar files that should be present in the meteo archive, between two dates
        startdate = datetime(*start_date)
        finaldate = datetime(*end_date)
        date = startdate
        file_list = []
        missing_dict = defaultdict(list)
        while date < finaldate:
            yy=date.year
            mm=date.month
            dd=date.day
            for tres in self.var_dict:
                for grid in self.var_dict[tres]:
                    if select_vars == None:
                        var_list = self.var_dict[tres][grid]
                    else:
                        var_list = set(select_vars).intersection(self.var_dict[tres][grid])
                    for var_name in var_list:
                        filenames = [os.path.join(self.meteo_archive, f) for f in self.build_var_string(yy,mm,dd,var_name,tres,grid)]
                        for fname in filenames:
                            if mode == 'all':
                                file_list.append(fname)
                            elif mode == 'missing':
                                if not os.path.isfile(fname):
                                    missing_dict[(yy,mm)].append(fname)
            date = self.nextmonth(date)
        if mode == 'all':
            return file_list
        elif mode == 'missing':
            return missing_dict

    def nextmonth(self,date):
        # add one month to date, reset day of month to 1
        if date.month == 12:
            newdate=datetime(date.year+1,1,1)
        else:
            newdate=datetime(date.year,date.month+1,1)
        return newdate

    def build_var_string(self,year,month,day,var,tres,grid):
        """
        File names are five types, for either EI or OD meteo:

        OD:
        ec:/nlh/TM/meteo/ec/od_L91/fc012up2tr3/ml91/glb100x100/q_20090805_00p03.tar
        ec:/nlh/TM/meteo/ec/od_L91/fc012up2tr3/ml91/glb100x100/tsp_200908_00p03.tar
        ec:/nlh/TM/meteo/ec/od_L91/fc012up2tr3/sfc/glb100x100/sd_200908_00p03.tar
        ec:/nlh/TM/meteo/ec/od_L91/an0tr6/sfc/glb100x100/veg_200908_00p06.tar
        ec:/nlh/TM/meteo/ec/od_L91/an0tr6/sfc/glb100x100/srols_201004.tar

        EI:
        ec:/nlh/TM/meteo/ec/ei/fc012up2tr3/ml60/glb100x100/cld_20120100_00p03.tar (split each five days --> cld,mfuv,mfw,q,sub,t)
        ec:/nlh/TM/meteo/ec/ei/fc012up2tr3/ml60/glb100x100/sp_201201_00p03.tar (one for each month --> sp,tsp)
        ec:/nlh/TM/meteo/ec/ei/fc012up2tr3/sfc/glb100x100/sf_201201_00p03.tar (--> blh,ci,cp,d2m,ewss,g10m,lsp,nsss,sd,sf,skt,slhf,src,sshf,ssr,ssrd,sst,str,strd,swvl1,t2m,u10m,v10m)
        ec:/nlh/TM/meteo/ec/ei/an0tr6/sfc/glb100x100/sr_201201_00p06.tar (with the '00p06' --> albedo,sr,veg)
        ec:/nlh/TM/meteo/ec/ei/an0tr6/sfc/glb100x100/srols_201201.tar (without any time resolution identifier --> srols)

        We only need to return the part fc012up2tr3/ml91/glb100x100/q_20090805_00p03.tar, for example.
        """
        if tres == '00p03':
            tkey = 'fc012up2tr3'
        elif tres == '00p06':
            tkey = 'an0tr6'

        file_names = []
        # For some variables, the monthly data are split over five days
        if var in ['cld', 'mfuv', 'mfw', 'q', 'sub', 't']:
            for i in range(0,calendar.monthrange(year,month)[1]+1,5):
                # sometimes we want to start in the middle of the month, in which case there is no need to build a list of all files
                if day-i < 5:
                    filename = os.path.join(tkey, grid, 'glb100x100', "%s_%04i%02i%02i_%s.tar"%(var,year,month,i,tres))
                    file_names.append(filename)
        else:
            if var in ['srols']:
                filename = os.path.join(tkey, grid, 'glb100x100', "%s_%04i%02i.tar"%(var,year,month))
                file_names.append(filename)
            else:
                filename = os.path.join(tkey, grid, 'glb100x100', "%s_%04i%02i_%s.tar"%(var,year,month,tres))
                file_names.append(filename)

        return file_names

    def build_hdf_file_names(self, date_obj):
        """
        File names are of the following four types, for both EI and OD meteo:

        OD:
        an0tr6/sfc/glb100x100/2006/11/srols_200611.hdf --> one file per month
        an0tr6/sfc/glb100x100/2006/11/albedo_20061104_00p06.hdf --> one file per day, variables are self.var_dict['00p06']['sfc'] except for srols
        fc012up2tr3/ml91/glb100x100/2006/11/t_20061118_00p03.hdf --> one file per day, variables are self.var_dict['00p03']['ml91']
        fc012up2tr3/sfc/glb100x100/2010/10/v10m_20101003_00p03.hdf --> one file per day, variables are self.var_dict['00p03']['sfc']

        EI:
        an0tr6/sfc/glb100x100/2007/02/srols_200702.hdf --> one file per month
        an0tr6/sfc/glb100x100/2007/02/albedo_20070220_00p06.hdf --> one file per day
        fc012up2tr3/sfc/glb100x100/2001/12/sf_20011203_00p03.hdf --> one file per day
        fc012up2tr3/ml60/glb100x100/2007/08/q_20070802_00p03.hdf
        """

        file_names = []
        for tres in self.var_dict:
            if tres == '00p03':
                tkey = 'fc012up2tr3'
            elif tres == '00p06':
                tkey = 'an0tr6'
            for grid in self.var_dict[tres]:
                for var_name in self.var_dict[tres][grid]:
                    if var_name == 'srols' and date_obj.day != 1:
                        continue
                    if var_name == 'srols':
                        file_name = os.path.join(tkey, grid, 'glb100x100', date_obj.strftime("%Y/%m/srols_%Y%m.hdf"))
                    else:
                        file_name = os.path.join(tkey, grid, 'glb100x100', date_obj.strftime("%Y/%m"), "%s_%s_%s.hdf"%(var_name, date_obj.strftime("%Y%m%d"), tres))
                    file_names.append(file_name)

        return file_names

    def translateFileToPath(self, file_base_name):
        """
        Given the file name ec-ei-fc012up2tr3-ml60-glb100x100-t_20080101_00p03.hdf (only the base name),
        return the full path ec/ei/fc012up2tr3/ml60/glb100x100/2008/01/t_20080101_00p03.hdf. For files
        with names like ec-ei-an0tr6-sfc-glb100x100-oro.hdf, put them in ec/ei/an0tr6/sfc/glb100x100/oro.hdf.
        """
        file_parts = file_base_name.split('-')
        file_particles = file_parts[-1].split('_')
        if len(file_particles) > 1:
            # most files, such as t_20080101_00p03.hdf
            datetime_string = file_particles[1]
            file_parts.insert(-1, datetime_string[:4])
            file_parts.insert(-1, datetime_string[4:6])
        new_file_name = os.path.sep.join(file_parts)
        return new_file_name

    def translateCoarsenedFileToPath(self, file_base_name):
        """
        Given a file name like ec-ei-fc012up2tr3-tropo25-sea300x200-t_20110923_00p03.hdf, construct
        the name ec/ei/fc012up2tr3/tropo25/sea300x200/2011/09/t_20110923_00p03.hdf
        """
        file_parts = file_base_name.split('-')
        # file_parts is now ['ec', 'ei', 'fc012up2tr3', 'tropo25', 'sea300x200', 't_20110923_00p03.hdf']
        file_particles = file_parts[-1].split('_')
        # file_particles is now ['t', '20110923', '00p03.hdf']
        datetime_string = file_particles[1]
        file_parts.insert(-1, datetime_string[:4])
        # file_parts is now ['ec', 'ei', 'fc012up2tr3', 'tropo25', 'sea300x200', '2011', 't_20110923_00p03.hdf']
        file_parts.insert(-1, datetime_string[4:6])
        # file_parts is now ['ec', 'ei', 'fc012up2tr3', 'tropo25', 'sea300x200', '2011', '09', 't_20110923_00p03.hdf']
        new_file_name = os.path.sep.join(file_parts)
        # new_file_name is now ec/ei/fc012up2tr3/tropo25/sea300x200/2011/09/t_20110923_00p03.hdf
        return new_file_name

    def getTMPPfiles(self, pattern='*-glb100x100-*.hdf'):
        all_files = glob.glob(os.path.join(self.source_folder, pattern))
        return all_files

    def getCoarsenedFiles(self):
        source_folder = os.path.join(self.coarsened_archive, self.rcf.get('my.zoom'), self.rcf.get('ECLEVS'), self.rcf.get('LEVS'))
        all_files = glob.glob(os.path.join(source_folder, '*.hdf'))
        return all_files

    def copyFiles(self):
        print('Getting list of source files')
        all_source_files = self.getTMPPfiles()
        print('Finished getting list of source files')
        for i, source_file in enumerate(tqdm(all_source_files, desc='Copying meteo', ncols=tqdm_cols)):
            dirname, basename = os.path.split(source_file)
            new_file_name = self.translateFileToPath(basename)
            target_file = os.path.join(self.target_folder, new_file_name)
            dirname = os.path.dirname(target_file)
            if not os.path.isdir(dirname):
                os.makedirs(dirname)
            if not os.path.exists(target_file):
                shutil.copy(source_file, target_file)
            else:
                # Check if the source has a different size compared to the destination
                source_size = os.path.getsize(source_file)
                target_size = os.path.getsize(target_file)
                if source_size != target_size:
                    shutil.copy(source_file, target_file)

    def untar_files(self, start_date, end_date, select_vars=None):
        """
        Untar files from /archive/sbasu into /projects/tm5meteo/tmm/hdf
        Sample files and the locations after untarring:

        /archive/sbasu/meteo/ec/od_L91/an0tr6/sfc/glb100x100/albedo_201010_00p06.tar    -->  /projects/tm5meteo/tmm/hdf/ec/od_L91/an0tr6/sfc/glb100x100/2010/10/albedo_201010??_00p06.hdf
        /archive/sbasu/meteo/ec/od_L91/fc012up2tr3/ml91/glb100x100/q_20101000_00p03.tar -->  /projects/tm5meteo/tmm/hdf/ec/od_L91/fc012up2tr3/ml91/glb100x100/2010/10/q_201010??_00p03.hdf
        /archive/sbasu/meteo/ec/od_L91/fc012up2tr3/sfc/glb100x100/t2m_201010_00p03.tar  -->  /projects/tm5meteo/tmm/hdf/ec/od_L91/fc012up2tr3/sfc/glb100x100/2010/10/t2m_201010??_00p03.hdf

        Within each tar file, the HDF file names are, for example, ec-od_L91-fc012up2tr3-ml91-glb100x100-q_20101001_00p03.hdf
        So we need to untar each file into a temporary folder, convert the base name (ec-od_L91-fc012up2tr3-ml91-glb100x100-q_20101001_00p03.hdf)
        to a full path name (ec/od_L91/fc012up2tr3/ml91/glb100x100/2010/10/q_20101001_00p03.hdf) and join that to self.target_folder (/projects/tm5meteo/tmm/hdf)
        to make up the destination file name. Then move the untarred files to their destinations. Finally, delete the temporary folder.
        """
        tar_files = self.list_glb100x100_tar_files(start_date, end_date, select_vars=select_vars)
        # first, check if all the files exist
        file_exist = True
        for file_name in tar_files:
            fe = os.path.isfile(file_name)
            file_exist = file_exist and fe
            if not fe:
                sys.stderr.write("File does not exist: %s\n"%file_name)
        if not file_exist:
            sys.stderr.write("Not all tar files exist, quitting\n")
            return
        # create a temporary folder
        temp_folder = tempfile.mkdtemp(prefix='tmp_meteo_dir_', dir=self.scratch_folder)
        for i,tar_file in enumerate(tqdm(tar_files, desc='Extracting meteo', ncols=tqdm_cols)):
            arc_file = TarFile(tar_file, 'r')
            members = arc_file.getnames()
            # extract all the files
            arc_file.extractall(path=temp_folder)
            # now move the extracted files
            for base_name in members:
                source_file = os.path.join(temp_folder, base_name)
                target_file = os.path.join(self.target_folder, self.translateFileToPath(base_name))
                dirname = os.path.dirname(target_file)
                if not os.path.isdir(dirname):
                    os.makedirs(dirname)
                shutil.copy(source_file, target_file)
                os.remove(source_file)

        try:
            os.rmdir(temp_folder)
        except:
            sys.stderr.write("Error removing %s, please delete manually\n"%temp_folder)

    def copyCoarsenedFiles(self):
        # like self.copyFiles, except that coarsened files are copied, not the original 1x1 files
        print('Getting list of source files')
        all_source_files = self.getCoarsenedFiles()
        print('Finished getting list of source files')
        for i, source_file in enumerate(tqdm(all_source_files, desc='Copying meteo', ncols=tqdm_cols)):
            # a source file will be called, for example, /archive/sbasu/meteo/tm5_meteo_out/se_asia/ml60/tropo25/ec-ei-fc012up2tr3-tropo25-sea300x200-t_20110923_00p03.hdf
            # it will have to be moved to /scratch/shared/sbasu/var4d/tm5_meteo_out/se_asia/ec/ei/fc012up2tr3/tropo25/sea300x200/2011/09/t_20110923_00p03.hdf
            # of which, self.coarsened_scratch contains /scratch/shared/sbasu/var4d/tm5_meteo_out/se_asia, and we need to make the
            # ec/ei/fc012up2tr3/tropo25/sea300x200/2011/09/t_20110923_00p03.hdf bit.
            dirname, basename = os.path.split(source_file)
            new_file_name = self.translateCoarsenedFileToPath(basename)
            target_file = os.path.join(self.coarsened_scratch, new_file_name)
            dirname = os.path.dirname(target_file)
            if not os.path.isdir(dirname):
                os.makedirs(dirname)
            if not os.path.exists(target_file):
                shutil.copy(source_file, target_file)
            else:
                # Check if the source has a different size compared to the destination
                source_size = os.path.getsize(source_file)
                target_size = os.path.getsize(target_file)
                if source_size != target_size:
                    shutil.copy(source_file, target_file)

def hashfile(file_name, hasher, blocksize=134217728):
    """
    This is for taking the checksum of a file, usually used to check if two files are identical or not. The 'hasher'
    should be something like hashlib.md5() or hashlib.sha1().
    """
    afile = file(file_name, 'r')
    buf = afile.read(blocksize)
    while len(buf) > 0:
        hasher.update(buf)
        buf = afile.read(blocksize)
    afile.close()
    return hasher.digest()
