# This file was automatically created by FeynRules 2.3.36
# Mathematica version: 12.0.0 for Microsoft Windows (64-bit) (April 6, 2019)
# Date: Tue 10 Aug 2021 11:00:24


from __future__ import absolute_import
from .object_library import all_lorentz, Lorentz

from .function_library import complexconjugate, re, im, csc, sec, acsc, asec, cot
try:
   from . import form_factors as ForFac 
except ImportError:
   pass

FRS1 = Lorentz(name = 'FRS1',
               spins = [ 2, 4, 1 ],
               structure = 'P(2,3)*ProjM(2,1)')


UUS1 = Lorentz(name = 'UUS1',
               spins = [ -1, -1, 1 ],
               structure = '1')

UUV1 = Lorentz(name = 'UUV1',
               spins = [ -1, -1, 3 ],
               structure = 'P(3,2) + P(3,3)')

SSS1 = Lorentz(name = 'SSS1',
               spins = [ 1, 1, 1 ],
               structure = '1')

FFS1 = Lorentz(name = 'FFS1',
               spins = [ 2, 2, 1 ],
               structure = 'ProjM(2,1)')

FFS2 = Lorentz(name = 'FFS2',
               spins = [ 2, 2, 1 ],
               structure = 'ProjM(2,1) - ProjP(2,1)')

FFS3 = Lorentz(name = 'FFS3',
               spins = [ 2, 2, 1 ],
               structure = 'ProjP(2,1)')

FFS4 = Lorentz(name = 'FFS4',
               spins = [ 2, 2, 1 ],
               structure = 'ProjM(2,1) + ProjP(2,1)')

FFV1 = Lorentz(name = 'FFV1',
               spins = [ 2, 2, 3 ],
               structure = 'Gamma(3,2,1)')

FFVp1 = Lorentz(name = 'FFVp1',
               spins = [ 2, 2, 3 ],
               structure = 'Gamma(3,2,1)*F1p(-P(-1, 3)**2)')

FFVp2 = Lorentz(name = 'FFVp2',
               spins = [ 2, 2, 3 ],
               structure = 'Sigma(3,-1,2,1)*P(-1,3)*F2p(-P(-2, 3)**2)')

FFVn1 = Lorentz(name = 'FFVn1',
               spins = [ 2, 2, 3 ],
               structure = 'Gamma(3,2,1)*F1n(-P(-1, 3)**2)')

FFVn2 = Lorentz(name = 'FFVn2',
               spins = [ 2, 2, 3 ],
               structure = 'Sigma(3,-1,2,1)*P(-1,3)*F2n(-P(-2, 3)**2)')

FFVA = Lorentz(name = 'FFVA',
               spins = [ 2, 2, 3 ],
               structure = 'Gamma(3,2,-1)*Gamma5(-1,1)*FA(-P(-2, 3)**2)')

FFV2 = Lorentz(name = 'FFV2',
               spins = [ 2, 2, 3 ],
               structure = 'Gamma(3,2,-1)*ProjM(-1,1)')

# Dipole (transition magnetic moment) vertex: 2*sigma^{mu nu} q_nu, chirality-
# projected on the neutrino leg (index 1). Split in two since V_163/V_164 put
# the neutrino at index 1 with opposite chirality under h.c.
FFVDipoleL = Lorentz(name = 'FFVDipoleL',
               spins = [ 2, 2, 3 ],
               structure = '2*Sigma(3,-1,2,-2)*ProjM(-2,1)*P(-1,3)')

FFVDipoleR = Lorentz(name = 'FFVDipoleR',
               spins = [ 2, 2, 3 ],
               structure = '2*Sigma(3,-1,2,-2)*ProjP(-2,1)*P(-1,3)')

FFV3 = Lorentz(name = 'FFV3',
               spins = [ 2, 2, 3 ],
               structure = 'Gamma(3,2,-1)*ProjP(-1,1)')

VSS1 = Lorentz(name = 'VSS1',
               spins = [ 3, 1, 1 ],
               structure = 'P(1,2) - P(1,3)')

VSSCoh = Lorentz(name = 'VSSCoh',
               spins = [ 3, 1, 1 ],
               structure = '(P(1,2) + P(1,3))*ForFac.FCoh(-P(-1, 1)**2)')

VVS1 = Lorentz(name = 'VVS1',
               spins = [ 3, 3, 1 ],
               structure = 'Metric(1,2)')

VVV1 = Lorentz(name = 'VVV1',
               spins = [ 3, 3, 3 ],
               structure = 'P(3,1)*Metric(1,2) - P(3,2)*Metric(1,2) - P(2,1)*Metric(1,3) + P(2,3)*Metric(1,3) + P(1,2)*Metric(2,3) - P(1,3)*Metric(2,3)')

SSSS1 = Lorentz(name = 'SSSS1',
                spins = [ 1, 1, 1, 1 ],
                structure = '1')

VVSS1 = Lorentz(name = 'VVSS1',
                spins = [ 3, 3, 1, 1 ],
                structure = 'Metric(1,2)')

VVVV1 = Lorentz(name = 'VVVV1',
                spins = [ 3, 3, 3, 3 ],
                structure = 'Metric(1,4)*Metric(2,3) - Metric(1,3)*Metric(2,4)')

VVVV2 = Lorentz(name = 'VVVV2',
                spins = [ 3, 3, 3, 3 ],
                structure = 'Metric(1,4)*Metric(2,3) + Metric(1,3)*Metric(2,4) - 2*Metric(1,2)*Metric(3,4)')

VVVV3 = Lorentz(name = 'VVVV3',
                spins = [ 3, 3, 3, 3 ],
                structure = 'Metric(1,4)*Metric(2,3) - Metric(1,2)*Metric(3,4)')

VVVV4 = Lorentz(name = 'VVVV4',
                spins = [ 3, 3, 3, 3 ],
                structure = 'Metric(1,3)*Metric(2,4) - Metric(1,2)*Metric(3,4)')

VVVV5 = Lorentz(name = 'VVVV5',
                spins = [ 3, 3, 3, 3 ],
                structure = 'Metric(1,4)*Metric(2,3) - (Metric(1,3)*Metric(2,4))/2. - (Metric(1,2)*Metric(3,4))/2.')

