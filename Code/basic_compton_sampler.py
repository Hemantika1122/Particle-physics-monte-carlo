#!/usr/bin/env python
# coding: utf-8

# In[1]:


import math
#from Modules import *
import numpy as np

# Arbitrary scaling factor
metre    = 1.0
kilogram = 1.0
second   = 1.0
ampere   = 1.0
kelvin   = 1.0
mole     = 1.0
candela  = 1.0

# Useful units:
radian    = 1.0 # Do not set to a value different than 1
rad       = radian
steradian = 1.0 # Do not set to a value different than 1
sr        = steradian

# Prefixes:
deci  = 1e-1
centi = 1e-2
milli = 1e-3
micro = 1e-6
nano  = 1e-9
pico  = 1e-12
femto = 1e-15
deca  = 1e1
hecto = 1e2
kilo  = 1e3
mega  = 1e6
giga  = 1e9
tera  = 1e12

# Base units' symbols:
m   = metre
kg  = kilogram
s   = second
A   = ampere
K   = kelvin
mol = mole
cd  = candela

# Derived units:

# Angular unit:
degree     = math.pi / 180.0

# Length units:
decametre  = deca  * metre
hectometre = hecto * metre
kilometre  = kilo  * metre
decimetre  = deci  * metre
centimetre = centi * metre
millimetre = milli * metre
micrometre = micro * metre
nanometre  = nano  * metre
femtometre = femto * metre
picometre  = pico  * metre
dm = decimetre
cm = centimetre
mm = millimetre
um = micrometre
nm = nanometre
pm = picometre
fm = femtometre
fermi = fm
km = kilo * m
meter = metre # For US !
inch = 2.54 * cm
foot = 30.48 * cm
au = 149597870700.0 * m

# Area units:
m2 = metre**2
mm2 = mm**2
cm2 = cm**2
km2 = km**2
barn = 1e-28 * m2
millibarn = milli * barn

# Volume units:
m3 = m**3
mm3 = mm**3
cm3 = cm**3
km3 = km2**3

# Time units:
millisecond = milli * second
microsecond = micro * second
nanosecond  = nano * second
picosecond  = pico * second
femtosecond = femto * second
ms = millisecond
us = microsecond
ns = nanosecond
ps = picosecond
fs = femtosecond
minute = 60 * second
hour = 60 * minute
day = 24 * hour
year = 365.25 * day

# Mass units:
kg = kilogram
ton = kilo * kg
gram = milli * kg
g = gram
milligram = milli * gram
mg = milligram
microgram = micro * gram
ug = microgram

# Electric current units:
milliampere = milli * ampere

# Temperature units:
millikelvin = milli * kelvin

# Energy units:
joule = kilogram * metre**2 / (second**2)
J = joule
erg = 1e-7 * joule

# Force units:
newton = kilogram * metre / (second**2)
N = newton

# Pressure units:
pascal = newton / m2
Pa = pascal

# Electric charge units:
coulomb = ampere * second
C = coulomb

# Power units:
watt = joule / second
W = watt

# Electric potential units:
volt = kg * m2 / (s*s*s) / A
V = volt

# Frequency units:
hertz = 1. / second
Hz = hertz
kilohertz = kilo * hertz
kHz = kilohertz
megahertz = mega * hertz
MHz = megahertz
gigahertz = giga * hertz
GHz = gigahertz

# Many other units:
lumen = cd * sr
lm = lumen

becquerel = 1. / second
Bq = becquerel

gray = joule / kg
Gy = gray

sievert = joule / kg
Sv = sievert

tesla = V * s / m2
T = tesla

ohm = V / A
kiloohm = kilo * ohm
megaohm = mega * ohm

percent = 1e-2

# Physical constants:
c = 299792458 * metre / second
h = 6.62607015e-34 * joule * second
e = 1.602176634e-19 * coulomb
k = 1.380649e-23 * joule / kelvin
N = 6.02214076e23 / mole
Kcd = 683 * lm / W
DnuCs = 9192631770 * Hz


#Units:
eV  = e * volt
meV = milli * eV
keV = kilo * eV
MeV = mega * eV
GeV = giga * eV

me = 0.5109989461 * MeV 
print(me)


# In[32]:


class ComptonScatteringSampler:
    
    def __init__ (self,E0_):
        if type(E0_) != type(1.0):
            raise Exception("The value of energy, must be a float")
        if E0_ < 0:
            raise Exception("The energy must be grater than zero")
        E0_=E0_*keV
        self.__E0=E0_
        return
   

    def __call__(self,prng_):
        theta_ = -math.pi + prng_.random()*2*math.pi 
        
        E_gamma_= self.__E0/(1+((self.__E0/me)*(1-math.cos(theta_))))
        T_e=self.__E0-E_gamma_  #T_e is the kinetic energy of the electron
        import mpmath
        fi_=mpmath.acot((1+(self.__E0/me))*math.tan(theta_/2))
        return theta_, E_gamma_/keV, T_e/keV, fi_
  


# In[33]:


if __name__ =="__main__":
    
    import random
    import matplotlib.pyplot as plt
    
    mySeed="Hemantika"
    myPrng=random.Random(mySeed)
    e0 = 622.
    e_mass = 0.511 * 10**3
    print(e_mass)
    example_1 = ComptonScatteringSampler(e0)
    Compton_edge1 = e0*(1-(1/(1+(2*e0/e_mass))))
    print("This is the compton edge: ", Compton_edge1)
    
    lis = []
    for i in range (100000):
        t=example_1(myPrng)
        lis.append(t[2])
    plt.hist(lis, bins=300, density=True, alpha=1, color='b')
      

    plt.xlim([0, Compton_edge1+10])
    plt.xlabel("Energy gamma (hopefully keV)")
    plt.ylabel("Counts (normalized)")
 
    plt.show()


# In[ ]:




