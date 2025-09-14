#!/usr/bin/env python
# coding: utf-8

# In[1]:


# Modules
from Modules import *
from matplotlib.ticker import FuncFormatter, MultipleLocator

# Pseudo Random Number Generator
PRNG_numb = 1
PRNG_seed = 20000609
PRNGs = [rd.Generator(rd.MT19937(s)) for s in rd.SeedSequence(PRNG_seed).spawn(PRNG_numb)]


# In[2]:


import math

# THE UNITS CAN BE USED BY USING units.MeV FOR EXAMPLE

print(units.MeV) # EXAMPLE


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
print(me/c**2)


# In[3]:


class Angle(Sampler):
    """A functor for sampling a random angle from 0 to 2pi in radians"""
        
    def __call__(self, prng_):
        return 2*numpy.pi*prng_.random()


# In[4]:


MyStat = stat.Stat()
Angle_gen = samplers.VariateSampling(Angle(),-numpy.pi, False)

angles = []

#for i in range(int(1e7)): # Normal loop
for i in tqdm(range(int(1e7))): # Loop with loadbar
    
    ang = Angle_gen(PRNGs[0])
    angles.append(ang)
    MyStat.accumulate(ang)

angles = pandas.Series(angles)


# In[5]:


f,ax=plt.subplots(1)
ax.hist(angles,bins=314)
ax.xaxis.set_major_formatter(FuncFormatter(
   lambda val,pos: '{:.3g}$\pi$'.format(val/numpy.pi) if val !=0 else '0'
))
ax.xaxis.set_major_locator(MultipleLocator(base=numpy.pi/4))


# In[6]:


class ComptonScatteringSampler(Sampler):
    """A functor for sampling the Compton Scattering that a photon may exxperience as it intereacts with matter"""
    
    def __init__(self, e0_):        
        if e0_ < 0.0:
            raise Exception("Invalid value for 'e0' parameter (cannot be negative)")
        if type(e0_) != type(0.0):
            raise Exception("Invalid type for 'e0' parameter (it needs to be float)")
        e0_=e0_* units.keV
        self.__e0 = e0_
        self.__mec2 = 0.5109989461 * units.MeV 
        self._angle_gen = samplers.VariateSampling(Angle(),-numpy.pi, False)
    
    def get_angle_photon(self, prng_):
        return self._angle_gen(prng_)
    
    def get_energy_photon(self, angle):
        return self.__e0/(1+(self.__e0/self.__mec2)*(1-numpy.cos(angle)))
    
    def get_angle_electron(self, angle, energy):
        return -numpy.arctan(1/((1+(energy/self.__mec2))*(numpy.tan(angle/2))))
    
    def get_energy_electron(self, energy):
        return self.__e0 - energy
    
    def __repr__(self):
        return "Photon:\n  Energy:\t{:.3f}\n  Compton edge:\t{:.3f}".format(self.__e0,self.__e0-self.get_energy_photon(numpy.pi))
    
    def __call__(self, prng_):
        
        Angle_photon = self.get_angle_photon(prng_)
        
        E1 = self.get_energy_photon(Angle_photon)
        
        Angle_electron = self.get_angle_electron(Angle_photon, E1)
        
        E_el = self.get_energy_electron(E1)
        
        return [E1/units.keV, Angle_photon, E_el/units.keV, Angle_electron]


# In[7]:


MyStat1 = stat.Stat()
comp_gen = ComptonScatteringSampler(500.)

comp_df = pandas.DataFrame(columns=["Energy_Photon","Angle_Photon","Energy_Electron","Angle_Electron"])

dfs = []

#for i in range(int(1e7)): # Normal loop
for i in tqdm(range(int(1e5))): # Loop with loadbar
    
    data = comp_gen(PRNGs[0])
    dfs.append(pandas.DataFrame.from_dict(
        {
            "Energy_Photon": [data[0]],
            "Angle_Photon": [data[1]],
            "Energy_Electron": [data[2]],
            "Angle_Electron": [data[3]]
        }
    ))

comp_df = pandas.concat(dfs, ignore_index=True)


# In[8]:


comp_df


# In[9]:


print(comp_gen)


# In[10]:


comp_df.Angle_Photon.hist(bins=314)


# In[11]:


comp_df.Energy_Electron.hist(bins=314)


# In[12]:


comp_df.Energy_Photon.hist(bins=314)


# In[13]:


numpy.tan(2.130065)


# In[14]:


numpy.pi/2


# In[15]:


numpy.arctan(1/((1+(500/510.99895000))*(numpy.tan(3/2))))


# In[16]:


(numpy.tan(-3/2))


# In[17]:


(numpy.tan(3/2))


# In[18]:


if __name__ =="__main__":
    
    import random
    import matplotlib.pyplot as plt
    
    mySeed="Hemantika"
    myPrng=random.Random(mySeed)
    e0 = 622. #keV
    e1 = 900.
    e_mass = 0.511 * 10**3 
    print(e_mass)
    example_1 = ComptonScatteringSampler(e0)
    example_2 = ComptonScatteringSampler(e1)
    Compton_edge1 = e0*(1-(1/(1+(2*e0/e_mass))))
    Compton_edge2 = e1*(1-(1/(1+(2*e1/e_mass))))
    
    print("This is the compton edge_1: ", Compton_edge1)
    print("This is the compton edge_2: ", Compton_edge2)
    
    lis = []
    list_1 = []
    for i in range (100000):
        t=example_1(myPrng)
        t1=example_2(myPrng)
        lis.append(t[0])
        lis.append(t1[0])
        list_1.append(t[2])
        list_1.append(t1[2])
    plt.hist(lis, bins=300, density=True, alpha=1, color='b')
      

    plt.xlim([0, e1+100])
    plt.xlabel("Energy of the incident photon (keV)")
    plt.ylabel("Counts (normalized)")
 
    plt.show()

    
#Gamma plots


# In[19]:


plt.hist(list_1, bins=300, density=True, alpha=1, color='b')
plt.xlim([0, Compton_edge2+100])
plt.xlabel("Energy gamma (keV)")
plt.ylabel("Counts (normalized)")
 
plt.show()

#This is the compton scattering plot.


# In[20]:


#Can maybe compare it with real like cobalt spectra.

MyStat1 = stat.Stat()
comp_gen1 = ComptonScatteringSampler(1173.)
comp_gen2 = ComptonScatteringSampler(1332.)

cobalt_df = pandas.DataFrame(columns=["Energy_Photon","Angle_Photon","Energy_Electron","Angle_Electron"])
cobalt_df1 = pandas.DataFrame(columns=["Energy_Photon","Angle_Photon","Energy_Electron","Angle_Electron"])

dfs1 = []
dfs2 = []
#for i in range(int(1e7)): # Normal loop
for i in tqdm(range(int(1e5))): # Loop with loadbar
    
    data = comp_gen1(PRNGs[0])
    data_ = comp_gen2(PRNGs[0])
    
    dfs1.append(pandas.DataFrame.from_dict(
        {
            "Energy_Photon": [data[0]],
            "Angle_Photon": [data[1]],
            "Energy_Electron": [data[2]],
            "Angle_Electron": [data[3]]
        }
    ))
    
    dfs2.append(pandas.DataFrame.from_dict(
        {
            "Energy_Photon": [data_[0]],
            "Angle_Photon": [data_[1]],
            "Energy_Electron": [data_[2]],
            "Angle_Electron": [data_[3]]
        }
    ))
 

cobalt_df = pandas.concat(dfs1, ignore_index=True)

cobalt_df1 = pandas.concat(dfs2, ignore_index=True)


# In[21]:


cobalt_df


# In[22]:


cobalt_df1


# In[23]:


cobalt_df.Angle_Photon.hist(bins=314)


# In[24]:


cobalt_df1.Angle_Photon.hist(bins=314)


# In[25]:


cobalt_df.Energy_Electron.hist(bins=314)


# In[26]:


cobalt_df.Energy_Electron.hist(bins=314, color = "blue")
cobalt_df1.Energy_Electron.hist(bins=314, color = "blue")


# In[28]:


cobalt_df.Energy_Photon.hist(bins=314, color = "blue")
cobalt_df1.Energy_Photon.hist(bins=314, color = "blue")


# In[ ]:




