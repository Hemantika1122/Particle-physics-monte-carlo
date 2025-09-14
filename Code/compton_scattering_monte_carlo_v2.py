#!/usr/bin/env python
# coding: utf-8

# In[1]:


# Modules
from Modules import *
from matplotlib.ticker import FuncFormatter, MultipleLocator

# Pseudo Random Number Generator
PRNG_numb = 8
PRNG_seed = 20000609
PRNGs = [rd.Generator(rd.MT19937(s)) for s in rd.SeedSequence(PRNG_seed).spawn(PRNG_numb)]


# In[2]:


# Klein Nishina classes

class ICDF_SM:

    def __init__(self, e_ = 1e-7, nmax_=10000):
        self.__e = e_
        self.__nmax = nmax_

    def __call__(self,functor_,rn_):
        n = 0
        x1, x2 = functor_.get_tmin(), functor_.get_tmax()
        rn_ *= functor_(x2) #dealing with unnormalized CDFs
        while abs(functor_(x1)-rn_)>self.__e:
            fx1 = functor_(x1)-rn_
            fx2 = functor_(x2)-rn_
            xtemp = x1
            x1 = x1 - (x1-x2) * fx1/ (fx1 - fx2)
            x2 = xtemp
            if n==self.__nmax:
                raise Exception("Root not found for the number of iterations")
        return x1
    
class KleinNishinaCDF:
    
    def __init__(self, e0_):
        
        self.__E0 = e0_
        self.__mec2 = m_e * units.kg / units.keV * units.c**2
        self.__re2 = (el_rad[0] * units.m)**2/units.millibarn
        self.__x = e0_/self.__mec2
        self.__B = 11*self.__x**4 + 4*self.__x**3 - 12*self.__x**2 - 10*self.__x - 2
    
    def __call__(self,theta_):
        
        CDF = 2*theta_ - 2*self.__B*numpy.arctan(-((1+2*self.__x)**(1/2))*numpy.tan(theta_/2))/((1+2*self.__x)**(5/2))
        CDF += self.__x**3*numpy.sin(theta_)/((1+2*self.__x)*(1+self.__x*(1-numpy.cos(theta_)))**2)
        CDF += self.__x*(3*self.__x**3+11*self.__x**2+8*self.__x+2)*numpy.sin(theta_)/((1+self.__x*(1-numpy.cos(theta_)))*(1+2*self.__x)**2)
        CDF *= self.__re2/(4*self.__x**2)
        return CDF
    
    def get_tmin(self):
        return 0.
    
    def get_tmax(self):
        return numpy.pi
    
    
class KleinNishinaVariate(Sampler):
    
    def __init__(self,e0_):
        if e0_ < 0.0:
            raise Exception("Invalid value for 'e0' parameter (cannot be negative)")
        if type(e0_) != type(0.0):
            raise Exception("Invalid type for 'e0' parameter (it needs to be float)")
        self.__E0 = e0_
        self.__mec2 = m_e * units.kg / units.keV * units.c**2
        self.__x = e0_/self.__mec2
        self.__re2 = (el_rad[0] * units.m)**2/units.millibarn
        
    def __call__(self,prng_):
        r = prng_.random()
        CDF = KleinNishinaCDF(self.__E0)
        FSM_ICDF = ICDF_SM()
        t = FSM_ICDF(CDF,r)
        return t
    
    def get_totalCS(self):
        sigma = ((1+self.__x)/self.__x**3)*(2*self.__x*(1+self.__x)/(1+2*self.__x)-numpy.log(1+2*self.__x))
        sigma += numpy.log(1+2*self.__x)/(2*self.__x) - (1+3*self.__x)/((1+2*self.__x)**2)
        sigma *= 2*numpy.pi*self.__re2
        
        return sigma


# In[3]:


# Compton Scattering wrapper class

class ComptonScatteringSampler(Sampler):
    """A functor for sampling the Compton Scattering that a photon may exxperience as it interacts with matter"""
    
    def __init__(self, e0_):        
        if e0_ < 0.0:
            raise Exception("Invalid value for 'e0' parameter (cannot be negative)")
        if type(e0_) != type(0.0):
            raise Exception("Invalid type for 'e0' parameter (it needs to be float)")
        self.__e0 = e0_ * units.keV 
        self.__mec2 = m_e * units.kg * units.c**2
        self.__angle_gen = 0
        self.__en_el = 0
        self.__en_ph = self.__e0
        self.__angle_el = numpy.pi/2
        
    def set_initial_angle(self, angle_):
        self.__angle_gen = angle_
        self.__en_ph = self.__e0/(1+(self.__e0/self.__mec2)*(1-numpy.cos(self.__angle_gen)))
        self.__en_el = self.__e0 - self.__en_ph
        self.__angle_el = numpy.arctan(1/((1+(self.__en_ph/self.__mec2))*(numpy.tan(self.__angle_gen/2))))
    
    def get_angle_photon(self):
        return self.__angle_gen
    
    def get_energy_photon(self):
        return self.__en_ph
    
    def get_angle_electron(self):
        return self.__angle_el
    
    def get_energy_electron(self):
        return self.__en_el
    
    def get_compton_edge(self):
        return (2*self.__e0**2)/(2*self.__e0+self.__mec2)
    
    def __repr__(self):
        return "Photon Energy:\t{:.3f} keV \n  Compton edge:\t{:.3f} keV".format(self.__e0/ units.keV ,
                                                                                 self.get_compton_edge()/ units.keV )
    


# In[4]:


# Energy resolution class

class Resolution(Sampler):
    """A functor for sampling the response of a detector given the energy resolution functiona and an energy"""
    
    def __init__(self, func_):  
        if not isfunction(func_):
            raise Exception("Invalid type for 'func' parameter (it needs to be a function)")
        if type(func_(1.0)) != type(1.0) and type(func_(1.0)) != type(numpy.float64(1.0)):
            raise Exception("Invalid type for 'func' return (it needs to be a float instead of {})".format(type(func_(1.0))))
        
        self.__func = func_
        
    def __call__(self, prng_, e_):
        
        stdev_ = float(self.__func(e_))**0.5
        
        sampler = samplers.VariateSampling(
            samplers.NormalSampling(stdev_),
            float(e_),
            False
        )

        return sampler(prng_)


# In[5]:


KN1 = KleinNishinaVariate(10.)
KN2 = KleinNishinaVariate(100.)
KN3 = KleinNishinaVariate(1000.)
KN4 = KleinNishinaVariate(10000.)

CS1 = ComptonScatteringSampler(10.)
CS2 = ComptonScatteringSampler(100.)
CS3 = ComptonScatteringSampler(1000.)
CS4 = ComptonScatteringSampler(10000.)


detector = Resolution(lambda e: 5+e*0.05)

nTrials = int(1e5)

AP1 = numpy.empty(nTrials)
AP2 = numpy.empty(nTrials)
AP3 = numpy.empty(nTrials)
AP4 = numpy.empty(nTrials)

AE1 = numpy.empty(nTrials)
AE2 = numpy.empty(nTrials)
AE3 = numpy.empty(nTrials)
AE4 = numpy.empty(nTrials)

EP1 = numpy.empty(nTrials)
EP2 = numpy.empty(nTrials)
EP3 = numpy.empty(nTrials)
EP4 = numpy.empty(nTrials)

EE1 = numpy.empty(nTrials)
EE2 = numpy.empty(nTrials)
EE3 = numpy.empty(nTrials)
EE4 = numpy.empty(nTrials)

RE1 = numpy.empty(nTrials)
RE2 = numpy.empty(nTrials)
RE3 = numpy.empty(nTrials)
RE4 = numpy.empty(nTrials)

Compton_df = pandas.DataFrame(columns=["Energy_Photon","Angle_Photon","Energy_Electron","Angle_Electron"])
dfs = []

for i in tqdm(range(nTrials)):
    
    CS1.set_initial_angle(KN1(PRNGs[0]))
    CS2.set_initial_angle(KN2(PRNGs[1]))
    CS3.set_initial_angle(KN3(PRNGs[2]))
    CS4.set_initial_angle(KN4(PRNGs[3]))
    
    AP1[i] = CS1.get_angle_photon()
    AP2[i] = CS2.get_angle_photon()
    AP3[i] = CS3.get_angle_photon()
    AP4[i] = CS4.get_angle_photon()
    
    AE1[i] = CS1.get_angle_electron()
    AE2[i] = CS2.get_angle_electron()
    AE3[i] = CS3.get_angle_electron()
    AE4[i] = CS4.get_angle_electron()
    
    EP1[i] = CS1.get_energy_photon() / units.keV
    EP2[i] = CS2.get_energy_photon() / units.keV
    EP3[i] = CS3.get_energy_photon() / units.keV
    EP4[i] = CS4.get_energy_photon() / units.keV
    
    EE1[i] = CS1.get_energy_electron() / units.keV
    EE2[i] = CS2.get_energy_electron() / units.keV
    EE3[i] = CS3.get_energy_electron() / units.keV
    EE4[i] = CS4.get_energy_electron() / units.keV
    
    RE1[i] = detector(PRNGs[4],EE1[i])
    RE2[i] = detector(PRNGs[5],EE2[i])
    RE3[i] = detector(PRNGs[6],EE3[i])
    RE4[i] = detector(PRNGs[7],EE4[i])
    
    dfs.append(pandas.DataFrame.from_dict(
        {
            "Energy_Photon": [EP3[i]],
            "Angle_Photon": [AP3[i]],
            "Energy_Electron": [EE3[i]],
            "Angle_Electron": [AE3[i]]
        }))
    

Compton_df = pandas.concat(dfs, ignore_index=True)   


# In[6]:


nbins = 200

fig = plt.figure(constrained_layout=True)
ax1 = fig.add_subplot(221)
ax2 = fig.add_subplot(222)
ax3 = fig.add_subplot(223)
ax4 = fig.add_subplot(224)

n1, _, _ = ax1.hist(AP1*180/numpy.pi,bins=nbins)
n2, _, _ = ax2.hist(AP2*180/numpy.pi,bins=nbins)
n3, _, _ = ax3.hist(AP3*180/numpy.pi,bins=nbins)
n4, _, _ = ax4.hist(AP4*180/numpy.pi,bins=nbins)

ax1.set_title('0.01 MeV')
ax2.set_title('0.1 MeV')
ax3.set_title('1 MeV')
ax4.set_title('10 MeV')

fig.supxlabel(r'$\theta\;/\mathrm{deg}$')
fig.supylabel(r'$\mathrm{d}\sigma/\mathrm{d}\Omega$ (a.u.)')

plt.show()


# In[7]:


re2 = (el_rad[0] * units.m)**2/units.millibarn
mec2 = m_e * units.kg / units.keV * units.c**2
theta = numpy.arange(0, numpy.pi, 0.01)
DPI = 100
def KleinNishinaAnalytic(E):
    x = E/mec2
    Lratio = 1/(1+x*(1-numpy.cos(theta)))
    dCS = (re2/2)*Lratio**2*(1/Lratio+Lratio-numpy.sin(theta)**2)
    plt.plot(theta*180/numpy.pi, dCS, label=str(E/1000) + r' MeV')
    
fig2, ax = plt.subplots(figsize=(9,5))
Energies = 10, 100, 1000, 10000
for E in Energies:
    KleinNishinaAnalytic(E)

ax.set_xlabel(r'$\theta\;/\mathrm{deg}$')
ax.set_ylabel(r'$\mathrm{d}\sigma/\mathrm{d}\Omega\;/\mathrm{mb\,sr^{-1}}$')
plt.legend()
plt.show()


# In[8]:


fig3, ax = plt.subplots(figsize=(9,5))
plt.hist(AP1*180/numpy.pi,bins = nbins, weights = numpy.ones(nTrials)*re2/n1[0],histtype=u'step', label = '0.01MeV')
plt.hist(AP2*180/numpy.pi,bins = nbins, weights = numpy.ones(nTrials)*re2/n2[0],histtype=u'step', label = '0.1MeV')
plt.hist(AP3*180/numpy.pi,bins = nbins, weights = numpy.ones(nTrials)*re2/n3[0],histtype=u'step', label = '1MeV')
plt.hist(AP4*180/numpy.pi,bins = nbins, weights = numpy.ones(nTrials)*re2/n4[0],histtype=u'step', label = '10MeV')
plt.show()
ax.set_xlabel(r'$\theta\;/\mathrm{deg}$')
ax.set_ylabel(r'$\mathrm{d}\sigma/\mathrm{d}\Omega\;/\mathrm{mb\,sr^{-1}}$')
plt.legend(loc='upper center')
plt.show()


# In[9]:


print(CS3)
Compton_df


# In[10]:


fig4 = plt.figure()
plt.hist(EE3, bins=300, density = 1)
fig4.supxlabel(r'$E_e$ /keV')
fig4.supylabel('counts (normalized)')
plt.show()


# In[11]:


fig5 = plt.figure()
plt.hist(EP3, bins=300, density = 1)
fig5.supxlabel(r"$E_{\gamma}$' / keV")
fig5.supylabel('counts (normalized)')


# In[12]:


fig6, axis = plt.subplots(2, 2,constrained_layout=True)

axis[0, 0].hist(AP2*180/numpy.pi,bins=100,density=True)
axis[0, 0].set_title("Scattered Photon angles")
axis[0, 0].set_xlabel(r'$\theta\;/\mathrm{deg}$')

axis[0, 1].hist(AE2*180/numpy.pi,bins=100,density=True)
axis[0, 1].set_title("Scattered Electron angles")
axis[0, 1].set_xlabel(r'$\phi\;/\mathrm{deg}$')

axis[1, 0].hist(EE2,bins=250,density=True)
axis[1, 0].set_title("Electron energies")
axis[1, 0].set_xlabel(r"$E_e$ /keV")

axis[1, 1].hist(RE2,bins=250,density=True)
axis[1, 1].set_title("With resolution")
axis[1, 1].set_xlabel(r"$E_e$ /keV")

#fig6.supylabel('counts (normalized)')

# Combine all the operations and display
plt.show()


# In[13]:


KN5 = KleinNishinaVariate(100.)

CS5 = ComptonScatteringSampler(100.)

detector = Resolution(lambda e: 5+e*0.05)

nTrials = int(5e5)

AP5 = numpy.empty(nTrials)

AE5 = numpy.empty(nTrials)

EP5 = numpy.empty(nTrials)

EE5 = numpy.empty(nTrials)

RE5 = numpy.empty(nTrials)

for i in (range(nTrials)):

    CS5.set_initial_angle(KN5(PRNGs[3]))

    AP5[i] = CS5.get_angle_photon()
    
    AE5[i] = CS5.get_angle_electron()

    EP5[i] = CS5.get_energy_photon() / units.keV

    EE5[i] = CS5.get_energy_electron() / units.keV

    RE5[i] = detector(PRNGs[7],EE5[i])


# In[14]:


figure, axis = plt.subplots(2, 2)

axis[0, 0].hist(AP5,bins=100)
axis[0, 0].set_title("Scattered Photon angles")

axis[0, 1].hist(AE5,bins=100)
axis[0, 1].set_title("Scattered Electron angles")

axis[1, 0].hist(EE5,bins=250)
axis[1, 0].set_title("Electron energies")

axis[1, 1].hist(RE5,bins=250)
axis[1, 1].set_title("With resolution")

# Combine all the operations and display
plt.show()


# In[ ]:




