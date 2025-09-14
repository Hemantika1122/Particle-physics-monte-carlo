#!/usr/bin/env python
# coding: utf-8

# In[2]:


import numpy as np
import random
from scipy.constants import e, h, hbar, alpha, c, m_e


class ICDF_SM:
    def __init__(self, e_ = 1e-6, nmax_=1000):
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
    
    def __init__(self, E0_):
        self.__E0 = E0_
        self.__mec2 = 511
        self.__re2 = 79.4 #mb
        self.__x = E0_/511
        self.__B = 11*self.__x**4 + 4*self.__x**3 - 12*self.__x**2 - 10*self.__x - 2
    
    def __call__(self,theta_):       
        CDF = 2*theta_ - 2*self.__B*np.arctan(-((1+2*self.__x)**(1/2))*np.tan(theta_/2))/((1+2*self.__x)**(5/2))
        CDF += self.__x**3*np.sin(theta_)/((1+2*self.__x)*(1+self.__x*(1-np.cos(theta_)))**2)
        CDF += self.__x*(3*self.__x**3+11*self.__x**2+8*self.__x+2)*np.sin(theta_)/((1+self.__x*(1-np.cos(theta_)))*(1+2*self.__x)**2)
        CDF *= self.__re2/(4*self.__x**2)
        return CDF
    
    
    def get_tmin(self):
        return 0.
    
    def get_tmax(self):
        return np.pi
    
    
class KleinNishinaVariate:
    
    def __init__(self,E0_):
        self.__E0 = E0_
        self.__x = E0_/511
        self.__re2 = 79.4 
        
    def __call__(self,prng_):
        r = prng_.random()
        CDF = KleinNishinaCDF(self.__E0)
        FSM_ICDF = ICDF_SM()
        t = FSM_ICDF(CDF,r)
        return t
    
    def get_totalCS(self):
        sigma = ((1+self.__x)/self.__x**3)*(2*self.__x*(1+self.__x)/(1+2*self.__x)-np.log(1+2*self.__x))
        sigma += np.log(1+2*self.__x)/(2*self.__x) - (1+3*self.__x)/((1+2*self.__x)**2)
        sigma *= 2*np.pi*self.__re2
        
        return sigma
    

# Test the random sampler:
mySeed = 314159
myPrng = random.Random(mySeed)

KN1 = KleinNishinaVariate(10)
KN2 = KleinNishinaVariate(100)
KN3 = KleinNishinaVariate(1000)
KN4 = KleinNishinaVariate(10000)
nTrials= 100000
H1 = np.empty(nTrials)
H2 = np.empty(nTrials)
H3 = np.empty(nTrials)
H4 = np.empty(nTrials)


# In[3]:


for i in range(nTrials):
    H1[i] = KN1(myPrng)
    H2[i] = KN2(myPrng) 
    H3[i] = KN3(myPrng) 
    H4[i] = KN4(myPrng) 


# In[4]:


import matplotlib.pyplot as plt
get_ipython().run_line_magic('matplotlib', 'notebook')
nbins = 200

fig = plt.figure(constrained_layout=True)
ax1 = fig.add_subplot(221)
ax2 = fig.add_subplot(222)
ax3 = fig.add_subplot(223)
ax4 = fig.add_subplot(224)


n1, _, _ = ax1.hist(H1*180/np.pi,bins=nbins)
n2, _, _ = ax2.hist(H2*180/np.pi,bins=nbins)
n3, _, _ = ax3.hist(H3*180/np.pi,bins=nbins)
n4, _, _ = ax4.hist(H4*180/np.pi,bins=nbins)

ax1.set_title('0.01 MeV')
ax2.set_title('0.1 MeV')
ax3.set_title('1 MeV')
ax4.set_title('10 MeV')

fig.supxlabel(r'$\theta\;/\mathrm{deg}$')
fig.supylabel(r'$\mathrm{d}\sigma/\mathrm{d}\Omega$ (a.u.)')

plt.show()


# In[5]:


re2 = 79.4
mec2 = 511
theta = np.arange(0, np.pi, 0.01)
DPI = 100
def KleinNishinaAnalytic(E):
    x = E/mec2
    Lratio = 1/(1+x*(1-np.cos(theta)))
    dCS = (re2/2)*Lratio**2*(1/Lratio+Lratio-np.sin(theta)**2)
    plt.plot(theta, dCS, label=str(E/1000) + r' MeV')
    
fig2, ax = plt.subplots(figsize=(9,5))
Energies = 10, 100, 1000, 10000
for E in Energies:
    KleinNishinaAnalytic(E)

ax.set_xlabel(r'$\theta\;/\mathrm{deg}$')
ax.set_ylabel(r'$\mathrm{d}\sigma/\mathrm{d}\Omega\;/\mathrm{mb\,sr^{-1}}$')
plt.legend()
plt.show()


# In[6]:


fig3, ax = plt.subplots(figsize=(9,5))
plt.hist(H1,bins = nbins, weights = np.ones(nTrials)*re2/n1[0],histtype=u'step', label = '0.01MeV')
plt.hist(H2,bins = nbins, weights = np.ones(nTrials)*re2/n2[0],histtype=u'step', label = '0.1MeV')
plt.hist(H3,bins = nbins, weights = np.ones(nTrials)*re2/n3[0],histtype=u'step', label = '1MeV')
plt.hist(H4,bins = nbins, weights = np.ones(nTrials)*re2/n4[0],histtype=u'step', label = '10MeV')
plt.show()
ax.set_xlabel(r'$\theta\;/\mathrm{deg}$')
ax.set_ylabel(r'$\mathrm{d}\sigma/\mathrm{d}\Omega\;/\mathrm{mb\,sr^{-1}}$')
plt.legend(loc='upper center')
plt.show()


# In[7]:


import tqdm


# In[ ]:




