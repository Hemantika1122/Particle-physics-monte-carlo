#!/usr/bin/env python
# coding: utf-8

# In[3]:


from inspect import isfunction
from Modules import *


# In[25]:


PRNG_numb = 3
PRNG_seed = 20000609
PRNGs = [rd.Generator(rd.MT19937(s)) for s in rd.SeedSequence(PRNG_seed).spawn(PRNG_numb)]


# In[36]:


class Resolution(Sampler):
    """A functor for sampling the response of a detector given the energy resolution functiona and an energy"""
    
    def __init__(self, func_):  
        if not isfunction(func_):
            raise Exception("Invalid type for 'func' parameter (it needs to be a function)")
        if type(func_(1.0)) != type(1.0) and type(func_(1.0)) != type(numpy.float64(1.0)):
            raise Exception("Invalid type for 'func' return (it needs to be a float instead of {})".format(type(func_(1.0))))
        
        self.__func = func_
        
    def __call__(self, prng_, e_):
        
        stdev_ = (self.__func(e_))**0.5
    
        return prng_.normal(e_,stdev_)


# In[41]:


f1 = lambda e: numpy.sqrt(e**2+e)
f2 = lambda e: numpy.sqrt(1*e)

detector1 = Resolution(f1)
detector2 = Resolution(f2)


# In[46]:


l = []
l1 = []
l2 = []
for i in tqdm(range(1000000)):
    en = PRNGs[0].random()*100
    l.append(en)
    l1.append(detector1(PRNGs[1],en))
    l2.append(detector2(PRNGs[2],en))


# In[47]:


plt.hist(l,bins=500)

plt.show()


# In[48]:


plt.hist(l1,bins=500)

plt.show()


# In[49]:


plt.hist(l2,bins=500)

plt.show()


# In[50]:


l = []
l1 = []
l2 = []
for i in tqdm(range(1000000)):
    for i in [1.0,5.0,25.0]:
        en = i
        l.append(en)
        l1.append(detector1(PRNGs[1],en))
        l2.append(detector2(PRNGs[2],en))


# In[51]:


plt.hist(l,bins=500)

plt.show()


# In[52]:


plt.hist(l1,bins=500)

plt.show()


# In[53]:


plt.hist(l2,bins=500)

plt.show()


# In[ ]:




