import numpy
from scipy.stats import norm

probit = norm.ppf

class Stat:
    """A functor for obtaining statistical information of data"""
    
    def __init__(self):
        self.__n = 0
        self.__sx = 0.0
        self.__sx2 = 0.0
    
    def accumulate(self, value_):
        self.__n += 1
        self.__sx += value_
        self.__sx2 += value_**2
        
    def is_empty(self):
        return self.__n == 0
    
    def get_n(self):
        return self.__n
    
    def mean(self):
        if self.is_empty():
            raise Exception("Empty accumulator!")
        return float(self.__sx / self.__n)
    
    def variance(self):
        if self.__n < 2:
            raise Exception("Not enough accumulated values!")
        return self.__sx2 / self.__n - (self.mean()**2)
    
    def sigma(self):
        return float(numpy.sqrt(self.variance()))
    
    def amplitude(self):
        return 1/(self.sigma()*numpy.sqrt(2*numpy.pi))
    
    def gaussian_fit(self, x_):
        return self.amplitude()*numpy.exp(-(x_-self.mean())**2/(2*self.variance()))
    
    def percentile(self, p_):
        if not (0.0 < p_ < 1.0):
            raise Exception("Invalid value for 'percentile' parameter (must be between 0.0 and 1.0, not inclusive)")
        if type(p_) != type(0.0):
            raise Exception("Invalid type for 'percentile' parameter (must be float)")
        return self.mean()+self.sigma()*probit(p_)