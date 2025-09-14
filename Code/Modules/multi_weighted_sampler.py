"""
Code provided in class
Monte Carlo Simulations (YSPNA3B4)
Université Caen Normandie
2022
"""

import sys

class MultiWeightedSampler :
    """A random sampler which associates several random samplers with their own weights

    Each sampler Si is associated to a weight Wi.
    Then the normalized cumulative weight Ci is computed for each random sampler Si.

    Example with 3 samplers:

    ============= ============= ====================================
     Sampler       Weight        Cumulative weight
    ============= ============= ====================================
      S0           W0            C0 = W0 /(W0+W1+W2)         
      S1           W1            C1 = (W0+W1) /(W0+W1+W2)         
      S2           W2            C2 = (W0+W1+W2) /(W0+W1+W2) = 1.0      
    ============= ============= ====================================

    """
    
    def __init__(self) :
        """Constructor"""
        self.__samplers = []
        self.__weights = []
        self.__cumulated_weights = []
        self.__locked = False
        return
    
    def add(self, sampler_, weight_, lock_it_ = False) :
        """Add a weighted sampler and possibly lock the object"""
        if self.__locked :
            raise Exception("Object is locked! Cannot add a new weighted sampler!")
        if not callable(sampler_) :
            raise Exception("Sampler is not a callable object!")
        if type(weight_) != type(1.0) :
            raise Exception("Weight must be a float!")
        if weight_ < 0.0 :
            raise Exception("Weight must be positive!")
        self.__samplers.append(sampler_)
        self.__weights.append(weight_)
        self.__cumulated_weights.append(0.0)
        # Recompute  normalized cumulative weights each time a new sampler is added:
        self.__sync() 
        if lock_it_ :
            self.__locked = True
        return
    
    def __sync(self) :
        """Compute the normalized cumulative weights"""
        sumWi = 0.0
        nbSamplers = len(self.__samplers)
        for i in range(nbSamplers) :
            sumWi += self.__weights[i]
            self.__cumulated_weights[i] = sumWi
        for i in range(nbSamplers) :
            self.__cumulated_weights[i] /= sumWi
        print("[debug] Normalized cumulative weights : ", file=sys.stderr)
        for i in range(nbSamplers) :
            print("[debug]   Sampler #{}/{} : cumulated weight={}"
                  .format(i+1, nbSamplers, self.__cumulated_weights[i]),
                  file=sys.stderr)
        return
     
    def __call__(self, prng_) :
        i = -1
        sampler = None
        r = prng_.random()
        # The array of cumulative weights is used to
        # select the active sampler:
        for i in range(len(self.__samplers)) :
            if r < self.__cumulated_weights[i] :
                  sampler = self.__samplers[i]
                  break
        if sampler == None :
            raise Exception("No sampler was selected (number of registered samplers={})!"
                            .format(len(self.__samplers)))
        return sampler(prng_)

                  
if __name__ == "__main__" :

    import random
    from ucn_m2nac_histogram import Histogram1

    class TestUniformSampler :                
        def __init__(self, min_, max_) :
            self.__min = min_
            self.__max = max_                 
        def __call__(self, prng_) :
            return prng_.uniform(self.__min, self.__max)

    class TestGaussianSampler :                 
        def __init__(self, mu_, sigma_) :
            self.__mu = mu_
            self.__sigma = sigma_                  
        def __call__(self, prng_) :
            return prng_.gauss(self.__mu, self.__sigma)

    # Basic PRNG:
    seed = 314159
    prng = random.Random(seed)

    # Sampler:
    mws = MultiWeightedSampler()
    mws.add(TestUniformSampler(0.75, 2.25), 0.4)
    mws.add(TestGaussianSampler(3.5, 0.3), 0.3)
    mws.add(TestUniformSampler(5.1, 6.6), 0.1)
    mws.add(TestGaussianSampler(8.1, 0.4), 0.2, True) # Final lock 

    # Sample values in a histogram:
    h = Histogram1(0.0, 10.0, 200)
    nShoots = 1000000
    for i in range(nShoots) :
        x = mws(prng)
        h.fill(x)
    h.show()
    
    exit(0)
