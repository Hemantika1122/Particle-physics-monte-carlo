"""
Code provided in class
Monte Carlo Simulations (YSPNA3B4)
Université Caen Normandie
2022
"""

import numpy

class EllipticalCdf :
    """A functor calculating the elliptical quarter cdf"""

    def __init__(self, a_ ) :
        """Constructor given the 'a' maximum value (a>0.0)"""
        if not isinstance(a_, float) :
            raise Exception("Invalid type for 'a' (should be float)")
        if a_ <= 0.0 :
            raise Exception("Invalid value for 'a' (should be float)")
        self.__a = a_
        return
    
    def get_a(self):
        """Retreive the factor 'a'"""
        return self.__a

    def __call__(self, t_) :
        """Calculate the cdf value for a given 't'"""
        if t_ < 0.0 : 
            # Return 0.0 below the [0,a] domain:
            return 0.0
        if t_ > self.__a :
            # Return 1.0 above the [0,a] domain:
            return 1.0
        # Optimize the number of basic operations,
        # using intermediate variables:
        u = t_ / self.__a
        v = numpy.arcsin(u)
        return 2.0 * (v + 0.5 * numpy.sin(2.0 * v)) / numpy.pi
        

class ShiftedEllipticCdf :
    """Shifted elliptic cdf functor"""

    def __init__(self, ell_cdf_, r_ ) :
        """Constructor from a CDF and a shift"""
        # Do some checks:
        if not isinstance(ell_cdf_, EllipticalCdf) :
            raise Exception("Invalid type for the functor parameter (must be EllipticalCdf)")
        # Here 'r' is supposed to be an uniformely distributed real in [0,1):
        if not isinstance(r_, float) :
            raise Exception("Invalid type for 'r' parameter (must be float)")
        if not (0.0 <= r_ <= 1.0) :
            raise Exception("Invalid value for 'r' parameter")
        self.__cdf = ell_cdf_
        self.__r = r_
        return

    def __call__(self, t_) :
        """Compute the shifted value of the functor for a given 't'"""
        return  self.__cdf(t_) - self.__r