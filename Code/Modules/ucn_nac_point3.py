"""
Code provided in class
Monte Carlo Simulations (YSPNA3B4)
Université Caen Normandie
2022
"""

import math

class Point3 :
    """
    The Point3 class represents a position  in a 3D space with respect
    to a reference  frame. A Point3 object is not  mutable, i.e. it is
    not possible to modify its coordinates after construction.
       
    Example:

      from ucn_nac_point3 import Point3
      A = Point3(1.0, 3.2, -0.5)
      print("A = {}".format(A))
      B = Point3.make_spherical(2.3, math.pi / 3, math.pi / 6)
      print("B = {}".format(B))
      C = Point3.make_cylindrical(2.3, math.pi / 3, 1.25)
      print("C = {}".format(C))
      AB = A.distance(B)
      print("AB={}".format(AB))
      xA = A[0]
      print("A.x={}".format(xA))
      zC = C[2]
      print("C.z={}".format(zC))

    """

    def __init__(self, x_, y_, z_) :
        """Construct a Point3 from cartesian coordinates"""
        if type(x_) != type(1.0) or type(y_) != type(1.0) or type(z_) != type(1.0) :
            raise Exception("Expected float coordinates!")
        self.__x = x_
        self.__y = y_
        self.__z = z_
        return

    # Public accessors
    def get_x(self) :
        """Return the x coordinate"""
        return self.__x

    def get_y(self) :
        """Return the y coordinate"""
        return self.__y

    def get_z(self) :
        """Return the z coordinate"""
        return self.__z

    def get_r(self) :
        """Return the radius (radial distance to origin)"""
        return math.sqrt(self.__x**2 + self.__y**2 + self.__z**2)

    def get_phi(self) :
        """Return the azimuth (azimuthal angle or longitude)"""
        return math.atan2(self.__y, self.__x)

    def get_theta(self) :
        """Return the polar angle (colatitude)"""
        return math.acos(self.__z / self.get_r())

    def distance(self, other_) :
        """Return the distance to another point"""
        return math.sqrt((self.__x - other_.__x)**2 +
                         (self.__y - other_.__y)**2 +
                         (self.__z - other_.__z)**2)

    def equal(self, other_, tolerance_) :
        """Check if a point equals another one within some tolerance"""
        return self.distance(other_) < tolerance_
    
    # Make the point (read) 'iterable' like a list
    def __getitem__(self, index_) :
        """Iterable interface, supports forward and backward indexing"""
        if index_ == 0 or index_ == -3:
            return self.__x
        if index_ == 1 or index_ == -2 :
            return self.__y
        if index_ == 2 or index_ == -1 :
            return self.__z
        raise Exception("Invalix coordinate index!")

    # Static factory methods
    @staticmethod
    def make_cylindrical(r_, theta_, z_) :
        """Construct a Point3 instance from cylindrical coordinates"""
        if type(r_) != type(1.0) or type(theta_) != type(1.0) :
             raise Exception("Expected float coordinates!")
        if r_ < 0.0 :
             raise Exception("Invalid naegative value for r!")
        x = r_ * math.cos(theta_)
        y = r_ * math.sin(theta_)
        return Point3(x, y, z_)

    @staticmethod
    def make_spherical(r_, theta_, phi_) :
        """Construct a Point3 instance from spherical coordinates"""
        if type(r_) != type(1.0) or type(theta_) != type(1.0) or type(phi_) != type(1.0) :
             raise Exception("Expected float coordinates!")
        if r_ < 0.0 :
             raise Exception("Invalid naegative value for r!")
        if theta_ < 0.0 or theta_ > math.pi:
             raise Exception("Invalid naegative value for r!")
        x = r_ * math.sin(theta_) * math.cos(phi_)
        y = r_ * math.sin(theta_) * math.sin(phi_)
        z = r_ * math.cos(theta_)
        return Point3(x, y, z)
 
    @staticmethod
    def make_origin() :
        """Construct a Point3 locat at the origin"""
        return Point3(0.0, 0.0, 0.0)
   
    def __repr__(self) :
        """Format a string representation"""
        return "({:f}, {:f}, {:f})".format(self.__x, self.__y, self.__z)


if __name__ == "__main__" :

    try :
        # Let's trigget an error with badly used Point3 constructor
        badM = Point3("foo", True, [1, '3'])
    except Exception as error :
        print("As expected : ", error)

    M1 = Point3(1.2, 3.4, -5.6)
    print("M1=", M1) # use the __repr__ method

    # Use static factory methods:
    M2 = Point3.make_cylindrical(0.4, math.pi / 3, 1.26)
    print("M2=", M2)

    M3 = Point3.make_spherical(0.4, math.pi / 3, math.pi / 4)
    print("M3=", M3)

    # Accessors:
    print("M3.x=", M3.get_x())
    # Use the point as if it was a list of floats:
    print("M3.x=", M3[0])
    print("M3.y=", M3[1])
    print("M3.z=", M3[2])
    print("M3.z=", M3[-1])
    print("M3.y=", M3[-2])
    print("M3.x=", M3[-3])
    print("M1M3=", M1.distance(M3))

    exit(0)
