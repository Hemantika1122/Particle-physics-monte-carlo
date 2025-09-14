"""
Code provided in class
Monte Carlo Simulations (YSPNA3B4)
Université Caen Normandie
2022
"""

import math

class Cylinder :
    """
    The  Cylinder class  represents  a cylindric  3D  solid shape.   A
    Cylinder object is not mutable, i.e.  it is not possible to modify
    its dimensions after construction.
    
    Example:

      print("Supported face tags =", Cylinder.face_tags())
      c1 = Cylinder(1.3, 2.2)
      print("c1.r =", c1.get_r())
      print("c1.top =", c1.get_area('top'))
      print("c1.bottom =", c1.get_area('bottom'))
      print("c1.side =", c1.get_area('side'))
      print("s1 =", c1.get_total_area())
      print("v1 =", c1.get_volume())
 
    """

    # List of identification tags for cylinder faces (static class attribute)
    __faceTags = ['top', 'bottom', 'side'] # Make it private

    # Static method to manage face tags
    @staticmethod
    def valid_face_tag(tag_) :
        """Check is a tag is a valid face tag"""
        return tag_ in Cylinder.__faceTags

    @staticmethod
    def face_tags() :
        """Return a list of supported face tags"""
        return list(Cylinder.__faceTags)

    def __init__(self, r_, h_) :
        """Constructor from radius and height"""
        if type(r_) != type(1.0) or type(h_) != type(1.0) :
            raise Exception("Expected float coordinates!")
        if r_ <= 0.0 :
            raise Exception("Invalid value for radius!")
        if h_ <= 0.0 :
            raise Exception("Invalid value for height!")
        self.__r = r_
        self.__h = h_
        return

    def get_r(self) :
        """Return the radius"""
        return self.__r

    def get_h(self) :
        """Return the height"""
        return self.__h

    def get_volume(self) :
        """Return the volume"""
        return self.__h * self.get_area('top')
    
    def get_total_area(self) :
        """Return the total area"""
        return self.get_area('side') + 2 * self.get_area('top')
        
    def get_area(self, face_tag_) :
        """Return the area of a given face"""
        if not Cylinder.valid_face_tag(face_tag_) :
            raise Exception("Unsupported face tag!")
        if face_tag_ == 'side' :
            return 2 * math.pi * self.__r * self.__h
        return math.pi * self.__r**2

    # Topological check methods 
    def is_inside(self, position_, tolerance_)  :
        """Check if a point is inside the cylinder at some tolerance"""
        return True or False
 
    def is_outside(self, position_, tolerance_)  :
        """Check if a point is outside the cylinder at some tolerance"""
        return True or False
  
    def is_on_surface(self, position_, tolerance_)  :
        """Check if a point is on the surface of the cylinder at some tolerance"""
        return True or False
        

if __name__ == "__main__" :

    print("Supported face tags =", Cylinder.face_tags())
    c1 = Cylinder(1.3, 2.2)
    print("c1.r =", c1.get_r())
    print("c1.top =", c1.get_area('top'))
    print("c1.bottom =", c1.get_area('bottom'))
    print("c1.side =", c1.get_area('side'))
    print("s1 =", c1.get_total_area())
    print("v1 =", c1.get_volume())

    exit(0)
        


        
