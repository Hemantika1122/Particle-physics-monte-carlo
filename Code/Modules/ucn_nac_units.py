"""Support for a system of units based on relative scaling factors between
   units. 

   This module does not provide any mechanism for dimensionality checks on
   formulas. It is inspired by the techniques used within the CHLEP and Geant4 
   C++ library. Programmers and users are considered responsible of the 
   semantics of their code. They still have to write good formulas.
   At least, the module gives an explicit way to declare physical quantities
   as well as I/O functionnalities. 

   See for example ``https://pypi.org/project/python-units/`` 
   or ``https://pypi.org/project/Pint/`` for some Python modules with
   support for units, dimensionality and the concept of
   *quantity*.
   
   Source: https://www.bipm.org/documents/20126/41483022/SI-Brochure-9.pdf
"""

import math

# First we define a largr collection of scaling factors associated to
# unit identifiers (names or symbols). Only a small set of base unit factors
# are explicitely set, all other factors are derived from natural algebra
# between units.

# Base units:
# here we use arbitrary scaling factor
metre    = 1.0
kilogram = 1.0
second   = 1.0
ampere   = 1.0
kelvin   = 1.0
mole     = 1.0
candela  = 1.0

# Useful units:
radian    = 1.0 # Cannot be set to a value different of 1
rad       = radian
steradian = 1.0 # Cannot be set to a value different of 1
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

# Physical constants:
eV  = e * volt
meV = milli * eV
keV = kilo * eV
MeV = mega * eV
GeV = giga * eV

# The Unit Register class hosts a dictionnary of some supported units
# with their name, factor and symbol.
class UnitRegister :
    """A unit register with a collection of pre-registered units
    with their names, scaling values and symbols"""

    def __init__(self) :
        """Initialize the register"""
        self.__registeredUnits = {}
        self._register_base_units_()
        return

    def has_unit(self, id_) :
        return id_ in self.__registeredUnits

    def get_unit_factor(self, id_) :
        if not id_ in self.__registeredUnits :
            raise Exception("Unsupported unit '{}'!".format(id_))
        return self.__registeredUnits[id_]

    def register(self, unit_name_, unit_value_, unit_symbol_ = None) :
        """Register a new unit"""
        if type(unit_name_) != type("str") :
            raise Exception("Invalid type for unit name!")
        if type(unit_value_) != type(1.0) :
            raise Exception("Invalid type for unit value!")
        if unit_symbol_ and type(unit_symbol_) != type("str") :
            raise Exception("Invalid type for unit symbol!")
        self.__registeredUnits[unit_name_] = unit_value_
        if unit_symbol_ :
            self.__registeredUnits[unit_symbol_] = unit_value_
        return

    def _register_base_units_(self) :
        """Register a basci set of units"""
        self.register("radian", radian, "rad")
        self.register("steradian", steradian, "sr")

        self.register("metre", metre, "m")
        self.register("decimetre", decimetre, "dm")
        self.register("centimetre", centimetre, "cm")
        self.register("millimetre", millimetre, "mm")
        self.register("micrometre", micrometre, "um")
        self.register("nanometre", nanometre, "nm")
        self.register("picometre", picometre, "pm")
        self.register("femtometre", femtometre, "fm")
        self.register("decametre", decametre, "dam")
        self.register("hectometre", hectometre, "hm")
        self.register("kilometre", kilometre, "km")
        self.register("inch", inch, "in")
        self.register("foot", foot, "ft")
       
        self.register("kilogram", kilogram, "kg")
        self.register("gram", gram, "g")
        self.register("milligram", milligram, "mg")
        self.register("ton", ton, "g")
         
        self.register("second", second, "s")
        self.register("millisecond", millisecond, "ms")
        self.register("microsecond", microsecond, "us")
        self.register("nanosecond", nanosecond, "ns")
        self.register("picosecond", picosecond, "ps")
        self.register("femtosecond", femtosecond, "fs")
        self.register("minute", minute, "min")
        self.register("hour", hour, "hr")
        self.register("day", day, "d")
        self.register("year", year, "yr")

        self.register("ampere", ampere, "A")
        self.register("milliampere", milliampere, "mA")

        self.register("kelvin", kelvin, "K")
        self.register("millikelvin", millikelvin, "mK")

        self.register("mole", mole, "mol")
        
        self.register("candela", candela, "cd")
        
        self.register("m2",  m2)
        self.register("mm2", mm2)
        self.register("cm2", cm2)
        self.register("km2", km2)
        self.register("barn", barn)
        self.register("millibarn", millibarn)

        self.register("m3",  m3)
        self.register("mm3", mm3)
        self.register("cm3", cm3)
        self.register("km3", km3)

        self.register("joule", joule, "J")
        self.register("erg", erg)
        self.register("newton", newton, "N")
        self.register("pascal", pascal, "Pa")
        self.register("coulomb", coulomb, "C")
        self.register("watt", watt, "W")
        self.register("volt", volt, "V")
        self.register("tesla", tesla, "T")
        self.register("lumen", lumen, "lm")
        self.register("ohm", ohm)
        self.register("kiloohm", kiloohm)
        self.register("megaohm", megaohm)

        self.register("hertz", hertz, "Hz")
        self.register("kilohertz", kilohertz, "kHz")
        self.register("megahertz", megahertz, "MHz")
        self.register("gigahertz", gigahertz, "GHz")

        self.register("becquerel", becquerel, "Bq")
        self.register("kBq", kilo * becquerel)
        self.register("MBq", mega * becquerel)
        self.register("GBq", giga * becquerel)
        self.register("gray", gray, "Gy")
        self.register("sievert", sievert, "Sv")

        self.register("meV", meV)
        self.register("eV", eV)
        self.register("keV", keV)
        self.register("MeV", MeV)
        self.register("GeV", GeV)
        self.register("percent", percent, "%")

        return

    def parse_quantity(self, repr_) :
        tokens = repr_.split()
        if len(tokens) != 2 :
            return (False, "Invalid format for quantity representation!")
        qValue = float(tokens[0])
        qUnitLabel = tokens[1]
        if not qUnitLabel in self.__registeredUnits.keys() :
            return (False, "Unsupported unit '{}'".format(qUnitLabel))
        qUnitValue = self.__registeredUnits[qUnitLabel]
        return (True, qValue * qUnitValue)

    def format_quantity(self, quantity_, unit_label_, format_ = '') :
        if type(quantity_) != type(1.0) :
            raise Exception("No an input quantity!")
        if type(unit_label_) != type("str") :
            raise Exception("No a unit symbol or name!")
        if not unit_label_ in self.__registeredUnits.keys() :
            return (False, "Unsupported unit label '{}'".format(unit_label_))
        qUnitValue = self.__registeredUnits[unit_label_]
        if format_ == "e" :
            return "{:e} {:s}".format(quantity_ / qUnitValue, unit_label_)
        elif format_ == "f" :
            return "{:f} {:s}".format(quantity_ / qUnitValue, unit_label_)
        return "{} {:s}".format(quantity_ / qUnitValue, unit_label_)
        
    
if __name__ == "__main__" :

    import sys
    
    # Plain explicit usage of some unit factor to declare variables
    # representing physical quantities:
    m1 = 1.2 * kg
    print("m1 =", m1, "(plain scaled value)")
    # Three different choices for printing with some mass units of interest
    print("m1 =", m1 / kg, "kg")
    print("m1 =", m1 / ton, "ton")
    print("m1 =", m1 / g, "gram")

    m2 = 300.0 * g
    print("m2 = {:f} kg".format(m2 / kg))
    
    t1 = 3. * second
    print("t1 = {:f} minute".format(t1 / minute))

    # The following expression makes no sense but this
    # unit representation system cannot guard against
    # such stupid formula (no dimensionality check):
    z = m1 + t1 # z is calculated in Python but is meaningless
    
    l1 = 2 * inch
    print("l1 = {:f} (plain scales values)".format(l1))
    print("l1 = {:f} inch".format(l1 / inch))
    print("l1 = {:f} cm".format(l1 / cm))

    totalMass = m1 + m2
    print("M = {:f} (plain scaled value)".format(totalMass))
    print("M = {:f} kg".format(totalMass / kg))
    print("M = {:f} g".format(totalMass / g))

    # Plain input with implicit unit:
    timeRepr = input("Please enter a time (in second) : ")
    time = float(timeRepr)
    time *= second # Force the explicit unit scaling 
    print("time = {:f} (plain scaled value)".format(time))
    print("time = {:f} ns".format(time / ns))

    # Now use an unit register for input/output physical quantities:
    unitReg = UnitRegister()

    # Check for the registration of a few units:
    if unitReg.has_unit("sievert") :
        print("[notice] Unit 'sievert' is known!")

    if unitReg.has_unit("Hz") :
        print("[notice] Unit 'Hz' is known!")

    if not unitReg.has_unit("banana") :
        print("[notice] Unit 'banana' is unknown!")

    try :
        appleFactor = unitReg.get_unit_factor("apple") 
    except Exception as e :
        print("[notice] As expected, unit 'apple' is unknown!")

    # User interface for physical quantity input:
    quantityExpr = input("Please enter a time duration in whatever unit you want: ")
    success, payload = unitReg.parse_quantity(quantityExpr)
    if success :
        # In case of success, payload corresponds to the physical quantity (unit scaled float)
        quantity = payload
        print("quantity =", unitReg.format_quantity(quantity, "second"))
    else:
        # In case of failure, payload corresponds to the error message
        errMsg = payload
        print("[error] Failed to parse a physical quantity from expression '{}'. Error message is: {}"
              .format(quantityExpr, errMsg))

    class SimulationParameters :

        def __init__(self) :
            # Default values at construction:
            self.__m1 = 1.0 * kg
            self.__m2 = 1.0 * kg
            self.__t1 = 0.5 * second
            self.__l1 = 3.2 * km
            return

        def set_m1(self, m1_) :
            if m1_ <= 0.0 :
                raise Exception("Invalid value for 'm1'!")
            self.__m1 = m1_
            return
 
        def set_m2(self, m2_) :
            if m2_ <= 0.0 :
                raise Exception("Invalid value for 'm2'!")
            self.__m2 = m2_
            return

        def set_t1(self, t1_) :
            if t1_ < 0.0 :
                raise Exception("Invalid value for 't1'!")
            self.__t1 = t1_
            return
 
        def set_l1(self, l1_) :
            if l1_ <= 0.0 :
                raise Exception("Invalid value for 'l1'!")
            self.__l1 = l1_
            return

        def set(self, key_, value_) :
            if key_ == "m1" :
                self.set_m1(value_)
            if key_ == "m2" :
                self.set_m2(value_)
            if key_ == "t1" :
                self.set_t1(value_)
            if key_ == "l1" :
                self.set_l1(value_)
            return
            
        def get_m1(self) :
            return self.__m1

        def get_m2(self) :
            return self.__m2

        def get_t1(self) :
            return self.__t1

        def get_l1(self) :
            return self.__l1

        def get(self, key_) :
            if key_ == "m1" :
                return self.set_m1(value_)
            if key_ == "m2" :
                return self.set_m2(value_)
            if key_ == "t1" :
                return self.set_t1(value_)
            if key_ == "l1" :
                return self.set_l1(value_)
            return None

        def print(self, out_, unit_reg_) :
            print("|-- m1 = {}".format(unit_reg_.format_quantity(self.__m1, "kg")), file = out_)
            print("|-- m2 = {}".format(unit_reg_.format_quantity(self.__m2, "kg")), file = out_)
            print("|-- t1 = {}".format(unit_reg_.format_quantity(self.__t1, "s")), file = out_)
            print("`-- l1 = {}".format(unit_reg_.format_quantity(self.__l1, "km")), file = out_)
            return
          
    params = SimulationParameters()
    # Load parameters from configuration file:
    paramsFile = open("params.conf", "r")
    rawLines = paramsFile.readlines()
    for rawline in rawLines :
        keyValue = rawline[0:-1].split('=')
        if len(keyValue) != 2 :
            raise Exception("Invalid key/value format!")
        quantityKey  = keyValue[0].strip()
        quantityExpr = keyValue[1].strip()
        success, quantity = unitReg.parse_quantity(quantityExpr)
        if success :
            params.set(quantityKey, quantity)
        else:
            print("[error] Failed to parse config file line '{}'".format(rawline[0:-1]))

    print("Simulation parameters :")
    params.print(sys.stdout, unitReg)
        
    exit(0)
