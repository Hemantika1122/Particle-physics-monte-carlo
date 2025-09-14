if __name__ != "__main__":
    # Modules
    import numpy, pandas
    import matplotlib.pyplot as plt
    from tqdm import tqdm
    from scipy.constants import e, h, hbar, alpha, c, m_e
    from scipy.constants import physical_constants
    el_rad = physical_constants["classical electron radius"]
    from inspect import isfunction
    # Our modules
    import Modules.samplers as samplers
    import Modules.stat as stat
    import Modules.elliptical_variate_skel as elliptical
    import Modules.multi_weighted_sampler as multi_weighted
    import Modules.ucn_nac_cylinder_skel as cylinder
    import Modules.ucn_nac_point3 as point3
    import Modules.ucn_nac_units as units
    # Superclass "Sampler"
    Sampler = samplers.Sampler
    # Pseudo Random Number Generator
    rd = numpy.random
else:
    import samplers, stat
    import elliptical_variate_skel as elliptical
    import multi_weighted_sampler as multi_weighted
    import ucn_nac_cylinder_skel as cylinder
    import ucn_nac_point3 as point3
    import ucn_nac_units as units
    import matplotlib.pyplot as plt
    import numpy, pandas
    from scipy.constants import e, h, hbar, alpha, c, m_e
    from scipy.constants import physical_constants
    el_rad = physical_constants["classical electron radius"]
    from inspect import isfunction
