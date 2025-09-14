# Neutrinoless Double Beta Monte Carlo

A Monte Carlo simulation framework for neutrinoless double beta decay experiments. This project implements physics simulations for Compton scattering, detector energy resolution, and various probability distribution samplers used in particle physics experiments.

## Overview

This codebase provides tools for simulating particle detection in neutrinoless double beta decay experiments, including:

- **Compton Scattering**: Monte Carlo simulation of photon scattering using the Klein-Nishina formula
- **Detector Energy Resolution**: Modeling detector response functions and energy resolution
- **Probability Samplers**: Various statistical distributions for Monte Carlo sampling
- **Spectrum Simulation**: Cobalt-60 energy spectrum simulation

## Project Structure

```
neutrinoless-double-beta-monte-carlo/
├── Code/
│   ├── Modules/
│   │   ├── samplers.py          # Probability distribution samplers
│   │   ├── ucn_nac_units.py     # Physical constants and units
│   │   ├── ucn_nac_point3.py    # 3D point geometry
│   │   ├── ucn_nac_cylinder_skel.py  # Cylindrical geometry
│   │   ├── elliptical_variate_skel.py  # Elliptical geometries
│   │   ├── stat.py              # Statistical utilities
│   │   └── multi_weighted_sampler.py  # Weighted sampling
│   ├── compton_scattering_monte_carlo.py      # Full Klein-Nishina MC
│   ├── compton_scattering_monte_carlo_v2.py    # Improved version
│   ├── klein_nishina_angle_sampler.py           # Angle sampling
│   ├── klein_nishina_differential_cross_section_plot.py
│   ├── detector_energy_resolution.py   # Detector response modeling
│   ├── detector_resolution_prototype.py
│   ├── basic_compton_sampler.py        # Simple Compton sampler
│   └── compton_cobalt60_spectrum_simulation.py  # Co-60 spectrum
└── Docs/
    └── m2phy_mcsim_models.pdf
```

## Physics Components

### Klein-Nishina Formula
The differential cross section for Compton scattering is implemented based on the Klein-Nishina formula:

$$ \frac{d\sigma}{d\Omega} = r_e^2 \frac{E'^2}{E^2} \left( \frac{E'}{E} + \frac{E}{E'} - \sin^2\theta \right) $$

where $r_e$ is the classical electron radius, $E$ is the incident photon energy, $E'$ is the scattered photon energy, and $\theta$ is the scattering angle.

### Detector Energy Resolution
Detector energy resolution is modeled using sigma functions:

- **Scintillator**: $\sigma = \sqrt{E^2 + E}$
- **HPGe**: $\sigma = \sqrt{E}$

### Probability Samplers

The framework includes various probability distribution samplers:

| Sampler | Distribution | Use Case |
|---------|--------------|----------|
| `NormalSampling` | Gaussian (σ) | Energy resolution |
| `ExponentialSampling` | Exponential (τ) | Decay times |
| `UniformSampling` | Uniform [0, a] | Phase space |
| `TriangularSampling` | Triangular | Asymmetric errors |
| `VariateSampling` | Transformed | Shifted distributions |

## Usage

### Basic Compton Scattering

```python
from Code.Modules import *

# Initialize PRNG
PRNG = rd.Generator(rd.MT19937(20000609))

# Sample scattering angle using Klein-Nishina
kn = KleinNishinaCDF(energy_keV)
angle_sampler = KleinNishinaICDF(kn)
theta = angle_sampler(PRNG)
```

### Detector Energy Resolution

```python
from Code.detector_energy_resolution import Resolution

# Scintillator detector
f_scintillator = lambda e: numpy.sqrt(e**2 + e)
detector = Resolution(f_scintillator)

# Apply to measured energy
measured_energy = detector(prng, true_energy)
```

### Custom Samplers

```python
from Code.Modules.samplers import NormalSampling, ExponentialSampling

normal = NormalSampling(stdev_=10.0)
exponential = ExponentialSampling(tau_=5.0)

sample_normal = normal(prng)
sample_exp = exponential(prng)
```

## Requirements

- Python 3.10+
- NumPy
- SciPy
- Matplotlib

Install dependencies:

```bash
pip install numpy scipy matplotlib
```

## Running Simulations

Run individual simulation scripts:

```bash
python Code/compton_scattering_monte_carlo.py
python Code/detector_energy_resolution.py
python Code/compton_cobalt60_spectrum_simulation.py
```

## Physical Constants

The module uses the following physical constants (in natural units):

- Electron mass: $m_e = 511$ keV/$c^2$
- Classical electron radius: $r_e = 2.818 \times 10^{-15}$ m
- Fine structure constant: $\alpha \approx 1/137$

## License

This project was developed for educational purposes as part of a physics practicum.

## References

- Klein-Nishina formula for Compton scattering
- Particle Data Group (PDG) review on particle physics
- Detector response modeling for neutrinoless double beta decay experiments
