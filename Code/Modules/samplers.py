"""Probability distribution samplers for Monte Carlo simulations.

All samplers follow the functor pattern: instances are callable via
``__call__(prng_)`` where ``prng_`` is a numpy random Generator or any
object with a ``.random()`` method returning a uniform variate in [0, 1).

The ``Sampler`` abstract base class enforces this interface.  Concrete
subclasses implement specific distributions:

- ``NormalSampling``      — Gaussian, centred at 0, parametrised by σ
- ``ExponentialSampling`` — Exponential, starting at 0, parametrised by τ
- ``UniformSampling``     — Uniform on [0, a]
- ``TriangularSampling``  — Triangular on [-a, b] with mode at 0
- ``VariateSampling``     — Wraps another sampler with translation/reflection
- ``RootFinding``         — Utility: secant and bisection root-finding
"""

import numpy
from abc import ABC, abstractmethod
from scipy.stats import norm

probit = norm.ppf


class Sampler(ABC):
    """Abstract base class for all Monte Carlo samplers.

    Concrete subclasses must implement ``__call__(prng_)`` and return a
    single sampled scalar value.
    """

    @abstractmethod
    def __call__(self, prng_):
        """Return one sample drawn using ``prng_``.

        Parameters
        ----------
        prng_ : object with .random() method
            A seeded random generator (e.g. numpy.random.Generator).

        Returns
        -------
        float
            A single sample from the distribution.
        """


class NormalSampling(Sampler):
    """Gaussian distribution centred at zero, parametrised by standard deviation.

    Uses the probit (inverse normal CDF) to map a uniform variate to a
    Gaussian variate via inversion sampling.
    """

    def __init__(self, stdev_):
        """Parameters
        ----------
        stdev_ : float
            Standard deviation σ.  Must be non-negative.
        """
        if not isinstance(stdev_, (int, float)):
            raise TypeError(
                "'stdev' must be a real number, got {!r}".format(type(stdev_).__name__)
            )
        if stdev_ < 0.0:
            raise ValueError("'stdev' must be non-negative, got {}".format(stdev_))
        self.__stdev = float(stdev_)

    def get_stdev(self):
        """Return the standard deviation σ."""
        return self.__stdev

    def __call__(self, prng_):
        return self.__stdev * probit(prng_.random())


class ExponentialSampling(Sampler):
    """Exponential distribution starting at zero, parametrised by mean lifetime τ.

    Uses inversion sampling: if U ~ Uniform(0,1) then -τ ln(1−U) ~ Exp(1/τ).
    """

    def __init__(self, tau_):
        """Parameters
        ----------
        tau_ : float
            Mean lifetime τ (= 1/λ).  Must be strictly positive.
        """
        if not isinstance(tau_, (int, float)):
            raise TypeError(
                "'tau' must be a real number, got {!r}".format(type(tau_).__name__)
            )
        if tau_ <= 0.0:
            raise ValueError("'tau' must be strictly positive, got {}".format(tau_))
        self.__tau = float(tau_)
        self.__lambda = 1.0 / self.__tau

    def get_lambda(self):
        """Return the decay constant λ = 1/τ."""
        return self.__lambda

    def get_tau(self):
        """Return the mean lifetime τ."""
        return self.__tau

    def __call__(self, prng_):
        return -numpy.log(1.0 - prng_.random()) / self.__lambda


class UniformSampling(Sampler):
    """Uniform distribution on [0, a]."""

    def __init__(self, a_):
        """Parameters
        ----------
        a_ : float
            Upper bound.  Must be strictly positive.
        """
        if not isinstance(a_, (int, float)):
            raise TypeError(
                "'a' must be a real number, got {!r}".format(type(a_).__name__)
            )
        if a_ <= 0.0:
            raise ValueError("'a' must be strictly positive, got {}".format(a_))
        self.__a = float(a_)

    def get_a(self):
        """Return the upper bound a."""
        return self.__a

    def __call__(self, prng_):
        return self.__a * prng_.random()


class TriangularSampling(Sampler):
    """Triangular distribution on [-a, b] with its mode at zero.

    The PDF rises linearly from x = -a to x = 0 and falls linearly from
    x = 0 to x = b.  Both a and b must be strictly positive.

    Inversion sampling is used: the CDF is piecewise quadratic, so the
    inverse is computed analytically in two branches separated by the
    threshold t* = a / (a + b).
    """

    def __init__(self, a_, b_):
        """Parameters
        ----------
        a_ : float
            Half-width of the left side (positive).  Domain starts at -a_.
        b_ : float
            Half-width of the right side (positive).  Domain ends at b_.
        """
        if not isinstance(a_, (int, float)):
            raise TypeError(
                "'a' must be a real number, got {!r}".format(type(a_).__name__)
            )
        if a_ <= 0.0:
            raise ValueError("'a' must be strictly positive, got {}".format(a_))
        if not isinstance(b_, (int, float)):
            raise TypeError(
                "'b' must be a real number, got {!r}".format(type(b_).__name__)
            )
        if b_ <= 0.0:
            raise ValueError("'b' must be strictly positive, got {}".format(b_))
        # Stored internally with __a negative so branch formulas simplify.
        self.__a = -float(a_)
        self.__b = float(b_)

    def get_a(self):
        """Return the left half-width (stored internally as a negative value)."""
        return self.__a

    def get_b(self):
        """Return the right half-width."""
        return self.__b

    def __call__(self, prng_):
        t = prng_.random()
        # Threshold: proportion of total area on the left side.
        threshold = self.__a / (self.__a - self.__b)  # positive, in (0,1)
        if t <= threshold:
            return self.__a + (t * self.__a * (self.__a - self.__b)) ** 0.5
        else:
            return self.__b - ((1.0 - t) * self.__b * (self.__b - self.__a)) ** 0.5


class VariateSampling(Sampler):
    """Wraps another sampler with an optional sign flip and translation.

    Transforms samples x from the wrapped sampler into:
        -x + translation   (if inversion_ is True)
         x + translation   (if inversion_ is False)

    This is used, for example, to shift a zero-centred distribution to an
    arbitrary mean, or to reflect it about a point.
    """

    def __init__(self, sampler_, translation_, inversion_):
        """Parameters
        ----------
        sampler_ : Sampler
            Any concrete Sampler subclass instance.
        translation_ : float
            Additive shift applied after the optional sign flip.
            Accepts int, float, or numpy floating-point types.
        inversion_ : bool
            If True the sign of the sample is flipped before translation.
        """
        if not isinstance(sampler_, Sampler):
            raise TypeError("'sampler' must be an instance of a Sampler subclass")
        if not isinstance(translation_, (int, float, numpy.floating)):
            raise TypeError(
                "'translation' must be a real number, "
                "got {!r}".format(type(translation_).__name__)
            )
        if not isinstance(inversion_, bool):
            raise TypeError(
                "'inversion' must be bool, got {!r}".format(type(inversion_).__name__)
            )
        self.__sampler = sampler_
        self.__translation = float(translation_)
        self.__inversion = inversion_

    def __call__(self, prng_):
        sample = self.__sampler(prng_)
        if self.__inversion:
            return -sample + self.__translation
        return sample + self.__translation


class RootFinding:
    """Bracketed root-finding on a continuous function.

    Both the secant method and the bisection method are available.  The
    secant method converges faster (super-linearly) but requires a good
    initial bracket.  Bisection is guaranteed to converge as long as the
    function changes sign over [xmin, xmax].

    Parameters
    ----------
    function_ : callable
        The function whose root is sought.
    xmin_, xmax_ : float
        Initial bracket.  ``xmin_ < xmax_`` is required.
    precision_ : float
        Convergence tolerance on |f(x)|.
    nmax_ : int
        Maximum number of iterations before stopping.
    """

    def __init__(self, function_, xmin_, xmax_, precision_, nmax_):
        self.__function = function_

        if not isinstance(xmin_, (int, float)):
            raise TypeError("'xmin' must be a real number")
        self.__xmin = float(xmin_)

        if not isinstance(xmax_, (int, float)):
            raise TypeError("'xmax' must be a real number")
        if xmax_ <= xmin_:
            raise ValueError("'xmax' must be greater than 'xmin'")
        self.__xmax = float(xmax_)

        if not isinstance(precision_, (int, float)) or precision_ <= 0.0:
            raise ValueError("'precision' must be a positive real number")
        self.__precision = float(precision_)

        if not isinstance(nmax_, int) or nmax_ <= 0:
            raise ValueError("'nmax' must be a positive integer")
        self.__nmax = nmax_

    def secant(self):
        """Find a root using the secant method.

        Returns
        -------
        tuple[float, float, int]
            ``(root, |f(root)|, iterations)``
        """
        xmin = self.__xmin
        xmax = self.__xmax
        n = 1

        f_xmin = self.__function(xmin)
        f_xmax = self.__function(xmax)
        denom = f_xmax - f_xmin
        xmid = xmax if denom == 0.0 else xmax - f_xmax * (xmax - xmin) / denom

        while abs(self.__function(xmax)) > self.__precision and n < self.__nmax:
            f_xmax = self.__function(xmax)
            f_xmin = self.__function(xmin)
            denom = f_xmax - f_xmin
            if denom == 0.0:
                break  # Secant line is horizontal; cannot progress.
            xmid = xmax - f_xmax * (xmax - xmin) / denom
            xmin, xmax = xmax, xmid
            n += 1

        return xmid, abs(self.__function(xmid)), n

    def bisection(self):
        """Find a root using the bisection method.

        The function must change sign over [xmin, xmax] for bisection to
        converge to a true root.

        Returns
        -------
        tuple[float, float, int]
            ``(root, |f(root)|, iterations)``
        """
        xmin = self.__xmin
        xmax = self.__xmax
        n = 1
        xmid = xmin + (xmax - xmin) / 2.0

        while abs(self.__function(xmid)) > self.__precision and n < self.__nmax:
            n += 1
            if self.__function(xmid) * self.__function(xmin) > 0:
                xmin = xmid
            else:
                xmax = xmid
            xmid = xmin + (xmax - xmin) / 2.0

        return xmid, abs(self.__function(xmid)), n
