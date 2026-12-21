"""
Operations on function objects.
"""
from __future__ import annotations
import numpy
import numpy.typing
import typing
__all__: list[str] = ['SPEC_OSCI']
def SPEC_OSCI(vale_x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], vale_y: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], l_freq: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], l_amor: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> numpy.typing.NDArray[numpy.float64]:
    """
    Compute the oscillator response spectrum (SPEC_OSCI operation of CALC_FONCTION).
    
    Arguments:
        vale_x (list[float]): Abscissas (time) of the accelerogram.
        vale_y (list[float]): Ordinates of the accelerogram.
        l_freq (list[float]): Frequencies.
        l_amor (list[float]): Damping ratios.
    
    Returns:
        numpy.ndarray: Spectrum of shape (len(l_amor), 3, len(l_freq)).
    """
