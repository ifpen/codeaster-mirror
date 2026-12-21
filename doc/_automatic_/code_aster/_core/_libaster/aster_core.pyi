"""
Core functions of code_aster.

It gives access to the main objects for Fortran calls
(execution parameters, message logger) and informations about the execution.
'get_option' is added by 'register' as a shortcut to 'ExecutionParameter.get_option'.
        
"""
from __future__ import annotations
import typing
__all__: list[str] = ['MPI_Warn', 'get_mem_stat', 'register']
def MPI_Warn(value: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Communicate the execution status to the other processes (interface to ASMPI_WARN).
    
    Arguments:
        value (int): Status.
    """
def get_mem_stat(*args) -> tuple:
    """
    Return the values of memory parameters (interface to UTGTME).
    
    Arguments:
        *args (str): Names of the parameters (for example "VMPEAK", "CMAX_JV").
    
    Returns:
        tuple[tuple[float], int]: Values of the parameters and return code.
    """
def register(coreopts: typing.Any, msglog: typing.Any) -> None:
    """
    Register the global objects used from Fortran/libaster.
    
    Arguments:
        coreopts (ExecutionParameter): Execution parameters.
        msglog (MessageLog): Message logger.
    """
