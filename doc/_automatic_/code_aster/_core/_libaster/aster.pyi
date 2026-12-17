"""
Interface to some Fortran subroutines.
"""
from __future__ import annotations
import collections.abc
import typing
__all__: list[str] = ['affiche', 'argv', 'fclose', 'get_nom_concept_unique', 'getcolljev', 'getvectjev', 'gmardm', 'impers', 'jeveux_exists', 'jeveux_getattr', 'jeveux_getobjects', 'mdnoch', 'mdnoma', 'postkutil', 'rcvale', 'ulopen']
def affiche(nomfic: str, texte: str) -> None:
    """
    Print a text on a logical unit (interface to AFFICH).
    
    Arguments:
        nomfic (str): Name of the logical unit ("MESSAGE", "RESULTAT"...).
        texte (str): Text to be printed.
    """
def argv(*args) -> None:
    """
    Deprecated, does nothing.
    """
def fclose(iunit: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Close a logical unit (interface to FCLOSE).
    
    Arguments:
        iunit (int): Logical unit number.
    """
def get_nom_concept_unique(type: str) -> str:
    """
    Return a unique name for a new result (interface to GCNCON).
    
    Arguments:
        type (str): Type of name ('_' for a temporary object, '.' otherwise).
    
    Returns:
        str: New name, empty if jeveux is not started.
    """
def getcolljev(nomsd: str) -> dict:
    """
    Return the content of a jeveux collection.
    
    Arguments:
        nomsd (str): Name of the jeveux collection.
    
    Returns:
        dict: Content of each object of the collection, indexed by name or number.
    """
def getvectjev(nomsd: str, ishf: typing.SupportsInt | typing.SupportsIndex = 0, ilng: typing.SupportsInt | typing.SupportsIndex = 0) -> typing.Any:
    """
    Return the content of a jeveux vector.
    
    Arguments:
        nomsd (str): Name of the jeveux object.
        ishf (int): Shift, number of values to be skipped.
        ilng (int): Number of values to be returned (0 means all).
    
    Returns:
        tuple: Values of the object or None if it does not exist.
    """
def gmardm(nomgrm: str, modele: str) -> int:
    """
    Check that a group of cells belongs to the boundary of a model (interface to GMARDM).
    
    Arguments:
        nomgrm (str): Name of the group of cells.
        modele (str): Name of the model.
    
    Returns:
        int: Return code.
    """
def impers() -> None:
    """
    Print the summary of the timers (interface to IMPERS).
    """
def jeveux_exists(nomobj: str) -> bool:
    """
    Tell if a jeveux object exists (interface to JEEXIN).
    
    Arguments:
        nomobj (str): Name of the jeveux object.
    
    Returns:
        bool: True if the object exists.
    """
def jeveux_getattr(nomobj: str, attr: str) -> tuple:
    """
    Return an attribute of a jeveux object (interface to JELIRA).
    
    Arguments:
        nomobj (str): Name of the jeveux object.
        attr (str): Name of the attribute.
    
    Returns:
        tuple[int, str]: Integer and string values of the attribute.
    """
def jeveux_getobjects(base: str) -> list[str]:
    """
    Return the names of the objects of a jeveux database.
    
    Arguments:
        base (str): Name of the database ("G" or "V").
    
    Returns:
        list[str]: Names of the objects.
    """
def mdnoch(ilresu: typing.SupportsInt | typing.SupportsIndex, noresu: str, nomsym: str, nopase: str) -> str:
    """
    Return the MED name of a field (interface to MDNOCH).
    
    Arguments:
        ilresu (int): 1 if the field belongs to a result, 0 otherwise.
        noresu (str): Name of the result or field.
        nomsym (str): Symbolic name of the field.
        nopase (str): Name of the sensitive parameter.
    
    Returns:
        str: MED name of the field.
    """
def mdnoma(nomast: str) -> str:
    """
    Return the MED name of a mesh (interface to MDNOMA).
    
    Arguments:
        nomast (str): Name of the mesh.
    
    Returns:
        str: MED name of the mesh.
    """
def postkutil(imater: typing.SupportsInt | typing.SupportsIndex, nomres: str, nomfis: str) -> tuple:
    """
    Return the material and modelisation for POST_K* (interface to POSTKUTIL).
    
    Arguments:
        imater (int): 1 to search a material, 0 otherwise.
        nomres (str): Name of a result.
        nomfis (str): Name of a crack (sd_fond_fiss or sd_fiss_xfem).
    
    Returns:
        tuple[str, str]: Name of the material and modelisation ("3D", "AXIS", "D_PLAN", "C_PLAN").
    """
def rcvale(nommat: str, phenom: str, nompar: collections.abc.Sequence[str], valpar: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], nomres: collections.abc.Sequence[str], stop: typing.SupportsInt | typing.SupportsIndex) -> tuple:
    """
    Return the values of material properties (interface to RCVALE).
    
    The arguments are not checked here (see 'Material.RCVALE').
    
    Arguments:
        nommat (str): Name of the material.
        phenom (str): Name of the behaviour.
        nompar (list[str]): Names of the parameters.
        valpar (list[float]): Values of the parameters.
        nomres (list[str]): Names of the properties.
        stop (int): Stop (1) or not (0) if a property is not found.
    
    Returns:
        tuple[tuple[float], tuple[int]]: Values and return codes of the properties.
    """
def ulopen(fichie: str, name: str, acces: str, autor: str, iunit: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Associate a logical unit to a file (interface to ULOPEN).
    
    Arguments:
        fichie (str): Path of the file.
        name (str): Name of the file.
        acces (str): Access mode.
        autor (str): Authorize the reopening ('O' or 'N').
        iunit (int): Logical unit number.
    """
