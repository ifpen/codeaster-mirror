# coding: utf-8

# Copyright (C) 1991 - 2026  EDF www.code-aster.org
#
# This file is part of Code_Aster.
#
# Code_Aster is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# Code_Aster is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with Code_Aster.  If not, see <http://www.gnu.org/licenses/>.


from ..Cata.Syntax import _F
from ..Helpers import adapt_for_mgis_behaviour
from ..Helpers.syntax_adapters import adapt_increment_init
from ..Messages import UTMESS
from ..Objects import (
    MechanicalDirichletBC,
    MechanicalLoadFunction,
    MechanicalLoadReal,
    ParallelMechanicalLoadFunction,
    ParallelMechanicalLoadReal,
    PhysicalProblem,
)
from ..Solvers import NonLinearOperator
from ..Utilities import force_list, print_stats, reset_stats


def _contact_check(model, CONTACT):
    """Add controls to prohibit unconverted features in contact"""
    if CONTACT:
        CONTACT = force_list(CONTACT)
        # currently max=1 in C_CONTACT
        if len(CONTACT) > 1 and model.getMesh().isParallel():
            raise TypeError("Only one CONTACT factor keyword is allowed with a ParallelMesh")
        contDefi = CONTACT[0]["DEFINITION"]
        for zone in contDefi.getContactZones():
            assert not zone.hasSmoothing
            assert zone.getPairingParameter().getDistanceFunction() is None
            assert zone.getPairingParameter().getElementaryCharacteristics() is None
        if contDefi.hasFriction:
            assert CONTACT[0]["ALGO_RESO_FROT"] == "NEWTON"


def _keywords_check(keywords):
    """Add controls to prohibit unconverted features."""

    if "EXCIT" in keywords:
        for load in keywords["EXCIT"]:
            if load["TYPE_CHARGE"] not in ("FIXE_CSTE", "DIDI"):
                raise RuntimeError("TYPE_CHARGE not supported")

    if "CONVERGENCE" in keywords:
        for key in keywords["CONVERGENCE"]:
            if key in ("RESI_COMP_RELA"):
                raise RuntimeError("unsupported value in CONVERGENCE: %s" % key)

    if keywords["METHODE"] not in ["NEWTON", "SNES", "RASPEN"]:
        raise RuntimeError("unsupported value in METHODE")

    # ASSE_CORN depends on the Newton iteration number (PITERAT, directed secant)
    for behav in force_list(keywords.get("COMPORTEMENT") or []):
        if behav["RELATION"] == "ASSE_CORN":
            raise RuntimeError("unsupported value in COMPORTEMENT: ASSE_CORN")

    # contact damping (AMOR_MECA) not computed for nonlinear behaviours
    if keywords.get("SCHEMA_TEMPS"):
        relations = [behav["RELATION"] for behav in force_list(keywords.get("COMPORTEMENT") or [])]
        for relation in ("CHOC_ENDO", "CHOC_ENDO_PENA"):
            if relation in relations:
                raise RuntimeError("unsupported value in COMPORTEMENT in dynamics: %s" % relation)
        # DIS_CONTACT: tangential damping integrated by the behaviour
        damping = {"DIS_CHOC": ("AMOR_NOR", "AMOR_TAN"), "DIS_CONTACT": ("AMOR_NOR",)}
        for relation, properties in damping.items():
            if relation in relations and _has_contact_damping(keywords["CHAM_MATER"], properties):
                raise RuntimeError(
                    "unsupported %s of %s in dynamics" % (" or ".join(properties), relation)
                )


def _has_contact_damping(mater_field, properties):
    """Tell if a material of the field defines a contact damping (DIS_CONTACT keyword).

    Arguments:
        mater_field (MaterialField): material field.
        properties (tuple(str)): names of the damping properties.

    Returns:
        bool: *True* if one of the properties is not zero.
    """
    for mater in mater_field.getVectorOfMaterial():
        if "DIS_CONTACT" not in mater.getMaterialNames():
            continue
        for prop in properties:
            try:
                if mater.getValueReal("DIS_CONTACT", prop) != 0.0:
                    return True
            except RuntimeError:
                pass
    return False


def meca_non_line_ops(self, **args):
    """Execute the command.

    Arguments:
        **args (dict): User's keywords.
    """
    UTMESS("A", "QUALITY1_2", valk="MECA_NON_LINE")
    reset_stats()

    args = _F(args)
    # for compatibility with STAT_NON_LINE syntax
    args.pop("TITRE", None)
    adapt_increment_init(args, "EVOL_NOLI")

    # Add controls to prohibit unconverted features
    _contact_check(args["MODELE"], args["CONTACT"])
    _keywords_check(args)
    adapt_for_mgis_behaviour(self, args)

    kwds = {
        "ARCHIVAGE": args["ARCHIVAGE"],
        "COMPORTEMENT": args["COMPORTEMENT"],
        "CONTACT": args["CONTACT"],
        "CONVERGENCE": args["CONVERGENCE"],
        "ETAT_INIT": args["ETAT_INIT"],
        "INFO": args["INFO"],
        "METHODE": args["METHODE"],
        "NEWTON": args["NEWTON"],
        "RECH_LINEAIRE": args["RECH_LINEAIRE"],
        "SOLVEUR": args["SOLVEUR"],
        "REUSE": args["reuse"],
        "INCREMENT": args["INCREMENT"],
        "SCHEMA_TEMPS": args.get("SCHEMA_TEMPS"),
        "OBSERVATION": args["OBSERVATION"],
    }
    if kwds["SOLVEUR"]["METHODE"] == "PETSC":
        if kwds["SOLVEUR"]["PRE_COND"] == "LDLT_SP":
            kwds["SOLVEUR"]["REAC_PRECOND"] = 0

    phys_pb = PhysicalProblem(args["MODELE"], args["CHAM_MATER"], args["CARA_ELEM"])

    # Add loads
    if args["EXCIT"]:
        for load in args["EXCIT"]:
            if isinstance(
                load["CHARGE"],
                (
                    MechanicalLoadFunction,
                    MechanicalLoadReal,
                    ParallelMechanicalLoadFunction,
                    ParallelMechanicalLoadReal,
                    MechanicalDirichletBC,
                ),
            ):
                phys_pb.addLoadFromDict(load)
            else:
                raise RuntimeError("Unknown load")

    operator = NonLinearOperator.factory(phys_pb, result=args.get("reuse"), **kwds)
    operator.run()

    print_stats()
    reset_stats()
    return operator.result
