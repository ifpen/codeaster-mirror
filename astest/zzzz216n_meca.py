# coding=utf-8
# --------------------------------------------------------------------
# Copyright (C) 1991 - 2026 - EDF - www.code-aster.org
# This file is part of code_aster.
#
# code_aster is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# code_aster is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with code_aster.  If not, see <http://www.gnu.org/licenses/>.
# --------------------------------------------------------------------

import math

from code_aster.Commands import *
from code_aster import CA


def coupled_mechanics(cpl, UNITE_MA):
    """Run mechanical coupling.

    Arguments:
        cpl (ExternalCoupling): Mechanical coupler
    """

    ################################################################################
    # setup the simulation
    ################################################################################
    # send signal 6 (abort) to produce a traceback

    test = CA.TestCase()

    CA.init("--test", comm=cpl.MPI.ASTER_COMM_WORLD, debug=False, ERREUR=_F(ERREUR_F="ABORT"))

    R1 = 0.01
    Lz = 0.001
    Vs = math.pi * R1 * R1 * Lz

    Ms = 0.02
    Ks = 3.16
    Cs = 0.005

    Rho_s = Ms / Vs
    E_s = 204000.0
    Nu_s = 0.3

    # DEPLACEMENTS INITAUX
    Depli_dx = 0.0
    Depli_dy = 0.0
    Depli_dz = 0.0

    # VITESSES INITIALES
    Vite_dx = 0.0
    Vite_dy = 0.05
    Vite_dz = 0.0

    mesh0 = LIRE_MAILLAGE(UNITE=UNITE_MA, FORMAT="MED", PARTITIONNEUR="PTSCOTCH")
    mesh = CREA_MAILLAGE(MAILLAGE=mesh0, CREA_POI1=_F(GROUP_NO="ORI", NOM_GROUP_MA="ORI"))

    mesh = MODI_MAILLAGE(reuse=mesh, MAILLAGE=mesh, ORIE_PEAU=_F(GROUP_MA_PEAU=("SFLUIDE",)))

    model = AFFE_MODELE(
        MAILLAGE=mesh,
        AFFE=(
            _F(MODELISATION="3D", PHENOMENE="MECANIQUE", TOUT="OUI"),
            _F(GROUP_MA=("ORI",), PHENOMENE="MECANIQUE", MODELISATION="DIS_T"),
        ),
    )

    carael = AFFE_CARA_ELEM(
        MODELE=model,
        DISCRET=(
            _F(GROUP_MA="ORI", CARA="K_T_D_N", VALE=(Ks, Ks, Ks)),
            _F(GROUP_MA="ORI", CARA="A_T_D_N", VALE=(Cs, Cs, Cs)),
            _F(GROUP_MA="ORI", CARA="M_T_D_N", VALE=0.0),
        ),
    )

    mater = DEFI_MATERIAU(ELAS=_F(E=E_s, NU=Nu_s, RHO=Rho_s))
    fieldmat = AFFE_MATERIAU(AFFE=_F(MATER=mater, TOUT="OUI"), MODELE=model)

    block = AFFE_CHAR_CINE(MECA_IMPO=_F(DZ=0.0, TOUT="OUI"), MODELE=model)

    init_depl = CREA_CHAMP(
        TYPE_CHAM="NOEU_DEPL_R",
        OPERATION="AFFE",
        MODELE=model,
        AFFE=_F(TOUT="OUI", NOM_CMP=("DX", "DY", "DZ"), VALE=(Depli_dx, Depli_dy, Depli_dz)),
    )

    init_vite = CREA_CHAMP(
        TYPE_CHAM="NOEU_DEPL_R",
        OPERATION="AFFE",
        MODELE=model,
        AFFE=_F(TOUT="OUI", NOM_CMP=("DX", "DY", "DZ"), VALE=(Vite_dx, Vite_dy, Vite_dz)),
    )

    init_acce = CREA_CHAMP(
        TYPE_CHAM="NOEU_DEPL_R",
        OPERATION="AFFE",
        MODELE=model,
        AFFE=_F(TOUT="OUI", NOM_CMP=("DX", "DY", "DZ"), VALE=(0.0, 0.0, 0.0)),
    )

    list_arch = DEFI_LIST_REEL(VALE=(0.0, 0.6, 1.0))

    ################################################################################
    # define one iteration
    ################################################################################

    class MechanicalSolver:
        """Class that allows to compute one iteration of the coupling.
           This class has to contains at least run() function.

        Attributes:
            result (NonLinearResult): result of the mechanical computation.
            evol_ther (ThermalResult) : evolution of the thermal field.
        """

        def __init__(self, cpl_meca):
            """cpl_meca (ExternalCoupling): coupler."""

            self.cpl = cpl_meca
            self.result = self._result_tmp = None

        def postprocessing_step(self, current_time, delta_t):
            """postprocessing: save only time steps in list_arch.

            Arguments:
                current_time (float): Current time.
                delta_t (float): Time step.
            """
            values = list_arch.getValues()
            crit = "ABSOLU"
            prec = 1e-8

            if self.result is None:
                # first step - create result
                self.result = CA.NonLinearResult()
                self.result.allocate(len(values))

                self.result.setModel(self._result_tmp.getModel(0), 0)
                self.result.setMaterialField(self._result_tmp.getMaterialField(0), 0)
                self.result.setElementaryCharacteristics(
                    self._result_tmp.getElementaryCharacteristics(0), 0
                )
                self.result.setListOfLoads(self._result_tmp.getListOfLoads(0), 0)

                for field in self._result_tmp.getFieldsNames():
                    self.result.setField(self._result_tmp.getField(field, 0), field, 0)

                # store time
                for i, time in enumerate(values):
                    self.result.setTime(time, i)

            if any(math.isclose(time, current_time, abs_tol=prec) for time in values):
                last_idx = self._result_tmp.getLastIndex()
                curr_idx = self.result.getIndexFromParameter("INST", current_time, crit, prec)
                assert curr_idx >= 0

                self.result.setModel(self._result_tmp.getModel(last_idx), curr_idx)
                self.result.setMaterialField(self._result_tmp.getMaterialField(last_idx), curr_idx)
                self.result.setElementaryCharacteristics(
                    self._result_tmp.getElementaryCharacteristics(last_idx), curr_idx
                )
                self.result.setListOfLoads(self._result_tmp.getListOfLoads(last_idx), curr_idx)

                for field in self._result_tmp.getFieldsNames():
                    self.result.setField(
                        self._result_tmp.getField(field, last_idx), field, curr_idx
                    )

        def run_iteration(self, i_iter, current_time, delta_t):
            """Execute one iteration.

            Arguments:
                i_iter (int): Iteration number if the current time_step.
                current_time (float): Current time.
                delta_t (float): Time step.
            """

            previous_time = current_time - delta_t

            fluid = self.cpl.import_fluidLoad(model, current_time)

            fluid_forces = AFFE_CHAR_MECA(MODELE=model, EVOL_CHAR=fluid)

            opts = {}

            if self._result_tmp:
                opts["ETAT_INIT"] = _F(EVOL_NOLI=self._result_tmp, INST=previous_time)
            else:
                opts["ETAT_INIT"] = _F(DEPL=init_depl, VITE=init_vite, ACCE=init_acce)

            self._result_tmp = DYNA_NON_LINE(
                MODELE=model,
                CARA_ELEM=carael,
                CHAM_MATER=fieldmat,
                COMPORTEMENT=_F(RELATION="ELAS"),
                EXCIT=(_F(CHARGE=block), _F(CHARGE=fluid_forces, TYPE_CHARGE="SUIV")),
                INCREMENT=_F(
                    LIST_INST=DEFI_LIST_REEL(VALE=(previous_time, current_time)),
                    INST_INIT=previous_time,
                ),
                SCHEMA_TEMPS=_F(FORMULATION="ACCELERATION", SCHEMA="NEWMARK"),
                CONVERGENCE=_F(RESI_GLOB_RELA=1e-8, ITER_GLOB_MAXI=6),
                **opts,
            )

            displ = self._result_tmp.getField("DEPL", self._result_tmp.getLastIndex())
            self.cpl.export_displacement(displ)

            velocity = self._result_tmp.getField("VITE", self._result_tmp.getLastIndex())
            self.cpl.export_velocity(velocity)

    ################################################################################
    # loop on time steps
    ################################################################################

    mech_solv = MechanicalSolver(cpl)

    cpl.setup(interface=(mesh, ["SFLUIDE"]))

    sucess = cpl.run(mech_solv)

    if not sucess:
        raise RuntimeError("Fail during coupling.")

    RESU = mech_solv.result

    TEST_RESU(
        RESU=(
            _F(
                RESULTAT=RESU,
                INST=1.0,
                NOM_CHAM="DEPL",
                NOM_CMP="DX",
                GROUP_NO="ORI",
                CRITERE="ABSOLU",
                VALE_CALC=0.0,
            ),
            _F(
                RESULTAT=RESU,
                INST=1.0,
                NOM_CHAM="DEPL",
                NOM_CMP="DY",
                GROUP_NO="ORI",
                VALE_CALC=0.0018376842264359386,
            ),
        )
    )

    test.assertEqual(RESU.getNumberOfIndexes(), 3)

    ##################################################
    ##############################
    # Finalize the coupled study
    ################################################################################
    cpl.finalize()

    FIN()
