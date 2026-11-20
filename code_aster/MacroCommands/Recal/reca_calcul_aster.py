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


debug = False

import math
import sys

import numpy as NP

from ...Messages import UTMESS
from .recal import CALC_ERROR, CALCULS_ASTER, Affiche_Param


# ------------------------------------------------------------------------
class CALCUL_ASTER:
    def __init__(
        self,
        jdc,
        METHODE,
        UNITE_ESCL,
        UNITE_RESU,
        para,
        reponses,
        PARA_DIFF_FINI=1.0e-3,
        vector_output=True,
        GRADIENT=None,
        INFO=0,
    ):
        self.METHODE = METHODE
        self.UNITE_ESCL = UNITE_ESCL
        self.UNITE_RESU = UNITE_RESU
        self.para = para
        self.reponses = reponses
        self.PARA_DIFF_FINI = PARA_DIFF_FINI
        self.vector_output = vector_output

        self.INFO = INFO

        # Optionnels
        self.UNITE_GRAPHIQUE = None

        self.GRADIENT = GRADIENT

        # Variables calculees
        self.evaluation_fonction = 0

        # Initialisation
        self.reset()

        # JDC
        self.jdc = jdc

    # ------------------------------------------------------------------------
    def reset(self):
        self.Lcalc = None
        self.erreur = None
        self.residu = None
        self.norme = None
        self.A_nodim = None
        self.A = None
        self.norme_A_nodim = None
        self.norme_A = None
        self.L = None

    #      self.L_J_init              = None

    # ------------------------------------------------------------------------
    def calcul_Aster(self, val, dX=None):
        # ----------------------------------------------------------------------------
        # Commun
        # ---------------------------------------------------------------------
        self.val = val
        info = self.INFO

        # MACR_RECAL inputs
        parametres = self.LIST_PARA
        calcul = self.RESU_CALC
        experience = self.RESU_EXP

        # Current estimation
        X0 = val

        # Objet Calcul
        C = CALCULS_ASTER(
            # MACR_RECAL inputs
            parametres=parametres,
            calcul=calcul,
            experience=experience,
            jdc=self.jdc,
        )
        C.UNITE_ESCL = self.UNITE_ESCL

        # Lancement des calculs (par un include)
        fonctionnelle, gradient = C.run(
            # Current estimation
            X0,
            dX,
            # General
            info,
        )

        # ----------------------------------------------------------------------------
        # Sortie
        # ---------------------------------------------------------------------
        if dX:
            self.evaluation_fonction += 1 + len(dX)
        else:
            self.evaluation_fonction += 1

        self.Lcalc = C.Lcalc

        if not dX:
            return self.Lcalc[0], {}
        else:
            return fonctionnelle, gradient

    # ------------------------------------------------------------------------
    def Affiche_Param(self, val):
        """Affiche les parametres"""
        return Affiche_Param(self.para, val)

    # ------------------------------------------------------------------------
    def calcul_F(self, val):
        """
        Calcul de F
        """
        UTMESS("I", "RECAL0_25", valk=self.Affiche_Param(val))

        # Reset les variables deja calculees par les calculs precedents
        self.reset()

        # Calcul pour le jeu de parametre val
        fonctionnelle, gradient = self.calcul_Aster(val, dX=None)

        # Calcul de l'erreur par rapport aux donnees experimentale
        E = CALC_ERROR(
            experience=self.RESU_EXP,
            X0=val,
            calcul=self.RESU_CALC,
            poids=self.Simul.poids,
            objective_type="vector",
            info=self.INFO,
        )
        self.erreur = E.CalcError(self.Lcalc)

        # norme de l'erreur
        self.norme = NP.sum([x**2 for x in self.erreur])

        if debug:
            print("self.reponses=", self.reponses)
            print("F=", E.F)
            print("L_J=", E.L_J)
            print("L_J_init=", E.L_J_init)
            print("J=", E.J)
            print("erreur=", self.erreur)
            print("norme de l'erreur=", self.norme)
            print("norme de J (fonctionnelle)=", str(E.J))

        if self.INFO >= 2:
            UTMESS("I", "RECAL0_30")
            if self.evaluation_fonction > 1:
                UTMESS("I", "RECAL0_39", valk=str(self.evaluation_fonction))

        if self.vector_output:
            if self.INFO >= 2:
                UTMESS("I", "RECAL0_35", valr=self.norme)
            return self.erreur
        else:
            if self.INFO >= 2:
                UTMESS("I", "RECAL0_36", valr=self.norme)
            return self.norme

    # ------------------------------------------------------------------------
    def calcul_F2(self, val):
        """
        Calcul de F (et de G) mais renvoit juste la fonctionnelle
        Sert pour les algorithmes qui veulent une fonction ou F, une fonction pour G mais qu'on veut pouvoir tout calculer en distibue
        """
        a, b, c, d = self.calcul_FG(val)
        if self.vector_output:
            return self.erreur
        else:
            return self.norme

    # ------------------------------------------------------------------------
    def verif_borne_gradient(self, val, dX):
        """
        Verification que les parametres perturbes sont bien dans l'intervalle defini par l'utilisateur
        Sinon, on colle le parametre a la borne
        """
        print(self.para)
        print(self.LIST_PARA)
        for i in range(len(val)):
            print(i, val[i], dX[i])
            # min
        sys.exit()

    # ------------------------------------------------------------------------
    def calcul_FG(self, val):
        """
        Calcul de F et de G
        """
        UTMESS("I", "RECAL0_26", valk=self.Affiche_Param(val))

        # Reset les variables deja calculees par les calculs precedents
        self.reset()

        # Calcul pour le jeu de parametres val
        dX = len(val) * [self.PARA_DIFF_FINI]
        fonctionnelle, gradient = self.calcul_Aster(val, dX)

        # Calcul de l'erreur par rapport aux donnees experimentale
        E = CALC_ERROR(
            experience=self.RESU_EXP,
            X0=val,
            calcul=self.RESU_CALC,
            poids=self.Simul.poids,
            objective_type="vector",
            info=self.INFO,
        )

        self.erreur, self.residu, self.A_nodim, self.A = E.CalcSensibilityMatrix(
            Lcalc=self.Lcalc, val=val, dX=None, pas=self.PARA_DIFF_FINI
        )

        if debug:
            print("A_nodim=", self.A_nodim)
            print("self.A=", self.A)
            print("self.erreur=", self.erreur)
            print("self.residu=", self.residu)
            print("self.vector_output=", self.vector_output)

        if self.vector_output:
            return self.erreur, self.residu, self.A_nodim, self.A
        else:
            # norme de l'erreur
            self.norme = NP.dot(self.erreur, self.erreur) ** 0.5
            self.norme_A_nodim = NP.zeros((1, len(self.para)))
            self.norme_A = NP.zeros((1, len(self.para)))
            for c in range(len(self.A[0, :])):
                norme_A_nodim = 0
                norme_A = 0
                for l in range(len(self.A[:, 0])):
                    norme_A_nodim += self.A_nodim[l, c] * self.A_nodim[l, c]
                    norme_A += self.A[l, c] * self.A[l, c]
                self.norme_A_nodim[0, c] = math.sqrt(norme_A_nodim)
                self.norme_A[0, c] = math.sqrt(norme_A)
            return self.norme, self.residu, self.norme_A_nodim, self.norme_A

    # ------------------------------------------------------------------------
    def calcul_G(self, val):
        """
        Calcul de G
        """
        UTMESS("I", "RECAL0_27", valk=self.Affiche_Param(val))

        # Si le calcul Aster (et ses derivees) est deja effectue pour val on ne
        # le refait pas
        if not ((self.val == val) and (self.A is not None)):
            self.erreur, self.residu, self.A_nodim, self.A = self.calcul_FG(val)
        return NP.dot(NP.transpose(self.A), self.erreur)
