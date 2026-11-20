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

# ___________________________________________________________________________
#
#           MODULE DE CALCUL POUR MACR_RECAL
# ___________________________________________________________________________

# MACR_RECAL is on the next deprecations list!
# aslint: disable=C4007

import copy
import os
import pprint
import re
from math import sqrt

import numpy as NP
from asrun.common.utils import find_command

from ...Messages import UTMESS
from . import reca_algo, reca_interp

include_pattern = "# -->INCLUDE<--"
debug = False


# -------------------------------------------------------------------------------
def find_parameter(content, param):
    """
    Supprime les parametres du fichier de commande
    """
    re_start = re.compile("^ *%s *=" % re.escape(param), re.M)
    l = []
    for line in content.split("\n"):
        mat_start = re_start.search(line)
        if mat_start is None:
            l.append(line)
    return "\n".join(l)


# -------------------------------------------------------------------------------
def Affiche_Param(para, val):
    """Affiche les parametres"""
    t = []
    for p, v in zip(para, val):
        t.append("     %s : %s" % (p.ljust(9), v))
    return "\n".join(t)


# -------------------------------------------------------------------------------
def make_include_files(UNITE_INCLUDE, calcul, parametres):
    """Module permettant de generer les fichiers a inclure (mode INCLUSION)"""
    # ----------------------------------------------------------------------------
    # Preparation des fichiers
    # ----------------------------------------------------------------------------
    liste_reponses = []
    for reponse in [x[0] for x in calcul]:
        if reponse not in liste_reponses:
            liste_reponses.append(reponse)

    try:
        old = "fort.%s" % UNITE_INCLUDE
        pre = "fort.%s.pre" % UNITE_INCLUDE
        new = "fort.%s.new" % UNITE_INCLUDE

        # Lecture du fichier
        f = open(old, "r")
        newtxt = f.read()
        f.close()

        # On retire la commande DEBUT
        pos, endpos = find_command(newtxt, "DEBUT")
        if endpos != -1:
            newtxt = newtxt[endpos + 1 :]
        if newtxt[0] == ";":
            newtxt = newtxt[1:]  # Bug dans find_command si la commande se termine par un ";"

        # On retire les parametres
        list_params = [x[0] for x in parametres]
        for param in list_params:
            newtxt = find_parameter(newtxt, param)

        # Isole la partie a inclure si elle est specifiee
        n = newtxt.find(include_pattern)
        pretxt = None
        if n != -1:
            pretxt = newtxt[:n]
            pretxt = "# -*- coding: iso-8859-1 -*-\n" + pretxt
            # Ecriture du nouveau fichier
            fw = open(pre, "w")
            fw.write(pretxt)
            fw.close()
            newtxt = newtxt[n + len(include_pattern) :]

        # Retire la commande FIN
        pos, endpos = find_command(newtxt, "FIN")
        if pos != -1:
            newtxt = newtxt[:pos]

        # Ajoute un global pour ramener les courbes dans l'espace Aster
        newtxt = "global %s\n" % ",".join(liste_reponses) + newtxt

        # Ajoute un encodage pour eviter les erreurs dues aux accents (ssna110a par exemple)
        newtxt = "# -*- coding: iso-8859-1 -*-\n" + newtxt

        # Ecriture du nouveau fichier
        fw = open(new, "w")
        fw.write(newtxt)
        fw.close()
    except Exception as e:
        raise e

    return


# --------------------------------------------------------------------------------------------------
def table2numpy(tab_lue, list_para, reponses, i):
    """Extraction des resultats depuis la table Aster"""
    try:
        nb_val = len(tab_lue[list_para[0]])
        F = NP.zeros((nb_val, 2))
        for k in range(nb_val):
            F[k][0] = tab_lue[str(reponses[i][1])][k]
            F[k][1] = tab_lue[str(reponses[i][2])][k]
    except Exception as err:
        UTMESS("F", "RECAL0_24", valk=str(err))
    return F


# --------------------------------------------------------------------------------------------------
# --------------------------------------------------------------------------------------------------
class CALCULS_ASTER:
    """
    Classe gérant les calculs Aster (par include)
    """

    # ---------------------------------------------------------------------------
    def __init__(
        self,
        # MACR_RECAL inputs are optional here (if passed to self.run methods)
        parametres=None,
        calcul=None,
        experience=None,
        jdc=None,
    ):
        self.parametres = parametres
        self.calcul = calcul
        self.experience = experience
        self.UNITE_ESCL = None
        self.UNITE_INCLUDE = None

        self.jdc = jdc

        self.list_params = [x[0] for x in parametres]
        self.list_params.sort()

        # Valable uniquement pour le mode INCLUDE
        self.pre = None
        self.pretxt = None
        self.new = None
        self.newtxt = None

    # ---------------------------------------------------------------------------------------------------------
    # ---------------------------------------------------------------------------------------------------------
    def run(
        self,
        # Current estimation
        X0,
        dX=None,
        # General
        info=None,
        # MACR_RECAL inputs
        parametres=None,
        calcul=None,
        experience=None,
    ):
        # Current estimation
        self.X0 = X0
        self.dX = dX

        # General
        self.info = info

        # MACR_RECAL inputs
        if parametres:
            self.parametres = parametres
        if calcul:
            self.calcul = calcul
        if experience:
            self.experience = experience

        parametres = self.parametres
        calcul = self.calcul
        experience = self.experience

        list_params = self.list_params

        if dX:
            CalcGradient = True
        else:
            CalcGradient = False
        self.CalcGradient = CalcGradient

        self.list_diag = []

        # Pour le moment on conserve un seul fichier
        self.UNITE_INCLUDE = self.UNITE_ESCL

        # ----------------------------------------------------------------------------
        # Liste de tous les jeux de parametres (initial + differences finies)
        # ----------------------------------------------------------------------------
        list_val = []

        # Dictionnaire des parametres du point courant
        dic = dict(list(zip(list_params, X0)))
        list_val.append(dic)

        # Calcul du gradient (perturbations des differences finies)
        if CalcGradient:
            UTMESS("I", "RECAL0_16")
            # Dictionnaires des parametres des calculs esclaves
            for n in range(1, len(dX) + 1):
                l = [0] * len(dX)
                l[n - 1] = dX[n - 1]
                #               X = [ X0[i] * (1+l[i]) for i in range(len(dX)) ]
                X = []
                for i in range(len(dX)):
                    new_Xi = X0[i] * (1 + l[i])
                    if new_Xi > self.parametres[i][3]:
                        valk = (
                            self.parametres[i][0],
                            new_Xi,
                            self.parametres[i][2],
                            self.parametres[i][3],
                            l[i],
                        )
                        UTMESS("I", "RECAL0_75", valk=valk)
                    # new_Xi = X0[i] * (1-l[i])  # diff finie a gauche marche pas fort
                    X.append(new_Xi)
                # print 'X=', X
                dic = dict(list(zip(list_params, X)))
                list_val.append(dic)

        # ----------------------------------------------------------------------------
        # Lancement par INCLUDE
        # ----------------------------------------------------------------------------
        UTMESS("I", "RECAL0_29", valk="INCLUSION")
        fonctionnelle, gradient = self.run_include(list_val)

        # ----------------------------------------------------------------------------
        # Sortie
        # ----------------------------------------------------------------------------
        return fonctionnelle, gradient

    # ---------------------------------------------------------------------------------------------------------
    # ---------------------------------------------------------------------------------------------------------
    def run_include(self, list_val):
        """Module permettant de lancer N+1 calculs via un mecanisme d'include"""
        list_params = self.list_params
        calcul = self.calcul
        reponses = self.calcul

        # AA : marche pas car on peut oublier des courbes, tant pis on refait des extract en trop..
        #      liste_reponses = []
        #      for reponse in [ x[0] for x in calcul ]:
        #          if not reponse in liste_reponses: liste_reponses.append(reponse)

        liste_reponses = [x[0] for x in calcul]

        # ----------------------------------------------------------------------------
        # Boucle sur les N+1 calculs
        # ----------------------------------------------------------------------------
        Lcalc = []
        for i in range(len(list_val)):
            params = list_val[i]

            # ----------------------------------------------------------------------------
            # Affectation des valeurs des parametres
            # ----------------------------------------------------------------------------
            for nompara in list_params:
                valpara = params[nompara]
                #  YOUN__ = X0[0], DSDE__ = X0[1], ...
                locals()[nompara] = valpara

            # ----------------------------------------------------------------------------
            # Affichage des parametres du calcul courant
            # ----------------------------------------------------------------------------
            tpara = Affiche_Param(list_params, [params[x] for x in list_params])
            if i == 0:
                UTMESS("I", "RECAL0_67", valk=tpara)
            else:
                UTMESS("I", "RECAL0_68", valk=(tpara, list_params[i - 1]))

            # ----------------------------------------------------------------------------
            # Lancement du calcul (par un include)
            # ----------------------------------------------------------------------------
            new = "fort.%s.new" % self.UNITE_INCLUDE
            ctxt = {}
            code = "\nfrom code_aster.Commands import *\nfrom math import *\n"
            with open(new) as fcom:
                code += fcom.read()
            try:
                exec(code, ctxt, locals())
            except Exception as e:
                UTMESS("F", "RECAL0_85", valk=str(e))

            # ----------------------------------------------------------------------------
            # On considere que le job est OK s'il ne s'est pas plante dans le except precedent..
            # ----------------------------------------------------------------------------
            self.list_diag.append("OK")

            # ----------------------------------------------------------------------------
            # Extraction des tables
            # ----------------------------------------------------------------------------
            Lrep = []
            for i in range(len(liste_reponses)):
                reponse = liste_reponses[i]
                VEXTR___ = ctxt[reponse].EXTR_TABLE()
                list_para = VEXTR___.para
                tab_lue = VEXTR___.values()
                F = table2numpy(tab_lue, list_para, reponses, i)
                Lrep.append(F)

            Lcalc.append(Lrep)

        # ----------------------------------------------------------------------------
        # Calcul de la fonctionnelle et du gradient
        # ----------------------------------------------------------------------------
        if debug:
            print("AA4/Lcalc=", Lcalc)
        fonctionnelle, gradient = self.calc2fonc_gradient(Lcalc)

        # ----------------------------------------------------------------------------
        # Save all calculated responses
        self.Lcalc = Lcalc
        # ----------------------------------------------------------------------------

        return fonctionnelle, gradient

    # ---------------------------------------------------------------------------------------------------------
    # ---------------------------------------------------------------------------
    def calc2fonc_gradient(self, Lcalc):
        """Calculs de la fonctionnelle et du gradient a partir des tables calculees"""

        # print "AA1/Lcalc=", Lcalc

        info = self.info
        CalcGradient = self.CalcGradient

        # ----------------------------------------------------------------------------
        # Recuperation des tables calculees
        # ----------------------------------------------------------------------------
        seq_FX = []
        seq_FY = []
        seq_DIMS = []
        lst_iter = []
        for i in range(len(Lcalc)):
            tbl = Lcalc[i]
            FX = []
            FY = []
            ldims = []
            for array in tbl:
                FX.extend([x[0] for x in array])
                FY.extend([x[1] for x in array])
                ldims.append(len(array))
            # Agregation des resultats
            seq_FX.append(FX)
            seq_FY.append(FY)
            seq_DIMS.append(ldims)
            lst_iter.append(i)

        # ----------------------------------------------------------------------------
        # Fonctionnelle
        # ----------------------------------------------------------------------------
        # Calcul maitre (point X0)
        idx0 = lst_iter.index(0)  # index (les calculs arrivent-ils dans le desordre?)
        FY_X0 = seq_FY[idx0]
        fonctionnelle = FY_X0

        # ----------------------------------------------------------------------------
        # Procedure d'assemblage du gradient (une liste de liste)
        # ----------------------------------------------------------------------------
        gradient = []
        if CalcGradient:
            for n in range(len(lst_iter))[1:]:
                idx = lst_iter.index(n)
                FY = seq_FY[idx]
                col = [(y - x) for x, y in zip(FY, FY_X0)]
                gradient.append(col)
                # print 'Calcul numero: %s - Diagnostic: %s' % (n, self.list_diag[idx])
                if info and info >= 1:
                    UTMESS("I", "RECAL0_74", valk=(str(n), self.list_diag[idx]))

        # ----------------------------------------------------------------------------
        # Affichages
        # ----------------------------------------------------------------------------
        if info and info >= 2:
            UTMESS("I", "RECAL0_72", valk=str(fonctionnelle))
            if CalcGradient:
                UTMESS("I", "RECAL0_73")
                pprint.pprint(gradient)

        return fonctionnelle, gradient


# --------------------------------------------------------------------------------------------------
# --------------------------------------------------------------------------------------------------
class CALC_ERROR:
    """
    Classe gérant l'erreur par rapport aux donnees experimentales, la matrice des sensibilites
    """

    # ---------------------------------------------------------------------------
    def __init__(
        self, experience, X0, calcul, poids=None, objective_type="vector", info=0, unite_resu=None
    ):
        if poids is None:
            poids = NP.ones(len(experience))
        self.experience = experience
        self.X0 = X0
        self.calcul = calcul
        self.poids = poids
        self.objective_type = objective_type
        self.INFO = info
        self.unite_resu = unite_resu

        self.test_convergence = reca_algo.test_convergence
        self.calcul_gradient = reca_algo.calcul_gradient
        self.Simul = reca_interp.Sim_exp(self.experience, self.poids)
        self.Dim = reca_algo.Dimension(copy.copy(self.X0))
        self.F = None
        self.L_J_init = None
        self.L_J = None
        self.J_init = None
        self.J = None
        self.L_init = None
        self.erreur = None
        self.norme = None
        self.A = None
        self.A_nodim = None
        self.norme_A_ = None
        self.norme_A_nodim = None

        if info >= 3:
            self.debug = True
        else:
            self.debug = False
        if debug:
            self.debug = True

    # ---------------------------------------------------------------------------
    def CalcError(self, Lcalc):
        self.F = Lcalc[0]
        if self.L_init is None:
            self.L_init = copy.copy(self.F)

        self.L_J, self.erreur = self.Simul.multi_interpole(self.F, self.calcul)
        if self.L_J_init is None:
            self.L_J_init = copy.copy(self.L_J)

        self.J = self.Simul.norme_J(copy.copy(self.L_J_init), copy.copy(self.L_J))
        if self.J_init is None:
            self.J_init = copy.copy(self.J)

        # norme de l'erreur
        self.norme = NP.sum([x**2 for x in self.erreur])

        if self.debug:
            print("AA1/F=", self.F)
            print("AA1/calcul=", self.calcul)
            print("AA1/L_J=", self.L_J)
            print("AA1/erreur=", self.erreur)
            print("AA1/L_J_init=", self.L_J_init)
            print("AA1/J=", self.J)
            print("AA1/norme de l'erreur=", self.norme)
            print("AA1/norme de J (fonctionnelle)=", str(self.J))

        if self.INFO >= 1:
            UTMESS("I", "RECAL0_30")

        if self.objective_type == "vector":
            if self.INFO >= 1:
                UTMESS("I", "RECAL0_35", valr=self.norme)
            return self.erreur
        else:
            if self.INFO >= 1:
                UTMESS("I", "RECAL0_36", valr=self.norme)
            return self.norme

    # ---------------------------------------------------------------------------
    def CalcSensibilityMatrix(self, Lcalc, val, dX=None, pas=None):
        """
        Calcul de F(X0) et de tous les F(X0+h)
        Formation de la matrice des sensibilites A
        """

        if not dX and not pas:
            raise Exception("Need 'dX' or 'pas' parameter.")
        if dX and pas:
            raise Exception("Need 'dX' or 'pas' parameter, not both.")
        if pas:
            dX = len(val) * [pas]
        if len(dX) != len(val):
            raise Exception(
                "Error : 'dX' and 'val' parameters aren't compatible (lenght are not equal).\ndX = %s\nval = %s"
                % (dx, val)
            )

        reponses = self.calcul
        resu_exp = self.experience
        len_para = len(val)  # initialement len(self.para)

        # Erreur de l'interpolation de F_interp : valeur de F interpolée sur les valeurs experimentales
        F = Lcalc[0]
        F_interp = self.Simul.multi_interpole_sensib(
            F, reponses
        )  # F_interp est une liste contenant des tab num des reponses interpolés

        # Creation de la liste des matrices de sensibilités
        L_A = []
        for i in range(len(reponses)):
            L_A.append(NP.zeros((len(resu_exp[i]), len(val))))

        for k in range(len(val)):  # pour une colone de A (dim = nb parametres)
            F_perturbe = Lcalc[k + 1]

            # Erreur de l'interpolation de F_perturb : valeur de F (perturbée) interpolée sur les valeurs experimentales
            F_perturbe_interp = self.Simul.multi_interpole_sensib(F_perturbe, reponses)

            # Calcul de L_A (matrice sensibilité des erreurs sur F interpolée)
            h = val[k] * dX[k]
            for j in range(len(reponses)):
                for i in range(len(resu_exp[j])):
                    if NP.all(h != 0.0):
                        L_A[j][i, k] = -1 * (F_interp[j][i] - F_perturbe_interp[j][i]) / h
                    else:
                        if self.unite_resu:
                            fic = open(os.getcwd() + "/fort." + str(unite_resu), "a")
                            fic.write(
                                "\n Probleme de division par zéro dans le calcul de la matrice de sensiblité"
                            )
                            fic.write(
                                "\n Le parametre "
                                + para[k]
                                + "est nul ou plus petit que la précision machine"
                            )
                            fic.close()
                        UTMESS("F", "RECAL0_45", valk=para[k])
                        return

        # On construit la matrice de sensiblité sous forme d'un tab num
        dim = []
        for i in range(len(L_A)):
            dim.append(len(L_A[i]))
        dim_totale = NP.sum(dim)
        a = 0
        self.A_nodim = NP.zeros((dim_totale, len(val)))
        for n in range(len(L_A)):
            for k in range(len(val)):
                for i in range(dim[n]):
                    self.A_nodim[i + a][k] = L_A[n][i, k]
            a = dim[n]

        del L_A

        self.A = self.Dim.adim_sensi(copy.copy(self.A_nodim))

        # Si on n'est pas encore passe par CalcError...
        if self.erreur is None:
            self.erreur = self.CalcError(Lcalc)
        self.gradient_init = self.calcul_gradient(
            self.A, self.erreur
        )  # utile pour le test de convergence, on prend les valeurs dimensionnées
        self.residu = self.test_convergence(
            self.gradient_init, self.erreur, self.A, NP.zeros(len(self.gradient_init))
        )

        if self.debug:
            print("AA1/erreur=", self.erreur)
            print("AA1/residu=", self.residu)
            print("AA1/A_nodim=", self.A_nodim)
            print("AA1/A=", self.A)

        if self.objective_type == "vector":
            return self.erreur, self.residu, self.A_nodim, self.A
        else:
            # norme de l'erreur
            self.norme = NP.dot(self.erreur, self.erreur) ** 0.5
            self.norme_A_nodim = NP.zeros((1, len_para))
            self.norme_A = NP.zeros((1, len_para))
            for c in range(len(self.A[0, :])):
                norme_A_nodim = 0
                norme_A = 0
                for l in range(len(self.A[:, 0])):
                    norme_A_nodim += self.A_nodim[l, c] * self.A_nodim[l, c]
                    norme_A += self.A[l, c] * self.A[l, c]
                self.norme_A_nodim[0, c] = sqrt(norme_A_nodim)
                self.norme_A[0, c] = sqrt(norme_A)
            if self.debug:
                print("AA1/norme_A_nodim=", self.norme_A_nodim)
                print("AA1/norme_A=", self.norme_A)
            return self.erreur, self.residu, self.norme_A_nodim, self.norme_A
