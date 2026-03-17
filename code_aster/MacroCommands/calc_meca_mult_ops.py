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

from ..CodeCommands import (
    DEFI_LIST_INST,
    AFFE_MATERIAU,
    ASSE_MATRICE,
    ASSE_VECTEUR,
    CALC_CHAMP,
    CALC_MATR_ELEM,
    CALC_VECT_ELEM,
    CREA_RESU,
    FACTORISER,
    NUME_DDL,
    CALC_CHAR_CINE,
    RESOUDRE,
)
from ..Cata.Syntax import _F
from ..Objects import ElasticResultDict, ThermalResultDict


import pdb


def adapt_syntax(keywords):

    new_cas_charge = list()

    for cas in keywords["CAS_CHARGE"]:
        if isinstance(cas["EVOL_THER"], ThermalResultDict):
            for key in cas["EVOL_THER"].keys():
                dfkw = {
                    "EVOL_THER": cas["EVOL_THER"][key],
                    "VALE_REF": cas["VALE_REF"],
                    "NOM_CAS": key,
                    "CHARGE": cas["CHARGE"],
                    "LIST_INST": cas["LIST_INST"],
                }
                new_cas_charge.append(dfkw)

            # test nom cas
        else:
            new_cas_charge.append(cas)
            # test nom cas

    keywords["CAS_CHARGE"] = new_cas_charge

    return keywords


def get_list_inst(champ):
    """
    Fonction récupérant la liste des instants contenus dans le champ variable de commande
    argument : le champ variable de commande
    sortie : liste contenant les instants
    """

    liste_instant = [champ.getTime(index) for index in champ.getIndexes()]

    return liste_instant


def somme_in_dict(dic, keys):
    """
    Somme les concepts associés aux clés données
    en ignorant celles qui n'ont pas été définies.
    """
    somme = None

    for key in keys:
        if key in dic:
            if somme is None:
                somme = dic[key]
            else:
                somme = somme + dic[key]

    return somme


def calc_meca_mult_ops(self, **args):
    """
    macro CALC_MECA_MULT
    """
    args = adapt_syntax(_F(args))

    MODELE = args.get("MODELE")
    CARA_ELEM = args.get("CARA_ELEM")
    CHAM_MATER = args.get("CHAM_MATER")
    EVOL_THER_GLOBAL = args.get("EVOL_THER_GLOBAL")
    VALE_REF_GLOBAL = args.get("VALE_REF_GLOBAL")
    CHAR_MECA_GLOBAL = args.get("CHAR_MECA_GLOBAL")
    CAS_CHARGE = args.get("CAS_CHARGE")
    SOLVEUR = args.get("SOLVEUR")

    calc_meca_dict = ElasticResultDict()

    CHAM = {}

    # Séparer les chargements char_cine et char_meca
    char_cine_glob = [char for char in CHAR_MECA_GLOBAL if char.getType() == "CHAR_CINE_MECA"]
    char_meca_glob = [char for char in CHAR_MECA_GLOBAL if char.getType() == "CHAR_MECA"]

    dfkw = {"CHARGE": char_meca_glob, "CARA_ELEM": CARA_ELEM}

    NU = NUME_DDL(MODELE=MODELE, **dfkw)

    M_EL = CALC_MATR_ELEM(OPTION="RIGI_MECA", MODELE=MODELE, CHAM_MATER=CHAM_MATER, **dfkw)

    MATAS = ASSE_MATRICE(MATR_ELEM=M_EL, NUME_DDL=NU, CHAR_CINE=char_cine_glob)

    MATAS = FACTORISER(
        reuse=MATAS, MATR_ASSE=MATAS, METHODE="MUMPS", PCENT_PIVOT=35, GESTION_MEMOIRE="IN_CORE"
    )

    # char_cine global
    if char_cine_glob:
        CHAM["CINE_GLOB"] = CALC_CHAR_CINE(NUME_DDL=NU, CHAR_CINE=char_cine_glob)

    # AFFE_VARC global et instants
    if EVOL_THER_GLOBAL:
        varc_kw = {"VALE_REF": VALE_REF_GLOBAL, "EVOL": EVOL_THER_GLOBAL, "NOM_VARC": "TEMP"}
        cham_mater_glob = AFFE_MATERIAU(MODELE=MODELE, CHAM_MATER=CHAM_MATER, AFFE_VARC=varc_kw)
        times_glob = DEFI_LIST_INST(DEFI_LIST=_F(VALE=get_list_inst(EVOL_THER_GLOBAL)))
    else:
        cham_mater_glob = CHAM_MATER

    for cas in CAS_CHARGE:
        if cas["CHARGE"]:
            char_meca = [char for char in cas["CHARGE"] if char.getType() == "CHAR_MECA"]
            char_cine = [char for char in cas["CHARGE"] if char.getType() == "CHAR_CINE_MECA"]
        else:
            char_meca = []
            char_cine = []

        # char_cine cas
        if char_cine:
            CHAM["CINE_CAS"] = CALC_CHAR_CINE(NUME_DDL=NU, CHAR_CINE=char_cine)

        # AFFE_VARC du cas
        if cas["EVOL_THER"]:
            if cas["VALE_REF"] is not None:
                vale_ref = cas["VALE_REF"]
            else:
                vale_ref = VALE_REF_GLOBAL
            print(vale_ref)
            varc_kw = {"VALE_REF": vale_ref, "EVOL": cas["EVOL_THER"], "NOM_VARC": "TEMP"}
            print(varc_kw)
            cham_mater_cas = AFFE_MATERIAU(MODELE=MODELE, CHAM_MATER=CHAM_MATER, AFFE_VARC=varc_kw)
        else:
            cham_mater_cas = cham_mater_glob

        # Liste d'instants du cas
        if not cas["LIST_INST"]:
            if cas["EVOL_THER"]:
                cas["LIST_INST"] = DEFI_LIST_INST(
                    DEFI_LIST=_F(VALE=get_list_inst(cas["EVOL_THER"]))
                )
            elif EVOL_THER_GLOBAL:
                cas["LIST_INST"] = times_glob

        # if not LIST_INST => ERROR

        crea_resu_kw = {"AFFE": []}

        # Boucle sur chaque instant de la liste du cas
        for time in cas["LIST_INST"].getValues():

            # méca globale
            if char_meca_glob:
                CHMECA_GLOB_EL = CALC_VECT_ELEM(
                    OPTION="CHAR_MECA", CHARGE=char_meca_glob, INST=time
                )
                CHAM["MECA_GLOB"] = ASSE_VECTEUR(VECT_ELEM=CHMECA_GLOB_EL, NUME_DDL=NU)

            # méca cas charge
            if char_meca:
                CHMECA_EL = CALC_VECT_ELEM(OPTION="CHAR_MECA", CHARGE=char_meca, INST=time)
                CHAM["MECA_CAS"] = ASSE_VECTEUR(VECT_ELEM=CHMECA_EL, NUME_DDL=NU)

            # thermo cas charge
            if cas["EVOL_THER"]:
                # thermo
                VARC_EL = CALC_VECT_ELEM(
                    OPTION="FORC_VARC", MODELE=MODELE, CHAM_MATER=cham_mater_cas, INST=time
                )
                CHAM["VARC_CAS"] = ASSE_VECTEUR(VECT_ELEM=VARC_EL, NUME_DDL=NU)
            # thermo globale
            elif EVOL_THER_GLOBAL:
                VARC_GLOB_EL = CALC_VECT_ELEM(
                    OPTION="FORC_VARC", MODELE=MODELE, CHAM_MATER=cham_mater_cas, INST=time
                )
                CHAM["VARC_CAS"] = ASSE_VECTEUR(VECT_ELEM=VARC_GLOB_EL, NUME_DDL=NU)

            cham_tot = somme_in_dict(CHAM, ["MECA_GLOB", "MECA_CAS", "VARC_CAS"])
            cine_tot = somme_in_dict(CHAM, ["CINE_GLOB", "CINE_CAS"])

            dfkw_res = {"CHAM_NO": cham_tot, "CHAM_CINE": cine_tot}

            DU = RESOUDRE(MATR=MATAS, **dfkw_res)

            crea_resu_kw["AFFE"].append(_F(CHAM_GD=DU, INST=time, NOM_CHAM="DEPL"))

        # Création du résultats avec chaque instant
        resu = CREA_RESU(OPERATION="AFFE", TYPE_RESU="EVOL_ELAS", **crea_resu_kw)

        # Calcul des SIEF_ELGA
        resu = CALC_CHAMP(
            reuse=resu,
            MODELE=MODELE,
            CHAM_MATER=cham_mater_cas,
            CARA_ELEM=CARA_ELEM,
            CONTRAINTE=("SIEF_ELGA",),
            RESULTAT=resu,
        )

        # On ajoute le résultat dans la structure résultat
        calc_meca_dict[cas["NOM_CAS"]] = resu
        # Err si plusieurs nom cas identiques ?

        # On réinitialise les valeurs cas-dépentantes pour le cas suivant
        for key in ["MECA_CAS", "VARC_CAS", "CINE_CAS"]:
            CHAM.pop(key, None)

    return calc_meca_dict
