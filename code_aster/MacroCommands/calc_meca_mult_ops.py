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
from ..Messages import UTMESS


def adapt_syntax(keywords):
    """
    Split thermal evolution definitions into individual load cases.

    Extracts the information in evol_ther_dict entries (evol_ther and non_cas) and converts
    therm into separate load cases in the returned keyword dictionary.

    Arguments:
        keywords (dict): Dictionary of keywords (containing the evol_ther_dict definition).

    Returns:
        dict: Modified keywords dictionary expanded into individual load cases.
    """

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
                check_redundancy(new_cas_charge, key)
                new_cas_charge.append(dfkw)
        else:
            check_redundancy(new_cas_charge, cas["NOM_CAS"])
            new_cas_charge.append(cas)

    keywords["CAS_CHARGE"] = new_cas_charge

    return keywords


def verif_syntax(kw):
    """
    Perform additional syntax checks that cannot be validated by the standard parsing mechanisms
    and emits the corresponding error messages.

    Arguments:
        dict: Dictionary containing the input keywords.
    """

    nom_commande = "CALC_MECA_MULT"
    err_vale_ref = "Le mot-clé VALE_REF est obligatoire en présence du mot-clé EVOL_THER et en l'absence du mot-clé VALE_REF_GLOBAL."
    err_list_inst = "En l'absence de champ thermique (mot-clés EVOL_THER_GLOBAL ou EVOL_THER) il est nécessaire de renseigner une liste d'instants de calcul (mots-clés LIST_INST_GLOBAL ou LIST_INST)."

    for cas in kw["CAS_CHARGE"]:
        if kw["EVOL_THER_GLOBAL"] is None:
            if (
                kw["LIST_INST_GLOBAL"] is None
                and cas["EVOL_THER"] is None
                and cas["LIST_INST"] is None
            ):
                UTMESS("F", "SUPERVIS_4", valk=(nom_commande, err_list_inst))
            if (
                cas["EVOL_THER"] is not None
                and cas["VALE_REF"] is None
                and kw["VALE_REF_GLOBAL"] is None
            ):
                UTMESS("F", "SUPERVIS_4", valk=(nom_commande, err_vale_ref))


def check_redundancy(list_cas, nom_cas):
    """
    Check wether a load case name is already defined in the list of load cases.

    Arguments:
        list_cas (list[dict]): List of existing load cases.
        nom_cas (str): Name of the load case to check
    """

    if nom_cas in list_cas:
        UTMESS("F", "ELASMULT0_2", valk=nom_cas)


def get_list_inst(champ):
    """
    Extract the list of time values from a command variable field.

    Arguments:
        champ: Command vairable field from which the values are extracted.

    Returns:
        list[float]: List of time values contained in the field.
    """

    liste_instant = [champ.getTime(index) for index in champ.getIndexes()]

    return liste_instant


def somme_in_dict(dic, keys):
    """
    Sum the values associated with a set of dictionnary keys.

    Arguments:
        dic (dict): Dictionary containing the values to be summed.
        keys (list[str]): Keys whose associated values must be included in the sum.

    Returns:
        Any: Sum of the values associated with the existing keys.
    """

    return sum([dic[k] for k in keys])


def calc_meca_mult_ops(self, **args):
    """Execute the command CALC_MECA_MULT.

    Arguments:
        **args (dict): User's keywords.

    Returns:
        ElasticResultDict: multiple results for linear elasticity problems
    """

    args = adapt_syntax(_F(args))
    verif_syntax(args)

    MODELE = args.get("MODELE")
    CARA_ELEM = args.get("CARA_ELEM")
    CHAM_MATER = args.get("CHAM_MATER")
    EVOL_THER_GLOBAL = args.get("EVOL_THER_GLOBAL")
    VALE_REF_GLOBAL = args.get("VALE_REF_GLOBAL")
    CHAR_MECA_GLOBAL = args.get("CHAR_MECA_GLOBAL")
    LIST_INST_GLOBAL = args.get("LIST_INST_GLOBAL")
    CAS_CHARGE = args.get("CAS_CHARGE")
    SOLVEUR = args.get("SOLVEUR")

    # Récupération des options de solveur pour FACTORISER et RESOUDRE
    # GESTION_MEMOIRE == "AUTO" n'existe pas dans FACTORISER avec la méthode MUMPS
    # Dans ce cas la valeur est réinitialisée à celle par défaut
    if SOLVEUR["METHODE"] == "MUMPS" and SOLVEUR["GESTION_MEMOIRE"] == "AUTO":
        del SOLVEUR["GESTION_MEMOIRE"]
    # Sélection des mot-clés pour FACTORISER
    fact_excl_kw = [
        "POSTTRAITEMENTS",
        "REDUCTION_MPI",
        "NB_RHS",
        "RESI_RELA",
        "GESTION_MEMOIRE",
        "MATR_DISTRIBUEE",
        "ELIM_LAGR",
        "ALGORITHME",
        "NMAX_ITER",
        "RESI_RELA_PC",
    ]
    dfkw_fact = {key: val for key, val in SOLVEUR.items() if key not in fact_excl_kw}
    # Sélection des mot-clés pour RESOUDRE
    reso_incl_kw = ["RESI_RELA", "POSTTRAITEMENTS", "NMAX_ITER", "ALGORITHME"]
    dfkw_reso = {key: val for key, val in SOLVEUR.items() if key in reso_incl_kw}

    # Initialisation du résultat
    calc_meca_dict = ElasticResultDict()
    CHAM = {}

    # Séparer les chargements char_cine et char_meca
    if CHAR_MECA_GLOBAL is not None:
        char_cine_glob = [char for char in CHAR_MECA_GLOBAL if char.getType() == "CHAR_CINE_MECA"]
        char_meca_glob = [char for char in CHAR_MECA_GLOBAL if char.getType() == "CHAR_MECA"]
        if char_cine_glob == []:
            char_cine_glob = None
        if char_meca_glob == []:
            char_meca_glob = None

        dfkw = {"CHARGE": char_meca_glob, "CARA_ELEM": CARA_ELEM}

        NU = NUME_DDL(MODELE=MODELE, CHARGE=char_meca_glob)
        M_EL = CALC_MATR_ELEM(OPTION="RIGI_MECA", MODELE=MODELE, CHAM_MATER=CHAM_MATER, **dfkw)
        MATAS = ASSE_MATRICE(MATR_ELEM=M_EL, NUME_DDL=NU, CHAR_CINE=char_cine_glob)
        MATAS = FACTORISER(reuse=MATAS, MATR_ASSE=MATAS, **dfkw_fact)
        # char_cine global
        if char_cine_glob:
            CHAM["CINE_GLOB"] = CALC_CHAR_CINE(NUME_DDL=NU, CHAR_CINE=char_cine_glob)
    else:
        char_cine_glob = None
        char_meca_glob = None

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
            char_meca = None
            char_cine = None

        if CHAR_MECA_GLOBAL is None:
            dfkw = {"CHARGE": char_meca, "CARA_ELEM": CARA_ELEM}

            NU = NUME_DDL(MODELE=MODELE, CHARGE=char_meca)
            M_EL = CALC_MATR_ELEM(OPTION="RIGI_MECA", MODELE=MODELE, CHAM_MATER=CHAM_MATER, **dfkw)
            MATAS = ASSE_MATRICE(MATR_ELEM=M_EL, NUME_DDL=NU, CHAR_CINE=char_cine)
            MATAS = FACTORISER(reuse=MATAS, MATR_ASSE=MATAS, **dfkw_fact)

        # char_cine cas
        if char_cine:
            CHAM["CINE_CAS"] = CALC_CHAR_CINE(NUME_DDL=NU, CHAR_CINE=char_cine)

        # AFFE_VARC du cas
        if cas["EVOL_THER"]:
            if cas["VALE_REF"] is not None:
                vale_ref = cas["VALE_REF"]
            else:
                vale_ref = VALE_REF_GLOBAL
            varc_kw = {"VALE_REF": vale_ref, "EVOL": cas["EVOL_THER"], "NOM_VARC": "TEMP"}
            cham_mater_cas = AFFE_MATERIAU(MODELE=MODELE, CHAM_MATER=CHAM_MATER, AFFE_VARC=varc_kw)
        else:
            cham_mater_cas = cham_mater_glob

        # Liste d'instants du cas
        if cas["LIST_INST"] is None:
            if LIST_INST_GLOBAL is not None:
                cas["LIST_INST"] = LIST_INST_GLOBAL
            elif cas["EVOL_THER"] is not None:
                cas["LIST_INST"] = DEFI_LIST_INST(
                    DEFI_LIST=_F(VALE=get_list_inst(cas["EVOL_THER"]))
                )
            elif EVOL_THER_GLOBAL is not None:
                cas["LIST_INST"] = times_glob
        else:
            pass

        crea_resu_kw = {"AFFE": []}

        # Boucle sur chaque instant de la liste du cas
        for time in cas["LIST_INST"].getValues():

            # méca globale
            if char_meca_glob:
                CHMECA_GLOB_EL = CALC_VECT_ELEM(
                    OPTION="CHAR_MECA",
                    CHARGE=char_meca_glob,
                    INST=time,
                    CARA_ELEM=CARA_ELEM,
                    CHAM_MATER=cham_mater_cas,
                )
                CHAM["MECA_GLOB"] = ASSE_VECTEUR(VECT_ELEM=CHMECA_GLOB_EL, NUME_DDL=NU)

            # méca cas charge
            if char_meca:
                CHMECA_EL = CALC_VECT_ELEM(
                    OPTION="CHAR_MECA",
                    CHARGE=char_meca,
                    INST=time,
                    CARA_ELEM=CARA_ELEM,
                    CHAM_MATER=cham_mater_cas,
                )
                CHAM["MECA_CAS"] = ASSE_VECTEUR(VECT_ELEM=CHMECA_EL, NUME_DDL=NU)

            # thermo cas charge
            if cas["EVOL_THER"]:
                # thermo
                VARC_EL = CALC_VECT_ELEM(
                    OPTION="FORC_VARC",
                    MODELE=MODELE,
                    CHAM_MATER=cham_mater_cas,
                    INST=time,
                    CARA_ELEM=CARA_ELEM,
                )
                CHAM["VARC_CAS"] = ASSE_VECTEUR(VECT_ELEM=VARC_EL, NUME_DDL=NU)
            # thermo globale
            elif EVOL_THER_GLOBAL:
                VARC_GLOB_EL = CALC_VECT_ELEM(
                    OPTION="FORC_VARC",
                    MODELE=MODELE,
                    CHAM_MATER=cham_mater_cas,
                    INST=time,
                    CARA_ELEM=CARA_ELEM,
                )
                CHAM["VARC_CAS"] = ASSE_VECTEUR(VECT_ELEM=VARC_GLOB_EL, NUME_DDL=NU)

            cham_tot = somme_in_dict(CHAM, ["MECA_GLOB", "MECA_CAS", "VARC_CAS"])
            cine_tot = somme_in_dict(CHAM, ["CINE_GLOB", "CINE_CAS"])

            dfkw_res = {"CHAM_NO": cham_tot, "CHAM_CINE": cine_tot}

            DU = RESOUDRE(MATR=MATAS, **dfkw_res, **dfkw_reso)

            crea_resu_kw["AFFE"].append(
                _F(CHAM_GD=DU, INST=time, NOM_CHAM="DEPL", CARA_ELEM=CARA_ELEM)
            )

        # Création du résultat avec chaque instant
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

        # On réinitialise les valeurs cas-dépendantes pour le cas suivant
        for key in ["MECA_CAS", "VARC_CAS", "CINE_CAS"]:
            CHAM.pop(key, None)

    return calc_meca_dict
