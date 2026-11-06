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

    Extracts the information in evol_ther_dict entries (evol_ther and nom_cas) and converts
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
                    "VALE_REF": (
                        cas["VALE_REF"]
                        if cas["VALE_REF"] is not None
                        else keywords["VALE_REF_GLOBAL"]
                    ),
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

    for cas in kw["CAS_CHARGE"]:
        if kw["EVOL_THER_GLOBAL"] is None:
            if (
                kw["LIST_INST_GLOBAL"] is None
                and cas["EVOL_THER"] is None
                and cas["LIST_INST"] is None
            ):
                UTMESS("F", "CALCMECAMULT_2")
            if (
                cas["EVOL_THER"] is not None
                and cas["VALE_REF"] is None
                and kw["VALE_REF_GLOBAL"] is None
            ):
                UTMESS("F", "CALCMECAMULT_3")


def check_redundancy(list_cas, nom_cas):
    """
    Check wether a load case name is already defined in the list of load cases.

    Arguments:
        list_cas (list[dict]): List of existing load cases.
        nom_cas (str): Name of the load case to check
    """

    if any(cas["NOM_CAS"] == nom_cas for cas in list_cas):
        UTMESS("F", "CALCMECAMULT_1", valk=nom_cas)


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
        Any: Sum of the values associated with the existing keys, or None if it is empty.
    """

    list_sum = [dic.get(k) for k in keys if k in dic]

    if len(list_sum) == 0:
        return None

    return sum(list_sum[1:], start=list_sum[0])


def split_loads(charges):
    """
    Split a list of loads into mechanical and kinematic loads.

    Arguments:
        charges (list): List of load concepts to be processed.

    Returns:
        char_meca, char_cine (lists):
            - List containing "CHAR_MECA" loads (or None)
            - List containing "CHAR_CINE_MECA loads" (or None)
    """

    if charges is None:
        return None, None

    char_meca = [char for char in charges if char.getType() == "CHAR_MECA"]
    char_cine = [char for char in charges if char.getType() == "CHAR_CINE_MECA"]

    if char_meca == []:
        char_meca = None
    if char_cine == []:
        char_cine = None

    return char_meca, char_cine


def build_factorized_system(modele, cham_mater, cara_elem, char_meca, char_cine, solver_kw):
    """
    Build and factorize the mechanical stiffness system.

    Arguments:
        modele: Finite element model.
        cham_mater: Material field.
        cara_elem: Element characteristics.
        char_meca (list | None): List of mechanical loads.
        char_cine (list | None): List of kinematic loads.
        solver_kw (dict): Keywords passed to ``FACTORISER``.

    Returns:
        tuple: A tuple containing:

            - nume_ddl: Degree-of-freedom numbering.
            - matr_asse: Assembled and factorized stiffness matrix.
    """

    nume_ddl = NUME_DDL(MODELE=modele, CHARGE=char_meca)

    matr_elem = CALC_MATR_ELEM(
        OPTION="RIGI_MECA",
        MODELE=modele,
        CHAM_MATER=cham_mater,
        CARA_ELEM=cara_elem,
        CHARGE=char_meca,
    )

    matr_asse = ASSE_MATRICE(MATR_ELEM=matr_elem, NUME_DDL=nume_ddl, CHAR_CINE=char_cine)

    matr_asse = FACTORISER(reuse=matr_asse, MATR_ASSE=matr_asse, **solver_kw)

    return nume_ddl, matr_asse


def split_solver_kw(solveur):
    """
    Split the keywords in SOLVEUR between FACTORISER and RESOUDRE

    Arguments:
        solveur (dict): dict with SOLVEUR keywords

    Returns:
        dfkw_fact, dfkw_reso (dict): dict with FACTORISER keywords, dict with RESOUDRE keywords
    """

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
    dfkw_fact = {key: val for key, val in solveur.items() if key not in fact_excl_kw}

    # Sélection des mot-clés pour RESOUDRE
    reso_incl_kw = ["RESI_RELA", "POSTTRAITEMENTS", "NMAX_ITER", "ALGORITHME"]
    dfkw_reso = {key: val for key, val in solveur.items() if key in reso_incl_kw}

    return dfkw_fact, dfkw_reso


def build_material_field(cas, modele, evol_ther_global, vale_ref_global, cham_mater_global):
    """
    Prepare the material field associated with a load case
    (taking into account global and local definition for the thermal evolution and reference value).

    Arguments:
        cas (dict): Load case definition.
        evol_ther_global: Global thermal evolution.
        vale_ref_global (float): Global reference value.
        cham_mater_global: Global material field.

    Returns:
        Material field associated with the thermal load case.
    """

    evol_ther = cas.get("EVOL_THER", evol_ther_global)
    vale_ref = cas.get("VALE_REF", vale_ref_global)

    if evol_ther is None:
        return cham_mater_global

    cham_mater = AFFE_MATERIAU(
        MODELE=modele,
        CHAM_MATER=cham_mater_global,
        AFFE_VARC=_F(NOM_VARC="TEMP", EVOL=evol_ther, VALE_REF=vale_ref),
    )

    return cham_mater


def get_case_time_list(cas, list_inst_global, time_globale):
    """
    Determine the time list associated with a load case.

    Args:
        cas (dict): Load case definition.
        list_inst_global: Global time list.
        evol_ther_global: Global thermal evolution.

    Returns:
        List of instants associated with the load case.
    """

    if cas["LIST_INST"] is not None:
        return cas["LIST_INST"]

    if list_inst_global is not None:
        return list_inst_global

    if cas["EVOL_THER"] is not None:
        return DEFI_LIST_INST(DEFI_LIST=_F(VALE=get_list_inst(cas["EVOL_THER"])))

    if time_globale:
        return time_globale

    return None


def build_meca_load(charges, time, nume_ddl, cara_elem, cham_mater):
    """
    Compute and assemble a mechanical load vector.

    Arguments:
        charges (list | None): Mechanical loads.
        time (float): Current time.
        nume_ddl: Degree-of-freedom numbering.
        cara_elem: Element characteristics.
        cham_mater: Material field.

    Returns:
        Assembled nodal load vector, or None if no load is provided.
    """

    if not charges:
        return None

    vect_elem = CALC_VECT_ELEM(
        OPTION="CHAR_MECA", CHARGE=charges, INST=time, CARA_ELEM=cara_elem, CHAM_MATER=cham_mater
    )

    return ASSE_VECTEUR(VECT_ELEM=vect_elem, NUME_DDL=nume_ddl)


def build_thermal_load(modele, cham_mater, time, nume_ddl, cara_elem):
    """
    Compute and assemble thermal load vector.

    Returns:
        Assembled nodal load vector.
    """

    vect_elem = CALC_VECT_ELEM(
        OPTION="FORC_VARC", MODELE=modele, CHAM_MATER=cham_mater, INST=time, CARA_ELEM=cara_elem
    )

    return ASSE_VECTEUR(VECT_ELEM=vect_elem, NUME_DDL=nume_ddl)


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
    solveur_fact, solveur_reso = split_solver_kw(SOLVEUR)

    # Initialisation du résultat
    calc_meca_dict = ElasticResultDict()
    CHAM = {}

    # Séparer les chargements char_cine et char_meca
    char_meca_glob, char_cine_glob = split_loads(CHAR_MECA_GLOBAL)

    # Factorisation (globale)
    if CHAR_MECA_GLOBAL is not None:
        NU, MATAS = build_factorized_system(
            MODELE, CHAM_MATER, CARA_ELEM, char_meca_glob, char_cine_glob, solveur_fact
        )

        if char_cine_glob:
            CHAM["CINE_GLOB"] = CALC_CHAR_CINE(NUME_DDL=NU, CHAR_CINE=char_cine_glob)

    # Liste instants si evol_ther_global
    time_ther_global = (
        DEFI_LIST_INST(DEFI_LIST=_F(VALE=get_list_inst(EVOL_THER_GLOBAL)))
        if EVOL_THER_GLOBAL
        else None
    )

    # Traitement de chaque cas
    for cas in CAS_CHARGE:

        char_meca, char_cine = split_loads(cas["CHARGE"])

        # Matrice de raideur globale
        if CHAR_MECA_GLOBAL is None:
            NU, MATAS = build_factorized_system(
                MODELE, CHAM_MATER, CARA_ELEM, char_meca, char_cine, solveur_fact
            )

        # char_cine cas
        if char_cine:
            CHAM["CINE_CAS"] = CALC_CHAR_CINE(NUME_DDL=NU, CHAR_CINE=char_cine)

        # cham_mater cas
        cham_mater_cas = build_material_field(
            cas, MODELE, EVOL_THER_GLOBAL, VALE_REF_GLOBAL, CHAM_MATER
        )

        # instants cas
        cas["LIST_INST"] = get_case_time_list(cas, LIST_INST_GLOBAL, time_ther_global)

        crea_resu_kw = {"AFFE": []}

        # Boucle sur chaque instant de la liste du cas
        for time in cas["LIST_INST"].getValues():

            # méca globale
            if char_meca_glob:
                CHAM["MECA_GLOB"] = build_meca_load(
                    char_meca_glob, time, NU, CARA_ELEM, cham_mater_cas
                )
            # méca cas charge
            if char_meca:
                CHAM["MECA_CAS"] = build_meca_load(char_meca, time, NU, CARA_ELEM, cham_mater_cas)

            # thermo cas charge
            if cas["EVOL_THER"] or EVOL_THER_GLOBAL:
                CHAM["VARC_CAS"] = build_thermal_load(MODELE, cham_mater_cas, time, NU, CARA_ELEM)

            cham_tot = somme_in_dict(CHAM, ["MECA_GLOB", "MECA_CAS", "VARC_CAS"])
            cine_tot = somme_in_dict(CHAM, ["CINE_GLOB", "CINE_CAS"])

            dfkw_res = {"CHAM_NO": cham_tot, "CHAM_CINE": cine_tot}

            DU = RESOUDRE(MATR=MATAS, **dfkw_res, **solveur_reso)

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
