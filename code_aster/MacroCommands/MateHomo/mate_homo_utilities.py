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

from collections import OrderedDict

from ...Cata.Syntax import _F
from ...CodeCommands import (
    DEFI_CONSTANTE,
    DEFI_MATERIAU,
    AFFE_MATERIAU,
    AFFE_MODELE,
    CREA_RESU,
    CREA_CHAMP,
    DEFI_LIST_REEL,
    AFFE_CHAR_CINE,
    MECA_STATIQUE,
    POST_ELEM,
)
from ...Messages import ASSERT, UTMESS
from ...Objects import Function

DEFAULT_TEMP_REF = 20.0


def create_empty_dictpara(ls_para):
    """Init empty result table.

    Arguments:
        ls_para (list[str]): List of output parameters.

    Returns:
        OrderedDict: Output table, with an empty list for each parameter.
    """

    tabpara = OrderedDict()
    for para in ls_para:
        tabpara[para] = []
    return tabpara


def get_temp_def_alpha_material(mate, missing=DEFAULT_TEMP_REF):
    """Retrieve the TEMP_DEF_ALPHA parameter from a material datastructure.

    Arguments:
        mate (Material): The input datastructure.
        missing (float): The value returned if the parameter is missing (default: 20°C).

    Returns:
        float: The parameter value.
    """

    temp_def_alpha = missing
    for name in mate.getMaterialNames():
        try:
            temp_def_alpha = mate.getValueReal(name, "TEMP_DEF_ALPHA")
            break
        except RuntimeError:
            pass

    return temp_def_alpha


def get_temp_def_alpha_result(result, missing=DEFAULT_TEMP_REF):
    """Retrieve the TEMP_DEF_ALPHA parameter from the materials of a result datastructure.

    The value of the first material that defines TEMP_DEF_ALPHA is returned.

    Arguments:
        result (Result): The input datastructure.
        missing (float): The value returned if no material defines the parameter
            (default: 20°C).

    Returns:
        float: The parameter value.
    """

    temp_def_alpha = missing
    mate = result.getMaterialField()
    for m in mate.getVectorOfMaterial():
        temp_def_alpha = get_temp_def_alpha_material(m, missing=None)
        if temp_def_alpha is not None:
            break

    return temp_def_alpha


def parse_mater_groups(ls_affe, varc_name, ls_group_tout):
    """Returns the material prescriptions used to compute the homogeneous parameters.

    The material prescriptions provided by the user are checked and converted:
    1. ELAS and THER (or THER_NL) are required, with the parameters E, NU and LAMBDA. The
       optional parameters RHO, ALPHA and RHO_CP must be defined for all materials or for none
       (HOMO1_12), and TEMP_DEF_ALPHA must be the same for all materials (HOMO1_14).
    2. The parameters must be given as functions (DEFI_CONSTANTE or function of the command
       variable): their parameter is converted to TEMP if the command variable is not TEMP.
    3. The TOUT='OUI' prescription is converted to GROUP_MA=`ls_group_tout`.

    Two prescriptions are returned: one with all the parameters, for the mixing laws, and one
    with ALPHA and RHO_CP set to zero, for the corrector computation (the dilatation is applied
    by specific loads, see `prepare_alpha_loads`).

    Arguments:
        ls_affe (list[dict]): List of material prescriptions from the user command.
        varc_name (str): Name of the command variable (TEMP | IRRA).
        ls_group_tout (list[str]): List of groups where properties are prescribed.

    Returns:
        list[dict]: Material prescription for the mixing laws.
        list[dict]: Material prescription for the corrector computation.
    """

    # material properties are accessed without "_FO" suffix
    mat1, mat2, mat3 = "ELAS", "THER", "THER_NL"
    mandatory_elas, optional_elas = ["E", "NU"], ["RHO", "ALPHA"]
    mandatory_ther, optional_ther = ["LAMBDA"], ["RHO_CP"]

    affe_mod_mate = []
    affe_mod_calc = []

    f_zero = DEFI_CONSTANTE(VALE=0.0)
    ls_temp_def_alpha = []
    ls_optional_defined = []

    for item in ls_affe:
        mater = item["MATER"]

        if "GROUP_MA" in item:
            new_item_mate = {"GROUP_MA": item["GROUP_MA"]}
            new_item_calc = {"GROUP_MA": item["GROUP_MA"]}
        elif "TOUT" in item:
            new_item_mate = {"GROUP_MA": ls_group_tout}
            new_item_calc = {"GROUP_MA": ls_group_tout}
        else:
            ASSERT(False)

        matNames = mater.getMaterialNames()
        if mat1 not in matNames:
            UTMESS("F", "HOMO1_8", valk=(mat1, mater.getName(), mater.userName))

        if mat2 not in matNames and mat3 not in matNames:
            UTMESS("F", "HOMO1_9", valk=(mat2, mat3, mater.getName(), mater.userName))

        keyelas = " ".join([m for m in matNames if m in (mat1,)])
        keyther = " ".join([m for m in matNames if m in (mat2, mat3)])

        f_para = {}
        f_para_temp = {}

        parse_list = {
            keyelas: mandatory_elas + optional_elas,
            keyther: mandatory_ther + optional_ther,
        }

        temp_def_alpha_current_mat = get_temp_def_alpha_material(mater, missing=None)
        ls_temp_def_alpha.append(temp_def_alpha_current_mat)

        for key, lspara in parse_list.items():
            for p in lspara:
                func = mater.getFunction(key, p)
                if func:
                    f_para[p] = func
                else:
                    try:
                        mater.getValueReal(key, p)
                        UTMESS("F", "HOMO1_13", valk=p)
                    except RuntimeError:
                        pass
        ls_optional_defined.append([p in f_para for p in optional_elas + optional_ther])

        check_list = mandatory_elas + mandatory_ther
        for p in check_list:
            if p not in f_para:
                UTMESS("F", "HOMO1_10", valk=(p, mater.getName(), mater.userName))

        for p, fp in f_para.items():
            pro = fp.getProperties()
            if not (pro[0] == "CONSTANT" or (pro[0] == "FONCTION" and pro[2] == varc_name)):
                UTMESS("F", "HOMO1_11", valk=(p, mater.getName(), mater.userName, varc_name))

            if pro[0] == "FONCTION" and pro[2] != "TEMP":
                f_para_temp[p] = Function()
                f_para_temp[p].setParameterName("TEMP")
                f_para_temp[p].setInterpolation(pro[1])
                f_para_temp[p].setExtrapolation(pro[4])
                values = fp.getValues()
                x, y = values[: len(values) // 2], values[len(values) // 2 :]
                f_para_temp[p].setValues(x, y)
            else:
                f_para_temp[p] = fp

        elas_fo_kw = {
            "E": f_para_temp["E"],
            "NU": f_para_temp["NU"],
            "ALPHA": f_zero,
            "TEMP_DEF_ALPHA": DEFAULT_TEMP_REF,
        }

        ther_fo_kw = {"LAMBDA": f_para_temp.get("LAMBDA", f_zero), "RHO_CP": f_zero}

        new_item_calc["MATER"] = DEFI_MATERIAU(ELAS_FO=_F(**elas_fo_kw), THER_FO=_F(**ther_fo_kw))

        affe_mod_calc.append(new_item_calc)

        if "ALPHA" in f_para_temp:
            ASSERT(temp_def_alpha_current_mat is not None)
            elas_fo_kw["ALPHA"] = f_para_temp["ALPHA"]
            elas_fo_kw["TEMP_DEF_ALPHA"] = temp_def_alpha_current_mat

        if "RHO" in f_para_temp:
            elas_fo_kw["RHO"] = f_para_temp["RHO"]

        if "RHO_CP" in f_para_temp:
            ther_fo_kw["RHO_CP"] = f_para_temp["RHO_CP"]

        new_item_mate["MATER"] = DEFI_MATERIAU(ELAS_FO=_F(**elas_fo_kw), THER_FO=_F(**ther_fo_kw))

        affe_mod_mate.append(new_item_mate)

    # optional parameters must be defined for all materials or for none
    for p, defined in zip(optional_elas + optional_ther, zip(*ls_optional_defined)):
        if any(defined) and not all(defined):
            UTMESS("F", "HOMO1_12", valk=p)

    if len(set(ls_temp_def_alpha)) > 1:
        UTMESS("F", "HOMO1_14", valk=("TEMP_DEF_ALPHA",))

    return affe_mod_mate, affe_mod_calc


def prepare_alpha_loads(ls_affe_mod_mate, varc_values):
    """Converts the ALPHA functions into functions of pseudo-time.

    The prescribed ALPHA function of temperature is evaluated at the values of the command
    variable, which are used as pseudo-time values. These functions are used by the loads of the
    dilatation correctors.

    Arguments:
        ls_affe_mod_mate (list[dict]): Material prescription for the mixing laws (see
            `parse_mater_groups`).
        varc_values (list[float]): List of values of the command variable (pseudo-time values).

    Returns:
        list[dict]: For each prescription, the group of cells ("GROUP_MA") and the ALPHA
            function of pseudo-time ("FONC_ALPHA_TIME").
    """

    ls_alpha_calc = []

    for item in ls_affe_mod_mate:
        group_ma_affe = item["GROUP_MA"]
        mater = item["MATER"]
        f_alpha_temp = mater.getFunction("ELAS", "ALPHA")
        pro = f_alpha_temp.getProperties()
        f_alpha_time = Function()
        f_alpha_time.setParameterName("INST")
        f_alpha_time.setInterpolation(pro[1])
        f_alpha_time.setExtrapolation(pro[4])
        f_alpha_time.setValues(varc_values, [f_alpha_temp(t) for t in varc_values])
        ls_alpha_calc.append({"GROUP_MA": group_ma_affe, "FONC_ALPHA_TIME": f_alpha_time})

    return ls_alpha_calc


def prepare_echange_coef(coef_h, varc_name, varc_values):
    """Converts the exchange coefficient into a function of pseudo-time.

    As for the dilatation coefficients (see `prepare_alpha_loads`), the pseudo-time values are
    the values of the command variable. The function is used by the exchange load of the
    exchange corrector.

    Arguments:
        coef_h (Function): Exchange coefficient between the fluid and the cavity walls, CONSTANT
            or function of the command variable.
        varc_name (str): Name of the command variable (TEMP | IRRA).
        varc_values (list[float]): List of values of the command variable (pseudo-time values).

    Returns:
        Function: Exchange coefficient as a function of pseudo-time.
    """

    pro = coef_h.getProperties()
    if not (pro[0] == "CONSTANT" or (pro[0] == "FONCTION" and pro[2] == varc_name)):
        UTMESS("F", "HOMO1_24", valk=varc_name)

    h_calc = Function()
    h_calc.setParameterName("INST")
    h_calc.setInterpolation(pro[1])
    h_calc.setExtrapolation(pro[4])
    h_calc.setValues(varc_values, [coef_h(v) for v in varc_values])

    return h_calc


def setup_calcul(mesh, ls_group_tout, ls_affe, varc_name, varc_values):
    """Sets up the computation of homogeneous parameters.

    The function performs the following tasks:
    1. Processes the material prescriptions (see `parse_mater_groups`).
    2. Computes the dilatation coefficients ALPHA as functions of pseudo-time.
    3. Creates the mechanical and thermal models and material fields, with the command
       variable TEMP whose values are the pseudo-time values.
    4. Computes a mechanical result with all displacements blocked, used to evaluate the
       material parameters at each pseudo-time value for the mixing laws.

    Arguments:
        mesh (Mesh): The VER mesh used for the computation.
        ls_group_tout (list[str]): List of groups where properties are prescribed.
        ls_affe (list[dict]): List of material prescriptions from the user command.
        varc_name (str): Name of the command variable (TEMP | IRRA).
        varc_values (list[float]): List of values of the command variable at which parameters
            are computed (pseudo-time values).

    Returns:
        ElasticResult: Mechanical result with blocked displacements, for the mixing laws.
        Model: Mechanical model.
        MaterialField: Mechanical material field for the corrector computation.
        Model: Thermal model.
        MaterialField: Thermal material field for the corrector computation.
        ListOfFloats: List of pseudo-time values.
        list[dict]: Dilatation coefficients ALPHA as functions of pseudo-time (see
            `prepare_alpha_loads`).
    """

    ls_affe_mod_mate, ls_affe_mod_calc = parse_mater_groups(ls_affe, varc_name, ls_group_tout)

    ls_alpha_calc = prepare_alpha_loads(ls_affe_mod_mate, varc_values)

    MODTH = AFFE_MODELE(
        MAILLAGE=mesh, AFFE=_F(TOUT="OUI", MODELISATION="3D", PHENOMENE="THERMIQUE")
    )

    MODME = AFFE_MODELE(
        MAILLAGE=mesh, AFFE=_F(TOUT="OUI", MODELISATION="3D", PHENOMENE="MECANIQUE")
    )

    EVOLVARC = CREA_RESU(
        OPERATION="AFFE",
        TYPE_RESU="EVOL_VARC",
        AFFE=[
            _F(
                CHAM_GD=CREA_CHAMP(
                    TYPE_CHAM="NOEU_TEMP_R",
                    OPERATION="AFFE",
                    MAILLAGE=mesh,
                    AFFE=_F(GROUP_MA=ls_group_tout, NOM_CMP="TEMP", VALE=value),
                ),
                INST=value,
                NOM_CHAM="TEMP",
            )
            for value in varc_values
        ],
    )

    affevarckw = {
        "GROUP_MA": ls_group_tout,
        "NOM_VARC": "TEMP",
        "EVOL": EVOLVARC,
        "NOM_CHAM": "TEMP",
        "VALE_REF": DEFAULT_TEMP_REF,
    }

    CHLOIME = AFFE_MATERIAU(
        MODELE=MODME, AFFE=[_F(**affekw) for affekw in ls_affe_mod_mate], AFFE_VARC=_F(**affevarckw)
    )

    CHMATME = AFFE_MATERIAU(
        MODELE=MODME, AFFE=[_F(**affekw) for affekw in ls_affe_mod_calc], AFFE_VARC=_F(**affevarckw)
    )

    CHMATTH = AFFE_MATERIAU(
        MODELE=MODTH, AFFE=[_F(**affekw) for affekw in ls_affe_mod_calc], AFFE_VARC=_F(**affevarckw)
    )

    L_INST = DEFI_LIST_REEL(VALE=varc_values)

    # Calcul des lois de melange
    # ======================================================================

    LOCK_MECA = AFFE_CHAR_CINE(
        MODELE=MODME, MECA_IMPO=(_F(GROUP_MA=ls_group_tout, DX=0.0, DY=0.0, DZ=0.0))
    )

    DEPLMATE = MECA_STATIQUE(
        MODELE=MODME,
        CHAM_MATER=CHLOIME,
        LIST_INST=L_INST,
        EXCIT=(_F(CHARGE=LOCK_MECA)),
        OPTION="SANS",
    )

    return DEPLMATE, MODME, CHMATME, MODTH, CHMATTH, L_INST, ls_alpha_calc


def cross_work(RESU1, RESU2, INST, ls_group_tout):
    """Computes the cross work of two correctors using the potential energy.

    The cross work is the bilinear form a(X, Y) of the elastic or thermal problem, computed from
    the potential energy EPOT(X) = a(X, X) / 2 given by POST_ELEM:
    - If X is Y: W = 2 * EPOT(X)
    - Otherwise: W = EPOT(X + Y) - EPOT(X) - EPOT(Y)

    Note: The potential energy of the correctors is the strain energy of the total field (with
    the macroscopic strain or temperature gradient prescribed by PRE_EPSI or PRE_GRAD_TEMP), so
    these formulas depend on the boundary conditions chosen for the correctors.

    Arguments:
        RESU1 (ElasticResult | ThermalResult): The first corrector.
        RESU2 (ElasticResult | ThermalResult): The second corrector, of the same type and on the
            same model and material field.
        INST (float): The pseudo-time value for the work computation.
        ls_group_tout (list[str]): List of groups where properties are prescribed.

    Returns:
        float: The cross work value.
    """

    ASSERT(RESU1.getMesh() is RESU2.getMesh())
    ASSERT(RESU1.getModel() is RESU2.getModel())
    ASSERT(RESU1.getMaterialField() is RESU2.getMaterialField())
    ASSERT(RESU1.getType() == RESU2.getType())

    RESU_TYPE = RESU1.getType()
    ASSERT(RESU_TYPE in ("EVOL_ELAS", "EVOL_THER"))
    CH_TYPE = "DEPL" if "ELAS" in RESU_TYPE else "TEMP"

    MOD = RESU1.getModel()
    CHMAT = RESU1.getMaterialField()

    CH1 = CREA_CHAMP(
        RESULTAT=RESU1,
        TYPE_CHAM="NOEU_%s_R" % CH_TYPE,
        OPERATION="EXTR",
        NOM_CHAM=CH_TYPE,
        INST=INST,
    )

    EPOT_CH1 = POST_ELEM(
        CHAM_GD=CH1, INST=INST, MODELE=MOD, CHAM_MATER=CHMAT, ENER_POT=_F(GROUP_MA=ls_group_tout)
    )

    epot_ch1 = abs(sum(EPOT_CH1.EXTR_TABLE().values()["TOTALE"]))

    if RESU1 is RESU2:
        work = 2 * epot_ch1

    else:
        CH2 = CREA_CHAMP(
            RESULTAT=RESU2,
            TYPE_CHAM="NOEU_%s_R" % CH_TYPE,
            OPERATION="EXTR",
            NOM_CHAM=CH_TYPE,
            INST=INST,
        )

        EPOT_CH2 = POST_ELEM(
            CHAM_GD=CH2,
            INST=INST,
            MODELE=MOD,
            CHAM_MATER=CHMAT,
            ENER_POT=_F(GROUP_MA=ls_group_tout),
        )
        epot_ch2 = abs(sum(EPOT_CH2.EXTR_TABLE().values()["TOTALE"]))

        EPOT_SOMME = POST_ELEM(
            CHAM_GD=CH1 + CH2,
            INST=INST,
            MODELE=MOD,
            CHAM_MATER=CHMAT,
            ENER_POT=_F(GROUP_MA=ls_group_tout),
        )
        epot_chsomme = abs(sum(EPOT_SOMME.EXTR_TABLE().values()["TOTALE"]))

        work = epot_chsomme - epot_ch1 - epot_ch2

    return work


def integrate_field(field, model, ls_group, type_maille="3D"):
    """Computes the integral of a temperature field on a list of groups of cells.

    Arguments:
        field (FieldOnNodesReal): Temperature field.
        model (Model): Model on the mesh of the field (thermal or mechanical).
        ls_group (list[str]): List of groups of cells.
        type_maille (str): Dimension of the cells to integrate on ("3D" or "2D").

    Returns:
        float: The integral value.
    """

    TAB = POST_ELEM(
        CHAM_GD=field,
        MODELE=model,
        INTEGRALE=_F(GROUP_MA=ls_group, NOM_CMP="TEMP", TYPE_MAILLE=type_maille),
    )
    values = TAB.EXTR_TABLE().values()
    name = ls_group[0] if len(ls_group) == 1 else "UNION_GROUP_MA"

    return values["INTE_TEMP"][values["GROUP_MA"].index(name)]


def measure(model, ls_group, type_maille="3D"):
    """Computes the measure (volume or area) of a list of groups of cells.

    Arguments:
        model (Model): Model on the mesh (thermal or mechanical).
        ls_group (list[str]): List of groups of cells.
        type_maille (str): Dimension of the cells ("3D" for a volume, "2D" for an area).

    Returns:
        float: The measure value.
    """

    UNIT = CREA_CHAMP(
        TYPE_CHAM="NOEU_TEMP_R",
        OPERATION="AFFE",
        MAILLAGE=model.getMesh(),
        AFFE=_F(TOUT="OUI", NOM_CMP="TEMP", VALE=1.0),
    )

    return integrate_field(UNIT, model, ls_group, type_maille)


def normalize_exchange_corrector(RESU, ls_group_tout):
    """Normalizes the exchange corrector.

    The solution theta of the exchange cell problem (unit source in the solid, fluid at zero
    temperature) is normalized by its mean value on the solid: the corrector
    1 - theta / <theta> has a zero mean value on the solid, as the other correctors, and the
    local temperature is T0 + (T_ext - T0) (1 - theta / <theta>).

    Arguments:
        RESU (ThermalResult): Solution of the exchange cell problem.
        ls_group_tout (list[str]): List of groups where properties are prescribed.

    Returns:
        ThermalResult: The normalized exchange corrector.
    """

    MOD = RESU.getModel()
    UNIT = CREA_CHAMP(
        TYPE_CHAM="NOEU_TEMP_R",
        OPERATION="AFFE",
        MAILLAGE=MOD.getMesh(),
        AFFE=_F(TOUT="OUI", NOM_CMP="TEMP", VALE=1.0),
    )
    volume_solid = integrate_field(UNIT, MOD, ls_group_tout)

    affe = []
    for inst in RESU.getAccessParameters()["INST"]:
        THETA = CREA_CHAMP(
            RESULTAT=RESU, TYPE_CHAM="NOEU_TEMP_R", OPERATION="EXTR", NOM_CHAM="TEMP", INST=inst
        )
        theta_mean = integrate_field(THETA, MOD, ls_group_tout) / volume_solid
        ASSERT(theta_mean > 0.0)
        affe.append(
            _F(
                NOM_CHAM="TEMP",
                CHAM_GD=UNIT - THETA / theta_mean,
                INST=inst,
                MODELE=MOD,
                CHAM_MATER=RESU.getMaterialField(),
            )
        )

    return CREA_RESU(OPERATION="AFFE", TYPE_RESU="EVOL_THER", AFFE=affe)
