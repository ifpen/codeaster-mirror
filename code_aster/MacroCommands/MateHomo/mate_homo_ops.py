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

"""CALC_MATE_HOMO: computation of homogeneous material parameters on a VER."""

from ...Messages import ASSERT, UTMESS

from .mate_homo_utilities import setup_calcul, prepare_echange_coef
from .mate_homo_mesh import prepare_mesh_syme, check_meshdim, check_meshpara
from .mate_homo_massif import calc_tabpara_massif, calc_corr_massif_syme
from .mate_homo_plaque import calc_tabpara_plaque, calc_corr_plaque_syme
from .mate_homo_plaque_ct import calc_corr_plaque_ct, calc_tabpara_plaque_ct


def mate_homo_ops(self, **kwargs):
    """Main function of CALC_MATE_HOMO.

    The VER mesh is checked and prepared (for a plate, upper half of the VER, mid-plane z=0),
    the material fields and the mixing law result are set up, then the corrector fields are
    computed and post-processed according to TYPE_HOMO. The values of the command variable are
    used as pseudo-time values.

    Arguments:
        kwargs (dict): Keywords of the command.

    Returns:
        Table: Table of the homogeneous parameters, one row per value of the command variable.
    """
    meshin = check_meshpara(kwargs.get("MAILLAGE"))
    ls_affe = kwargs.get("AFFE")
    ls_varc = kwargs.get("VARC")
    type_homo = kwargs.get("TYPE_HOMO")
    echange = kwargs.get("ECHANGE")

    affe_all = any("TOUT" in i for i in ls_affe)
    affe_groups = list(
        set([j for i in [k for k in ls_affe if "GROUP_MA" in k] for j in i["GROUP_MA"]])
    )

    varc_name = ls_varc["NOM_VARC"]
    varc_values = sorted(ls_varc["VALE"])

    mm_user = meshin.createMedCouplingMesh()
    assert check_meshdim(mm_user[0])

    mesh, group_tout, volume_ver, ep_ver = prepare_mesh_syme(mm_user, affe_groups, affe_all)

    if echange is not None and "face_int" not in mesh.getGroupsOfCells():
        UTMESS("F", "HOMO1_23", valk=meshin.getName())

    DEPLMATE, MODME, CHMATME, MODTH, CHMATTH, L_INST, alpha_calc = setup_calcul(
        mesh, (group_tout,), ls_affe, varc_name, varc_values
    )

    if type_homo.startswith("MASSIF"):
        h_calc = None
        if echange is not None:
            h_calc = prepare_echange_coef(echange["COEF_H"], varc_name, varc_values)

        elas_fields, ther_fields = calc_corr_massif_syme(
            MODME, CHMATME, MODTH, CHMATTH, L_INST, alpha_calc, (group_tout,), h_calc
        )

        A_hom, K_hom, tabpara = calc_tabpara_massif(
            DEPLMATE,
            volume_ver,
            (group_tout,),
            varc_name,
            varc_values,
            h_calc,
            **elas_fields,
            **ther_fields,
        )

    elif type_homo.startswith("PLAQUE"):
        elas_fields, ther_fields = calc_corr_plaque_syme(
            MODME, CHMATME, MODTH, CHMATTH, L_INST, alpha_calc, (group_tout,)
        )

        C_hom, D_hom, G_hom, tabpara = calc_tabpara_plaque(
            type_homo,
            DEPLMATE,
            volume_ver,
            (group_tout,),
            varc_name,
            varc_values,
            ep_ver,
            **elas_fields,
            **ther_fields,
        )

        if type_homo in ("PLAQUE_CT",):
            elas_fields_ct = calc_corr_plaque_ct(MODME, CHMATME, L_INST, D_hom, **elas_fields)

            G_hom, tabpara = calc_tabpara_plaque_ct(
                tabpara, volume_ver, (group_tout,), ep_ver, **elas_fields_ct
            )

            elas_fields["CORR_MECA31_CT"] = elas_fields_ct["CORR_MECA31_CT"]
            elas_fields["CORR_MECA23_CT"] = elas_fields_ct["CORR_MECA23_CT"]

    else:
        ASSERT(False)

    # Return correctors
    if kwargs.get("CORR_MECA") is not None:
        self.register_result(elas_fields, kwargs.get("CORR_MECA"))

    if kwargs.get("CORR_THER") is not None:
        self.register_result(ther_fields, kwargs.get("CORR_THER"))

    return tabpara
