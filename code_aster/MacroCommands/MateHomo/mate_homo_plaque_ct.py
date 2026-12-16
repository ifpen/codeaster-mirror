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

import numpy as np

from ...Cata.Syntax import _F
from ...CodeCommands import AFFE_CHAR_CINE, AFFE_CHAR_MECA, CALC_CHAMP, CREA_TABLE, MECA_STATIQUE
from ...Messages import ASSERT
from ...Objects import ElasticResult, ElasticResultDict, LoadResult, SimpleFieldOnNodesReal
from ...Utilities import logger

from . import mate_homo_utilities as utilities


def create_flexion_displacement(mesh, key):
    """Displacement u0 whose strain is the PRE_EPSI of a flexion corrector.

    Arguments:
        mesh (Mesh): VER mesh.
        key (str): Flexion corrector (11, 22 or 12).

    Returns:
        FieldOnNodesReal: Displacement u0.
    """

    xyz_ver = mesh.getCoordinates().toNumpy()
    x, y, z = xyz_ver[:, 0], xyz_ver[:, 1], xyz_ver[:, 2]

    sfield = SimpleFieldOnNodesReal(mesh, "DEPL_R", ["DX", "DY", "DZ"], True)
    values, mask = sfield.toNumpy()
    mask[:, :] = True

    if key == "11":
        values[:, :] = np.column_stack([x * z, 0.0 * x, -0.5 * x * x])
    elif key == "22":
        values[:, :] = np.column_stack([0.0 * y, y * z, -0.5 * y * y])
    elif key == "12":
        values[:, :] = np.column_stack([0.5 * y * z, 0.5 * x * z, -0.5 * x * y])
    else:
        ASSERT(False)

    return sfield.toFieldOnNodes()


def calc_flexion_stress(CORR_MECA_FLEX, U0):
    """Compute the total stress C:(eps(u) - eps0) of a flexion corrector.

    The stress is computed as SIGM_ELNO of u - u0 since CALC_CHAMP ignores PRE_EPSI.

    Arguments:
        CORR_MECA_FLEX (ElasticResult): Flexion corrector.
        U0 (FieldOnNodesReal): Displacement u0.

    Returns:
        ElasticResult: Result with SIGM_ELNO.
    """

    indexes = CORR_MECA_FLEX.getIndexes()

    resu_total = ElasticResult()
    resu_total.allocate(len(indexes))
    for idx in indexes:
        DEPL = CORR_MECA_FLEX.getField("DEPL", idx)
        resu_total.setField(DEPL - U0, "DEPL", idx)
        resu_total.setTime(CORR_MECA_FLEX.getTime(idx), idx)
        resu_total.setModel(CORR_MECA_FLEX.getModel(), idx)
        resu_total.setMaterialField(CORR_MECA_FLEX.getMaterialField(), idx)

    return CALC_CHAMP(RESULTAT=resu_total, CONTRAINTE="SIGM_ELNO")


def calc_load_ct(MODME, ls_D_hom, SIGM11_ff, SIGM22_ff, SIGM12_ff, direction):
    """Compute the body force (ELNO) of a transverse shear corrector.

    For a unit shear force:

    - 31: f = 2/3 s(M11).e1 + 1/3 s(M12).e2
    - 23: f = 2/3 s(M22).e2 + 1/3 s(M12).e1
    with s(M) = sum d s(chi) the stress for a unit bending moment, d = D^-1.

    Arguments:
        MODME (Model): Mechanical model.
        ls_D_hom (dict[float, ndarray]): Flexion matrix D for each pseudo-time value.
        SIGM11_ff (ElasticResult): Stress of the flexion corrector 11.
        SIGM22_ff (ElasticResult): Stress of the flexion corrector 22.
        SIGM12_ff (ElasticResult): Stress of the flexion corrector 12.
        direction (str): 31 or 23.

    Returns:
        MechanicalLoadReal: Load given by an EVOL_CHAR.
    """

    fed = MODME.getFiniteElementDescriptor()

    def as_body_force(SIGM, inst, sigm_ei):
        """sigma.e_i as a FORC_R field."""
        SIGM_INST = SIGM.getField("SIGM_ELNO", value=inst, para="INST")
        map_cmps = dict(zip(sigm_ei, ("FX", "FY", "FZ")))
        sfield = SIGM_INST.toSimpleFieldOnCells().asPhysicalQuantity("FORC_R", map_cmps)
        return sfield.toFieldOnCells(fed, "CHAR_MECA_FR3D3D", "PFR3D3D")

    SIGM_E1 = ("SIXX", "SIXY", "SIXZ")
    SIGM_E2 = ("SIXY", "SIYY", "SIYZ")

    evol_ct = LoadResult()
    evol_ct.allocate(len(ls_D_hom))
    for idx, (inst, D_hom) in enumerate(ls_D_hom.items(), start=1):
        # float Python : numpy.float64 * champ échoue
        d_hom = np.linalg.inv(D_hom).tolist()

        if direction == "31":
            FVOL = (
                2 / 3 * d_hom[0][0] * as_body_force(SIGM11_ff, inst, SIGM_E1)
                + 2 / 3 * d_hom[1][0] * as_body_force(SIGM22_ff, inst, SIGM_E1)
                + 1 / 3 * d_hom[2][2] * as_body_force(SIGM12_ff, inst, SIGM_E2)
            )
        elif direction == "23":
            FVOL = (
                2 / 3 * d_hom[0][1] * as_body_force(SIGM11_ff, inst, SIGM_E2)
                + 2 / 3 * d_hom[1][1] * as_body_force(SIGM22_ff, inst, SIGM_E2)
                + 1 / 3 * d_hom[2][2] * as_body_force(SIGM12_ff, inst, SIGM_E1)
            )
        else:
            ASSERT(False)

        evol_ct.setField(FVOL, "FVOL_3D", idx)
        evol_ct.setTime(inst, idx)
        evol_ct.setModel(MODME, idx)

    return AFFE_CHAR_MECA(MODELE=MODME, EVOL_CHAR=evol_ct)


def calc_corr_plaque_ct(MODME, CHMATME, L_INST, ls_D_hom, **fields):
    """Transverse shear correctors (Lebée and Sab method).

    The half VER is loaded by the body force of `calc_load_ct`, with free upper face and no
    prescribed strain. The load has the parity of the flexion: DX = DY = 0 on the mid-plane.

    Arguments:
        MODME (Model): Mechanical model.
        CHMATME (MaterialField): Mechanical material field.
        L_INST (ListOfFloats): Pseudo-time values (values of the command variable).
        ls_D_hom (dict[float, ndarray]): Flexion matrix D for each pseudo-time value.
        **fields (ElasticResult): Correctors of the PLAQUE case.

    Returns:
        ElasticResultDict: CORR_MECA31_CT and CORR_MECA23_CT.
    """

    ANTI_MECA_31 = AFFE_CHAR_CINE(
        MODELE=MODME,
        MECA_IMPO=(
            _F(GROUP_MA="face_xmin", DZ=0.0),
            _F(GROUP_MA="face_ymin", DY=0.0),
            _F(GROUP_MA="face_zmin", DX=0.0, DY=0.0),
            _F(GROUP_MA="face_xmax", DZ=0.0),
            _F(GROUP_MA="face_ymax", DY=0.0),
        ),
    )

    ANTI_MECA_23 = AFFE_CHAR_CINE(
        MODELE=MODME,
        MECA_IMPO=(
            _F(GROUP_MA="face_ymin", DZ=0.0),
            _F(GROUP_MA="face_xmin", DX=0.0),
            _F(GROUP_MA="face_zmin", DX=0.0, DY=0.0),
            _F(GROUP_MA="face_ymax", DZ=0.0),
            _F(GROUP_MA="face_xmax", DX=0.0),
        ),
    )

    # Contraintes des correcteurs de FLEXION
    # ======================================================================

    mesh = MODME.getMesh()

    U0_11_ff = create_flexion_displacement(mesh, "11")
    U0_22_ff = create_flexion_displacement(mesh, "22")
    U0_12_ff = create_flexion_displacement(mesh, "12")

    SIGM11_ff = calc_flexion_stress(fields["CORR_MECA11_FLEX"], U0_11_ff)
    SIGM22_ff = calc_flexion_stress(fields["CORR_MECA22_FLEX"], U0_22_ff)
    SIGM12_ff = calc_flexion_stress(fields["CORR_MECA12_FLEX"], U0_12_ff)

    # Chargements pour calcul des correcteurs de CISAILLEMENT TRANSVERSE
    # ======================================================================

    CHAR31_ct = calc_load_ct(MODME, ls_D_hom, SIGM11_ff, SIGM22_ff, SIGM12_ff, "31")
    CHAR23_ct = calc_load_ct(MODME, ls_D_hom, SIGM11_ff, SIGM22_ff, SIGM12_ff, "23")

    # Calcul des correcteurs MECANIQUES de CISAILLEMENT TRANSVERSE
    # ======================================================================

    elas_fields = ElasticResultDict()

    elas_fields["CORR_MECA31_CT"] = MECA_STATIQUE(
        MODELE=MODME,
        CHAM_MATER=CHMATME,
        LIST_INST=L_INST,
        EXCIT=(_F(CHARGE=CHAR31_ct), _F(CHARGE=ANTI_MECA_31)),
        OPTION="SANS",
    )

    elas_fields["CORR_MECA23_CT"] = MECA_STATIQUE(
        MODELE=MODME,
        CHAM_MATER=CHMATME,
        LIST_INST=L_INST,
        EXCIT=(_F(CHARGE=CHAR23_ct), _F(CHARGE=ANTI_MECA_23)),
        OPTION="SANS",
    )

    return elas_fields


def calc_tabpara_plaque_ct(tabpara, volume_ver, ls_group_ma, ep_ver, **fields):
    """Add the transverse shear stiffness to the table of the PLAQUE case.

    CISA = 1 / f, with f the strain energy of the shear corrector per unit area.

    Arguments:
        tabpara (Table): Table of the PLAQUE case.
        volume_ver (float): Volume of the half VER, cavities included.
        ls_group_ma (list[str]): Groups where properties are prescribed.
        ep_ver (float): Thickness of the half VER.
        **fields (ElasticResult): Transverse shear correctors.

    Returns:
        tuple: Shear matrix for each value of the command variable (*dict[float, ndarray]*)
        and table of all the homogeneous parameters (*Table*).
    """

    CORR_MECA31_CT = fields["CORR_MECA31_CT"]
    CORR_MECA23_CT = fields["CORR_MECA23_CT"]

    insts_meca = CORR_MECA31_CT.getAccessParameters()["INST"]

    table = tabpara.EXTR_TABLE()
    dictpara = {para: list(table.values()[para]) for para in table.para}
    ASSERT(len(insts_meca) == len(dictpara["CISA_L"]))

    h = ep_ver
    ls_G_hom = {}

    for i, inst_meca in enumerate(insts_meca):
        work_meca_31_31_ct = utilities.cross_work(
            CORR_MECA31_CT, CORR_MECA31_CT, inst_meca, ls_group_ma
        )
        work_meca_23_23_ct = utilities.cross_work(
            CORR_MECA23_CT, CORR_MECA23_CT, inst_meca, ls_group_ma
        )

        G11_hom = 1 / ((2 * h / volume_ver) * work_meca_31_31_ct)
        G22_hom = 1 / ((2 * h / volume_ver) * work_meca_23_23_ct)

        # fmt: off
        G_hom = np.array([[G11_hom,   0       ],
                          [0,         G22_hom ]])
        # fmt: on

        ls_G_hom[inst_meca] = G_hom

        logger.debug(f"<HOMO-WORK-CT><V {inst_meca}>: MECA_31 {work_meca_31_31_ct}")
        logger.debug(f"<HOMO-WORK-CT><V {inst_meca}>: MECA_23 {work_meca_23_23_ct}")

        dictpara["CISA_L"][i] = G11_hom
        dictpara["CISA_T"][i] = G22_hom

    tabpara = CREA_TABLE(LISTE=[_F(PARA=para, LISTE_R=values) for para, values in dictpara.items()])

    return ls_G_hom, tabpara
