! --------------------------------------------------------------------
! Copyright (C) 1991 - 2026 - EDF - www.code-aster.org
! This file is part of code_aster.
!
! code_aster is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! code_aster is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with code_aster.  If not, see <http://www.gnu.org/licenses/>.
! --------------------------------------------------------------------
!
subroutine carcha(fieldType, fieldQuantity, fieldSupport, option, param, iret, &
                  resultType)
!
    implicit none
!
#include "asterfort/assert.h"
#include "asterfort/utmess.h"
!
    character(len=16), intent(in) :: fieldType
    character(len=8), intent(out) :: fieldQuantity
    character(len=4), intent(out) :: fieldSupport
    character(len=24), intent(out) :: option
    character(len=8), intent(out) :: param
    integer(kind=8), optional, intent(out) :: iret
    character(len=*), optional, intent(in) :: resultType
!
! --------------------------------------------------------------------------------------------------
!
! LIRE_RESU
!
! Get parameters for a field
!
! --------------------------------------------------------------------------------------------------
!
! In  fieldType        : type of field (DEPL, SIEF, EPSI, ...)
! Out fieldQuantity    : physical components of field (DEPL_R, SIEF_R, ...)
! Out fieldSupport     : cell support of field (NOEU, ELNO, ELEM, ...)
! Out option           : name of finite element option to manage ELGA fiels
! Out param            : name of finite element input parameter to manage ELGA fiels
! In  resultType       : type of result (EVOL_CHAR, ACOU_HARMO...). The same name may have a
!                        different meaning: PRES is the unknown of acoustics (on nodes) and
!                        a load in EVOL_CHAR. Without result type, the support of a load is
!                        the one read by LIRE_RESU (ELEM).
!
! --------------------------------------------------------------------------------------------------
!
    option = ' '
    param = ' '
    if (present(iret)) iret = 0
    fieldQuantity = ' '
    fieldSupport = ' '

    if (fieldType .eq. 'TEMP') then
        fieldQuantity = 'TEMP_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'HHO_TEMP') then
        fieldQuantity = 'TEMP_R '
        fieldSupport = 'NOEU'
    elseif (fieldType .eq. 'SECH') then
        fieldQuantity = 'TEMP_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'PRES') then
        fieldQuantity = 'PRES_R  '
        fieldSupport = 'ELEM'
    else if (fieldType .eq. 'IRRA') then
        fieldQuantity = 'IRRA_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'DEPL') then
        fieldQuantity = 'DEPL_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'HHO_DEPL') then
        fieldQuantity = 'DEPL_R '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'CONT_NOEU') then
        fieldQuantity = 'INFC_R '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'PTOT') then
        fieldQuantity = 'DEPL_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'VITE') then
        fieldQuantity = 'DEPL_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'HHO_VITE') then
        fieldQuantity = 'DEPL_R '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'ACCE') then
        fieldQuantity = 'DEPL_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'HHO_ACCE') then
        fieldQuantity = 'DEPL_R '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'FORC_NODA') then
        fieldQuantity = 'DEPL_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'REAC_NODA') then
        fieldQuantity = 'DEPL_R  '
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'SIEF_ELGA') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'ELGA'
        option = 'RAPH_MECA'
        param = 'PCONTPR'
    else if (fieldType .eq. 'SIEQ_ELGA') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'ELGA'
        option = 'SIEQ_ELGA'
        param = 'PCONTEQ'
    else if (fieldType .eq. 'SIEF_ELNO') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'ELNO'
        option = 'SIEF_ELNO'
        param = 'PSIEFNOR'
    else if (fieldType .eq. 'SIEQ_ELNO') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'ELNO'
        option = 'SIEQ_ELNO'
    else if (fieldType .eq. 'SIEF_NOEU') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'SIGM_ELNO') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'ELNO'
    else if (fieldType .eq. 'SIGM_NOEU') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'SIEQ_NOEU') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'NOEU'
        option = 'SIEQ_NOEU'
    else if (fieldType .eq. 'EFGE_ELNO') then
        fieldQuantity = 'SIEF_R'
        fieldSupport = 'ELNO'
        option = 'EFGE_ELNO'
    else if (fieldType .eq. 'EPSI_ELGA') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELGA'
        option = 'EPSI_ELGA'
        param = 'PDEFOPG'
    else if (fieldType .eq. 'EPMQ_ELGA') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELGA'
        option = 'EPMQ_ELGA'
        param = 'PDEFOEQ'
    else if (fieldType .eq. 'EPEQ_ELGA') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELGA'
        option = 'EPEQ_ELGA'
        param = 'PDEFOEQ'
    else if (fieldType .eq. 'EPSG_ELGA') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELGA'
        option = 'EPSG_ELGA'
        param = 'PDEFOPG'
    else if (fieldType .eq. 'EPSI_ELNO') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELNO'
        option = 'EPSI_ELNO'
        param = 'PDEFONO'
    else if (fieldType .eq. 'EPSA_ELNO') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELNO'
        option = 'EPSI_ELNO'
        param = 'PDEFONO'
    else if (fieldType .eq. 'EPSP_ELNO') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELNO'
        option = 'EPSP_ELNO'
        param = 'PDEFONO'
    else if (fieldType .eq. 'EPSP_ELGA') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELGA'
        option = 'EPSP_ELGA'
        param = 'PDEFOPG'
    else if (fieldType .eq. 'EPSI_NOEU') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'DIVU') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'EPSA_NOEU') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'EPME_ELNO') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'ELNO'
    else if (fieldType .eq. 'EPME_NOEU') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'FLUX_NOEU') then
        fieldQuantity = 'FLUX_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'GRAT_NOEU') then
        fieldQuantity = 'GRAT_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'VARI_ELGA') then
        fieldQuantity = 'VARI_R'
        fieldSupport = 'ELGA'
        option = 'RAPH_MECA'
        param = 'PVARIPR'
    else if (fieldType .eq. 'VARI_ELNO') then
        fieldQuantity = 'VARI_R'
        fieldSupport = 'ELNO'
        option = 'VARI_ELNO'
        param = 'PVARINR'
    else if (fieldType .eq. 'VARI_NOEU') then
        fieldQuantity = 'VAR2_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'STRX_ELGA') then
        fieldQuantity = 'STRX_R'
        fieldSupport = 'ELGA'
        option = 'RAPH_MECA'
        param = 'PSTRXMR'
    else if (fieldType .eq. 'HYDR_ELGA') then
        fieldQuantity = 'HYDR_R'
        fieldSupport = 'ELGA'
        option = 'HYDR_ELGA'
        param = 'PHYDRMR'
    else if (fieldType .eq. 'HYDR_ELNO') then
        fieldQuantity = 'HYDR_R'
        fieldSupport = 'ELNO'
    else if (fieldType .eq. 'META_ELNO') then
        fieldQuantity = 'VAR2_R'
        fieldSupport = 'ELNO'
    else if (fieldType .eq. 'HYDR_NOEU') then
        fieldQuantity = 'HYDR_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'ERME_ELEM') then
        fieldQuantity = 'ERRE_R'
        fieldSupport = 'ELEM'
    else if (fieldType .eq. 'ERZ1_ELEM' .or. fieldType .eq. 'ERZ2_ELEM') then
        fieldQuantity = 'ERRE_R'
        fieldSupport = 'ELEM'
        option = 'CALC_ESTI_ERRE'
        param = 'PERREUR'
    else if (fieldType .eq. 'QIZ1_ELEM' .or. fieldType .eq. 'QIZ2_ELEM') then
        fieldQuantity = 'ERRE_R'
        fieldSupport = 'ELEM'
        option = 'ERRE_QIZZ'
        param = 'PERREUR'
    else if (fieldType .eq. 'FSUR_3D') then
        fieldQuantity = 'FORC_R'
        fieldSupport = 'ELEM'
    else if (fieldType .eq. 'FSUR_2D') then
        fieldQuantity = 'FORC_R'
        fieldSupport = 'ELEM'
    else if (fieldType .eq. 'FVOL_3D') then
        fieldQuantity = 'FORC_R'
        fieldSupport = 'ELEM'
    else if (fieldType .eq. 'FVOL_2D') then
        fieldQuantity = 'FORC_R'
        fieldSupport = 'ELEM'
    else if (fieldType .eq. 'FLUN') then
        fieldQuantity = 'FLUN_R'
        fieldSupport = 'ELEM'
    else if (fieldType .eq. 'VITE_VENT') then
        fieldQuantity = 'DEPL_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'DEPL_ABSOLU' .or. fieldType .eq. 'VITE_ABSOLU' .or. &
             fieldType .eq. 'ACCE_ABSOLU') then
        fieldQuantity = 'DEPL_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'DEPL_VIBR' .or. fieldType .eq. 'MODE_FLAMB' .or. &
             fieldType .eq. 'MODE_STAB') then
        fieldQuantity = 'DEPL_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'FORC_EXTE' .or. fieldType .eq. 'FORC_AMOR' .or. &
             fieldType .eq. 'FORC_LIAI') then
        fieldQuantity = 'DEPL_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'NEUT') then
        fieldQuantity = 'NEUT_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'T_EXT') then
        fieldQuantity = 'TEMP_R'
        fieldSupport = 'ELEM'
        option = 'CHAR_THER_ECHA_R'
        param = 'PT_EXTR'
    else if (fieldType .eq. 'COEF_H') then
        fieldQuantity = 'COEH_R'
        fieldSupport = 'ELEM'
        option = 'CHAR_THER_ECHA_R'
        param = 'PCOEFHR'
    else if (fieldType .eq. 'EPSG_NOEU') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'EPVC_NOEU') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'EPFP_NOEU') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'NOEU'
    else if (fieldType .eq. 'EPFD_NOEU') then
        fieldQuantity = 'EPSI_R'
        fieldSupport = 'NOEU'
    else
        if (present(iret)) then
            iret = 1
            goto 99
        end if
        call utmess('F', 'RESULT2_94', sk=fieldType)
    end if
!
    if (fieldSupport .eq. 'ELGA') then
        ASSERT(option .ne. ' ')
        ASSERT(param .ne. ' ')
    end if
!
! - Meaning depending on the type of result
!
    if (present(resultType)) then
        if (resultType .eq. 'ACOU_HARMO' .or. resultType .eq. 'MODE_ACOU') then
            if (fieldType .eq. 'PRES') then
                fieldSupport = 'NOEU'
            end if
        else if (resultType .eq. 'EVOL_CHAR') then
! --------- chargements : entrées des calculs élémentaires, de nature libre (carte, champ aux
!           noeuds ou aux éléments), donnée par le champ lui-même ; l'option et le paramètre
!           (option du chargement) ne valent que pour un champ ELEM
            if (fieldType .eq. 'PRES' .or. fieldType .eq. 'FSUR_2D' .or. &
                fieldType .eq. 'FSUR_3D' .or. fieldType .eq. 'FVOL_2D' .or. &
                fieldType .eq. 'FVOL_3D' .or. fieldType .eq. 'T_EXT' .or. &
                fieldType .eq. 'COEF_H' .or. fieldType .eq. 'FLUN') then
                fieldSupport = ' '
            end if
        else if (resultType .eq. 'EVOL_VARC') then
! --------- variables de commande : NEUT de nature libre, donnée par le champ lui-même
            if (fieldType .eq. 'NEUT') then
                fieldSupport = ' '
            end if
        end if
    end if
!
99  continue
end subroutine
