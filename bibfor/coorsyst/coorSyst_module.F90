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
! ==================================================================================================
!
! Module for management of coordinates system
!
! ==================================================================================================
module coorSyst_module
! ==================================================================================================
    use plate_type
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: setOrieFields, hasOrieField, getOrieField
! ==================================================================================================
    private
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/tecach.h"
#include "asterfort/jeexin.h"
#include "asterfort/exisd.h"
#include "asterfort/jeveuo.h"
#include "asterfort/utmess.h"
#include "jeveux.h"
#include "MeshTypes_type.h"
! ==================================================================================================
contains
! ==================================================================================================
! --------------------------------------------------------------------------------------------------
!
! getOrientationdName
!
! Get orientation field name
!
! --------------------------------------------------------------------------------------------------
    subroutine getOrientationdName(caraElemZ, materFieldZ,  nochamo)
!   ------------------------------------------------------------------------------------------------
! ------ Parameters
        character(len=*), intent(in) :: caraElemZ, materFieldZ
        character(len=24), intent(out) :: nochamo
! ------ Local
        integer(kind=8) :: iret, jvRepere
        aster_logical :: lAffe, lCara
!   ------------------------------------------------------------------------------------------------
        nochamo = ' '

        call exisd('CHAMP_GD', caraElemZ(1:8)//'.CARMASSI', iret)
        lCara = ASTER_FALSE
        if (iret .ne. 0) then
            nochamo = caraElemZ(1:8)//'.CARMASSI'
            lCara = ASTER_TRUE
        end if

        call jeexin(materFieldZ(1:8)//'.REPERE', iret)
        lAffe = ASTER_FALSE
        if (iret .ne. 0) then
            call jeveuo(materFieldZ(1:8)//'.REPERE', 'L', jvRepere)
            nochamo = zk8(jvRepere)
            lAffe = ASTER_TRUE
        end if

        if (lAffe .and. lCara) then
!           Orientation field is repeated
            call utmess('F', "MATERIAL1_16")
        end if
!
! --------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! setOrieFields
!
! Set orientation fields in input fields (computation)
!
! --------------------------------------------------------------------------------------------------
    subroutine setOrieFields(nbFieldInMax, lpain, lchin, &
                             nbFieldIn, caraElemZ_, materFieldZ_, &
                             caorienZ_, cacoqueZ_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: nbFieldInMax
        character(len=*), intent(inout) :: lpain(nbFieldInMax)
        character(len=*), intent(inout) :: lchin(nbFieldInMax)
        integer(kind=8), intent(inout) :: nbFieldIn
        character(len=*), optional, intent(in) :: caraElemZ_, materFieldZ_
        character(len=*), optional, intent(in) :: caorienZ_, cacoqueZ_
! ----- Local
        character(len=24) :: nochamo
        character(len=8) :: caraElem, materField
        integer(kind=8) :: nbFieldAdd
!   ------------------------------------------------------------------------------------------------
!
        caraElem = caraElemZ_
        materField = materFieldZ_
        nbFieldAdd = 3
        ASSERT(nbFieldIn+nbFieldAdd .le. nbFieldInMax)
        lpain(nbFieldIn+1) = 'PCAORIE'
        if (present(caorienZ_)) then
            lchin(nbFieldIn+1) = caorienZ_
        else
            lchin(nbFieldIn+1) = caraElem(1:8)//'.CARORIEN'
        end if
        lpain(nbFieldIn+2) = 'PCACOQU'
        if (present(cacoqueZ_)) then
            lchin(nbFieldIn+2) = cacoqueZ_
        else
            lchin(nbFieldIn+2) = caraElem(1:8)//'.CARCOQUE'
        end if
        lpain(nbFieldIn+3) = 'PCAMASS'

        call getOrientationdName(caraElem, materField, nochamo)
        lchin(nbFieldIn+3) = nochamo
        nbFieldIn = nbFieldIn+nbFieldAdd
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! getOrieField
!
! Get orientation fields
!
! --------------------------------------------------------------------------------------------------
    subroutine getOrieField(caraElemZ, materFieldZ, paraNameZ, fieldName)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=*), intent(in) :: caraElemZ, materFieldZ, paraNameZ
        character(len=24), intent(out) :: fieldName
!   ------------------------------------------------------------------------------------------------
!
        fieldName = " "
        if (paraNameZ .eq. '.CARORIEN') then
            fieldName = caraElemZ(1:8)//'.CARORIEN'
        elseif (paraNameZ .eq. '.CARCOQUE') then
            fieldName = caraElemZ(1:8)//'.CARCOQUE'
        elseif (paraNameZ .eq. '.CARMASSI') then
            call getOrientationdName(caraElemZ, materFieldZ, fieldName)
        else
            ASSERT(ASTER_FALSE)
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! hasOrieField
!
! Detect orientation fields in input fields
!
! --------------------------------------------------------------------------------------------------
    function hasOrieField(jvCamass_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        aster_logical :: hasOrieField
        integer(kind=8), optional, intent(out) :: jvCamass_
! ----- Local
        integer(kind=8) :: jvCamass
        integer(kind=8) :: iret, jtab(7)
!   ------------------------------------------------------------------------------------------------
!
        jvCamass = 0
        hasOrieField = ASTER_FALSE
        call tecach('NNO', 'PCAMASS', 'L', iret, nval=1, itab=jtab)
        if (iret .eq. 0) then
            jvCamass = jtab(1)
            hasOrieField = ASTER_TRUE
        else
            jvCamass = 0
            hasOrieField = ASTER_FALSE
        end if
        if (present(jvCamass_)) then
            jvCamass_ = jvCamass
        end if
!
!   ------------------------------------------------------------------------------------------------
    end function
!===================================================================================================
!===================================================================================================
!===================================================================================================
!===================================================================================================
!
end module coorSyst_module
