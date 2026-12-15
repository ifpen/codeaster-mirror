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
subroutine carcha_wrap(fieldType, resultType, fieldQuantity, fieldSupport, option, param, iret)
!
    implicit none
!
#include "jeveux.h"
#include "asterfort/carcha.h"
#include "asterfort/jenonu.h"
#include "asterfort/jenuno.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnom.h"
#include "asterfort/jexnum.h"
!
    character(len=16), intent(in) :: fieldType
    character(len=16), intent(in) :: resultType
    character(len=8), intent(out) :: fieldQuantity
    character(len=4), intent(out) :: fieldSupport
    character(len=24), intent(out) :: option
    character(len=8), intent(out) :: param
    integer(kind=8), intent(out) :: iret
!
! --------------------------------------------------------------------------------------------------
!
! Get parameters for a field (see carcha), without error for an unknown field
!
! When carcha does not give an option, the option with the name of the field is used if it
! exists (the option that computed the field), the parameter is then left blank. If carcha
! does not give the quantity, it is the real quantity of an output parameter of this option.
!
! In  resultType       : type of result (blank if unknown)
! Out iret             : 0 if the field is known, 1 otherwise
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8) :: iopt, nbchar, iadesc, nbin, nbout, kk
    character(len=8) :: nomgd
!
! --------------------------------------------------------------------------------------------------
!
    if (resultType .eq. ' ') then
        call carcha(fieldType, fieldQuantity, fieldSupport, option, param, iret)
    else
        call carcha(fieldType, fieldQuantity, fieldSupport, option, param, iret, resultType)
    end if
    if (option .eq. ' ') then
        call jenonu(jexnom('&CATA.OP.NOMOPT', fieldType), iopt)
        if (iopt .gt. 0) then
            option = fieldType
            param = ' '
            if (iret .ne. 0) then
                iret = 0
                nbchar = len_trim(fieldType)
                fieldSupport = fieldType(nbchar-3:nbchar)
            end if
            if (fieldQuantity .eq. ' ') then
                call jeveuo(jexnum('&CATA.OP.DESCOPT', iopt), 'L', iadesc)
                nbin = zi(iadesc-1+2)
                nbout = zi(iadesc-1+3)
                do kk = 1, nbout
                    call jenuno(jexnum('&CATA.GD.NOMGD', zi(iadesc-1+4+nbin+kk)), nomgd)
                    if (nomgd(len_trim(nomgd)-1:) .eq. '_R') then
                        fieldQuantity = nomgd
                        exit
                    end if
                end do
            end if
        end if
    end if
!
end subroutine
