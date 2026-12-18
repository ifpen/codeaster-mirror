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
subroutine peritv(tablOut, field, lLocal, lResult, numeStore, inst, &
                  name, entity, nbCell, listCell, lnrsr0)
!
    implicit none
!
#include "asterf_types.h"
#include "asterfort/int_to_char8.h"
#include "asterfort/memaxm.h"
#include "asterfort/memoy.h"
#include "asterfort/tbajli.h"
!
    character(len=*), intent(in) :: tablOut
    character(len=19), intent(in) :: field
    aster_logical, intent(in) :: lLocal, lResult
    integer(kind=8), intent(in) :: numeStore
    real(kind=8), intent(in) :: inst
    character(len=*), intent(in) :: name, entity
    integer(kind=8), intent(in) :: nbCell, listCell(*)
    real(kind=8), intent(inout) :: lnrsr0
!
! --------------------------------------------------------------------------------------------------
!
! POST_ELEM / RICE_TRACEY
!
! Compute the growth rate on a set of cells and add the row in the table
!
! --------------------------------------------------------------------------------------------------
!
! In  tablOut          : output table
! In  field            : elementary field of option RICE_TRACEY
! In  lLocal           : maximum on the cells, else integration of the mean values
! In  lResult          : table with storing index and time
! In  numeStore, inst  : storing index and time
! In  name, entity     : name and type (TOUT, GROUP_MA or MAILLE) of the set of cells
! In  nbCell, listCell : cells (nbCell = 0: all the cells of the field)
! IO  lnrsr0           : logarithm of the growth rate of this set of cells
!
! --------------------------------------------------------------------------------------------------
!
    character(len=16), parameter :: paraName(6) = (/ &
                                    'NUME_ORDRE      ', 'INST            ', &
                                    'LIEU            ', 'ENTITE          ', &
                                    'TX_CROIS_CAVITES', 'VOLUME_CONCERNE '/)
    character(len=8), parameter :: cmpName(3) = (/'RSR0  ', 'VOLU  ', 'NUMEMA'/)
    complex(kind=8), parameter :: c16b = (0.d0, 0.d0)
    character(len=24) :: valk(2)
    real(kind=8) :: valr(3), vale(3), depseq(2)
!
! --------------------------------------------------------------------------------------------------
!
    valk(1) = name
    valk(2) = entity
    valr(1) = inst
    if (lLocal) then
        call memaxm('MAX', field, 'RSR0', 3, cmpName, vale, nbCell, listCell)
        valr(2:3) = vale(1:2)
        valk(1) = int_to_char8(nint(vale(3), 8))
        valk(2) = 'MAILLE'
    else
! ----- Mean values of the triaxiality (1) and of the plastic strain increment (5)
        call memoy(field, 1, field, 3, vale, nbCell, listCell)
        call memoy(field, 5, field, 3, depseq, nbCell, listCell)
        lnrsr0 = lnrsr0+0.283d0*sign(1.d0, vale(1))*exp(1.5d0*abs(vale(1)))*depseq(1)
        valr(2) = exp(lnrsr0)
        valr(3) = vale(2)
    end if
!
    if (lResult) then
        call tbajli(tablOut, 6, paraName, [numeStore], valr, [c16b], valk, 0)
    else
        call tbajli(tablOut, 4, paraName(3), [numeStore], valr(2), [c16b], valk, 0)
    end if
!
end subroutine
