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
#include "asterf_types.h"
!
interface
    subroutine peritv(tablOut, field, lLocal, lResult, numeStore, inst, &
                      name, entity, nbCell, listCell, lnrsr0)
        character(len=*), intent(in) :: tablOut
        character(len=19), intent(in) :: field
        aster_logical, intent(in) :: lLocal, lResult
        integer(kind=8), intent(in) :: numeStore
        real(kind=8), intent(in) :: inst
        character(len=*), intent(in) :: name, entity
        integer(kind=8), intent(in) :: nbCell, listCell(*)
        real(kind=8), intent(inout) :: lnrsr0
    end subroutine peritv
end interface
