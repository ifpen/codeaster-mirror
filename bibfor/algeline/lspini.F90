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
subroutine lspini(solver)
!
    use solverMngt_module
    implicit none
!
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
!
    character(len=19), intent(in) :: solver
!
! --------------------------------------------------------------------------------------------------
!
! Initialization of LDLT_SP/LDLT_DP preconditionning
!
! --------------------------------------------------------------------------------------------------
!
    character(len=24) :: precondType
!
! --------------------------------------------------------------------------------------------------
!
    call jemarq()

! - Get type of preconditionning (for iterative solver)
    call getPrecond(solver, precondType)

! - Initialization of preconditionning (for iterative solver)
    if (precondType .eq. 'LDLT_SP' .or. precondType .eq. 'LDLT_DP') then
        call initPrecond(solver)
    end if
!
    call jedema()
end subroutine
