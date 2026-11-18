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
subroutine asmama(elemMassZ, elemDiriZ, numeDof, listLoad, asseMassZ)
!
    implicit none
!
#include "asterfort/assert.h"
#include "asterfort/asmatr.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
#include "jeveux.h"
!
    character(len=*), intent(in) :: elemMassZ, elemDiriZ
    character(len=24), intent(in) :: numeDof
    character(len=19), intent(in) :: listLoad
    character(len=*), intent(in) :: asseMassZ
!
! --------------------------------------------------------------------------------------------------
!
! DYNA_NON_LINE - Compute
!
! Assemble mass matrix with Dirichlet matrix (Lagrange multiplier)
!
! --------------------------------------------------------------------------------------------------
!
! In  elemMass         : elementary matrices for mass
! In  elemDiri         : elementary matrices for Dirichlet matrix
! In  numeDof          : name of numbering object (NUME_DDL)
! In  listLoad         : name of datastructure for list of loads
! In  asseMass         : assembled matrix for mass
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8), parameter :: nbMatrMaxi = 2
    integer(kind=8) :: nbMatr
    character(len=19) :: elemDiri, elemMass, listMatr(nbMatrMaxi)
!
! --------------------------------------------------------------------------------------------------
!
    call jemarq()

! - Initializations
    elemDiri = elemDiriZ
    elemMass = elemMassZ
    listMatr = " "
    nbMatr = 0

! - Add mass matrix
    nbMatr = nbMatr+1
    listMatr(nbMatr) = elemMass
    if (elemDiri .ne. ' ') then
        nbMatr = nbMatr+1
        ASSERT(nbMatr .le. 2)
        listMatr(nbMatr) = elemDiri
    end if

! - Assemble matrix
    call asmatr(nbMatr, listMatr, ' ', numeDof, &
                listLoad, 'ZERO', 'V', 1, asseMassZ)
!
    call jedema()
!
end subroutine
