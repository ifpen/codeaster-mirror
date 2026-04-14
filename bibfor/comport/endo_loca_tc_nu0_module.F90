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

module endo_loca_tc_nu0_module

    use endo_loca_tc_module
    implicit none

#include "asterfort/utmess.h"
#include "asterc/r8miem.h"

    ! Comme la loi de comportement ENDO_LOCA_TC mais avec une mise à zéro du coefficient de Poisson
    type, extends(ENDO_LOCA_TC), public:: ENDO_LOCA_TC_NU0
    contains
        procedure, pass, public:: Modify_Poisson
    end type

contains

    ! On mettra le coefficient de Poisson à zéro dans toutes la loi de comportement
    subroutine Modify_Poisson(self, nu)
        class(ENDO_LOCA_TC_NU0), intent(in):: self
        real(kind=8), intent(inout):: nu
        if (abs(nu) .gt. r8miem()) then
            call utmess('F', 'COMPOR6_18')
        end if
        nu = 0
    end subroutine

end module endo_loca_tc_nu0_module
