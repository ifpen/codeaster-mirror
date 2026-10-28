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

module endo_loca_tc_1d_module

    use endo_loca_tc_nu0_module, only: ENDO_LOCA_TC_NU0

    implicit none
    private
    public:: ENDO_LOCA_TC_1D

#include "asterf_types.h"

! --------------------------------------------------------------------------------------------------
    integer(kind=8), parameter:: NDIMSI = 4

    type ENDO_LOCA_TC_1D
        private
        type(ENDO_LOCA_TC_NU0)         :: eff_law
    contains
        procedure, pass, public :: Init
        procedure, pass, public :: Integrate
    end type ENDO_LOCA_TC_1D

contains

! ==================================================================================================
!  OBJECT CREATION AND INITIALISATION
! ==================================================================================================

    subroutine Init(self, option, fami, kpg, ksp, imate, deltat, itemax, precvg)

        implicit none

        class(ENDO_LOCA_TC_1D), intent(out):: self
        integer(kind=8), intent(in)  :: kpg, ksp, imate, itemax
        real(kind=8), intent(in)     :: deltat, precvg
        character(len=16), intent(in):: option
        character(len=*), intent(in) :: fami
! --------------------------------------------------------------------------------------------------
! option    computation option
! fami      Gauss point set
! kpg       Gauss point number
! ksp       Layer number (for structure elements)
! imate     material pointer
! deltat    time increment
! itemax    max number of iterations for the solver
! precvg    required accuracy (with respect to stress level))
! --------------------------------------------------------------------------------------------------
        call self%eff_law%Init(NDIMSI, option, fami, kpg, ksp, imate, deltat, itemax, precvg)

    end subroutine Init

! ==================================================================================================
!  CONSTITUTIVE LAW INTEGRATION
! ==================================================================================================

    function Integrate(self, eps, deps, vim, sig, vip, dsde) result(codret)

        implicit none

        class(ENDO_LOCA_TC_1D), intent(inout)  :: self
        real(kind=8), intent(in)                :: eps, deps, vim(:)
        real(kind=8), intent(out)               :: sig, vip(:), dsde
        integer(kind=8)                         :: codret
! ----------------------------------------------------------------------
! eps   current strain
! deps  strain increment
! vim   internal variables at the beginning of the time step
! sig   stress at the end of the time step
! vip   internal variables at the end of the time step
! dsde  tangent matrix (ndimsi,ndimsi)
! codret return code -> 0 if OK
! --------------------------------------------------------------------------------------------------
        real(kind=8):: eps2d(NDIMSI), deps2d(NDIMSI), sig2d(NDIMSI), dsde2d(NDIMSI, NDIMSI)
! --------------------------------------------------------------------------------------------------

        eps2d = 0.d0
        eps2d(1) = eps
        deps2d = 0.d0
        deps2d(1) = deps

        codret = self%eff_law%Integrate(eps2d, deps2d, vim, sig2d, vip, dsde2d)
        if (codret .ne. 0) goto 999

        sig = sig2d(1)
        dsde = dsde2d(1, 1)

999     continue
    end function Integrate

end module endo_loca_tc_1d_module
