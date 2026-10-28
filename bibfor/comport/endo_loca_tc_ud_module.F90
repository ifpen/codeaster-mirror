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

module endo_loca_tc_ud_module

    use endo_loca_tc_1d_module, only: LAW_1D => ENDO_LOCA_TC_1D

    use tenseur_dime_module, only: proten

    implicit none
    private
    public:: ENDO_LOCA_TC_UD

#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterc/r8vide.h"
! --------------------------------------------------------------------------------------------------

    type ENDO_LOCA_TC_UD
        private
        integer(kind=8)             :: ndimsi
        type(LAW_1D)                :: eff_law
        real(kind=8), allocatable   :: tud(:)
    contains
        procedure, pass, public     :: Init
        procedure, pass, public     :: Integrate
    end type ENDO_LOCA_TC_UD

contains

! ==================================================================================================
!  OBJECT CREATION AND INITIALISATION
! ==================================================================================================

    subroutine Init(self, ndimsi, option, fami, kpg, ksp, imate, deltat, itemax, precvg, angmas)

        implicit none
        class(ENDO_LOCA_TC_UD), intent(out) :: self
        integer(kind=8), intent(in)         :: kpg, ksp, imate, itemax, ndimsi
        real(kind=8), intent(in)            :: deltat, precvg, angmas(:)
        character(len=16), intent(in)       :: option
        character(len=*), intent(in)        :: fami
! --------------------------------------------------------------------------------------------------
! ndimsi    symmetric tensor dimension (2*ndim)
! option    computation option
! fami      Gauss point set
! kpg       Gauss point number
! ksp       Layer number (for structure elements)
! imate     material pointer
! deltat    time increment
! itemax    max number of iterations for the solver
! precvg    required accuracy (with respect to stress level))
! angmas    local frame angles (with respect to the current frame of the strain tensor)
! --------------------------------------------------------------------------------------------------
        real(kind=8), parameter:: rac2 = sqrt(2.d0)
! --------------------------------------------------------------------------------------------------
        real(kind=8):: ud(3)
! --------------------------------------------------------------------------------------------------
        self%ndimsi = ndimsi
        call self%eff_law%Init(option, fami, kpg, ksp, imate, deltat, itemax, precvg)

        ! Vecteur le long de la direction de la loi, dans le meme repere que la deformation
        ASSERT(angmas(1) .ne. r8vide())
        ASSERT(angmas(2) .ne. r8vide())
        ud(1) = cos(angmas(2))*cos(angmas(1))
        ud(2) = cos(angmas(2))*sin(angmas(1))
        ud(3) = -sin(angmas(2))

        ! Produit tensoriel ud * ud
        ASSERT(ndimsi .ge. 4)
        allocate (self%tud(ndimsi))
        self%tud(1) = ud(1)*ud(1)
        self%tud(2) = ud(2)*ud(2)
        self%tud(3) = ud(3)*ud(3)
        self%tud(4) = rac2*ud(1)*ud(2)
        if (self%ndimsi .eq. 6) then
            self%tud(5) = rac2*ud(1)*ud(3)
            self%tud(6) = rac2*ud(2)*ud(3)
        end if

    end subroutine Init

! ==================================================================================================
!  INTEGRATION OF ENDO_LOCA_TC (MAIN ROUTINE)
! ==================================================================================================

    function Integrate(self, eps, deps, vim, sig, vip, dsde) result(codret)

        implicit none
        class(ENDO_LOCA_TC_UD), intent(inout)  :: self
        real(kind=8), intent(in)                :: eps(:), deps(:), vim(:)
        real(kind=8), intent(out)               :: sig(:), vip(:), dsde(:, :)
        integer(kind=8)                         :: codret
! --------------------------------------------------------------------------------------------------
! eps    current strain
! deps   strain increment
! vim    internal variables at the beginning of the time step
! sig    stress at the end of the time step
! vip    internal variables at the end of the time step
! dsde   tangent matrix (ndimsi,ndimsi)
! codret return code -> 0 if OK
! --------------------------------------------------------------------------------------------------
        real(kind=8):: eps1d, deps1d, sig1d, dsde1d
! --------------------------------------------------------------------------------------------------

        ! Deformation 1D dans la direction de la loi
        eps1d = dot_product(eps, self%tud)
        deps1d = dot_product(deps, self%tud)

        ! Loi 1D
        codret = self%eff_law%Integrate(eps1d, deps1d, vim, sig1d, vip, dsde1d)
        if (codret .ne. 0) goto 999

        ! Contraintes et matrice tangente 3D (ou 2D)
        sig = sig1d*self%tud
        dsde = dsde1d*proten(self%tud, self%tud)

999     continue
    end function Integrate

end module endo_loca_tc_ud_module
