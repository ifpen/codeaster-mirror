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

module endo_loca_tc_material_module

    use endo_rigi_unil_module, only: UNIL_MAT => MATERIAL

    implicit none
    private
    public:: MATERIAL

#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/rcvalb.h"
#include "asterfort/utmess.h"
#include "asterc/r8gaem.h"
#include "asterc/r8miem.h"
#include "asterc/r8pi.h"
#include "asterc/r8prem.h"
#include "asterc/r8vide.h"
! --------------------------------------------------------------------------------------------------

    ! Material parameters
    type MATERIAL
        real(kind=8)   :: lambda
        real(kind=8)   :: deuxmu
        real(kind=8)   :: omega_bar
        real(kind=8)   :: m0
        real(kind=8)   :: d1
        real(kind=8)   :: r
        real(kind=8)   :: c1
        real(kind=8)   :: cr
        real(kind=8)   :: ft
        real(kind=8)   :: sig0
        real(kind=8)   :: fc
        real(kind=8)   :: xi_0 = 1.d0
        real(kind=8)   :: beta
        real(kind=8)   :: crit_p
        real(kind=8)   :: tau_v = 0.d0
        real(kind=8)   :: tau_ve = 1.d0
        real(kind=8)   :: k_ve = 0.d0
        type(UNIL_MAT) :: unil
    contains
        procedure, pass::  Init
        procedure, pass::  IsViscElas
        procedure, pass::  IsViscEndo
    end type MATERIAL

contains

! ==================================================================================================
!  MATERIAL CHARACTERISTICS (CLASS MATERIAL)
! ==================================================================================================

    subroutine Init(self, fami, kpg, ksp, imate, precvg, zero_poisson_ratio)

        implicit none

        class(MATERIAL), intent(inout):: self
        integer(kind=8), intent(in)   :: kpg, ksp, imate
        character(len=*), intent(in)  :: fami
        real(kind=8), intent(in)      :: precvg
        aster_logical, intent(in)     :: zero_poisson_ratio
! --------------------------------------------------------------------------------------------------
! fami      Gauss point set
! kpg       Gauss point number
! ksp       Layer number (for structure elements)
! imate     material pointer
! precvg    required precision
! zero_poisson_ratio    if true, set Poisson ratio to 0 (for 1D material)
! --------------------------------------------------------------------------------------------------
        integer(kind=8), parameter:: nbel = 2, nben = 5, nbrg = 3
! --------------------------------------------------------------------------------------------------
        integer(kind=8) :: iokel(nbel), ioken(nben), iokrg(nbrg)
        real(kind=8) :: valel(nbel), valen(nben), valrg(nbrg)
        character(len=16) :: nomel(nbel), nomen(nben), nomrg(nbrg)
        real(kind=8):: pi
        real(kind=8):: cvsig, coef_trac, coef_comp
! --------------------------------------------------------------------------------------------------
        data nomel/'E', 'NU'/
        data nomen/'ENER_TRAC_RUPT_N', 'COEF_ECRO_TRAC', 'FT', 'SIGM_COMP_SEUIL', 'FC'/
        data nomrg/'TAU_VISC_ENDO', 'TAU_VISC_ELAS', 'RIGI_VISC_ELAS'/
! --------------------------------------------------------------------------------------------------

        pi = r8pi()

        ! Elasticity
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ELAS', 0, ' ', [0.d0], &
                    nbel, nomel, valel, iokel, 2)

        ! Damage parameters
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ENDO_LOCA_TC', 0, ' ', [0.d0], &
                    nben, nomen, valen, ioken, 2)

        ! Viscous Regularisation parameters
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ENDO_LOCA_TC', 0, ' ', [0.d0], &
                    nbrg, nomrg, valrg, iokrg, 0)

        ! Set Poisson ratio to 0 if required
        if (zero_poisson_ratio) then
            if (abs(valel(2)) .gt. r8miem()) then
                call utmess('F', 'COMPOR6_18')
            end if
            valel(2) = 0.d0
        end if

        self%lambda = valel(1)*valel(2)/((1+valel(2))*(1-2*valel(2)))
        self%deuxmu = valel(1)/(1+valel(2))

        self%omega_bar = valen(1)
        self%m0 = 1.5d0*pi*(valen(2)+2)**(-1.5d0)
        self%d1 = 0.75d0*pi*sqrt(1+valen(2))
        self%r = (2*(self%d1-1)-self%m0)/(2-self%m0)

        self%c1 = 0.5d0*self%omega_bar*self%m0-1
        self%cr = 0.5d0*self%omega_bar*(self%d1-self%m0)

        self%ft = valen(3)
        self%sig0 = valen(4)
        self%fc = valen(5)
        self%beta = self%fc/self%sig0

        ! Viscous damage
        if (iokrg(1) .eq. 0) then
            self%tau_v = valrg(1)
        end if

        ! Visco-elasticity
        if (iokrg(2) .eq. 0) then
            self%tau_ve = valrg(2)
            self%k_ve = valrg(3)
        end if

        self%unil%lambda = self%lambda
        self%unil%deuxmu = self%deuxmu

        ! Admissibilite du jeu de parametres
        if (self%omega_bar*self%m0 .le. 2) call utmess('F', 'COMPOR1_98', sr=self%m0)
        ASSERT(self%ft .gt. 0.d0)
        ASSERT(self%omega_bar .gt. 0.d0)
        ASSERT(self%m0 .gt. 0.d0)
        ASSERT(self%m0 .lt. 2.d0)
        ASSERT(self%d1 .gt. self%m0)
        ASSERT(self%r .gt. 1.d0)
        ASSERT(self%sig0 .gt. self%ft)
        ASSERT(self%beta .gt. 1.d0)
        ASSERT(self%tau_v .ge. 0.d0)

        ! Calcul des parametres de regularisation en fonction de la precision souhaitee
        cvsig = self%ft*precvg
        self%unil%regbet = cvsig/(self%lambda+self%deuxmu)
        coef_trac = (self%m0*self%omega_bar-2)/(self%m0*self%omega_bar)*(cvsig/self%ft)
        coef_comp = cvsig/self%fc
        self%crit_p = log(3.d0)*max((1+coef_trac)/coef_trac, (1+coef_comp)/coef_comp)

    end subroutine Init

    function IsViscElas(self) result(res)
        implicit none
        class(MATERIAL), intent(in):: self
        aster_logical:: res
        res = self%k_ve .ne. 0.d0
    end function IsViscElas

    function IsViscEndo(self) result(res)
        implicit none
        class(MATERIAL), intent(in):: self
        aster_logical:: res
        res = self%tau_v .ne. 0.d0
    end function IsViscEndo

end module endo_loca_tc_material_module
