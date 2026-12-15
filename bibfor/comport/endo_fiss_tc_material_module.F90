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

! ==================================================================================================
!  MATERIAL CHARACTERISTICS FOR ENDO_FISS_TC CONSTITUTIVE LAW
! ==================================================================================================

module endo_fiss_tc_material_module

    use endo_rigi_unil_module, only: UNIL_MAT => MATERIAL

    implicit none
    private
    public:: MATERIAL

#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/rcvalb.h"
#include "asterfort/utmess.h"

! --------------------------------------------------------------------------------------------------

    ! Material parameters
    type MATERIAL
        real(kind=8)   :: lambda
        real(kind=8)   :: deuxmu
        real(kind=8)   :: m
        real(kind=8)   :: k
        real(kind=8)   :: p
        real(kind=8)   :: q = 0.d0
        real(kind=8)   :: ft
        real(kind=8)   :: wc
        real(kind=8)   :: gf
        real(kind=8)   :: dc
        real(kind=8)   :: sig0
        real(kind=8)   :: fc
        real(kind=8)   :: xi_0 = 1.d0
        real(kind=8)   :: beta
        real(kind=8)   :: crit_p
        real(kind=8)   :: c
        real(kind=8)   :: r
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

    subroutine Init(self, fami, kpg, ksp, imate, precvg)

        implicit none
        class(MATERIAL), intent(out):: self
        integer(kind=8), intent(in) :: kpg, ksp, imate
        character(len=*), intent(in):: fami
        real(kind=8), intent(in)    :: precvg
! --------------------------------------------------------------------------------------------------
! fami      Gauss point set
! kpg       Gauss point number
! ksp       Layer number (for structure elements)
! imate     material pointer
! precvg    required precision
! --------------------------------------------------------------------------------------------------
        integer(kind=8), parameter:: nbel = 2, nben = 6, nbrg = 3, nbnl = 2
! --------------------------------------------------------------------------------------------------
        integer(kind=8) :: iokel(nbel), ioken(nben), iokrg(nbrg), ioknl(nbnl)
        real(kind=8) :: valel(nbel), valen(nben), valrg(nbrg), valnl(nbnl)
        real(kind=8) :: ec, cvsig, coef_trac, coef_comp
        character(len=16) :: nomel(nbel), nomen(nben), nomrg(nbrg), nomnl(nbnl)
! --------------------------------------------------------------------------------------------------
        data nomel/'E', 'NU'/
        data nomen/'GF', 'COEF_ECRO_TRAC', 'FT', 'SIGM_COMP_SEUIL', 'FC', 'LARG_BANDE'/
        data nomrg/'TAU_VISC_ENDO', 'TAU_VISC_ELAS', 'RIGI_VISC_ELAS'/
        data nomnl/'PENA_LAGR_ABSO', 'PENA_LAGR_RELA'/
! --------------------------------------------------------------------------------------------------

        ! Elasticity
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ELAS', 0, ' ', [0.d0], &
                    nbel, nomel, valel, iokel, 2)

        ! Damage parameters
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ENDO_FISS_TC', 0, ' ', [0.d0], &
                    nben, nomen, valen, ioken, 2)

        ! Viscous regularisation parameter
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ENDO_FISS_TC', 0, ' ', [0.d0], &
                    nbrg, nomrg, valrg, iokrg, iarret=0, nan='NON')

        ! Nonlocal relative augmentation parameters: default = 1.d3*k
        valnl = 0
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'NON_LOCAL', 0, ' ', [0.d0], &
                    nbnl, nomnl, valnl, ioknl, iarret=0, nan='NON')

        ! Material characteristics storage
        self%lambda = valel(1)*valel(2)/((1+valel(2))*(1-2*valel(2)))
        self%deuxmu = valel(1)/(1+valel(2))
        ec = self%lambda+self%deuxmu

        self%unil%lambda = self%lambda
        self%unil%deuxmu = self%deuxmu

        self%gf = valen(1)
        self%p = valen(2)
        self%ft = valen(3)
        self%sig0 = valen(4)
        self%fc = valen(5)
        self%dc = 0.5d0*valen(6)

        self%wc = 0.5d0*self%ft**2/ec
        self%m = 0.75d0*self%gf/(self%dc*self%wc)
        self%k = self%wc*self%m
        self%beta = self%fc/self%sig0
        self%c = 3.d0/8.d0*self%dc*self%gf

        ! Viscous damage
        if (iokrg(1) .eq. 0) then
            self%tau_v = valrg(1)
        end if

        ! Visco-elasticity
        if (iokrg(2) .eq. 0) then
            self%tau_ve = valrg(2)
            self%k_ve = valrg(3)
        end if

        ! Nonlocal augmentation coefficient
        if (ioknl(1) .eq. 0) then
            self%r = valnl(1)
        else if (ioknl(2) .eq. 0) then
            self%r = valnl(2)*self%k
        else
            self%r = 1.d3*self%k
        end if

        ! Admissibilite du jeu de parametres
        if (self%m .lt. self%p+2) call utmess('F', 'COMPOR1_94', nr=2, valr=[self%m, self%p])
        ASSERT(self%ft .gt. 0.d0)
        ASSERT(self%sig0 .gt. self%ft)
        ASSERT(self%beta .gt. 1.d0)
        ASSERT(self%tau_v .ge. 0.d0)
        ASSERT(self%tau_ve .ge. 0.d0)
        ASSERT(self%k_ve .ge. 0.d0)

        ! Calcul des parametres de regularisation en fonction de la precision souhaitee
        cvsig = self%ft*precvg
        self%unil%regbet = cvsig/(self%lambda+self%deuxmu)
        coef_trac = (self%m-self%p-2)/self%m**2*(cvsig/self%ft)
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

end module endo_fiss_tc_material_module
