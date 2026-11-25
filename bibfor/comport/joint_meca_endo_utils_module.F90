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

module joint_meca_endo_utils_module

    implicit none
    private
    public :: MATERIAL, PLASTICITY, Init, &
              compute_state, compute_lam, compute_dlam_da, compute_dlam_ddelta, &
              compute_np, compute_dnp_da, compute_dnp_ddelta, &
              compute_crit, compute_dcrit_da, compute_dcrit_ddelta, &
              compute_H, compute_dH

#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/utmess.h"

    type MATERIAL
        real(kind=8) :: kn, kt, mu, c, Bn, Bt, D1, a_min, m1, m2
    end type MATERIAL

    type PLASTICITY
        integer(kind=8)                         :: ndim
        real(kind=8)                            :: kn, kt, mu, c, Bn, Bt, D1, a_min, m1, m2
        real(kind=8), dimension(:), allocatable :: deltap_m
    end type PLASTICITY

contains

! =====================================================================
!  Création et initialisation de l'objet
! =====================================================================

    function Init(ndim, mat, deltap_m) result(self)

        implicit none

        integer(kind=8), intent(in)   :: ndim
        real(kind=8), intent(in)      :: deltap_m(:)
        type(MATERIAL), intent(in)    :: mat
        type(PLASTICITY)              :: self

        self%kn = mat%kn
        self%kt = mat%kt
        self%mu = mat%mu
        self%c = mat%c
        self%Bn = mat%Bn
        self%Bt = mat%Bt
        self%D1 = mat%D1
        self%a_min = mat%a_min
        self%m1 = mat%m1
        self%m2 = mat%m2
        call check_domain_validity(self)

        ! Lecture de la dimension
        self%ndim = ndim

        ! Lecture du saut plastique précédent
        allocate (self%deltap_m(self%ndim))
        self%deltap_m = deltap_m

    end function Init

! =====================================================================
!  État élastique ou plastique
! =====================================================================

    subroutine compute_state(self, delta, a, ip)

        implicit none

        type(PLASTICITY), intent(in) :: self
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        integer(kind=8), intent(out) :: ip

        real(kind=8) :: H, crit_plas, crit_edge
        real(kind=8) :: X(self%ndim), Xn, Xq
        call compute_X(self, delta, a, X, Xn, Xq)

        crit_plas = Xq+self%mu*Xn-self%c
        if (crit_plas .le. 0.d0) then
            ip = 0
            return
        end if
        if (a .le. 0.d0) then
            crit_edge = Xq-self%Bt*crit_plas/(self%Bt+self%mu**2*self%Bn)
        else
            call compute_H(self, a, H)
            crit_edge = Xq-(self%kt+self%Bt*H)*crit_plas &
                        /(self%kt+self%Bt*H+self%mu**2*(self%kn+self%Bn*H))
        end if
        ip = merge(1, 2, crit_edge .gt. 0.d0)

    end subroutine compute_state

! =====================================================================
!  Multiplicateur plastique
! =====================================================================

    subroutine compute_lam(self, delta, a, ip, lam)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: lam

        real(kind=8) :: X(self%ndim), Xn, Xq
        real(kind=8) :: H
        call compute_H(self, a, H)
        call compute_X(self, delta, a, X, Xn, Xq)

        if (ip .eq. 1) then
            lam = (Xq+self%mu*Xn-self%c)/(self%kt+self%Bt*H+self%mu**2*(self%kn+self%Bn*H))
        else if (ip .eq. 2) then
            lam = (self%mu*Xn-self%c)/(self%mu**2*(self%kn+self%Bn*H))
        end if

    end subroutine compute_lam

! =====================================================================
!  Dérivée du multiplicateur plastique vis-à-vis de l'endommagement
! =====================================================================

    subroutine compute_dlam_da(self, delta, a, ip, dlam_da)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: dlam_da

        real(kind=8) :: lam, np(self%ndim), deltap(self%ndim)
        real(kind=8) :: H, dH
        call compute_lam(self, delta, a, ip, lam)
        call compute_np(self, delta, a, ip, np)
        call compute_H(self, a, H)
        call compute_dH(self, a, dH)

        deltap = self%deltap_m+lam*np
        if (ip .eq. 1) then
            dlam_da = -dH &
                      *(self%Bn*deltap(1)*np(1) &
                        +self%Bt*dot_product(deltap(2:self%ndim), np(2:self%ndim))) &
                      /(self%kt+self%Bt*H+self%mu**2*(self%kn+self%Bn*H))
        else if (ip .eq. 2) then
            dlam_da = -dH*self%Bn*deltap(1)/(self%mu*(self%kn+self%Bn*H))
        end if

    end subroutine compute_dlam_da

! =====================================================================
!  Dérivée du multiplicateur plastique vis-à-vis du saut
! =====================================================================

    subroutine compute_dlam_ddelta(self, delta, a, ip, dlam_ddelta)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: dlam_ddelta(:)

        real(kind=8) :: np(self%ndim)
        real(kind=8) :: H
        call compute_np(self, delta, a, ip, np)
        call compute_H(self, a, H)

        if (ip .eq. 1) then
            dlam_ddelta(1) = self%kn*np(1)/(self%kt+self%Bt*H+self%mu**2*(self%kn+self%Bn*H))
            dlam_ddelta(2:self%ndim) = self%kt*np(2:self%ndim) &
                                       /(self%kt+self%Bt*H+self%mu**2*(self%kn+self%Bn*H))
        else if (ip .eq. 2) then
            dlam_ddelta(1) = self%kn/(self%mu*(self%kn+self%Bn*H))
            dlam_ddelta(2:self%ndim) = 0.d0
        end if

    end subroutine compute_dlam_ddelta

! =====================================================================
!  Direction plastique
! =====================================================================

    subroutine compute_np(self, delta, a, ip, np)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: np(:)

        real(kind=8) :: X(self%ndim), Xn, Xq
        real(kind=8) :: H
        call compute_H(self, a, H)
        call compute_X(self, delta, a, X, Xn, Xq)

        np(1) = self%mu
        np(2:self%ndim) = 0.d0
        if (ip .eq. 1 .and. Xq .gt. 0.d0) then
            np(2:self%ndim) = X(2:self%ndim)/Xq
        else if (ip .eq. 2 .and. self%mu*Xn-self%c .gt. 0.d0) then
            np(2:self%ndim) = self%mu**2*(self%kn+self%Bn*H)/(self%mu*Xn-self%c) &
                              *X(2:self%ndim)/(self%kt+self%Bt*H)
        end if

    end subroutine compute_np

! =====================================================================
!  Dérivée de la direction plastique vis-à-vis de l'endommagement
! =====================================================================

    subroutine compute_dnp_da(self, delta, a, ip, dnp_da)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: dnp_da(:)

        integer(kind=8) :: i
        real(kind=8)    :: lam, np(self%ndim), deltap(self%ndim)
        real(kind=8)    :: H, dH
        real(kind=8)    :: X(self%ndim), Xn, Xq
        call compute_lam(self, delta, a, ip, lam)
        call compute_np(self, delta, a, ip, np)
        call compute_H(self, a, H)
        call compute_dH(self, a, dH)
        call compute_X(self, delta, a, X, Xn, Xq)

        deltap = self%deltap_m+lam*np
        dnp_da = 0.d0
        if (ip .eq. 1 .and. Xq .gt. 0.d0) then
            do i = 2, self%ndim
                dnp_da(i) = -self%Bt*dH &
                            *(deltap(i)-dot_product(deltap(2:self%ndim), np(2:self%ndim))*np(i))/Xq
            end do
        end if

    end subroutine compute_dnp_da

! =====================================================================
!  Dérivée de la direction plastique vis-à-vis du saut
! =====================================================================

    subroutine compute_dnp_ddelta(self, delta, a, ip, dnp_ddelta)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: dnp_ddelta(:, :)

        integer(kind=8) :: i, j
        real(kind=8)    :: id(self%ndim, self%ndim), np(self%ndim)
        real(kind=8)    :: H
        real(kind=8)    :: X(self%ndim), Xn, Xq
        call compute_np(self, delta, a, ip, np)
        call compute_H(self, a, H)
        call compute_X(self, delta, a, X, Xn, Xq)

        id = 0.d0
        dnp_ddelta = 0.d0
        do i = 1, self%ndim
            id(i, i) = 1.d0
        end do
        if (ip .eq. 1 .and. Xq .gt. 0.d0) then
            do i = 2, self%ndim
                do j = 2, self%ndim
                    dnp_ddelta(i, j) = self%kt*(id(i, j)-np(i)*np(j))/Xq
                end do
            end do
        end if

    end subroutine compute_dnp_ddelta

! =====================================================================
!  Critère d'endommagement
! =====================================================================

    subroutine compute_crit(self, delta, ip, a, crit)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: crit

        real(kind=8) :: lam, np(self%ndim), deltap(self%ndim)
        real(kind=8) :: dH
        call compute_lam(self, delta, a, ip, lam)
        call compute_np(self, delta, a, ip, np)
        call compute_dH(self, a, dH)

        deltap = self%deltap_m+lam*np
        crit = -dH/2.d0 &
               *(self%Bn*deltap(1)**2 &
                 +self%Bt*dot_product(deltap(2:self%ndim), deltap(2:self%ndim))) &
               -self%D1

    end subroutine compute_crit

! =====================================================================
!  Dérivée du critère d'endommagement vis-à-vis de l'endommagement
! =====================================================================

    subroutine compute_dcrit_da(self, delta, ip, a, dcrit_da)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: dcrit_da

        real(kind=8) :: lam, np(self%ndim), deltap(self%ndim), dlam_da
        real(kind=8) :: dnp_da(self%ndim)
        real(kind=8) :: H, dH, ddH
        call compute_lam(self, delta, a, ip, lam)
        call compute_np(self, delta, a, ip, np)
        call compute_dlam_da(self, delta, a, ip, dlam_da)
        call compute_dnp_da(self, delta, a, ip, dnp_da)
        call compute_H(self, a, H)
        call compute_dH(self, a, dH)
        call compute_ddH(self, a, ddH)

        deltap = self%deltap_m+lam*np
        if (ip .eq. 1) then
            dcrit_da = -dH*dlam_da &
                       *(self%Bn*deltap(1)*np(1) &
                         +self%Bt*dot_product(deltap(2:self%ndim), np(2:self%ndim))) &
                       -ddH/2.d0 &
                       *(self%Bn*deltap(1)**2 &
                         +self%Bt*dot_product(deltap(2:self%ndim), deltap(2:self%ndim)))

            dcrit_da = dcrit_da-self%Bt*dH*lam*dot_product(deltap(2:self%ndim), dnp_da(2:self%ndim))
        else if (ip .eq. 2) then
            dcrit_da = -self%Bn*deltap(1)**2 &
                       *(ddH-2.d0*self%Bn*dH**2/(self%kn+self%Bn*H))/2.d0 &
                       -self%Bt*dot_product(deltap(2:self%ndim), deltap(2:self%ndim)) &
                       *(ddH-2.d0*self%Bt*dH**2/(self%kt+self%Bt*H))/2.d0
        end if

    end subroutine compute_dcrit_da

! =====================================================================
!  Dérivée du critère d'endommagement vis-à-vis du saut
! =====================================================================

    subroutine compute_dcrit_ddelta(self, delta, ip, a, dcrit_ddelta)

        implicit none

        type(PLASTICITY), intent(in) :: self
        integer(kind=8), intent(in)  :: ip
        real(kind=8), intent(in)     :: delta(:)
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: dcrit_ddelta(:)

        integer(kind=8) :: i
        real(kind=8)    :: lam, np(self%ndim), deltap(self%ndim)
        real(kind=8)    :: dlam_ddelta(self%ndim)
        real(kind=8)    :: dnp_ddelta(self%ndim, self%ndim)
        real(kind=8)    :: H, dH
        call compute_lam(self, delta, a, ip, lam)
        call compute_np(self, delta, a, ip, np)
        call compute_dlam_ddelta(self, delta, a, ip, dlam_ddelta)
        call compute_dnp_ddelta(self, delta, a, ip, dnp_ddelta)
        call compute_H(self, a, H)
        call compute_dH(self, a, dH)

        deltap = self%deltap_m+lam*np
        if (ip .eq. 1) then
            dcrit_ddelta = -dH*dlam_ddelta &
                           *(self%Bn*deltap(1)*np(1) &
                             +self%Bt*dot_product(deltap(2:self%ndim), np(2:self%ndim)))

            do i = 1, self%ndim
                dcrit_ddelta(i) = dcrit_ddelta(i)-self%Bt*dH*lam &
                                  *dot_product(deltap(2:self%ndim), dnp_ddelta(2:self%ndim, i))
            end do
        else if (ip .eq. 2) then
            dcrit_ddelta(1) = -self%Bn*dH*deltap(1)*self%kn/(self%kn+self%Bn*H)
            dcrit_ddelta(2:self%ndim) = -self%Bt*dH*deltap(2:self%ndim)*self%kt/(self%kt+self%Bt*H)
        end if

    end subroutine compute_dcrit_ddelta

! =====================================================================
!  Fonctions auxiliaires
! =====================================================================

    subroutine compute_X(self, delta, a, X, Xn, Xq)

        implicit none

        type(PLASTICITY), intent(in)        :: self
        real(kind=8), intent(in)            :: delta(:)
        real(kind=8), intent(in)            :: a
        real(kind=8), intent(out)           :: X(:)
        real(kind=8), intent(out)           :: Xn
        real(kind=8), intent(out)           :: Xq

        real(kind=8) :: H

        if (a .gt. 0.d0) then
            call compute_H(self, a, H)
            X(1) = self%kn*delta(1)-(self%kn+self%Bn*H)*self%deltap_m(1)
            X(2:self%ndim) = self%kt*delta(2:self%ndim) &
                             -(self%kt+self%Bt*H)*self%deltap_m(2:self%ndim)
        else
            X(1) = self%kn*delta(1)
            X(2:self%ndim) = self%kt*delta(2:self%ndim)
        end if
        Xn = X(1)
        Xq = sqrt(dot_product(X(2:self%ndim), X(2:self%ndim)))

    end subroutine compute_X

    subroutine compute_H(self, a, H)

        implicit none

        type(PLASTICITY), intent(in) :: self
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: H

        ASSERT(a .gt. 0.d0 .and. a .le. 1.d0)
        H = (1.d0-a)**self%m1/a**self%m2

    end subroutine compute_H

    subroutine compute_dH(self, a, dH)

        implicit none

        type(PLASTICITY), intent(in) :: self
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: dH

        ASSERT(a .gt. 0.d0 .and. a .le. 1.d0)
        dH = -(self%m2+(self%m1-self%m2)*a)*(1.d0-a)**(self%m1-1.d0)/a**(self%m2+1.d0)

    end subroutine compute_dH

    subroutine compute_ddH(self, a, ddH)

        implicit none

        type(PLASTICITY), intent(in) :: self
        real(kind=8), intent(in)     :: a
        real(kind=8), intent(out)    :: ddH

        ASSERT(a .gt. 0.d0 .and. a .le. 1.d0)
        ddH = ((self%m1-self%m2)*(self%m1-self%m2-1.d0)*a**2 &
               +2.d0*self%m2*(self%m1-self%m2-1.d0)*a+self%m2*(self%m2+1.d0)) &
              *(1.d0-a)**(self%m1-2.d0)/a**(self%m2+2.d0)

    end subroutine compute_ddH

    subroutine check_domain_validity(self)

        implicit none

        type(PLASTICITY), intent(in) :: self

        real(kind=8) :: a_bar, H_bar, dH_bar, R_max, C_bar, T_bar, D1_min
        real(kind=8) :: valr(3)

        a_bar = (-self%m2+(self%m1*self%m2/(self%m1-self%m2+1.d0))**0.5) &
                /(self%m1-self%m2)
        call compute_H(self, a_bar, H_bar)
        call compute_dH(self, a_bar, dH_bar)
        R_max = 0.763244531975
        C_bar = sqrt(2.d0*self%D1*(self%Bn*self%mu**2+self%Bt))*H_bar/sqrt(-dH_bar)
        T_bar = sqrt(2.d0*self%D1*self%Bn)*H_bar/sqrt(-dH_bar)
        D1_min = max(T_bar**2/(2.d0*self%kn), C_bar**2/(2.d0*self%kt))*(-dH_bar/(H_bar**2))*R_max

        if (self%D1 .le. D1_min) then
            valr(1) = self%D1
            valr(2) = D1_min
            call utmess('F', 'ALGORITH17_33', nr=2, valr=valr)
        end if
        if (C_bar .lt. self%mu*T_bar .or. C_bar .gt. sqrt(2.d0)*self%mu*T_bar) then
            valr(1) = self%mu*T_bar
            valr(2) = C_bar
            valr(3) = sqrt(2.d0)*self%mu*T_bar
            call utmess('F', 'ALGORITH17_34', nr=3, valr=valr)
        end if
        if (self%kn .le. self%Bn*R_max) then
            valr(1) = self%kn
            valr(2) = self%Bn*R_max
            valr(3) = R_max
            call utmess('F', 'ALGORITH17_35', nr=3, valr=valr)
        end if
        if (self%kt .le. (self%mu**2*self%Bn+self%Bt)*R_max) then
            valr(1) = self%kt
            valr(2) = (self%mu**2*self%Bn+self%Bt)*R_max
            valr(3) = R_max
            call utmess('F', 'ALGORITH17_36', nr=3, valr=valr)
        end if
        if (self%Bn .le. 0.d0 .or. self%Bt .le. 0.d0) then
            valr(1) = self%Bn
            Valr(2) = self%Bt
            call utmess('F', 'ALGORITH17_37', nr=2, valr=valr)
        end if

    end subroutine check_domain_validity

end module joint_meca_endo_utils_module
