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

module joint_meca_endo_module

    use scalar_newton_module, only: newton_state, utnewt
    use joint_meca_endo_utils_module, only: &
        MATERIAL, &
        PLASTICITY, &
        InitPlasticity => Init, &
        compute_state, &
        compute_lam, &
        compute_dlam_da, &
        compute_dlam_ddelta, &
        compute_np, &
        compute_dnp_da, &
        compute_dnp_ddelta, &
        compute_crit, &
        compute_dcrit_da, &
        compute_dcrit_ddelta, &
        compute_H, &
        compute_dH

    implicit none
    private
    public :: CONSTITUTIVE_LAW, Init, Integrate

#include "asterf_types.h"
#include "asterfort/rcvalb.h"
#include "asterfort/utmess.h"

    type CONSTITUTIVE_LAW
        integer(kind=8)                         :: ndim, itemax, ip_m
        real(kind=8)                            :: rhof, visf, ouvmin
        real(kind=8)                            :: cvcrit
        real(kind=8)                            :: a_m, lam_m
        real(kind=8), dimension(:), allocatable :: deltap_m
        aster_logical                           :: rigi, pred, elas, hm
        type(MATERIAL)                          :: mat
        type(PLASTICITY)                        :: plas
    end type CONSTITUTIVE_LAW

contains

! =====================================================================
!  Création et initialisation de l'objet
! =====================================================================

    function Init(ndim, option, fami, kpg, ksp, imate, vim, itemax, cvcrit, mod) result(self)

        implicit none

        integer(kind=8), intent(in)   :: ndim, kpg, ksp, imate, itemax
        real(kind=8), intent(in)      :: vim(:), cvcrit
        character(len=16), intent(in) :: option
        character(len=*), intent(in)  :: fami, mod
        type(CONSTITUTIVE_LAW)        :: self

        integer(kind=8)   :: iok(8), iok_hm(3)
        real(kind=8)      :: val(8), val_hm(3)
        character(len=16) :: nom(8), nom_hm(3)
        data nom/'K_N', 'K_T', 'MU', 'ADHESION', 'Bn', 'Bt', 'PENA_RUPTURE', 'ALPHA'/
        data nom_hm/'RHO_FLUIDE', 'VISC_FLUIDE', 'OUV_MIN'/

        ! Lecture de l'option
        self%rigi = option .eq. 'RIGI_MECA_TANG' .or. option .eq. 'RIGI_MECA_ELAS' &
                    .or. option .eq. 'FULL_MECA' .or. option .eq. 'FULL_MECA_ELAS'
        self%pred = option .eq. 'RIGI_MECA_ELAS' .or. option .eq. 'RIGI_MECA_TANG'
        self%elas = option .eq. 'RIGI_MECA_ELAS' .or. option .eq. 'FULL_MECA_ELAS'

        ! Lecture de la modélisation (mécanique ou hydromécanique)
        if (mod .eq. 'EJ_HYME') then
            self%hm = .true.
        else if (mod .eq. 'ELEMJOIN') then
            self%hm = .false.
        end if

        ! Lecture des paramètres mécaniques
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'JOINT_MECA_ENDO', 0, ' ', [0.d0], &
                    8, nom, val, iok, 0)
        self%mat%kn = val(1)
        self%mat%kt = val(2)
        self%mat%mu = val(3)
        self%mat%c = val(4)
        self%mat%Bn = val(5)
        self%mat%Bt = val(6)
        self%mat%D1 = val(7)
        self%mat%a_min = val(8)
        self%mat%m1 = 3.d0
        self%mat%m2 = 0.5d0

        ! Lecture des paramètres hydrauliques
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'JOINT_MECA_ENDO', 0, ' ', [0.d0], &
                    3, nom_hm, val_hm, iok_hm, 0)
        self%rhof = val_hm(1)
        self%visf = val_hm(2)
        self%ouvmin = val_hm(3)
        if (self%hm) then
            if (any(iok_hm(1:3) .eq. 1)) call utmess('F', 'ALGORITH17_15')
        else
            if (any(iok_hm(1:3) .eq. 0)) call utmess('F', 'ALGORITH17_16')
        end if

        ! Lecture de la dimension
        self%ndim = ndim

        ! Lecture des paramètres de convergence du problème de plasticité / endommagement
        self%itemax = itemax
        self%cvcrit = cvcrit

        ! Lecture des variables internes précédentes
        allocate (self%deltap_m(self%ndim))
        self%lam_m = vim(1)
        self%ip_m = nint(vim(2))
        self%deltap_m = vim(3:ndim+2)
        self%a_m = max(vim(6), self%mat%a_min)

        ! Initialisation du comportement plastique endommageant
        self%plas = InitPlasticity(self%ndim, self%mat, self%deltap_m)

    end function Init

! =====================================================================
!  Intégration de la loi de comportement
! =====================================================================

    subroutine Integrate(self, delta, gp, p, sig, dsig_deps, vi, codret)

        implicit none

        type(CONSTITUTIVE_LAW), intent(inout) :: self
        integer(kind=8), intent(out)          :: codret
        real(kind=8), intent(in)              :: delta(:), gp(:), p
        real(kind=8), intent(out)             :: sig(:), dsig_deps(:, :), vi(:)

        integer(kind=8) :: i, ip
        real(kind=8)    :: a, lam
        real(kind=8)    :: conduct, dconduc_ddelta
        real(kind=8)    :: deltap(self%ndim), np(self%ndim)

        codret = 0

        ! ------------------------------------------------------------------
        ! 1 - Prédiction élastique
        ! ------------------------------------------------------------------

        call compute_state(self%plas, delta, self%a_m, ip)

        ! ------------------------------------------------------------------
        ! 2 - Correction plastique avec endommagement
        ! ------------------------------------------------------------------

        if (ip .eq. 0) then

            a = self%a_m
            lam = 0.d0
            deltap = self%deltap_m

        else

            ! Écoulement plastique supposé sur une arête
            ip = 1
            a = self%a_m
            call solve_damage(self, delta, ip, a, codret)
            call compute_state(self%plas, delta, a, ip)

            ! Écoulement plastique au sommet si écoulement arête illicite
            if (ip .eq. 2) then
                a = self%a_m
                call solve_damage(self, delta, ip, a, codret)
                call compute_state(self%plas, delta, a, ip)
                if (ip .ne. 2) codret = 1
            end if

            if (codret .eq. 1) goto 999

            ! Calcul du saut plastique
            call compute_lam(self%plas, delta, a, ip, lam)
            call compute_np(self%plas, delta, a, ip, np)
            deltap = self%deltap_m+lam*np

        end if

        ! ------------------------------------------------------------------
        ! 3 - Calcul des contraintes
        ! ------------------------------------------------------------------

        ! Contraintes mécaniques (vecteur-contrainte)
        ! --------------------------------------------------------------

        sig(1) = self%mat%kn*(delta(1)-deltap(1))-p
        sig(2:self%ndim) = self%mat%kt*(delta(2:self%ndim)-deltap(2:self%ndim))

        ! Contraintes hydrauliques (débit massique)
        ! --------------------------------------------------------------

        if (self%hm) then
            conduct = self%rhof/(12.d0*self%visf) &
                      *max(self%ouvmin, delta(1)+self%ouvmin)**3
            sig(self%ndim+1:2*self%ndim-1) = -conduct*gp
        end if

        ! ------------------------------------------------------------------
        ! 4 - Mise à jour des variables internes
        ! ------------------------------------------------------------------

        vi(1) = self%lam_m+lam
        vi(2) = ip
        vi(3:2+self%ndim) = deltap
        vi(6) = a
        vi(7:6+self%ndim) = delta
        vi(10) = 0.d0
        vi(11) = sig(1)+p
        vi(18) = p
        vi(19:18+self%ndim) = sig(2:self%ndim)

        ! ------------------------------------------------------------------
        ! 5 - Calcul de la matrice tangente
        ! ------------------------------------------------------------------

        if (self%rigi) then

            dsig_deps = 0.d0

            ! Bloc mécanique
            ! --------------------------------------------------------------

            ! Récupération du régime précédent en phase de prédiction
            if (self%pred) then
                ip = self%ip_m
                ! Matrice tangente en vitesse lorsque ip = 1 ou 2
                if (ip .gt. 0) then
                    call compute_np(self%plas, delta, a, ip, np)
                    lam = 0.d0
                end if
            end if

            if (ip .eq. 0 .or. self%elas) then

                dsig_deps(1, 1) = self%mat%kn
                do i = 2, self%ndim
                    dsig_deps(i, i) = self%mat%kt
                end do

            else

                if (ip .eq. 1) then
                    call compute_tangent_matrix_edge(self, delta, lam, np, a, dsig_deps)
                else if (ip .eq. 2) then
                    call compute_tangent_matrix_apex(self, delta, lam, np, a, dsig_deps)
                end if

            end if

            ! Bloc hydraulique
            ! --------------------------------------------------------------
            if (self%hm) then

                dconduc_ddelta = self%rhof/(4.d0*self%visf) &
                                 *merge((delta(1)+self%ouvmin)**2, 0.d0, delta(1) .gt. 0.d0)

                do i = 1, self%ndim-1
                    dsig_deps(self%ndim+i, self%ndim+i) = -conduct
                    dsig_deps(self%ndim+i, 1) = -dconduc_ddelta*gp(i)
                end do

            end if

        end if

999     continue
    end subroutine Integrate

! =====================================================================
!  Résolution du critère d'endommagement
! =====================================================================

    subroutine solve_damage(self, delta, ip, a, codret)

        implicit none

        type(CONSTITUTIVE_LAW), intent(in) :: self
        integer(kind=8), intent(in)        :: ip
        real(kind=8), intent(in)           :: delta(:)
        integer(kind=8), intent(out)       :: codret
        real(kind=8), intent(inout)        :: a

        type(newton_state) :: mem

        integer(kind=8) :: ite
        real(kind=8)    :: crit, dcrit_da
        real(kind=8)    :: a_min, a_max, tol

        codret = 0
        tol = self%cvcrit*self%mat%D1

        ! Initialisation si a_m = 0 :
        ! Dichotomie dans ]0; a_{début adoucissement}/2] tant que crit(a) <= 0
        if (self%a_m .le. 0.d0) then
            a = (-self%mat%m2+ &
                 (self%mat%m1*self%mat%m2/ &
                  (self%mat%m1-self%mat%m2+1.d0))**0.5) &
                /(self%mat%m1-self%mat%m2)
            do ite = 1, 100*self%itemax
                a = a/2.d0
                call compute_crit(self%plas, delta, ip, a, crit)
                if (crit .gt. 0.d0) return
            end do
            codret = 1
            return
        else
            call compute_crit(self%plas, delta, ip, a, crit)
            if (crit .lt. 0.d0) return
        end if

        a_min = a
        a_max = 1.d0
        do ite = 1, self%itemax
            if (abs(crit) .lt. tol) exit
            call compute_dcrit_da(self%plas, delta, ip, a, dcrit_da)
            if (dcrit_da .gt. 0.d0) return
            a = utnewt(a, -crit, -dcrit_da, ite, mem, xmin=a_min, xmax=a_max)
            call compute_crit(self%plas, delta, ip, a, crit)
        end do
        if (ite .ge. self%itemax) codret = 1

    end subroutine solve_damage

! =====================================================================
!  Matrice tangente pour une écoulement plastique sur une arête
! =====================================================================

    subroutine compute_tangent_matrix_edge(self, delta, lam, np, a, dsig_deps)

        implicit none

        type(CONSTITUTIVE_LAW), intent(in) :: self
        real(kind=8), intent(in)           :: delta(:)
        real(kind=8), intent(in)           :: lam
        real(kind=8), intent(in)           :: np(:)
        real(kind=8), intent(in)           :: a
        real(kind=8), intent(out)          :: dsig_deps(:, :)

        integer(kind=8)                               :: i, j
        real(kind=8)                                  :: dlam_da, dcrit_da
        real(kind=8), dimension(self%ndim)            :: dnp_da
        real(kind=8), dimension(self%ndim)            :: dlam_ddelta, dlam_ddelta_tot
        real(kind=8), dimension(self%ndim)            :: da_ddelta, dcrit_ddelta
        real(kind=8), dimension(self%ndim, self%ndim) :: id, dnp_ddelta, dnp_ddelta_tot

        id = 0.d0
        do i = 1, self%ndim
            id(i, i) = 1.d0
        end do

        call compute_dlam_ddelta(self%plas, delta, a, 1, dlam_ddelta)
        call compute_dnp_ddelta(self%plas, delta, a, 1, dnp_ddelta)
        dlam_da = 0.d0
        dnp_da = 0.d0
        da_ddelta = 0.d0
        if (a .gt. self%mat%a_min) then
            call compute_dlam_da(self%plas, delta, a, 1, dlam_da)
            call compute_dnp_da(self%plas, delta, a, 1, dnp_da)
            call compute_dcrit_ddelta(self%plas, delta, 1, a, dcrit_ddelta)
            call compute_dcrit_da(self%plas, delta, 1, a, dcrit_da)
            if (abs(dcrit_da) .gt. 0.d0) da_ddelta = -dcrit_ddelta/dcrit_da
        end if
        dlam_ddelta_tot = dlam_ddelta+dlam_da*da_ddelta
        dnp_ddelta_tot = dnp_ddelta+spread(dnp_da, 2, self%ndim)*spread(da_ddelta, 1, self%ndim)

        ! Dérivées de sig(1)
        do i = 1, self%ndim
            dsig_deps(1, i) = self%mat%kn*(id(1, i)-np(1)*dlam_ddelta_tot(i))
        end do

        ! Dérivées de sig(2:ndim)
        do i = 2, self%ndim
            do j = 1, self%ndim
                dsig_deps(i, j) = self%mat%kt*(id(i, j)-np(i)*dlam_ddelta_tot(j) &
                                               -lam*dnp_ddelta_tot(i, j))
            end do
        end do

    end subroutine compute_tangent_matrix_edge

! =====================================================================
!  Matrice tangente pour une écoulement plastique sur le sommet
! =====================================================================

    subroutine compute_tangent_matrix_apex(self, delta, lam, np, a, dsig_deps)

        implicit none

        type(CONSTITUTIVE_LAW), intent(in) :: self
        real(kind=8), intent(in)           :: delta(:)
        real(kind=8), intent(in)           :: lam
        real(kind=8), intent(in)           :: np(:)
        real(kind=8), intent(in)           :: a
        real(kind=8), intent(out)          :: dsig_deps(:, :)

        integer(kind=8)                               :: i, j
        real(kind=8)                                  :: dcrit_da, H, dH
        real(kind=8), dimension(self%ndim)            :: da_ddelta, dcrit_ddelta
        real(kind=8), dimension(self%ndim, self%ndim) :: id

        id = 0.d0
        do i = 1, self%ndim
            id(i, i) = 1.d0
        end do

        call compute_H(self%plas, a, H)
        call compute_dH(self%plas, a, dH)
        da_ddelta = 0.d0
        if (a .gt. self%mat%a_min) then
            call compute_dcrit_ddelta(self%plas, delta, 2, a, dcrit_ddelta)
            call compute_dcrit_da(self%plas, delta, 2, a, dcrit_da)
            if (abs(dcrit_da) .gt. 0.d0) da_ddelta = -dcrit_ddelta/dcrit_da
        end if

        ! Dérivées de sig(1)
        do i = 1, self%ndim
            dsig_deps(1, i) = self%mat%kn*self%mat%Bn*H/(self%mat%kn+self%mat%Bn*H)*id(1, i) &
                              +self%mat%kn*self%mat%Bn*dH/(self%mat%kn+self%mat%Bn*H) &
                              *(self%mat%mu*self%mat%kn*delta(1)-self%mat%c) &
                              /(self%mat%mu*(self%mat%kn+self%mat%Bn*H))*da_ddelta(i)
        end do

        ! Dérivées de sig(2:ndim)
        do i = 2, self%ndim
            do j = 1, self%ndim
                dsig_deps(i, j) = self%mat%kt*self%mat%Bt*H/(self%mat%kt+self%mat%Bt*H)*id(i, j) &
                                  +self%mat%kt*self%mat%Bt*dH/(self%mat%kt+self%mat%Bt*H) &
                                  *self%mat%kt*delta(i) &
                                  /(self%mat%kt+self%mat%Bt*H)*da_ddelta(j)
            end do
        end do

    end subroutine compute_tangent_matrix_apex

end module joint_meca_endo_module
