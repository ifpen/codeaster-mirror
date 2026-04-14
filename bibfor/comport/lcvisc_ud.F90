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

subroutine lcvisc_ud(BEHInteg, fami, kpg, ksp, ndim, imate, &
                     lSigm, lMatr, lVari, &
                     instam, instap, deps, vim, &
                     sigp, vip, dsidep)

    use tenseur_dime_module, only: voigt, proten
    use Behaviour_type
    implicit none
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterc/r8vide.h"
#include "asterfort/rcvalb.h"

    type(Behaviour_Integ), intent(in):: BEHInteg
    character(len=*), intent(in) :: fami
    integer(kind=8), intent(in)          :: kpg
    integer(kind=8), intent(in)          :: ksp
    integer(kind=8), intent(in)          :: ndim
    integer(kind=8), intent(in)          :: imate
    aster_logical, intent(in)   :: lSigm
    aster_logical, intent(in)   :: lMatr
    aster_logical, intent(in)   :: lVari
    real(kind=8), intent(in)     :: instam
    real(kind=8), intent(in)     :: instap
    real(kind=8), intent(in)     :: deps(:)
    real(kind=8), intent(in)     :: vim(:)
    real(kind=8), intent(inout)  :: sigp(:)
    real(kind=8), intent(out)    :: vip(:)
    real(kind=8), intent(inout)  :: dsidep(:, :)
! ------------------------------------------------------------------------------
!   Regularisation visco-elastique unidirectionnelle
! ------------------------------------------------------------------------------
    real(kind=8), parameter:: rac2 = sqrt(2.d0)
! --------------------------------------------------------------------------------------------------
    integer(kind=8)      :: nd, iok(2), nangl
    real(kind=8) :: k, tau, dt, a, b
    real(kind=8):: ud(3), tud(2*ndim)
    real(kind=8):: deps1d, sig1d, dsde1d, sivm3d(2*ndim)
    real(kind=8) :: sivm, siv, sivi, enerElas, incrEnerDiss
    real(kind=8) :: valev(2), angmas(3)
    character(len=16):: nomev(2)
! ----------------------------------------------------------------------
    data nomev/'K', 'TAU'/
! ----------------------------------------------------------------------

!   Controles
    ASSERT(size(vim) .eq. 8)
    ASSERT(size(vip) .eq. 8)
    ASSERT(size(deps) .eq. 2*ndim)
    ASSERT(size(sigp) .eq. 2*ndim)
    ASSERT(size(dsidep, 1) .eq. 2*ndim)
    ASSERT(size(dsidep, 2) .eq. 2*ndim)
    ASSERT(angmas(1) .ne. r8vide())
    ASSERT(angmas(2) .ne. r8vide())

!   Initialisation
    nd = 2*ndim
    dt = instap-instam
    angmas(:) = 0
    nangl = merge(1, 3, ndim .eq. 2)
    angmas(1:nangl) = BEHInteg%materPara%lcsPara%lcsAnglePg((kpg-1)*nangl+1:(kpg-1)*nangl+nangl)
    sivm3d = vim(1:nd)*voigt(nd)
    ud(1) = cos(angmas(2))*cos(angmas(1))
    ud(2) = cos(angmas(2))*sin(angmas(1))
    ud(3) = -sin(angmas(2))

    ! Produit tensoriel ud * ud
    tud(1) = ud(1)*ud(1)
    tud(2) = ud(2)*ud(2)
    tud(3) = ud(3)*ud(3)
    tud(4) = rac2*ud(1)*ud(2)
    if (nd .eq. 6) then
        tud(5) = rac2*ud(1)*ud(3)
        tud(6) = rac2*ud(2)*ud(3)
    end if

    ! Projection 1D dans la direction de la loi
    deps1d = dot_product(deps, tud)
    sivm = dot_product(sivm3d, tud)

!   Viscous parameters
    call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'VISC_ELAS', 0, ' ', &
                [0.d0], 2, nomev, valev, iok, 2)
    k = valev(1)
    tau = valev(2)

!   Integration scheme parameters
    a = exp(-dt/tau)
    b = k*tau/dt*(1-a)

!   Viscous stress update
    siv = a*sivm+b*deps1d

!   Post-treatment
    sivi = 0.5d0*(sivm+siv)
    enerElas = (siv*siv)/(2*k)
    incrEnerDiss = (sivi*sivi)/(k*tau)*dt

!   Storage
    if (lSigm) then
        sigp = sigp+siv*tud
    end if

    if (lVari) then
        vip(1:6) = 0
        vip(1:nd) = (siv*tud)/voigt(nd)
        vip(7) = enerElas
        vip(8) = vim(8)+incrEnerDiss
    end if

    if (lMatr) then
        dsidep = dsidep+b*proten(tud, tud)
    end if

end subroutine
