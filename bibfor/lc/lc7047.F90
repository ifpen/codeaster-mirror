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

subroutine lc7047(BEHInteg, &
                  fami, kpg, ksp, ndim, imate, &
                  carcri, instam, instap, epsm, &
                  deps, nvi, vim, option, &
                  sigp, vip, typmod, &
                  dsidep, codret)

    use Behaviour_type
    use joint_meca_endo_module, only: CONSTITUTIVE_LAW, Init, Integrate
    implicit none

#include "asterf_types.h"
#include "asterfort/Behaviour_type.h"
#include "asterfort/rcvalb.h"
#include "asterfort/matinv.h"
#include "asterfort/pmavec.h"
#include "asterfort/utmess.h"

    type(Behaviour_Integ), intent(in) :: BEHInteg
    character(len=*), intent(in) :: fami
    integer(kind=8), intent(in) :: kpg
    integer(kind=8), intent(in) :: ksp
    integer(kind=8), intent(in) :: ndim
    integer(kind=8), intent(in) :: imate, nvi
    real(kind=8), intent(in) :: carcri(CARCRI_SIZE)
    real(kind=8), intent(in) :: instam, instap
    real(kind=8), intent(in) :: epsm(6)
    real(kind=8), intent(in) :: deps(6)
    real(kind=8), intent(in) :: vim(nvi)
    character(len=16), intent(in) :: option
    real(kind=8), intent(out) :: sigp(6)
    real(kind=8), intent(out) :: vip(nvi)
    character(len=8), intent(in) :: typmod(*)
    real(kind=8), intent(out) :: dsidep(6, 6)
    integer(kind=8), intent(out) :: codret
!
! --------------------------------------------------------------------------------------------------
!
! Behaviour
!
! JOINT_MECA_ENDO
!
! --------------------------------------------------------------------------------------------------
    integer(kind=8)        :: iok(1)
    real(kind=8)           :: sig(6), dsig_deps(6, 6), vi(nvi)
    real(kind=8)           :: delta(ndim), gp(ndim-1), p
    real(kind=8)           :: coorot(ndim+ndim*ndim), invrot(ndim, ndim), r8bid, val(1), val_par(4)
    character(len=16)      :: par(4)
    aster_logical          :: lMatr, lSigm, lVari
    type(CONSTITUTIVE_LAW) :: cl
    data par/'INST', 'X', 'Y', 'Z'/
! --------------------------------------------------------------------------------------------------
!

    sigp = 0.d0
    vip = 0.d0
    dsidep = 0.d0

    lVari = L_VARI(option)
    lSigm = L_SIGM(option)
    lMatr = L_MATR(option)

    ! Behaviour inputs
    coorot = 0.d0
    coorot(1:ndim) = BEHInteg%behavESVA%behavESVAGeom%coorElga(kpg, 1:ndim)
    coorot(ndim+1:ndim+ndim*ndim) = BEHInteg%behavESVA%behavESVAOther%rotpg(1:ndim*ndim)
    val_par(1) = instap
    val_par(2:ndim+1) = coorot(1:ndim)
    call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'JOINT_MECA_ENDO', &
                ndim+1, par, val_par, 1, 'PRES_FLUIDE', val, iok, 0)
    gp = 0.d0
    p = 0.d0
    if (typmod(2) .eq. 'EJ_HYME') then
        if (iok(1) .eq. 0) call utmess('F', 'ALGORITH17_14')
        p = epsm(2*ndim)+deps(2*ndim)
        gp = epsm(ndim+1:2*ndim-1)+deps(ndim+1:2*ndim-1)
    else if (iok(1) .eq. 0) then
        p = val(1)
    end if
    delta = epsm(1:ndim)+deps(1:ndim)

    ! Behaviour integration
    cl = Init(ndim, option, fami, kpg, ksp, imate, vim, &
              nint(carcri(ITER_INTE_MAXI)), carcri(RESI_INTE), typmod(2))
    call Integrate(cl, delta, gp, p, sig, dsig_deps, vi, codret)

    ! Internal variables defined on the global frame (for postprocessing purpose)
    if (typmod(2) .eq. 'EJ_HYME') then
        call matinv('S', ndim, coorot(ndim+1), invrot, r8bid)
        call pmavec('ZERO', ndim, invrot, gp, vi(12:10+ndim))
        call pmavec('ZERO', ndim, invrot, sig(ndim+1:2*ndim-1), vi(15:13+ndim))
    end if

    if (codret .eq. 0) then
        if (lSigm) sigp = sig
        if (lVari) vip = vi
        if (lMatr) dsidep = dsig_deps
    end if

end subroutine
