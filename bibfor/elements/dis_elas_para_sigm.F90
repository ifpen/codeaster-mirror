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
subroutine dis_elas_para_sigm(for_discret, nomphe, sigm, utotm)
!
    use te0047_type
    implicit none
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/r8prem.h"
#include "asterfort/dikpkt.h"
#include "asterfort/jevech.h"
#include "asterfort/tecach.h"
#include "asterfort/ut2vgl.h"
#include "asterfort/utpvgl.h"
!
    type(te0047_dscr), intent(in) :: for_discret
    character(len=*), intent(in) :: nomphe
    real(kind=8), intent(out) :: sigm(*)
    real(kind=8), intent(in), optional :: utotm(3)
!
! --------------------------------------------------------------------------------------------------
!
! Efforts généralisés du comportement au début du pas, sans la contribution de l'élément
! élastique parallèle (KP, KT1, KT2).
!
! dis_elas_para ajoute l'effort du ressort parallèle aux efforts généralisés (PCONTPR). Les
! comportements qui repartent des efforts du début du pas (PCONTMR) doivent donc le retirer,
! sinon il est compté une fois de plus à chaque pas.
!
! L'effort du ressort au début du pas est calculé avec le déplacement total au début du pas :
!   - utotm s'il est fourni (déplacement total stocké par le comportement : exact) ;
!   - sinon le déplacement au début du pas et le déplacement d'entraînement courant (comme dans
!     dis_elas_para) : exact si le déplacement d'entraînement ne varie pas au cours du pas.
!
! --------------------------------------------------------------------------------------------------
! in :
!       for_discret : type dérivé de l'élément discret
!       nomphe      : nom du phénomène dans DEFI_MATERIAU (e.g. "DIS_ECRO_CINE") pour lire (KP,KT)
!       utotm       : (optionnel) déplacement relatif total au début du pas (repère local)
! out :
!       sigm        : efforts généralisés du comportement au début du pas (repère local)
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8) :: imater, icontm, iretlc, idepen, nc, nn, ii, nbsig
    real(kind=8) :: kp, kt1, kt2, utotxyz(3), flm(3), dpe(12)
!
! --------------------------------------------------------------------------------------------------
    nn = for_discret%nno
    nc = for_discret%nc
    nbsig = nn*nc
    call jevech('PCONTMR', 'L', icontm)
    sigm(1:nbsig) = zr(icontm:icontm+nbsig-1)
!
    call jevech('PMATERC', 'L', imater)
    call dikpkt(zi(imater), nomphe, kp, kt1, kt2)
    if ((abs(kp) .lt. r8prem()) .and. (abs(kt1) .lt. r8prem()) .and. (abs(kt2) .lt. r8prem())) then
        goto 999
    end if
!   Déplacement total au début du pas (repère local)
    utotxyz(:) = 0.0d0
    if (present(utotm)) then
        utotxyz(1:for_discret%ndim) = utotm(1:for_discret%ndim)
        goto 100
    end if
!   Déplacement d'entraînement
    dpe(:) = 0.0d0
    call tecach('ONO', 'PDEPENT', 'L', iretlc, iad=idepen)
    if (iretlc .eq. 0) then
        if (for_discret%ndim .eq. 3) then
            call utpvgl(nn, nc, for_discret%pgl, zr(idepen), dpe)
        else
            call ut2vgl(nn, nc, for_discret%pgl, zr(idepen), dpe)
        end if
    end if
    do ii = 1, for_discret%ndim
        if (nn .eq. 2) then
            utotxyz(ii) = for_discret%ulm(ii+nc)-for_discret%ulm(ii)+dpe(ii+nc)-dpe(ii)
        else
            utotxyz(ii) = for_discret%ulm(ii)+dpe(ii)
        end if
    end do
100 continue
!   Effort du ressort parallèle (même convention que dis_elas_para)
    flm(1) = kp*utotxyz(1)
    flm(2) = kt1*utotxyz(2)
    flm(3) = kt2*utotxyz(3)
    do ii = 1, for_discret%ndim
        sigm(ii) = sigm(ii)-flm(ii)
        if (nn .eq. 2) then
            sigm(ii+nc) = sigm(ii+nc)-flm(ii)
        end if
    end do
999 continue
end subroutine
