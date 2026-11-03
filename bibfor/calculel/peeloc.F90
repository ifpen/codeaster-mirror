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
subroutine peeloc(champ, nbmail, nummai, ztot, max_mail, mail_to_loc, vr)
    implicit none
#include "jeveux.h"
#include "asterc/r8prem.h"
#include "asterfort/digdel.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
!
    character(len=*), intent(in) :: champ
    integer(kind=8), intent(in) :: nbmail, nummai(*), max_mail, mail_to_loc(2*max_mail)
    real(kind=8), intent(in) :: ztot
    real(kind=8), intent(out) :: vr(2)
!
! ----------------------------------------------------------------------
!     CALCUL RAPIDE DE L'ENERGIE SUR UNE LISTE DE MAILLES
! ----------------------------------------------------------------------
! IN  : CHAMP       : NOM DU CHAM_ELEM
! IN  : NBMAIL      : NOMBRE DE MAILLES DEMANDEES
! IN  : NUMMAI      : NUMEROS DES MAILLES
! IN  : ZTOT        : ENERGIE TOTALE PRECALCULEE
! IN  : MAX_MAIL    : TAILLE MAXIMALE DU MAILLAGE
! IN  : MAIL_TO_LOC : TABLE D'INDIRECTION
! OUT : VR(1)       : ENERGIE SUR LA SELECTION
! OUT : VR(2)       : POURCENTAGE DE L'ENERGIE TOTALE
! ----------------------------------------------------------------------
    integer(kind=8) :: im, num_m, gr_idx, el_idx, mode, longt, icoef, idecgr, one
    real(kind=8), pointer :: celv(:) => null()
    integer(kind=8), pointer :: celd(:) => null()
!-----------------------------------------------------------------------
    call jemarq()
    one = 1
    vr(1) = 0.0d0
    vr(2) = 0.0d0

    call jeveuo(champ//'.CELD', 'L', vi=celd)
    call jeveuo(champ//'.CELV', 'L', vr=celv)
    icoef = max(one, celd(4))

    do im = 1, nbmail
        num_m = nummai(im)
        if ((num_m .gt. 0) .and. (num_m .le. max_mail)) then
            gr_idx = mail_to_loc(2*(num_m-1)+1)
            el_idx = mail_to_loc(2*(num_m-1)+2)
            if (gr_idx .gt. 0) then
                mode = celd(celd(4+gr_idx)+2)
                longt = digdel(mode)*icoef
                idecgr = celd(celd(4+gr_idx)+8)
                vr(1) = vr(1)+celv(idecgr+(el_idx-1)*longt)
            end if
        end if
    end do

    if ((vr(1) .lt. r8prem()) .and. (ztot .lt. r8prem())) then
        vr(2) = 0.0d0
    else
        vr(2) = 100.0d0*vr(1)/ztot
    end if

    call jedema()
end subroutine peeloc
