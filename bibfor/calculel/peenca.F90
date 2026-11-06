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
subroutine peenca(champ, ztot, max_mail, mail_to_loc)
    implicit none
#include "jeveux.h"
#include "asterfort/celver.h"
#include "asterfort/digdel.h"
#include "asterfort/jedema.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/nbelem.h"
#include "asterfort/nbgrel.h"
#include "asterfort/scalai.h"
#include "asterfort/utmess.h"
!
    character(len=*), intent(in) :: champ
    real(kind=8), intent(out) :: ztot
    integer(kind=8), intent(in) :: max_mail
    integer(kind=8), intent(out) :: mail_to_loc(2*max_mail)
!
! ----------------------------------------------------------------------
!     CALCUL DE L'ENERGIE TOTALE ET CONSTRUCTION DE LA TABLE DIRECTE
! ----------------------------------------------------------------------
! IN  : CHAMP       : NOM DU CHAM_ELEM
! OUT : ZTOT        : ENERGIE TOTALE SUR LE MODELE
! OUT : MAX_MAIL    : NUMERO MAXIMUM DE MAILLE DU MAILLAGE
! OUT : MAIL_TO_LOC : TABLE D'INDIRECTION (GROUPE, INDICE_LOCAL)
! ----------------------------------------------------------------------
    integer(kind=8) :: ibid, icoef, idecgr, iel, inum, j, k, nbgr, nel, longt, mode, one
    character(len=4) :: docu
    character(len=8) :: scal
    character(len=19) :: champ2, ligrel
    character(len=24), pointer :: celk(:) => null()
    real(kind=8), pointer :: celv(:) => null()
    integer(kind=8), pointer :: liel(:) => null()
    integer(kind=8), pointer :: celd(:) => null()
!-----------------------------------------------------------------------
    call jemarq()
    champ2 = champ
    one = 1
    ztot = 0.0d0

    call celver(champ2, 'NBVARI_CST', 'STOP', ibid)
    call celver(champ2, 'NBSPT_1', 'STOP', ibid)

    call jelira(champ2//'.CELD', 'DOCU', cval=docu)
    if (docu .ne. 'CHML') then
        call utmess('F', 'CALCULEL3_52')
    end if
    call jeveuo(champ2//'.CELK', 'L', vk24=celk)
    ligrel = celk(1) (1:19)

    call jeveuo(champ2//'.CELD', 'L', vi=celd)
    scal = scalai(celd(1))
    if (scal(1:1) .ne. 'R') then
        call utmess('F', 'CALCULEL3_74', sk=scal)
    end if

    nbgr = nbgrel(ligrel)
    icoef = max(one, celd(4))
    call jeveuo(champ2//'.CELV', 'L', vr=celv)
    call jeveuo(ligrel//'.LIEL', 'L', vi=liel)

    mail_to_loc = 0
    inum = 0
    do j = 1, nbgr
        mode = celd(celd(4+j)+2)
        nel = nbelem(ligrel, j)
        if (mode .ne. 0) then
            longt = digdel(mode)*icoef
            idecgr = celd(celd(4+j)+8)
            do k = 1, nel
                ! Calcul énergie totale
                ztot = ztot+celv(idecgr+(k-1)*longt)
                ! Remplissage table d'indirection
                iel = liel(1+inum+k-1)
                if ((iel .gt. 0) .and. (iel .le. max_mail)) then
                    mail_to_loc(2*(iel-1)+1) = j
                    mail_to_loc(2*(iel-1)+2) = k
                end if
            end do
        end if
        inum = inum+nel+1
    end do

    call jedema()
end subroutine
