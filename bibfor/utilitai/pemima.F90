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

subroutine pemima(indch, chamgd, resu, modele, nbocc)
    use postElem_module, only: PostElemRows, createRows, deleteRows, getStores
    implicit none
#include "asterf_types.h"
#include "jeveux.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/dismoi.h"
#include "asterfort/getvid.h"
#include "asterfort/getvtx.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
#include "asterfort/pemaxe.h"
#include "asterfort/pemaxn.h"
#include "asterfort/rsexch.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbcrsd.h"
!
    integer(kind=8) :: nbocc, indch
    character(len=8) :: modele
    character(len=19) :: resu
    character(len=24) :: chamgd
!     OPERATEUR   POST_ELEM
!     TRAITEMENT DU MOT CLE-FACTEUR "MINMAX"
!     ------------------------------------------------------------------
!
    integer(kind=8) :: iret, nbcmp, nzero, iocc
    integer(kind=8) :: nr, numo
    integer(kind=8) :: nbpar
    parameter(nzero=0, nbpar=3)
    real(kind=8) :: inst
    character(len=8) :: k8b, mailla, resuco, tych
    character(len=8) :: nomgd
    character(len=8), parameter :: typpar(nbpar) = ['K16', 'I  ', 'R  ']
    character(len=16), parameter :: nompar(nbpar) = ['CHAMP_GD  ', 'NUME_ORDRE', 'INST      ']
    character(len=19) :: cham
    character(len=24) :: nomcha
    type(PostElemRows) :: rows
    integer(kind=8) :: nbStore, iStore
    integer(kind=8), pointer :: listStore(:) => null()
    real(kind=8), pointer :: listTime(:) => null()
    character(len=8), pointer :: cmp(:) => null()
!     ------------------------------------------------------------------
!
    call jemarq()
!
!     --- CREATION DE LA TABLE
    call tbcrsd(resu, 'G')
    call tbajpa(resu, nbpar, nompar, typpar)
!
!     --- RECUPERATION DU MAILLAGE ET DU NOMBRE DE MAILLES
    call dismoi('NOM_MAILLA', modele, 'MODELE', repk=mailla)
!
    if (indch .eq. 0) then
!
!        --- RECUPERATION DU RESULTAT ET DU NUMERO D'ORDRE
        call getvid('MINMAX', 'RESULTAT', iocc=1, scal=resuco, nbret=nr)
    else
        resuco = ' '
    end if
    call getStores(resuco, 'MINMAX', 1, 0.d0, nbStore, listStore, listTime, &
                   lUserOrder=ASTER_TRUE)
!
!     --- ON PARCOURT LES OCCURENCES DU MOT CLE 'MINMAX':
!     =====================================================
!
    do iocc = 1, nbocc
!
        call createRows(mailla, 'MINMAX', iocc, iocc, ASTER_TRUE, rows)
!
!     --- BOUCLE SUR LES NUMEROS D'ORDRE:
!     ===================================
!
        do iStore = 1, nbStore
            numo = listStore(iStore)
            inst = listTime(iStore)
            if (indch .eq. 0) then
                call getvtx('MINMAX', 'NOM_CHAM', iocc=iocc, scal=nomcha, nbret=iret)
                call rsexch(' ', resuco, nomcha, numo, cham, iret)
                if (iret .ne. 0) cycle
            else
                cham = chamgd(1:19)
                nomcha = chamgd
                numo = 0
            end if
!
            call dismoi('TYPE_CHAMP', cham, 'CHAMP', repk=tych, arret='C', ier=iret)
!
            call dismoi('NOM_GD', cham, 'CHAMP', repk=nomgd, arret='C', ier=iret)
            if (nomgd(6:6) .eq. 'C') exit
!
!         --- COMPOSANTES DU POST-TRAITEMENT
            call getvtx('MINMAX', 'NOM_CMP', iocc=iocc, nbval=nzero, vect=k8b, nbret=nbcmp)
            nbcmp = -nbcmp
            AS_ALLOCATE(vk8=cmp, size=nbcmp)
            call getvtx('MINMAX', 'NOM_CMP', iocc=iocc, nbval=nbcmp, vect=cmp, nbret=iret)
!
!         --- CALCUL ET STOCKAGE DES MINMAX
!
            if (tych(1:2) .eq. 'EL') then
                call pemaxe(resu, nomcha, modele, cham, nbcmp, cmp, numo, inst, rows)
            else
                call pemaxn(resu, nomcha, modele, cham, nbcmp, cmp, numo, inst, rows)
            end if
!
            AS_DEALLOCATE(vk8=cmp)
!
        end do
        call deleteRows(rows)
    end do
!
    call jedema()
!
end subroutine
