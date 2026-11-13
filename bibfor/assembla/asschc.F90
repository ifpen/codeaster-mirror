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

subroutine asschc(matas, nbchc, lchci, nomnu, cumul)
    implicit none
#include "asterf_types.h"
#include "jeveux.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/assert.h"
#include "asterfort/dismoi.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jeexin.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jenonu.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnom.h"
#include "asterfort/jexnum.h"
#include "asterfort/lcp_has_ligrel_cp.h"
#include "asterfort/lcp_update_alias_values.h"
#include "asterfort/wkvect.h"
!
    character(len=*) :: matas, lchci(*), nomnu
    character(len=1) :: base
    integer(kind=8) :: nbchc
!-----------------------------------------------------------------------
!  BUT : ON NOTE LES DDLS ELIMINES PAR LES CHARGES CINEMATIQUES
!
!  REMARQUE : LE RESTE DU TRAITEMENT DES CHARGES CINEMATIQUES EST FAIT
!             AU DERNIER MOMENT (ASMCHC+CSMBGG)
!
!-----------------------------------------------------------------------
! VAR  MATAS   K*19    : NOM DE LA MATR_ASSE
! IN   NBCHC   I       : NOMBRE DE CHARGE CINEMATIQUES
! IN   LCHCI   K*      : LISTE DES NOMS DES CHARGES CINEMATIQUES
!                        L'EFFET DE CES CHARGES EST CUMULE DANS MATAS
! IN   NOMNU   K*14    : NOM DE LA NUMEROTATION
! IN   CUMUL   K4      : 'ZERO' / 'CUMU'
!-----------------------------------------------------------------------
!----------------------------------------------------------------------
!     VARIABLES LOCALES
!----------------------------------------------------------------------
    character(len=4) :: cumul
    character(len=8) :: gd
    character(len=14) :: nu
    character(len=19) :: mat, nomch
    integer(kind=8) ::   neq, numgd, iddes, nec, jccid, idprno
    integer(kind=8) :: nelim, jafci, nimp, imp, ino, iddl, ieq, ich, imatd
    integer(kind=8), pointer :: nugl(:) => null()
    real(kind=8), pointer :: v_elim(:) => null()
    character(len=8) :: mesh
    aster_logical :: l_lcp
    integer(kind=8), pointer :: nequ(:) => null()
    character(len=24), pointer :: refa(:) => null()
!----------------------------------------------------------------------
!
    call jemarq()
    mat = matas
    call jeveuo(mat//'.REFA', 'E', vk24=refa)
    nu = nomnu
    ASSERT(refa(2) .eq. nu)
    if (nbchc .eq. 0) goto 40
!
!     -- IL N'Y A PEUT-ETRE AUCUN DDL A ELIMINER (CHAR_CINE VIDES) :
    nimp = 0
    do ich = 1, nbchc
        nomch = lchci(ich)
        call jeveuo(nomch//'.AFCI', 'L', jafci)
        nimp = nimp+zi(jafci)
    end do
!   -- HPC: with a LIGREL_CP, the procs must go on (point to point communications below)
    call dismoi('NOM_MAILLA', nu, 'NUME_DDL', repk=mesh)
    l_lcp = ASTER_FALSE
    if (isParallelMesh(mesh)) then
        l_lcp = lcp_has_ligrel_cp(nu//'.NUME')
    end if
    if (nimp .eq. 0 .and. .not. l_lcp) goto 40
!
!
    call jeexin(nu//'.NUML.DELG', imatd)
    call jeveuo(nu//'.NUME.NEQU', 'L', vi=nequ)
    if (imatd .ne. 0) then
        call jeveuo(nu//'.NUML.NUGL', 'L', vi=nugl)
    end if
    neq = nequ(1)
    call dismoi('NOM_GD', nu, 'NUME_DDL', repk=gd)
    call jenonu(jexnom('&CATA.GD.NOMGD', gd), numgd)
    call jeveuo(jexnum('&CATA.GD.DESCRIGD', numgd), 'L', iddes)
    nec = zi(iddes+2)
    call jelira(mat//'.REFA', 'CLAS', cval=base)
!
    if (cumul .eq. 'ZERO') then
        call jedetr(mat//'.CCID')
        call wkvect(mat//'.CCID', base//' V I ', neq+1, jccid)
    else if (cumul .eq. 'CUMU') then
        call jeveuo(mat//'.CCID', 'E', jccid)
    else
        ASSERT(.false.)
    end if
!
!
    call jeveuo(jexnum(nu//'.NUME.PRNO', 1), 'L', idprno)
    nelim = 0
    do ich = 1, nbchc
        nomch = lchci(ich)
        call jeveuo(nomch//'.AFCI', 'L', jafci)
        nimp = zi(jafci)
        do imp = 1, nimp
            ino = zi(jafci+3*(imp-1)+1)
            iddl = zi(jafci+3*(imp-1)+2)
            ieq = zi(idprno-1+(nec+2)*(ino-1)+1)+iddl-1
            zi(jccid-1+ieq) = 1
        end do
    end do
!
!   -- HPC: the dofs of the virtual nodes of the LIGREL_CP (LIAISON_MASSIF, contact) are
!      aliases of physical dofs owned by another proc: they must be eliminated too
    if (l_lcp) then
        AS_ALLOCATE(vr=v_elim, size=neq)
        do ieq = 1, neq
            v_elim(ieq) = dble(zi(jccid-1+ieq))
        end do
        call lcp_update_alias_values(nu//'.NUME', v_elim)
        do ieq = 1, neq
            if (v_elim(ieq) .gt. 0.5d0) zi(jccid-1+ieq) = 1
        end do
        AS_DEALLOCATE(vr=v_elim)
    end if
!
    nelim = 0
    do ieq = 1, neq
        if (imatd .ne. 0) then
            if (nugl(ieq) .eq. 0) goto 30
        end if
        if (zi(jccid-1+ieq) .eq. 1) nelim = nelim+1
30      continue
    end do
    zi(jccid-1+neq+1) = nelim
    if (nelim .gt. 0) refa(3) = 'ELIML'
!
!
40  continue
    call jedema()
end subroutine
