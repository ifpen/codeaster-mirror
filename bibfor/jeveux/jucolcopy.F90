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
subroutine jucolcopy(nomcol, nbobj, ntot, values)
    implicit none
#include "asterfort/assert.h"
#include "asterfort/jedema.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexatr.h"
#include "asterfort/jexnum.h"
    character(len=*), intent(in) :: nomcol
    integer(kind=8), intent(in) :: nbobj, ntot
    integer(kind=8), intent(out) :: values(ntot)
! ----------------------------------------------------------------------
! Copie de tous les objets d'une collection dispersée d'entiers, dans l'ordre de leurs
! numéros (LONUTI valeurs par objet), en un seul appel.
!
! IN  NOMCOL : NOM DE LA COLLECTION (TOUS LES OBJETS DOIVENT EXISTER)
! IN  NBOBJ  : NOMBRE D'OBJETS (NUTIOC = NMAXOC)
! IN  NTOT   : SOMME DES LONUTI DES OBJETS
! OUT VALUES : CONCATENATION DES VALEURS DES OBJETS
! ----------------------------------------------------------------------
    integer(kind=8) :: iobj, nutioc, pos, nval
    integer(kind=8), pointer :: vluti(:) => null(), vobj(:) => null()
!
    call jemarq()
    call jelira(nomcol, 'NUTIOC', nutioc)
    ASSERT(nutioc .eq. nbobj)
    call jeveuo(jexatr(nomcol, 'LONUTI'), 'L', vi=vluti)
    pos = 0
    do iobj = 1, nbobj
        nval = vluti(iobj)
        ASSERT(pos+nval .le. ntot)
        if (nval .gt. 0) then
            call jeveuo(jexnum(nomcol, iobj), 'L', vi=vobj)
            values(pos+1:pos+nval) = vobj(1:nval)
        end if
        pos = pos+nval
    end do
    ASSERT(pos .eq. ntot)
    call jedema()
end subroutine
