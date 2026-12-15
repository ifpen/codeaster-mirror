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
subroutine jucolsize(nomcol, attr, nmaxoc, sizes)
    implicit none
#include "asterfort/assert.h"
#include "asterfort/jedema.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexatr.h"
    character(len=*), intent(in) :: nomcol, attr
    integer(kind=8), intent(in) :: nmaxoc
    integer(kind=8), intent(out) :: sizes(nmaxoc)
! ----------------------------------------------------------------------
! Longueurs (LONMAX ou LONUTI) de tous les objets d'une collection dispersée, lues en un
! seul accès : interroger chaque objet (jelira) parcourt toute la collection.
!
! IN  NOMCOL : NOM DE LA COLLECTION
! IN  ATTR   : 'LONMAX' OU 'LONUTI'
! IN  NMAXOC : NOMBRE D'OBJETS DEMANDES (LES PREMIERS, AU PLUS LE NMAXOC DE LA COLLECTION)
! OUT SIZES  : LONGUEUR DE CHACUN DE CES OBJETS
! ----------------------------------------------------------------------
    character(len=8) :: modlon
    integer(kind=8) :: nmax, lonc
    integer(kind=8), pointer :: vlong(:) => null()
!
    ASSERT(attr .eq. 'LONMAX' .or. attr .eq. 'LONUTI')
    call jemarq()
    call jelira(nomcol, 'NMAXOC', nmax)
    ASSERT(nmaxoc .le. nmax)
    call jelira(nomcol, 'MODELONG', cval=modlon)
    if (modlon .eq. 'CONSTANT') then
        call jelira(nomcol, 'LONMAX', lonc)
        sizes(1:nmaxoc) = lonc
    else
        call jeveuo(jexatr(nomcol, attr), 'L', vi=vlong)
        sizes(1:nmaxoc) = vlong(1:nmaxoc)
    end if
    call jedema()
end subroutine
