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
subroutine pegrma(mesh, groupName, nbCell, listCell, lSkip)
!
    implicit none
!
#include "asterf_types.h"
#include "asterfort/existGrpMa.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jelira.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnom.h"
#include "asterfort/utmess.h"
!
    character(len=8), intent(in) :: mesh
    character(len=24), intent(in) :: groupName
    integer(kind=8), intent(out) :: nbCell
    integer(kind=8), pointer :: listCell(:)
    aster_logical, intent(out) :: lSkip
!
! --------------------------------------------------------------------------------------------------
!
! POST_ELEM
!
! Get the cells of a group
!
! On a parallel mesh, a group missing on the subdomain only is an empty list and is not ignored:
! every process must go through the same reductions and fill the same rows of the table.
!
! --------------------------------------------------------------------------------------------------
!
! In  mesh             : name of mesh
! In  groupName        : name of the group of cells
! Out nbCell           : number of cells
! Ptr listCell         : cells of the group
! Out lSkip            : flag for an empty group, to be ignored
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8), target, save :: noCell(1) = 0
    aster_logical :: lExist, lExistGlob
    character(len=24) :: valk(2)
!
! --------------------------------------------------------------------------------------------------
!
    nbCell = 0
    listCell => noCell
    call existGrpMa(mesh, groupName, lExist, lExistGlob)
    if (.not. lExistGlob) then
        valk(1) = groupName
        valk(2) = mesh
        call utmess('F', 'MODELISA7_77', nk=2, valk=valk)
    end if
    if (lExist) call jelira(jexnom(mesh//'.GROUPEMA', groupName), 'LONUTI', nbCell)
    if (nbCell .ne. 0) call jeveuo(jexnom(mesh//'.GROUPEMA', groupName), 'L', vi=listCell)
!
    lSkip = nbCell .eq. 0 .and. .not. isParallelMesh(mesh)
    if (lSkip) call utmess('A', 'UTILITAI3_47', sk=groupName)
!
end subroutine
