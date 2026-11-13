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
function lcp_has_ligrel_cp(nume_equa)
!
    implicit none
!
#include "asterf_types.h"
#include "asterfort/jedema.h"
#include "asterfort/jeexin.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jenuno.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnum.h"
!
    character(len=*), intent(in) :: nume_equa
    aster_logical :: lcp_has_ligrel_cp
!
! --------------------------------------------------------------------------------------------------
!
! HPC - LIGREL_CP (coupling/contact finite element descriptors)
!
! Is there a LIGREL_CP in the local numbering ?
! No communication: a proc which shares a LIGREL_CP with another one (joints) has it in its
! local numbering, so this test is consistent between the procs communicating through
! lcp_update_alias_values.
!
! In  nume_equa : name of the NUME_EQUA
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8) :: nlili, ili, iret
    character(len=19) :: numeq, nomlig
    character(len=24), pointer :: tco(:) => null()
!
    call jemarq()
    lcp_has_ligrel_cp = ASTER_FALSE
    numeq = nume_equa
    call jeexin(numeq//'.REFP', iret)
    if (iret .eq. 0) goto 999
    call jelira(numeq//'.LILI', 'NOMMAX', ival=nlili)
    do ili = 2, nlili
        call jenuno(jexnum(numeq//'.LILI', ili), nomlig)
        call jeexin(nomlig//'._TCO', iret)
        if (iret .ne. 0) then
            call jeveuo(nomlig//'._TCO', 'L', vk24=tco)
            if (tco(1) .eq. 'LIGREL_CP') then
                lcp_has_ligrel_cp = ASTER_TRUE
                exit
            end if
        end if
    end do
999 continue
    call jedema()
!
end function
