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
subroutine irvari(ifi, field_med, vari_elga, field_loca, ligrel, &
                  nb_cmp_sele, cmp_name_sele, partie, numpt, instan, &
                  nume_store, nbmaec, limaec, result, cara_elem, &
                  carael, lfichUniq, codret)
!
    implicit none
!
#include "asterfort/assert.h"
#include "asterfort/detrsd.h"
#include "asterfort/irceme.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jemarq.h"
#include "asterfort/named_vari_field.h"
!
    integer(kind=8), intent(in) :: ifi
    character(len=64), intent(in) :: field_med
    character(len=19), intent(in) :: vari_elga
    character(len=8), intent(in) :: field_loca
    character(len=19), intent(in) :: ligrel
    integer(kind=8), intent(in) :: nb_cmp_sele
    character(len=*), intent(in) :: cmp_name_sele(*)
    character(len=*), intent(in) :: partie
    integer(kind=8), intent(in) :: numpt
    real(kind=8), intent(in) :: instan
    integer(kind=8), intent(in) :: nume_store
    integer(kind=8), intent(in) :: nbmaec
    integer(kind=8), intent(in) :: limaec(*)
    character(len=8), intent(in) :: result
    character(len=8), intent(in) :: cara_elem, carael
    aster_logical, intent(in) :: lfichUniq
    integer(kind=8), intent(out) :: codret
!
! --------------------------------------------------------------------------------------------------
!
! Print the internal variables in MED file with their names (VARI_ELGA_NOMME)
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8) :: nbCmpDyna
    character(len=16), parameter :: field_type = 'VARI_ELGA'
    character(len=19), parameter :: vari_elgr = '&&IRVARI.VARIELGR'
    character(len=19), parameter :: label_med = '&&IRVARI.LABELMED'
    character(len=64) :: nomres
!
! --------------------------------------------------------------------------------------------------
!
    call jemarq()
    ASSERT(field_loca .eq. 'ELGA')
    call named_vari_field(result, nume_store, field_type, vari_elga, ligrel, &
                          lfichUniq, 'V', vari_elgr, label_med, codret)
    if (codret .eq. 0) then
        nomres = field_med(1:8)//'VARI_ELGA_NOMME'
        nbCmpDyna = 0
        call irceme(ifi, nomres, vari_elgr, field_loca, ligrel, &
                    nb_cmp_sele, cmp_name_sele, label_med, partie, numpt, &
                    instan, nume_store, nbmaec, limaec, cara_elem, &
                    carael, field_type, nbCmpDyna, lfichUniq, codret)
    end if
    call detrsd('CHAM_ELEM', vari_elgr)
    call jedetr(label_med)
    call jedema()
end subroutine
