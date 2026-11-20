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
subroutine irmeta(ifi, field_med, meta_elno, field_loca, ligrel, &
                  nb_cmp_sele, cmp_name_sele, partie, numpt, instan, &
                  nume_store, nbmaec, limaec, result, cara_elem, &
                  lfichUniq, codret)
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
    character(len=19), intent(in) :: meta_elno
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
    character(len=8), intent(in) :: cara_elem
    aster_logical, intent(in) :: lfichUniq
    integer(kind=8), intent(out) :: codret
!
! --------------------------------------------------------------------------------------------------
!
! Print the metallurgical variables in MED file with their names (META_ELNO_NOMME)
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8) :: nbCmpDyna
    character(len=16), parameter :: field_type = 'META_ELNO'
    character(len=19), parameter :: meta_elnr = '&&IRMETA.VARIELGR'
    character(len=19), parameter :: label_med = '&&IRMETA.LABELMED'
    character(len=64) :: nomres
!
! --------------------------------------------------------------------------------------------------
!
    call jemarq()
    ASSERT(field_loca .eq. 'ELNO')
    call named_vari_field(result, nume_store, field_type, meta_elno, ligrel, &
                          lfichUniq, 'V', meta_elnr, label_med, codret)
    if (codret .eq. 0) then
        nomres = field_med(1:8)//'META_ELNO_NOMME'
        nbCmpDyna = 0
        call irceme(ifi, nomres, meta_elnr, field_loca, ligrel, &
                    nb_cmp_sele, cmp_name_sele, label_med, partie, numpt, &
                    instan, nume_store, nbmaec, limaec, cara_elem, &
                    cara_elem, field_type, nbCmpDyna, lfichUniq, codret)
    end if
    call detrsd('CHAM_ELEM', meta_elnr)
    call jedetr(label_med)
    call jedema()
end subroutine
