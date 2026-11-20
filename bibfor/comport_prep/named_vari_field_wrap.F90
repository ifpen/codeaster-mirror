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
subroutine named_vari_field_wrap(result, field_type, field_in, ligrel, field_out, &
                                 label, nume_store, codret)
!
    implicit none
!
#include "asterf_types.h"
#include "asterfort/named_vari_field.h"
!
    character(len=8), intent(in) :: result
    integer(kind=8), intent(in) :: nume_store
    character(len=16), intent(in) :: field_type
    character(len=19), intent(in) :: field_in
    character(len=19), intent(in) :: ligrel
    character(len=19), intent(in) :: field_out
    character(len=19), intent(in) :: label
    integer(kind=8), intent(out) :: codret
!
! --------------------------------------------------------------------------------------------------
!
! Field of internal (VARI_ELGA) or metallurgical (META_ELNO) variables with the components
! regrouped by name, created on the global base (see named_vari_field)
!
! --------------------------------------------------------------------------------------------------
!
    call named_vari_field(result, nume_store, field_type, field_in, ligrel, &
                          ASTER_FALSE, 'G', field_out, label, codret)
!
end subroutine
