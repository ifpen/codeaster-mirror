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

subroutine tresu_tole(mcs, epsi, epsi_para, mcf, iocc, nbv)
    implicit none
#include "asterfort/assert.h"
#include "asterfort/getvr8.h"
#include "asterfort/utmess.h"
    character(len=*), intent(in) :: mcs
    real(kind=8), intent(out) :: epsi
    real(kind=8), intent(out), optional :: epsi_para
    character(len=*), intent(in), optional :: mcf
    integer(kind=8), intent(in), optional :: iocc
    integer(kind=8), intent(out), optional :: nbv
!
!   Read the TOLE_MACHINE or PRECISION keyword value
!
!   This keyword contains one or two values. In this case, the first one is the
!   tolerance used to test the value and the second one is the precision used
!   to find the access parameter (time, frequency...) in the result data structure.
!
!   Optional keywords:
!   - Only mcs and epsi are mandatory.
!   - nbv is the number of provided values.
!   - By default, mcf=' '. If it is present, iocc is mandatory.
!
    integer(kind=8) :: unbv, uioc
    real(kind=8) :: default(2)
    character(len=24) :: umcf
!   to print the message only once
    aster_logical, save :: ipass = .false.
!
    ASSERT(mcs == 'TOLE_MACHINE' .or. mcs == 'PRECISION')
    ASSERT(ENSEMBLE2(mcf, iocc))
    if (absent(mcf)) then
        umcf = ' '
        uioc = 0
    else
        umcf = mcf
        uioc = iocc
    end if
!
    default(1) = 1.d-6
    default(2) = 1.d-6
!
    call getvr8(umcf, mcs, iocc=uioc, nbval=0, nbret=unbv)
    unbv = -unbv
    if (unbv .eq. 1) then
        call getvr8(umcf, mcs, iocc=uioc, scal=default(1))
        default(2) = default(1)
    else if (unbv .eq. 2) then
        call getvr8(umcf, mcs, iocc=uioc, nbval=2, vect=default)
    else
        ASSERT(unbv .eq. 0)
    end if
!
#ifdef ASTER_TEST_STRICT
!   Does not use TOLE_MACHINE (except for the parameter) if ASTER_TEST_STRICT
    default(1) = 1.d-6
    if (.not. ipass) then
        call utmess('I', 'TEST0_6', sr=default(1))
    end if
#endif
    ipass = .true.
!
    epsi = default(1)
    if (present(epsi_para)) then
        epsi_para = default(2)
    end if
    if (present(nbv)) then
        nbv = unbv
    end if
end subroutine
