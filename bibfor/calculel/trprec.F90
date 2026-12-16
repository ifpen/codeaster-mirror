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

subroutine trprec(mcf, iocc, epsi, crit, epsi_para, crit_para, precision, lref)
    implicit none
#include "asterf_types.h"
#include "asterfort/getvtx.h"
#include "asterfort/tresu_tole.h"
    character(len=*), intent(in) :: mcf
    integer(kind=8), intent(in) :: iocc
    real(kind=8), intent(out) :: epsi, epsi_para, precision
    character(len=8), intent(out) :: crit, crit_para
    aster_logical, intent(out) :: lref

!   For the iocc-th occurence of RESU/GENE in TEST_RESU,
!   it returns:
!       - epsi: tolerance to be used for VALE_CALC
!       - crit: criteria ('RELATIF'/'ABSOLU') to be used for VALE_CALC
!       - epsi_para: tolerance to be used for the access parameter (INST, FREQ...)
!       - crit_para: criteria for the access parameter
!       - precision: tolerance to be used for VALE_REFE if any
!
!   Note:
!       - epsi_para is provided by the second value in TOLE_MACHINE.
!         PRECISION may also provide this value if TOLE_MACHINE does not.

    integer(kind=8) :: nbp, nc, nref
    real(kind=8) :: prec2, epsi_p2
    character(len=8) :: critr(2)
!     ------------------------------------------------------------------
!
    call tresu_tole('TOLE_MACHINE', epsi, epsi_para, mcf, iocc)
    call tresu_tole('PRECISION', prec2, epsi_p2, mcf, iocc, nbp)
    call getvtx(mcf, 'REFERENCE', iocc=iocc, nbret=nref)
    ! do not return default values of tresu_tole for PRECISION
    precision = 1.0d-3
    lref = nbp .ne. 0 .or. nref .ne. 0
    if (nbp .ge. 1) then
        precision = prec2
        if (nbp .eq. 2) then
            epsi_para = epsi_p2
        end if
    end if
!
    call getvtx(mcf, 'CRITERE', iocc=iocc, nbval=0, nbret=nc)
    nc = -nc
    if (nc .eq. 0) then
        crit = 'RELATIF'
        crit_para = 'RELATIF'
    else if (nc .eq. 1) then
        call getvtx(mcf, 'CRITERE', iocc=iocc, scal=crit, nbret=nc)
        crit_para = crit
    else
        call getvtx(mcf, 'CRITERE', iocc=iocc, nbval=2, vect=critr, &
                    nbret=nc)
        crit = critr(1)
        crit_para = critr(2)
    end if
!
end subroutine
