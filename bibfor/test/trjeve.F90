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
subroutine trjeve(ific, nocc)
    implicit none
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/getvis.h"
#include "asterfort/getvr8.h"
#include "asterfort/getvtx.h"
#include "asterfort/tresu_obj.h"
#include "asterfort/tresu_ordgrd.h"
#include "asterfort/tresu_read_refe.h"
#include "asterfort/tresu_tole.h"
#include "asterfort/utmess.h"
    integer(kind=8), intent(in) :: ific
    integer(kind=8), intent(in) :: nocc
!     COMMANDE:  TEST_RESU
!                MOT CLE FACTEUR "OBJET"
! ----------------------------------------------------------------------
    integer(kind=8) :: iocc, refi, refir, n1, n2, n2r, n2i, n2ir, iret
    real(kind=8) :: epsi, epsir, refr, refrr
    character(len=3) :: ssigne
    character(len=8) :: crit
    character(len=16) :: tbtxt(2), tbref(2)
    character(len=24) :: nomobj
    aster_logical :: lref, lcalc
    aster_logical :: skip
    real(kind=8) :: ordgrd
!     ------------------------------------------------------------------
!
    do iocc = 1, nocc
        call getvtx('OBJET', 'NOM', iocc=iocc, scal=nomobj, nbret=n1)
        call getvtx('OBJET', 'VALE_ABS', iocc=iocc, scal=ssigne, nbret=n1)
        call tresu_tole('TOLE_MACHINE', epsi, mcf='OBJET', iocc=iocc)
        call getvtx('OBJET', 'CRITERE', iocc=iocc, scal=crit, nbret=n1)
!
        call tresu_read_refe('OBJET', iocc, tbtxt)
        lref = .false.
        call tresu_tole('PRECISION', epsir, mcf='OBJET', iocc=iocc, nbv=iret)
        if (iret .ne. 0) then
            lref = .true.
            tbref(1) = tbtxt(1)
            tbref(2) = tbtxt(2)
            tbtxt(1) = 'NON_REGRESSION'
        end if
!
        write (ific, *) '---- OBJET '
        write (ific, *) '     ', nomobj
!
        call getvis('OBJET', 'VALE_CALC_I', iocc=iocc, scal=refi, nbret=n2i)
        call getvr8('OBJET', 'VALE_CALC', iocc=iocc, scal=refr, nbret=n2)
        lcalc = (n2i+n2) .ne. 0
        n2ir = 0
        n2r = 0
        if (lref) then
            call getvis('OBJET', 'VALE_REFE_I', iocc=iocc, scal=refir, nbret=n2ir)
            call getvr8('OBJET', 'VALE_REFE', iocc=iocc, scal=refrr, nbret=n2r)
            ASSERT(.not. lcalc .or. (n2i .eq. n2ir .and. n2 .eq. n2r))
        end if
        ASSERT(lcalc .or. lref)
!
        if ((n2i+n2ir) .ne. 0) then
            if (lcalc) then
                call tresu_obj(nomobj, 'I', tbtxt, refi, refr, &
                               epsi, crit, .true._1, ssigne)
            end if
            if (lref) then
                call tresu_obj(nomobj, 'I', tbref, refir, refrr, &
                               epsir, crit,.not. lcalc, ssigne)
            end if
        else
            skip = .false.
            ordgrd = 1.d0
            if (lcalc) then
                call tresu_ordgrd(refr, skip, ordgrd, mcf='OBJET', iocc=iocc)
                if (skip .and. .not. lref) then
                    call utmess('I', 'TEST0_11')
                end if
                call tresu_obj(nomobj, 'R', tbtxt, refi, refr, &
                               epsi, crit, .true._1, ssigne, ignore=skip, &
                               compare=ordgrd)
            end if
            if (lref) then
                call tresu_obj(nomobj, 'R', tbref, refir, refrr, &
                               epsir, crit,.not. lcalc, ssigne)
            end if
        end if
        write (ific, *) ' '
    end do
!
!
end subroutine
