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
module as_med_module
    implicit none
    private
!
! default version of the files written: first version that stores the description of
! the fields (physical quantity and symbolic name)
    integer(kind=8), parameter :: dflt_vers(3) = (/4, 2, 0/)

!
#include "asterc/asmpi_comm.h"
#include "asterc/getexm.h"
#include "asterfort/getvtx.h"
#include "asterfort/as_mfiope.h"
#include "asterfort/as_mpfope.h"
#include "asterfort/as_mfivop.h"
#include "asterfort/as_mlbnuv.h"
#include "asterfort/utmess.h"

    public :: as_med_open

contains
!
!>  Open a med file in read, write or read+write mode.
!>  In write mode (creation of a new file) the version of the med format may be
!>  selected: "4.2.0" (default) or "5.x", not greater than the version of the med
!>  library. The versions 6.0 are excluded: MEDfieldValueWithProfileWr fails on some
!>  results. The version value is ignored in other opening modes.
!
!>  @param[out]     fid     file identifier
!>  @param[in]      nom     filename
!>  @param[in]      acces   open mode (see med.h for details)
!>  @param[out]     cret    exit code
    subroutine as_med_open(fid, nom, acces, cret, parallel)
!
        med_idt, intent(out) :: fid
        character(len=*), intent(in) :: nom
        aster_int, intent(in) :: acces
        aster_int, intent(out) :: cret
        aster_logical, optional, intent(in) :: parallel
!
        integer(kind=8), parameter :: med_acc_creat = 3
        character(len=8) :: tvers
        integer(kind=8) :: nbret, vers(3), vlib(3), comm_w
        aster_logical :: mpi
        mpi_int :: world
!
        vers = dflt_vers
!
        mpi = .false.
        if (present(parallel)) mpi = parallel
!
        if (mpi) then
            call asmpi_comm('GET', world)
            comm_w = world
            call as_mpfope(fid, nom, acces, comm_w, cret)
        else
            if (acces .eq. med_acc_creat) then
                if (getexm(' ', 'VERSION_MED') .eq. 1) then
                    call getvtx(' ', 'VERSION_MED', nbval=1, scal=tvers, nbret=nbret)
                    if (nbret .eq. 1) then
!               TODO create a dedicated function if more than one digit
                        read (tvers(1:1), '(i1)') vers(1)
                        read (tvers(3:3), '(i1)') vers(2)
                        read (tvers(5:5), '(i1)') vers(3)
                    end if
                end if
                call as_mlbnuv(vlib(1), vlib(2), vlib(3), cret)
                if (.not. ((vers(1) .eq. 4 .and. vers(2) .eq. 2) .or. vers(1) .eq. 5) .or. &
                    100*vers(1)+vers(2) .gt. 100*vlib(1)+vlib(2)) then
                    call utmess('F', 'MED_9', ni=3, vali=vers)
                end if
                call utmess('I', 'MED_8', ni=3, vali=vers)
                call as_mfivop(fid, nom, acces, &
                               vers(1), vers(2), vers(3), &
                               cret)
            else
                call as_mfiope(fid, nom, acces, cret)
            end if
        end if
!
    end subroutine as_med_open
!
end module as_med_module
