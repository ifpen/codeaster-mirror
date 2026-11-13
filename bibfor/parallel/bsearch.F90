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
function bsearch(gid, nuniq, v_req)
    implicit none
    integer(kind=8), intent(in) :: gid, nuniq
    integer(kind=8) :: ipos, lo, hi, mid, bsearch
    integer(kind=8) :: v_req(*)
    bsearch = 0
    lo = 1
    hi = nuniq
    do while (lo .le. hi)
        mid = (lo+hi)/2
        if (v_req(mid) .eq. gid) then
            ipos = mid
            exit
        else if (v_req(mid) .lt. gid) then
            lo = mid+1
        else
            hi = mid-1
        end if
    end do
end function bsearch
