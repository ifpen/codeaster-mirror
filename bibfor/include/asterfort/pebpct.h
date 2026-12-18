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
!
interface
    subroutine pebpct(rows, iRow, chams, tych, cespoi, nomcmp, nbintv, &
                      lbornes, borne, norme, lseuil, seuil, borpct, voltot)
        use postElem_module, only: PostElemRows
        type(PostElemRows), intent(in) :: rows
        integer(kind=8), intent(in) :: iRow, nbintv
        character(len=19), intent(in) :: chams, cespoi
        character(len=4), intent(in) :: tych
        character(len=8), intent(in) :: nomcmp, norme
        aster_logical, intent(in) :: lbornes, lseuil
        real(kind=8), intent(in) :: borne(2), seuil
        real(kind=8), intent(out) :: borpct(3, nbintv), voltot
    end subroutine pebpct
end interface
