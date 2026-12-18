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
subroutine peritv(tablOut, field, lLocal, lResult, numeStore, inst, rows, lnrsr0)
!
    use postElem_module, only: PostElemRows, getCellValues, reduceExtrema, sumCells
    implicit none
!
#include "asterf_types.h"
#include "asterc/r8maem.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/dismoi.h"
#include "asterfort/int_to_char8.h"
#include "asterfort/jeveuo.h"
#include "asterfort/tbajli.h"
#include "asterfort/utmess.h"
!
    character(len=*), intent(in) :: tablOut
    character(len=19), intent(in) :: field
    aster_logical, intent(in) :: lLocal, lResult
    integer(kind=8), intent(in) :: numeStore
    real(kind=8), intent(in) :: inst
    type(PostElemRows), intent(in) :: rows
    real(kind=8), intent(inout) :: lnrsr0(rows%nbRow)
!
! --------------------------------------------------------------------------------------------------
!
! POST_ELEM / RICE_TRACEY
!
! Compute the growth rate of each row and add it in the table
!
! --------------------------------------------------------------------------------------------------
!
! In  tablOut          : output table
! In  field            : elementary field of option RICE_TRACEY
! In  lLocal           : flag for the maximum on the cells, else integration of the mean values
! In  lResult          : flag for storing index and time in the table
! In  numeStore        : index of current storing index
! In  inst             : current time
! In  rows             : rows of the table
! IO  lnrsr0           : logarithm of the growth rate of each row
!
! --------------------------------------------------------------------------------------------------
!
! - Components of the field: triaxiality, growth rate, volume, cell, plastic strain increment
    integer(kind=8), parameter :: nbCmp = 5
    character(len=16), parameter :: paraName(6) = (/ &
                                    'NUME_ORDRE      ', 'INST            ', &
                                    'LIEU            ', 'ENTITE          ', &
                                    'TX_CROIS_CAVITES', 'VOLUME_CONCERNE '/)
    complex(kind=8), parameter :: c16b = (0.d0, 0.d0)
    character(len=8) :: mesh
    character(len=24) :: valk(2)
    integer(kind=8) :: iRow, iCell, nbCell, cellNume, cellGlob
    real(kind=8) :: valr(3), triax, depseq
    integer(kind=8), pointer :: numalg(:) => null(), cellMax(:) => null(), cellLoc(:) => null()
    real(kind=8), pointer :: cellVale(:) => null(), c(:) => null()
    real(kind=8), pointer :: rate(:) => null(), volume(:) => null(), sums(:) => null()
!
! --------------------------------------------------------------------------------------------------
!
    if (rows%nbRow .eq. 0) goto 999
    call dismoi('NOM_MAILLA', field, 'CHAMP', repk=mesh)
    call dismoi('NB_MA_MAILLA', mesh, 'MAILLAGE', repi=nbCell)
    call getCellValues(field, nbCmp, cellVale)
    AS_ALLOCATE(vr=rate, size=rows%nbRow)
    AS_ALLOCATE(vr=volume, size=rows%nbRow)
!
    if (lLocal) then
! ----- Cell with the maximum growth rate and its volume
        if (rows%lParallelMesh) call jeveuo(mesh//'.NUMALG', 'L', vi=numalg)
        AS_ALLOCATE(vi=cellMax, size=rows%nbRow)
        AS_ALLOCATE(vi=cellLoc, size=rows%nbRow)
        rate(:) = -r8maem()
        do iRow = 1, rows%nbRow
            do iCell = rows%first(iRow), rows%first(iRow)+rows%nbCell(iRow)-1
                cellNume = rows%cell(iCell)
                c => cellVale(nbCmp*cellNume+1:nbCmp*(cellNume+1))
! ------------- No volume: cell without value
                if (c(3) .gt. 0.d0 .and. c(2) .gt. rate(iRow)) then
                    cellGlob = cellNume
                    if (rows%lParallelMesh) cellGlob = numalg(cellNume)+1
                    rate(iRow) = c(2)
                    volume(iRow) = c(3)
                    cellMax(iRow) = cellGlob
                end if
            end do
        end do
        if (rows%lParallelMesh) then
            cellLoc(:) = cellMax(:)
            call reduceExtrema('MPI_MAX', rows%nbRow, rate, cellMax)
            do iRow = 1, rows%nbRow
                if (cellLoc(iRow) .ne. cellMax(iRow)) volume(iRow) = 0.d0
            end do
            call asmpi_comm_vect('MPI_SUM', 'R', nbval=rows%nbRow, vr=volume)
        end if
    else
! ----- Mean values of the triaxiality and of the plastic strain increment, weighted by the volume
        do cellNume = 1, nbCell
            c => cellVale(nbCmp*cellNume+1:nbCmp*(cellNume+1))
            c(1) = c(1)*c(3)
            c(5) = c(5)*c(3)
        end do
        AS_ALLOCATE(vr=sums, size=nbCmp*rows%nbRow)
        call sumCells(cellVale, rows, nbCmp, sums)
        do iRow = 1, rows%nbRow
            c => sums(nbCmp*(iRow-1)+1:nbCmp*iRow)
            volume(iRow) = c(3)
            triax = c(1)/c(3)
            depseq = c(5)/c(3)
            lnrsr0(iRow) = lnrsr0(iRow)+0.283d0*sign(1.d0, triax)*exp(1.5d0*abs(triax))*depseq
            rate(iRow) = exp(lnrsr0(iRow))
        end do
        AS_DEALLOCATE(vr=sums)
    end if
!
    valr(1) = inst
    do iRow = 1, rows%nbRow
        if (volume(iRow) .le. 0.d0) call utmess('F', 'UTILITAI3_81', sk=rows%name(iRow))
        valr(2) = rate(iRow)
        valr(3) = volume(iRow)
        valk(1) = rows%name(iRow)
        valk(2) = rows%entity(iRow)
        if (lLocal) then
            valk(1) = ' '
            if (cellMax(iRow) .ne. 0) valk(1) = int_to_char8(cellMax(iRow))
            valk(2) = 'MAILLE'
        end if
        if (lResult) then
            call tbajli(tablOut, 6, paraName, [numeStore], valr, [c16b], valk, 0)
        else
            call tbajli(tablOut, 4, paraName(3), [numeStore], valr(2), [c16b], valk, 0)
        end if
    end do
!
    AS_DEALLOCATE(vr=cellVale)
    AS_DEALLOCATE(vr=rate)
    AS_DEALLOCATE(vr=volume)
    if (lLocal) then
        AS_DEALLOCATE(vi=cellMax)
        AS_DEALLOCATE(vi=cellLoc)
    end if
!
999 continue
end subroutine
