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
! Common tools of the keywords of POST_ELEM: list of storing indexes, rows of the table, sums
!
module postElem_module
!
    use searchlist_module, only: searchCandidates
    implicit none
    private
!
#include "asterc/r8prem.h"
#include "asterf_types.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/celver.h"
#include "asterfort/char8_to_int.h"
#include "asterfort/digdel.h"
#include "asterfort/dismoi.h"
#include "asterfort/getvem.h"
#include "asterfort/getvid.h"
#include "asterfort/getvis.h"
#include "asterfort/getvr8.h"
#include "asterfort/getvtx.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedetr.h"
#include "asterfort/jelira.h"
#include "asterfort/jenonu.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnom.h"
#include "asterfort/nbelem.h"
#include "asterfort/nbgrel.h"
#include "asterfort/ordis.h"
#include "asterfort/pegrma.h"
#include "asterfort/rsadpa.h"
#include "asterfort/rsutnu.h"
#include "asterfort/tbajli.h"
#include "asterfort/sdmpic.h"
#include "asterfort/umalma.h"
#include "asterfort/utmess.h"
#include "asterfort/uttrii.h"
#include "asterfort/wkvect.h"
#include "jeveux.h"
!
! - Rows of the table: a set of cells for each one
    type PostElemRows
        integer(kind=8) :: nbRow = 0
        aster_logical :: lParallelMesh = ASTER_FALSE
! ----- Type (TOUT, GROUP_MA or MAILLE), name of the set of cells and occurrence of the keyword
        character(len=8), pointer :: entity(:) => null()
        character(len=24), pointer :: name(:) => null()
        integer(kind=8), pointer :: iocc(:) => null()
! ----- Cells of row i: cell(first(i):first(i)+nbCell(i)-1), in ascending order
!       A row without cell on the subdomain has the single cell 0, to be ignored
        integer(kind=8), pointer :: nbCell(:) => null()
        integer(kind=8), pointer :: first(:) => null()
        integer(kind=8), pointer :: cell(:) => null()
    end type PostElemRows
!
    public :: PostElemRows, createRows, deleteRows
    public :: getCellValues, sumCells, sumRows, reduceExtrema
    public :: addEnergy, getStores
!
contains
!
! --------------------------------------------------------------------------------------------------
!
! createRows
!
! Get the rows of the table from keywords TOUT, GROUP_MA and MAILLE
!
! To be called before the loop on the storing indexes: reading the groups is expensive when there
! are many of them
!
! In  mesh             : name of mesh
! In  factorKeyword    : factor keyword
! In  iocc1            : first occurrence of the factor keyword
! In  iocc2            : last occurrence of the factor keyword
! In  lUnion           : flag to add a row for the union of the groups of each occurrence
! Out rows             : rows of the table
!
! --------------------------------------------------------------------------------------------------
    subroutine createRows(mesh, factorKeyword, iocc1, iocc2, lUnion, rows)
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=*), intent(in) :: factorKeyword
        integer(kind=8), intent(in) :: iocc1, iocc2
        aster_logical, intent(in) :: lUnion
        type(PostElemRows), intent(out) :: rows
! ----- Local
        integer(kind=8) :: iocc, nt, ng, nm, i, nbRowMax, nbCellMesh, nbCell, cellNume
        aster_logical :: lSkip
        character(len=24), pointer :: groupName(:) => null()
        character(len=8), pointer :: cellName(:) => null()
        integer(kind=8), pointer :: listCell(:) => null(), listUnion(:) => null()
!
        nbRowMax = 0
        do iocc = iocc1, iocc2
            call getvtx(factorKeyword, 'GROUP_MA', iocc=iocc, nbval=0, nbret=ng)
            call getvtx(factorKeyword, 'MAILLE', iocc=iocc, nbval=0, nbret=nm)
            nbRowMax = nbRowMax+2-ng-nm
        end do
        rows%lParallelMesh = isParallelMesh(mesh)
        call dismoi('NB_MA_MAILLA', mesh, 'MAILLAGE', repi=nbCellMesh)
        AS_ALLOCATE(vk8=rows%entity, size=nbRowMax)
        AS_ALLOCATE(vk24=rows%name, size=nbRowMax)
        AS_ALLOCATE(vi=rows%iocc, size=nbRowMax)
        AS_ALLOCATE(vi=rows%nbCell, size=nbRowMax)
        AS_ALLOCATE(vi=rows%first, size=nbRowMax)
        AS_ALLOCATE(vi=rows%cell, size=nbCellMesh)
!
        do iocc = iocc1, iocc2
            call getvtx(factorKeyword, 'TOUT', iocc=iocc, nbval=0, nbret=nt)
            if (nt .ne. 0) then
                AS_ALLOCATE(vi=listCell, size=nbCellMesh)
                do i = 1, nbCellMesh
                    listCell(i) = i
                end do
                call addRow(rows, iocc, 'TOUT', mesh, nbCellMesh, listCell)
                AS_DEALLOCATE(vi=listCell)
            end if
!
            call getvtx(factorKeyword, 'GROUP_MA', iocc=iocc, nbval=0, nbret=ng)
            if (ng .ne. 0) then
                ng = -ng
                AS_ALLOCATE(vk24=groupName, size=ng)
                call getvtx(factorKeyword, 'GROUP_MA', iocc=iocc, nbval=ng, vect=groupName)
                do i = 1, ng
                    call pegrma(mesh, groupName(i), nbCell, listCell, lSkip)
                    if (lSkip) cycle
                    call addRow(rows, iocc, 'GROUP_MA', groupName(i), nbCell, listCell)
                end do
                if (lUnion .and. ng .gt. 1) then
                    call umalma(mesh, groupName, ng, listUnion, nbCell)
                    call addRow(rows, iocc, 'GROUP_MA', 'UNION_GROUP_MA', nbCell, listUnion)
                    AS_DEALLOCATE(vi=listUnion)
                end if
                AS_DEALLOCATE(vk24=groupName)
            end if
!
            call getvtx(factorKeyword, 'MAILLE', iocc=iocc, nbval=0, nbret=nm)
            if (nm .ne. 0) then
                nm = -nm
                AS_ALLOCATE(vk8=cellName, size=nm)
                call getvem(mesh, 'MAILLE', factorKeyword, 'MAILLE', iocc, nm, cellName, i)
                do i = 1, nm
                    cellNume = char8_to_int(cellName(i))
                    if (cellNume .le. 0 .or. cellNume .gt. nbCellMesh) then
                        call utmess('A', 'UTILITAI3_49', sk=cellName(i))
                        cycle
                    end if
                    call addRow(rows, iocc, 'MAILLE', cellName(i), 1, [cellNume])
                end do
                AS_DEALLOCATE(vk8=cellName)
            end if
        end do
!
    end subroutine createRows
! --------------------------------------------------------------------------------------------------
!
! addRow
!
! Add a row
!
! IO  rows             : rows of the table
! In  iocc             : occurrence of the factor keyword
! In  entity           : type of the set of cells (TOUT, GROUP_MA or MAILLE)
! In  name             : name of the set of cells
! In  nbCell           : number of cells
! In  listCell         : list of cells
!
! --------------------------------------------------------------------------------------------------
    subroutine addRow(rows, iocc, entity, name, nbCell, listCell)
! ----- Parameters
        type(PostElemRows), intent(inout) :: rows
        integer(kind=8), intent(in) :: iocc, nbCell, listCell(*)
        character(len=*), intent(in) :: entity, name
! ----- Local
        integer(kind=8) :: first, last, iRow
        integer(kind=8), pointer :: cell(:) => null()
!
        iRow = rows%nbRow+1
        first = 1
        if (iRow .gt. 1) first = rows%first(iRow-1)+rows%nbCell(iRow-1)
        last = first+max(1, nbCell)-1
        if (last .gt. size(rows%cell)) then
            AS_ALLOCATE(vi=cell, size=2*last)
            cell(1:first-1) = rows%cell(1:first-1)
            AS_DEALLOCATE(vi=rows%cell)
            rows%cell => cell
        end if
        rows%cell(first:last) = 0
        rows%cell(first:first+nbCell-1) = listCell(1:nbCell)
        rows%nbRow = iRow
        rows%iocc(iRow) = iocc
        rows%entity(iRow) = entity
        rows%name(iRow) = name
        rows%first(iRow) = first
        rows%nbCell(iRow) = last-first+1
        call uttrii(rows%cell(first:last), rows%nbCell(iRow))
!
    end subroutine addRow
! --------------------------------------------------------------------------------------------------
!
! deleteRows
!
! Delete the rows of the table
!
! IO  rows             : rows of the table
!
! --------------------------------------------------------------------------------------------------
    subroutine deleteRows(rows)
! ----- Parameters
        type(PostElemRows), intent(inout) :: rows
!
        AS_DEALLOCATE(vk8=rows%entity)
        AS_DEALLOCATE(vk24=rows%name)
        AS_DEALLOCATE(vi=rows%iocc)
        AS_DEALLOCATE(vi=rows%nbCell)
        AS_DEALLOCATE(vi=rows%first)
        AS_DEALLOCATE(vi=rows%cell)
        rows%nbRow = 0
!
    end subroutine deleteRows
! --------------------------------------------------------------------------------------------------
!
! getCellValues
!
! Get the values of an elementary field (one point by cell) for each cell
!
! The value is 0 if the cell is not in the field or, on a parallel mesh, not owned by the subdomain
! The values are to be deallocated by the caller
!
! In  field            : elementary field
! In  nbCmp            : number of components (the first ones of the field)
! Ptr cellVale         : pointer to values by cell, nbCmp values for each cell from 0
! Out total            : sum of the first component on the whole field (local to the subdomain)
! In  cellExtra        : index of the cell to exclude (see exlim4)
!
! --------------------------------------------------------------------------------------------------
    subroutine getCellValues(field, nbCmp, cellVale, total, cellExtra)
! ----- Parameters
        character(len=19), intent(in) :: field
        integer(kind=8), intent(in) :: nbCmp
        real(kind=8), pointer :: cellVale(:)
        real(kind=8), optional, intent(out) :: total
        integer(kind=8), optional, intent(in) :: cellExtra
! ----- Local
        integer(kind=8) :: iGrel, iElem, i, ibid, nbCellGrel, nbCellMesh
        integer(kind=8) :: mode, length, lengthRef, shiftLiel, shift, cellNume, rank
        aster_logical :: lParallelMesh
        mpi_int :: mrank
        character(len=8) :: mesh
        character(len=19) :: ligrel
        real(kind=8) :: sumField
        character(len=24), pointer :: celk(:) => null()
        integer(kind=8), pointer :: celd(:) => null(), liel(:) => null(), maex(:) => null()
        real(kind=8), pointer :: celv(:) => null()
!
        call celver(field, 'NBVARI_CST', 'STOP', ibid)
        call celver(field, 'NBSPT_1', 'STOP', ibid)
! ----- Complete the field if the elements are distributed on an ordinary mesh
        call sdmpic('CHAM_ELEM', field)
        call jeveuo(field//'.CELK', 'L', vk24=celk)
        call jeveuo(field//'.CELD', 'L', vi=celd)
        call jeveuo(field//'.CELV', 'L', vr=celv)
        ligrel = celk(1) (1:19)
        call jeveuo(ligrel//'.LIEL', 'L', vi=liel)
        call dismoi('NOM_MAILLA', ligrel, 'LIGREL', repk=mesh)
        call dismoi('NB_MA_MAILLA', mesh, 'MAILLAGE', repi=nbCellMesh)
        lParallelMesh = isParallelMesh(mesh)
        if (lParallelMesh) then
            call jeveuo(mesh//'.MAEX', 'L', vi=maex)
            call asmpi_info(rank=mrank)
            rank = to_aster_int(mrank)
        end if
!
        AS_ALLOCATE(vr=cellVale, size=nbCmp*(nbCellMesh+1))
        sumField = 0.d0
        lengthRef = 0
        shiftLiel = 0
        do iGrel = 1, nbgrel(ligrel)
            nbCellGrel = nbelem(ligrel, iGrel)
            mode = celd(celd(4+iGrel)+2)
            if (mode .ne. 0) then
                length = digdel(mode)*max(1, celd(4))
                if (nbCmp .gt. 1) then
                    if (lengthRef .eq. 0) lengthRef = length
                    if (length .ne. lengthRef) call utmess('F', 'CALCULEL3_54')
                    ASSERT(length .le. nbCmp)
                end if
                do iElem = 1, nbCellGrel
                    cellNume = liel(shiftLiel+iElem)
                    shift = celd(celd(4+iGrel)+8)+(iElem-1)*length-1
                    if (lParallelMesh .and. cellNume .gt. 0) then
                        if (maex(cellNume) .ne. rank) cycle
                    end if
                    if (present(cellExtra)) then
                        if (cellNume .eq. cellExtra) cycle
                    end if
                    sumField = sumField+celv(shift+1)
                    if (cellNume .le. 0) cycle
                    do i = 1, min(nbCmp, length)
                        cellVale(nbCmp*cellNume+i) = celv(shift+i)
                    end do
                end do
            end if
            shiftLiel = shiftLiel+nbCellGrel+1
        end do
        if (present(total)) total = sumField
!
    end subroutine getCellValues
! --------------------------------------------------------------------------------------------------
!
! sumCells
!
! Sum values by cell on the cells of each row (global sums on a parallel mesh)
!
! In  cellVale         : values by cell (see getCellValues)
! In  rows             : rows of the table
! In  nbCmp            : number of components
! Out vale             : sums for each row
!
! --------------------------------------------------------------------------------------------------
    subroutine sumCells(cellVale, rows, nbCmp, vale)
! ----- Parameters
        type(PostElemRows), intent(in) :: rows
        integer(kind=8), intent(in) :: nbCmp
        real(kind=8), intent(in) :: cellVale(nbCmp, 0:*)
        real(kind=8), intent(out) :: vale(nbCmp, rows%nbRow)
! ----- Local
        integer(kind=8) :: iRow, iCell
!
        vale = 0.d0
        do iRow = 1, rows%nbRow
            do iCell = rows%first(iRow), rows%first(iRow)+rows%nbCell(iRow)-1
                vale(:, iRow) = vale(:, iRow)+cellVale(:, rows%cell(iCell))
            end do
        end do
        if (rows%lParallelMesh .and. rows%nbRow .gt. 0) then
            call asmpi_comm_vect('MPI_SUM', 'R', nbval=nbCmp*rows%nbRow, vr=vale)
        end if
!
    end subroutine sumCells
! --------------------------------------------------------------------------------------------------
!
! sumRows
!
! Sum an elementary field on the cells of each row (global sums on a parallel mesh)
!
! In  field            : elementary field
! In  rows             : rows of the table
! In  nbCmp            : number of components to sum (the first ones of the field)
! Out vale             : sums for each row
! Out total            : sum of the first component on the whole field
! In  cellExtra        : cell to exclude from the total (see exlim4)
!
! --------------------------------------------------------------------------------------------------
    subroutine sumRows(field, rows, nbCmp, vale, total, cellExtra)
! ----- Parameters
        character(len=19), intent(in) :: field
        type(PostElemRows), intent(in) :: rows
        integer(kind=8), intent(in) :: nbCmp
        real(kind=8), intent(out) :: vale(nbCmp, rows%nbRow)
        real(kind=8), optional, intent(out) :: total
        integer(kind=8), optional, intent(in) :: cellExtra
! ----- Local
        real(kind=8) :: sumField
        real(kind=8), pointer :: cellVale(:) => null()
!
        call getCellValues(field, nbCmp, cellVale, sumField, cellExtra)
        call sumCells(cellVale, rows, nbCmp, vale)
        AS_DEALLOCATE(vr=cellVale)
        if (present(total)) then
            if (rows%lParallelMesh) call asmpi_comm_vect('MPI_SUM', 'R', scr=sumField)
            total = sumField
        end if
!
    end subroutine sumRows
! --------------------------------------------------------------------------------------------------
!
! reduceExtrema
!
! Get the global extrema from those of each subdomain, with their location
!
! If several subdomains have the same value, the location is given by the first one
!
! In  operation        : MPI_MAX or MPI_MIN
! In  nbVale           : number of values
! IO  vale             : extrema
! IO  nume             : number of the node or of the cell (0 if there is no value)
! IO  point            : number of the point of the cell
!
! --------------------------------------------------------------------------------------------------
    subroutine reduceExtrema(operation, nbVale, vale, nume, point)
! ----- Parameters
        character(len=7), intent(in) :: operation
        integer(kind=8), intent(in) :: nbVale
        real(kind=8), intent(inout) :: vale(nbVale)
        integer(kind=8), intent(inout) :: nume(nbVale)
        integer(kind=8), optional, intent(inout) :: point(nbVale)
! ----- Local
        integer(kind=8) :: i, rank
        mpi_int :: mrank, msize
        real(kind=8), pointer :: valeLoc(:) => null()
        integer(kind=8), pointer :: owner(:) => null()
!
        call asmpi_info(rank=mrank, size=msize)
        rank = to_aster_int(mrank)
        AS_ALLOCATE(vr=valeLoc, size=nbVale)
        AS_ALLOCATE(vi=owner, size=nbVale)
        valeLoc(1:nbVale) = vale(1:nbVale)
        call asmpi_comm_vect(operation, 'R', nbval=nbVale, vr=vale)
        do i = 1, nbVale
            owner(i) = to_aster_int(msize)
            if (valeLoc(i) .lt. vale(i) .or. valeLoc(i) .gt. vale(i)) cycle
            owner(i) = rank
        end do
        call asmpi_comm_vect('MPI_MIN', 'I', nbval=nbVale, vi=owner)
        do i = 1, nbVale
            if (owner(i) .ne. rank) then
                nume(i) = 0
                if (present(point)) point(i) = 0
            end if
        end do
        call asmpi_comm_vect('MPI_SUM', 'I', nbval=nbVale, vi=nume)
        if (present(point)) call asmpi_comm_vect('MPI_SUM', 'I', nbval=nbVale, vi=point)
        AS_DEALLOCATE(vr=valeLoc)
        AS_DEALLOCATE(vi=owner)
!
    end subroutine reduceExtrema
! --------------------------------------------------------------------------------------------------
!
! addEnergy
!
! Add in the table the energy of each row and its percentage of the energy of the model
!
! In  tablOut          : output table
! In  paraName         : name of parameters of the table
! In  lResult          : flag for storing index and time in the table
! In  numeStore        : index of current storing index
! In  inst             : current time
! In  field            : elementary field of energy
! In  rows             : rows of the table
! In  cellExtra        : cell to exclude from the energy of the model (see exlim4)
!
! --------------------------------------------------------------------------------------------------
    subroutine addEnergy(tablOut, paraName, lResult, numeStore, inst, field, rows, cellExtra)
! ----- Parameters
        character(len=*), intent(in) :: tablOut
        character(len=16), intent(in) :: paraName(6)
        aster_logical, intent(in) :: lResult
        integer(kind=8), intent(in) :: numeStore, cellExtra
        real(kind=8), intent(in) :: inst
        character(len=19), intent(in) :: field
        type(PostElemRows), intent(in) :: rows
! ----- Local
        complex(kind=8), parameter :: c16b = (0.d0, 0.d0)
        integer(kind=8) :: iRow
        real(kind=8) :: total, valr(3)
        character(len=24) :: valk(2)
        real(kind=8), pointer :: energy(:) => null()
!
        AS_ALLOCATE(vr=energy, size=max(1, rows%nbRow))
        call sumRows(field, rows, 1, energy, total, cellExtra)
        valr(1) = inst
        do iRow = 1, rows%nbRow
            valr(2) = energy(iRow)
            if (rows%entity(iRow) .eq. 'TOUT') then
                valr(3) = 100.d0
            else if (energy(iRow) .lt. r8prem() .and. total .lt. r8prem()) then
                valr(3) = 0.d0
            else
                valr(3) = 100.d0*energy(iRow)/total
            end if
            valk(1) = rows%name(iRow)
            valk(2) = rows%entity(iRow)
            if (lResult) then
                call tbajli(tablOut, 6, paraName, [numeStore], valr, [c16b], valk, 0)
            else
                call tbajli(tablOut, 4, paraName(3), [numeStore], valr(2), [c16b], valk, 0)
            end if
        end do
        AS_DEALLOCATE(vr=energy)
!
    end subroutine addEnergy
! --------------------------------------------------------------------------------------------------
!
! getStores
!
! Get the storing indexes selected by the user and their time (or frequency)
!
! Each time given by the user must match one and only one stored time, which is the returned time
!
! In  result           : results datastructure (' ' for a single field)
! In  factorKeyword    : keyword with the selection (' ' if not in a factor keyword)
! In  iocc             : occurrence of the factor keyword
! In  inst             : time of the single field
! Out nbStore          : number of storing indexes (0 for an empty results datastructure)
! Ptr listStore        : pointer to list of storing indexes
! Ptr listTime         : pointer to list of times, or frequencies if there is no time
! Out lHasTime         : flag if the results datastructure has times
! In  lUserOrder       : flag to keep the order given by the user, else ascending order
!
! --------------------------------------------------------------------------------------------------
    subroutine getStores(result, factorKeyword, iocc, inst, nbStore, listStore, listTime, &
                         lHasTime, lUserOrder)
! ----- Parameters
        character(len=8), intent(in) :: result
        character(len=*), intent(in) :: factorKeyword
        integer(kind=8), intent(in) :: iocc
        real(kind=8), intent(in) :: inst
        integer(kind=8), intent(out) :: nbStore
        integer(kind=8), pointer :: listStore(:)
        real(kind=8), pointer :: listTime(:)
        aster_logical, optional, intent(out) :: lHasTime
        aster_logical, optional, intent(in) :: lUserOrder
! ----- Local
        character(len=19), parameter :: listStoreJv = '&&POSTELEM.STORE'
        character(len=19), parameter :: listTimeJv = '&&POSTELEM.TIME'
        integer(kind=8) :: iret, iStore, jvPara, nbOrder, nbAsk, nume, ni, nli, no, nlo
        real(kind=8) :: prec
        character(len=8) :: crit
        character(len=4) :: para
        character(len=19) :: result19, listInst, listNume
        aster_logical :: lTime, lSort
        aster_logical, allocatable :: mask(:)
        integer(kind=8), allocatable :: candidates(:)
        integer(kind=8), pointer :: order(:) => null(), numeAsk(:) => null()
        real(kind=8), pointer :: timeAsk(:) => null(), timeStored(:) => null()
!
        call jedetr(listStoreJv)
        call jedetr(listTimeJv)
        nbStore = 0
        lTime = ASTER_FALSE
        if (result .eq. ' ') then
            nbStore = 1
            call wkvect(listStoreJv, 'V V I', nbStore, vi=listStore)
            call wkvect(listTimeJv, 'V V R', nbStore, vr=listTime)
            listStore(1) = 1
            listTime(1) = inst
            goto 999
        end if
!
        result19 = result
        call jelira(result19//'.ORDR', 'LONUTI', nbOrder)
        if (nbOrder .eq. 0) goto 999
        call jeveuo(result19//'.ORDR', 'L', vi=order)
        call jenonu(jexnom(result19//'.NOVA', 'INST'), iret)
        lTime = iret .ne. 0
!
        call getvr8(factorKeyword, 'PRECISION', iocc=iocc, scal=prec, nbret=iret)
        call getvtx(factorKeyword, 'CRITERE', iocc=iocc, scal=crit, nbret=iret)
        call getvr8(factorKeyword, 'INST', iocc=iocc, nbval=0, nbret=ni)
        call getvid(factorKeyword, 'LIST_INST', iocc=iocc, scal=listInst, nbret=nli)
        call getvis(factorKeyword, 'NUME_ORDRE', iocc=iocc, nbval=0, nbret=no)
        call getvid(factorKeyword, 'LIST_ORDRE', iocc=iocc, scal=listNume, nbret=nlo)
!
        if (ni .ne. 0 .or. nli .ne. 0) then
            if (.not. lTime) call utmess('F', 'UTILITAI4_47', sk='INST')
            if (ni .ne. 0) then
                nbAsk = -ni
                AS_ALLOCATE(vr=timeAsk, size=nbAsk)
                call getvr8(factorKeyword, 'INST', iocc=iocc, nbval=nbAsk, vect=timeAsk)
            else
                call jelira(listInst//'.VALE', 'LONMAX', nbAsk)
                call jeveuo(listInst//'.VALE', 'L', vr=timeAsk)
            end if
            AS_ALLOCATE(vr=timeStored, size=nbOrder)
            do iStore = 1, nbOrder
                call rsadpa(result, 'L', 1, 'INST', order(iStore), 0, sjv=jvPara)
                timeStored(iStore) = zr(jvPara)
            end do
            call wkvect(listStoreJv, 'V V I', nbAsk, vi=listStore)
            mask = spread(ASTER_TRUE, 1, nbOrder)
            do iStore = 1, nbAsk
                candidates = searchCandidates(timeAsk(iStore), timeStored, prec, crit, mask)
                if (size(candidates) .eq. 0) then
                    call utmess('F', 'UTILITAI8_56', sk='INST', sr=timeAsk(iStore))
                else if (size(candidates) .gt. 1) then
                    call utmess('F', 'UTILITAI8_57', sk=result, si=size(candidates, kind=8), &
                                sr=timeAsk(iStore))
                end if
                nume = order(candidates(1))
                if (any(listStore(1:nbStore) .eq. nume)) cycle
                nbStore = nbStore+1
                listStore(nbStore) = nume
            end do
            if (ni .ne. 0) then
                AS_DEALLOCATE(vr=timeAsk)
            end if
            AS_DEALLOCATE(vr=timeStored)
        else if (no .ne. 0 .or. nlo .ne. 0) then
            if (no .ne. 0) then
                nbAsk = -no
                AS_ALLOCATE(vi=numeAsk, size=nbAsk)
                call getvis(factorKeyword, 'NUME_ORDRE', iocc=iocc, nbval=nbAsk, vect=numeAsk)
            else
                call jelira(listNume//'.VALE', 'LONMAX', nbAsk)
                call jeveuo(listNume//'.VALE', 'L', vi=numeAsk)
            end if
            call wkvect(listStoreJv, 'V V I', nbAsk, vi=listStore)
            do iStore = 1, nbAsk
                nume = numeAsk(iStore)
                if (all(order(1:nbOrder) .ne. nume)) then
                    call utmess('F', 'UTILITAI6_77', sk=result, si=nume)
                end if
                if (any(listStore(1:nbStore) .eq. nume)) cycle
                nbStore = nbStore+1
                listStore(nbStore) = nume
            end do
            if (no .ne. 0) then
                AS_DEALLOCATE(vi=numeAsk)
            end if
        else
! --------- Other access (frequency, mode, ...) or all the storing indexes
            call rsutnu(result, factorKeyword, iocc, listStoreJv, nbStore, prec, crit, iret)
            if (iret .ne. 0) call utmess('F', 'UTILITAI8_47', sk=result)
            if (nbStore .eq. 0) goto 999
            call jeveuo(listStoreJv, 'L', vi=listStore)
        end if
!
! ----- Ascending order, needed by the values cumulated in time, except if the user order is kept
        lSort = ASTER_TRUE
        if (present(lUserOrder)) lSort = .not. lUserOrder
        if (lSort) call ordis(listStore, nbStore)
!
        call wkvect(listTimeJv, 'V V R', nbStore, vr=listTime)
        para = merge('INST', 'FREQ', lTime)
        call jenonu(jexnom(result19//'.NOVA', para), iret)
        if (iret .ne. 0) then
            do iStore = 1, nbStore
                call rsadpa(result, 'L', 1, para, listStore(iStore), 0, sjv=jvPara)
                listTime(iStore) = zr(jvPara)
            end do
        end if
999     continue
        if (present(lHasTime)) lHasTime = lTime
!
    end subroutine getStores
!
end module postElem_module
