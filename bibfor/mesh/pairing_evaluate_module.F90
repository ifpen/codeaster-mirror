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
! ==================================================================================================
!
! Steps 2 + 3 - Evaluation of a couple of cells (projection + intersection)
!
! ==================================================================================================
!
module PairingEvaluate_module
! ==================================================================================================
    use mesh_type
    use mesh_cell_module
    use PairingType_module, only: MESH_PAIRING, PAIR_INTE_LEGACY, PAIR_INTE_RESULT
    use PairingType_module, only: PAIR_INTE_SH, PAIR_PROJ_PLANE
    use PairingProjection_module, only: PAIR_PROJ_DATA, cellProjOnCell, cellProjOnPlane
    use PairingIntersection_module, only: pairIntersect
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: cellInteProj, getCritParamArea, pairEvaluate
    private
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/mesh_pairing_type.h"
#include "asterfort/utmess.h"
#include "MeshTypes_type.h"
! ==================================================================================================
contains
! --------------------------------------------------------------------------------------------------
!
! pairEvaluate
!
! Only entry point of traversals for steps 2 + 3: test a couple (slave, master)
!
! In  meshPairing      : main datastructure for pairing
! In  inteMeth         : method for intersection (PAIR_INTE_*)
! In  projMeth         : method for projection (PAIR_PROJ_*)
! In  projData         : data of slave cell for projection (computed once for all master cells)
! In  cellSlav         : general geometric properties of slave cell
! In  cellSlavLine     : general geometric properties of linearized slave cell
! In  cellMastLine     : general geometric properties of linearized master cell
! In  critCellArea     : reference area of slave cell (see getCritParamArea)
! Out inteRes          : result of projection and intersection
! Out isPaired         : flag if couple has to be stored as a pair
!
! --------------------------------------------------------------------------------------------------
    subroutine pairEvaluate(meshPairing, inteMeth, projMeth, projData, &
                            cellSlav, cellSlavLine, cellMastLine, critCellArea, &
                            inteRes, isPaired)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        integer(kind=8), intent(in) :: inteMeth, projMeth
        type(PAIR_PROJ_DATA), intent(in) :: projData
        type(CELL_GEOM), intent(in) :: cellSlav, cellSlavLine, cellMastLine
        real(kind=8), intent(in) :: critCellArea
        type(PAIR_INTE_RESULT), intent(out) :: inteRes
        aster_logical, intent(out) :: isPaired
! ----- Local
        aster_logical :: isFatal
!   ------------------------------------------------------------------------------------------------
!
        if (meshPairing%debug) then
            WRITE (6, *) "Compute intersection and projection in master space"
        end if

! ----- Project slave cell on master cell and compute intersection
        call cellInteProj(meshPairing, inteMeth, projMeth, projData, &
                          cellSlav, cellSlavLine, cellMastLine, &
                          inteRes)

! ----- Only a failure of projection is not fatal (but a warning)
        isFatal = isFatalError(inteRes%iret)
        if (.not. isFatal .and. inteRes%iret .ne. ERR_PAIR_NONE) then
            call utmess('A', 'MESH4_3')
            inteRes%inteArea = 0.d0
            inteRes%nbPoinInte = 0
        end if
        ASSERT(inteRes%nbPoinInte .le. MAX_NB_INTE)
        if (meshPairing%debug) then
            WRITE (6, *) "Intersection area: ", inteRes%inteArea
        end if

! ----- Intersection has to be significant
        isPaired = ASTER_FALSE
        if (inteRes%inteArea > meshPairing%areaTole*critCellArea .and. &
            inteRes%iret == ERR_PAIR_NONE) then
            isPaired = ASTER_TRUE
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! cellInteProj - prjint_ray
!
! Compute projection and intersection from cell to target cell
!     Step 2: projection (cellProjOnCell, or cellProjOnPlane)
!     Step 3: intersection (pairIntersect)
!
! In  meshPairing      : main datastructure for pairing
! In  inteMeth         : method for intersection (PAIR_INTE_*)
! In  projMeth         : method for projection (PAIR_PROJ_*)
! In  projData         : data of origin cell for projection (if not set, computed when needed)
! In  cellOrig         : general geometric properties of origin cell
! In  cellOrigLine     : general geometric properties of linearized origin cell
! In  cellTargLine     : general geometric properties of linearized target cell
! Out inteRes          : result of projection and intersection
!
! --------------------------------------------------------------------------------------------------
    subroutine cellInteProj(meshPairing, inteMeth, projMeth, projData, &
                            cellOrig, cellOrigLine, cellTargLine, &
                            inteRes)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        integer(kind=8), intent(in) :: inteMeth, projMeth
        type(PAIR_PROJ_DATA), intent(in) :: projData
        type(CELL_GEOM), intent(in) :: cellOrig, cellOrigLine, cellTargLine
        type(PAIR_INTE_RESULT), intent(out) :: inteRes
! ----- Local
        type(CELL_GEOM) :: cellProj
        integer(kind=8) :: nbNodeProj, iret
        real(kind=8) :: poinClip(2, 4)
        aster_logical :: isPlane
!   ------------------------------------------------------------------------------------------------
!
! ----- Other components of inteRes are initialized by default (intent(out))
        inteRes%iret = ERR_PAIR_NONE

! ----- Projection on auxiliary plane: only in 3D and with Sutherland-Hodgman (it gives the
!       polygon of intersection in the plane, legacy method works in parametric space of target)
        isPlane = (meshPairing%spaceDime .eq. 3 .and. projMeth .eq. PAIR_PROJ_PLANE)
        ASSERT(.not. (isPlane .and. inteMeth .eq. PAIR_INTE_LEGACY))
        poinClip = 0.d0

! ----- Step 2: compute projection of cell on target cell
        if (isPlane) then
            call cellProjOnPlane(meshPairing, projData, &
                                 cellOrig, cellOrigLine, cellTargLine, &
                                 cellProj, nbNodeProj, poinClip, iret)
        else
            call cellProjOnCell(meshPairing, &
                                cellOrig, cellOrigLine, cellTargLine, &
                                cellProj, nbNodeProj, iret)
! --------- Clip polygon for Sutherland-Hodgman: target cell in its parametric space
            if (iret .eq. ERR_PAIR_NONE .and. inteMeth .eq. PAIR_INTE_SH .and. &
                meshPairing%spaceDime .eq. 3) then
                ASSERT(cellTargLine%nbNode .le. 4)
                poinClip(1:2, 1:cellTargLine%nbNode) = &
                    cellTargLine%coorNodePara(1:2, 1:cellTargLine%nbNode)
            end if
        end if
        if (iret .ne. ERR_PAIR_NONE) then
            inteRes%iret = iret
            if (meshPairing%debug) then
                WRITE (6, *) "     Failure of intersection"
            end if
            goto 99
        end if
        if (meshPairing%debug) then
            WRITE (6, *) "     Intersection is OK"
        end if

! ----- Step 3: compute intersection (in parametric space of target cell, or in auxiliary plane)
        call pairIntersect(meshPairing, inteMeth, isPlane, &
                           cellProj, nbNodeProj, cellOrigLine, cellTargLine, poinClip, &
                           inteRes)

99      continue
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! isFatalError
!
! Is the error is fatal ?
!
! --------------------------------------------------------------------------------------------------
    function isFatalError(errorPair)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        aster_logical :: isFatalError
        integer(kind=8), intent(in) :: errorPair
!   ------------------------------------------------------------------------------------------------
!
        isFatalError = ASTER_TRUE
        if (errorPair .eq. ERR_CELL_ORTH) then
            isFatalError = ASTER_TRUE
        elseif (errorPair .eq. ERR_CELL_OOR) then
            isFatalError = ASTER_TRUE
        elseif (errorPair .eq. ERR_PAIR_PROJ) then
            isFatalError = ASTER_FALSE
        elseif (errorPair .eq. ERR_INTE_VOID) then
            isFatalError = ASTER_TRUE
        elseif (errorPair .eq. ERR_PAIR_SLAV) then
            isFatalError = ASTER_TRUE
        elseif (errorPair .eq. ERR_PAIR_MAST) then
            isFatalError = ASTER_TRUE
        end if
!
!   ------------------------------------------------------------------------------------------------
    end function
! --------------------------------------------------------------------------------------------------
!
! getCritParamArea
!
! Return the reference area of the (linearized) origin cell
!
! In  cellOrigLine     : geometric properties of linearized cell
! Out refCritArea      : reference area
!
! --------------------------------------------------------------------------------------------------
    subroutine getCritParamArea(cellOrigLine, refCritArea)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(CELL_GEOM), intent(in) :: cellOrigLine
        real(kind=8), intent(out) :: refCritArea
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(cellOrigLine%isLinear)
        if (cellOrigLine%cellCode .eq. "SE2") then
            refCritArea = 2.0d0
        elseif (cellOrigLine%cellCode .eq. "TR3") then
            refCritArea = 0.5d0
        elseif (cellOrigLine%cellCode .eq. "QU4") then
            refCritArea = 4.0d0
        else
            ASSERT(ASTER_FALSE)
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
!
! --------------------------------------------------------------------------------------------------
end module
