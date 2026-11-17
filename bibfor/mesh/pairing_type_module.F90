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
! Data structure of pairing (types, constants, storage of pairs)
!
! ==================================================================================================
!
module PairingType_module
! ==================================================================================================
    use mesh_type
    use mesh_cell_module
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: MESH_PAIRING, nodeNextQUAD, nodeNextSEG, nodeNextTRIA, nodePrevQUAD, nodePrevTRIA
    public :: PAIR_CAND_ALL, PAIR_INTE_LEGACY, PAIR_INTE_RESULT, PAIR_INTE_SH, PAIR_MESH_ACCESS
    public :: PAIR_CAND_KDTREE, PAIR_START_KDTREE, PAIR_START_LINEAR
    public :: PAIR_PROJ_LEGACY, PAIR_PROJ_PLANE
    public :: pairAdd, pairAllocate, pairDeallocate, pairResize
    private
#include "asterf_types.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/assert.h"
#include "asterfort/mesh_pairing_type.h"
#include "jeveux.h"
#include "MeshTypes_type.h"
! ==================================================================================================
! ==================================================================================================
! Global variables
! ==================================================================================================
! - Index of next nodes for segment, triangle and quadrangle
    integer(kind=8), parameter :: nodeNextSEG(2) = (/2, 1/)
    integer(kind=8), parameter :: nodeNextTRIA(3) = (/2, 3, 1/)
    integer(kind=8), parameter :: nodeNextQUAD(4) = (/2, 3, 4, 1/)
! - Index of previous nodes for triangle and quadrangle
    integer(kind=8), parameter :: nodePrevTRIA(3) = (/3, 1, 2/)
    integer(kind=8), parameter :: nodePrevQUAD(4) = (/4, 1, 2, 3/)
! ==================================================================================================
! Type for pairing
! ==================================================================================================
    type MESH_PAIRING
! ----- Dimension of space (2 or 3)
        integer(kind=8) :: spaceDime = 0
! ----- Flag for debug (text)
        aster_logical :: debug = ASTER_FALSE
! ----- Main tolerance for pairing
        real(kind=8) :: pairTole = 0.d0
! ----- Tolerance to remove some intersection cells
        real(kind=8) :: areaTole = 0.d0
! ----- Tolerance for extension of cell
        real(kind=8) :: distRatio = 0.d0
! ----- Number of pairs
        integer(kind=8) :: nbPair = 0
        integer(kind=8) :: nbPairMax = 0
! ----- Pointer to pairs
        integer(kind=8), pointer :: pair(:) => null()
! ----- Pointer to list of intersection points
        integer(kind=8), pointer :: nbPoinInte(:) => null()
        real(kind=8), pointer :: poinInte(:) => null()
    end type MESH_PAIRING
! ==================================================================================================
! Pairing is split in three steps
!   Step 1 - Traversal    : which (slave, master) couples are tested
!                           (robustPair, fastPair, later boundingBoxPair, kdTreePair...)
!   Step 2 - Projection   : slave cell is projected on master cell (cellProjOnCell)
!   Step 3 - Intersection : projected cell is intersected with master cell (pairIntersect)
! Steps 2 and 3 are only reached through pairEvaluate: a traversal never calls them directly
! ==================================================================================================
! - Methods for step 3 (intersection)
!       PAIR_INTE_LEGACY : nodes inside + edges intersection (inteNeigh computed on the fly)
!       PAIR_INTE_SH     : Sutherland-Hodgman clipping (inteNeigh deduced from polygon)
    integer(kind=8), parameter :: PAIR_INTE_LEGACY = 1
    integer(kind=8), parameter :: PAIR_INTE_SH = 2
! - Methods for the supplier of master candidates (traversal pairTravCand)
!       PAIR_CAND_ALL    : all master cells are candidates
!       PAIR_CAND_KDTREE : master cells not too far away (criterion distRatio of cellProjOnCell),
!                          found with a kd-tree on barycenters. Needs distRatio > 0
    integer(kind=8), parameter :: PAIR_CAND_ALL = 1
    integer(kind=8), parameter :: PAIR_CAND_KDTREE = 2
! - Methods to find start cells of traversal by neighbours (closest master node of slave cell)
!       PAIR_START_LINEAR : linear search in all master nodes, O(n) for each search
!       PAIR_START_KDTREE : kd-tree on master nodes, O(log n) for each search
    integer(kind=8), parameter :: PAIR_START_LINEAR = 1
    integer(kind=8), parameter :: PAIR_START_KDTREE = 2
! - Methods for step 2 (projection)
!       PAIR_PROJ_LEGACY : nodes projected on master surface (Newton), intersection in parametric
!                          space of master (cellProjOnCell). Only exact for an affine master
!       PAIR_PROJ_PLANE  : auxiliary plane normal to the direction of projection: slave and master
!                          are projected on it, intersection in this plane (cellProjOnPlane).
!                          Exact for any shape of master (trapezoid, warped). Needs PAIR_INTE_SH
    integer(kind=8), parameter :: PAIR_PROJ_LEGACY = 1
    integer(kind=8), parameter :: PAIR_PROJ_PLANE = 2
! ==================================================================================================
! Type for access to mesh data (read once, used by all steps)
! ==================================================================================================
    type PAIR_MESH_ACCESS
! ----- Updated coordinates, types and connectivity of cells
        real(kind=8), pointer :: nodeCoor(:) => null()
        integer(kind=8), pointer :: meshTypeGeom(:) => null()
        integer(kind=8), pointer :: meshConx(:) => null(), meshConxCumu(:) => null()
! ----- Only for neighbour traversal (fastPair): inverse connectivity and neighbours
        integer(kind=8), pointer :: mastConxInv(:) => null(), mastConxInvCumu(:) => null()
        integer(kind=8), pointer :: mastNeigh(:) => null(), slavNeigh(:) => null()
    end type PAIR_MESH_ACCESS
! ==================================================================================================
! Type for result of steps 2 and 3 on a couple of cells
! ==================================================================================================
    type PAIR_INTE_RESULT
! ----- Return code (ERR_PAIR_NONE if OK)
        integer(kind=8) :: iret = 0
! ----- Intersection points (in parametric space of origin cell) and area of intersection
        integer(kind=8) :: nbPoinInte = 0
        real(kind=8) :: poinInte(2, MAX_NB_INTE) = 0.d0
        real(kind=8) :: inteArea = 0.d0
! ----- Neighbours of origin cell concerned by intersection (edge i: node i to next node)
        integer(kind=8) :: inteNeigh(MAX_NB_NEIGH) = 0
    end type PAIR_INTE_RESULT
! ==================================================================================================
contains
! --------------------------------------------------------------------------------------------------
!
! pairAllocate
!
! Allocate objects for pairing
!
! --------------------------------------------------------------------------------------------------
    subroutine pairAllocate(pairDime, meshPairing)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: pairDime
        type(MESH_PAIRING), intent(inout) :: meshPairing
!   ------------------------------------------------------------------------------------------------
!
        meshPairing%nbPairMax = pairDime
        AS_ALLOCATE(vi=meshPairing%pair, size=2*pairDime)
        AS_ALLOCATE(vi=meshPairing%nbPoinInte, size=pairDime)
        AS_ALLOCATE(vr=meshPairing%poinInte, size=2*pairDime*MAX_NB_INTE)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairDeallocate
!
! Deallocate objects for pairing
!
! --------------------------------------------------------------------------------------------------
    subroutine pairDeallocate(meshPairing)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(inout) :: meshPairing
!   ------------------------------------------------------------------------------------------------
!
        meshPairing%nbPairMax = 0
        meshPairing%nbPair = 0
        AS_DEALLOCATE(vi=meshPairing%pair)
        AS_DEALLOCATE(vi=meshPairing%nbPoinInte)
        AS_DEALLOCATE(vr=meshPairing%poinInte)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairResize
!
! Resize objects for pairing
!
! --------------------------------------------------------------------------------------------------
    subroutine pairResize(meshPairing, new_size)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(inout) :: meshPairing
        integer(kind=8), intent(in) :: new_size
!   ------------------------------------------------------------------------------------------------
!
        integer(kind=8) :: nbPairOld
        integer(kind=8), pointer :: pair(:) => null()
        integer(kind=8), pointer :: nbPoinInte(:) => null()
        real(kind=8), pointer :: poinInte(:) => null()
!
        if (new_size > meshPairing%nbPairMax) then
            nbPairOld = meshPairing%nbPair
!
            AS_ALLOCATE(vi=pair, size=2*nbPairOld)
            AS_ALLOCATE(vi=nbPoinInte, size=nbPairOld)
            AS_ALLOCATE(vr=poinInte, size=2*nbPairOld*MAX_NB_INTE)
!
            pair(1:2*nbPairOld) = meshPairing%pair(1:2*nbPairOld)
            nbPoinInte(1:nbPairOld) = meshPairing%nbPoinInte(1:nbPairOld)
            poinInte(1:2*nbPairOld*MAX_NB_INTE) = meshPairing%poinInte(1:2*nbPairOld*MAX_NB_INTE)
!
            call pairDeallocate(meshPairing)
            call pairAllocate(new_size, meshPairing)
!
            meshPairing%nbPair = nbPairOld
            meshPairing%pair(1:2*nbPairOld) = pair(1:2*nbPairOld)
            meshPairing%nbPoinInte(1:nbPairOld) = nbPoinInte(1:nbPairOld)
            meshPairing%poinInte(1:2*nbPairOld*MAX_NB_INTE) = poinInte(1:2*nbPairOld*MAX_NB_INTE)
!
            AS_DEALLOCATE(vi=pair)
            AS_DEALLOCATE(vi=nbPoinInte)
            AS_DEALLOCATE(vr=poinInte)
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairAdd
!
! Add a pair
!
! --------------------------------------------------------------------------------------------------
    subroutine pairAdd(cellSlavNume, cellMastNume, &
                       nbPoinInte, poinInte, &
                       meshPairing)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: cellSlavNume, cellMastNume
        integer(kind=8), intent(in) :: nbPoinInte
        real(kind=8), intent(in) :: poinInte(2, MAX_NB_INTE)
        type(MESH_PAIRING), intent(inout) :: meshPairing
! ----- Locals
        integer(kind=8) :: iPoinInte, iPair
!   ------------------------------------------------------------------------------------------------
!
        iPair = meshPairing%nbPair+1
        if (meshPairing%nbPairMax < iPair) then
            call pairResize(meshPairing, 2*meshPairing%nbPairMax)
        end if
        ASSERT(nbPoinInte .le. MAX_NB_INTE)
        meshPairing%nbPair = meshPairing%nbPair+1
        meshPairing%pair(2*(meshPairing%nbPair-1)+1) = cellSlavNume
        meshPairing%pair(2*(meshPairing%nbPair-1)+2) = cellMastNume
        meshPairing%nbPoinInte(meshPairing%nbPair) = nbPoinInte
        do iPoinInte = 1, MAX_NB_INTE
            meshPairing%poinInte(2*MAX_NB_INTE*(iPair-1)+iPoinInte) = &
                poinInte(1, iPoinInte)
            meshPairing%poinInte(2*MAX_NB_INTE*(iPair-1)+MAX_NB_INTE+iPoinInte) = &
                poinInte(2, iPoinInte)
        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
!
! --------------------------------------------------------------------------------------------------
end module
