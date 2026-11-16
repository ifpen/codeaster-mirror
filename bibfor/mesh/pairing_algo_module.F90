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
! Step 1 - Traversal of cells (which couples are tested)
!
! ==================================================================================================
!
module PairingAlgo_module
! ==================================================================================================
    use mesh_type
    use mesh_cell_module
    use PairingType_module, only: MESH_PAIRING, PAIR_CAND_ALL, PAIR_INTE_LEGACY
    use PairingType_module, only: PAIR_INTE_RESULT, PAIR_INTE_SH, PAIR_MESH_ACCESS, pairAdd
    use PairingType_module, only: PAIR_CAND_KDTREE, PAIR_START_KDTREE, PAIR_START_LINEAR
    use PairingType_module, only: PAIR_PROJ_LEGACY, PAIR_PROJ_PLANE
    use PairingProjection_module, only: PAIR_PROJ_DATA, pairProjDataInit
    use PairingKdTree_module, only: PAIR_KDTREE, kdTreeBuildNodes, kdTreeFree, kdTreeNearest
    use PairingKdTree_module, only: kdTreeBuildWeighted, kdTreeQueryWeighted
    use PairingIntersection_module, only: intePoinCoor
    use PairingEvaluate_module, only: cellInteProj, getCritParamArea, pairEvaluate
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: fastPair, fastPairLegacy, kdPair, robustKdPair, robustPair
    private
#include "asterf_types.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/assert.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexatr.h"
#include "asterfort/mesh_pairing_type.h"
#include "asterfort/utmess.h"
#include "jeveux.h"
#include "MeshTypes_type.h"
! ==================================================================================================
contains
! --------------------------------------------------------------------------------------------------
!
! fastPair
!
! Fast pairing on zone: traversal by neighbours with the same projection and intersection as
! robustPair (Sutherland-Hodgman). Active neighbours are deduced from the intersection polygon
! (see inteNeighFromPoints). To be compared with fastPairLegacy.
!
! In  mesh             : mesh
! In  newgeo           : updated coordinates of nodes
! In  mastConxInvName  : name of object for inverse connectivity of master cells on current zone
! In  mastNeighName    : name of object for neighbours of master cells
! In  slavNeighName    : name of object for neighbours of slave cells
! In  nbCellSlav       : number of slave cells
! In  nbCellMast       : number of master cells
! In  nbNodeMast       : number of master nodes
! In  listCellSlav     : list of slave cells
! In  listCellMast     : list of master cells
! In  listNodeMast     : list of master nodes
! In  meshPairing      : main datastructure for pairing
! In  projMeth_         : method for projection (PAIR_PROJ_*), default PAIR_PROJ_PLANE
!
! --------------------------------------------------------------------------------------------------
    subroutine fastPair(mesh, newgeo, mastConxInvName, &
                        mastNeighName, slavNeighName, &
                        nbCellSlav, nbCellMast, nbNodeMast, &
                        listCellSlav, listCellMast, listNodeMast, &
                        meshPairing, projMeth_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: newgeo, mastConxInvName
        character(len=24), intent(in) :: mastNeighName, slavNeighName
        integer(kind=8), intent(in) :: nbCellSlav, nbCellMast
        integer(kind=8), intent(in) :: listCellMast(nbCellMast), listCellSlav(nbCellSlav)
        integer(kind=8), intent(in) :: nbNodeMast
        integer(kind=8), intent(in) :: listNodeMast(nbNodeMast)
        type(MESH_PAIRING), intent(inout) :: meshPairing
        integer(kind=8), optional, intent(in) :: projMeth_
! ----- Local
        integer(kind=8) :: projMeth
!   ------------------------------------------------------------------------------------------------
!
        projMeth = PAIR_PROJ_PLANE
        if (present(projMeth_)) then
            projMeth = projMeth_
        end if
        call pairFast(mesh, newgeo, mastConxInvName, &
                      mastNeighName, slavNeighName, &
                      nbCellSlav, nbCellMast, nbNodeMast, &
                      listCellSlav, listCellMast, listNodeMast, &
                      PAIR_INTE_SH, projMeth, PAIR_START_LINEAR, "Fast pairing", meshPairing)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! fastPairLegacy
!
! Fast pairing on zone: traversal by neighbours with the original intersection (projected nodes
! inside + intersection of edges). Reference to compare with fastPair.
!
! In  mesh             : mesh
! In  newgeo           : updated coordinates of nodes
! In  mastConxInvName  : name of object for inverse connectivity of master cells on current zone
! In  mastNeighName    : name of object for neighbours of master cells
! In  slavNeighName    : name of object for neighbours of slave cells
! In  nbCellSlav       : number of slave cells
! In  nbCellMast       : number of master cells
! In  nbNodeMast       : number of master nodes
! In  listCellSlav     : list of slave cells
! In  listCellMast     : list of master cells
! In  listNodeMast     : list of master nodes
! In  meshPairing      : main datastructure for pairing
!
! --------------------------------------------------------------------------------------------------
    subroutine fastPairLegacy(mesh, newgeo, mastConxInvName, &
                              mastNeighName, slavNeighName, &
                              nbCellSlav, nbCellMast, nbNodeMast, &
                              listCellSlav, listCellMast, listNodeMast, &
                              meshPairing)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: newgeo, mastConxInvName
        character(len=24), intent(in) :: mastNeighName, slavNeighName
        integer(kind=8), intent(in) :: nbCellSlav, nbCellMast
        integer(kind=8), intent(in) :: listCellMast(nbCellMast), listCellSlav(nbCellSlav)
        integer(kind=8), intent(in) :: nbNodeMast
        integer(kind=8), intent(in) :: listNodeMast(nbNodeMast)
        type(MESH_PAIRING), intent(inout) :: meshPairing
!   ------------------------------------------------------------------------------------------------
!
        call pairFast(mesh, newgeo, mastConxInvName, &
                      mastNeighName, slavNeighName, &
                      nbCellSlav, nbCellMast, nbNodeMast, &
                      listCellSlav, listCellMast, listNodeMast, &
                      PAIR_INTE_LEGACY, PAIR_PROJ_LEGACY, PAIR_START_LINEAR, &
                      "Fast pairing (legacy)", meshPairing)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! kdPair
!
! Fast pairing on zone: same as fastPair (traversal by neighbours, Sutherland-Hodgman) but the
! closest master node used to find start cells is searched with a kd-tree built once on master
! nodes. Same pairs as fastPair, to be compared with it for performance.
!
! In  mesh             : mesh
! In  newgeo           : updated coordinates of nodes
! In  mastConxInvName  : name of object for inverse connectivity of master cells on current zone
! In  mastNeighName    : name of object for neighbours of master cells
! In  slavNeighName    : name of object for neighbours of slave cells
! In  nbCellSlav       : number of slave cells
! In  nbCellMast       : number of master cells
! In  nbNodeMast       : number of master nodes
! In  listCellSlav     : list of slave cells
! In  listCellMast     : list of master cells
! In  listNodeMast     : list of master nodes
! In  meshPairing      : main datastructure for pairing
! In  projMeth_         : method for projection (PAIR_PROJ_*), default PAIR_PROJ_PLANE
!
! --------------------------------------------------------------------------------------------------
    subroutine kdPair(mesh, newgeo, mastConxInvName, &
                      mastNeighName, slavNeighName, &
                      nbCellSlav, nbCellMast, nbNodeMast, &
                      listCellSlav, listCellMast, listNodeMast, &
                      meshPairing, projMeth_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: newgeo, mastConxInvName
        character(len=24), intent(in) :: mastNeighName, slavNeighName
        integer(kind=8), intent(in) :: nbCellSlav, nbCellMast
        integer(kind=8), intent(in) :: listCellMast(nbCellMast), listCellSlav(nbCellSlav)
        integer(kind=8), intent(in) :: nbNodeMast
        integer(kind=8), intent(in) :: listNodeMast(nbNodeMast)
        type(MESH_PAIRING), intent(inout) :: meshPairing
        integer(kind=8), optional, intent(in) :: projMeth_
! ----- Local
        integer(kind=8) :: projMeth
!   ------------------------------------------------------------------------------------------------
!
        projMeth = PAIR_PROJ_PLANE
        if (present(projMeth_)) then
            projMeth = projMeth_
        end if
        call pairFast(mesh, newgeo, mastConxInvName, &
                      mastNeighName, slavNeighName, &
                      nbCellSlav, nbCellMast, nbNodeMast, &
                      listCellSlav, listCellMast, listNodeMast, &
                      PAIR_INTE_SH, projMeth, PAIR_START_KDTREE, &
                      "Fast pairing (kd-tree start)", meshPairing)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairFast
!
! Common part of fastPair, fastPairLegacy and kdPair: only the intersection method and the
! search of start cells differ
!
! In  mesh             : mesh
! In  newgeo           : updated coordinates of nodes
! In  mastConxInvName  : name of object for inverse connectivity of master cells on current zone
! In  mastNeighName    : name of object for neighbours of master cells
! In  slavNeighName    : name of object for neighbours of slave cells
! In  nbCellSlav       : number of slave cells
! In  nbCellMast       : number of master cells
! In  nbNodeMast       : number of master nodes
! In  listCellSlav     : list of slave cells
! In  listCellMast     : list of master cells
! In  listNodeMast     : list of master nodes
! In  inteMeth         : method for intersection (PAIR_INTE_*)
! In  projMeth         : method for projection (PAIR_PROJ_*)
! In  startAlgo        : algorithm to find start cells (PAIR_START_*)
! In  title            : title for debug print
! In  meshPairing      : main datastructure for pairing
!
! --------------------------------------------------------------------------------------------------
    subroutine pairFast(mesh, newgeo, mastConxInvName, &
                        mastNeighName, slavNeighName, &
                        nbCellSlav, nbCellMast, nbNodeMast, &
                        listCellSlav, listCellMast, listNodeMast, &
                        inteMeth, projMeth, startAlgo, title, meshPairing)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: newgeo, mastConxInvName
        character(len=24), intent(in) :: mastNeighName, slavNeighName
        integer(kind=8), intent(in) :: nbCellSlav, nbCellMast
        integer(kind=8), intent(in) :: listCellMast(nbCellMast), listCellSlav(nbCellSlav)
        integer(kind=8), intent(in) :: nbNodeMast
        integer(kind=8), intent(in) :: listNodeMast(nbNodeMast)
        integer(kind=8), intent(in) :: inteMeth, projMeth, startAlgo
        character(len=*), intent(in) :: title
        type(MESH_PAIRING), intent(inout) :: meshPairing
! ----- Local
        type(PAIR_MESH_ACCESS) :: meshAccess
!   ------------------------------------------------------------------------------------------------
!
        if (meshPairing%debug) then
            write (6, *) "========================"
            write (6, *) "= ", title
            write (6, *) "========================"
            write (6, *) " "
        end if

! ----- Access to mesh
        call pairAccessInit(mesh, newgeo, meshAccess)
        call pairAccessInitNeigh(mastConxInvName, mastNeighName, slavNeighName, meshAccess)

! ----- Protection
        if (nbCellSlav .eq. 0 .or. nbCellMast .eq. 0) then
            call utmess('F', 'MESH4_1')
        end if

! ----- Traversal by neighbours
        call pairTravNeigh(meshPairing, inteMeth, projMeth, startAlgo, meshAccess, &
                           nbCellSlav, listCellSlav, nbCellMast, listCellMast, &
                           nbNodeMast, listNodeMast)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! robustPair
!
! Robust pairing on zone: all master cells are tested for each slave cell
!
! In  mesh             : mesh
! In  newgeo           : updated coordinates of nodes
! In  nbCellSlav       : number of slave cells
! In  nbCellMast       : number of master cells
! In  listCellSlav     : list of slave cells
! In  listCellMast     : list of master cells
! IO  meshPairing      : main datastructure for pairing
! In  projMeth_         : method for projection (PAIR_PROJ_*), default PAIR_PROJ_PLANE
!
! --------------------------------------------------------------------------------------------------
    subroutine robustPair(mesh, newgeo, &
                          nbCellSlav, nbCellMast, &
                          listCellSlav, listCellMast, &
                          meshPairing, projMeth_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: newgeo
        integer(kind=8), intent(in) :: nbCellSlav, nbCellMast
        integer(kind=8), intent(in) :: listCellMast(nbCellMast), listCellSlav(nbCellSlav)
        type(MESH_PAIRING), intent(inout) :: meshPairing
        integer(kind=8), optional, intent(in) :: projMeth_
! ----- Local
        integer(kind=8) :: projMeth
!   ------------------------------------------------------------------------------------------------
!
        projMeth = PAIR_PROJ_PLANE
        if (present(projMeth_)) then
            projMeth = projMeth_
        end if
        call pairRobust(mesh, newgeo, nbCellSlav, nbCellMast, listCellSlav, listCellMast, &
                        PAIR_CAND_ALL, projMeth, "Robust pairing", meshPairing)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! robustKdPair
!
! Robust pairing on zone with a kd-tree on master cells: only master cells which are not too far
! from the slave cell are tested (same distance criterion as in cellProjOnCell with distRatio,
! so the pairs, and their order, are the same as with robustPair). If distRatio is not
! positive, no cell is too far away and all master cells are tested, as in robustPair.
!
! In  mesh             : mesh
! In  newgeo           : updated coordinates of nodes
! In  nbCellSlav       : number of slave cells
! In  nbCellMast       : number of master cells
! In  listCellSlav     : list of slave cells
! In  listCellMast     : list of master cells
! IO  meshPairing      : main datastructure for pairing
! In  projMeth_         : method for projection (PAIR_PROJ_*), default PAIR_PROJ_PLANE
!
! --------------------------------------------------------------------------------------------------
    subroutine robustKdPair(mesh, newgeo, &
                            nbCellSlav, nbCellMast, &
                            listCellSlav, listCellMast, &
                            meshPairing, projMeth_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: newgeo
        integer(kind=8), intent(in) :: nbCellSlav, nbCellMast
        integer(kind=8), intent(in) :: listCellMast(nbCellMast), listCellSlav(nbCellSlav)
        type(MESH_PAIRING), intent(inout) :: meshPairing
        integer(kind=8), optional, intent(in) :: projMeth_
! ----- Local
        integer(kind=8) :: candAlgo, projMeth
!   ------------------------------------------------------------------------------------------------
!
        projMeth = PAIR_PROJ_PLANE
        if (present(projMeth_)) then
            projMeth = projMeth_
        end if
        candAlgo = PAIR_CAND_KDTREE
        if (meshPairing%distRatio .le. 0.d0) then
            candAlgo = PAIR_CAND_ALL
        end if
        call pairRobust(mesh, newgeo, nbCellSlav, nbCellMast, listCellSlav, listCellMast, &
                        candAlgo, projMeth, &
                        "Robust pairing (kd-tree candidates)", meshPairing)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairRobust
!
! Common part of robustPair and robustKdPair: only the choice of master candidates differs
!
! In  mesh             : mesh
! In  newgeo           : updated coordinates of nodes
! In  nbCellSlav       : number of slave cells
! In  nbCellMast       : number of master cells
! In  listCellSlav     : list of slave cells
! In  listCellMast     : list of master cells
! IO  meshPairing      : main datastructure for pairing
! In  candAlgo         : algorithm to get master candidates (PAIR_CAND_*)
! In  projMeth         : method for projection (PAIR_PROJ_*)
! In  title            : title for debug print
!
! --------------------------------------------------------------------------------------------------
    subroutine pairRobust(mesh, newgeo, &
                          nbCellSlav, nbCellMast, &
                          listCellSlav, listCellMast, &
                          candAlgo, projMeth, title, meshPairing)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: newgeo
        integer(kind=8), intent(in) :: nbCellSlav, nbCellMast
        integer(kind=8), intent(in) :: listCellMast(nbCellMast), listCellSlav(nbCellSlav)
        integer(kind=8), intent(in) :: candAlgo, projMeth
        character(len=*), intent(in) :: title
        type(MESH_PAIRING), intent(inout) :: meshPairing
! ----- Local
        type(PAIR_MESH_ACCESS) :: meshAccess
!   ------------------------------------------------------------------------------------------------
!
        if (meshPairing%debug) then
            write (6, *) "========================"
            write (6, *) "= ", title
            write (6, *) "========================"
            write (6, *) " "
        end if

! ----- Access to mesh
        call pairAccessInit(mesh, newgeo, meshAccess)

! ----- Protection
        if (nbCellSlav .eq. 0 .or. nbCellMast .eq. 0) then
            call utmess('F', 'MESH4_1')
        end if

! ----- Traversal with candidates, Sutherland-Hodgman intersection
        call pairTravCand(meshPairing, candAlgo, PAIR_INTE_SH, projMeth, meshAccess, &
                          nbCellSlav, listCellSlav, nbCellMast, listCellMast)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairTravCand
!
! Traversal where candidates for a slave cell are given by pairGetCandidates
!
! IO  meshPairing      : main datastructure for pairing
! In  candAlgo         : algorithm to get master candidates (PAIR_CAND_*)
! In  inteMeth         : method for intersection (PAIR_INTE_*)
! In  projMeth         : method for projection (PAIR_PROJ_*)
! In  meshAccess       : access to mesh
! In  nbCellSlav       : number of slave cells
! In  listCellSlav     : list of slave cells
! In  nbCellMast       : number of master cells
! In  listCellMast     : list of master cells
!
! --------------------------------------------------------------------------------------------------
    subroutine pairTravCand(meshPairing, candAlgo, inteMeth, projMeth, meshAccess, &
                            nbCellSlav, listCellSlav, nbCellMast, listCellMast)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(inout) :: meshPairing
        integer(kind=8), intent(in) :: candAlgo, inteMeth, projMeth
        type(PAIR_MESH_ACCESS), intent(in) :: meshAccess
        integer(kind=8), intent(in) :: nbCellSlav, listCellSlav(nbCellSlav)
        integer(kind=8), intent(in) :: nbCellMast, listCellMast(nbCellMast)
! ----- Local
        aster_logical :: isPaired
        integer(kind=8) :: iCellSlav, cellSlavNume, iCand, cellMastNume
        integer(kind=8) :: nbCand
        integer(kind=8), pointer :: listCand(:) => null()
        type(CELL_GEOM) :: cellSlav, cellMast
        type(CELL_GEOM) :: cellSlavLine, cellMastLine
        type(PAIR_INTE_RESULT) :: inteRes
        type(PAIR_KDTREE) :: candTree
        type(PAIR_PROJ_DATA) :: slavData
        real(kind=8) :: critCellArea
!   ------------------------------------------------------------------------------------------------
!
! ----- Kd-tree on master cells (built once)
        if (candAlgo .eq. PAIR_CAND_KDTREE) then
            call pairBuildCandTree(meshAccess, nbCellMast, listCellMast, candTree)
        end if

        AS_ALLOCATE(vi=listCand, size=nbCellMast)

! ----- Loop on slave cells
        do iCellSlav = 1, nbCellSlav
            cellSlavNume = listCellSlav(iCellSlav)
            call pairCellCreate(meshAccess, cellSlavNume, cellSlav, cellSlavLine)
            if (meshPairing%debug) then
                call pairDebugCell("Current slave element      : ", cellSlavNume, cellSlav, &
                                   meshPairing%spaceDime)
            end if
            call getCritParamArea(cellSlavLine, critCellArea)
! --------- Data of slave cell for projection on auxiliary plane (computed once for all masters)
            if (projMeth .eq. PAIR_PROJ_PLANE .and. meshPairing%spaceDime .eq. 3) then
                call pairProjDataInit(meshPairing, cellSlav, cellSlavLine, slavData)
            end if

! --------- Master cells to test with this slave cell
            call pairGetCandidates(meshPairing, candAlgo, candTree, cellSlav, &
                                   nbCellMast, listCellMast, nbCand, listCand)

! --------- Loop on master candidates
            do iCand = 1, nbCand
                cellMastNume = listCand(iCand)
                call pairCellCreate(meshAccess, cellMastNume, cellMast, cellMastLine)
                if (meshPairing%debug) then
                    call pairDebugCell("Current master element: ", cellMastNume, cellMast, &
                                       meshPairing%spaceDime)
                end if

! ------------- Steps 2 + 3: projection and intersection
                call pairEvaluate(meshPairing, inteMeth, projMeth, slavData, &
                                  cellSlav, cellSlavLine, cellMastLine, critCellArea, &
                                  inteRes, isPaired)
                if (isPaired) then
                    call pairStore(meshPairing, cellSlav, cellSlavNume, cellMastNume, inteRes)
                end if
            end do
        end do

        AS_DEALLOCATE(vi=listCand)
        call kdTreeFree(candTree)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairGetCandidates
!
! Get the master cells to test for a slave cell. This is THE place to add new algorithms
! (bounding box...). A structure built once (kd-tree) is built before the loop on slave cells in
! pairTravCand and given here. Candidates are in the order of listCellMast.
!
! In  meshPairing      : main datastructure for pairing
! In  candAlgo         : algorithm to get master candidates (PAIR_CAND_*)
! In  candTree         : kd-tree on master cells (only for PAIR_CAND_KDTREE)
! In  cellSlav         : general geometric properties of slave cell
! In  nbCellMast       : number of master cells
! In  listCellMast     : list of master cells
! Out nbCand           : number of master candidates
! Out listCand         : list of master candidates
!
! --------------------------------------------------------------------------------------------------
    subroutine pairGetCandidates(meshPairing, candAlgo, candTree, cellSlav, &
                                 nbCellMast, listCellMast, nbCand, listCand)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        integer(kind=8), intent(in) :: candAlgo
        type(PAIR_KDTREE), intent(in) :: candTree
        type(CELL_GEOM), intent(in) :: cellSlav
        integer(kind=8), intent(in) :: nbCellMast, listCellMast(nbCellMast)
        integer(kind=8), intent(out) :: nbCand
        integer(kind=8), intent(out) :: listCand(nbCellMast)
! ----- Local
        integer(kind=8) :: iCand
!   ------------------------------------------------------------------------------------------------
!
        select case (candAlgo)
        case (PAIR_CAND_ALL)
            nbCand = nbCellMast
            listCand(1:nbCand) = listCellMast(1:nbCellMast)
        case (PAIR_CAND_KDTREE)
! --------- Cells too far away are rejected in cellProjOnCell: same criterion (distance between
!           barycenters < 2*distRatio*max(diameters)), the tree gives positions in listCellMast
            ASSERT(meshPairing%distRatio .gt. 0.d0)
            call kdTreeQueryWeighted(candTree, cellSlav%baryGlob(1:3), cellSlav%diameter, &
                                     2.d0*meshPairing%distRatio, nbCand, listCand)
            do iCand = 1, nbCand
                listCand(iCand) = listCellMast(listCand(iCand))
            end do
        case default
            ASSERT(ASTER_FALSE)
        end select
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairBuildCandTree
!
! Build kd-tree on barycenters of master cells, weighted by their diameter (as in the distance
! criterion of cellProjOnCell)
!
! In  meshAccess       : access to mesh
! In  nbCellMast       : number of master cells
! In  listCellMast     : list of master cells
! Out candTree         : kd-tree on master cells (to free with kdTreeFree)
!
! --------------------------------------------------------------------------------------------------
    subroutine pairBuildCandTree(meshAccess, nbCellMast, listCellMast, candTree)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(PAIR_MESH_ACCESS), intent(in) :: meshAccess
        integer(kind=8), intent(in) :: nbCellMast, listCellMast(nbCellMast)
        type(PAIR_KDTREE), intent(out) :: candTree
! ----- Local
        integer(kind=8) :: iCellMast
        type(CELL_GEOM) :: cellMast, cellMastLine
        real(kind=8), pointer :: baryMast(:) => null(), diamMast(:) => null()
!   ------------------------------------------------------------------------------------------------
!
        AS_ALLOCATE(vr=baryMast, size=3*nbCellMast)
        AS_ALLOCATE(vr=diamMast, size=nbCellMast)
        do iCellMast = 1, nbCellMast
            call pairCellCreate(meshAccess, listCellMast(iCellMast), cellMast, cellMastLine)
            baryMast(3*(iCellMast-1)+1:3*iCellMast) = cellMastLine%baryGlob(1:3)
            diamMast(iCellMast) = cellMastLine%diameter
        end do
        call kdTreeBuildWeighted(nbCellMast, listCellMast, baryMast, diamMast, candTree)
        AS_DEALLOCATE(vr=baryMast)
        AS_DEALLOCATE(vr=diamMast)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairTravNeigh
!
! Traversal by neighbours: from a starting couple, master neighbours are explored while they
! intersect the slave cell, then slave neighbours (with intersection on their common edge) are
! used to start again. Needs inteNeigh in result (given by all intersection methods).
!
! IO  meshPairing      : main datastructure for pairing
! In  inteMeth         : method for intersection (PAIR_INTE_*)
! In  projMeth         : method for projection (PAIR_PROJ_*)
! In  startAlgo        : algorithm to find start cells (PAIR_START_*)
! In  meshAccess       : access to mesh (with inverse connectivity and neighbours)
! In  nbCellSlav       : number of slave cells
! In  listCellSlav     : list of slave cells
! In  nbCellMast       : number of master cells
! In  listCellMast     : list of master cells
! In  nbNodeMast       : number of master nodes
! In  listNodeMast     : list of master nodes
!
! --------------------------------------------------------------------------------------------------
    subroutine pairTravNeigh(meshPairing, inteMeth, projMeth, startAlgo, meshAccess, &
                             nbCellSlav, listCellSlav, nbCellMast, listCellMast, &
                             nbNodeMast, listNodeMast)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(inout) :: meshPairing
        integer(kind=8), intent(in) :: inteMeth, projMeth
        type(PAIR_MESH_ACCESS), intent(in) :: meshAccess
        integer(kind=8), intent(in) :: nbCellSlav, listCellSlav(nbCellSlav)
        integer(kind=8), intent(in) :: nbCellMast, listCellMast(nbCellMast)
        integer(kind=8), intent(in) :: nbNodeMast, listNodeMast(nbNodeMast)
        integer(kind=8), intent(in) :: startAlgo
! ----- Local
        type(PAIR_KDTREE) :: nodeTree
        type(PAIR_PROJ_DATA) :: slavData
        aster_logical :: pair_exist, isPaired, l_recup
        integer(kind=8) :: nbSlavStart, nbMastStart
        integer(kind=8), pointer :: cellSlavStart(:) => null()
        integer(kind=8), pointer :: cellMastStart(:) => null()
        integer(kind=8), pointer :: cellMastFlag(:) => null()
        integer(kind=8), pointer :: cellSlavFlag(:) => null(), cellMastPaired(:) => null()
        integer(kind=8) :: slavIndxMini, slavIndxMaxi
        integer(kind=8) :: mastIndxMini, mastIndxMaxi
        integer(kind=8) :: iCell, iMastNeigh, iSlavNeigh
        type(CELL_GEOM) :: cellSlav, cellMast
        type(CELL_GEOM) :: cellSlavLine, cellMastLine
        type(PAIR_INTE_RESULT) :: inteRes
        integer(kind=8) :: nbSlavNeigh, nbMastPaired, nbMastNeigh
        integer(kind=8) :: cellNeigh(MAX_NB_NEIGH)
        integer(kind=8) :: mastFindIndx, cellMastNume, cellMastIndx, cellSlavIndx, cellSlavNume
        integer(kind=8) :: cellNeighNume, cellNeighIndx
        real(kind=8) :: critCellArea
!   ------------------------------------------------------------------------------------------------
!
        pair_exist = ASTER_TRUE
        cellNeigh = 0
        mastIndxMini = minval(listCellMast)
        mastIndxMaxi = maxval(listCellMast)
        slavIndxMaxi = maxval(listCellSlav)
        slavIndxMini = minval(listCellSlav)

! ----- Kd-tree on master nodes to find start cells (built once)
        if (startAlgo .eq. PAIR_START_KDTREE) then
            call kdTreeBuildNodes(nbNodeMast, listNodeMast, meshAccess%nodeCoor, nodeTree)
        end if

! ----- List of starting cells
        AS_ALLOCATE(vi=cellSlavStart, size=nbCellSlav)
        AS_ALLOCATE(vi=cellMastStart, size=nbCellSlav)

! ----- Flag for slave cell usage status
!                        0 - Never used
!                        1 - Used as starting point
!                        2 - Used
        AS_ALLOCATE(vi=cellSlavFlag, size=slavIndxMaxi+1-slavIndxMini)

! ----- Flag for master cell usage status
!                        0 - Never used
!                        1 - Used as starting point
        AS_ALLOCATE(vi=cellMastFlag, size=mastIndxMaxi+1-mastIndxMini)

! ----- Master elements paired with the current slave cell (number of master elements: nbMastPaired)
        AS_ALLOCATE(vi=cellMastPaired, size=nbCellMast)

! ----- While loop on the existence of a pair slave-master
        do while (pair_exist)
            if (meshPairing%debug) then
                WRITE (6, *) "Get cells for starting search"
                WRITE (6, *) "============================="
            end if
! --------- Get initial start cells
            call pairGetStartCells(meshPairing, inteMeth, projMeth, startAlgo, nodeTree, &
                                   meshAccess, &
                                   nbCellSlav, listCellSlav, cellSlavFlag, &
                                   nbCellMast, listCellMast, &
                                   nbNodeMast, listNodeMast, &
                                   nbMastStart, cellMastStart, &
                                   nbSlavStart, cellSlavStart)
            ASSERT(nbMastStart .le. 1)
            ASSERT(nbSlavStart .le. 1)
            if (meshPairing%debug) then
                if (nbSlavStart .eq. 1 .and. nbMastStart .eq. 1) then
                    WRITE (6, *) "  New starting point (M/S): ", cellMastStart(1), cellSlavStart(1)
                else
                    WRITE (6, *) "  No new starting point (M/S)"
                end if
            end if

! --------- No more slave cell
            if (nbSlavStart == 0) then
                pair_exist = ASTER_FALSE
            end if

            do while (nbSlavStart > 0)
! ------------- Get slave element
                cellSlavNume = cellSlavStart(1)
                cellSlavIndx = cellSlavNume+1-slavIndxMini

! ------------- Shift list of starting slave cells
                do iCell = 1, nbSlavStart-1
                    cellSlavStart(iCell) = cellSlavStart(iCell+1)
                end do
                nbSlavStart = nbSlavStart-1

! ------------- Create slave cell
                call pairCellCreate(meshAccess, cellSlavNume, cellSlav, cellSlavLine)
                if (meshPairing%debug) then
                    call pairDebugCell("Current slave element      : ", cellSlavNume, cellSlav, &
                                       meshPairing%spaceDime)
                end if
                call getCritParamArea(cellSlavLine, critCellArea)
! ------------- Data of slave cell for projection on auxiliary plane (computed once)
                if (projMeth .eq. PAIR_PROJ_PLANE .and. meshPairing%spaceDime .eq. 3) then
                    call pairProjDataInit(meshPairing, cellSlav, cellSlavLine, slavData)
                end if

! ------------- Get number of neighbours
                nbSlavNeigh = cellSlav%nbNeigh
                ASSERT(nbSlavNeigh .le. MAX_NB_NEIGH)
                if (meshPairing%debug) then
                    write (6, *) "Potential number of neighbours: ", nbSlavNeigh
                    do iSlavNeigh = 1, nbSlavNeigh
                        cellNeighIndx = MAX_NB_NEIGH*(cellSlavIndx-1)+iSlavNeigh
                        cellNeighNume = meshAccess%slavNeigh(cellNeighIndx)
                        if (cellNeighNume .eq. 0) then
                            write (6, *) "Neighbour (", iSlavNeigh, "): "
                        else
                            write (6, *) "Neighbour (", iSlavNeigh, "): ", cellNeighNume
                        end if
                    end do
                end if
                cellNeigh = 0

! ------------- Get master element to start (don't use this starting cell for pairing)
                cellMastNume = cellMastStart(1)
                mastFindIndx = cellMastNume+1-mastIndxMini
                cellMastFlag(mastFindIndx) = 1
                if (meshPairing%debug) then
                    WRITE (6, *) "Avant décalage"
                    WRITE (6, *) " => ", nbMastStart, cellMastStart(1:nbMastStart)
                end if

! ------------- Delete cell in the list of master element start
                do iCell = 1, nbMastStart-1
                    cellMastStart(iCell) = cellMastStart(iCell+1)
                end do
                nbMastStart = nbMastStart-1
                if (meshPairing%debug) then
                    WRITE (6, *) "Après décalage"
                    WRITE (6, *) " => ", nbMastStart, cellMastStart(1:nbMastStart)
                end if

! ------------- Management of list of master elements: first element to seek
                cellMastPaired(1) = cellMastNume
                nbMastPaired = 1
                if (meshPairing%debug) then
                    write (6, *) "Master cell to start: ", cellMastNume
                end if

! ------------- Initialization list of pairs
                l_recup = ASTER_TRUE

! ------------- Loop on master elements => Look for the master elements
                do while (nbMastPaired > 0)
! ----------------- Get master element
                    cellMastNume = cellMastPaired(1)
                    cellMastIndx = cellMastNume+1-mastIndxMini

! ----------------- Shift list of master element to pair
                    do iCell = 1, nbMastPaired-1
                        cellMastPaired(iCell) = cellMastPaired(iCell+1)
                    end do
                    nbMastPaired = nbMastPaired-1

! ----------------- Create master cell
                    call pairCellCreate(meshAccess, cellMastNume, cellMast, cellMastLine)
                    if (meshPairing%debug) then
                        call pairDebugCell("Current master element: ", cellMastNume, cellMast, &
                                           meshPairing%spaceDime)
                    end if

! ----------------- Get number of neighbours
                    nbMastNeigh = cellMast%nbNeigh
                    ASSERT(nbMastNeigh .le. MAX_NB_NEIGH)
                    if (meshPairing%debug) then
                        write (6, *) "Potential number of neighbours: ", nbMastNeigh
                    end if

! ----------------- Steps 2 + 3: projection and intersection
                    call pairEvaluate(meshPairing, inteMeth, projMeth, slavData, &
                                      cellSlav, cellSlavLine, cellMastLine, critCellArea, &
                                      inteRes, isPaired)
                    if (isPaired) then
                        call pairStore(meshPairing, cellSlav, cellSlavNume, cellMastNume, inteRes)
                    end if

! ----------------- Find neighbour of current master element
                    if (inteRes%inteArea > meshPairing%pairTole .or. l_recup) then
! --------------------- Prepare next master element
                        if (meshPairing%debug) then
                            WRITE (6, *) "Prepare next master element"
                        end if
                        do iMastNeigh = 1, nbMastNeigh
                            cellNeighIndx = MAX_NB_NEIGH*(cellMastIndx-1)+iMastNeigh
                            cellNeighNume = meshAccess%mastNeigh(cellNeighIndx)
                            if (cellNeighNume .ne. 0) then
                                if (cellMastFlag(cellNeighNume+1-mastIndxMini) .ne. 1) then
                                    nbMastPaired = nbMastPaired+1
                                    cellMastPaired(nbMastPaired) = cellNeighNume
                                    cellMastFlag(cellNeighNume+1-mastIndxMini) = 1
                                    if (meshPairing%debug) then
                                        WRITE (6, *) " => added: ", nbMastPaired, &
                                            cellMastPaired(nbMastPaired)
                                    end if
                                end if
                            end if
                        end do

! --------------------- Prepare next slave element
                        if (meshPairing%debug) then
                            WRITE (6, *) "Prepare next slave element"
                        end if
                        do iSlavNeigh = 1, nbSlavNeigh
                            cellNeighIndx = MAX_NB_NEIGH*(cellSlavIndx-1)+iSlavNeigh
                            cellNeighNume = meshAccess%slavNeigh(cellNeighIndx)
                            if (meshPairing%debug) then
                                WRITE (6, *) " < Index:", iSlavNeigh
                                WRITE (6, *) " < cellNeighNume:", cellNeighNume
                                WRITE (6, *) " < inteNeigh: ", inteRes%inteNeigh(iSlavNeigh)
                            end if
                            if (cellNeighNume .ne. 0) then
                                if (cellSlavFlag(cellNeighNume+1-slavIndxMini) .ne. 1 .and. &
                                    inteRes%inteNeigh(iSlavNeigh) == 1) then
                                    cellNeigh(iSlavNeigh) = cellMastNume
                                    if (meshPairing%debug) then
                                        WRITE (6, *) " => added: ", cellMastNume
                                    end if
                                end if
                            end if
                        end do
                        l_recup = ASTER_FALSE
                    end if
                end do

! ------------- Next elements
                if (meshPairing%debug) then
                    WRITE (6, *) "Prepare next elements - Nb: ", nbSlavNeigh
                end if
                do iSlavNeigh = 1, nbSlavNeigh
                    cellNeighIndx = MAX_NB_NEIGH*(cellSlavIndx-1)+iSlavNeigh
                    cellNeighNume = meshAccess%slavNeigh(cellNeighIndx)
                    if (cellNeighNume .ne. 0) then
                        if (cellNeigh(iSlavNeigh) .ne. 0 .and. &
                            cellSlavFlag(cellNeighNume+1-slavIndxMini) .ne. 1) then
                            nbSlavStart = nbSlavStart+1
                            cellSlavStart(nbSlavStart) = cellNeighNume
                            cellSlavFlag(cellNeighNume+1-slavIndxMini) = 1
                            nbMastStart = nbMastStart+1
                            cellMastStart(nbMastStart) = cellNeigh(iSlavNeigh)
                        end if
                    end if
                end do

! ------------- All master cells are candidates for pairing
                cellMastFlag(1:mastIndxMaxi+1-mastIndxMini) = 0
            end do
        end do

! ----- Clean memory
        call kdTreeFree(nodeTree)
        AS_DEALLOCATE(vi=cellSlavStart)
        AS_DEALLOCATE(vi=cellMastStart)
        AS_DEALLOCATE(vi=cellSlavFlag)
        AS_DEALLOCATE(vi=cellMastFlag)
        AS_DEALLOCATE(vi=cellMastPaired)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairAccessInit
!
! Access to updated geometry and to connectivity of mesh
!
! In  mesh             : mesh
! In  newgeo           : updated coordinates of nodes
! Out meshAccess       : access to mesh
!
! --------------------------------------------------------------------------------------------------
    subroutine pairAccessInit(mesh, newgeo, meshAccess)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: newgeo
        type(PAIR_MESH_ACCESS), intent(out) :: meshAccess
!   ------------------------------------------------------------------------------------------------
!
        call jeveuo(newgeo(1:19)//'.VALE', 'L', vr=meshAccess%nodeCoor)
        call jeveuo(mesh(1:8)//'.TYPMAIL', 'L', vi=meshAccess%meshTypeGeom)
        call jeveuo(mesh(1:8)//'.CONNEX', 'L', vi=meshAccess%meshConx)
        call jeveuo(jexatr(mesh(1:8)//'.CONNEX', 'LONCUM'), 'L', vi=meshAccess%meshConxCumu)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairAccessInitNeigh
!
! Access to inverse connectivity and neighbours (only for traversal by neighbours)
!
! In  mastConxInvName  : name of object for inverse connectivity of master cells on current zone
! In  mastNeighName    : name of object for neighbours of master cells
! In  slavNeighName    : name of object for neighbours of slave cells
! IO  meshAccess       : access to mesh
!
! --------------------------------------------------------------------------------------------------
    subroutine pairAccessInitNeigh(mastConxInvName, mastNeighName, slavNeighName, meshAccess)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=24), intent(in) :: mastConxInvName, mastNeighName, slavNeighName
        type(PAIR_MESH_ACCESS), intent(inout) :: meshAccess
!   ------------------------------------------------------------------------------------------------
!
        call jeveuo(mastConxInvName, 'L', vi=meshAccess%mastConxInv)
        call jeveuo(jexatr(mastConxInvName, 'LONCUM'), 'L', vi=meshAccess%mastConxInvCumu)
        call jeveuo(mastNeighName, 'L', vi=meshAccess%mastNeigh)
        call jeveuo(slavNeighName, 'L', vi=meshAccess%slavNeigh)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairCellCreate
!
! Create cell and its linearized version from mesh
!
! In  meshAccess       : access to mesh
! In  cellNume         : index of cell in mesh
! IO  cellGeom         : geometric properties of cell
! IO  cellGeomLine     : geometric properties of linearized cell
!
! --------------------------------------------------------------------------------------------------
    subroutine pairCellCreate(meshAccess, cellNume, cellGeom, cellGeomLine)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(PAIR_MESH_ACCESS), intent(in) :: meshAccess
        integer(kind=8), intent(in) :: cellNume
        type(CELL_GEOM), intent(inout) :: cellGeom, cellGeomLine
! ----- Local (cellCreate needs pointers)
        real(kind=8), pointer :: nodeCoor(:) => null()
        integer(kind=8), pointer :: meshTypeGeom(:) => null()
        integer(kind=8), pointer :: meshConx(:) => null(), meshConxCumu(:) => null()
!   ------------------------------------------------------------------------------------------------
!
        nodeCoor => meshAccess%nodeCoor
        meshTypeGeom => meshAccess%meshTypeGeom
        meshConx => meshAccess%meshConx
        meshConxCumu => meshAccess%meshConxCumu
        call cellCreate(cellNume, nodeCoor, &
                        meshTypeGeom, meshConx, meshConxCumu, &
                        cellGeom, cellGeomLine)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairDebugCell
!
! Debug print of a cell
!
! In  title            : title of the print
! In  cellNume         : index of cell in mesh
! In  cellGeom         : geometric properties of cell
! In  spaceDime        : dimension of space (2 or 3)
!
! --------------------------------------------------------------------------------------------------
    subroutine pairDebugCell(title, cellNume, cellGeom, spaceDime)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=*), intent(in) :: title
        integer(kind=8), intent(in) :: cellNume, spaceDime
        type(CELL_GEOM), intent(in) :: cellGeom
!   ------------------------------------------------------------------------------------------------
!
        write (6, *) title, cellNume
        write (6, *) " Coordinates (global frame): ", &
            cellGeom%coorNodeGlob(1:spaceDime, 1:cellGeom%nbNode)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairStore
!
! Store a pair (and its intersection) in main datastructure
!
! IO  meshPairing      : main datastructure for pairing
! In  cellSlav         : geometric properties of slave cell
! In  cellSlavNume     : index of slave cell in mesh
! In  cellMastNume     : index of master cell in mesh
! In  inteRes          : result of intersection
!
! --------------------------------------------------------------------------------------------------
    subroutine pairStore(meshPairing, cellSlav, cellSlavNume, cellMastNume, inteRes)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(inout) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellSlav
        integer(kind=8), intent(in) :: cellSlavNume, cellMastNume
        type(PAIR_INTE_RESULT), intent(in) :: inteRes
! ----- Local
        real(kind=8) :: poinInteReal(3, MAX_NB_INTE)
!   ------------------------------------------------------------------------------------------------
!
        if (meshPairing%debug) then
! --------- Compute coordinates in global space for intersection points
            call intePoinCoor(cellSlav, inteRes%nbPoinInte, inteRes%poinInte, poinInteReal)
            WRITE (6, *) "Add pair: ", meshPairing%nbPair+1, &
                "(", cellSlavNume, "-", cellMastNume, ")"
            WRITE (6, *) "Nb points integrations                : ", &
                inteRes%nbPoinInte
            WRITE (6, *) "Coor. points integrations (parametric): ", &
                inteRes%poinInte(:, 1:inteRes%nbPoinInte)
            WRITE (6, *) "Coef. points integrations (global)    : ", &
                poinInteReal(:, 1:inteRes%nbPoinInte)
            WRITE (6, *) "Area of intersection                  : ", &
                inteRes%inteArea
        end if
        call pairAdd(cellSlavNume, cellMastNume, &
                     inteRes%nbPoinInte, inteRes%poinInte, &
                     meshPairing)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairGetStartCells - ap_infast_n
!
! Get cell for starting search (traversal by neighbours)
!
! In  meshPairing      : main datastructure for pairing
! In  inteMeth         : method for intersection (PAIR_INTE_*)
! In  projMeth         : method for projection (PAIR_PROJ_*)
! In  startAlgo        : algorithm to find closest master node (PAIR_START_*)
! In  nodeTree         : kd-tree on master nodes (only for PAIR_START_KDTREE)
! In  meshAccess       : access to mesh (with inverse connectivity)
! In  nbCellSlav       : number of slave cells
! In  listCellSlav     : list of slave cells
! In  cellSlavFlag     : flag for slave cell has been used in a pair
!                        0 - Never used
!                        1 - Used as starting point
!                        2 - Used
! In  nbCellMast       : number of master cells
! In  listCellMast     : list of master cells
! In  nbNodeMast       : number of master nodes
! In  listNodeMast     : list of master nodes
! Out nbMastStart      : number of master cells used as a start cell
! Out cellMastStart    : list of master cells used as a start cell
! Out nbSlavStart      : number of slave cells used as a start cell
! Out cellSlavStart    : list of slave cells used as a start cell
!
! --------------------------------------------------------------------------------------------------
    subroutine pairGetStartCells(meshPairing, inteMeth, projMeth, startAlgo, nodeTree, &
                                 meshAccess, &
                                 nbCellSlav, listCellSlav, cellSlavFlag, &
                                 nbCellMast, listCellMast, &
                                 nbNodeMast, listNodeMast, &
                                 nbMastStart, cellMastStart, &
                                 nbSlavStart, cellSlavStart)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        integer(kind=8), intent(in) :: inteMeth, projMeth, startAlgo
        type(PAIR_KDTREE), intent(in) :: nodeTree
        type(PAIR_MESH_ACCESS), intent(in) :: meshAccess
        integer(kind=8), intent(in) :: nbCellSlav, listCellSlav(nbCellSlav)
        integer(kind=8), pointer :: cellSlavFlag(:)
        integer(kind=8), intent(in) :: nbCellMast, listCellMast(nbCellMast)
        integer(kind=8), intent(in) :: nbNodeMast, listNodeMast(nbNodeMast)
        integer(kind=8), intent(out) :: nbMastStart, cellMastStart(nbCellSlav)
        integer(kind=8), intent(out) :: nbSlavStart, cellSlavStart(nbCellSlav)
! ----- Local
        integer(kind=8) :: iCellSlav, iCellMast
        integer(kind=8) :: cellSlavNume, cellSlavIndx
        integer(kind=8) :: cellMastNume
        type(CELL_GEOM) :: cellSlav, cellSlavLine
        type(CELL_GEOM) :: cellMast, cellMastLine
        integer(kind=8) :: nodeNumeClosest
        integer(kind=8) :: slavIndxMini
        integer(kind=8) :: nbCellToNode, cellToNode(nbCellMast)
        type(PAIR_INTE_RESULT) :: inteRes
        type(PAIR_PROJ_DATA) :: projDataNone
        real(kind=8), pointer :: nodeCoor(:) => null()
        integer(kind=8), pointer :: mastConxInv(:) => null(), mastConxInvCumu(:) => null()
!   ------------------------------------------------------------------------------------------------
!
        nodeCoor => meshAccess%nodeCoor
        mastConxInv => meshAccess%mastConxInv
        mastConxInvCumu => meshAccess%mastConxInvCumu
        slavIndxMini = minval(listCellSlav)
        nbMastStart = 0
        cellMastStart = 0
        nbSlavStart = 0
        cellSlavStart = 0

! ----- Loop on slave elements
        do iCellSlav = 1, nbCellSlav
! --------- Get current slave element
            cellSlavNume = listCellSlav(iCellSlav)
            cellSlavIndx = cellSlavNume+1-slavIndxMini
            if (meshPairing%debug) then
                WRITE (6, *) "  Current slave cell : ", cellSlavNume
            end if

! --------- Already tracked ?
            if (cellSlavFlag(cellSlavIndx) .eq. 0) then
                if (meshPairing%debug) then
                    WRITE (6, *) "  Current slave cell not yet tracked"
                end if

! ------------- Create slave cell
                call pairCellCreate(meshAccess, cellSlavNume, cellSlav, cellSlavLine)
                if (meshPairing%debug) then
                    WRITE (6, *) "Properties of slave cell"
                    WRITE (6, *) "========================"
                    call cellDebug(cellSlav)
                end if

! ------------- Find the closest master node from center of slave cell
                if (meshPairing%debug) then
                    WRITE (6, *) "  Seek for closest master node from center of slave cell"
                end if
                call pairGetClosestNode(startAlgo, nodeTree, cellSlav, nodeCoor, &
                                        nbNodeMast, listNodeMast, &
                                        nodeNumeClosest)
                if (meshPairing%debug) then
                    WRITE (6, *) "  => ", nodeNumeClosest
                end if

! ------------- Construct list of master cells attached to this node
                if (meshPairing%debug) then
                    WRITE (6, *) "  Get list of cells attached to this node"
                end if
                call getCellsFromNode(nodeNumeClosest, &
                                      mastConxInv, mastConxInvCumu, &
                                      nbCellMast, listCellMast, &
                                      nbCellToNode, cellToNode)
                if (meshPairing%debug) then
                    WRITE (6, *) "  => Number of cells: ", nbCellToNode
                    WRITE (6, *) "  => Cells connected: ", cellToNode(1:nbCellToNode)
                end if

! ------------- Loop on master elements linked to the closest master node
                do iCellMast = 1, nbCellToNode
                    if (meshPairing%debug) then
                        WRITE (6, *) "  Seek for closest master cell"
                    end if
! ----------------- Get current master cell
                    cellMastNume = cellToNode(iCellMast)
                    if (meshPairing%debug) then
                        WRITE (6, *) "  Current master cell : ", cellMastNume
                    end if

! ----------------- Create master cell
                    call pairCellCreate(meshAccess, cellMastNume, cellMast, cellMastLine)
                    if (meshPairing%debug) then
                        WRITE (6, *) "Properties of master cell"
                        WRITE (6, *) "========================"
                        call cellDebug(cellMast)
                    end if

! ----------------- Projection/intersection of the two cells (master projected on slave)
                    if (meshPairing%debug) then
                        WRITE (6, *) "  Compute intersection and projection in slave space"
                    end if
                    call cellInteProj(meshPairing, inteMeth, projMeth, projDataNone, &
                                      cellMast, cellMastLine, cellSlavLine, &
                                      inteRes)
                    if (meshPairing%debug) then
                        WRITE (6, *) "  Intersection area: ", inteRes%inteArea
                    end if

! ----------------- Set start elements
                    if (inteRes%inteArea .gt. 100*meshPairing%pairTole) then
                        cellMastStart(1) = cellMastNume
                        nbMastStart = 1
                        cellSlavStart(1) = cellSlavNume
                        nbSlavStart = 1
                        cellSlavFlag(cellSlavIndx) = 1
                        goto 100
                    end if
                end do
            else
                if (meshPairing%debug) then
                    WRITE (6, *) "  Current slave cell is already tracked"
                end if
            end if
            cellSlavFlag(cellSlavIndx) = 2
        end do
100     continue
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairGetClosestNode
!
! Closest master node from center of slave cell, with the chosen algorithm
!
! In  startAlgo        : algorithm to find closest master node (PAIR_START_*)
! In  nodeTree         : kd-tree on master nodes (only for PAIR_START_KDTREE)
! In  cellGeom         : geometric properties of cell
! In  nodeCoor         : coordinates of all nodes of mesh
! In  nbNode           : number of master nodes
! In  listNode         : list of master nodes
! Out nodeNumeClosest  : closest master node
!
! --------------------------------------------------------------------------------------------------
    subroutine pairGetClosestNode(startAlgo, nodeTree, cellGeom, nodeCoor, &
                                  nbNode, listNode, nodeNumeClosest)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: startAlgo
        type(PAIR_KDTREE), intent(in) :: nodeTree
        type(CELL_GEOM), intent(in) :: cellGeom
        real(kind=8), pointer :: nodeCoor(:)
        integer(kind=8), intent(in) :: nbNode, listNode(nbNode)
        integer(kind=8), intent(out) :: nodeNumeClosest
! ----- Local
        real(kind=8) :: cellCentGlob(3)
!   ------------------------------------------------------------------------------------------------
!
        select case (startAlgo)
        case (PAIR_START_LINEAR)
            call getClosestNodesFromCell(cellGeom, nodeCoor, nbNode, listNode, nodeNumeClosest)
        case (PAIR_START_KDTREE)
            call cellCompCenterGlob(cellGeom, cellCentGlob)
            call kdTreeNearest(nodeTree, cellCentGlob, nodeNumeClosest)
        case default
            ASSERT(ASTER_FALSE)
        end select
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! getClosestNodesFromCell
!
! Get the closest node in a list from given cell
!
! In  cellGeom         : geometric properties of cell
! Ptr nodeCoor         : pointer to coordinates of nodes
! In  nbNode           : number of nodes
! In  listNode         : list of nodes
! Out nodeNumeClosest  : index of the closest node (index in mesh)
!
! --------------------------------------------------------------------------------------------------
    subroutine getClosestNodesFromCell(cellGeom, nodeCoor, &
                                       nbNode, listNode, &
                                       nodeNumeClosest)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(CELL_GEOM), intent(in) :: cellGeom
        real(kind=8), pointer :: nodeCoor(:)
        integer(kind=8), intent(in) :: nbNode, listNode(nbNode)
        integer(kind=8), intent(out) :: nodeNumeClosest
! ----- Local
        real(kind=8) :: cellCentGlob(3)
        integer(kind=8) :: iDime, iNode, nodeNume
        real(kind=8) :: vect_pm(3), distMini, dist
!   ------------------------------------------------------------------------------------------------
!
        nodeNumeClosest = 0

! ----- Get center of cell in global space
        call cellCompCenterGlob(cellGeom, cellCentGlob)

! ----- Find closest node
        distMini = 0.d0
        do iNode = 1, nbNode
            nodeNume = listNode(iNode)
            do iDime = 1, 3
                vect_pm(iDime) = nodeCoor(3*(nodeNume-1)+iDime)-cellCentGlob(iDime)
            end do
            dist = sqrt(vect_pm(1)**2+vect_pm(2)**2+vect_pm(3)**2)
            if (dist .lt. distMini .or. iNode .eq. 1) then
                distMini = dist
                nodeNumeClosest = nodeNume
            end if
        end do
        ASSERT(nodeNumeClosest .ne. 0)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! getCellsFromNode
!
! Get list of cells attached to a node
!
! In  nodeNume         : index in mesh of reference node
! Ptr meshConxInve     : pointers to inverse connectivity
!     meshConxInveCumu
! In  nbCell           : length of list of cells
! In  listCell         : list of cells
! Out nbCellToNode     : length of list of cells attached to node
! Out cellToNode       : list of cells attached to node
!
! --------------------------------------------------------------------------------------------------
    subroutine getCellsFromNode(nodeNume, &
                                meshConxInve, meshConxInveCumu, &
                                nbCell, listCell, &
                                nbCellToNode, cellToNode)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: nodeNume
        integer(kind=8), pointer :: meshConxInve(:), meshConxInveCumu(:)
        integer(kind=8), intent(in) :: nbCell
        integer(kind=8), intent(in) :: listCell(nbCell)
        integer(kind=8), intent(out) :: nbCellToNode
        integer(kind=8), intent(out) :: cellToNode(nbCell)
! ----- Local
        integer(kind=8) :: iCell
!   ------------------------------------------------------------------------------------------------
!
        cellToNode = 0
        nbCellToNode = meshConxInveCumu(nodeNume+1)-meshConxInveCumu(nodeNume)
        do iCell = 1, nbCellToNode
            cellToNode(iCell) = listCell(meshConxInve(meshConxInveCumu(nodeNume)-1+iCell))
        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
!
! --------------------------------------------------------------------------------------------------
end module
