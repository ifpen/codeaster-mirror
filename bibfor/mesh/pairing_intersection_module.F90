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
! Step 3 - Intersection of projected cell with target cell
!
! ==================================================================================================
!
module PairingIntersection_module
! ==================================================================================================
    use mesh_type
    use mesh_cell_module
    use PairingType_module, only: MESH_PAIRING, nodeNextQUAD, nodeNextSEG, nodeNextTRIA
    use PairingType_module, only: nodePrevQUAD, nodePrevTRIA, PAIR_INTE_LEGACY
    use PairingType_module, only: PAIR_INTE_RESULT, PAIR_INTE_SH
    use PairingProjection_module, only: MESH_PROJ_PARA, poinProjByVect
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: inteCellArea, intePoinCoor, pairIntersect, quadPoinCoor
    private
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/mesh_pairing_type.h"
#include "asterfort/ordr8.h"
#include "MeshTypes_type.h"
! ==================================================================================================
contains
! --------------------------------------------------------------------------------------------------
!
! pairIntersect
!
! Compute intersection of projected cell with target cell (step 3)
!
! In  meshPairing      : main datastructure for pairing
! In  inteMeth         : method for intersection (PAIR_INTE_*)
! In  isPlane          : projection on auxiliary plane (coordinates of cellProj and poinClip are
!                        in this plane) or in parametric space of target cell
! In  cellProj         : geometric properties of projected cell
! In  nbNodeProj       : number of projected nodes
! In  cellOrigLine     : general geometric properties of linearized origin cell
! In  cellTargLine     : general geometric properties of linearized target cell
! In  poinClip         : nodes of target cell in the space of projected cell (only with SH)
! Out inteRes          : result of intersection
!
! --------------------------------------------------------------------------------------------------
    subroutine pairIntersect(meshPairing, inteMeth, isPlane, &
                             cellProj, nbNodeProj, cellOrigLine, cellTargLine, poinClip, &
                             inteRes)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        integer(kind=8), intent(in) :: inteMeth
        aster_logical, intent(in) :: isPlane
        type(CELL_GEOM), intent(in) :: cellProj
        integer(kind=8), intent(in) :: nbNodeProj
        type(CELL_GEOM), intent(in) :: cellOrigLine, cellTargLine
        real(kind=8), intent(in) :: poinClip(2, 4)
        type(PAIR_INTE_RESULT), intent(out) :: inteRes
! ----- Local
        integer(kind=8) :: iret, inteNeigh(MAX_NB_NEIGH)
        integer(kind=8) :: nbPoinInteI
        real(kind=8) :: poinInteTargI(2, 2*MAX_NB_INTE), poinInteOrigI(2, 2*MAX_NB_INTE)
        integer(kind=8) :: nbPoinInteS
        real(kind=8) :: poinInteTargS(2, MAX_NB_INTE), poinInteOrigS(2, MAX_NB_INTE)
        integer(kind=8) :: nbCmpPara
        aster_logical :: isSH, isInCell
!   ------------------------------------------------------------------------------------------------
!
! ----- Other components of inteRes are initialized by default (intent(out))
        inteRes%iret = ERR_PAIR_NONE
        iret = ERR_PAIR_NONE
        inteNeigh = 0
        nbCmpPara = meshPairing%spaceDime-1
! ----- Sutherland-Hodgman has its own post-processing, legacy method (and 2D) is unchanged
        isSH = (meshPairing%spaceDime .eq. 3 .and. inteMeth .eq. PAIR_INTE_SH)

! ----- Compute intersection in parametric space of target cell
        nbPoinInteI = 0
        poinInteTargI = 0.d0
        poinInteOrigI = 0.d0
        if (meshPairing%spaceDime .eq. 2) then
            ASSERT(nbNodeProj .eq. 2)
            call addPoinInte2D(meshPairing, cellProj, &
                               nbPoinInteI, poinInteTargI, poinInteOrigI, &
                               inteNeigh)
        elseif (meshPairing%spaceDime .eq. 3) then
            if (inteMeth .eq. PAIR_INTE_LEGACY) then
                call addPoinInte3D(meshPairing, cellProj, nbNodeProj, &
                                   cellOrigLine, cellTargLine, &
                                   nbPoinInteI, poinInteTargI, poinInteOrigI, &
                                   inteNeigh, iret)
                call addPoinOnEdge(meshPairing, cellProj, nbNodeProj, &
                                   cellOrigLine, cellTargLine, &
                                   nbPoinInteI, poinInteTargI, poinInteOrigI, &
                                   inteNeigh)
            elseif (inteMeth .eq. PAIR_INTE_SH) then
                call addPoinInte3DSH(meshPairing, isPlane, cellProj, nbNodeProj, &
                                     cellOrigLine, cellTargLine, poinClip, &
                                     nbPoinInteI, poinInteTargI, poinInteOrigI, iret)
! ------------- Sutherland-Hodgman only gives the polygon: deduce neighbours from it
                call inteNeighFromPoints(meshPairing, cellProj, nbNodeProj, cellOrigLine, &
                                         nbPoinInteI, poinInteTargI, inteNeigh)
            else
                ASSERT(ASTER_FALSE)
            end if
        else
            ASSERT(ASTER_FALSE)
        end if

! ----- Trop de points d'intersection (avant tri) => on ne sait pas gérer
        ASSERT(nbPoinInteI .le. 2*MAX_NB_INTE)

! ----- Error management: empty intersection
        if (nbPoinInteI == 0 .or. iret == ERR_PAIR_MAST .or. iret == ERR_PAIR_PROJ) then
            inteRes%iret = iret
            if (meshPairing%debug) then
                WRITE (6, *) "     Failure of intersection"
            end if
            goto 99
        end if

! ----- Debug print
        if (meshPairing%debug) then
            WRITE (6, *) "     Intersection (before re-ordering): ", nbPoinInteI, &
                " points of intersection"
            WRITE (6, *) "     Target side : ", poinInteTargI(1:nbCmpPara, 1:nbPoinInteI)
            WRITE (6, *) "     Origin side : ", poinInteOrigI(1:nbCmpPara, 1:nbPoinInteI)
        end if

! ----- Sort list of intersection points
        if ((nbPoinInteI .gt. 2 .and. meshPairing%spaceDime == 3) .or. &
            (nbPoinInteI .ge. 2 .and. meshPairing%spaceDime == 2)) then
            if (isSH) then
                call intePoinSortSH(meshPairing, &
                                    nbPoinInteI, poinInteTargI, poinInteOrigI, &
                                    nbPoinInteS, poinInteTargS, poinInteOrigS)
            else
                call intePoinSort(meshPairing, &
                                  nbPoinInteI, poinInteTargI, poinInteOrigI, &
                                  nbPoinInteS, poinInteTargS, poinInteOrigS)
            end if
        else
            ASSERT(nbPoinInteI .le. MAX_NB_INTE)
            nbPoinInteS = nbPoinInteI
            poinInteTargS(:, 1:nbPoinInteI) = poinInteTargI(:, 1:nbPoinInteI)
            poinInteOrigS(:, 1:nbPoinInteI) = poinInteOrigI(:, 1:nbPoinInteI)
        end if

! ----- Error management: too many points after sort (neighbours are kept as computed)
        if (nbPoinInteS > MAX_NB_INTE) then
            if (meshPairing%debug) then
                WRITE (6, *) "     Intersection (after re-ordering): ", nbPoinInteS, &
                    " points of intersection"
                WRITE (6, *) "     Too many points !"
            end if
            inteRes%iret = ERR_PAIR_SLAV
            inteRes%inteNeigh = inteNeigh
            goto 99
        end if

! ----- Debug print
        if (meshPairing%debug) then
            WRITE (6, *) "     Intersection (after re-ordering): ", nbPoinInteS, &
                " points of intersection"
            WRITE (6, *) "     Target side : ", poinInteTargS(1:nbCmpPara, 1:nbPoinInteS)
            WRITE (6, *) "     Origin side : ", poinInteOrigS(1:nbCmpPara, 1:nbPoinInteS)
        end if

! ----- All nodes have to be inside original cell
        if (isSH) then
! --------- Not inside (problem of projection): pair is rejected with a warning (no abort)
            call intePoinInCellSH(meshPairing, cellOrigLine, &
                                  nbPoinInteS, poinInteOrigS, inteRes%poinInte, isInCell)
            if (.not. isInCell) then
                inteRes%iret = ERR_PAIR_PROJ
                inteRes%poinInte = 0.d0
                inteRes%inteNeigh = inteNeigh
                if (meshPairing%debug) then
                    WRITE (6, *) "     Intersection points are not inside origin cell !"
                end if
                goto 99
            end if
        else
            call intePoinInCell(meshPairing, cellOrigLine, &
                                nbPoinInteS, poinInteOrigS, inteRes%poinInte)
        end if
        inteRes%iret = iret
        inteRes%nbPoinInte = nbPoinInteS
        inteRes%inteNeigh = inteNeigh

! ----- Compute weight of intersection
        if (inteRes%nbPoinInte .ne. 0) then
            call inteCellArea(meshPairing%spaceDime, inteRes%nbPoinInte, inteRes%poinInte, &
                              inteRes%inteArea)
            if (meshPairing%debug) then
                WRITE (6, *) "     Area of intersection : ", inteRes%inteArea
            end if
        end if
        if (meshPairing%debug) then
            WRITE (6, *) "     Success of intersection"
        end if

99      continue
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! inteNeighFromPoints
!
! Get active neighbours of origin cell from the intersection points (target space). Neighbour
! through edge i (node i to next node) is active if an intersection point lies on edge i of
! projected cell. Same meaning as inteNeigh computed by addPoinInte3D + addPoinOnEdge, for
! methods which only give the intersection polygon (Sutherland-Hodgman).
!
! In  meshPairing      : main datastructure for pairing
! In  cellProj         : geometric properties of projected cell from origin cell
! In  nbNodeProj       : number of projected nodes
! In  cellOrigLine     : general geometric properties of linearized origin cell
! In  nbPoinInte       : number of intersection points
! In  poinInteTarg     : coordinates of intersection points in target cell
! Out inteNeigh        : active cell neighbours for each edge of cell
!
! --------------------------------------------------------------------------------------------------
    subroutine inteNeighFromPoints(meshPairing, cellProj, nbNodeProj, cellOrigLine, &
                                   nbPoinInte, poinInteTarg, inteNeigh)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellProj, cellOrigLine
        integer(kind=8), intent(in) :: nbNodeProj, nbPoinInte
        real(kind=8), intent(in) :: poinInteTarg(2, 2*MAX_NB_INTE)
        integer(kind=8), intent(out) :: inteNeigh(MAX_NB_NEIGH)
! ----- Local
        integer(kind=8) :: listNodeNext(4), iNodeProj, iPoinInte
        real(kind=8) :: segStart(2), segVect(2), segLen2, vect(2), closest(2), t, dist2
!   ------------------------------------------------------------------------------------------------
!
        inteNeigh = 0
        ASSERT(nbNodeProj .le. 4)

! ----- Set index of next nodes
        listNodeNext = 0
        if (cellOrigLine%cellCode .eq. "SE2") then
            listNodeNext(1:2) = nodeNextSEG
        elseif (cellOrigLine%cellCode .eq. "TR3") then
            listNodeNext(1:3) = nodeNextTRIA
        elseif (cellOrigLine%cellCode .eq. "QU4") then
            listNodeNext(1:4) = nodeNextQUAD
        else
            ASSERT(ASTER_FALSE)
        end if

! ----- Loop on edges of projected cell (target space): is there an intersection point on it ?
        do iNodeProj = 1, nbNodeProj
            segStart = cellProj%coorNodePara(1:2, iNodeProj)
            segVect = cellProj%coorNodePara(1:2, listNodeNext(iNodeProj))-segStart
            segLen2 = segVect(1)**2+segVect(2)**2
            do iPoinInte = 1, nbPoinInte
                vect = poinInteTarg(1:2, iPoinInte)-segStart
                t = 0.d0
                if (segLen2 .gt. 0.d0) then
                    t = (vect(1)*segVect(1)+vect(2)*segVect(2))/segLen2
                end if
                t = min(max(t, 0.d0), 1.d0)
                closest = segStart+t*segVect
                dist2 = (poinInteTarg(1, iPoinInte)-closest(1))**2+ &
                        (poinInteTarg(2, iPoinInte)-closest(2))**2
                if (dist2 .le. meshPairing%pairTole**2) then
                    inteNeigh(iNodeProj) = 1
                    exit
                end if
            end do
        end do
        if (meshPairing%debug) then
            WRITE (6, *) "     Neighbours (from intersection polygon) : ", inteNeigh
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! addPoinInte2D
!
! Compute intersection in parametric space of target cell - For 2D case (only segments)
!
! In  meshPairing      : main datastructure for pairing
! In  cellProj         : geometric properties of original cell
! Out nbPoinInte       : number of intersection points
! Out poinInteTarg     : coordinates of intersection points in target cell
! Out poinInteOrig     : coordinates of intersection points in original cell
! Out inteNeigh        : active cell neighbours for each node of cell
!
! --------------------------------------------------------------------------------------------------
    subroutine addPoinInte2D(meshPairing, cellProj, &
                             nbPoinInte, poinInteTarg, poinInteOrig, &
                             inteNeigh)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellProj
        integer(kind=8), intent(out) :: nbPoinInte
        real(kind=8), intent(out) :: poinInteTarg(2, 2*MAX_NB_INTE), poinInteOrig(2, 2*MAX_NB_INTE)
        integer(kind=8), intent(out) :: inteNeigh(MAX_NB_NEIGH)
! ----- Local
        integer(kind=8) :: iNode, nbNode
        real(kind=8) :: ksi
        real(kind=8), parameter :: coorSegPara(2) = (/-1.d0, +1.d0/)
        real(kind=8) :: ksiMini, ksiMaxi, t1
!   ------------------------------------------------------------------------------------------------
!
        nbPoinInte = 0
        poinInteTarg = 0.d0
        poinInteOrig = 0.d0
        inteNeigh = 0
        nbNode = cellProj%nbNode
        ASSERT(nbNode .eq. 2)

! ----- Add projected nodes inside target cell
        do iNode = 1, nbNode
            ksi = cellProj%coorNodePara(1, iNode)
            if (ksi > (-1.d0-meshPairing%pairTole) .and. &
                ksi < (1.d0+meshPairing%pairTole)) then
                nbPoinInte = nbPoinInte+1
                poinInteTarg(1, nbPoinInte) = ksi
                poinInteOrig(1, nbPoinInte) = coorSegPara(iNode)
                inteNeigh(iNode) = 1
            end if
        end do

! ----- Add target nodes if they are inside projected cell
        ksiMini = min(cellProj%coorNodePara(1, 1), cellProj%coorNodePara(1, 2))
        ksiMaxi = max(cellProj%coorNodePara(1, 1), cellProj%coorNodePara(1, 2))
        if ((ksiMini-meshPairing%pairTole) <= -1.d0 .and. &
            -1.d0 <= (ksiMaxi+meshPairing%pairTole)) then
            nbPoinInte = nbPoinInte+1
            poinInteTarg(1, nbPoinInte) = coorSegPara(1)
            if (abs(-1.d0-cellProj%coorNodePara(1, 1)) < meshPairing%pairTole) then
                poinInteOrig(1, nbPoinInte) = coorSegPara(1)
            else
                t1 = (-1.d0-cellProj%coorNodePara(1, 1))/ &
                     (cellProj%coorNodePara(1, 2)-cellProj%coorNodePara(1, 1))
                poinInteOrig(1, nbPoinInte) = 2*t1-1
            end if
        end if
        if ((ksiMini-meshPairing%pairTole) <= 1.d0 .and. &
            1.d0 <= (ksiMaxi+meshPairing%pairTole)) then
            nbPoinInte = nbPoinInte+1
            poinInteTarg(1, nbPoinInte) = coorSegPara(2)
            if (abs(1.d0-cellProj%coorNodePara(1, 1)) .lt. meshPairing%pairTole) then
                poinInteOrig(1, nbPoinInte) = coorSegPara(1)
            else
                t1 = (1.d0-cellProj%coorNodePara(1, 1))/ &
                     (cellProj%coorNodePara(1, 2)-cellProj%coorNodePara(1, 1))
                poinInteOrig(1, nbPoinInte) = 2*t1-1
            end if
        end if
        if (meshPairing%debug) then
            WRITE (6, *) "     Neighbours  : ", inteNeigh
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! addPoinInte3D
!
! Compute intersection in parametric master space - For 3D case
!
! In  meshPairing      : main datastructure for pairing
! In  cellProj         : geometric properties of projected cell from slave cell
! In  nbNodeProj       : number of projected nodes
! In  cellOrigLine     : geometric properties of cell to project (linearized)
! In  cellTargLine     : geometric properties of cell where to project (linearized)
! Out nbPoinInte       : number of intersection points
! Out poinInteTarg     : coordinates of intersection points in target cell
! Out poinInteOrig     : coordinates of intersection points in original cell
! Out inteNeigh        : active cell neighbours for each node of cell
!
! --------------------------------------------------------------------------------------------------
    subroutine addPoinInte3D(meshPairing, cellProj, nbNodeProj, &
                             cellOrigLine, cellTargLine, &
                             nbPoinInte, poinInteTarg, poinInteOrig, &
                             inteNeigh, iret)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellProj
        integer(kind=8), intent(in) :: nbNodeProj
        type(CELL_GEOM), intent(in) :: cellOrigLine, cellTargLine
        integer(kind=8), intent(out) :: nbPoinInte
        real(kind=8), intent(out) :: poinInteTarg(2, 2*MAX_NB_INTE), poinInteOrig(2, 2*MAX_NB_INTE)
        integer(kind=8), intent(out) :: inteNeigh(MAX_NB_NEIGH)
        integer(kind=8), intent(out) :: iret
! ----- Local
        aster_logical :: pointIsInside
        real(kind=8) :: nodeProjPara(2), origCoorPara(2)
        integer(kind=8) :: listNodePrev(4)
        integer(kind=8) :: iNodeTarg, iNodeProj, errorInside
!   ------------------------------------------------------------------------------------------------
!
        inteNeigh = 0
        nbPoinInte = 0
        iret = ERR_PAIR_NONE
        if (meshPairing%debug) then
            WRITE (6, *) "Inter. - Détection de la position des noeuds projetés."
        end if

! ----- Liste orientée des noeuds projetés de la cellule
        ASSERT(nbNodeProj .le. 4)
        listNodePrev = 0
        if (cellOrigLine%cellCode .eq. "TR3") then
            listNodePrev(1:3) = nodePrevTRIA
        elseif (cellOrigLine%cellCode .eq. "QU4") then
            listNodePrev(1:4) = nodePrevQUAD
        else
            ASSERT(ASTER_FALSE)
        end if

! ----- Add projection of original nodes inside target cell (parametric space)
        do iNodeProj = 1, nbNodeProj
            nodeProjPara(1:2) = cellProj%coorNodePara(1:2, iNodeProj)
            if (meshPairing%debug) then
                WRITE (6, *) "Project original nodes inside target cell: ", &
                    iNodeProj, nodeProjPara(1:2)
                WRITE (6, *) " Target cell type:", cellTargLine%cellCode
            end if
            pointIsInside = cellPoinInside(cellTargLine, meshPairing%pairTole, nodeProjPara)
            if (meshPairing%debug) then
                if (pointIsInside) then
                    WRITE (6, *) " => this node is inside target cell"
                else
                    WRITE (6, *) " => this node is NOT inside target cell"
                end if
            end if
            if (pointIsInside) then
                nbPoinInte = nbPoinInte+1
                ASSERT(nbPoinInte .le. MAX_NB_INTE)
                poinInteTarg(:, nbPoinInte) = nodeProjPara
                poinInteOrig(:, nbPoinInte) = cellOrigLine%coorNodePara(1:2, iNodeProj)
                if (meshPairing%debug) then
                    WRITE (6, *) " nbPoinInte :", nbPoinInte
                    WRITE (6, *) " Coor. targ.:", nodeProjPara
                    WRITE (6, *) " Coor. orig.:", cellOrigLine%coorNodePara(1:2, iNodeProj)
                end if
                inteNeigh(iNodeProj) = 1
                inteNeigh(listNodePrev(iNodeProj)) = 1
            end if
        end do

! ----- Add targeted nodes if they are inside projected original cell
        do iNodeTarg = 1, cellTargLine%nbNode
! --------- Current parametric coordinates of targeted node
            nodeProjPara = cellTargLine%coorNodePara(1:2, iNodeTarg)
            if (meshPairing%debug) then
                WRITE (6, *) "Project targeted nodes inside original cell: ", &
                    iNodeTarg, nodeProjPara(1:2)
                WRITE (6, *) " on cell ", cellProj%cellCode
            end if

! --------- Test
            call poinIsInsideOtherCell(meshPairing%pairTole, meshPairing%debug, &
                                       nodeProjPara, cellProj, &
                                       origCoorPara, pointIsInside, &
                                       errorInside)
            if (meshPairing%debug) then
                if (pointIsInside) then
                    WRITE (6, *) " => this node is inside original cell"
                else
                    WRITE (6, *) " => this node is NOT inside original cell"
                end if
            end if

            if (pointIsInside) then
                nbPoinInte = nbPoinInte+1
                poinInteTarg(:, nbPoinInte) = nodeProjPara
                poinInteOrig(:, nbPoinInte) = origCoorPara
                if (meshPairing%debug) then
                    WRITE (6, *) " nbPoinInte :", nbPoinInte
                    WRITE (6, *) " Coor. targ.:", nodeProjPara
                    WRITE (6, *) " Coor. orig.:", origCoorPara
                end if
            end if
            if (errorInside == ERR_CELL_DEGE) then
                iret = ERR_PAIR_MAST
                if (meshPairing%debug) then
                    WRITE (6, *) "Error during projection"
                end if
            end if
        end do
        if (meshPairing%debug) then
            WRITE (6, *) "Inter. - Détection de la position des noeuds projetés."
            WRITE (6, *) "     Neighbours after points intersection : ", inteNeigh
            WRITE (6, *) "     Nb pts intersection after points intersection : ", nbPoinInte
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! poinIsInsideOtherCell
!
! Detect if point is inside other cell
!
! In  projTole         : tolerance for projection
! In  poinCoorPara     : coordinates of point in parametric space
! In  cellGeom         : geometric properties of cell
! Out origCoorPara
! Out poinIsInside
! Out error
!
! --------------------------------------------------------------------------------------------------
    subroutine poinIsInsideOtherCell(projTole, debug, &
                                     poinCoorPara, cellGeom, &
                                     origCoorPara, poinIsInside, &
                                     error)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        real(kind=8), intent(in) :: projTole
        aster_logical, intent(in) :: debug
        type(CELL_GEOM), intent(in) :: cellGeom
        real(kind=8), intent(in) :: poinCoorPara(2)
        real(kind=8), intent(out) :: origCoorPara(2)
        aster_logical, intent(out) :: poinIsInside
        integer(kind=8), intent(out) :: error
! ----- Local
        character(len=8) :: cellCode
        real(kind=8) :: cellCoorPara(2, MT_NNOMAX3D)
        real(kind=8) :: v0(2), v1(2), v2(2), d00, d10, d11, m, u, v
        real(kind=8) :: d02, d12
!   ------------------------------------------------------------------------------------------------
!
        poinIsInside = ASTER_FALSE
        error = ERR_PAIR_NONE
        cellCode = cellGeom%cellCode
        cellCoorPara = cellGeom%coorNodePara(1:2, :)
        ASSERT(celLGeom%isSkin)
        ASSERT(cellGeom%isLinear)
        ASSERT(cellGeom%nbNode .le. MT_NNOMAX2D)
        origCoorPara = 0.d0

! ----- First detect with triangle

! ----- Vectorial basis for element
        v0 = cellCoorPara(:, 2)-cellCoorPara(:, 1)
        v1 = cellCoorPara(:, 3)-cellCoorPara(:, 1)
        d00 = v0(1)*v0(1)+v0(2)*v0(2)
        d10 = v0(1)*v1(1)+v0(2)*v1(2)
        d11 = v1(1)*v1(1)+v1(2)*v1(2)
        m = (d00*d11-d10*d10)
        if (debug) then
            WRITE (6, *) "Base vectorielle: ", v0, v1, m
        end if

! ----- Degenerated vectorial basis for element (colinear vectors) => exit
        if (abs(m) .le. projTole) then
            poinIsInside = ASTER_FALSE
            error = ERR_CELL_DEGE
            goto 99
        end if

! ----- Coordinates of point in element's basis
        v2 = poinCoorPara(:)-cellCoorPara(:, 1)
        d02 = v0(1)*v2(1)+v0(2)*v2(2)
        d12 = v1(1)*v2(1)+v1(2)*v2(2)
        if (debug) then
            WRITE (6, *) "Base vectorielle 2: ", v2
        end if

! ----- Point is in element => exit
        if (sqrt(v2(1)**2+v2(2)**2) .le. 0.d0+projTole) then
            poinIsInside = ASTER_TRUE
            if (cellCode .eq. 'TR3') then
                origCoorPara(1) = 0.d0
                origCoorPara(2) = 0.d0
            elseif (cellCode .eq. 'QU4') then
                origCoorPara(1) = -1.d0
                origCoorPara(2) = -1.d0
            else
                ASSERT(ASTER_FALSE)
            end if
            if (debug) then
                WRITE (6, *) "Dedans sans extension"
            end if
            goto 99
        end if

! ----- Extension with projTole
        u = 1/m*(d11*d02-d10*d12)
        v = 1/m*(d00*d12-d10*d02)
        if (debug) then
            WRITE (6, *) "Extension T3: ", u, v, projTole
        end if
        if (u .ge. (0.d0-projTole) .and. &
            v .ge. (0.d0-projTole) .and. &
            (u+v) .le. (1.d0+projTole)) then
            poinIsInside = ASTER_TRUE
            if (cellCode .eq. 'TR3') then
                origCoorPara(1) = 0.d0+u
                origCoorPara(2) = 0.d0+v
            elseif (cellCode .eq. 'QU4') then
                origCoorPara(1) = -1.d0+u*2+v*2
                origCoorPara(2) = -1.d0+v*2
            else
                ASSERT(ASTER_FALSE)
            end if
            if (debug) then
                WRITE (6, *) "Dedans avec extension"
            end if
            goto 99
        else
            poinIsInside = ASTER_FALSE
        end if

        if (cellCode .eq. 'QU4') then
! --------- Vectorial basis for element
            v0(:) = cellCoorPara(:, 3)-cellCoorPara(:, 1)
            v1(:) = cellCoorPara(:, 4)-cellCoorPara(:, 1)
            d00 = v0(1)*v0(1)+v0(2)*v0(2)
            d10 = v0(1)*v1(1)+v0(2)*v1(2)
            d11 = v1(1)*v1(1)+v1(2)*v1(2)
            m = (d00*d11-d10*d10)
            if (debug) then
                WRITE (6, *) "Base vectorielle Q4-1: ", v0, v1, m
            end if

! --------- Degenerated vectorial basis for element (colinear vectors) => exit
            if (abs(m) .le. projTole) then
                poinIsInside = ASTER_FALSE
                error = ERR_CELL_DEGE
                goto 99
            end if

! --------- Coordinates of point in element's basis
            v2(:) = poinCoorPara(:)-cellCoorPara(:, 1)
            d02 = v0(1)*v2(1)+v0(2)*v2(2)
            d12 = v1(1)*v2(1)+v1(2)*v2(2)
            if (debug) then
                WRITE (6, *) "Base vectorielle Q4-2: ", v2
            end if

! --------- Point is in element => exit
            if (sqrt(v2(1)**2+v2(2)**2) .le. 0.d0+projTole) then
                poinIsInside = ASTER_TRUE
                if (cellCode .eq. 'QU4') then
                    origCoorPara(1) = -1.d0
                    origCoorPara(2) = -1.d0
                end if
                if (debug) then
                    WRITE (6, *) "Dedans sans extension"
                end if
                goto 99
            end if

! --------- Extension with projTole
            u = 1/m*(d11*d02-d10*d12)
            v = 1/m*(d00*d12-d10*d02)
            if (debug) then
                WRITE (6, *) "Extension Q4: ", u, v, projTole
            end if
            if (u .ge. (0.d0-projTole) .and. &
                v .ge. (0.d0-projTole) .and. &
                (u+v) .le. (1.d0+projTole)) then
                poinIsInside = ASTER_TRUE
                if (cellCode .eq. 'QU4') then
                    origCoorPara(1) = -1.d0+u*2
                    origCoorPara(2) = -1.d0+v*2+u*2
                end if
                if (debug) then
                    WRITE (6, *) "Dedans avec extension"
                end if
                goto 99
            else
                poinIsInside = ASTER_FALSE
            end if
        end if
!
99      continue
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! inteCellSegm
!
! Compute intersection between segment and (linearized) cell
!
! In  meshPairing      : main datastructure for pairing
! In  coorSegm         : coordinates of segment
! In  cellLine         : general geometric properties of linearized cell
! IO  nbPoinInte       : number of intersection points
! IO  poinInte         : coordinates of intersection points
!
! --------------------------------------------------------------------------------------------------
    subroutine inteCellSegm(meshPairing, &
                            coorSegm, cellLine, &
                            nbPoinInte, poinInte)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        real(kind=8), intent(in) :: coorSegm(2, 2)
        type(CELL_GEOM), intent(in) :: cellLine
        integer(kind=8), intent(inout) :: nbPoinInte
        real(kind=8), intent(inout) :: poinInte(2, 2*MAX_NB_INTE)
! ----- Local
        integer(kind=8) :: nbNode, iNode
        real(kind=8) :: a, b, c, d
        real(kind=8) :: t1, t2, det, aux(2), norm
        real(kind=8) :: x1, y1, x2, y2
        integer(kind=8) :: listNodeNext(4)
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(cellLine%isLinear)
        nbNode = cellLine%nbNode

! ----- Set index of next nodes
        ASSERT(nbNode .le. 4)
        listNodeNext = 0
        if (cellLine%cellCode .eq. "SE2") then
            listNodeNext(1:2) = nodeNextSEG
        elseif (cellLine%cellCode .eq. "TR3") then
            listNodeNext(1:3) = nodeNextTRIA
        elseif (cellLine%cellCode .eq. "QU4") then
            listNodeNext(1:4) = nodeNextQUAD
        else
            ASSERT(ASTER_FALSE)
        end if

! ----- Coefficients for parametric equation of segment
        x1 = coorSegm(1, 1)
        y1 = coorSegm(2, 1)
        a = coorSegm(1, 2)-x1
        b = coorSegm(2, 2)-y1

        if (meshPairing%debug) then
            WRITE (6, *) " Intersection"
            WRITE (6, *) "   Segment 1: ", x1, y1
            WRITE (6, *) "    Parametric equation: ", a, b
        end if

! ----- Loop on edges of element
        do iNode = 1, nbNode
! --------- Current segment in cell
            x2 = cellLine%coorNodePara(1, iNode)
            y2 = cellLine%coorNodePara(2, iNode)

! --------- Coefficients for parametric equation of segment in cell
            c = cellLine%coorNodePara(1, listNodeNext(iNode))-x2
            d = cellLine%coorNodePara(2, listNodeNext(iNode))-y2

! --------- Compute intersection
            det = b*c-a*d
            if (meshPairing%debug) then
                WRITE (6, *) "   Segment : ", iNode, x2, y2
                WRITE (6, *) "    Parametric equation: ", c, d
            end if

            if (sqrt(det**2) .gt. meshPairing%pairTole) then
                t1 = 1/det*(d*(x1-x2)-c*(y1-y2))
                t2 = 1/det*(b*(x1-x2)-a*(y1-y2))
                aux(1) = (-t1*a-t2*c)-(x1-x2)
                aux(2) = (t1*b+t2*d)-(y1-y2)
                norm = sqrt(aux(1)**2+aux(2)**2)
            else
                t1 = -1.d0
                t2 = -1.d0
            end if

! --------- Test intersection
            if (t1 .lt. 1.d0+meshPairing%pairTole .and. &
                t1 .gt. 0.d0-meshPairing%pairTole .and. &
                t2 .lt. 1.d0+meshPairing%pairTole .and. &
                t2 .gt. 0.d0-meshPairing%pairTole) then
                nbPoinInte = nbPoinInte+1
                ASSERT(nbPoinInte .gt. 0)
                ASSERT(nbPoinInte .le. 2*MAX_NB_INTE)
                poinInte(1, nbPoinInte) = (t2*c+x2+t1*a+x1)/2.d0
                poinInte(2, nbPoinInte) = (t2*d+y2+t1*b+y1)/2.d0
                if (meshPairing%debug) then
                    WRITE (6, *) " -> intersection détectée: ", &
                        nbPoinInte, poinInte(:, nbPoinInte)
                end if
            end if
        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! addPoinOnEdge
!
! Compute intersection of edges for 3D case
!
! In  meshPairing      : main datastructure for pairing
! In  cellProj         : geometric properties of projected cell from slave cell
! In  nbNodeProj       : number of projected nodes
! In  cellOrigLine     : general geometric properties of linearized origin cell
! In  cellTargLine     : general geometric properties of linearized target cell
! Out nbPoinInte       : number of intersection points
! Out poinInteTarg     : coordinates of intersection points on target cell
! Out poinInteOrig     : coordinates of intersection points on origin cell
! IO  inteNeigh        : active cell neighbours for each node of cell
!
! --------------------------------------------------------------------------------------------------
    subroutine addPoinOnEdge(meshPairing, cellProj, nbNodeProj, &
                             cellOrigLine, cellTargLine, &
                             nbPoinInte, poinInteTarg, poinInteOrig, &
                             inteNeigh)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellProj
        integer(kind=8), intent(in) :: nbNodeProj
        type(CELL_GEOM), intent(in) :: cellOrigLine, cellTargLine
        integer(kind=8), intent(inout) :: nbPoinInte
        real(kind=8), intent(inout) :: poinInteTarg(2, 2*MAX_NB_INTE)
        real(kind=8), intent(inout) :: poinInteOrig(2, 2*MAX_NB_INTE)
        integer(kind=8), intent(inout) :: inteNeigh(MAX_NB_NEIGH)
! ----- Local
        real(kind=8) :: coorSegmProj(2, 2), t1, t2
        real(kind=8) :: coorSegmOrig(2, 2)
        integer(kind=8) :: nbPoinAdd, nbPoinInteAv
        integer(kind=8) :: iPoinAdd, listNodeNext(4), iNodeProj
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(nbNodeProj .le. 4)

        if (meshPairing%debug) then
            WRITE (6, *) "Intersection des mailles de peau - Compute intersection of edges."
        end if

! ----- Set index of next nodes
        listNodeNext = 0
        if (cellOrigLine%cellCode .eq. "SE2") then
            listNodeNext(1:2) = nodeNextSEG
        elseif (cellOrigLine%cellCode .eq. "TR3") then
            listNodeNext(1:3) = nodeNextTRIA
        elseif (cellOrigLine%cellCode .eq. "QU4") then
            listNodeNext(1:4) = nodeNextQUAD
        else
            ASSERT(ASTER_FALSE)
        end if

! ----- Intersection of edges
        do iNodeProj = 1, nbNodeProj

! --------- Coordinates of segment from projected cell (in target cell reference frame)
            coorSegmProj(1:2, 1) = cellProj%coorNodePara(1:2, iNodeProj)
            coorSegmProj(1:2, 2) = cellProj%coorNodePara(1:2, listNodeNext(iNodeProj))

! --------- Coordinates of segment from original cell (in original cell reference frame)
            coorSegmOrig(1:2, 1) = cellOrigLine%coorNodePara(1:2, iNodeProj)
            coorSegmOrig(1:2, 2) = cellOrigLine%coorNodePara(1:2, listNodeNext(iNodeProj))

            if (meshPairing%debug) then
                WRITE (6, *) "Intersection of edges: ", &
                    iNodeProj, coorSegmProj
                WRITE (6, *) " Intersection points before: ", &
                    nbPoinInte, poinInteTarg
            end if

! --------- Compute intersection between edge of master and projected slave cells
            nbPoinInteAv = nbPoinInte
            call inteCellSegm(meshPairing, &
                              coorSegmProj, cellTargLine, &
                              nbPoinInte, poinInteTarg)
            if (meshPairing%debug) then
                WRITE (6, *) " => intersection points: ", &
                    nbPoinInte, poinInteTarg
            end if

! --------- Number of intersection points to add
            nbPoinAdd = nbPoinInte-nbPoinInteAv
            if (nbPoinAdd .gt. 0) then
                inteNeigh(iNodeProj) = 1
                do iPoinAdd = 1, nbPoinAdd
                    t1 = 0.d0
                    t2 = 0.d0
                    if (abs(poinInteTarg(1, nbPoinInteAv+iPoinAdd)-coorSegmProj(1, 1)) .gt. &
                        meshPairing%pairTole) then
                        t1 = (coorSegmProj(1, 2)-coorSegmProj(1, 1))/ &
                             (poinInteTarg(1, nbPoinInteAv+iPoinAdd)-coorSegmProj(1, 1))
                        poinInteOrig(1, nbPoinInteAv+iPoinAdd) = &
                            (1.0/t1)*(coorSegmOrig(1, 2)-coorSegmOrig(1, 1))+coorSegmOrig(1, 1)
                    else
                        poinInteOrig(1, nbPoinInteAv+iPoinAdd) = &
                            coorSegmOrig(1, 1)
                    end if
                    if (abs(poinInteTarg(2, nbPoinInteAv+iPoinAdd)-coorSegmProj(2, 1)) .gt. &
                        meshPairing%pairTole) then
                        t2 = (coorSegmProj(2, 2)-coorSegmProj(2, 1))/ &
                             (poinInteTarg(2, nbPoinInteAv+iPoinAdd)-coorSegmProj(2, 1))
                        poinInteOrig(2, nbPoinInteAv+iPoinAdd) = &
                            (1.0/t2)*(coorSegmOrig(2, 2)-coorSegmOrig(2, 1))+coorSegmOrig(2, 1)
                        poinInteOrig(1, nbPoinInteAv+iPoinAdd) = &
                            (1.0/t2)*(coorSegmOrig(1, 2)-coorSegmOrig(1, 1))+coorSegmOrig(1, 1)
                    else
                        if (t1 .lt. meshPairing%pairTole) then
                            poinInteOrig(2, nbPoinInteAv+iPoinAdd) = &
                                coorSegmOrig(2, 1)
                        else
                            poinInteOrig(2, nbPoinInteAv+iPoinAdd) = &
                                (1.0/t1)*(coorSegmOrig(2, 2)-coorSegmOrig(2, 1))+coorSegmOrig(2, 1)
                        end if
                    end if
                end do
            end if
        end do
        if (meshPairing%debug) then
            WRITE (6, *) "Intersection des mailles de peau - Compute intersection of edges."
            WRITE (6, *) "     Neighbours after segments intersection : ", inteNeigh
            WRITE (6, *) "     Nb pts intersection after points intersection : ", nbPoinInte
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! intePoinSort
!
! Sort points of intersection
!
! In  meshPairing      : main datastructure for pairing
! In  nbPoinInteIn     : number of intersection points (input)
! In  poinInteTargIn   : intersection points on target cell (input)
! In  poinInteOrigIn   : intersection points on original cell (input)
! Out nbPoinInteOut    : number of intersection points (output)
! Out poinInteTargOut  : intersection points on target cell (output)
! Out poinInteOrigOut  : intersection points on original cell (output)
!
! --------------------------------------------------------------------------------------------------
    subroutine intePoinSort(meshPairing, &
                            nbPoinInteIn, poinInteTargIn, poinInteOrigIn, &
                            nbPoinInteOut, poinInteTargOut, poinInteOrigOut)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        integer(kind=8), intent(in) :: nbPoinInteIn
        real(kind=8), intent(in) :: poinInteTargIn(2, 2*MAX_NB_INTE)
        real(kind=8), intent(in) :: poinInteOrigIn(2, 2*MAX_NB_INTE)
        integer(kind=8), intent(out) :: nbPoinInteOut
        real(kind=8), intent(out) :: poinInteTargOut(2, MAX_NB_INTE)
        real(kind=8), intent(out) :: poinInteOrigOut(2, MAX_NB_INTE)
! ----- Local
        real(kind=8) :: poinInteSort1(2, 2*MAX_NB_INTE), poinInteSort2(2, 2*MAX_NB_INTE)
        real(kind=8) :: angle(2*MAX_NB_INTE)
        real(kind=8) :: v(2), norm, bary(2)
        integer(kind=8) :: iPoinInte, angle_sorted(2*MAX_NB_INTE), listPoinNext(2*MAX_NB_INTE)
!   ------------------------------------------------------------------------------------------------
!
        bary = 0.d0
        v = 0.d0
        nbPoinInteOut = 0
        poinInteSort1 = 0.d0
        poinInteSort2 = 0.d0
        poinInteTargOut = 0.d0
        poinInteOrigOut = 0.d0

! ----- Set index of next points
        do iPoinInte = 2, nbPoinInteIn
            listPoinNext(iPoinInte-1) = iPoinInte
        end do
        listPoinNext(nbPoinInteIn) = 1

        if (meshPairing%spaceDime .eq. 3) then
! --------- Coordinates of barycenter
            do iPoinInte = 1, nbPoinInteIn
                bary(:) = bary(:)+poinInteTargIn(:, iPoinInte)/real(nbPoinInteIn)
            end do

! --------- Compute angles
            do iPoinInte = 1, nbPoinInteIn
                v(:) = poinInteTargIn(:, iPoinInte)-bary(:)
                angle(iPoinInte) = atan2(v(1), v(2))
            end do

! --------- Sort angles
            call ordr8(angle, nbPoinInteIn, angle_sorted)

! --------- Sort
            nbPoinInteOut = 0
            do iPoinInte = 1, nbPoinInteIn
                norm = sqrt((angle(angle_sorted(iPoinInte))- &
                             angle(angle_sorted(listPoinNext(iPoinInte))))**2)
                if (norm .gt. 10*meshPairing%pairTole) then
                    nbPoinInteOut = nbPoinInteOut+1
                    poinInteSort1(1:2, nbPoinInteOut) = poinInteTargIn(1:2, angle_sorted(iPoinInte))
                    poinInteSort2(1:2, nbPoinInteOut) = poinInteOrigIn(1:2, angle_sorted(iPoinInte))
                end if
            end do

        elseif (meshPairing%spaceDime .eq. 2) then
            poinInteSort1(1, 1) = poinInteTargIn(1, 1)
            poinInteSort1(1, 2) = poinInteTargIn(1, 1)
            poinInteSort2(1, 1) = poinInteOrigIn(1, 1)
            poinInteSort2(1, 2) = poinInteOrigIn(1, 1)

            do iPoinInte = 2, nbPoinInteIn
                if (poinInteTargIn(1, iPoinInte) .le. poinInteSort1(1, 1) .and. &
                    poinInteTargIn(1, iPoinInte) .ge. (-1.d0)) then
                    poinInteSort1(1, 1) = poinInteTargIn(1, iPoinInte)
                    poinInteSort2(1, 1) = poinInteOrigIn(1, iPoinInte)

                elseif (poinInteTargIn(1, iPoinInte) .ge. poinInteSort1(1, 2) .and. &
                        poinInteTargIn(1, iPoinInte) .le. (1.d0)) then
                    poinInteSort1(1, 2) = poinInteTargIn(1, iPoinInte)
                    poinInteSort2(1, 2) = poinInteOrigIn(1, iPoinInte)

                end if
            end do
            nbPoinInteOut = 2

        else
            ASSERT(ASTER_FALSE)
        end if

! ----- Copy
        if (nbPoinInteOut .le. MAX_NB_INTE) then
            do iPoinInte = 1, nbPoinInteOut
                poinInteTargOut(1, iPoinInte) = poinInteSort1(1, iPoinInte)
                poinInteOrigOut(1, iPoinInte) = poinInteSort2(1, iPoinInte)
                if (meshPairing%spaceDime == 3) then
                    poinInteTargOut(2, iPoinInte) = poinInteSort1(2, iPoinInte)
                    poinInteOrigOut(2, iPoinInte) = poinInteSort2(2, iPoinInte)
                end if
            end do
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! intePoinInCell
!
! Check if intersection points are in cell and adjust them with tolerance
!
! In  meshPairing   : main datastructure for pairing
! In  cellGeom      : general geometric properties of cell
! In  nbPoinInte    : number of intersection points
! In  poinInteIn    : list of intersection points
! Out poinInteOut   : list of intersection points after adjustements
!
! --------------------------------------------------------------------------------------------------
    subroutine intePoinInCell(meshPairing, cellGeom, &
                              nbPoinInte, poinInteIn, poinInteOut)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellGeom
        integer(kind=8), intent(in) :: nbPoinInte
        real(kind=8), intent(in) :: poinInteIn(2, MAX_NB_INTE)
        real(kind=8), intent(out) :: poinInteOut(2, MAX_NB_INTE)
! ----- Local
        integer(kind=8) :: iPoinInte
        aster_logical :: pointIsInside
!   ------------------------------------------------------------------------------------------------
!
        poinInteOut = 0.d0
        do iPoinInte = 1, nbPoinInte
            poinInteOut(:, iPoinInte) = poinInteIn(:, iPoinInte)

!---------- Adjust point inside element
            call cellPoinAdjust(cellGeom, meshPairing%pairTole, poinInteOut(:, iPoinInte))

! --------- Test if point is inside element
            pointIsInside = &
                cellPoinInside(cellGeom, meshPairing%pairTole, poinInteOut(:, iPoinInte))
            ASSERT(pointIsInside)

        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! intePoinInCellSH
!
! Same as intePoinInCell for Sutherland-Hodgman, but a point which is not inside cell does not
! abort: it is reported (projection problem), the pair is then rejected with a warning
!
! In  meshPairing   : main datastructure for pairing
! In  cellGeom      : general geometric properties of cell
! In  nbPoinInte    : number of intersection points
! In  poinInteIn    : list of intersection points
! Out poinInteOut   : list of intersection points after adjustements
! Out isOk          : all points are inside cell
!
! --------------------------------------------------------------------------------------------------
    subroutine intePoinInCellSH(meshPairing, cellGeom, &
                                nbPoinInte, poinInteIn, poinInteOut, isOk)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellGeom
        integer(kind=8), intent(in) :: nbPoinInte
        real(kind=8), intent(in) :: poinInteIn(2, MAX_NB_INTE)
        real(kind=8), intent(out) :: poinInteOut(2, MAX_NB_INTE)
        aster_logical, intent(out) :: isOk
! ----- Local
        integer(kind=8) :: iPoinInte
        aster_logical :: pointIsInside
!   ------------------------------------------------------------------------------------------------
!
        poinInteOut = 0.d0
        isOk = ASTER_TRUE
        do iPoinInte = 1, nbPoinInte
            poinInteOut(:, iPoinInte) = poinInteIn(:, iPoinInte)
            call cellPoinAdjust(cellGeom, meshPairing%pairTole, poinInteOut(:, iPoinInte))
            pointIsInside = &
                cellPoinInside(cellGeom, meshPairing%pairTole, poinInteOut(:, iPoinInte))
            if (.not. pointIsInside) then
                isOk = ASTER_FALSE
            end if
        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! intePoinSortSH
!
! Sort points of intersection given by Sutherland-Hodgman. The result is the same as intePoinSort
! (angular sort) except when this sort is wrong: angular sort is only valid for a polygon which is
! star-shaped around its barycenter. The area of the sorted polygon is compared to the area of the
! polygon in the order given by Sutherland-Hodgman (always right); if they are different, the
! order of Sutherland-Hodgman is used (reversed, because angular sort gives the opposite
! orientation), without consecutive duplicated points.
!
! In  meshPairing      : main datastructure for pairing
! In  nbPoinInteIn     : number of intersection points (input)
! In  poinInteTargIn   : intersection points on target cell (input)
! In  poinInteOrigIn   : intersection points on original cell (input)
! Out nbPoinInteOut    : number of intersection points (output)
! Out poinInteTargOut  : intersection points on target cell (output)
! Out poinInteOrigOut  : intersection points on original cell (output)
!
! --------------------------------------------------------------------------------------------------
    subroutine intePoinSortSH(meshPairing, &
                              nbPoinInteIn, poinInteTargIn, poinInteOrigIn, &
                              nbPoinInteOut, poinInteTargOut, poinInteOrigOut)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        integer(kind=8), intent(in) :: nbPoinInteIn
        real(kind=8), intent(in) :: poinInteTargIn(2, 2*MAX_NB_INTE)
        real(kind=8), intent(in) :: poinInteOrigIn(2, 2*MAX_NB_INTE)
        integer(kind=8), intent(out) :: nbPoinInteOut
        real(kind=8), intent(out) :: poinInteTargOut(2, MAX_NB_INTE)
        real(kind=8), intent(out) :: poinInteOrigOut(2, MAX_NB_INTE)
! ----- Local
        real(kind=8), parameter :: sortTole = 1.d-6
        integer(kind=8) :: iPoinInte, iLast, nbKeep, listKeep(2*MAX_NB_INTE)
        real(kind=8) :: areaIn, areaOut, dist2, tole2
!   ------------------------------------------------------------------------------------------------
!
        call intePoinSort(meshPairing, &
                          nbPoinInteIn, poinInteTargIn, poinInteOrigIn, &
                          nbPoinInteOut, poinInteTargOut, poinInteOrigOut)
        if (nbPoinInteOut .gt. MAX_NB_INTE) goto 99

! ----- Check angular sort with areas
        call intePolyArea(nbPoinInteIn, poinInteTargIn, areaIn)
        call intePolyArea(nbPoinInteOut, poinInteTargOut, areaOut)
        if (abs(areaIn-areaOut) .gt. sortTole*max(areaIn, areaOut)) then
            if (meshPairing%debug) then
                WRITE (6, *) "     Angular sort is wrong (not star-shaped): ", areaIn, areaOut
            end if
! --------- Order of Sutherland-Hodgman (reversed), without consecutive duplicated points
            tole2 = meshPairing%pairTole**2
            nbKeep = 0
            iLast = 0
            do iPoinInte = nbPoinInteIn, 1, -1
                if (iLast .ne. 0) then
                    dist2 = (poinInteTargIn(1, iPoinInte)-poinInteTargIn(1, iLast))**2+ &
                            (poinInteTargIn(2, iPoinInte)-poinInteTargIn(2, iLast))**2
                    if (dist2 .le. tole2) cycle
                end if
                nbKeep = nbKeep+1
                listKeep(nbKeep) = iPoinInte
                iLast = iPoinInte
            end do
            if (nbKeep .gt. 1) then
                dist2 = (poinInteTargIn(1, listKeep(1))-poinInteTargIn(1, listKeep(nbKeep)))**2+ &
                        (poinInteTargIn(2, listKeep(1))-poinInteTargIn(2, listKeep(nbKeep)))**2
                if (dist2 .le. tole2) nbKeep = nbKeep-1
            end if
            nbPoinInteOut = nbKeep
            if (nbPoinInteOut .le. MAX_NB_INTE) then
                poinInteTargOut = 0.d0
                poinInteOrigOut = 0.d0
                do iPoinInte = 1, nbKeep
                    poinInteTargOut(:, iPoinInte) = poinInteTargIn(:, listKeep(iPoinInte))
                    poinInteOrigOut(:, iPoinInte) = poinInteOrigIn(:, listKeep(iPoinInte))
                end do
            end if
        end if

99      continue
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! intePolyArea
!
! Area of a polygon (points in order)
!
! In  nbPoin           : number of points
! In  poin             : coordinates of points
! Out area             : area
!
! --------------------------------------------------------------------------------------------------
    subroutine intePolyArea(nbPoin, poin, area)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: nbPoin
        real(kind=8), intent(in) :: poin(2, *)
        real(kind=8), intent(out) :: area
! ----- Local
        integer(kind=8) :: iPoin, iNext
!   ------------------------------------------------------------------------------------------------
!
        area = 0.d0
        do iPoin = 1, nbPoin
            iNext = iPoin+1
            if (iPoin .eq. nbPoin) iNext = 1
            area = area+poin(1, iPoin)*poin(2, iNext)-poin(1, iNext)*poin(2, iPoin)
        end do
        area = 0.5d0*abs(area)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! inteCellArea
!
! Compute area of intersection
!
! In  spaceDime        : dimension of space (2 or 3)
! In  nbPoinInte       : number of intersection points
! In  poinInte         : list of intersection points
! Out inteArea         : area of intersection
!
! --------------------------------------------------------------------------------------------------
    subroutine inteCellArea(spaceDime, nbPoinInte, poinInte, &
                            inteArea)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: spaceDime, nbPoinInte
        real(kind=8), intent(in) :: poinInte(2, MAX_NB_INTE)
        real(kind=8), intent(out) :: inteArea
! ----- Local
        integer(kind=8) :: listPoinNext(MAX_NB_INTE), iPoinInte
!   ------------------------------------------------------------------------------------------------
!
        inteArea = 0.d0
        ASSERT(nbPoinInte .gt. 0)

! ----- Set index of next points
        if (spaceDime .eq. 3) then
            do iPoinInte = 2, nbPoinInte
                listPoinNext(iPoinInte-1) = iPoinInte
            end do
            listPoinNext(nbPoinInte) = 1
        end if

! ----- Compute area
        if ((nbPoinInte .gt. 2 .and. spaceDime .eq. 3) .or. &
            (nbPoinInte .ge. 2 .and. spaceDime .eq. 2)) then
            if (spaceDime .eq. 3) then
                do iPoinInte = 1, nbPoinInte
                    inteArea = inteArea+ &
                               poinInte(1, iPoinInte)* &
                               poinInte(2, listPoinNext(iPoinInte))- &
                               poinInte(1, listPoinNext(iPoinInte))* &
                               poinInte(2, iPoinInte)
                end do
                inteArea = 1.d0/2.d0*inteArea
                inteArea = sqrt(inteArea**2)
            elseif (spaceDime .eq. 2) then
                inteArea = sqrt((poinInte(1, 2)-poinInte(1, 1))**2)
            else
                ASSERT(ASTER_FALSE)
            end if
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! intePoinCoor
!
! Compute coordinates of points in real space
!
! In  cellGeom         : general geometric properties of cell
! In  nbPoinInte       : number of intersection points
! In  poinInte         : list of intersection points (parametric space of cellGeom)
! Out poinInteReal     : list of intersection points after transformation (global space)
!
! --------------------------------------------------------------------------------------------------
    subroutine intePoinCoor(cellGeom, nbPoinInte, poinInte, poinInteReal)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(CELL_GEOM), intent(in) :: cellGeom
        integer(kind=8), intent(in) :: nbPoinInte
        real(kind=8), intent(in) :: poinInte(2, MAX_NB_INTE)
        real(kind=8), intent(out) :: poinInteReal(3, MAX_NB_INTE)
! ----- Local
        integer(kind=8) :: iPoinInte
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(nbPoinInte .le. MAX_NB_INTE)
        poinInteReal = 0.d0
        do iPoinInte = 1, nbPoinInte
            call cellPoinParaToGlob(cellGeom, &
                                    poinInte(:, iPoinInte), poinInteReal(:, iPoinInte))
        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! quadPoinCoor
!
! Compute coordinates of quadrature points in real space
!
! In  cellGeom         : general geometric properties of cell
! In  nbPoinQuad       : number of quadrature points
! In  quadPoinSlav     : list of quadrature points (parametric space of cellGeom)
! Out quadPoinReal     : list of quadrature points after transformation (global space)
!
! --------------------------------------------------------------------------------------------------
    subroutine quadPoinCoor(cellSlav, nbPoinQuad, quadPoinSlav, quadPoinReal)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(CELL_GEOM), intent(in) :: cellSlav
        integer(kind=8), intent(in) :: nbPoinQuad
        real(kind=8), intent(in) :: quadPoinSlav(2, MAX_NB_QUAD)
        real(kind=8), intent(out) :: quadPoinReal(3, MAX_NB_QUAD)
! ----- Local
        integer(kind=8) :: iPoinQuad
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(nbPoinQuad .le. MAX_NB_QUAD)
        quadPoinReal = 0.d0
        do iPoinQuad = 1, nbPoinQuad
            call cellPoinParaToGlob(cellSlav, &
                                    quadPoinSlav(:, iPoinQuad), quadPoinReal(:, iPoinQuad))
        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! addPoinInte3DSH
!
! Compute intersection in parametric master space and return points coordinates in slave space
!    - For 3D case with Sutherland-Hodgman algorithm
!    - Projected cell (cellProj) and clip polygon (poinClip) are in the same space: parametric
!      space of target cell or auxiliary plane (isPlane)
!
! In  meshPairing      : main datastructure for pairing
! In  isPlane          : projection on auxiliary plane
! In  cellProj         : geometric properties of projected cell from slave cell
! In  nbNodeProj       : number of projected nodes
! In  cellOrigLine     : geometric properties of cell to project (linearized)
! In  cellTargLine     : geometric properties of cell where to project (linearized)
! In  poinClip         : nodes of target cell in the space of projected cell (clip polygon)
! Out nbPoinInte       : number of intersection points
! Out poinInteTarg     : coordinates of intersection points in target cell
! Out poinInteOrig     : coordinates of intersection points in original cell
! Out iret             : return code (ERR_PAIR_PROJ if projection of a point failed)
!
! --------------------------------------------------------------------------------------------------
    subroutine addPoinInte3DSH(meshPairing, isPlane, cellProj, nbNodeProj, &
                               cellOrigLine, cellTargLine, poinClip, &
                               nbPoinInte, poinInteTarg, poinInteOrig, iret)
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        aster_logical, intent(in) :: isPlane
        type(CELL_GEOM), intent(in) :: cellProj
        integer(kind=8), intent(in) :: nbNodeProj
        type(CELL_GEOM), intent(in) :: cellOrigLine, cellTargLine
        real(kind=8), intent(in) :: poinClip(2, 4)
        integer(kind=8), intent(out) :: nbPoinInte
        real(kind=8), intent(out) :: poinInteTarg(2, 2*MAX_NB_INTE), poinInteOrig(2, 2*MAX_NB_INTE)
        integer(kind=8), intent(out) :: iret
! ----- Local
        aster_logical :: isDisjoint
        integer(kind=8) :: nbNodeTarg
        !
        iret = ERR_PAIR_NONE
        nbPoinInte = 0
        poinInteTarg = 0.d0
        poinInteOrig = 0.d0
        nbNodeTarg = cellTargLine%nbNode
        ASSERT(nbNodeTarg .le. 4)

        ! Quick rejection: boxes of projected cell and target cell are apart
        call polyBoxDisjoint(cellProj%coorNodePara(1:2, :), nbNodeProj, &
                             poinClip, nbNodeTarg, &
                             meshPairing%pairTole, isDisjoint)
        if (isDisjoint) goto 99

        ! Compute polygon intersection in the master plane
        call polygonIntersectionSH(cellProj%coorNodePara(1:2, :), nbNodeProj, &
                                   poinClip, nbNodeTarg, &
                                   poinInteTarg, nbPoinInte)
        ! Compute the intersection in the slave plane
        if (nbPoinInte .gt. 0) then
            call computeIntePtsOrigCell(cellOrigLine, nbPoinInte, poinInteOrig, poinInteTarg, &
                                        cellProj, meshPairing, cellTargLine, isPlane, iret)
        end if
99      continue
    end subroutine addPoinInte3DSH
! --------------------------------------------------------------------------------------------------
!
! polyBoxDisjoint
!
! Check if boxes of two polygons are apart (more than a tolerance): intersection is empty
!
! In  poly1, n1        : first polygon
! In  poly2, n2        : second polygon
! In  tole             : tolerance
! Out isDisjoint       : boxes are apart
!
! --------------------------------------------------------------------------------------------------
    subroutine polyBoxDisjoint(poly1, n1, poly2, n2, tole, isDisjoint)
! ----- Parameters
        integer(kind=8), intent(in) :: n1, n2
        real(kind=8), intent(in) :: poly1(2, n1), poly2(2, n2), tole
        aster_logical, intent(out) :: isDisjoint
! ----- Local
        integer(kind=8) :: iDime
        real(kind=8) :: mini1, maxi1, mini2, maxi2
        !
        isDisjoint = ASTER_FALSE
        do iDime = 1, 2
            mini1 = minval(poly1(iDime, 1:n1))
            maxi1 = maxval(poly1(iDime, 1:n1))
            mini2 = minval(poly2(iDime, 1:n2))
            maxi2 = maxval(poly2(iDime, 1:n2))
            if (maxi1 .lt. mini2-tole .or. mini1 .gt. maxi2+tole) then
                isDisjoint = ASTER_TRUE
            end if
        end do
    end subroutine polyBoxDisjoint
! --------------------------------------------------------------------------------------------------
!
! polygonIntersectionSH
!
! Compute intersection between two convex polygons using Sutherland-Hodgman algorithm
!
! In  polygon1          : nodes of the first polygon (subject)
! In  n1                : number of nodes of the first polygon
! In  polygon2          : nodes of the second polygon (clip)
! In  n2                : number of nodes of the second polygon
! Out  intersection     : nodes of the intersection (output)
! Out  ninter           : number of nodes of the intersection
! --------------------------------------------------------------------------------------------------
    subroutine polygonIntersectionSH(polygon1, n1, polygon2, n2, intersection, ninter)
! ----- Parameters
        integer(kind=8), intent(in) :: n1, n2
        real(kind=8), intent(in) :: polygon1(2, n1), polygon2(2, n2)
        integer(kind=8), intent(out) :: ninter
        real(kind=8), intent(out) :: intersection(2, 2*MAX_NB_INTE)
        !
        call sutherlandHodgmanClip(polygon1, n1, polygon2, n2, intersection, ninter)
    end subroutine polygonIntersectionSH
! --------------------------------------------------------------------------------------------------
!
! sutherlandHodgmanClip
!
! Compute intersection between two convex polygons using Sutherland-Hodgman algorithm
!
! In  cellA             : nodes of the first polygon (subject)
! In  nA                : number of nodes of the first polygon
! In  cellB             : nodes of the second polygon (clip)
! In  nB                : number of nodes of the second polygon
! Out  intePts          : nodes of the intersection (output)
! Out  nintePts         : number of nodes of the intersection
! --------------------------------------------------------------------------------------------------
    subroutine sutherlandHodgmanClip(cellA, nA, cellB, nB, intePts, nintePts)
! ----- Parameters
        integer(kind=8), intent(in) :: nA, nB
        real(kind=8), intent(in) :: cellA(2, nA), cellB(2, nB)
        real(kind=8), intent(out) :: intePts(2, 2*MAX_NB_INTE)
        integer(kind=8), intent(out) :: nintePts
! ----- Local
        real(kind=8) :: inputPts(2, 2*MAX_NB_INTE), edgePt1(2), edgePt2(2)
        real(kind=8) :: S(2), E(2), intersection(2)
        integer(kind=8) :: i, j, ninput
        aster_logical :: inside_S, inside_E
        !
        intePts(:, 1:nA) = cellA(:, 1:nA)
        nintePts = nA

        do i = 1, nB
            edgePt2(:) = cellB(:, i)
            if (i .eq. 1) then
                edgePt1(:) = cellB(:, nB)
            else
                edgePt1(:) = cellB(:, i-1)
            end if

            ninput = nintePts

            inputPts(:, 1:ninput) = intePts(:, 1:ninput)

            nintePts = 0
            if (ninput == 0) exit

            S = inputPts(:, ninput)
            call isInside(S, edgePt1, edgePt2, inside_S)

            do j = 1, ninput
                E = inputPts(:, j)
                call isInside(E, edgePt1, edgePt2, inside_E)
                if (inside_E) then
                    if (.not. inside_S) then
                        call computeIntersectionPoint3D(S, E, edgePt1, edgePt2, intersection)
                        ASSERT(nintePts .lt. 2*MAX_NB_INTE)
                        nintePts = nintePts+1
                        intePts(:, nintePts) = intersection
                    end if
                    ASSERT(nintePts .lt. 2*MAX_NB_INTE)
                    nintePts = nintePts+1
                    intePts(:, nintePts) = E
                else if (inside_S) then
                    call computeIntersectionPoint3D(S, E, edgePt1, edgePt2, intersection)
                    ASSERT(nintePts .lt. 2*MAX_NB_INTE)
                    nintePts = nintePts+1
                    intePts(:, nintePts) = intersection
                end if
                S = E
                inside_S = inside_E
            end do
        end do
    end subroutine sutherlandHodgmanClip
! --------------------------------------------------------------------------------------------------
!
! isInside
!
!   Check if a point is inside a polygone, given one oriented edge
!
! In  point                    : point to test
! In  edgePt1                  : first point of the edge
! In  edgePt2                  : second point of the edge
! Out  inside                  : boolean, if True then the point is inside
! --------------------------------------------------------------------------------------------------
    subroutine isInside(point, edgePt1, edgePt2, inside)
! ----- Parameters
        real(kind=8), intent(in) :: point(2), edgePt1(2), edgePt2(2)
        aster_logical, intent(out) :: inside
! ----- Local
        real(kind=8) cross_product
        !
        cross_product = (edgePt2(1)-edgePt1(1))*(point(2)-edgePt1(2))- &
                        (edgePt2(2)-edgePt1(2))*(point(1)-edgePt1(1))
        inside = cross_product > 0.0
    end subroutine isInside
! --------------------------------------------------------------------------------------------------
!
! computeIntersectionPoint3D
!
!   Compute the intersection point between two lines
!
! In  point1                    : init point of the first line
! In  point2                    : end point of the first line
! In  edgePt1                   : init poinr of the second line
! In  edgePt2                   : end point of the second line
! Out  intersection             : intersection point of the two lines
!
! --------------------------------------------------------------------------------------------------
    subroutine computeIntersectionPoint3D(point1, point2, edgePt1, edgePt2, intersection)
! ----- Parameters
        real(kind=8), intent(in) :: point1(2), point2(2), edgePt1(2), edgePt2(2)
        real(kind=8), intent(out) :: intersection(2)
! ----- Local
        real(kind=8) :: dcx, dcy, dpx, dpy
        real(kind=8) :: denom_t, num_t, t

        ! Compute the direction vectors
        dcx = edgePt1(1)-edgePt2(1)
        dcy = edgePt1(2)-edgePt2(2)

        ! Direction vector for the 'point' segment, consistent with the final formula
        dpx = point2(1)-point1(1)
        dpy = point2(2)-point1(2)

        ! Check that the lines are not parallel
        denom_t = dcy*dpx-dcx*dpy
        if (abs(denom_t) < 1.0d-12) then
            ! Lines are parallel (degenerate case): keep first point
            t = 0.d0
        else
            num_t = (edgePt1(1)-point1(1))*dcy-(edgePt1(2)-point1(2))*dcx
            t = num_t/denom_t
        end if

        ! Clamp the value to stay on the segment
        t = min(max(t, 0.d0), 1.d0)

        ! Compute the final intersection point
        intersection(:) = point1(:)+t*(point2(:)-point1(:))

    end subroutine computeIntersectionPoint3D
! --------------------------------------------------------------------------------------------------
!
! computeIntePtsOrigCell
!
!   Compute coordinates of the intersection points in the slave cell (origin)
!
! In  cellOrigLine              : geometric properties of cell to project (linearized)
! In  nbPoinInte                : number of intersection points
! In  cellProj                  : geometric properties of projected cell from slave cell
! In  meshPairing               : main datastructure for pairing
! In  cellTargLine              : geometric properties of cell where to project (linearized)
! In  poinInteTarg              : coordinates of intersection points in target cell
! In  isPlane                   : projection on auxiliary plane (coordinates of cellProj and
!                                 poinInteTarg are in this plane, not in parametric space)
! Out poinInteOrig              : coordinates of intersection points in original cell
! Out iret                      : return code (ERR_PAIR_PROJ if projection of a point failed)
!
! --------------------------------------------------------------------------------------------------
    subroutine computeIntePtsOrigCell(cellOrigLine, nbPoinInte, poinInteOrig, &
                                      poinInteTarg, cellProj, meshPairing, cellTargLine, &
                                      isPlane, iret)
! ----- Parameters
        type(CELL_GEOM), intent(in) :: cellOrigLine, cellProj, cellTargLine
        integer(kind=8), intent(in) :: nbPoinInte
        real(kind=8), intent(out) :: poinInteOrig(2, 2*MAX_NB_INTE)
        real(kind=8), intent(in) :: poinInteTarg(2, 2*MAX_NB_INTE)
        type(MESH_PAIRING), intent(in) :: meshPairing
        aster_logical, intent(in) :: isPlane
        integer(kind=8), intent(out) :: iret
! ----- Local
        real(kind=8) :: lambda_tria(3)
        real(kind=8) :: lambda_quad(4)
        integer(kind=8) :: iPtInte
        real(kind=8) :: normOrig(3)
        type(MESH_PROJ_PARA) :: projPara
        real(kind=8) :: poinInteGlob(3)
        aster_logical :: isOnEdge, hasNormal, isInverseOk
        !
        iret = ERR_PAIR_NONE
        poinInteOrig = 0.d0
        hasNormal = ASTER_FALSE
        if (cellOrigLine%cellCode .eq. "TR3") then
            do iPtInte = 1, nbPoinInte
                ! Compute barycentric coordinates
                call computeBarycentricCoordsTRIA(cellProj%coorNodePara(1:2, 1), &
                                                  cellProj%coorNodePara(1:2, 2), &
                                                  cellProj%coorNodePara(1:2, 3), &
                                                  poinInteTarg(1:2, iPtInte), &
                                                  lambda_tria)
                ! Degenerated projected cell
                if (lambda_tria(1) .lt. 0.d0) then
                    iret = ERR_PAIR_PROJ
                    exit
                end if
                ! Compute the coordinates of the point
                poinInteOrig(1:2, iPtInte) = lambda_tria(1)*cellOrigLine%coorNodePara(1:2, 1)+ &
                                             lambda_tria(2)*cellOrigLine%coorNodePara(1:2, 2)+ &
                                             lambda_tria(3)*cellOrigLine%coorNodePara(1:2, 3)
            end do
        elseif (cellOrigLine%cellCode .eq. "QU4") then
            do iPtInte = 1, nbPoinInte
                call computeBaryCoordsIfOnEdgeQUAD(cellProj%coorNodePara(1:2, 1), &
                                                   cellProj%coorNodePara(1:2, 2), &
                                                   cellProj%coorNodePara(1:2, 3), &
                                                   cellProj%coorNodePara(1:2, 4), &
                                                   poinInteTarg(1:2, iPtInte), &
                                                   lambda_quad, isOnEdge)
                if (isOnEdge) then
                    poinInteOrig(1:2, iPtInte) = lambda_quad(1)*cellOrigLine%coorNodePara(1:2, 1)+ &
                                                 lambda_quad(2)*cellOrigLine%coorNodePara(1:2, 2)+ &
                                                 lambda_quad(3)*cellOrigLine%coorNodePara(1:2, 3)+ &
                                                 lambda_quad(4)*cellOrigLine%coorNodePara(1:2, 4)
                else if (isPlane) then
                    ! ----- Inside projected cell, in the plane: inverse of its bilinear map
                    call quadInvBilinear2D(cellProj%coorNodePara(1:2, 1:4), &
                                           poinInteTarg(1:2, iPtInte), &
                                           poinInteOrig(1:2, iPtInte), isInverseOk)
                    if (.not. isInverseOk) then
                        iret = ERR_PAIR_PROJ
                        exit
                    end if
                else
                    call cellPoinParaToGlob(cellTargLine, poinInteTarg(1:2, iPtInte), poinInteGlob)
                    ! ----- Normal of origin cell does not depend on the point: computed once
                    if (.not. hasNormal) then
                        call cellCompNormAtBary(meshPairing%spaceDime, cellOrigLine, normOrig)
                        hasNormal = ASTER_TRUE
                    end if
                    ! ----- Set parameters of Newton algorithm for projection
                    projPara%debug = ASTER_FALSE
                    projPara%newtIterMaxi = 75
                    projPara%newtTole = meshPairing%pairTole
                    ! ----- Prepare object for projection on target cell
                    projPara%spaceDime = meshPairing%spaceDime
                    projPara%coorPoinGlob = poinInteGlob
                    projPara%projVect = normOrig
                    ! ----- Projection by given vector
                    call poinProjByVect(projPara, cellOrigLine)
                    if (projPara%errorCode .ne. 0) then
                        iret = ERR_PAIR_PROJ
                        exit
                    end if
                    poinInteOrig(1:2, iPtInte) = projPara%coorProjPara
                end if
            end do
        else
            ASSERT(ASTER_FALSE)
        end if

    end subroutine computeIntePtsOrigCell
! --------------------------------------------------------------------------------------------------
!
! quadInvBilinear2D
!
! Inverse of the bilinear map of a quadrangle in 2D: parametric coordinates (in [-1, 1]) of a point
!
! In  coorQuad         : coordinates of the 4 nodes of quadrangle
! In  coorPoin         : coordinates of the point
! Out coorPara         : parametric coordinates of the point
! Out isOk             : inverse has been found
!
! --------------------------------------------------------------------------------------------------
    subroutine quadInvBilinear2D(coorQuad, coorPoin, coorPara, isOk)
! ----- Parameters
        real(kind=8), intent(in) :: coorQuad(2, 4), coorPoin(2)
        real(kind=8), intent(out) :: coorPara(2)
        aster_logical, intent(out) :: isOk
! ----- Local
        integer(kind=8) :: iter, iNode
        real(kind=8) :: ksi, eta, shapeFunc(4), dShapeKsi(4), dShapeEta(4)
        real(kind=8) :: pos(2), jac(2, 2), det, res(2), dPara(2)
        !
        coorPara = 0.d0
        isOk = ASTER_FALSE
        do iter = 1, 20
            ksi = coorPara(1)
            eta = coorPara(2)
            shapeFunc(1) = (1.d0-ksi)*(1.d0-eta)/4.d0
            shapeFunc(2) = (1.d0+ksi)*(1.d0-eta)/4.d0
            shapeFunc(3) = (1.d0+ksi)*(1.d0+eta)/4.d0
            shapeFunc(4) = (1.d0-ksi)*(1.d0+eta)/4.d0
            dShapeKsi(1) = -(1.d0-eta)/4.d0
            dShapeKsi(2) = (1.d0-eta)/4.d0
            dShapeKsi(3) = (1.d0+eta)/4.d0
            dShapeKsi(4) = -(1.d0+eta)/4.d0
            dShapeEta(1) = -(1.d0-ksi)/4.d0
            dShapeEta(2) = -(1.d0+ksi)/4.d0
            dShapeEta(3) = (1.d0+ksi)/4.d0
            dShapeEta(4) = (1.d0-ksi)/4.d0
            pos = 0.d0
            jac = 0.d0
            do iNode = 1, 4
                pos(1:2) = pos(1:2)+shapeFunc(iNode)*coorQuad(1:2, iNode)
                jac(1:2, 1) = jac(1:2, 1)+dShapeKsi(iNode)*coorQuad(1:2, iNode)
                jac(1:2, 2) = jac(1:2, 2)+dShapeEta(iNode)*coorQuad(1:2, iNode)
            end do
            det = jac(1, 1)*jac(2, 2)-jac(1, 2)*jac(2, 1)
            if (abs(det) .le. tiny(1.d0)) exit
            res = coorPoin-pos
            dPara(1) = (jac(2, 2)*res(1)-jac(1, 2)*res(2))/det
            dPara(2) = (-jac(2, 1)*res(1)+jac(1, 1)*res(2))/det
            coorPara = coorPara+dPara
            if (abs(dPara(1))+abs(dPara(2)) .le. 1.d-12) then
                isOk = ASTER_TRUE
                exit
            end if
        end do
    end subroutine quadInvBilinear2D
! --------------------------------------------------------------------------------------------------
!
! computeBarycentricCoordsTRIA
!
!   Compute barycentric coordinates of a point in a triangle
!
! In  pointA            : first vertex of the triangle
! In  pointB            : second vertex of the triangle
! In  pointC            : third vertex of the triangle
! In  pointX            : point of interest
! Out lambda            : barycentric coordinates of pointX
!
! --------------------------------------------------------------------------------------------------
    subroutine computeBarycentricCoordsTRIA(pointA, pointB, pointC, pointX, lambda)
! ----- Parameters
        real(kind=8), intent(in) :: pointA(2), pointB(2), pointC(2), pointX(2)
        real(kind=8), intent(out) :: lambda(3)
! ----- Local
        real(kind=8) :: Area, Area_a, Area_b, Area_c
        !
        ! Compute the area of the main triangle
        Area = 0.5*abs((pointB(1)-pointA(1))*(pointC(2)-pointA(2))- &
                       (pointB(2)-pointA(2))*(pointC(1)-pointA(1)))
        ! Compute the area of subtriangles
        Area_a = 0.5*abs((pointB(1)-pointX(1))*(pointC(2)-pointX(2))- &
                         (pointB(2)-pointX(2))*(pointC(1)-pointX(1)))
        Area_b = 0.5*abs((pointC(1)-pointX(1))*(pointA(2)-pointX(2))- &
                         (pointC(2)-pointX(2))*(pointA(1)-pointX(1)))
        Area_c = 0.5*abs((pointA(1)-pointX(1))*(pointB(2)-pointX(2))- &
                         (pointA(2)-pointX(2))*(pointB(1)-pointX(1)))
        ! Degenerated triangle: lambda = -1 (coordinates computed here are never negative)
        if (Area .le. tiny(Area)) then
            lambda = -1.d0
        else
            lambda(1) = Area_a/Area
            lambda(2) = Area_b/Area
            lambda(3) = Area_c/Area
        end if
    end subroutine computeBarycentricCoordsTRIA
! --------------------------------------------------------------------------------------------------
!
! computeBaryCoordsIfOnEdgeQUAD
!
!   Compute the barycentric coordinates in quadrangle if point is on one edge
!
! In  pointA            : first vertex of the quadrangle
! In  pointB            : second vertex of the quadrangle
! In  pointC            : third vertex of the quadrangle
! In  pointD            : third vertex of the quadrangle
! In  pointX            : point of interest
! Out lambda_quad       : barycentric coordinates
! Out isOnEdge          : boolean, if True, point is on one edge
!
! --------------------------------------------------------------------------------------------------
    subroutine computeBaryCoordsIfOnEdgeQUAD(pointA, pointB, pointC, pointD, pointX, &
                                             lambda_quad, isOnEdge)
! ----- Parameters
        real(kind=8), intent(in) :: pointA(2), pointB(2), pointC(2), pointD(2), pointX(2)
        real(kind=8), intent(out) :: lambda_quad(4)
        aster_logical :: isOnEdge
! ----- Local
        real(kind=8) :: A1, A2, A3, A4
        real(kind=8) :: tolArea
        real(kind=8) :: lambda_tri(3)
        aster_logical :: inside_tria_1, inside_tria_2
        !
        ! Compute signed areas
        call computeSignedAreaTRIA(pointX, pointA, pointB, A1)
        call computeSignedAreaTRIA(pointX, pointB, pointC, A2)
        call computeSignedAreaTRIA(pointX, pointC, pointD, A3)
        call computeSignedAreaTRIA(pointX, pointD, pointA, A4)
        ! Compute areas
        A1 = abs(A1)
        A2 = abs(A2)
        A3 = abs(A3)
        A4 = abs(A4)
        ! Test (by default: not on edge)
        tolArea = 1.d-12
        lambda_quad = -1.d0
        isOnEdge = ASTER_FALSE
        if ((A1 <= tolArea) .or. (A2 <= tolArea)) then
            call isInsideTRIA(pointX, pointA, pointB, pointC, inside_tria_1)
            if (inside_tria_1) then
                call computeBarycentricCoordsTRIA(pointA, pointB, pointC, pointX, lambda_tri)
                if (lambda_tri(1) .ge. 0.d0) then
                    lambda_quad(1) = lambda_tri(1)
                    lambda_quad(2) = lambda_tri(2)
                    lambda_quad(3) = lambda_tri(3)
                    lambda_quad(4) = 0.d0
                    isOnEdge = ASTER_TRUE
                end if
            end if
        else if ((A3 <= tolArea) .or. (A4 <= tolArea)) then
            call isInsideTRIA(pointX, pointA, pointC, pointD, inside_tria_2)
            if (inside_tria_2) then
                call computeBarycentricCoordsTRIA(pointA, pointC, pointD, pointX, lambda_tri)
                if (lambda_tri(1) .ge. 0.d0) then
                    lambda_quad(1) = lambda_tri(1)
                    lambda_quad(2) = 0.d0
                    lambda_quad(3) = lambda_tri(2)
                    lambda_quad(4) = lambda_tri(3)
                    isOnEdge = ASTER_TRUE
                end if
            end if
        end if

    end subroutine computeBaryCoordsIfOnEdgeQUAD
! --------------------------------------------------------------------------------------------------
!
! computeSignedAreaTRIA
!
!   Compute signed area of a triangle
!
! In  pointA            : first vertex of the triangle
! In  pointB            : second vertex of the triangle
! In  pointC            : third vertex of the triangle
! Out signArea          : signed area of the triangle
!
! --------------------------------------------------------------------------------------------------
    subroutine computeSignedAreaTRIA(pointA, pointB, pointC, signArea)
! ----- Parameters
        real(kind=8), intent(in) :: pointA(2), pointB(2), pointC(2)
        real(kind=8), intent(out) :: signArea
        !
        signArea = 0.5*((pointB(1)-pointA(1))*(pointC(2)-pointA(2)) &
                        -(pointB(2)-pointA(2))*(pointC(1)-pointA(1)))
    end subroutine computeSignedAreaTRIA
! --------------------------------------------------------------------------------------------------
!
! isInsideTRIA
!
!   Check if a point is inside a triangle
!
! In  pointA            : first vertex of the triangle
! In  pointB            : second vertex of the triangle
! In  pointC            : third vertex of the triangle
! In  pointX            : point of interest
! Out inside            : boolean, if True the point is inside
!
! --------------------------------------------------------------------------------------------------
    subroutine isInsideTRIA(pointX, pointA, pointB, pointC, inside)
! ----- Parameters
        real(kind=8), intent(in) :: pointX(2), pointA(2), pointB(2), pointC(2)
        aster_logical, intent(out) :: inside
! ----- Local
        real(kind=8) A1, A2, A3, tole
        !
        tole = 1.d-12
        call computeSignedAreaTRIA(pointX, pointA, pointB, A1)
        call computeSignedAreaTRIA(pointX, pointB, pointC, A2)
        call computeSignedAreaTRIA(pointX, pointC, pointA, A3)
        ! Points on an edge (within tolerance) are inside if the others are on the same side
        inside = (A1 >= -tole .and. A2 >= -tole .and. A3 >= -tole) .or. &
                 (A1 <= tole .and. A2 <= tole .and. A3 <= tole)
    end subroutine isInsideTRIA
!
! --------------------------------------------------------------------------------------------------
end module
