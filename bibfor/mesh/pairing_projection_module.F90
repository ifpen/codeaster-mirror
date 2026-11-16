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
! Step 2 - Projection of a cell on another one
!
! ==================================================================================================
!
module PairingProjection_module
! ==================================================================================================
    use mesh_type
    use mesh_cell_module
    use PairingType_module, only: MESH_PAIRING, nodeNextQUAD, nodeNextSEG, nodeNextTRIA
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: cellProjOnCell, cellProjOnPlane, MESH_PROJ_PARA, PAIR_PROJ_DATA
    public :: pairProjDataInit, poinProjByVect
    private
#include "asterc/r8gaem.h"
#include "asterc/r8prem.h"
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/elrfdf.h"
#include "asterfort/elrfvf.h"
#include "asterfort/mesh_pairing_type.h"
#include "MeshTypes_type.h"
! ==================================================================================================
! ==================================================================================================
! Type for parameters of projection algorithm
! ==================================================================================================
    type MESH_PROJ_PARA
! ----- Parameters for algorithm
        aster_logical :: debug = ASTER_FALSE
        integer(kind=8) :: newtIterMaxi = 0
        real(kind=8) :: newtTole = 0.d0
! ----- Coordinate of point to project (in global frame)
        real(kind=8) :: coorPoinGlob(3) = 0.d0
! ----- Dimension of space (2 or 3)
        integer(kind=8) :: spaceDime = 0
! ----- Vector to project
        real(kind=8):: projVect(3) = 0.d0
! ----- Coordinate of point after projection (in cell parametric space)
        real(kind=8) :: coorProjPara(2) = 0.d0
! ----- Tangents at projection of point
        real(kind=8) :: tau1(3) = 0.d0, tau2(3) = 0.d0
! ----- Return code
        integer(kind=8):: errorCode = 0
    end type MESH_PROJ_PARA
! ==================================================================================================
! Type for data of origin cell used by projection on auxiliary plane (they do not depend on the
! target cell: computed once for all target cells)
! ==================================================================================================
    type PAIR_PROJ_DATA
! ----- Data are set
        aster_logical :: isSet = ASTER_FALSE
! ----- Normal at barycenter of (linearized) origin cell
        real(kind=8) :: normBary(3) = 0.d0
! ----- Normal at each vertex of origin cell (direction of projection of the vertex)
        real(kind=8) :: normNode(3, 4) = 0.d0
    end type PAIR_PROJ_DATA
! ==================================================================================================
contains
! --------------------------------------------------------------------------------------------------
!
! nodeProjOnCell
!
! Project nodes of cell (origin)  on another cell (target) in target parametric space using
! raytracing
!
! In  meshPairing      : main datastructure for pairing
! In  cellOrig         : geometric properties of cell to project
! In  cellOrigLine     : geometric properties of cell to project (linearized)
! In  cellTargLine     : geometric properties of cell where to project (linearized)
! IO  cellProj         : geometric properties of projected cell
! Out nbNodeProj       : number of projected nodes
! Out iret             : return code error
!
! --------------------------------------------------------------------------------------------------
    subroutine nodeProjOnCell(meshPairing, &
                              cellOrig, cellOrigLine, cellTargLine, &
                              cellProj, nbNodeProj, iret)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellOrig, cellOrigLine, cellTargLine
        type(CELL_GEOM), intent(inout) :: cellProj
        integer(kind=8), intent(out) :: nbNodeProj, iret
! ----- Local
        integer(kind=8) :: iNode, nbNode
        real(kind=8) :: coorNodeGlob(3), coorNodePara(3), projNodePara(3), projNodeGlob(3)
        type(CELL_SKIN_BASE) :: base
        aster_logical :: errorProj
!   ------------------------------------------------------------------------------------------------
!
        iret = ERR_PAIR_NONE
        nbNodeProj = 0
        ASSERT(cellOrigLine%isLinear)
        ASSERT(cellTargLine%isLinear)

        if (meshPairing%debug) then
            WRITE (6, *) "        Project nodes of cell on another cell using raytracing"
            WRITE (6, *) "        ======================================================"
        end if

! ----- Projected cell: same type as original one
        call cellCopyType(cellOrigLine, cellProj)
        cellProj%coorNodePara = 0.d0
        cellProj%coorNodeGlob = 0.d0

! ----- Project only vertices of original cell (linearized cell)
        nbNode = cellOrigLine%nbNode
        nbNodeProj = nbNode
        if (meshPairing%debug) then
            WRITE (6, *) "        Number of nodes on original cell: ", nbNode
        end if
        do iNode = 1, nbNode
            if (meshPairing%debug) then
                WRITE (6, *) "        Current node: ", iNode
            end if

! --------- Get coordinates of current node (real space and parametric space)
            coorNodeGlob = cellOrigLine%coorNodeGlob(:, iNode)
            coorNodePara = cellOrigLine%coorNodePara(:, iNode)
            if (meshPairing%debug) then
                WRITE (6, *) "        Coordinate of node to project (local frame): ", &
                    coorNodePara
                WRITE (6, *) "        Coordinate of node to project (global frame): ", &
                    coorNodeGlob
            end if

! --------- Compute base on this node (outward normal)
            call cellCompBaseAtPoint(cellOrig, meshPairing%spaceDime, coorNodePara, base)
            if (meshPairing%debug) then
                WRITE (6, *) "        Normal at node to project: ", base%norm
            end if

! --------- Project node on target cell
            call poinProjOnCell(meshPairing%spaceDime, meshPairing%pairTole, &
                                coorNodeGlob, base%norm, &
                                cellTargLine, &
                                projNodePara, errorProj)

! --------- Careful ! projNodePara can be outside of reference frame !

! --------- Failure
            if (errorProj) then
                if (meshPairing%debug) then
                    WRITE (6, *) "        Failure of projection of node"
                end if
                nbNodeProj = 0
                cellProj%coorNodePara = 0.d0
                cellProj%coorNodeGlob = 0.d0
                iret = ERR_PAIR_PROJ
                exit
            end if

! --------- Transform coordinates of the projection in global space
            call cellPoinParaToGlob(cellTargLine, projNodePara, projNodeGlob)
            if (meshPairing%debug) then
                WRITE (6, *) "        Success of projection of node"
                WRITE (6, *) "        Coordinates of the projection of the node (local frame): ", &
                    projNodePara(1:2)
                WRITE (6, *) "        Coordinates of the projection of the node(global frame): ", &
                    projNodeGlob
            end if

! --------- Save projection of node for this cell
            cellProj%coorNodePara(1:2, iNode) = projNodePara(1:2)
            cellProj%coorNodeGlob(:, iNode) = projNodeGlob

        end do

! ----- Update parameters for projected cell
        call cellCompBary(cellProj)
        call cellCompDiam(cellProj)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! poinProjOnCell
!
! Project a point on cell - Cell is linear
!
! In  coorPoinGlob     : coordinates of point in global frame
! In  projTole         : tolerance for projection
! In  normPoint        : normal at point
! In  cellGeomTarget   : cell where to project
! Out coorProjPara     : coordinates of point in reference frame of target cell
! Out errorProj        : error code
!
! --------------------------------------------------------------------------------------------------
    subroutine poinProjOnCell(spaceDime, projTole, &
                              coorPoinGlob, normPoint, &
                              cellGeomTarget, &
                              coorProjPara, errorProj)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: spaceDime
        real(kind=8), intent(in) :: projTole
        real(kind=8), intent(in) :: coorPoinGlob(3), normPoint(3)
        type(CELL_GEOM), intent(in) :: cellGeomTarget
        real(kind=8), intent(out) :: coorProjPara(3)
        aster_logical, intent(out) :: errorProj
! ----- Local
        aster_logical, parameter :: debug = ASTER_FALSE
        type(MESH_PROJ_PARA) :: projPara
!   ------------------------------------------------------------------------------------------------
!
        coorProjPara = 0.d0
        errorProj = ASTER_FALSE
        ASSERT(cellGeomTarget%isLinear)
        ASSERT(cellGeomTarget%isSkin)

! ----- Set parameters of Newton algorithm for projection
        projPara%debug = debug
        projPara%newtIterMaxi = 75
        projPara%newtTole = projTole

! ----- Prepare object for projection on target cell
        projPara%spaceDime = spaceDime
        projPara%coorPoinGlob = coorPoinGlob
        projPara%projVect = normPoint

! ----- Projection by given vector
        call poinProjByVect(projPara, cellGeomTarget)

! ----- Copy to output results
        coorProjPara(1:2) = projPara%coorProjPara
        errorProj = projPara%errorCode .ne. 0
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! poinProjByVect
!
! Projection of a point on _skin_ cell by given vector
!
! IO  projPara         : parameters of projection
! In  cellTarget       : target cell
!
! --------------------------------------------------------------------------------------------------
    subroutine poinProjByVect(projPara, cellTarget)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PROJ_PARA), intent(inout) :: projPara
        type(CELL_GEOM), intent(in) :: cellTarget
! ----- Local
        real(kind=8), parameter :: zero = 0.d0, one = 1.d0
        integer(kind=8) :: iNode, iDime, spaceDime
        real(kind=8) :: shapeFunc(MT_NNOMAX3D), dShapeFunc(3, MT_NNOMAX3D)
        real(kind=8) :: vect_posi(3), dist
        real(kind=8) :: residu(3), matrix(3, 3), det
        real(kind=8) :: dksi(2), dbeta, beta
        integer(kind=8) :: iterNewt
        real(kind=8) :: toleAbso, toleRela, toleNewt
        real(kind=8) :: distMini, ksiMini(2), betaMini
        real(kind=8) :: refe, test
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(cellTarget%isSkin)
        spaceDime = projPara%spaceDime
        projPara%errorCode = 0
        projPara%coorProjPara = zero
        beta = one
        iterNewt = 0
        toleAbso = projPara%newtTole/100.d0
        toleRela = projPara%newtTole
        distMini = r8gaem()

! ----- Newton loop
20      continue
        vect_posi = zero
        projPara%tau1 = zero
        projPara%tau2 = zero
        matrix = zero
        residu = zero
        dksi = zero
        dbeta = zero

! ----- Get shape functions and derivated shape functions
        call elrfvf(cellTarget%cellCode, projPara%coorProjPara, shapeFunc)
        call elrfdf(cellTarget%cellCode, projPara%coorProjPara, dShapeFunc)

! ----- Position vector of current point
        do iDime = 1, 3
            do iNode = 1, cellTarget%nbNode
                vect_posi(iDime) = &
                    cellTarget%coorNodeGlob(iDime, iNode)*shapeFunc(iNode)+vect_posi(iDime)
            end do
        end do

! ----- Compute local base
        call cellCompTang(cellTarget, spaceDime, dShapeFunc, projPara%tau1, projPara%tau2)

! ----- Quantity to minimize
        do iDime = 1, 3
            vect_posi(iDime) = projPara%coorPoinGlob(iDime)-vect_posi(iDime)
        end do
        dist = sqrt(vect_posi(1)*vect_posi(1)+vect_posi(2)*vect_posi(2)+vect_posi(3)*vect_posi(3))

! ----- Newton residual
        do iDime = 1, 3
            residu(iDime) = vect_posi(iDime)-beta*projPara%projVect(iDime)
        end do

! ----- Tangent matrix (Newton)
        do iDime = 1, 3
            matrix(iDime, 1) = projPara%tau1(iDime)
            if (spaceDime .eq. 2) then
                matrix(iDime, 2) = projPara%projVect(iDime)
            elseif (spaceDime .eq. 3) then
                matrix(iDime, 2) = projPara%tau2(iDime)
                matrix(iDime, 3) = projPara%projVect(iDime)
            else
                ASSERT(ASTER_FALSE)
            end if
        end do

! ----- System determinant
        if (spaceDime .eq. 2) then
            det = matrix(1, 1)*matrix(2, 2)-matrix(1, 2)*matrix(2, 1)
        else if (spaceDime .eq. 3) then
            det = matrix(1, 1)*(matrix(2, 2)*matrix(3, 3)-matrix(3, 2)*matrix(2, 3))- &
                  matrix(2, 1)*(matrix(1, 2)*matrix(3, 3)-matrix(3, 2)*matrix(1, 3))+ &
                  matrix(3, 1)*(matrix(1, 2)*matrix(2, 3)-matrix(2, 2)*matrix(1, 3))
        else
            ASSERT(ASTER_FALSE)
        end if
!
        if (abs(det) .le. r8prem()) then
            projPara%errorCode = 1
            goto 99
        end if

! ----- Solve system
        if (spaceDime .eq. 2) then
            dksi(1) = (residu(1)*matrix(2, 2)-residu(2)*matrix(1, 2))/det
            dksi(2) = 0.d0
            dbeta = (residu(2)*matrix(1, 1)-residu(1)*matrix(2, 1))/det
        else if (spaceDime .eq. 3) then
            dksi(1) = (residu(1)*(matrix(2, 2)*matrix(3, 3)-matrix(3, 2)*matrix(2, 3))+ &
                       residu(2)*(matrix(3, 2)*matrix(1, 3)-matrix(1, 2)*matrix(3, 3))+ &
                       residu(3)*(matrix(1, 2)*matrix(2, 3)-matrix(2, 2)*matrix(1, 3)))/det
            dksi(2) = (residu(1)*(matrix(3, 1)*matrix(2, 3)-matrix(2, 1)*matrix(3, 3))+ &
                       residu(2)*(matrix(1, 1)*matrix(3, 3)-matrix(3, 1)*matrix(1, 3))+ &
                       residu(3)*(matrix(2, 1)*matrix(1, 3)-matrix(2, 3)*matrix(1, 1)))/det
            dbeta = (residu(1)*(matrix(2, 1)*matrix(3, 2)-matrix(3, 1)*matrix(2, 2))+ &
                     residu(2)*(matrix(3, 1)*matrix(1, 2)-matrix(1, 1)*matrix(3, 2))+ &
                     residu(3)*(matrix(1, 1)*matrix(2, 2)-matrix(2, 1)*matrix(1, 2)))/det
        else
            ASSERT(ASTER_FALSE)
        end if

! ----- Update
        projPara%coorProjPara = projPara%coorProjPara+dksi
        beta = beta+dbeta

! ----- Save values if Newton avoids
        if (dist .le. distMini) then
            distMini = dist
            ksiMini = projPara%coorProjPara
            betaMini = beta
        end if

! ----- Convergence
        refe = (projPara%coorProjPara(1)*projPara%coorProjPara(1)+ &
                projPara%coorProjPara(2)*projPara%coorProjPara(2)+beta*beta)
        if (refe .le. toleRela) then
            toleNewt = toleAbso
            test = sqrt(dksi(1)*dksi(1)+dksi(2)*dksi(2)+dbeta*dbeta)
        else
            toleNewt = toleRela
            test = sqrt(dksi(1)*dksi(1)+dksi(2)*dksi(2)+dbeta*dbeta)/sqrt(refe)
        end if

! ----- Continue or not ?
        if ((test .gt. toleNewt) .and. (iterNewt .lt. projPara%newtIterMaxi)) then
            iterNewt = iterNewt+1
            goto 20
        else if ((iterNewt .ge. projPara%newtIterMaxi) .and. (test .gt. toleNewt)) then
            projPara%coorProjPara = ksiMini
            call elrfvf(cellTarget%cellCode, projPara%coorProjPara, shapeFunc)
            call elrfdf(cellTarget%cellCode, projPara%coorProjPara, dShapeFunc)
            call cellCompTang(cellTarget, spaceDime, dShapeFunc, projPara%tau1, projPara%tau2)
            projPara%errorCode = 1
        end if

! ----- End of loop
99      continue
!
        if (projPara%debug .and. projPara%errorCode .eq. 1) then
            WRITE (6, *) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
            WRITE (6, *) "Newton algorithm for projection"
            WRITE (6, *) " => failure "
            WRITE (6, *) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
            write (6, *) "Dimension de l'espace: ", spaceDime
            write (6, *) "Coordonnées du point à projeter: ", &
                projPara%coorPoinGlob(1), &
                projPara%coorPoinGlob(2), &
                projPara%coorPoinGlob(3)
            write (6, *) "Direction de projection: ", &
                projPara%projVect(1), &
                projPara%projVect(2), &
                projPara%projVect(3)
            write (6, *) 'Maille cible de la projection: ', &
                cellTarget%cellCode, &
                cellTarget%nbNode
            do iNode = 1, cellTarget%nbNode
                write (6, *) '  Noeud ', iNode
                write (6, *) '   (X,Y,Z)', &
                    cellTarget%coorNodeGlob(1, iNode), &
                    cellTarget%coorNodeGlob(2, iNode), &
                    cellTarget%coorNodeGlob(3, iNode)
            end do
            write (6, *) 'KSI   : ', projPara%coorProjPara(1), projPara%coorProjPara(2)
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! inteCellChck
!
! Check intersection of cells (linearized)
!
! In  meshPairing      : main datastructure for pairing
! In  cellProj         : geometric properties of projected cell
! In  nbNodeProj       : number of projected nodes
! In  cellOrigLine     : geometric properties of projected cell in origin reference frame
! In  cellTargLine     : geometric properties of cell where cell has been projected
! In  normOrig         : normal to origin cell
! In  normTarg         : normal to target cell
! Out inteIsEmpty      : flag for empty intersection
!
! --------------------------------------------------------------------------------------------------
    subroutine inteCellChck(meshPairing, &
                            cellProj, nbNodeProj, &
                            cellOrigLine, cellTargLine, &
                            normOrig, normTarg, &
                            inteIsEmpty)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellProj
        integer(kind=8), intent(in) :: nbNodeProj
        type(CELL_GEOM), intent(in) :: cellOrigLine, cellTargLine
        real(kind=8), intent(in) :: normOrig(3), normTarg(3)
        aster_logical, intent(out) :: inteIsEmpty
! ----- Local
        integer(kind=8) :: iNodeProj
        integer(kind=8) :: listNodeNext(4)
        real(kind=8) :: edgeOrig(3), edgeProj(3), vectProjOrig(3)
        real(kind=8) :: sig, sp_ns_vsp, sp_np_vsp
!   ------------------------------------------------------------------------------------------------
!
        inteIsEmpty = ASTER_FALSE
        ASSERT(cellProj%isLinear)
        ASSERT(cellOrigLine%isLinear)
        ASSERT(cellTargLine%isLinear)
        ASSERT(cellProj%cellCode .eq. cellOrigLine%cellCode)

        if (meshPairing%debug) then
            WRITE (6, *) "    Check intersection of cells"
            WRITE (6, *) "    ==========================="
        end if

! ----- Set index of next nodes
        ASSERT(nbNodeProj .le. 4)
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

        do iNodeProj = 1, nbNodeProj

! --------- Original edge
            edgeOrig = 0.d0
            edgeOrig = &
                cellOrigLine%coorNodeGlob(:, listNodeNext(iNodeProj))- &
                cellOrigLine%coorNodeGlob(:, iNodeProj)

! --------- Projected edge
            edgeProj = 0.d0
            edgeProj = &
                cellProj%coorNodeGlob(:, listNodeNext(iNodeProj))- &
                cellProj%coorNodeGlob(:, iNodeProj)

! --------- Compute vector start side to projected side
            vectProjOrig = 0.d0
            vectProjOrig = &
                cellProj%coorNodeGlob(:, iNodeProj)- &
                cellOrigLine%coorNodeGlob(:, iNodeProj)

! --------- Sign of colinear product edgeProj . edgeOrig
            sig = 0.d0
            if (meshPairing%spaceDime .eq. 3) then
                sig = edgeProj(1)*edgeOrig(1)+ &
                      edgeProj(2)*edgeOrig(2)+ &
                      edgeProj(3)*edgeOrig(3)
            elseif (meshPairing%spaceDime .eq. 2) then
                sig = edgeProj(1)*edgeOrig(1)+ &
                      edgeProj(2)*edgeOrig(2)
            else
                ASSERT(ASTER_FALSE)
            end if

! --------- Sign of colinear product: direction of normal to edges
            sp_ns_vsp = 0.d0
            sp_np_vsp = 0.d0
            if (meshPairing%spaceDime .eq. 3) then
                sp_ns_vsp = normOrig(1)*vectProjOrig(1)+ &
                            normOrig(2)*vectProjOrig(2)+ &
                            normOrig(3)*vectProjOrig(3)
                sp_np_vsp = normTarg(1)*vectProjOrig(1)+ &
                            normTarg(2)*vectProjOrig(2)+ &
                            normTarg(3)*vectProjOrig(3)
            elseif (meshPairing%spaceDime .eq. 2) then
                sp_ns_vsp = normOrig(1)*vectProjOrig(1)+ &
                            normOrig(2)*vectProjOrig(2)
                sp_np_vsp = normTarg(1)*vectProjOrig(1)+ &
                            normTarg(2)*vectProjOrig(2)
            else
                ASSERT(ASTER_FALSE)
            end if

! --------- Check signs
            if (sig .lt. (0.d0-meshPairing%pairTole)) then
! ------------- The two edges are opposite
                inteIsEmpty = ASTER_TRUE
                if (meshPairing%debug) then
                    WRITE (6, *) "      Edge on original cell   : ", edgeOrig
                    WRITE (6, *) "      Edge on projected cell: ", edgeProj
                    WRITE (6, *) "      Vector between edges  : ", vectProjOrig
                    WRITE (6, *) "      Normal to edge on origin cell  : ", normOrig
                    WRITE (6, *) "      Normal to edge on target cell  : ", normTarg
                    WRITE (6, *) "      Error: the two edges are opposite"
                end if
                exit
            elseif (sp_ns_vsp .lt. (0.d0-meshPairing%pairTole) .and. &
                    sp_np_vsp .lt. (0.d0-meshPairing%pairTole)) then
                inteIsEmpty = ASTER_TRUE
                if (meshPairing%debug) then
                    WRITE (6, *) "      Edge on original cell   : ", edgeOrig
                    WRITE (6, *) "      Edge on projected cell: ", edgeProj
                    WRITE (6, *) "      Vector between edges  : ", vectProjOrig
                    WRITE (6, *) "      Normal to edge on original cell  : ", normOrig
                    WRITE (6, *) "      Normal to edge on target cell  : ", normTarg
                    WRITE (6, *) "      Error: les normales ne sont pas opposées"
                end if
                exit
            elseif (sp_ns_vsp .gt. (0.d0+meshPairing%pairTole) .and. &
                    sp_np_vsp .gt. (0.d0+meshPairing%pairTole)) then
                inteIsEmpty = ASTER_TRUE
                if (meshPairing%debug) then
                    WRITE (6, *) "      Edge on original cell   : ", edgeOrig
                    WRITE (6, *) "      Edge on projected cell: ", edgeProj
                    WRITE (6, *) "      Vector between edges  : ", vectProjOrig
                    WRITE (6, *) "      Normal to edge on original cell  : ", normOrig
                    WRITE (6, *) "      Normal to edge on target cell  : ", normTarg
                    WRITE (6, *) "      Error: les normales ne sont pas opposées"
                end if
                exit
            end if
        end do
        if (meshPairing%debug) then
        if (inteIsEmpty) then
            WRITE (6, *) "      Empty intersection"
        else
            WRITE (6, *) "      Not empty intersection"
        end if
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! cellProjOnCell
!
! Project a cell to another one: cellOrig ===> cellProj
!
! In  meshPairing      : main datastructure for pairing
! In  cellOrig         : geometric properties of cell to project
! In  cellOrigLine     : geometric properties of cell to project (linearized)
! In  cellTargLine     : geometric properties of cell where to project (linearized)
! Out cellProj         : geometric properties of projected cell
! Out nbNodeProj       : number of projected nodes
! Out iret             : return code error
!
! --------------------------------------------------------------------------------------------------
    subroutine cellProjOnCell(meshPairing, &
                              cellOrig, cellOrigLine, cellTargLine, &
                              cellProj, nbNodeProj, iret)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellOrig, cellOrigLine, cellTargLine
        type(CELL_GEOM), intent(out) :: cellProj
        integer(kind=8), intent(out) :: nbNodeProj
        integer(kind=8), intent(out) :: iret
! ----- Local
        real(kind=8) :: normOrig(3), normTarg(3)
        real(kind=8) :: ps, distCell
        aster_logical :: inteIsEmpty
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(cellTargLine%isSkin)
        ASSERT(cellOrigLine%isSkin)
        ASSERT(cellTargLine%isLinear)
        ASSERT(cellOrigLine%isLinear)

        iret = ERR_PAIR_NONE
        nbNodeProj = 0
        if (meshPairing%debug) then
            WRITE (6, *) "      Compute projection of cell in another one"
            WRITE (6, *) "      ========================================="
        end if

! ----- Compute norms at barycenter
        call cellCompNormAtBary(meshPairing%spaceDime, cellTargLine, normTarg)
        call cellCompNormAtBary(meshPairing%spaceDime, cellOrigLine, normOrig)
        if (meshPairing%debug) then
            WRITE (6, *) "      Barycenter normal (target): ", normTarg
            WRITE (6, *) "      Barycenter normal (origin): ", normOrig
        end if

! ----- If cells are orthogonal -> exit
        ps = dot_product(normTarg(1:3), normOrig(1:3))
        if (abs(ps) <= meshPairing%pairTole) then
            if (meshPairing%debug) then
                WRITE (6, *) "      Cells are normal  (", abs(ps), ") => STOP"
            end if
            iret = ERR_CELL_ORTH
            goto 99
        end if

! ----- If distance between barycenter is too high -> exit
        if (meshPairing%distRatio > 0) then
            ASSERT(cellTargLine%diameter .ge. 0.d0)
            ASSERT(cellOrig%diameter .ge. 0.d0)
            distCell = norm2(cellTargLine%baryGlob-cellOrig%baryGlob)
            if (distCell >= &
                2*meshPairing%distRatio*max(cellTargLine%diameter, cellOrig%diameter)) then
                iret = ERR_CELL_OOR
                if (meshPairing%debug) then
                    WRITE (6, *) "      Cells are too far away (", distCell, ") => STOP"
                end if
                go to 99
            end if
        end if

! ----- Project nodes in target cell parametric space using raytracing
        call nodeProjOnCell(meshPairing, &
                            cellOrig, cellOrigLine, cellTargLine, &
                            cellProj, nbNodeProj, iret)
        ASSERT(cellProj%isLinear)
        if (iret .eq. ERR_PAIR_PROJ) then
            goto 99
        else
            if (meshPairing%debug) then
                WRITE (6, *) "      Success of the projection of cell"
            end if
        end if

! ----- Check if intersection is empty or not
        call inteCellChck(meshPairing, &
                          cellProj, nbNodeProj, &
                          cellOrigLine, cellTargLine, &
                          normOrig, normTarg, &
                          inteIsEmpty)
        if (inteIsEmpty) then
            iret = ERR_INTE_VOID
        end if

99      continue
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! pairProjDataInit
!
! Data of origin cell for projection on auxiliary plane. They do not depend on the target cell, so
! they are computed once for all target cells (same quantities as in cellProjOnCell/nodeProjOnCell)
!
! In  meshPairing      : main datastructure for pairing
! In  cellOrig         : general geometric properties of origin cell
! In  cellOrigLine     : general geometric properties of linearized origin cell
! Out projData         : data of origin cell
!
! --------------------------------------------------------------------------------------------------
    subroutine pairProjDataInit(meshPairing, cellOrig, cellOrigLine, projData)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(CELL_GEOM), intent(in) :: cellOrig, cellOrigLine
        type(PAIR_PROJ_DATA), intent(out) :: projData
! ----- Local
        integer(kind=8) :: iNode
        real(kind=8) :: coorNodePara(3)
        type(CELL_SKIN_BASE) :: base
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(meshPairing%spaceDime .eq. 3)
        ASSERT(cellOrigLine%nbNode .le. 4)

! ----- Normal at barycenter
        call cellCompNormAtBary(meshPairing%spaceDime, cellOrigLine, projData%normBary)

! ----- Normal at each vertex (outward normal)
        do iNode = 1, cellOrigLine%nbNode
            coorNodePara = cellOrigLine%coorNodePara(:, iNode)
            call cellCompBaseAtPoint(cellOrig, meshPairing%spaceDime, coorNodePara, base)
            projData%normNode(:, iNode) = base%norm
        end do
        projData%isSet = ASTER_TRUE
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! cellProjOnPlane
!
! Project a cell (origin) and a cell (target) on an auxiliary plane (3D only)
!
!   - The plane is normal to the direction of projection (normal of origin cell at barycenter) and
!     goes through the barycenter of target cell
!   - Target cell is projected on the plane along this direction: its edges stay straight, so its
!     image (poinClip) is exact whatever its shape (affine or not, planar or warped)
!   - Each node of the origin cell is projected along its own normal on the plane of target cell,
!     then on the auxiliary plane. Edges of the projected cell are straight lines too
!   - Coordinates in the plane are normalized by the size of target cell (tolerances keep the same
!     meaning as in parametric space) and the image of target cell is counter-clockwise
!   - Projected cell: cellProj%coorNodePara contains the coordinates in the plane (and
!     cellProj%coorNodeGlob the projections in global space on plane of target cell)
!   - No Newton algorithm: no failure of convergence, no wrong branch for nodes far from target
!   - The same tests as in cellProjOnCell are done, but the cheapest first
!
! In  meshPairing      : main datastructure for pairing
! In  projDataIn       : data of origin cell (if not set, computed here)
! In  cellOrig         : general geometric properties of origin cell
! In  cellOrigLine     : general geometric properties of linearized origin cell
! In  cellTargLine     : general geometric properties of linearized target cell
! Out cellProj         : geometric properties of projected cell
! Out nbNodeProj       : number of projected nodes
! Out poinClip         : coordinates of nodes of target cell in the plane (clip polygon)
! Out iret             : return code
!
! --------------------------------------------------------------------------------------------------
    subroutine cellProjOnPlane(meshPairing, projDataIn, &
                               cellOrig, cellOrigLine, cellTargLine, &
                               cellProj, nbNodeProj, poinClip, iret)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(MESH_PAIRING), intent(in) :: meshPairing
        type(PAIR_PROJ_DATA), intent(in) :: projDataIn
        type(CELL_GEOM), intent(in) :: cellOrig, cellOrigLine, cellTargLine
        type(CELL_GEOM), intent(out) :: cellProj
        integer(kind=8), intent(out) :: nbNodeProj
        real(kind=8), intent(out) :: poinClip(2, 4)
        integer(kind=8), intent(out) :: iret
! ----- Local
        type(PAIR_PROJ_DATA) :: projData
        integer(kind=8) :: iNode, iNext, nbNodeOrig, nbNodeTarg
        real(kind=8) :: normOrig(3), normTarg(3), normNode(3, 4)
        real(kind=8) :: ps, distCell, den, beta, lenAxe, dScale, area2
        real(kind=8) :: cent(3), vect(3), axe1(3), axe2(3), diff(3), coorProj(3)
        aster_logical :: inteIsEmpty
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(meshPairing%spaceDime .eq. 3)
        ASSERT(cellTargLine%isSkin)
        ASSERT(cellOrigLine%isSkin)
        ASSERT(cellTargLine%isLinear)
        ASSERT(cellOrigLine%isLinear)

        iret = ERR_PAIR_NONE
        nbNodeProj = 0
        poinClip = 0.d0
        nbNodeOrig = cellOrigLine%nbNode
        nbNodeTarg = cellTargLine%nbNode
        ASSERT(nbNodeOrig .le. 4)
        ASSERT(nbNodeTarg .eq. 3 .or. nbNodeTarg .eq. 4)
        if (meshPairing%debug) then
            WRITE (6, *) "      Compute projection of cell on auxiliary plane"
            WRITE (6, *) "      ============================================="
        end if

! ----- If distance between barycenter is too high -> exit (same criterion as cellProjOnCell)
        if (meshPairing%distRatio > 0) then
            ASSERT(cellTargLine%diameter .ge. 0.d0)
            ASSERT(cellOrig%diameter .ge. 0.d0)
            distCell = norm2(cellTargLine%baryGlob-cellOrig%baryGlob)
            if (distCell >= &
                2*meshPairing%distRatio*max(cellTargLine%diameter, cellOrig%diameter)) then
                iret = ERR_CELL_OOR
                if (meshPairing%debug) then
                    WRITE (6, *) "      Cells are too far away (", distCell, ") => STOP"
                end if
                goto 99
            end if
        end if

! ----- Data of origin cell: computed once for all target cells, or computed here
        if (projDataIn%isSet) then
            normOrig = projDataIn%normBary
            normNode = projDataIn%normNode
        else
            call pairProjDataInit(meshPairing, cellOrig, cellOrigLine, projData)
            normOrig = projData%normBary
            normNode = projData%normNode
        end if

! ----- Normal at barycenter of target cell
        call cellCompNormAtBary(meshPairing%spaceDime, cellTargLine, normTarg)
        if (meshPairing%debug) then
            WRITE (6, *) "      Barycenter normal (target): ", normTarg
            WRITE (6, *) "      Barycenter normal (origin): ", normOrig
        end if

! ----- If cells are orthogonal -> exit
        ps = dot_product(normTarg(1:3), normOrig(1:3))
        if (abs(ps) <= meshPairing%pairTole) then
            if (meshPairing%debug) then
                WRITE (6, *) "      Cells are normal  (", abs(ps), ") => STOP"
            end if
            iret = ERR_CELL_ORTH
            goto 99
        end if

! ----- Auxiliary plane: normal to normOrig, through barycenter of target cell
!       First axis: first direction of target cell, projected on the plane
        cent(1:3) = cellTargLine%baryGlob(1:3)
        if (nbNodeTarg .eq. 4) then
            vect = cellTargLine%coorNodeGlob(1:3, 2)-cellTargLine%coorNodeGlob(1:3, 1)+ &
                   cellTargLine%coorNodeGlob(1:3, 3)-cellTargLine%coorNodeGlob(1:3, 4)
        else
            vect = cellTargLine%coorNodeGlob(1:3, 2)-cellTargLine%coorNodeGlob(1:3, 1)
        end if
        axe1 = vect-dot_product(vect, normOrig)*normOrig
        lenAxe = norm2(axe1)
        dScale = 0.5d0*cellTargLine%diameter
        if (lenAxe .le. tiny(1.d0) .or. dScale .le. tiny(1.d0)) then
            iret = ERR_PAIR_PROJ
            goto 99
        end if
        axe1 = axe1/lenAxe
        axe2(1) = normOrig(2)*axe1(3)-normOrig(3)*axe1(2)
        axe2(2) = normOrig(3)*axe1(1)-normOrig(1)*axe1(3)
        axe2(3) = normOrig(1)*axe1(2)-normOrig(2)*axe1(1)

! ----- Image of target cell in the plane (clip polygon)
        do iNode = 1, nbNodeTarg
            diff = cellTargLine%coorNodeGlob(1:3, iNode)-cent
            poinClip(1, iNode) = dot_product(diff, axe1)/dScale
            poinClip(2, iNode) = dot_product(diff, axe2)/dScale
        end do

! ----- Clip polygon has to be counter-clockwise: mirror the plane if not
        area2 = 0.d0
        do iNode = 1, nbNodeTarg
            iNext = iNode+1
            if (iNode .eq. nbNodeTarg) iNext = 1
            area2 = area2+poinClip(1, iNode)*poinClip(2, iNext)- &
                    poinClip(1, iNext)*poinClip(2, iNode)
        end do
        if (area2 .lt. 0.d0) then
            axe2 = -axe2
            poinClip(2, 1:nbNodeTarg) = -poinClip(2, 1:nbNodeTarg)
        end if

! ----- Projected cell: same type as original one
        call cellCopyType(cellOrigLine, cellProj)
        cellProj%coorNodePara = 0.d0
        cellProj%coorNodeGlob = 0.d0
        nbNodeProj = nbNodeOrig

! ----- Project vertices of original cell: along its normal on the plane of target cell
        do iNode = 1, nbNodeOrig
            den = dot_product(normNode(1:3, iNode), normTarg(1:3))
            if (abs(den) <= meshPairing%pairTole) then
                if (meshPairing%debug) then
                    WRITE (6, *) "        Failure of projection of node ", iNode
                end if
                nbNodeProj = 0
                cellProj%coorNodePara = 0.d0
                cellProj%coorNodeGlob = 0.d0
                iret = ERR_PAIR_PROJ
                exit
            end if
            beta = dot_product(cent-cellOrigLine%coorNodeGlob(1:3, iNode), normTarg(1:3))/den
            coorProj = cellOrigLine%coorNodeGlob(1:3, iNode)+beta*normNode(1:3, iNode)
            diff = coorProj-cent
            cellProj%coorNodeGlob(1:3, iNode) = coorProj
            cellProj%coorNodePara(1, iNode) = dot_product(diff, axe1)/dScale
            cellProj%coorNodePara(2, iNode) = dot_product(diff, axe2)/dScale
        end do
        ASSERT(cellProj%isLinear)
        if (iret .eq. ERR_PAIR_PROJ) then
            goto 99
        end if

! ----- Check if intersection is empty or not
        call inteCellChck(meshPairing, &
                          cellProj, nbNodeProj, &
                          cellOrigLine, cellTargLine, &
                          normOrig, normTarg, &
                          inteIsEmpty)
        if (inteIsEmpty) then
            iret = ERR_INTE_VOID
        end if

99      continue
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
!
! --------------------------------------------------------------------------------------------------
end module
