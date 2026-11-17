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
! Pairing of meshes (public interface and access to results)
!
! ==================================================================================================
!
module MeshPairing_module
! ==================================================================================================
    use mesh_type
    use mesh_cell_module
    use PairingType_module, only: MESH_PAIRING, nodeNextQUAD, nodeNextTRIA, nodePrevQUAD
    use PairingType_module, only: nodePrevTRIA, pairAdd, pairAllocate, pairDeallocate
    use PairingType_module, only: pairResize, PAIR_PROJ_LEGACY, PAIR_PROJ_PLANE
    use PairingIntersection_module, only: inteCellArea, intePoinCoor, quadPoinCoor
    use PairingAlgo_module, only: fastPair, fastPairLegacy, kdPair, robustKdPair, robustPair
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: fastPair, fastPairLegacy, kdPair, robustKdPair, robustPair, pairDeallocate
    public :: pairAllocate, pairResize
    public :: inteCellArea, intePoinCoor, quadPoinCoor, getPairJV, getInteJV, pairAdd
    public :: MESH_PAIRING, nodeNextTRIA, nodeNextQUAD, nodePrevTRIA, nodePrevQUAD
    public :: PAIR_PROJ_LEGACY, PAIR_PROJ_PLANE
    private
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/jeexin.h"
#include "asterfort/jelira.h"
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
! getPairJV
!
! Get pair from JEVEUX object
!
! In  mesh             : mesh
! In  baseName         : JEVEUX base name for output objects
! Ptr nodeCoor         : pointer to coordinates of nodes
! In  iPair            : index of pair
! Out cellSlav         : slave cell
! Out cellMast         : master cell
!
! --------------------------------------------------------------------------------------------------
    subroutine getPairJV(mesh, baseName, nodeCoor, iPair, cellSlav_, cellMast_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=8), intent(in) :: mesh
        character(len=24), intent(in) :: baseName
        integer(kind=8), intent(in) :: iPair
        real(kind=8), pointer :: nodeCoor(:)
        type(CELL_GEOM), optional, intent(out) :: cellSlav_, cellMast_
! ----- Local
        integer(kind=8) :: jvData
        type(CELL_GEOM) :: cellSlav, cellMast
        character(len=24) :: zonePair
        integer(kind=8), pointer :: meshTypeGeom(:) => null()
        integer(kind=8), pointer :: meshConx(:) => null(), meshConxCumu(:) => null()
        integer(kind=8) :: nbPair, cellSlavNume, cellMastNume
!   ------------------------------------------------------------------------------------------------
!
! ----- Access to mesh
        call jeveuo(mesh(1:8)//'.TYPMAIL', 'L', vi=meshTypeGeom)
        call jeveuo(mesh(1:8)//'.CONNEX', 'L', vi=meshConx)
        call jeveuo(jexatr(mesh(1:8)//'.CONNEX', 'LONCUM'), 'L', vi=meshConxCumu)

! ----- Access to pair objects
        zonePair = baseName(1:8)//".LISTPAIRS"
        call jeexin(zonePair, jvData)
        if (jvData == 0) then
            call utmess("F", "MESH4_4")
        end if
        call jeveuo(zonePair, 'L', jvData)
        call jelira(zonePair, 'LONMAX', nbPair)
        if (iPair .le. 0 .or. iPair .gt. nbPair) then
            call utmess("F", "MESH4_5")
        end if

! ----- Get current cells in pair
        cellSlavNume = zi(jvData+2*(iPair-1)-1+1)
        call cellCreate(cellSlavNume, nodeCoor, &
                        meshTypeGeom, meshConx, meshConxCumu, &
                        cellSlav)

        !call cellSetType(meshTypeGeom, cellSlavNume, cellSlav)
        cellMastNume = zi(jvData+2*(iPair-1)-1+2)
        !call cellSetType(meshTypeGeom, cellMastNume, cellMast)
        call cellCreate(cellMastNume, nodeCoor, &
                        meshTypeGeom, meshConx, meshConxCumu, &
                        cellMast)

! ----- Outputs
        if (present(cellSlav_)) then
            cellSlav_ = cellSlav
        end if
        if (present(cellMast_)) then
            cellMast_ = cellMast
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! getInteJV
!
! Get integration points from JEVEUX object
!
! In  baseName         : JEVEUX base name for output objects
! In  iPair            : index of pair
! Out nbPoinInte       : number of intersection points
! Out poinInte         : coordinates of intersection points (parametric slave coordinates)
!
! --------------------------------------------------------------------------------------------------
    subroutine getInteJV(baseName, iPair, nbPoinInte, poinInte)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=24), intent(in) :: baseName
        integer(kind=8), intent(in) :: iPair
        integer(kind=8), intent(out) :: nbPoinInte
        real(kind=8), intent(out)  :: poinInte(2, MAX_NB_INTE)
! ----- Local
        integer(kind=8) :: jvData, iPoinInte
        character(len=24) :: zonePair, zoneNbPoinInte, zonePoinInte
        integer(kind=8) :: nbPair
!   ------------------------------------------------------------------------------------------------
!
        nbPoinInte = 0
        poinInte = 0.d0

! ----- Access to pair objects
        zonePair = baseName(1:8)//".LISTPAIRS"
        call jeexin(zonePair, jvData)
        if (jvData == 0) then
            call utmess("F", "MESH4_4")
        end if
        call jeveuo(zonePair, 'L', jvData)
        call jelira(zonePair, 'LONMAX', nbPair)
        if (iPair .le. 0 .or. iPair .gt. nbPair) then
            call utmess("F", "MESH4_5")
        end if

! ----- Get intersection points
        zoneNbPoinInte = baseName(1:8)//".NBPOIN"
        zonePoinInte = baseName(1:8)//".INTERSLPTS"
        call jeveuo(zoneNbPoinInte, 'L', jvData)
        nbPoinInte = zi(jvData-1+iPair)
        call jeveuo(zonePoinInte, 'L', jvData)
        do iPoinInte = 1, MAX_NB_INTE
            poinInte(1, iPoinInte) = zr(jvData-1+2*MAX_NB_INTE*(iPair-1)+iPoinInte)
            poinInte(2, iPoinInte) = zr(jvData-1+2*MAX_NB_INTE*(iPair-1)+MAX_NB_INTE+iPoinInte)
        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
!
! --------------------------------------------------------------------------------------------------
end module
