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
! Kd-tree for pairing
!   - on nodes of mesh: search of the closest node (kdTreeBuildNodes, kdTreeNearest)
!   - on weighted points (barycenters of cells with their diameter): search of the points close
!     to a given weighted point (kdTreeBuildWeighted, kdTreeQueryWeighted)
!
! ==================================================================================================
!
module PairingKdTree_module
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: PAIR_KDTREE, kdTreeBuildNodes, kdTreeNearest
    public :: kdTreeBuildWeighted, kdTreeQueryWeighted, kdTreeFree
    private
#include "asterf_types.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/assert.h"
#include "jeveux.h"
! ==================================================================================================
! Kd-tree stored as a balanced implicit tree in arrays (no pointers between nodes):
!   - node at position mid = (lo+hi)/2 of the range [lo, hi] splits the range [lo, mid-1] (values
!     <= split value) and [mid+1, hi] (values >= split value) along direction splitDim(mid)
!   - points are stored in tree order
! ==================================================================================================
    type PAIR_KDTREE
! ----- Number of points in tree
        integer(kind=8) :: nbPoint = 0
! ----- Coordinates (3, nbPoint) in tree order, stored in 1D
        real(kind=8), pointer :: coor(:) => null()
! ----- Identifier of points (node number, cell number...) in tree order
        integer(kind=8), pointer :: numeNode(:) => null()
! ----- Position of points in input list (to choose the first one when distances are equal)
        integer(kind=8), pointer :: rank(:) => null()
! ----- Split direction of each node of tree
        integer(kind=8), pointer :: splitDim(:) => null()
! ----- Only for weighted tree: weight of points (tree order)
        real(kind=8), pointer :: weight(:) => null()
! ----- Only for weighted tree: for node mid, box (3, nbPoint) and maximum weight of all points
!       of the range of the node (the node and its two subtrees)
        real(kind=8), pointer :: subMini(:) => null()
        real(kind=8), pointer :: subMaxi(:) => null()
        real(kind=8), pointer :: subWeight(:) => null()
    end type PAIR_KDTREE
! ----- Maximum depth of tree (size of stacks)
    integer(kind=8), parameter :: STACK_SIZE = 128
! ----- Relative tolerance on distances in weighted query (candidates must never be missed)
    real(kind=8), parameter :: QUERY_TOLE = 1.d-8
! ==================================================================================================
contains
! --------------------------------------------------------------------------------------------------
!
! kdSplitRange
!
! Split range [lo, hi] of points around the median (position mid = (lo+hi)/2) along the direction
! with the largest extent, with a selection algorithm (Wirth). On output:
! perm(lo:mid-1) <= perm(mid) <= perm(mid+1:hi) for the chosen direction
!
! In  coorIni          : coordinates of points (3 by point) in input order
! IO  perm             : permutation of points
! In  lo, hi           : range to split
! Out dime             : direction of split
! Out boxMini, boxMaxi : box of points of the range
!
! --------------------------------------------------------------------------------------------------
    subroutine kdSplitRange(coorIni, perm, lo, hi, dime, boxMini, boxMaxi)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        real(kind=8), intent(in) :: coorIni(:)
        integer(kind=8), intent(inout) :: perm(:)
        integer(kind=8), intent(in) :: lo, hi
        integer(kind=8), intent(out) :: dime
        real(kind=8), intent(out) :: boxMini(3), boxMaxi(3)
! ----- Local
        integer(kind=8) :: mid, l, r, i, j, iDime, tmp
        real(kind=8) :: ampli, ampliMaxi, pivot
!   ------------------------------------------------------------------------------------------------
!
! ----- Direction with the largest extent
        boxMini = huge(1.d0)
        boxMaxi = -huge(1.d0)
        do i = lo, hi
            do iDime = 1, 3
                boxMini(iDime) = min(boxMini(iDime), coorIni(3*(perm(i)-1)+iDime))
                boxMaxi(iDime) = max(boxMaxi(iDime), coorIni(3*(perm(i)-1)+iDime))
            end do
        end do
        dime = 1
        ampliMaxi = boxMaxi(1)-boxMini(1)
        do iDime = 2, 3
            ampli = boxMaxi(iDime)-boxMini(iDime)
            if (ampli .gt. ampliMaxi) then
                dime = iDime
                ampliMaxi = ampli
            end if
        end do

! ----- Median by selection
        mid = (lo+hi)/2
        l = lo
        r = hi
        do while (l .lt. r)
            pivot = coorIni(3*(perm(mid)-1)+dime)
            i = l
            j = r
            do
                do while (coorIni(3*(perm(i)-1)+dime) .lt. pivot)
                    i = i+1
                end do
                do while (pivot .lt. coorIni(3*(perm(j)-1)+dime))
                    j = j-1
                end do
                if (i .le. j) then
                    tmp = perm(i)
                    perm(i) = perm(j)
                    perm(j) = tmp
                    i = i+1
                    j = j-1
                end if
                if (i .gt. j) exit
            end do
            if (j .lt. mid) l = i
            if (mid .lt. i) r = j
        end do
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! kdTreeBuildCore
!
! Build kd-tree (common part). Cost: O(n log n)
!
! In  nbPoint          : number of points
! In  listId           : identifier of points
! In  coorIni          : coordinates of points (3 by point) in input order
! In  weightIni        : weight of points (only used if withAggr)
! In  withAggr         : weighted tree (with box and maximum weight of subtrees)
! Out tree             : kd-tree (to free with kdTreeFree)
!
! --------------------------------------------------------------------------------------------------
    subroutine kdTreeBuildCore(nbPoint, listId, coorIni, weightIni, withAggr, tree)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: nbPoint, listId(nbPoint)
        real(kind=8), intent(in) :: coorIni(:), weightIni(:)
        aster_logical, intent(in) :: withAggr
        type(PAIR_KDTREE), intent(out) :: tree
! ----- Local
        integer(kind=8), pointer :: perm(:) => null()
        integer(kind=8) :: stackLo(STACK_SIZE), stackHi(STACK_SIZE), nbStack
        integer(kind=8) :: lo, hi, mid, i, iPoint, iDime, dime
        real(kind=8) :: boxMini(3), boxMaxi(3), weightMaxi
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(nbPoint .ge. 1)
        tree%nbPoint = nbPoint
        AS_ALLOCATE(vi=perm, size=nbPoint)
        AS_ALLOCATE(vr=tree%coor, size=3*nbPoint)
        AS_ALLOCATE(vi=tree%numeNode, size=nbPoint)
        AS_ALLOCATE(vi=tree%rank, size=nbPoint)
        AS_ALLOCATE(vi=tree%splitDim, size=nbPoint)
        if (withAggr) then
            AS_ALLOCATE(vr=tree%weight, size=nbPoint)
            AS_ALLOCATE(vr=tree%subMini, size=3*nbPoint)
            AS_ALLOCATE(vr=tree%subMaxi, size=3*nbPoint)
            AS_ALLOCATE(vr=tree%subWeight, size=nbPoint)
        end if
        do iPoint = 1, nbPoint
            perm(iPoint) = iPoint
        end do

! ----- Split ranges recursively (with a stack) around the median
        nbStack = 1
        stackLo(1) = 1
        stackHi(1) = nbPoint
        do while (nbStack .gt. 0)
            lo = stackLo(nbStack)
            hi = stackHi(nbStack)
            nbStack = nbStack-1
            if (lo .gt. hi) cycle

! --------- Leaf
            if (lo .eq. hi) then
                tree%splitDim(lo) = 1
                if (withAggr) then
                    do iDime = 1, 3
                        tree%subMini(3*(lo-1)+iDime) = coorIni(3*(perm(lo)-1)+iDime)
                        tree%subMaxi(3*(lo-1)+iDime) = coorIni(3*(perm(lo)-1)+iDime)
                    end do
                    tree%subWeight(lo) = weightIni(perm(lo))
                end if
                cycle
            end if

! --------- Node
            call kdSplitRange(coorIni, perm, lo, hi, dime, boxMini, boxMaxi)
            mid = (lo+hi)/2
            tree%splitDim(mid) = dime
            if (withAggr) then
                weightMaxi = -huge(1.d0)
                do i = lo, hi
                    weightMaxi = max(weightMaxi, weightIni(perm(i)))
                end do
                do iDime = 1, 3
                    tree%subMini(3*(mid-1)+iDime) = boxMini(iDime)
                    tree%subMaxi(3*(mid-1)+iDime) = boxMaxi(iDime)
                end do
                tree%subWeight(mid) = weightMaxi
            end if

! --------- Next ranges
            ASSERT(nbStack+2 .le. STACK_SIZE)
            if (mid+1 .le. hi) then
                nbStack = nbStack+1
                stackLo(nbStack) = mid+1
                stackHi(nbStack) = hi
            end if
            if (lo .le. mid-1) then
                nbStack = nbStack+1
                stackLo(nbStack) = lo
                stackHi(nbStack) = mid-1
            end if
        end do

! ----- Store points in tree order
        do i = 1, nbPoint
            do iDime = 1, 3
                tree%coor(3*(i-1)+iDime) = coorIni(3*(perm(i)-1)+iDime)
            end do
            tree%numeNode(i) = listId(perm(i))
            tree%rank(i) = perm(i)
            if (withAggr) then
                tree%weight(i) = weightIni(perm(i))
            end if
        end do

        AS_DEALLOCATE(vi=perm)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! kdTreeBuildNodes
!
! Build kd-tree from nodes of mesh
!
! In  nbPoint          : number of nodes
! In  listNode         : list of nodes
! In  nodeCoor         : coordinates of all nodes of mesh (3 by node)
! Out tree             : kd-tree (to free with kdTreeFree)
!
! --------------------------------------------------------------------------------------------------
    subroutine kdTreeBuildNodes(nbPoint, listNode, nodeCoor, tree)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: nbPoint, listNode(nbPoint)
        real(kind=8), intent(in) :: nodeCoor(:)
        type(PAIR_KDTREE), intent(out) :: tree
! ----- Local
        real(kind=8), pointer :: coorIni(:) => null()
        real(kind=8) :: weightNone(1)
        integer(kind=8) :: iPoint, iDime
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(nbPoint .ge. 1)
        AS_ALLOCATE(vr=coorIni, size=3*nbPoint)
        do iPoint = 1, nbPoint
            do iDime = 1, 3
                coorIni(3*(iPoint-1)+iDime) = nodeCoor(3*(listNode(iPoint)-1)+iDime)
            end do
        end do
        weightNone = 0.d0
        call kdTreeBuildCore(nbPoint, listNode, coorIni, weightNone, ASTER_FALSE, tree)
        AS_DEALLOCATE(vr=coorIni)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! kdTreeBuildWeighted
!
! Build kd-tree from weighted points (barycenters of cells with their diameter)
!
! In  nbPoint          : number of points
! In  listId           : identifier of points
! In  coorPoint        : coordinates of points (3 by point)
! In  weightPoint      : weight of points (>= 0)
! Out tree             : kd-tree (to free with kdTreeFree)
!
! --------------------------------------------------------------------------------------------------
    subroutine kdTreeBuildWeighted(nbPoint, listId, coorPoint, weightPoint, tree)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: nbPoint, listId(nbPoint)
        real(kind=8), intent(in) :: coorPoint(3*nbPoint), weightPoint(nbPoint)
        type(PAIR_KDTREE), intent(out) :: tree
!   ------------------------------------------------------------------------------------------------
!
        call kdTreeBuildCore(nbPoint, listId, coorPoint, weightPoint, ASTER_TRUE, tree)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! kdTreeNearest
!
! Closest node of a point. Same result as a linear search in the list of nodes used to build the
! tree (when several nodes are at the same distance, the first of the list is chosen)
!
! In  tree             : kd-tree
! In  point            : coordinates of point
! Out nodeNearest      : closest node
!
! --------------------------------------------------------------------------------------------------
    subroutine kdTreeNearest(tree, point, nodeNearest)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(PAIR_KDTREE), intent(in) :: tree
        real(kind=8), intent(in) :: point(3)
        integer(kind=8), intent(out) :: nodeNearest
! ----- Local
        integer(kind=8) :: stackLo(STACK_SIZE), stackHi(STACK_SIZE), nbStack
        real(kind=8) :: stackBound(STACK_SIZE)
        integer(kind=8) :: lo, hi, mid, dime, iDime, rankBest
        real(kind=8) :: bound2, dist2, dist2Best, diff
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(tree%nbPoint .ge. 1)
        nodeNearest = 0
        dist2Best = huge(1.d0)
        rankBest = huge(rankBest)

! ----- Ranges to explore (with a lower bound of distance to points of range)
        nbStack = 1
        stackLo(1) = 1
        stackHi(1) = tree%nbPoint
        stackBound(1) = 0.d0
        do while (nbStack .gt. 0)
            lo = stackLo(nbStack)
            hi = stackHi(nbStack)
            bound2 = stackBound(nbStack)
            nbStack = nbStack-1
            if (bound2 .gt. dist2Best) cycle

! --------- Go down in tree on the side of the point, keep the other side for later
            do while (lo .le. hi)
                mid = (lo+hi)/2
                dist2 = 0.d0
                do iDime = 1, 3
                    dist2 = dist2+(point(iDime)-tree%coor(3*(mid-1)+iDime))**2
                end do
                if (dist2 .lt. dist2Best .or. &
                    (dist2 .eq. dist2Best .and. tree%rank(mid) .lt. rankBest)) then
                    dist2Best = dist2
                    rankBest = tree%rank(mid)
                    nodeNearest = tree%numeNode(mid)
                end if
                if (lo .eq. hi) exit
                dime = tree%splitDim(mid)
                diff = point(dime)-tree%coor(3*(mid-1)+dime)
                ASSERT(nbStack+1 .lt. STACK_SIZE)
                if (diff .le. 0.d0) then
                    if (mid+1 .le. hi) then
                        nbStack = nbStack+1
                        stackLo(nbStack) = mid+1
                        stackHi(nbStack) = hi
                        stackBound(nbStack) = max(bound2, diff*diff)
                    end if
                    hi = mid-1
                else
                    if (lo .le. mid-1) then
                        nbStack = nbStack+1
                        stackLo(nbStack) = lo
                        stackHi(nbStack) = mid-1
                        stackBound(nbStack) = max(bound2, diff*diff)
                    end if
                    lo = mid+1
                end if
            end do
        end do
        ASSERT(nodeNearest .ne. 0)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! kdTreeQueryWeighted
!
! Points P of a weighted tree such that distance(P, point) < factor * max(weight(P), weight).
! The result never misses a point (tolerance is relaxed, so a point at the limit can be returned).
! Points are given by their position in the list used to build the tree, in increasing order.
!
! In  tree             : weighted kd-tree
! In  point            : coordinates of point
! In  weight           : weight of point
! In  factor           : factor of distance
! Out nbFound          : number of points found
! Out listFound        : positions of points found (in list used to build the tree)
!
! --------------------------------------------------------------------------------------------------
    subroutine kdTreeQueryWeighted(tree, point, weight, factor, nbFound, listFound)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(PAIR_KDTREE), intent(in) :: tree
        real(kind=8), intent(in) :: point(3), weight, factor
        integer(kind=8), intent(out) :: nbFound
        integer(kind=8), intent(out) :: listFound(tree%nbPoint)
! ----- Local
        integer(kind=8) :: stackLo(STACK_SIZE), stackHi(STACK_SIZE), nbStack
        integer(kind=8) :: lo, hi, mid, iDime
        real(kind=8) :: gap, distBox2, dist2, radius
!   ------------------------------------------------------------------------------------------------
!
        ASSERT(tree%nbPoint .ge. 1)
        ASSERT(associated(tree%subWeight))
        nbFound = 0
        nbStack = 1
        stackLo(1) = 1
        stackHi(1) = tree%nbPoint
        do while (nbStack .gt. 0)
            lo = stackLo(nbStack)
            hi = stackHi(nbStack)
            nbStack = nbStack-1
            mid = (lo+hi)/2

! --------- Distance to box of range: if too far from all points of range, skip the range
            distBox2 = 0.d0
            do iDime = 1, 3
                gap = max(tree%subMini(3*(mid-1)+iDime)-point(iDime), &
                          point(iDime)-tree%subMaxi(3*(mid-1)+iDime), 0.d0)
                distBox2 = distBox2+gap**2
            end do
            radius = factor*max(tree%subWeight(mid), weight)*(1.d0+QUERY_TOLE)
            if (distBox2 .gt. radius**2) cycle

! --------- Point of node
            dist2 = 0.d0
            do iDime = 1, 3
                dist2 = dist2+(point(iDime)-tree%coor(3*(mid-1)+iDime))**2
            end do
            radius = factor*max(tree%weight(mid), weight)*(1.d0+QUERY_TOLE)
            if (dist2 .le. radius**2) then
                nbFound = nbFound+1
                listFound(nbFound) = tree%rank(mid)
            end if

! --------- Next ranges
            ASSERT(nbStack+2 .le. STACK_SIZE)
            if (mid+1 .le. hi) then
                nbStack = nbStack+1
                stackLo(nbStack) = mid+1
                stackHi(nbStack) = hi
            end if
            if (lo .le. mid-1) then
                nbStack = nbStack+1
                stackLo(nbStack) = lo
                stackHi(nbStack) = mid-1
            end if
        end do

! ----- Same order as the input list
        call kdSortInt(nbFound, listFound)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! kdSortInt / kdSiftDown
!
! Sort integers in increasing order (heap sort)
!
! --------------------------------------------------------------------------------------------------
    subroutine kdSortInt(n, a)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: n
        integer(kind=8), intent(inout) :: a(n)
! ----- Local
        integer(kind=8) :: iHeap, last, tmp, iRoot
!   ------------------------------------------------------------------------------------------------
!
        iRoot = 1
        if (n .le. 1) goto 99
        do iHeap = n/2, 1, -1
            call kdSiftDown(a, n, iHeap)
        end do
        do last = n, 2, -1
            tmp = a(last)
            a(last) = a(1)
            a(1) = tmp
            call kdSiftDown(a, last-1, iRoot)
        end do
99      continue
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
    subroutine kdSiftDown(a, nHeap, root)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        integer(kind=8), intent(in) :: nHeap, root
        integer(kind=8), intent(inout) :: a(nHeap)
! ----- Local
        integer(kind=8) :: r, child, tmp
!   ------------------------------------------------------------------------------------------------
!
        tmp = a(root)
        r = root
        do
            child = 2*r
            if (child .gt. nHeap) exit
            if (child .lt. nHeap) then
                if (a(child) .lt. a(child+1)) child = child+1
            end if
            if (a(child) .le. tmp) exit
            a(r) = a(child)
            r = child
        end do
        a(r) = tmp
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! kdTreeFree
!
! Free kd-tree
!
! IO  tree             : kd-tree
!
! --------------------------------------------------------------------------------------------------
    subroutine kdTreeFree(tree)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        type(PAIR_KDTREE), intent(inout) :: tree
!   ------------------------------------------------------------------------------------------------
!
        if (tree%nbPoint .gt. 0) then
            AS_DEALLOCATE(vr=tree%coor)
            AS_DEALLOCATE(vi=tree%numeNode)
            AS_DEALLOCATE(vi=tree%rank)
            AS_DEALLOCATE(vi=tree%splitDim)
            if (associated(tree%subWeight)) then
                AS_DEALLOCATE(vr=tree%weight)
                AS_DEALLOCATE(vr=tree%subMini)
                AS_DEALLOCATE(vr=tree%subMaxi)
                AS_DEALLOCATE(vr=tree%subWeight)
            end if
        end if
        tree%nbPoint = 0
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
end module
