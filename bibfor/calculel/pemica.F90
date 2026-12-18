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
subroutine pemica(field, rows, nbVale, icage, vale)
!
    use postElem_module, only: PostElemRows, getCellValues
    implicit none
!
#include "asterf_types.h"
#include "asterc/r8miem.h"
#include "asterc/r8prem.h"
#include "asterc/r8rddg.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/assert.h"
#include "asterfort/jacobi.h"
#include "asterfort/orien2.h"
!
    character(len=19), intent(in) :: field
    type(PostElemRows), intent(in) :: rows
    integer(kind=8), intent(in) :: nbVale, icage
    real(kind=8), intent(out) :: vale(nbVale, rows%nbRow)
!
!     MASSE, CENTRE DE GRAVITE ET INERTIES DES MAILLES DE CHAQUE LIGNE DE LA TABLE
!     ------------------------------------------------------------------
! IN  : FIELD  : CHAM_ELEM DE L'OPTION MASS_INER OU CARA_GEOM
! IN  : ROWS   : LIGNES DE LA TABLE
! IN  : NBVALE : NOMBRE DE VALEURS PAR LIGNE (16 AU MOINS, 29 SI ICAGE = 1)
! IN  : ICAGE  : 1 POUR L'OPTION CARA_GEOM
! OUT : VALE   : (1) MASSE, (2:4) CENTRE DE GRAVITE G, (5:10) INERTIES EN G, (11:13) INERTIES
!                PRINCIPALES, (14:16) ANGLES NAUTIQUES, (26:29) INTEGRALES DE CARA_GEOM
!     ------------------------------------------------------------------
!
    integer(kind=8), parameter :: nbSum = 8
    integer(kind=8) :: iRow, i, k, nbCmp
    integer(kind=8) :: nbvec, nperm, itype, iordre, nitjac
    real(kind=8) :: masse, dx, dy, dz, vr(29), angl(3), rddg, tol, toldyn
    real(kind=8) :: ar(6), br(6), vecpro(3, 3), valpro(3), v1(3), v2(3), v3(3), jacaux(6)
    real(kind=8) :: epsi
    real(kind=8), pointer :: cellVale(:) => null(), c(:) => null(), sums(:) => null()
!     ------------------------------------------------------------------
!
    ASSERT(nbVale .ge. 16)
    nbCmp = 10
    if (icage .ne. 0) then
        ASSERT(nbVale .ge. 29)
        nbCmp = 12
    end if
    rddg = r8rddg()
    vale = 0.d0
    if (rows%nbRow .eq. 0) goto 999
!
    call getCellValues(field, nbCmp, cellVale)
    AS_ALLOCATE(vr=sums, size=nbSum*rows%nbRow)
!
! --- MASSE ET CENTRE DE GRAVITE
    do iRow = 1, rows%nbRow
        k = nbSum*(iRow-1)
        do i = rows%first(iRow), rows%first(iRow)+rows%nbCell(iRow)-1
            c => cellVale(nbCmp*rows%cell(i)+1:nbCmp*(rows%cell(i)+1))
            sums(k+1) = sums(k+1)+c(1)
            sums(k+2) = sums(k+2)+c(2)*c(1)
            sums(k+3) = sums(k+3)+c(3)*c(1)
            sums(k+4) = sums(k+4)+c(4)*c(1)
        end do
    end do
    if (rows%lParallelMesh) then
        call asmpi_comm_vect('MPI_SUM', 'R', nbval=nbSum*rows%nbRow, vr=sums)
    end if
    do iRow = 1, rows%nbRow
        k = nbSum*(iRow-1)
        vale(1:4, iRow) = sums(k+1:k+4)
        if (abs(vale(1, iRow)) .gt. r8miem()) then
            vale(2:4, iRow) = vale(2:4, iRow)/vale(1, iRow)
        end if
    end do
!
! --- INERTIES AU CENTRE DE GRAVITE
    sums(:) = 0.d0
    do iRow = 1, rows%nbRow
        k = nbSum*(iRow-1)
        do i = rows%first(iRow), rows%first(iRow)+rows%nbCell(iRow)-1
            c => cellVale(nbCmp*rows%cell(i)+1:nbCmp*(rows%cell(i)+1))
            masse = c(1)
            dx = c(2)-vale(2, iRow)
            dy = c(3)-vale(3, iRow)
            dz = c(4)-vale(4, iRow)
            sums(k+1) = sums(k+1)+c(5)+masse*(dy*dy+dz*dz)
            sums(k+2) = sums(k+2)+c(6)+masse*(dx*dx+dz*dz)
            sums(k+3) = sums(k+3)+c(7)+masse*(dx*dx+dy*dy)
            sums(k+4) = sums(k+4)+c(8)+masse*dx*dy
            sums(k+5) = sums(k+5)+c(9)+masse*dx*dz
            sums(k+6) = sums(k+6)+c(10)+masse*dy*dz
            if (icage .ne. 0) then
                sums(k+7) = sums(k+7)+c(11)+dy*(3.0d0*c(5)+c(6))+ &
                            masse*dy*(dx*dx+dy*dy)+2.0d0*dx*c(8)
                sums(k+8) = sums(k+8)+c(12)+dx*(3.0d0*c(6)+c(5))+ &
                            masse*dx*(dx*dx+dy*dy)+2.0d0*dy*c(8)
            end if
        end do
    end do
    if (rows%lParallelMesh) then
        call asmpi_comm_vect('MPI_SUM', 'R', nbval=nbSum*rows%nbRow, vr=sums)
    end if
    AS_DEALLOCATE(vr=cellVale)
!
! --- INERTIES PRINCIPALES
    do iRow = 1, rows%nbRow
        k = nbSum*(iRow-1)
        vr = 0.d0
        vr(1:4) = vale(1:4, iRow)
        vr(5:10) = sums(k+1:k+6)
        vr(26:27) = sums(k+7:k+8)
        nbvec = 3
        epsi = r8miem()+r8prem()*abs(vr(1))*dot_product(vr(2:4), vr(2:4))
        if (all(abs(vr(5:10)) .lt. epsi)) then
            vr(26:27) = 0.d0
        else
!        LORS DE LA CONSTRUCTION DE LA MATRICE D'INERTIE,
!        ON RAJOUTE DES MOINS SUR LES TERMES EXTRA_DIAGONAUX
            ar(1) = vr(5)
            ar(2) = -vr(8)
            ar(3) = -vr(9)
            ar(4) = vr(6)
            ar(5) = -vr(10)
            ar(6) = vr(7)
            br(1) = 1.d0
            br(2) = 0.d0
            br(3) = 0.d0
            br(4) = 1.d0
            br(5) = 0.d0
            br(6) = 1.d0
            nperm = 12
            tol = 1.d-10
            toldyn = 1.d-2
            itype = 0
            iordre = 0
            call jacobi(nbvec, nperm, tol, toldyn, ar, &
                        br, vecpro, valpro, jacaux, nitjac, &
                        itype, iordre)
            v1(1) = 0.d0
            v1(2) = 0.d0
            v1(3) = 0.d0
            v2(1) = vecpro(1, 1)
            v2(2) = vecpro(2, 1)
            v2(3) = vecpro(3, 1)
            v3(1) = vecpro(1, 2)
            v3(2) = vecpro(2, 2)
            v3(3) = vecpro(3, 2)
            call orien2(v1, v2, v3, angl)
            vr(11) = valpro(1)
            vr(12) = valpro(2)
            vr(13) = valpro(3)
            vr(14) = angl(1)*rddg
            vr(15) = angl(2)*rddg
            vr(16) = angl(3)*rddg
            if (icage .ne. 0) then
                vr(28) = -sin(angl(1))*vr(27)+cos(angl(1))*vr(26)
                vr(29) = cos(angl(1))*vr(27)+sin(angl(1))*vr(26)
            end if
        end if
        vale(1:nbVale, iRow) = vr(1:nbVale)
    end do
    AS_DEALLOCATE(vr=sums)
!
999 continue
end subroutine
