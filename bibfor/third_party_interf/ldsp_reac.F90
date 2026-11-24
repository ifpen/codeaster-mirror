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

subroutine ldsp_reac(solvbz, matasz, l_reuse)
!
    implicit none
!--------------------------------------------------------------
! BUT : RATTACHER A LA MATRICE MATASZ L'OCCURRENCE MUMPS QUI SERT
!       DE PRECONDITIONNEUR LDLT_SP/LDLT_DP (CF. PCMUMP).
!
!       L'occurrence MUMPS est retrouvee par la SD_SOLVEUR qui lui est
!       propre (SOLVBZ = SLVK(3) de la SD_SOLVEUR du solveur iteratif),
!       et non par le nom de la matrice : celui-ci peut changer d'une
!       resolution a l'autre (nouvelle matrice tangente a chaque
!       iteration de Newton dans MECA_NON_LINE par exemple).
!       Apres l'appel, l'occurrence (si elle existe) est associee a
!       MATASZ, ce qui permet de la reutiliser (RESOUD) ou de la
!       detruire (DETR_MAT) avec le nom de la matrice courante.
!       Une autre occurrence associee a MATASZ (qui n'appartiendrait pas
!       a SOLVBZ) est detruite auparavant pour que le nom reste unique.
!
! IN  : SOLVBZ  : NOM DE LA SD_SOLVEUR DU PRECONDITIONNEUR (SLVK(3))
! IN  : MATASZ  : NOM DE LA MATRICE COURANTE
! OUT : L_REUSE : .TRUE. SI UNE OCCURRENCE APPARTENANT A SOLVBZ EXISTE
!                 ET PEUT ETRE REUTILISEE AVEC MATASZ (MEME NUME_DDL)
!---------------------------------------------------------------
!
#include "asterf_types.h"
#include "asterf.h"
#include "asterfort/amumph.h"
#include "asterfort/assert.h"
#include "asterfort/dismoi.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
!
    character(len=*), intent(in) :: solvbz, matasz
    aster_logical, intent(out) :: l_reuse
!
#ifdef ASTER_HAVE_MUMPS
#include "asterf_mumps.h"
    character(len=19) :: solvbd, matass
    character(len=14) :: nu
    integer(kind=8) :: k, kown, nother, iret
    complex(kind=8) :: cbid
!
    call jemarq()
    solvbd = solvbz
    matass = matasz
    cbid = dcmplx(0.d0, 0.d0)
    l_reuse = ASTER_FALSE
    ASSERT(solvbd .ne. ' ')
!
! - Occurrence owned by the preconditioner solver
    kown = 0
    do k = 1, nmxins
        if (nosols(k) .eq. solvbd) then
            ASSERT(kown .eq. 0)
            kown = k
        end if
    end do
    if (kown .eq. 0) goto 999
!
    if (nomats(kown) .ne. matass) then
! ----- Destroy the other occurrences attached to the current matrix
        nother = 0
        do k = 1, nmxins
            if (nomats(k) .eq. matass) nother = nother+1
        end do
        do k = 1, nother
            call amumph('DETR_MAT', solvbd, matass, [0.d0], [cbid], &
                        ' ', 0_8, iret, .true._1)
        end do
! ----- Attach the owned occurrence to the current matrix
        call dismoi('NOM_NUME_DDL', matass, 'MATR_ASSE', repk=nu)
        ! TODO : check if to factorize again is OK if the numbering of the DOFs has changed
        ! l_reuse = nonus(kown) .eq. nu
        l_reuse = ASTER_TRUE
        nomats(kown) = matass
        nonus(kown) = nu
    else
        l_reuse = ASTER_TRUE
    end if
!
999 continue
    call jedema()
#else
    character(len=1) :: kdummy
    kdummy = solvbz(1:1)//matasz(1:1)
    l_reuse = ASTER_FALSE
#endif
end subroutine
