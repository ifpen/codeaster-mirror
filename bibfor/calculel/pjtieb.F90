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
subroutine pjtieb(icand, ibest, nbno, stride, conn, geom, lless)
!
    implicit none
!
#include "asterf_types.h"
!
    integer(kind=8), intent(in) :: icand, ibest, nbno, stride, conn(*)
    real(kind=8), intent(in) :: geom(*)
    aster_logical, intent(out) :: lless
!
! ------------------------------------------------------------------
! BUT : DEPARTAGER DEUX ELEMENTS A LA MEME DISTANCE DU NOEUD A PROJETER,
!       INDEPENDAMMENT DE LA NUMEROTATION DES MAILLES : ON RETIENT CELUI
!       DONT LE CENTRE DE GRAVITE A LE PLUS PETIT X, PUIS Y, PUIS Z
! ------------------------------------------------------------------
!     ARGUMENTS:
! ICAND  IN   I   : NUMERO DE L'ELEMENT CANDIDAT
! IBEST  IN   I   : NUMERO DU MEILLEUR ELEMENT COURANT
! NBNO   IN   I   : NOMBRE DE NOEUDS DES ELEMENTS
! STRIDE IN   I   : TAILLE D'UN ELEMENT DANS CONN
!                   (CONN(1+STRIDE*(I-1)+K) : K-EME NOEUD DE L'ELEMENT I)
! CONN   IN   I   : CONNECTIVITE ('&&PJXXCO.TRIA3', '.TETR4', '.SEG2')
! GEOM   IN   R   : COORDONNEES DES NOEUDS (3 COMPOSANTES PAR NOEUD)
! LLESS  OUT  L   : .TRUE. SI LE CANDIDAT REMPLACE LE MEILLEUR ELEMENT
! ------------------------------------------------------------------
!
    real(kind=8) :: gcand(3), gbest(3)
    integer(kind=8) :: kdim, knode
!
!     ------------------------------------------------------------------
!
    gcand(:) = 0.d0
    gbest(:) = 0.d0
    do knode = 1, nbno
        do kdim = 1, 3
            gcand(kdim) = gcand(kdim)+geom(3*(conn(1+stride*(icand-1)+knode)-1)+kdim)
            gbest(kdim) = gbest(kdim)+geom(3*(conn(1+stride*(ibest-1)+knode)-1)+kdim)
        end do
    end do
!
    lless = ASTER_FALSE
    do kdim = 1, 3
        if (gcand(kdim) .lt. gbest(kdim)) then
            lless = ASTER_TRUE
            exit
        else if (gcand(kdim) .gt. gbest(kdim)) then
            exit
        end if
    end do
!
end subroutine
