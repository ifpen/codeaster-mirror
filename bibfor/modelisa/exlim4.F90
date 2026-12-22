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

subroutine exlim4(motfaz, base, ligrel, ligrelOut, cellExtra)
    implicit none
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/getexm.h"
#include "asterc/getfac.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/assert.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/dismoi.h"
#include "asterfort/exlim2.h"
#include "asterfort/getvtx.h"
#include "asterfort/gnomsd.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedetr.h"
#include "asterfort/jelira.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnum.h"
#include "asterfort/nbgrel.h"
#include "asterfort/reliem1.h"
#include "asterfort/wkvect.h"
    character(len=*) :: motfaz, base
    character(len=19) :: ligrel, ligrelOut
    integer(kind=8), optional, intent(out) :: cellExtra
! ======================================================================
! BUT  :  SCRUTER LES MOTS CLE TOUT/GROUP_MA/MAILLE POUR CREER
!         UN LIGREL "REDUIT" A PARTIR DU LIGREL
!
! LA DIFFERENCE AVEC EXLIMA.F EST QUE CETTE ROUTINE SCRUTE TOUTES LES
! OCCURENCES DE MOTFAZ ET DETERMINE L'EVELOPPE DE LA LISTE DES MAILLES
!
! IN  : ligrel : NOM DU LIGREL
!
! OUT/JXOUT   : ligrelOut  : LIGREL REDUIT
!     ATTENTION :
!          - LE NOM DE LIGREL EST TOUJOURS "OUT"
!          - PARFOIS ON REND LIGRELOUT=LIGREL
!             - ALORS ON NE TIENT DONC PAS COMPTE DE 'BASE'
!             - IL NE FAUT PAS LE DETRUIRE !
!          - PARFOIS ON EN CREE UN NOUVEAU SUR LA BASE 'BASE'
!             - LE NOM DU LIGRELOUT EST OBTENU PAR GNOMSD
! OUT : cellExtra : MAILLE NON SELECTIONNEE GARDEE DANS LIGRELOUT (0 SI AUCUNE)
!     -----------------------------------------------------------------
!
    integer(kind=8) :: n1, nbma, nocc, nbmat, iocc
    integer(kind=8) :: k, i, numa, jlima, dimloc, dimglo, choix
    character(len=8) :: noma, k8bid
    character(len=16) :: motfac, motcle(2), typmcl(2)
    character(len=19) :: ligr
    character(len=24) :: noojb
    integer(kind=8), pointer :: lima1(:) => null()
    integer(kind=8), pointer :: vnuma(:) => null()
    integer(kind=8), pointer :: liel(:) => null()
    integer(kind=8), pointer :: typmail(:) => null()
    integer(kind=8), pointer :: tmdim(:) => null()
    aster_logical :: lExtra
!     -----------------------------------------------------------------
!
    motfac = motfaz
    if (present(cellExtra)) cellExtra = 0
    ASSERT(motfac .ne. ' ')
    call getfac(motfac, nocc)
    ASSERT(nocc .gt. 0)
!
!
    ligr = ligrel
!
    call dismoi('NOM_MAILLA', ligr, 'LIGREL', repk=noma)
    call dismoi('NB_MA_MAILLA', noma, 'MAILLAGE', repi=nbmat)
    ASSERT(nbmat .gt. 0)
!
!
!
!
!     --  SI ON DOIT TOUT PRENDRE , LIGREL = LIGRMO
!     ------------------------------------------------------
    if (getexm(motfac, 'TOUT') .eq. 1) then
        do iocc = 1, nocc
            call getvtx(motfac, 'TOUT', iocc=iocc, scal=k8bid, nbret=n1)
            if (n1 .eq. 1) goto 60
        end do
    end if
!
!
!
!     -- ON STOCKE DANS .NUMA, LES NUMEROS DES MAILLES DES DIFFERENTES
!        OCCURRENCES :
!     ----------------------------------------------------------------
    AS_ALLOCATE(vi=vnuma, size=nbmat)
    lExtra = present(cellExtra) .and. isParallelMesh(noma)
!
    motcle(1) = 'GROUP_MA'
    motcle(2) = 'MAILLE'
    typmcl(1) = 'GROUP_MA'
    typmcl(2) = 'MAILLE'
!
    do iocc = 1, nocc
        call reliem1(ligrel, noma, 'NU_MAILLE', motfac, iocc, &
                     2, motcle, typmcl, '&&EXLIM3.LIMA1', nbma)
        if (nbma .eq. 0 .and. lExtra) cycle
        ASSERT(nbma .gt. 0)
        call jeveuo('&&EXLIM3.LIMA1', 'L', vi=lima1)
        do k = 1, nbma
            numa = lima1(k)
            vnuma(numa) = 1
        end do
        call jedetr('&&EXLIM3.LIMA1')
    end do
!   -- si un sous-domaine n'a pas de maille selectionnee de la dimension des autres sous-domaines,
!      il garde une maille de plus grande dimension (l'option doit y etre calculee), a exclure des
!      sommes sur ligrelOut
    if (lExtra) then
        call jeveuo(noma//'.TYPMAIL', 'L', vi=typmail)
        call jeveuo('&CATA.TM.TMDIM', 'L', vi=tmdim)
        dimloc = -1
        do k = 1, nbmat
            if (vnuma(k) .eq. 1) dimloc = max(dimloc, tmdim(typmail(k)))
        end do
        dimglo = dimloc
        call asmpi_comm_vect('MPI_MAX', 'I', sci=dimglo)
        if (dimloc .lt. dimglo) then
            choix = -1
            numa = 0
            do k = 1, nbgrel(ligr)
                call jeveuo(jexnum(ligr//'.LIEL', k), 'L', vi=liel)
                call jelira(jexnum(ligr//'.LIEL', k), 'LONMAX', nbma)
                do i = 1, nbma-1
                    if (liel(i) .le. 0) cycle
                    n1 = tmdim(typmail(liel(i)))
                    if (n1 .le. choix) cycle
                    choix = n1
                    numa = liel(i)
                end do
            end do
            ASSERT(numa .gt. 0)
            vnuma(numa) = 1
            cellExtra = numa
        end if
    end if
!
!
!     -- ON FABRIQUE LA LISTE DES NUMEROS DE MAILLES POUR EXLIM1 :
!     ------------------------------------------------------------
    nbma = 0
    do k = 1, nbmat
        if (vnuma(k) .eq. 1) nbma = nbma+1
    end do
    call wkvect('&&EXLIM3.LIMA', 'V V I', nbma, jlima)
    nbma = 0
    do k = 1, nbmat
        if (vnuma(k) .eq. 1) then
            nbma = nbma+1
            zi(jlima-1+nbma) = k
        end if
    end do
    AS_DEALLOCATE(vi=vnuma)
!
!
!
!
! --- CREATION DU LIGREL
!     ---------------------------------
    noojb = '12345678.LIGR000000.LIEL'
    call gnomsd(' ', noojb, 14, 19)
    ligrelOut = noojb(1:19)
    call exlim2(zi(jlima), nbma, ligrel, base, ligrelOut)
    call jedetr('&&EXLIM3.LIMA')
    goto 70
!
!
60  continue
    ligrelOut = ligrel
!
70  continue
!
!
end subroutine
