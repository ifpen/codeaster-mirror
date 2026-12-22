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

subroutine pebpct(rows, iRow, chams, tych, cespoi, nomcmp, nbintv, &
                  lbornes, borne, norme, lseuil, seuil, borpct, voltot)
!
    use postElem_module, only: PostElemRows
    implicit none
!
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/indik8.h"
#include "asterc/r8maem.h"
#include "asterc/r8miem.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/assert.h"
#include "asterfort/cesexi.h"
#include "asterfort/jedema.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/utmess.h"
!
    type(PostElemRows), intent(in) :: rows
    integer(kind=8), intent(in) :: iRow, nbintv
    character(len=19), intent(in) :: chams, cespoi
    character(len=4), intent(in) :: tych
    character(len=8), intent(in) :: nomcmp, norme
    aster_logical, intent(in) :: lbornes, lseuil
    real(kind=8), intent(in) :: borne(2), seuil
    real(kind=8), intent(out) :: borpct(3, nbintv), voltot
!
!     OPERATEUR :  POST_ELEM
!     TRAITEMENT DU MOT CLE-FACTEUR : "VOLUMOGRAMME"
!
!     BUT :  DETERMINE LES BORNES INF ET SUP DE CHAQUE INTERVALLE
!            AINSI QUE LA DISTRIBUTION VOLUMIQUE OU SURFACIQUE
!            DE LA COMPOSANTE POUR CHAQUE INTERVALLE
!
!     IN :
!          ROWS, IROW = LIGNES DE LA TABLE ET LIGNE A CALCULER
!          CHAMS   =  CHAMP SIMPLE (' ' SI LE SOUS-DOMAINE N'A AUCUNE MAILLE A CONSIDERER)
!          TYCH    =  TYPE DU CHAMP (ELGA, ELNO, ELEM)
!          CESPOI  =  POIDS DES POINTS (VOIR CHPOND)
!          NOMCMP  =  NOM DE LA COMPOSANTE
!          NBINTV  =  NOMBRE D'INTERVALLES
!          LBORNES, BORNE = BORNES MIN/MAX FOURNIES PAR L'UTILISATEUR
!          NORME   =  VOLUME CALCULE RELATIF OU ABSOLU
!          LSEUIL, SEUIL = SEUIL FOURNI PAR L'UTILISATEUR (AU LIEU DE NB_INTERV)
!     OUT :
!          BORPCT  =  POUR CHAQUE INTERVALLE: (1) : LA BORNE INF
!                                             (2) : LA BORNE SUP
!                                             (3) : LE POURCENTAGE VOLUMIQUE
!          VOLTOT  =  VOLUME TOTAL CONCERNE PAR LE FILTRE
!
!     ------------------------------------------------------------------
!
    integer(kind=8) :: i, j, k, imil, iCell, ima, ipt, ispt, nbpt, nbsp, iad
    integer(kind=8) :: jcesl, jcesd, jpoil, jpoid, ncmpm, nucmp, nbval
    real(kind=8) :: pas, p0, valmin, valmax, pdiv
    character(len=8), pointer :: cesc(:) => null()
    real(kind=8), pointer :: pdsm(:) => null()
    real(kind=8), pointer :: cesv(:) => null()
    real(kind=8), pointer :: poiv(:) => null()
    real(kind=8), pointer :: val(:) => null()
    real(kind=8), pointer :: vol(:) => null()
    real(kind=8), pointer :: distri(:) => null()
!     ------------------------------------------------------------------
!
    call jemarq()
!
    borpct = 0.d0
    nucmp = 0
    nbval = 0
    voltot = 0.d0
    valmin = r8maem()
    valmax = -r8maem()
    AS_ALLOCATE(vr=distri, size=nbintv)
!
    k = 1
    if (chams .ne. ' ') then
        call jeveuo(chams//'.CESD', 'L', jcesd)
        k = max(1, rows%nbCell(iRow)*zi(jcesd+2)*zi(jcesd+3))
    end if
    AS_ALLOCATE(vr=val, size=k)
    AS_ALLOCATE(vr=vol, size=k)
!
    if (chams .ne. ' ') then
        call jeveuo(chams//'.CESV', 'L', vr=cesv)
        call jeveuo(chams//'.CESL', 'L', jcesl)
        call jeveuo(chams//'.CESC', 'L', vk8=cesc)
        call jelira(chams//'.CESC', 'LONMAX', ncmpm)
        nucmp = indik8(cesc, nomcmp, 1, ncmpm)
        call jeveuo(cespoi//'.CESV', 'L', vr=poiv)
        call jeveuo(cespoi//'.CESL', 'L', jpoil)
        call jeveuo(cespoi//'.CESD', 'L', jpoid)
        if (tych .ne. 'ELGA') call jeveuo(cespoi//'.PDSM', 'L', vr=pdsm)
!
! ----- VALEURS DE LA COMPOSANTE (VAL) ET VOLUME*POIDS (VOL) ASSOCIE
        do iCell = rows%first(iRow), rows%first(iRow)+rows%nbCell(iRow)-1
            ima = rows%cell(iCell)
            if (ima .eq. 0 .or. nucmp .eq. 0) cycle
            nbpt = zi(jcesd-1+5+4*(ima-1)+1)
            nbsp = zi(jcesd-1+5+4*(ima-1)+2)
            do ipt = 1, nbpt
                do ispt = 1, nbsp
                    call cesexi('C', jcesd, jcesl, ima, ipt, &
                                ispt, nucmp, iad)
                    if (iad .le. 0) cycle
                    if (lbornes) then
                        if (cesv(iad) .lt. borne(1) .or. cesv(iad) .gt. borne(2)) cycle
                    end if
                    nbval = nbval+1
                    val(nbval) = cesv(iad)
                    if (tych .eq. 'ELGA') then
                        call cesexi('C', jpoid, jpoil, ima, ipt, &
                                    ispt, 1, iad)
                        ASSERT(iad .gt. 0)
                        vol(nbval) = poiv(iad)
                    else if (tych .eq. 'ELEM') then
                        ASSERT(nbpt .eq. 1)
                        vol(nbval) = pdsm(ima)
                    else if (tych .eq. 'ELNO') then
                        vol(nbval) = pdsm((ima-1)*nbsp+ispt)/nbpt
                    end if
                    voltot = voltot+vol(nbval)
                    valmin = min(valmin, val(nbval))
                    valmax = max(valmax, val(nbval))
                end do
            end do
        end do
    end if
!
    if (rows%lParallelMesh) then
        call asmpi_comm_vect('MPI_MAX', 'I', sci=nucmp)
        call asmpi_comm_vect('MPI_SUM', 'R', scr=voltot)
        call asmpi_comm_vect('MPI_MIN', 'R', scr=valmin)
        call asmpi_comm_vect('MPI_MAX', 'R', scr=valmax)
    end if
    if (nucmp .le. 0) then
        call utmess('F', 'CHAMPS_3', sk=nomcmp)
    end if
!
! --- DETERMINATION DES INTERVALLES
!
    if (lbornes) then
        valmin = borne(1)
        valmax = borne(2)
!     CAS OU AUCUNE VALEUR N'A ETE TROUVEE
    else if (valmax .le. valmin+r8miem()) then
        borpct(3, :) = 100.d0/nbintv
        goto 100
    end if
!
    if (lseuil) then
        ASSERT(nbintv .eq. 2)
        borpct(1:2, 1) = [valmin, seuil]
        borpct(1:2, 2) = [seuil, valmax]
    else
        p0 = valmin
        pas = (valmax-valmin)/nbintv
        do i = 1, nbintv
            borpct(1:2, i) = [p0, p0+pas]
            p0 = p0+pas
        end do
    end if
!
! --- VOLUME DE CHAQUE INTERVALLE : INTERVALLE DE CHAQUE VALEUR PAR DICHOTOMIE
    do j = 1, nbval
        i = 1
        k = nbintv
        do while (i .lt. k)
            imil = (i+k)/2
            if (val(j) .lt. borpct(2, imil)) then
                k = imil
            else
                i = imil+1
            end if
        end do
        distri(i) = distri(i)+vol(j)
    end do
    if (rows%lParallelMesh) call asmpi_comm_vect('MPI_SUM', 'R', nbval=nbintv, vr=distri)
!
    pdiv = 1.d2
    if (norme(1:7) .eq. 'RELATIF') pdiv = voltot
    do i = 1, nbintv
        borpct(3, i) = 100*distri(i)/pdiv
    end do
!
100 continue
!
    AS_DEALLOCATE(vr=val)
    AS_DEALLOCATE(vr=vol)
    AS_DEALLOCATE(vr=distri)
!
    call jedema()
!
end subroutine
