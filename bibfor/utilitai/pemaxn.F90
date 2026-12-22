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

subroutine pemaxn(resu, nomcha, modele, chpost, nbcmp, nomcmp, nuord, inst, rows)
!
    use postElem_module, only: PostElemRows, reduceExtrema
    implicit none
!
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/indik8.h"
#include "asterc/r8maem.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/cnocns.h"
#include "asterfort/codent.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexatr.h"
#include "asterfort/tbajli.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbexip.h"
#include "asterfort/utmess.h"
#include "asterfort/uttrii.h"
#include "asterfort/int_to_char8.h"
!
    integer(kind=8) :: nbcmp, nuord
    real(kind=8) :: inst
    character(len=8) :: nomcmp(nbcmp), modele
    character(len=19) :: chpost, resu
    character(len=24) :: nomcha
    type(PostElemRows), intent(in) :: rows
!
!
!     OPERATEUR   POST_ELEM
!     TRAITEMENT DU MOT CLE-FACTEUR "MINMAX"
!     ROUTINE D'APPEL : PEMIMA
!
!     BUT : EXTRAIRE LE MIN ET LE MAX D'UNE CMP D'UN CHAMNO
!           ET LES STOCKER DANS LA TABLE
!
!     IN  RESU   : NOM DE LA TABLE
!     IN  NOMCHA : NOM SYMBOLIQUE DU CHAMP DU POST-TRAITEMENT
!     IN  MODELE : NOM DU MODELE
!     IN  CHPOST  : NOM DU CHAMP DU POST-TRAITEMENT
!     IN  NBCMP   : NOMBRE DE COMPOSANTES
!     IN  NOMCMP  : NOM DES COMPOSANTES
!     IN  NUORD   : NUMERO D'ORDRE
!     IN  INST    : INSTANT
!     IN  ROWS    : LIGNES DE LA TABLE
!     ------------------------------------------------------------------
!
    integer(kind=8) :: i, jcnsl, iRow, nbVale, k
    integer(kind=8) :: icmp, nbno, ino, i_no, ima, nume_ma, nbcmpm, nbnoma
    real(kind=8) :: val
    complex(kind=8) :: cbid
    character(len=7) :: chnuno
    character(len=8) :: noma, k8b
    character(len=19), parameter :: cnsout = '&&PEMAXN.CNSOUT'
    aster_logical :: exist, l_pmesh
!
    integer(kind=8) :: map_nucmp(nbcmp)
    real(kind=8) :: mima(2*nbcmp+1)
    character(len=24) :: nompar(4*nbcmp+4), nomax(2*nbcmp+2)
    integer(kind=8), pointer :: connex(:) => null(), loncum(:) => null()
    integer(kind=8), pointer :: cnsd(:) => null()
    integer(kind=8), pointer :: nulg(:) => null()
    character(len=8), pointer :: cnsc(:) => null()
    real(kind=8), pointer :: cnsv(:) => null()
!   DERNIERE LIGNE QUI CONTIENT LE NOEUD
    integer(kind=8), pointer :: last_row(:) => null(), list_no(:) => null()
!   EXTREMA DE LA COMPOSANTE I DE LA LIGNE IROW : INDICE (IROW-1)*NBCMP+I
    real(kind=8), pointer :: vmax(:) => null(), vmin(:) => null()
    integer(kind=8), pointer :: nmax(:) => null(), nmin(:) => null()
!
    call jemarq()
    cbid = (0.d0, 0.d0)
!
    call dismoi('NOM_MAILLA', modele, 'MODELE', repk=noma)
    call dismoi('NB_NO_MAILLA', noma, 'MAILLAGE', repi=nbnoma)
    l_pmesh = isParallelMesh(noma)
    if (l_pmesh) call jeveuo(noma//'.NUNOLG', 'L', vi=nulg)
    call jeveuo(noma//'.CONNEX', 'L', vi=connex)
    call jeveuo(jexatr(noma//'.CONNEX', 'LONCUM'), 'L', vi=loncum)
!
! --- CALCULS DES CHAMPS SIMPLES:
    call cnocns(chpost, 'V', cnsout)
    call jeveuo(cnsout//'.CNSV', 'L', vr=cnsv)
    call jeveuo(cnsout//'.CNSL', 'L', jcnsl)
    call jeveuo(cnsout//'.CNSD', 'L', vi=cnsd)
    call jeveuo(cnsout//'.CNSC', 'L', vk8=cnsc)
    nbcmpm = cnsd(2)
    do i = 1, nbcmp
        map_nucmp(i) = indik8(cnsc, nomcmp(i), 1, nbcmpm)
    end do
!
    nbVale = max(1, nbcmp*rows%nbRow)
    AS_ALLOCATE(vr=vmax, size=nbVale)
    AS_ALLOCATE(vr=vmin, size=nbVale)
    AS_ALLOCATE(vi=nmax, size=nbVale)
    AS_ALLOCATE(vi=nmin, size=nbVale)
    AS_ALLOCATE(vi=list_no, size=nbnoma)
    AS_ALLOCATE(vi=last_row, size=nbnoma)
    vmax(1:nbVale) = -r8maem()
    vmin(1:nbVale) = r8maem()
!
    do iRow = 1, rows%nbRow
! ----- LISTE DES NOEUDS DE LA LIGNE, PAR ORDRE CROISSANT
        nbno = 0
        if (rows%entity(iRow) .eq. 'TOUT') then
            nbno = nbnoma
            do ino = 1, nbno
                list_no(ino) = ino
            end do
        else
            do ima = rows%first(iRow), rows%first(iRow)+rows%nbCell(iRow)-1
                nume_ma = rows%cell(ima)
                if (nume_ma .eq. 0) cycle
                do i_no = loncum(nume_ma), loncum(nume_ma+1)-1
                    ino = connex(i_no)
                    if (last_row(ino) .eq. iRow) cycle
                    last_row(ino) = iRow
                    nbno = nbno+1
                    list_no(nbno) = ino
                end do
            end do
            if (nbno .gt. 1) call uttrii(list_no, nbno)
        end if
!
! ----- RECHERCHE DES EXTREMA EN UNE SEULE PASSE SUR LES NOEUDS
        do i_no = 1, nbno
            ino = list_no(i_no)
            do i = 1, nbcmp
                icmp = map_nucmp(i)
                if (icmp .eq. 0) cycle
                if (.not. zl(jcnsl+(ino-1)*nbcmpm+icmp-1)) cycle
                val = cnsv((ino-1)*nbcmpm+icmp)
                k = (iRow-1)*nbcmp+i
                if (val .gt. vmax(k)) then
                    vmax(k) = val
                    nmax(k) = ino
                end if
                if (val .lt. vmin(k)) then
                    vmin(k) = val
                    nmin(k) = ino
                end if
            end do
        end do
    end do
    call detrsd('CHAM_NO_S', cnsout)
!
! --- LA COMPOSANTE DOIT EXISTER SUR AU MOINS UN SOUS-DOMAINE
    if (l_pmesh) call asmpi_comm_vect('MPI_MAX', 'I', nbval=nbcmp, vi=map_nucmp)
    do i = 1, nbcmp
        if (map_nucmp(i) .eq. 0) call utmess('F', 'CHAMPS_3', sk=nomcmp(i))
    end do
!
! --- NUMEROS GLOBAUX, COMPTES A PARTIR DE 1 (0 : PAS DE VALEUR)
    if (l_pmesh .and. rows%nbRow .gt. 0) then
        do k = 1, nbVale
            if (nmax(k) .ne. 0) nmax(k) = nulg(nmax(k))+1
            if (nmin(k) .ne. 0) nmin(k) = nulg(nmin(k))+1
        end do
        call reduceExtrema('MPI_MAX', nbVale, vmax, nmax)
        call reduceExtrema('MPI_MIN', nbVale, vmin, nmin)
    end if
!
! --- REMPLISSAGE DE LA TABLE
    nompar(1) = 'CHAMP_GD'
    nompar(2) = 'NUME_ORDRE'
    nompar(3) = 'INST'
    mima(1) = inst
    nomax(1) = nomcha
    do iRow = 1, rows%nbRow
        nompar(4) = rows%entity(iRow)
        call tbexip(resu, nompar(4), exist, k8b)
        if (.not. exist) call tbajpa(resu, 1, nompar(4), 'K24')
        nomax(2) = rows%name(iRow)
        if (rows%entity(iRow) .eq. 'TOUT') nomax(2) = 'TOUT'
!
        do i = 1, nbcmp
            k = (iRow-1)*nbcmp+i
            mima(1+2*(i-1)+1) = vmax(k)
            mima(1+2*(i-1)+2) = vmin(k)
            nomax(2+2*(i-1)+1) = ' '
            nomax(2+2*(i-1)+2) = ' '
            if (l_pmesh) then
                if (nmax(k) .ne. 0) then
                    call codent(nmax(k)-1, 'G', chnuno)
                    nomax(2+2*(i-1)+1) = 'N'//chnuno
                end if
                if (nmin(k) .ne. 0) then
                    call codent(nmin(k)-1, 'G', chnuno)
                    nomax(2+2*(i-1)+2) = 'N'//chnuno
                end if
            else
                if (nmax(k) .ne. 0) nomax(2+2*(i-1)+1) = int_to_char8(nmax(k))
                if (nmin(k) .ne. 0) nomax(2+2*(i-1)+2) = int_to_char8(nmin(k))
            end if
            if (iRow .gt. 1) cycle
!
            nompar(4+4*(i-1)+1) = 'MAX_'//nomcmp(i)
            nompar(4+4*(i-1)+2) = 'NO_MAX_'//nomcmp(i)
            nompar(4+4*(i-1)+3) = 'MIN_'//nomcmp(i)
            nompar(4+4*(i-1)+4) = 'NO_MIN_'//nomcmp(i)
            call tbexip(resu, nompar(4+4*(i-1)+1), exist, k8b)
            if (.not. exist) then
                call tbajpa(resu, 1, nompar(4+4*(i-1)+1), 'R')
                call tbajpa(resu, 1, nompar(4+4*(i-1)+2), 'K16')
                call tbajpa(resu, 1, nompar(4+4*(i-1)+3), 'R')
                call tbajpa(resu, 1, nompar(4+4*(i-1)+4), 'K16')
            end if
        end do
        call tbajli(resu, 4+4*nbcmp, nompar, [nuord], mima, [cbid], nomax, 0)
    end do
!
    AS_DEALLOCATE(vr=vmax)
    AS_DEALLOCATE(vr=vmin)
    AS_DEALLOCATE(vi=nmax)
    AS_DEALLOCATE(vi=nmin)
    AS_DEALLOCATE(vi=list_no)
    AS_DEALLOCATE(vi=last_row)
!
    call jedema()
!
end subroutine
