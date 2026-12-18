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

subroutine pemaxe(resu, nomcha, modele, chpost, nbcmp, nomcmp, nuord, inst, rows)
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
#include "asterfort/celces.h"
#include "asterfort/cesexi.h"
#include "asterfort/codent.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedema.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/tbajli.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbexip.h"
#include "asterfort/int_to_char8.h"
#include "asterfort/utmess.h"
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
!     BUT : EXTRAIRE LE MIN ET LE MAX D'UNE CMP D'UN CHAMELEM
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
    integer(kind=8) :: i, jcesl, jcesd, ncmpm, iRow, nbVale, k
    integer(kind=8) :: ipt, nbsp, nbpt, icmp, ima, nume_ma, iad
    real(kind=8) :: val
    complex(kind=8) :: cbid
    character(len=7) :: chnuma
    character(len=8) :: noma, k8b
    character(len=19), parameter :: cesout = '&&PEMAXE.CESOUT'
    aster_logical :: exist, l_pmesh
!
    real(kind=8) :: mima(2*nbcmp+1)
    integer(kind=8) :: t_vi(2*nbcmp+1), map_nucmp(nbcmp)
    character(len=24) :: nompar(6*nbcmp+4), mamax(2*nbcmp+2)
    character(len=8), pointer :: cesc(:) => null()
    real(kind=8), pointer :: cesv(:) => null()
!   EXTREMA DE LA COMPOSANTE I DE LA LIGNE IROW : INDICE (IROW-1)*NBCMP+I
    real(kind=8), pointer :: vmax(:) => null(), vmin(:) => null()
    integer(kind=8), pointer :: nmax(:) => null(), nmin(:) => null()
    integer(kind=8), pointer :: pmax(:) => null(), pmin(:) => null()
!
    call jemarq()
    cbid = (0.d0, 0.d0)
!
    call dismoi('NOM_MAILLA', modele, 'MODELE', repk=noma)
    l_pmesh = isParallelMesh(noma)
!
! --- CALCULS DES CHAMPS SIMPLES:
    call celces(chpost, 'V', cesout)
    call jeveuo(cesout//'.CESV', 'L', vr=cesv)
    call jeveuo(cesout//'.CESL', 'L', jcesl)
    call jeveuo(cesout//'.CESD', 'L', jcesd)
    call jeveuo(cesout//'.CESC', 'L', vk8=cesc)
    call jelira(cesout//'.CESC', 'LONMAX', ncmpm)
    do i = 1, nbcmp
        map_nucmp(i) = indik8(cesc, nomcmp(i), 1, ncmpm)
    end do
!
    nbVale = max(1, nbcmp*rows%nbRow)
    AS_ALLOCATE(vr=vmax, size=nbVale)
    AS_ALLOCATE(vr=vmin, size=nbVale)
    AS_ALLOCATE(vi=nmax, size=nbVale)
    AS_ALLOCATE(vi=nmin, size=nbVale)
    AS_ALLOCATE(vi=pmax, size=nbVale)
    AS_ALLOCATE(vi=pmin, size=nbVale)
    vmax(1:nbVale) = -r8maem()
    vmin(1:nbVale) = r8maem()
!
! --- RECHERCHE DES EXTREMA EN UNE SEULE PASSE SUR LES MAILLES DE CHAQUE LIGNE
    do iRow = 1, rows%nbRow
        do ima = rows%first(iRow), rows%first(iRow)+rows%nbCell(iRow)-1
            nume_ma = rows%cell(ima)
            if (nume_ma .eq. 0) cycle
            nbpt = zi(jcesd-1+5+4*(nume_ma-1)+1)
            nbsp = zi(jcesd-1+5+4*(nume_ma-1)+2)
            if (nbsp .gt. 1) then
                call utmess('F', 'UTILITAI8_60')
            end if
            do ipt = 1, nbpt
                do i = 1, nbcmp
                    icmp = map_nucmp(i)
                    if (icmp .eq. 0) cycle
                    call cesexi('C', jcesd, jcesl, nume_ma, ipt, 1, icmp, iad)
                    if (iad .le. 0) cycle
                    val = cesv(iad)
                    k = (iRow-1)*nbcmp+i
                    if (val .gt. vmax(k)) then
                        vmax(k) = val
                        nmax(k) = nume_ma
                        pmax(k) = ipt
                    end if
                    if (val .lt. vmin(k)) then
                        vmin(k) = val
                        nmin(k) = nume_ma
                        pmin(k) = ipt
                    end if
                end do
            end do
        end do
    end do
    call detrsd('CHAM_ELEM_S', cesout)
!
! --- LA COMPOSANTE DOIT EXISTER SUR AU MOINS UN SOUS-DOMAINE
    if (l_pmesh) call asmpi_comm_vect('MPI_MAX', 'I', nbval=nbcmp, vi=map_nucmp)
    do i = 1, nbcmp
        if (map_nucmp(i) .eq. 0) call utmess('F', 'CHAMPS_3', sk=nomcmp(i))
    end do
!
    if (l_pmesh .and. rows%nbRow .gt. 0) then
        call reduceExtrema('MPI_MAX', nbVale, vmax, nmax, pmax)
        call reduceExtrema('MPI_MIN', nbVale, vmin, nmin, pmin)
    end if
!
! --- REMPLISSAGE DE LA TABLE
    nompar(1) = 'CHAMP_GD'
    nompar(2) = 'NUME_ORDRE'
    nompar(3) = 'INST'
    t_vi(1) = nuord
    mima(1) = inst
    mamax(1) = nomcha
    do iRow = 1, rows%nbRow
        nompar(4) = rows%entity(iRow)
        call tbexip(resu, nompar(4), exist, k8b)
        if (.not. exist) call tbajpa(resu, 1, nompar(4), 'K24')
        mamax(2) = rows%name(iRow)
        if (rows%entity(iRow) .eq. 'TOUT') mamax(2) = 'TOUT'
!
        do i = 1, nbcmp
            k = (iRow-1)*nbcmp+i
            mima(1+2*(i-1)+1) = vmax(k)
            mima(1+2*(i-1)+2) = vmin(k)
            t_vi(1+2*(i-1)+1) = pmax(k)
            t_vi(1+2*(i-1)+2) = pmin(k)
            mamax(2+2*(i-1)+1) = ' '
            mamax(2+2*(i-1)+2) = ' '
            if (l_pmesh) then
!               PAS DE NUMEROTATION GLOBALE DES MAILLES : NUMERO DANS LE SOUS-DOMAINE
                if (nmax(k) .ne. 0) then
                    call codent(nmax(k), 'G', chnuma)
                    mamax(2+2*(i-1)+1) = chnuma
                end if
                if (nmin(k) .ne. 0) then
                    call codent(nmin(k), 'G', chnuma)
                    mamax(2+2*(i-1)+2) = chnuma
                end if
            else
                if (nmax(k) .ne. 0) mamax(2+2*(i-1)+1) = int_to_char8(nmax(k))
                if (nmin(k) .ne. 0) mamax(2+2*(i-1)+2) = int_to_char8(nmin(k))
            end if
            if (iRow .gt. 1) cycle
!
            nompar(4+6*(i-1)+1) = 'MAX_'//nomcmp(i)
            nompar(4+6*(i-1)+2) = 'MA_MAX_'//nomcmp(i)
            nompar(4+6*(i-1)+3) = 'PT_MAX_'//nomcmp(i)
            nompar(4+6*(i-1)+4) = 'MIN_'//nomcmp(i)
            nompar(4+6*(i-1)+5) = 'MA_MIN_'//nomcmp(i)
            nompar(4+6*(i-1)+6) = 'PT_MIN_'//nomcmp(i)
            call tbexip(resu, nompar(4+6*(i-1)+1), exist, k8b)
            if (.not. exist) then
                call tbajpa(resu, 1, nompar(4+6*(i-1)+1), 'R')
                call tbajpa(resu, 1, nompar(4+6*(i-1)+2), 'K16')
                call tbajpa(resu, 1, nompar(4+6*(i-1)+3), 'I')
                call tbajpa(resu, 1, nompar(4+6*(i-1)+4), 'R')
                call tbajpa(resu, 1, nompar(4+6*(i-1)+5), 'K16')
                call tbajpa(resu, 1, nompar(4+6*(i-1)+6), 'I')
            end if
        end do
        call tbajli(resu, 4+6*nbcmp, nompar, t_vi, mima, [cbid], mamax, 0)
    end do
!
    AS_DEALLOCATE(vr=vmax)
    AS_DEALLOCATE(vr=vmin)
    AS_DEALLOCATE(vi=nmax)
    AS_DEALLOCATE(vi=nmin)
    AS_DEALLOCATE(vi=pmax)
    AS_DEALLOCATE(vi=pmin)
!
    call jedema()
!
end subroutine
