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

subroutine pemaxn(resu, nomcha, lieu, nomlie, modele, &
                  chpost, nbcmp, nomcmp, nuord, inst, nbmail, numemail)
!
    implicit none
!
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/asmpi_allgather_char8.h"
#include "asterc/asmpi_allgather_r.h"
#include "asterc/asmpi_comm.h"
#include "asterc/indik8.h"
#include "asterc/r8maem.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/cnocns.h"
#include "asterfort/codent.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnum.h"
#include "asterfort/tbajli.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbexip.h"
#include "asterfort/utmess.h"
#include "asterfort/wkvect.h"
#include "asterfort/int_to_char8.h"
!
    integer(kind=8) :: nbcmp, nuord, nbmail, numemail(*)
    character(len=8) :: nomcmp(nbcmp), modele, lieu
    character(len=19) :: chpost, resu
    character(len=24) :: nomcha, nomlie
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
!     IN  LIEU   : LIEU DU POST-TRAITEMENT
!         (LIEU='TOUT'/'GROUP_MA'/'MAILLE')
!     IN  NOMLIE : NOM DU LIEU
!     IN  MODELE : NOM DU MODELE
!     IN  CHPOST  : NOM DU CHAMP DU POST-TRAITEMENT
!     IN  NBCMP   : NOMBRE DE COMPOSANTES
!     IN  NOMCMP  : NOM DES COMPOSANTES
!     IN  NUORD   : NUMERO D'ORDRE
!     IN  INST    : INSTANT
!     ------------------------------------------------------------------
!
    integer(kind=8) :: i, jcesl, jcmpgd, ncmpm, nbnoma
    integer(kind=8) :: icmp, nbpara, nbno, numno, iacnex, iproc, i_offset
    integer(kind=8) :: ino, npara, nbcmpm, rank, nbproc
    real(kind=8) :: inst, val
    complex(kind=8) :: cbid
    character(len=7) :: chnuno
    character(len=8) :: noma, k8b, nomgd, nomva
    character(len=19) :: cesout
    aster_logical :: exist, l_pmesh
!
    real(kind=8) :: mima(2*nbcmp+2)
    character(len=24) :: nompar(4*nbcmp+5), nomax(2*nbcmp+3)
    integer(kind=8), pointer :: list_no(:) => null()
    integer(kind=8), pointer :: cnsd(:) => null()
    integer(kind=8), pointer :: nulg(:) => null()
    character(len=8), pointer :: cnsk(:) => null()
    character(len=8), pointer :: cesc(:) => null()
    real(kind=8), pointer :: cnsv(:) => null()
    integer(kind=8), pointer :: map_nucmp(:) => null()
    real(kind=8), pointer :: loc_vmax(:) => null(), loc_vmin(:) => null()
    integer(kind=8), pointer :: loc_nmax(:) => null(), loc_nmin(:) => null()
    character(len=8), pointer :: loc_kmax(:) => null(), loc_kmin(:) => null()
    real(kind=8), pointer :: buf_vr(:) => null()
    character(len=8), pointer :: buf_vk(:) => null()
    mpi_int :: mrank, msize, c_send, c_recv, mpicom
!
    call jemarq()
    cbid = (0.d0, 0.d0)
!
    call asmpi_comm('GET', mpicom)
    call asmpi_info(rank=mrank, size=msize)
    rank = to_aster_int(mrank)
    nbproc = to_aster_int(msize)
!
    call dismoi('NOM_MAILLA', modele, 'MODELE', repk=noma)
    call dismoi('NB_NO_MAILLA', noma, 'MAILLAGE', repi=nbno)
    l_pmesh = isParallelMesh(noma)
!
! --- TABLEAU D'INDICES POUR LES NOEUDS SELECTIONNES
    AS_ALLOCATE(vi=list_no, size=nbno)
    if (lieu == 'GROUP_MA') then
        list_no(:) = 0
        do i = 1, nbmail
            call jeveuo(jexnum(noma//'.CONNEX', numemail(i)), 'L', iacnex)
            call jelira(jexnum(noma//'.CONNEX', numemail(i)), 'LONMAX', nbnoma)
            do ino = 1, nbnoma
                numno = zi(iacnex-1+ino)
                if (numno .ge. 1 .and. numno .le. nbno) list_no(numno) = 1
            end do
        end do
    elseif (lieu == 'TOUT') then
        list_no(:) = 1
    else
        ASSERT(ASTER_FALSE)
    end if
!
    nompar(1) = 'CHAMP_GD'
    nompar(2) = 'NUME_ORDRE'
    nompar(3) = 'INST'
    nompar(4) = lieu
    mima(1) = inst
    nomax(1) = nomcha
    nomax(2) = nomlie
!
    call tbexip(resu, lieu, exist, k8b)
    if (.not. exist) then
        call tbajpa(resu, 1, nompar(4), 'K24')
    end if
!
! --- CALCULS DES CHAMPS SIMPLES:
    cesout = '&&PEMAXN_CESOUT'
    call cnocns(chpost, 'V', cesout)
    call jeveuo(cesout//'.CNSV', 'L', vr=cnsv)
    call jeveuo(cesout//'.CNSL', 'L', jcesl)
    call jeveuo(cesout//'.CNSD', 'L', vi=cnsd)
    call jeveuo(cesout//'.CNSK', 'L', vk8=cnsk)
    call jeveuo(cesout//'.CNSC', 'L', vk8=cesc)
!
! --- RECUPERATION DE LA LISTE DES CMPS DU CATALOGUE :
!     (POUR LA GRANDEUR VARI_* , IL FAUT CONSTITUER :(V1,V2,...,VN))
    nomgd = cnsk(2)
    call jelira(cesout//'.CNSC', 'LONMAX', ncmpm)
    if (nomgd(1:5) .ne. 'VARI_') then
        call jeveuo(cesout//'.CNSC', 'L', jcmpgd)
    else
        call wkvect('&&PEMAXN.LIST_CMP', 'V V K8', ncmpm, jcmpgd)
        do i = 1, ncmpm
            nomva = 'V'
            call codent(i, 'G', nomva(2:8))
            zk8(jcmpgd-1+i) = nomva
        end do
    end if
!
    npara = 4*nbcmp
    nbcmpm = cnsd(2)
    if (l_pmesh) then
        call jeveuo(noma//".NUNOLG", "L", vi=nulg)
    end if
!
    AS_ALLOCATE(vi=map_nucmp, size=nbcmp)
    AS_ALLOCATE(vr=loc_vmax, size=nbcmp)
    AS_ALLOCATE(vr=loc_vmin, size=nbcmp)
    AS_ALLOCATE(vi=loc_nmax, size=nbcmp)
    AS_ALLOCATE(vi=loc_nmin, size=nbcmp)
    AS_ALLOCATE(vk8=loc_kmax, size=nbcmp)
    AS_ALLOCATE(vk8=loc_kmin, size=nbcmp)
!
    do i = 1, nbcmp
        map_nucmp(i) = indik8(cesc, nomcmp(i), 1, nbcmpm)
        loc_vmax(i) = -r8maem()
        loc_vmin(i) = r8maem()
        loc_nmax(i) = -1
        loc_nmin(i) = -1
        loc_kmax(i) = ' '
        loc_kmin(i) = ' '
    end do
!
! --- RECHERCHE DES EXTREMA EN UNE SEULE PASSE SUR LES NOEUDS
    do ino = 1, nbno
        if (list_no(ino) == 1) then
            do i = 1, nbcmp
                icmp = map_nucmp(i)
                if (icmp .eq. 0) cycle
                if (zl(jcesl+(ino-1)*nbcmpm+icmp-1)) then
                    val = cnsv(1+(ino-1)*nbcmpm+icmp-1)
                    if (val .gt. loc_vmax(i)) then
                        loc_vmax(i) = val
                        loc_nmax(i) = ino
                    end if
                    if (val .lt. loc_vmin(i)) then
                        loc_vmin(i) = val
                        loc_nmin(i) = ino
                    end if
                end if
            end do
        end if
    end do
!
! --- LA COMPOSANTE DOIT EXISTER SUR AU MOINS UN SOUS-DOMAINE
    if (l_pmesh) call asmpi_comm_vect('MPI_MAX', 'I', nbval=nbcmp, vi=map_nucmp)
    do i = 1, nbcmp
        if (map_nucmp(i) .eq. 0) call utmess('F', 'CHAMPS_3', sk=nomcmp(i))
    end do
!
! --- NOMMAGE DES NOEUDS LOCAUX
    do i = 1, nbcmp
        if (loc_nmax(i) .ne. -1) then
            if (l_pmesh) then
                call codent(nulg(loc_nmax(i)), "G", chnuno)
                loc_kmax(i) = 'N'//chnuno
            else
                loc_kmax(i) = int_to_char8(loc_nmax(i))
            end if
        end if
        if (loc_nmin(i) .ne. -1) then
            if (l_pmesh) then
                call codent(nulg(loc_nmin(i)), "G", chnuno)
                loc_kmin(i) = 'N'//chnuno
            else
                loc_kmin(i) = int_to_char8(loc_nmin(i))
            end if
        end if
    end do
!
! --- COMM MPI GROUPEE
    if (l_pmesh) then
        c_send = to_mpi_int(nbcmp)
        c_recv = c_send
        AS_ALLOCATE(vr=buf_vr, size=nbcmp*nbproc)
        AS_ALLOCATE(vk8=buf_vk, size=nbcmp*nbproc)

        ! 1. MAXIMA GLOBAUX
        call asmpi_allgather_r(loc_vmax, c_send, buf_vr, c_recv, mpicom)
        call asmpi_allgather_char8(loc_kmax, c_send, buf_vk, c_recv, mpicom)
        do i = 1, nbcmp
            loc_vmax(i) = -r8maem()
            do iproc = 1, nbproc
                i_offset = (iproc-1)*nbcmp+i
                if (buf_vr(i_offset) .gt. loc_vmax(i)) then
                    loc_vmax(i) = buf_vr(i_offset)
                    loc_kmax(i) = buf_vk(i_offset)
                end if
            end do
        end do

        ! 2. MINIMA GLOBAUX
        call asmpi_allgather_r(loc_vmin, c_send, buf_vr, c_recv, mpicom)
        call asmpi_allgather_char8(loc_kmin, c_send, buf_vk, c_recv, mpicom)
        do i = 1, nbcmp
            loc_vmin(i) = r8maem()
            do iproc = 1, nbproc
                i_offset = (iproc-1)*nbcmp+i
                if (buf_vr(i_offset) .lt. loc_vmin(i)) then
                    loc_vmin(i) = buf_vr(i_offset)
                    loc_kmin(i) = buf_vk(i_offset)
                end if
            end do
        end do

        AS_DEALLOCATE(vr=buf_vr)
        AS_DEALLOCATE(vk8=buf_vk)
    end if
!
    do i = 1, nbcmp
        nomax(2+2*(i-1)+1) = loc_kmax(i)
        nomax(2+2*(i-1)+2) = loc_kmin(i)
        mima(1+2*(i-1)+1) = loc_vmax(i)
        mima(1+2*(i-1)+2) = loc_vmin(i)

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
!
!
    end do
!
! --- ON REMPLIT LA TABLE
    nbpara = 4+npara
    call tbajli(resu, nbpara, nompar, [nuord], mima, [cbid], nomax, 0)
!
! --- NETTOYAGE
    AS_DEALLOCATE(vi=list_no)
    AS_DEALLOCATE(vi=map_nucmp)
    AS_DEALLOCATE(vr=loc_vmax)
    AS_DEALLOCATE(vr=loc_vmin)
    AS_DEALLOCATE(vi=loc_nmax)
    AS_DEALLOCATE(vi=loc_nmin)
    AS_DEALLOCATE(vk8=loc_kmax)
    AS_DEALLOCATE(vk8=loc_kmin)

    call detrsd('CHAM_NO_S', cesout)
    call jedetr('&&PEMAXN.LIST_CMP')
!
    call jedema()
!
end subroutine
