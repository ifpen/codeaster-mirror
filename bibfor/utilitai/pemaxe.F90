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

subroutine pemaxe(resu, nomcha, lieu, nomlie, modele, &
                  chpost, nbcmp, nomcmp, nuord, inst, &
                  nbmail, numemail)
!
    implicit none
!
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/asmpi_allgather_char8.h"
#include "asterc/asmpi_allgather_i.h"
#include "asterc/asmpi_allgather_r.h"
#include "asterc/asmpi_comm.h"
#include "asterc/indik8.h"
#include "asterc/r8maem.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/celces.h"
#include "asterfort/cesexi.h"
#include "asterfort/codent.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/tbajli.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbexip.h"
#include "asterfort/wkvect.h"
#include "asterfort/int_to_char8.h"
#include "asterfort/utmess.h"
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
!     BUT : EXTRAIRE LE MIN ET LE MAX D'UNE CMP D'UN CHAMELEM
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
!     IN  IOCC    : NUMERO DE L'OCCURENCE
!     IN  NBAMIL  : NOMBRE DE MAILLE DE LA LISTE A TRAITER
!     IN  NUMEMAIL : NUMERO DES MAILLES A TRAITER
!     ------------------------------------------------------------------
!
    integer(kind=8) :: i, jcesl, jcesd, jcmpgd, ncmpm
    integer(kind=8) :: ipt, nbsp, nbpt, icmp, ima, nbpara, nbma, nume_ma, iad
    integer(kind=8) :: npara, nbcmpm, iproc, rank, nbproc, i_offset
    real(kind=8) :: inst, val
    complex(kind=8) :: cbid
    character(len=7) :: chnuma
    character(len=8) :: noma, k8b, nomgd, nomva
    character(len=19) :: cesout
    aster_logical :: exist, l_pmesh
!
    real(kind=8) :: mima(2*nbcmp+2)
    integer(kind=8) :: t_vi(2*nbcmp+1)
    character(len=24) :: nompar(6*nbcmp+5), mamax(2*nbcmp+3)
    integer(kind=8), pointer :: list_ma(:) => null()
    integer(kind=8), pointer :: cesd(:) => null()
    integer(kind=8), pointer :: nulg(:) => null()
    character(len=8), pointer :: cesk(:) => null()
    character(len=8), pointer :: cesc(:) => null()
    real(kind=8), pointer :: cesv(:) => null()
    integer(kind=8), pointer :: map_nucmp(:) => null()
    real(kind=8), pointer :: loc_vmax(:) => null(), loc_vmin(:) => null()
    integer(kind=8), pointer :: loc_nmax(:) => null(), loc_nmin(:) => null()
    integer(kind=8), pointer :: loc_pmax(:) => null(), loc_pmin(:) => null()
    character(len=8), pointer :: loc_kmax(:) => null(), loc_kmin(:) => null()
    real(kind=8), pointer :: buf_vr(:) => null()
    integer(kind=8), pointer :: buf_vi(:) => null()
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
    call dismoi('NB_MA_MAILLA', noma, 'MAILLAGE', repi=nbma)
    l_pmesh = isParallelMesh(noma)
!
    AS_ALLOCATE(vi=list_ma, size=nbma)
    if (lieu == 'GROUP_MA') then
        list_ma(:) = 0
        do i = 1, nbmail
            if (numemail(i) .ge. 1 .and. numemail(i) .le. nbma) then
                list_ma(numemail(i)) = 1
            end if
        end do
    elseif (lieu == 'TOUT') then
        list_ma(:) = 1
    else
        ASSERT(ASTER_FALSE)
    end if
!
    nompar(1) = 'CHAMP_GD'
    nompar(2) = 'NUME_ORDRE'
    nompar(3) = 'INST'
    nompar(4) = lieu
    mima(1) = inst
    mamax(1) = nomcha
    mamax(2) = nomlie
!
    call tbexip(resu, lieu, exist, k8b)
    if (.not. exist) then
        call tbajpa(resu, 1, nompar(4), 'K24')
    end if
!
! --- CALCULS DES CHAMPS SIMPLES:
    cesout = '&&PEMAXC_CESOUT'
!
    call celces(chpost, 'V', cesout)
    call jeveuo(cesout//'.CESV', 'L', vr=cesv)
    call jeveuo(cesout//'.CESL', 'L', jcesl)
    call jeveuo(cesout//'.CESD', 'L', jcesd)
    call jeveuo(cesout//'.CESD', 'L', vi=cesd)
    call jeveuo(cesout//'.CESK', 'L', vk8=cesk)
    call jeveuo(cesout//'.CESC', 'L', vk8=cesc)
!
!
! --- RECUPERATION DE LA LISTE DES CMPS DU CATALOGUE :
!     (POUR LA GRANDEUR VARI_* , IL FAUT CONSTITUER :(V1,V2,...,VN))
    nomgd = cesk(2)
    call jelira(cesout//'.CESC', 'LONMAX', ncmpm)
    if (nomgd(1:5) .ne. 'VARI_') then
        call jeveuo(cesout//'.CESC', 'L', jcmpgd)
    else
        call wkvect('&&PEMAXC.LIST_CMP', 'V V K8', ncmpm, jcmpgd)
        do i = 1, ncmpm
            nomva = 'V'
            call codent(i, 'G', nomva(2:8))
            zk8(jcmpgd-1+i) = nomva
        end do
    end if
!
    npara = 6*nbcmp
    nbcmpm = cesd(2)
    if (l_pmesh) then
        call jeveuo(noma//".NUMALG", "L", vi=nulg)
    end if
!
    AS_ALLOCATE(vi=map_nucmp, size=nbcmp)
    AS_ALLOCATE(vr=loc_vmax, size=nbcmp)
    AS_ALLOCATE(vr=loc_vmin, size=nbcmp)
    AS_ALLOCATE(vi=loc_nmax, size=nbcmp)
    AS_ALLOCATE(vi=loc_nmin, size=nbcmp)
    AS_ALLOCATE(vi=loc_pmax, size=nbcmp)
    AS_ALLOCATE(vi=loc_pmin, size=nbcmp)
    AS_ALLOCATE(vk8=loc_kmax, size=nbcmp)
    AS_ALLOCATE(vk8=loc_kmin, size=nbcmp)
!
    do i = 1, nbcmp
        map_nucmp(i) = indik8(cesc, nomcmp(i), 1, ncmpm)
        ASSERT(map_nucmp(i) .gt. 0)
        loc_vmax(i) = -r8maem()
        loc_vmin(i) = r8maem()
        loc_nmax(i) = -1
        loc_nmin(i) = -1
        loc_pmax(i) = 0
        loc_pmin(i) = 0
        loc_kmax(i) = ' '
        loc_kmin(i) = ' '
    end do
!
! --- RECHERCHE DES EXTREMA EN UNE SEULE PASSE SUR LES MAILLES
    do ima = 1, nbma
        nume_ma = ima
        if (list_ma(nume_ma) == 1) then
            nbpt = zi(jcesd-1+5+4*(nume_ma-1)+1)
            nbsp = zi(jcesd-1+5+4*(nume_ma-1)+2)
            if (nbsp .gt. 1) then
                call utmess('F', 'UTILITAI8_60')
            end if
            do ipt = 1, nbpt
                do i = 1, nbcmp
                    icmp = map_nucmp(i)
                    call cesexi('C', jcesd, jcesl, nume_ma, ipt, 1, icmp, iad)
                    ASSERT(iad .ge. 0)
                    if (iad .gt. 0) then
                        val = cesv(iad)
                        if (val .gt. loc_vmax(i)) then
                            loc_vmax(i) = val
                            loc_nmax(i) = nume_ma
                            loc_pmax(i) = ipt
                        end if
                        if (val .lt. loc_vmin(i)) then
                            loc_vmin(i) = val
                            loc_nmin(i) = nume_ma
                            loc_pmin(i) = ipt
                        end if
                    end if
                end do
            end do
        end if
    end do
!
! --- NOMMAGE DES MAILLES LOCALES
    do i = 1, nbcmp
        if (loc_nmax(i) .ne. -1) then
            if (l_pmesh) then
                call codent(nulg(loc_nmax(i)), "G", chnuma)
                loc_kmax(i) = 'M'//chnuma
            else
                loc_kmax(i) = int_to_char8(loc_nmax(i))
            end if
        end if
        if (loc_nmin(i) .ne. -1) then
            if (l_pmesh) then
                call codent(nulg(loc_nmin(i)), "G", chnuma)
                loc_kmin(i) = 'M'//chnuma
            else
                loc_kmin(i) = int_to_char8(loc_nmin(i))
            end if
        end if
    end do
!
! --- REDUCTION MPI VECTORISEE PACKEE
    if (l_pmesh) then
        c_send = to_mpi_int(nbcmp)
        c_recv = c_send
        AS_ALLOCATE(vr=buf_vr, size=nbcmp*nbproc)
        AS_ALLOCATE(vi=buf_vi, size=nbcmp*nbproc)
        AS_ALLOCATE(vk8=buf_vk, size=nbcmp*nbproc)

        ! 1. MAXIMA GLOBAUX
        call asmpi_allgather_r(loc_vmax, c_send, buf_vr, c_recv, mpicom)
        call asmpi_allgather_i(loc_pmax, c_send, buf_vi, c_recv, mpicom)
        call asmpi_allgather_char8(loc_kmax, c_send, buf_vk, c_recv, mpicom)
        do i = 1, nbcmp
            loc_vmax(i) = -r8maem()
            do iproc = 1, nbproc
                i_offset = (iproc-1)*nbcmp+i
                if (buf_vr(i_offset) .gt. loc_vmax(i)) then
                    loc_vmax(i) = buf_vr(i_offset)
                    loc_pmax(i) = buf_vi(i_offset)
                    loc_kmax(i) = buf_vk(i_offset)
                end if
            end do
        end do

        ! 2. MINIMA GLOBAUX
        call asmpi_allgather_r(loc_vmin, c_send, buf_vr, c_recv, mpicom)
        call asmpi_allgather_i(loc_pmin, c_send, buf_vi, c_recv, mpicom)
        call asmpi_allgather_char8(loc_kmin, c_send, buf_vk, c_recv, mpicom)
        do i = 1, nbcmp
            loc_vmin(i) = r8maem()
            do iproc = 1, nbproc
                i_offset = (iproc-1)*nbcmp+i
                if (buf_vr(i_offset) .lt. loc_vmin(i)) then
                    loc_vmin(i) = buf_vr(i_offset)
                    loc_pmin(i) = buf_vi(i_offset)
                    loc_kmin(i) = buf_vk(i_offset)
                end if
            end do
        end do

        AS_DEALLOCATE(vr=buf_vr)
        AS_DEALLOCATE(vi=buf_vi)
        AS_DEALLOCATE(vk8=buf_vk)
    end if
!
    t_vi(1) = nuord
    do i = 1, nbcmp
        mamax(2+2*(i-1)+1) = loc_kmax(i)
        mamax(2+2*(i-1)+2) = loc_kmin(i)
        t_vi(1+2*(i-1)+1) = loc_pmax(i)
        t_vi(1+2*(i-1)+2) = loc_pmin(i)
        mima(1+2*(i-1)+1) = loc_vmax(i)
        mima(1+2*(i-1)+2) = loc_vmin(i)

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
!
! --- REMPLISSAGE DE LA TABLE
    nbpara = 4+npara
    call tbajli(resu, nbpara, nompar, t_vi, mima, [cbid], mamax, 0)
!
! --- NETTOYAGE
    AS_DEALLOCATE(vi=list_ma)
    AS_DEALLOCATE(vi=map_nucmp)
    AS_DEALLOCATE(vr=loc_vmax)
    AS_DEALLOCATE(vr=loc_vmin)
    AS_DEALLOCATE(vi=loc_nmax)
    AS_DEALLOCATE(vi=loc_nmin)
    AS_DEALLOCATE(vi=loc_pmax)
    AS_DEALLOCATE(vi=loc_pmin)
    AS_DEALLOCATE(vk8=loc_kmax)
    AS_DEALLOCATE(vk8=loc_kmin)

    call detrsd('CHAM_ELEM_S', cesout)
    call jedetr('&&PEMAXC.LIST_CMP')
!
    call jedema()
!
end subroutine
