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
subroutine dicora(for_discret, iret)
!
! --------------------------------------------------------------------------------------------------
!
! IN    for_discret : voir l'appel
! OUT   iret        : code retour
!
! --------------------------------------------------------------------------------------------------
!
    use te0047_type
    implicit none
!
#include "asterf_types.h"
#include "jeveux.h"
#include "asterfort/dis_elas_para_sigm.h"
#include "asterfort/dicorn.h"
#include "asterfort/jevech.h"
#include "asterfort/pmavec.h"
#include "asterfort/ut2vlg.h"
#include "asterfort/utpslg.h"
#include "asterfort/utpvgl.h"
#include "asterfort/utpvlg.h"
#include "asterfort/vecma.h"
!
    type(te0047_dscr), intent(in) :: for_discret
    integer(kind=8), intent(out)          :: iret
!
! --------------------------------------------------------------------------------------------------
!
!   V8, V9 : position de la dernière évaluation
    integer(kind=8), parameter :: nbvari = 9
    integer(kind=8) :: imat, ivarim, neq, ii, ifono, icontp, ivarip, icontm, irmetg, ivarmp
    real(kind=8) :: sigm(12)
    real(kind=8) :: ulp(12), klv(78), klv2(78), varipc(nbvari), klc(144), fl(12)
    real(kind=8) :: ugpos(12), ulpos(12), posm(2), posp(2)
    aster_logical :: lSecDir
!
! --------------------------------------------------------------------------------------------------
!
    iret = 0
!   paramètres en entrée
    call jevech('PMATERC', 'L', imat)
    call jevech('PVARIMR', 'L', ivarim)
    call jevech('PCONTMR', 'L', icontm)
!   Efforts du comportement au début du pas, sans ceux de l'élément élastique parallèle
    call dis_elas_para_sigm(for_discret, 'ASSE_CORN', sigm)
!
    neq = for_discret%nno*for_discret%nc
    ulp(1:12) = for_discret%ulm(1:12)+for_discret%dul(1:12)
!   relation de comportement de la cornière
    irmetg = 0
    if (for_discret%lMatrPred) irmetg = 1
!   Position (allongement, rotation DRY) : somme en global, comme le DEPMOI du pas suivant
    posm(1) = for_discret%ulm(7)-for_discret%ulm(1)
    posm(2) = for_discret%ulm(11)-for_discret%ulm(5)
    ugpos(1:12) = for_discret%ugm(1:12)+for_discret%dug(1:12)
    call utpvgl(for_discret%nno, for_discret%nc, for_discret%pgl, ugpos, ulpos)
    posp(1) = ulpos(7)-ulpos(1)
    posp(2) = ulpos(11)-ulpos(5)
!   Sécante dirigée (R5.03.32) si l'évaluation précédente n'existe pas ou était en début de
!   pas (comparaisons exactes)
    lSecDir = ASTER_FALSE
    if (.not. for_discret%lMatrPred) then
        call jevech('PVARIMP', 'L', ivarmp)
        lSecDir = ((zr(ivarmp+7) .eq. zr(ivarim+7)) .and. &
                   (zr(ivarmp+8) .eq. zr(ivarim+8))) .or. &
                  ((zr(ivarmp+7) .eq. posm(1)) .and. (zr(ivarmp+8) .eq. posm(2)))
    end if
    call dicorn(irmetg, for_discret%nbt, neq, lSecDir, zi(imat), &
                for_discret%ulm, for_discret%dul, ulp, sigm, zr(ivarim), &
                klv, klv2, varipc)
    varipc(8:9) = posp(1:2)
!   actualisation de la matrice tangente
    if (for_discret%lMatr) then
        call jevech('PMATUUR', 'E', imat)
        call utpslg(for_discret%nno, for_discret%nc, for_discret%pgl, klv2, zr(imat))
    end if
!
    if (for_discret%lVect .or. for_discret%lSigm) then
!       demi-matrice klv transformée en matrice pleine klc
        call vecma(klv, for_discret%nbt, klc, neq)
!       calcul de fl = klc.dul (incrément d'effort)
        call pmavec('ZERO', neq, klc, for_discret%dul, fl)
    end if

!   calcul des efforts généralisés et des forces nodales
    if (for_discret%lSigm) then
        call jevech('PCONTPR', 'E', icontp)
        ! Attention aux signes des efforts sur le premier noeud pour MECA_DIS_TR_L et MECA_DIS_T_L
        if (for_discret%nno .eq. 1) then
            do ii = 1, neq
                zr(icontp-1+ii) = fl(ii)+sigm(ii)
            end do
        else if (for_discret%nno .eq. 2) then
            do ii = 1, for_discret%nc
                zr(icontp-1+ii) = -fl(ii)+sigm(ii)
                zr(icontp-1+ii+for_discret%nc) = fl(ii+for_discret%nc)+ &
                                                 sigm(ii+for_discret%nc)
            end do
        end if
    end if
    ! calcul des forces nodales
    if (for_discret%lVect) then
        call jevech('PVECTUR', 'E', ifono)
        ! Attention aux signes des efforts sur le premier noeud pour MECA_DIS_TR_L et MECA_DIS_T_L
        if (for_discret%nno .eq. 1) then
            do ii = 1, neq
                fl(ii) = fl(ii)+sigm(ii)
            end do
        else if (for_discret%nno .eq. 2) then
            do ii = 1, for_discret%nc
                fl(ii) = fl(ii)-sigm(ii)
                fl(ii+for_discret%nc) = fl(ii+for_discret%nc)+ &
                                        sigm(ii+for_discret%nc)
            end do
        end if
!       forces nodales aux noeuds 1 et 2 (repère global)
        if (for_discret%nc .ne. 2) then
            call utpvlg(for_discret%nno, for_discret%nc, for_discret%pgl, fl, zr(ifono))
        else
            call ut2vlg(for_discret%nno, for_discret%nc, for_discret%pgl, fl, zr(ifono))
        end if
    end if
!   mise à jour des variables internes
    if (for_discret%lVari) then
        call jevech('PVARIPR', 'E', ivarip)
        do ii = 1, nbvari
            zr(ivarip+ii-1) = varipc(ii)
            zr(ivarip+ii-1+nbvari) = varipc(ii)
        end do
    end if
end subroutine
