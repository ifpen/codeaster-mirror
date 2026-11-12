# coding=utf-8
# --------------------------------------------------------------------
# Copyright (C) 1991 - 2026 - EDF - www.code-aster.org
# This file is part of code_aster.
#
# code_aster is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# code_aster is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with code_aster.  If not, see <http://www.gnu.org/licenses/>.
# --------------------------------------------------------------------

import time
from typing import TextIO, Dict, Any, List, Optional

import numpy as np
from ..Messages import UTMESS
from ..Utilities.version import get_version
from ..Helpers import LogicalUnitFile

# Types de chargements possibles
CHARGEMENT_TYPES = ["PRESSION", "TORSION", "FLEXION_HP", "FLEXION_P", "TEMP", "CONTRAINTE"]

# Composantes des contraintes
COMPOSANTES_CONTRAINTES = ["SIXX", "SIYY", "SIZZ", "SIXY", "SIXZ", "SIYZ"]

# Ordre d'impression des contraintes par modélisation
ORDRE_CONTRAINTES = {
    "PLAN": ["SIXX", "SIZZ", "SIXZ", "SIYY", "SIXY", "SIYZ"],
    "AXIS": ["SIXX", "SIYY", "SIXY", "SIZZ", "SIXZ", "SIYZ"],
    "3D": ["SIXX", "SIYY", "SIZZ", "SIXY", "SIXZ", "SIYZ"],
}

# Mapping des types de chargement vers les étiquettes de sortie
ETIQUETTES = {
    "PRESSION": "SIGM_P",
    "TORSION": "SIGM_T",
    "FLEXION_HP": "SIGM_HP",
    "FLEXION_P": "SIGM_FP",
    "TEMP": "TEMP",
    "CONTRAINTE": "SIGM",
}


def grouper_flottants_proches(
    arr1: np.ndarray, arr2: np.ndarray, rtol: float = 1e-5, atol: float = 1e-8
) -> Dict[float, float]:
    """
    Groupe les nombres flottants proches de deux tableaux.

    Combine les valeurs uniques des deux tableaux, les trie, puis parcourt la liste
    triée pour regrouper les valeurs qui sont "proches" selon np.isclose.

    Retourne un dictionnaire mappant chaque valeur originale à une valeur
    "représentative" de son groupe.
    """
    # 1. Rassembler tous les instants uniques et les trier
    tous_flottants = np.unique(np.concatenate([arr1, arr2]))

    # 2. Créer la table de correspondance (mapping)
    mapping = {}
    valeur_representante = tous_flottants[0]
    for val in tous_flottants:
        if not np.isclose(val, valeur_representante, rtol=rtol, atol=atol):
            valeur_representante = val
        mapping[val] = valeur_representante

    return mapping


class OAR_EF:
    """
    Génère un fichier au format OAR.
    """

    _COMPOSANTES_CONTRAINTES = COMPOSANTES_CONTRAINTES

    def __init__(self, ficsortie: str, typefic: str, titre: Optional[str], modelisation: str):
        self.ficsortie = ficsortie
        self.typefic = typefic
        self.titre = titre
        self.modelisation = modelisation

        self.charg: Dict[str, Optional[Any]] = {ctype: None for ctype in CHARGEMENT_TYPES}
        self.ordre: List[str] = []

        self.precision: float = 1e-6
        self.precision_critere: str = "ABSOLU"
        self.rtol: Optional[float] = None
        self.atol: Optional[float] = None
        self.set_precision()

        self._donnees_consolidees: Dict[str, np.ndarray] = {}
        self._azimuts: List[str] = []
        self._instants_thermo: List[float] = []

    def set_precision(self):
        if self.precision_critere == "ABSOLU":
            self.rtol = 0.0
            self.atol = self.precision
        else:
            self.rtol = self.precision
            self.atol = 0.0

    @staticmethod
    def _supprime_doublons(liste_entree: list) -> list:
        if not liste_entree:
            return []
        _, indices = np.unique(np.array(liste_entree, dtype=object), return_index=True)
        return [liste_entree[i] for i in sorted(indices)]

    def _preparer_donnees(self):
        if self.typefic == "meca":
            self._preparer_donnees_meca_numpy()
        elif self.typefic == "temp":
            self._preparer_donnees_temp_numpy()

    def _preparer_donnees_meca_numpy(self):
        donnees_par_charg = {}
        all_azimuts = []
        for key in self.ordre:
            table = self.charg[key]
            if table is None:
                continue
            if "INST" not in table.values():
                table["INST"] = np.zeros(len(table.values()["ABSC_CURV"]))
            data = {k: np.array(v) for k, v in table.values().items()}
            last_instant = data["INST"][-1]
            mask_instant = data["INST"] == last_instant
            data_filt = {k: v[mask_instant] for k, v in data.items()}
            donnees_par_charg[key] = data_filt
            all_azimuts.extend(data_filt["INTITULE"])

        self._donnees_consolidees = donnees_par_charg
        self._azimuts = self._supprime_doublons(all_azimuts)

    def _preparer_donnees_temp_numpy(self):
        def creer_ids(data: Dict[str, np.ndarray]) -> np.ndarray:
            """Crée un tableau d'identifiants uniques en concaténant des colonnes."""
            part1 = np.char.add(data["INST"].astype(str), "_")
            part2 = np.char.add(part1, data["INTITULE"].astype(str))
            part3 = np.char.add(part2, "_")
            final_ids = np.char.add(part3, data["ABSC_CURV"].astype(str))
            return final_ids

        # 1. Conversion des tables en dictionnaires de tableaux NumPy
        temp_data = {k: np.array(v) for k, v in self.charg["TEMP"].values().items()}
        sigm_data = {k: np.array(v) for k, v in self.charg["CONTRAINTE"].values().items()}

        # 2. Arrondir les instants AVANT de créer les IDs pour assurer la correspondance
        mapping_instants = grouper_flottants_proches(
            temp_data["INST"], sigm_data["INST"], rtol=self.rtol, atol=self.atol
        )

        mapper_func = np.vectorize(mapping_instants.get)

        # Appliquer le mapping pour obtenir des valeurs "canoniques"
        temp_data["INST"] = mapper_func(temp_data["INST"])
        sigm_data["INST"] = mapper_func(sigm_data["INST"])

        temp_ids = creer_ids(temp_data)
        sigm_ids = creer_ids(sigm_data)
        mask_commun = np.isin(temp_ids, sigm_ids, assume_unique=True)
        donnees_jointes = {k: v[mask_commun] for k, v in temp_data.items()}
        sorter = np.argsort(sigm_ids)
        sigm_ids_sorted = sigm_ids[sorter]
        indices_reorg = sorter[np.searchsorted(sigm_ids_sorted, temp_ids[mask_commun])]

        for comp in self._COMPOSANTES_CONTRAINTES:
            if comp in sigm_data:
                donnees_jointes[comp] = sigm_data[comp][indices_reorg]
            else:
                donnees_jointes[comp] = np.zeros(len(indices_reorg))

        self._donnees_consolidees = donnees_jointes
        self._azimuts = self._supprime_doublons(list(donnees_jointes["INTITULE"]))
        self._instants_thermo = sorted(list(np.unique(donnees_jointes["INST"])))

        all_instants = np.unique(temp_data["INST"])
        instants_non_imprimes = np.setdiff1d(all_instants, self._instants_thermo)
        if instants_non_imprimes.size > 0:
            UTMESS("A", "OAR0_4", valk=", ".join(map(str, instants_non_imprimes)))

    def impression(self):
        self._preparer_donnees()
        with open(self.ficsortie, "w") as f:
            self._ecrire_preambule(f)
            if self.typefic == "meca":
                self._ecrire_rapport_meca(f)
            elif self.typefic == "temp":
                self._ecrire_rapport_temp(f)

    def _ecrire_rapport_meca(self, f: TextIO):
        for azimut in self._azimuts:
            f.write(f"; {azimut}\n\n")
            first_key = self.ordre[0]
            mask_azim = self._donnees_consolidees[first_key]["INTITULE"] == azimut
            abscisses = self._donnees_consolidees[first_key]["ABSC_CURV"][mask_azim]
            self._ecrire_abs(f, abscisses)
            for key in self.ordre:
                if key in self._donnees_consolidees:
                    data = self._donnees_consolidees[key]
                    mask_azim_ch = data["INTITULE"] == azimut
                    contraintes = {
                        comp: data.get(comp, np.zeros(abscisses.shape))[mask_azim_ch]
                        for comp in self._COMPOSANTES_CONTRAINTES
                    }
                    self._ecrire_contr(f, contraintes, ETIQUETTES[key])

    def _ecrire_rapport_temp(self, f: TextIO):
        data = self._donnees_consolidees
        f.write("; LISTE DES INSTANTS \n\nINST \n\n")
        f.writelines(f"{instant}\n" for instant in self._instants_thermo)
        f.write("\n\n; LISTE DES TEMPERATURES ET CONTRAINTES PAR COUPE \n\n")

        for azimut in self._azimuts:
            f.write(f"; {azimut}\n\n")
            mask_azim = data["INTITULE"] == azimut
            abscisses = np.unique(data["ABSC_CURV"][mask_azim])
            self._ecrire_abs(f, abscisses)
            f.write("TEMP SIGM \n\n")
            for instant in self._instants_thermo:
                mask_inst = (data["INTITULE"] == azimut) & (data["INST"] == instant)
                if not np.any(mask_inst):
                    continue
                f.write(f"; INSTANT {instant}\n\n")
                temperatures = data["TEMP"][mask_inst]
                contraintes = {
                    comp: data[comp][mask_inst] for comp in self._COMPOSANTES_CONTRAINTES
                }
                self._ecrire_temp(f, temperatures, contraintes)
                f.write("\n\n")

    def _ecrire_preambule(self, f: TextIO):
        f.write(f"; CODE_ASTER version {get_version()} \n")
        if self.typefic == "meca":
            f.write("; IMPRESSION AU FORMAT OAR - Modélisation mécanique \n")
        else:
            f.write(
                f"; IMPRESSION AU FORMAT OAR - Modélisation thermo-mécanique {self.modelisation} \n"
            )
        f.write(f'; CREATION {time.strftime("LE %d/%m/%Y A %H:%M:%S")} \n\n')
        if self.titre:
            f.write(f"; {self.titre} \n\n")

    def _ecrire_abs(self, f: TextIO, liste_abscisse: np.ndarray):
        f.write("ABSC \n")
        lignes_gen = (f"   {abscisse:.6e}\n" for abscisse in liste_abscisse)
        f.writelines(lignes_gen)
        f.write("\n\n")

    def _ecrire_contr(self, f: TextIO, contraintes: Dict[str, np.ndarray], etiquette: str):
        f.write(f"{etiquette}\n")
        label = ORDRE_CONTRAINTES["3D"]
        f.write(f";       {' '.join(f'{name:<15}' for name in label)}\n")

        lignes_gen = (
            " ".join(f"{val:15.4E}" for val in ligne) + "\n"
            for ligne in zip(*(contraintes[comp] for comp in label))
        )
        f.writelines(lignes_gen)
        f.write("\n")

    def _ecrire_temp(self, f: TextIO, temperatures: np.ndarray, contraintes: Dict[str, np.ndarray]):
        label = ORDRE_CONTRAINTES[self.modelisation]
        f.write(f"; TEMPERATURE   {' '.join(f'{name:<15}' for name in label)}\n")

        lignes_gen = (
            f"    {ligne[0]:5.1f}     " + " ".join(f"{val:15.4E}" for val in ligne[1:]) + "\n"
            for ligne in zip(temperatures, *(contraintes[comp] for comp in label))
        )
        f.writelines(lignes_gen)
        f.write("\n")

    @classmethod
    def creer_et_imprimer_depuis_args(cls, **args):
        TABL_MECA = args.get("TABL_MECA")
        TABL_THER = args.get("TABL_THER")
        if TABL_MECA is not None and TABL_THER is not None:
            UTMESS("F", "OAR0_2")
            return
        try:
            unite = args["UNITE"]
            ficsortie = LogicalUnitFile.filename_from_unit(unite)
            open(ficsortie, "w").close()
        except KeyError:
            UTMESS("F", "OAR0_1")
            return

        if TABL_MECA is not None:
            instance = cls(ficsortie, "meca", args.get("TITRE"), "3D")
            instance.ordre = list(TABL_MECA[0].keys())
            for key in instance.ordre:
                instance.charg[key] = TABL_MECA[0][key].EXTR_TABLE()
            instance.impression()

        if TABL_THER is not None:
            modele = args.get("MODELE")
            if not modele or not modele.isMechanical():
                UTMESS("F", "OAR0_3")
                return
            modelisation_name = modele.getModelisationName()
            if "PLAN" in modelisation_name:
                modelisation = "PLAN"
            elif "AXIS" in modelisation_name:
                modelisation = "AXIS"
            else:
                modelisation = "3D"

            instance = cls(ficsortie, "temp", args.get("TITRE"), modelisation)
            instance.charg["TEMP"] = TABL_THER[0]["TEMP"].EXTR_TABLE()
            instance.charg["CONTRAINTE"] = TABL_THER[0]["CONTRAINTE"].EXTR_TABLE()
            instance.precision = TABL_THER[0].get("PRECISION", 1e-6)
            instance.precision_critere = TABL_THER[0].get("CRITERE", "ABSOLU")
            instance.impression()


def impr_oar_ops(self, **args):
    """
    Macro IMPR_OAR

    """

    OAR_EF.creer_et_imprimer_depuis_args(**args)
