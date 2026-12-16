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

from ...Objects import (
    ContactComputation,
    ContactPairing,
    ParallelContactNew,
    ParallelContactPairing,
    ParallelFrictionNew,
)
from ...Utilities import no_new_attributes, profile, logger
from ..IterationSolver.convergence_manager import ConvergenceManager


class ContactManager:
    """Solve contact problem."""

    defi = pair = comp = None
    coef_cont = coef_frot = None
    problem = None
    nb_pairing = 0
    algo_reso_geom = contact_options = None
    __setattr__ = no_new_attributes(object.__setattr__)

    def __init__(self, c_contact, phys_pb):
        """Initializes the contact manager from a configuration dictionary.

        This constructor configures the solver by separating the main 'DEFINITION'
        (a `ContactNew` instance) and 'ALGO_RESO_GEOM' from other options in
        `c_contact`. It then acts as a factory to instantiate the appropriate
        pairing handler (e.g., standard or parallel) based on the definition.

        Args:
            c_contact (dict): contact configuration dictionary.
            phys_pb (PhysicalProblem): physical problem
        """
        super().__init__()
        self.nb_pairing = 0
        self.defi = c_contact["DEFINITION"]
        self.problem = phys_pb

        self.algo_reso_geom = c_contact["ALGO_RESO_GEOM"]
        self.contact_options = {
            key: value
            for key, value in c_contact.items()
            if key not in ["DEFINITION", "ALGO_RESO_GEOM"]
        }

        if self.defi is not None:
            if isinstance(self.defi, (ParallelFrictionNew, ParallelContactNew)):
                self.pair = ParallelContactPairing(self.defi)
            else:
                self.pair = ContactPairing(self.defi)
            self.comp = ContactComputation(self.defi)
            self.coef_cont, self.coef_frot = self.comp.contactCoefficient()

    @profile
    def pairing(self):
        """Pairing between contact zones."""
        if not self.isEnabled:
            return
        self.pair.compute()

        # Numbering does not change but connectivity yes.
        phys_pb = self.problem
        if isinstance(self.defi, (ParallelFrictionNew, ParallelContactNew)):
            fed_defi = self.defi.getParallelFiniteElementDescriptor()
        else:
            fed_defi = self.defi.getFiniteElementDescriptor()

        if self.isPaired:
            if isinstance(self.pair, ParallelContactPairing):
                fed_pair = self.pair.getParallelFiniteElementDescriptor()
            else:
                fed_pair = self.pair.getFiniteElementDescriptor()
            phys_pb.setContactSlaveFED(fed_defi)
            phys_pb.setContactFED(fed_pair)
            model = phys_pb.getModel()
            loads = phys_pb.getListOfLoads()
            phys_pb.getDOFNumbering().computeRenumbering(model, loads, fed_defi, fed_pair)

        self.nb_pairing += 1

    @profile
    def getPairingCoordinates(self):
        """Get the coordinates field used for pairing.

        Returns:
            MeshCoordinatesField: coordinates of nodes used for pairing
        """
        if not self.isEnabled:
            return
        return self.pair.getCoordinates()

    @profile
    def setPairingCoordinates(self, coor):
        """Set the coordinates field used for pairing.

        Returns:
            coor (MeshCoordinatesField): coordinates of nodes used for pairing
        """
        if not self.isEnabled:
            return
        self.pair.setCoordinates(coor)

    @profile
    def data(self):
        """Compute data for DiscreteComputation.

        Returns:
            (FieldOnCellsReal): data
        """
        if not self.isEnabled or not self.isPaired:
            return
        return self.comp.contactData(
            self.pair, self.problem.getMaterialField(), self.nb_pairing <= 1
        )

    @property
    def isEnabled(self):
        """Contact is enable or not

        Returns:
            bool: True if enable else False
        """
        if self.defi is not None:
            return True

        return False

    @property
    def isPaired(self):
        """Pairing is done or not

        Returns:
            bool: True if paired else False
        """
        if self.comp.hasVirtualCells(self.pair):
            return True

        return False

    def update(self, phys_state):
        """Update contact solver.

        Arguments:
            phys_state (PhysicalSate): physical state
        """
        if not self.isEnabled:
            return
        self.pair.updateCoordinates(phys_state.U)

    def get_reac_geom(self):
        """Return the REAC_GEOM option of the contact fixed-point algorithm.

        Returns:
            str|None: The value of the "REAC_GEOM" option (e.g., "AUTOMATIQUE",
                "CONTROLE", "SANS") if the algorithm is "POINT_FIXE", otherwise None.
        """
        if self.algo_reso_geom == "POINT_FIXE":
            return self.contact_options["REAC_GEOM"]
        return None

    def get_nb_fixed_point_iter(self):
        """Gets the number of fixed-point iterations for the contact resolution.

        The number of iterations depends on the chosen REAC_GEOM strategy:
        - "CONTROLE": A fixed number of iterations is performed.
        - "AUTOMATIQUE": An iterative process with a maximum number of iterations,
        which can be stopped early by a geometric convergence criterion.
        - Other cases ("SANS", or if not using "POINT_FIXE"): A single
        resolution pass is performed.

        Returns:
            int: The number of fixed-point iterations to perform (always >= 1).
        """
        reac_geom = self.get_reac_geom()
        if reac_geom == "CONTROLE":
            # Returns a fixed number of iterations.
            return max(1, self.contact_options["NB_ITER_GEOM"])
        if reac_geom == "AUTOMATIQUE":
            # Returns the maximum number of iterations allowed.
            return max(1, self.contact_options["ITER_GEOM_MAXI"])
        # Default case for "SANS", "NEWTON" algorithm, etc.
        return 1

    def is_geometry_converged(self, conv_manager, state, displ_pairing):
        """Checks if the geometric convergence criterion is met for a fixed-point loop.

        This criterion is used to stop the iterative process when the geometry of
        the contact has stabilized.

        The check is only performed if the `REAC_GEOM` option is set to "AUTOMATIQUE".
        In all other cases, this function immediately returns `False`.

        Convergence is achieved if the geometric residual is below the `RESI_GEOM`
        tolerance. The residual represents the difference between the current
        displacement and the displacement at the last contact pairing.

        Arguments:
            conv_manager (ConvergenceManager): the convergence manager
            state (PhysicalState): the current physical state
            displ_pairing (FieldOnNodesReal): The displacement field from the last
                time the contact geometry was updated

        Returns:
            bool: *True* if the fixed-point loop can be stopped, *False* otherwise
            (always *False* if REAC_GEOM is not "AUTOMATIQUE").
        """
        if self.get_reac_geom() != "AUTOMATIQUE":
            return False
        resi_geom = conv_manager.evalFixedPointGeometricResidual(state.deltaU, displ_pairing)
        refe = self.contact_options["RESI_GEOM"]
        logger.info("<POINT_FIXE> Geometric residual: %s (RESI_GEOM = %s)", resi_geom, refe)
        return resi_geom is not ConvergenceManager.undef and resi_geom <= refe

    def update_contact_geometry(self, phys_state, conv_manager, displ_pairing):
        """Updates the contact pairing based on the selected resolution algorithm
        at the beginning of the current iteration

        The update is conditional:
        - For the "NEWTON" algorithm, the pairing is systematically recomputed
        at each call by invoking self.update() and self.pairing().
        - For the "POINT_FIXE" algorithm, the pairing is only recomputed during
        the prediction step.
        - In all other cases, this function performs no action.

        Arguments:
            phys_state (PhysicalSate): physical state
            conv_manager (ConvergenceManager): convergence_manager
            displ_pairing (FieldOnNodesReal | None): For "POINT_FIXE", this is the
                displacement field from the previous pairing step, used to
                evaluate the geometric convergence criterion. It is not used by
                the "NEWTON" algorithm.

        Returns:
            displ_pairing (FieldOnNodesReal | None):
                - If a pairing was performed for "POINT_FIXE", returns a new
                    displacement field (a copy of phys_state.deltaU) to be used as
                    the reference for the next iteration.
                - In all other cases, returns the `displ_pairing` argument unchanged.
        """
        if self.algo_reso_geom == "NEWTON":
            self.update(phys_state)
            self.pairing()
            return displ_pairing
        elif conv_manager.isPrediction():
            # POINT_FIXE: pairing only at the first Newton iteration of each
            # fixed-point iteration (see solving step)
            logger.info("<POINT_FIXE> Contact pairing is performed")
            self.update(phys_state)
            self.pairing()
            # configuration used for the pairing (for the geometric criterion)
            return phys_state.deltaU.copy()
        return displ_pairing
