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

import numpy as np

from ...LinearAlgebra import MatrixScaler
from ...Objects import DiscreteComputation
from ...Supervis import ConvergenceError
from ...Utilities import no_new_attributes, profile, logger
from ..Basics import EventId, EventSource
from .convergence_manager import ConvergenceManager
from .iteration_solver import BaseIterationSolver
from .line_search import BaseLineSearch

# Debug parameters
USE_SCALING = False  # for testing only


# Newton solver class
class NewtonSolver(BaseIterationSolver, EventSource):
    """Solves a step, loops on iterations."""

    __needs__ = ("problem", "state", "keywords", "oper", "linear_solver", "contact")
    solver_type = BaseIterationSolver.SubType.Newton
    _eventid = EventId.IterationSolver
    _data = _converg = _line_search = None
    _use_scaling = None
    _fixed_point_contact_iter = _displ_pairing = None
    __setattr__ = no_new_attributes(object.__setattr__)

    @classmethod
    def builder(cls, context):
        """Builder of NewtonSolver object.

        Args:
            context (Context): Context of the problem.

        Returns:
            instance: New object.
        """
        instance = super().builder(context)
        instance._converg = ConvergenceManager.builder(context)
        instance._line_search = BaseLineSearch.factory(context)
        instance.add_observer(context.stepper)
        instance.add_observer(context.state)
        return instance

    def __init__(self):
        super().__init__()
        self._data = {}
        # - for debug
        self._use_scaling = USE_SCALING

    def initialize(self):
        """Initialize the object for the next step."""
        super().initialize()
        self._converg.initialize()
        iter_glob = self._converg.setdefault("ITER_GLOB_MAXI")
        iter_glob.minValue = 1

    def update(self, deltaU, resi_fields=None, callback=None):
        """Update the physical state.

        Arguments:
            deltaU (FieldOnNodes): Displacement increment.
            resi_fields (dict of FieldOnNodes): Fields of residual values
        """

        self.state.deltaU += deltaU

        for key, field in resi_fields.items():
            self.state.set(key, field)

        if callback:
            callback(deltaU)

    def _resetMatrix(self):
        """Reset matrix if needed

        Arguments:
            current_incr (int): index of the current increment
        """
        if (
            self.update_matr_incr > 0 and self.current_incr % self.update_matr_incr == 0
        ) or self.contact:
            # make unavailable the current tangent matrix
            self.current_matrix = None

    def _get_reac_geom(self):
        """Return the REAC_GEOM option of the contact fixed-point.

        Returns:
            str|None: "AUTOMATIQUE", "CONTROLE", "SANS"... or *None* if there
            is no contact or if the contact does not use ALGO_RESO_GEOM="POINT_FIXE".
        """
        if (
            self.contact
            and self._converg.get_keyword("CONTACT", "ALGO_RESO_GEOM") == "POINT_FIXE"
        ):
            return self._converg.get_keyword("CONTACT", "REAC_GEOM")
        return None

    def _get_nb_fixed_point_iter(self):
        """Return the (maximum) number of fixed-point iterations on the contact geometry.

        Each fixed-point iteration re-pairs the contact zones (first Newton
        iteration) then runs a complete Newton resolution limited by
        ITER_GLOB_MAXI.

        - POINT_FIXE + "CONTROLE": exactly NB_ITER_GEOM iterations,
        - POINT_FIXE + "AUTOMATIQUE": at most ITER_GEOM_MAXI iterations, stopped
          as soon as the geometric criterion is verified,
        - otherwise (no contact, NEWTON, "SANS"): one single Newton resolution.

        Returns:
            int: number of fixed-point iterations (>= 1).
        """
        reac_geom = self._get_reac_geom()
        if reac_geom == "CONTROLE":
            return max(1, self._converg.get_keyword("CONTACT", "NB_ITER_GEOM"))
        if reac_geom == "AUTOMATIQUE":
            return max(1, self._converg.get_keyword("CONTACT", "ITER_GEOM_MAXI"))
        return 1

    def _is_geometry_converged(self):
        """Check the geometric criterion at the end of a fixed-point iteration.

        Only for POINT_FIXE + "AUTOMATIQUE": the configuration used for the
        last pairing must differ from the converged configuration by less
        than RESI_GEOM (relative to the displacement since the beginning of
        the step).

        Returns:
            bool: *True* if the fixed-point loop can be stopped, *False* otherwise
            (always *False* if REAC_GEOM is not "AUTOMATIQUE").
        """
        if self._get_reac_geom() != "AUTOMATIQUE":
            return False
        resi_geom = self._converg.evalFixedPointGeometricResidual(
            self.state.deltaU, self._displ_pairing
        )
        refe = self._converg.get_keyword("CONTACT", "RESI_GEOM")
        logger.info(
            "<POINT_FIXE> Geometric residual: %s (RESI_GEOM = %s)", resi_geom, refe
        )
        return resi_geom is not ConvergenceManager.undef and resi_geom <= refe

    @profile
    def solve(self, current_matrix, callback=None):
        """Solve a step.

        Loop of fixed-point iterations on the contact geometry, each one
        being a complete Newton resolution.
        Without contact fixed-point (most cases), this is one Newton resolution.

        Raises:
            *ConvergenceError* exception in case of error.
        """
        self.current_matrix = current_matrix

        self.oper.initialize()
        nb_fixed_point = self._get_nb_fixed_point_iter()
        for self._fixed_point_contact_iter in range(nb_fixed_point):
            if self._fixed_point_contact_iter > 0:
                logger.info(
                    "<POINT_FIXE> Fixed-point iteration %d / %d",
                    self._fixed_point_contact_iter + 1,
                    nb_fixed_point,
                )
                # restart a Newton resolution: reset the convergence parameters
                # and count the Newton iterations from 0 (=> new pairing)
                self._converg.initialize()
                first_incr = self.current_incr
            else:
                first_incr = 0
            self._solve_newton(first_incr, callback)
            if self._is_geometry_converged():
                break
        else:
            # "AUTOMATIQUE": ITER_GEOM_MAXI reached without geometric convergence
            if self._get_reac_geom() == "AUTOMATIQUE":
                raise ConvergenceError("MECANONLINE9_7")

        self.oper.finalize()
        self._resetMatrix()
        return self.current_matrix

    def _solve_newton(self, first_incr, callback=None):
        """Loop on Newton iterations until convergence or ITER_GLOB_MAXI.

        Arguments:
            first_incr (int): Value of *current_incr* that corresponds to the
                first Newton iteration of this resolution (0 if there is no
                contact fixed-point).

        Raises:
            *ConvergenceError* exception in case of error.
        """
        iter_glob = self._converg.setdefault("ITER_GLOB_MAXI")

        while not self._converg.isFinished():
            iter_glob.value = self.current_incr - first_incr

            # Select type of matrix
            matrix_type = self.matrix_type
            if self.current_incr > 0:
                self._resetMatrix()

            # Should the iteration be executed even if the solver converged ?
            force = self.oper.shouldExecuteIteration(self.current_incr)

            # Solve current iteration
            deltaU, self.current_matrix, resi_fields = self.solve_iteration(
                matrix_type, self.current_matrix, force
            )

            # Update
            self.update(deltaU, resi_fields, callback)
            self.notifyObservers(matrix_type)

            if self.current_incr > 0:
                self.logManager.printConvTableRow(
                    [
                        self.current_incr - 1,
                        self._converg.get("RESI_GLOB_RELA"),
                        self._converg.get("RESI_GLOB_MAXI"),
                        self._converg.get("RESI_REFE_RELA"),
                        self._converg.get("RESI_GEOM"),
                        matrix_type,
                    ]
                )

            self.current_incr += 1

        if not self._converg.isConverged():
            raise ConvergenceError("MECANONLINE9_7")

    @profile
    def solve_iteration(self, matrix_type, matrix=None, force=False):
        """Solve the iteration.

        Arguments:
            matrix_type (str): type of matrix used.
            matrix (AssemblyMatrixDisplacementReal, optional): Stiffness matrix
                to be reused.

        Returns:
            tuple (FieldOnNodesReal, AssemblyMatrixDisplacementReal): Tuple
            with incremental primal, Jacobian matrix used (if computed).
        """
        # -- We need the matrix to have scaling factor for Lagrange

        # Specific operations for contact
        self._update_contact_geometry()
        # Preparation of the linear system
        jacobian = self._get_jacobian_iteration(matrix, matrix_type)
        # Get scaling for Lagrange (j'aimerais bien m'en débarasser de là)
        scaling = self.oper.getLagrangeScaling(matrix_type)
        # Compute residual
        residuals = self._compute_residuals(scaling)
        # Evaluate convergence
        resi_fields = self._converg.evalNormResidual(residuals)
        deltaU = self._compute_primal_incr(residuals, jacobian, force, scaling)
        # evaluate geometric - convergence
        self._converg.evalGeometricResidual(deltaU)
        self.notifyObservers(matrix_type)

        return deltaU, jacobian, resi_fields

    def _compute_primal_incr(self, residuals, jacobian, force, scaling):
        """
        Solve the linear system to obtain the current solution increment
        """
        if not self._converg.isConverged() or force:
            disc_comp = DiscreteComputation(self.problem)

            # Compute Dirichlet BC
            diriBCs = disc_comp.getIncrementalDirichletBC(self.state.time_curr, self.state.U)

            with MatrixScaler.matrixScaler(
                jacobian,
                residuals.resi,
                merge_dof=[["DX", "DY"], ["LAGS_C", "LAGS_F1"]],
                scaling_type=self._use_scaling,
                verbose=False,
            ) as matScaler:
                # Solve linear system
                if not jacobian.isFactorized():
                    self.linear_solver.factorize(jacobian, raiseException=True)
                deltaU = self.linear_solver.solve(residuals.resi, diriBCs)
                # Unscale if MatrixScaler is used
                matScaler.unscaleSolution(deltaU)
                if not self._converg.isPrediction():
                    if self._line_search.isEnabled() and not force:
                        deltaU = self._line_search.solve(deltaU, scaling)
        else:
            deltaU = self.state.createPrimal(self.problem, 0.0)

        return deltaU

    def _get_jacobian_iteration(self, matrix, matrix_type):
        """Obtain the Jacobian matric (recompute or use the one provided)

        Arguments:
            matrix_type (str): type of matrix used.
            matrix (AssemblyMatrixDisplacementReal, optional): Stiffness matrix
                to be reused.

        Returns:
            jacobian (AssemblyMatrixDisplacementReal) : Stiffness matrix to use
            in the current iteration
        """
        return matrix or self.oper.getJacobian(matrix_type)

    def _compute_residuals(self, scaling):
        """Computation of the residual"""
        residuals = self.oper.getResidual(scaling)
        return residuals

    def _update_contact_geometry(self):
        """Update the pairing for contact"""
        if self.contact:
            if self._converg.get_keyword("CONTACT", "ALGO_RESO_GEOM") == "NEWTON":
                self.contact.update(self.state)
                self.contact.pairing()
            elif self._converg.isPrediction():
                # POINT_FIXE: pairing only at the first Newton iteration of each
                # fixed-point iteration (see solve)
                logger.info("<POINT_FIXE> Contact pairing is performed")
                self.contact.update(self.state)
                self.contact.pairing()
                # configuration used for the pairing (for the geometric criterion)
                self._displ_pairing = self.state.deltaU.copy()

    def notifyObservers(self, matrix_type):
        """Notify observers about the convergence.

        Arguments:
            matrix_type (str): Type of matrix used.
        """
        self._data = self._converg.getParameters()
        self._data["matrix"] = matrix_type
        self._data["isConverged"] = self._converg.isConverged()
        super().notifyObservers()

    def get_state(self):
        """Returns the current residuals to be shared with observers."""
        return self._data
