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


# Thermal CG-HHO validation on the coincident interface of zzzz513j.mmed.

from code_aster.Commands import *
from code_aster import CA

import csv
import json
import os
from math import cos, fsum, pi, sin, sqrt

import numpy as np

CA.init("--test")
test = CA.TestCase()
with open("fort.10", encoding="utf-8") as stream:
    parameters = json.load(stream)

GROUP_CG = ("Haut", "LIAISON_Haut", "Pres", "Sym_Haut", "Droit_Haut")
GROUP_HHO = ("Bas", "LIAISON_Bas", "Encast", "Sym_Bas", "Droit_Bas")
GROUP_VOL = ("Haut", "Bas")
BOUNDARY_CG = ("Pres", "Sym_Haut", "Droit_Haut")
BOUNDARY_HHO = ("Encast", "Sym_Bas", "Droit_Bas")
GROUP_ORIE = ("LIAISON_Haut", "LIAISON_Bas") + BOUNDARY_CG + BOUNDARY_HHO


def require(condition, message):
    if not condition:
        raise ValueError(message)


def nodes_from_groups(mesh, groups):
    connectivity = mesh.getConnectivity()
    return sorted(
        {node for group in groups for cell in mesh.getCells(group) for node in connectivity[cell]}
    )


def bounds(mesh, groups):
    coordinates = mesh.getCoordinates()
    points = np.array(
        [
            (coordinates.getNode(n).x(), coordinates.getNode(n).y())
            for n in nodes_from_groups(mesh, groups)
        ]
    )
    require(len(points) > 0, "Empty mesh group: %s" % (groups,))
    return points.min(axis=0), points.max(axis=0)


def check_geometry(mesh):
    """Check distinct interface nodes, complete coincident segments and bounds."""
    cg_nodes = set(nodes_from_groups(mesh, ("LIAISON_Haut",)))
    hho_nodes = set(nodes_from_groups(mesh, ("LIAISON_Bas",)))
    require(cg_nodes.isdisjoint(hho_nodes), "CG and HHO interface nodes must be distinct.")
    coordinates = mesh.getCoordinates()
    connectivity = mesh.getConnectivity()

    def segments(group):
        result = []
        for cell in mesh.getCells(group):
            points = [
                (coordinates.getNode(n).x(), coordinates.getNode(n).y()) for n in connectivity[cell]
            ]
            require(
                max(y for x, y in points) - min(y for x, y in points) < 1.0e-10,
                "Only a horizontal, straight interface is supported.",
            )
            result.append((min(x for x, y in points), max(x for x, y in points), points[0][1]))
        return np.array(sorted(result))

    upper = segments("LIAISON_Haut")
    lower = segments("LIAISON_Bas")
    require(
        upper.shape == lower.shape and np.allclose(upper, lower, rtol=0.0, atol=1.0e-10),
        "This validation requires a one-to-one coincident interface.",
    )
    # One coupled face per CG cell; otherwise lifting cross terms are missing.
    interface_counts = {cell: 0 for cell in mesh.getCells("Haut")}
    for face in mesh.getCells("LIAISON_Haut"):
        face_nodes = set(connectivity[face])
        neighbours = [
            cell for cell in interface_counts if face_nodes.issubset(set(connectivity[cell]))
        ]
        require(len(neighbours) == 1, "Each CG interface face must have exactly one CG cell.")
        interface_counts[neighbours[0]] += 1
    require(
        max(interface_counts.values(), default=0) == 1,
        "The local lifting requires at most one coupled face per CG cell.",
    )
    cg_min, cg_max = bounds(mesh, ("Haut",))
    hh_min, hh_max = bounds(mesh, ("Bas",))
    y_interface = float(upper[0, 2])
    require(
        abs(cg_min[1] - y_interface) < 1.0e-10 and abs(hh_max[1] - y_interface) < 1.0e-10,
        "Expected CG above and HHO below the interface.",
    )
    require(
        np.allclose(cg_min[0], hh_min[0]) and np.allclose(cg_max[0], hh_max[0]),
        "The two subdomains must have the same horizontal extent.",
    )
    geometry = dict(
        x0=float(cg_min[0]),
        lx=float(cg_max[0] - cg_min[0]),
        yi=y_interface,
        lt=float(cg_max[1] - y_interface),
        lb=float(y_interface - hh_min[1]),
    )
    require(min(geometry["lx"], geometry["lt"], geometry["lb"]) > 0.0, "Invalid domain bounds.")
    print("THERMAL_GEOMETRY " + json.dumps(geometry, sort_keys=True))
    return geometry


def manufactured_expressions(geometry, kappa, reference_kappa, side):
    """T=A(x)B(y), with nonzero, continuous normal conductive flux on y=yi."""
    length = geometry["lt"] if side == "CG" else geometry["lb"]
    lref = 0.5 * (geometry["lt"] + geometry["lb"])
    beta = (
        float(parameters.get("interface_slope", 0.35)) * reference_kappa * length / (kappa * lref)
    )
    xi = "((X-({:.17e}))/({:.17e}))".format(geometry["x0"], geometry["lx"])
    eta = "((Y-({:.17e}))/({:.17e}))".format(geometry["yi"], length)
    a = "({x}*sin({p}*{x}))".format(x=xi, p=pi)
    app = "((2*{p}*cos({p}*{x})-{p2}*{x}*sin({p}*{x}))/({l2}))".format(
        p=pi, p2=pi * pi, x=xi, l2=geometry["lx"] ** 2
    )
    b = "((1+({b})*{y})*(1-{y}**2))".format(b=beta, y=eta)
    bpp = "((-2-6*({b})*{y})/({l2}))".format(b=beta, y=eta, l2=length**2)
    temperature = "({a})*({b})".format(a=a, b=b)
    source = "-({k})*(({app})*({b})+({a})*({bpp}))".format(k=kappa, app=app, b=b, a=a, bpp=bpp)
    return temperature, source


def exact_values(x, y, geometry, kappa, reference_kappa, side):
    length = geometry["lt"] if side == "CG" else geometry["lb"]
    lref = 0.5 * (geometry["lt"] + geometry["lb"])
    beta = (
        float(parameters.get("interface_slope", 0.35)) * reference_kappa * length / (kappa * lref)
    )
    xi, eta = (x - geometry["x0"]) / geometry["lx"], (y - geometry["yi"]) / length
    a = xi * sin(pi * xi)
    ax = (sin(pi * xi) + pi * xi * cos(pi * xi)) / geometry["lx"]
    b = (1 + beta * eta) * (1 - eta * eta)
    by = (beta - 2 * eta - 3 * beta * eta * eta) / length
    return a * b, ax * b, a * by


def mesh_size(mesh):
    linear = mesh.convertToLinear()
    coordinates = linear.getCoordinates()
    connectivity = linear.getConnectivity()
    values = []
    for cell in sorted({c for group in GROUP_VOL for c in linear.getCells(group)}):
        points = np.array([coordinates.getNode(n).getValues() for n in connectivity[cell]])
        values.append(max(np.linalg.norm(p - q) for p in points for q in points))
    return max(values)


def scalar_product(v, w):
    return fsum(a * b for a, b in zip(v.getValues(), w.getValues()))


def nonnegative(value, scale, name):
    require(np.isfinite(value), name + " is not finite.")
    require(value >= -max(abs(scale), 1.0e-12), f"{name} is materially negative: {value}")
    return max(value, 0.0)


def gauss_component(field, component, group):
    values, (cells, components, points, subpoints) = (
        field.toSimpleFieldOnCells().getValuesWithDescription([component], [group])
    )
    result = {(c, p, s): v for c, p, s, v in zip(cells, points, subpoints, values)}
    require(len(result) == len(values), "Duplicate Gauss-point keys.")
    return result


def check_source_additivity(physical, rhs, single_source_problems, reversed_problem):
    """Check the real source loop on one global numbering before solving."""

    def assembled_source(problem):
        elementary = CA.DiscreteComputation(problem).getVolumetricForces(assembly=False)
        vector = elementary.assembleWithLoadFunctions(
            physical.getDOFNumbering(), problem.getListOfLoads(), 0.0
        )
        return np.array(vector.getValues(), dtype=float)

    actual = np.array(rhs.getValues(), dtype=float)
    parts = [assembled_source(problem) for problem in single_source_problems]
    expected = np.sum(parts, axis=0)
    reversed_rhs = assembled_source(reversed_problem)
    require(
        actual.shape == expected.shape == reversed_rhs.shape,
        "Source vectors must share the same global numbering.",
    )
    require(
        bool(
            np.all(np.isfinite(actual))
            and np.all(np.isfinite(expected))
            and np.all(np.isfinite(reversed_rhs))
        ),
        "Nonfinite source vector.",
    )
    scale = max(float(np.linalg.norm(expected)), 1.0e-30)
    diagnostics = dict(
        rhs_norm=float(np.linalg.norm(actual)),
        expected_norm=scale,
        cg_source_norm=float(np.linalg.norm(parts[0])),
        hho_source_norm=float(np.linalg.norm(parts[1])),
        additivity_rel=float(np.linalg.norm(actual - expected) / scale),
        order_dependence_rel=float(np.linalg.norm(actual - reversed_rhs) / scale),
        distance_to_twice_cg_rel=float(np.linalg.norm(actual - 2.0 * parts[0]) / scale),
        distance_to_twice_hho_rel=float(np.linalg.norm(actual - 2.0 * parts[1]) / scale),
    )
    print("THERMAL_SOURCE_CHECK " + json.dumps(diagnostics, sort_keys=True))
    require(
        diagnostics["additivity_rel"] < 1.0e-11,
        "Thermal sources are not additive; see THERMAL_SOURCE_CHECK.",
    )
    require(
        diagnostics["order_dependence_rel"] < 1.0e-11,
        "Thermal source vector depends on load order; see THERMAL_SOURCE_CHECK.",
    )
    return diagnostics


def check_thermal_quadrature(fields, geometry, group, side):
    """Check native coordinates and weights against this rectangular benchmark."""
    keys = sorted(fields[0])
    data = np.array([[values[key] for values in fields] for key in keys], dtype=float)
    require(bool(np.all(np.isfinite(data))), "Nonfinite Gauss data in group %s." % group)
    weights = data[:, 2]
    bad = np.flatnonzero(weights <= 0.0)
    if len(bad):
        index = int(bad[0])
        raise ValueError(
            "Invalid physical Gauss weight: group=%s key=%r W=%.17e"
            % (group, keys[index], weights[index])
        )
    length = geometry["lt"] if side == "CG" else geometry["lb"]
    area = geometry["lx"] * length
    integrated_area = fsum(weights)
    require(
        abs(integrated_area - area) <= 1.0e-9 * area,
        "Gauss weights integrate area %.17e instead of %.17e in %s."
        % (integrated_area, area, group),
    )
    center_x = fsum(weights * data[:, 0]) / integrated_area
    center_y = fsum(weights * data[:, 1]) / integrated_area
    expected_x = geometry["x0"] + 0.5 * geometry["lx"]
    expected_y = geometry["yi"] + (0.5 * length if side == "CG" else -0.5 * length)
    require(
        abs(center_x - expected_x) <= 1.0e-9 * geometry["lx"]
        and abs(center_y - expected_y) <= 1.0e-9 * length,
        "Incorrect quadrature centroid in %s: (%g, %g)." % (group, center_x, center_y),
    )
    ymin = geometry["yi"] if side == "CG" else geometry["yi"] - length
    ymax = geometry["yi"] + length if side == "CG" else geometry["yi"]
    require(
        bool(
            np.all(
                (data[:, 0] >= geometry["x0"] - 1.0e-9 * geometry["lx"])
                & (data[:, 0] <= geometry["x0"] + (1.0 + 1.0e-9) * geometry["lx"])
                & (data[:, 1] >= ymin - 1.0e-9 * length)
                & (data[:, 1] <= ymax + 1.0e-9 * length)
            )
        ),
        "Gauss coordinates outside subdomain %s." % group,
    )
    print(
        "THERMAL_QUADRATURE "
        + json.dumps(
            dict(
                group=group,
                points=len(keys),
                area=integrated_area,
                expected_area=area,
                center_x=center_x,
                center_y=center_y,
                weight_min=float(weights.min()),
                weight_max=float(weights.max()),
            ),
            sort_keys=True,
        )
    )


def gradient_errors(model, material, temperature, geometry, kappa_cg, kappa_hho):
    """Compare plain CG / reconstructed HHO gradients at native thermal Gauss points.

    FLUX_ELGA does not include the new interface lifting on the CG side.
    """
    result = CREA_RESU(
        OPERATION="AFFE",
        TYPE_RESU="EVOL_THER",
        NOM_CHAM="TEMP",
        AFFE=_F(CHAM_GD=temperature, INST=0.0, MODELE=model, CHAM_MATER=material),
    )
    result = CALC_CHAMP(reuse=result, RESULTAT=result, THERMIQUE=("FLUX_ELGA",))
    flux = result.getField("FLUX_ELGA", result.getIndexes()[0])
    coordinates = CALC_CHAM_ELEM(MODELE=model, GROUP_MA=GROUP_VOL, OPTION="COOR_ELGA")
    error_grad = exact_grad = error_flux = exact_flux = 0.0
    reference_kappa = min(kappa_cg, kappa_hho)
    for group, side, kappa in (("Haut", "CG", kappa_cg), ("Bas", "HHO", kappa_hho)):
        fields = [gauss_component(coordinates, c, group) for c in ("X", "Y", "W")]
        fields += [gauss_component(flux, c, group) for c in ("FLUX", "FLUY")]
        keys = set(fields[0])
        require(
            keys and all(set(values) == keys for values in fields),
            "Flux and geometry must use exactly the same thermal Gauss points.",
        )
        check_thermal_quadrature(fields, geometry, group, side)
        for key in sorted(keys):
            x, y, weight, qx, qy = [values[key] for values in fields]
            require(weight > 0.0, "Nonpositive physical Gauss weight.")
            _, tx, ty = exact_values(x, y, geometry, kappa, reference_kappa, side)
            error_grad += weight * ((-qx / kappa - tx) ** 2 + (-qy / kappa - ty) ** 2)
            exact_grad += weight * (tx * tx + ty * ty)
            error_flux += weight * ((qx + kappa * tx) ** 2 + (qy + kappa * ty) ** 2)
            exact_flux += weight * kappa * kappa * (tx * tx + ty * ty)
    require(exact_grad > 0.0 and exact_flux > 0.0, "Zero exact gradient or flux norm.")
    return sqrt(error_grad / exact_grad), sqrt(error_flux / exact_flux)


def direct_jump_evaluator(mesh, physical, geometry, nodes, components, rows, kappa_cg):
    """Post-process the projected jump on coincident horizontal edges for k=2."""
    q, w = np.polynomial.legendre.leggauss(4)
    basis = np.column_stack((np.ones_like(q), q, q**2))
    mass = basis.T @ (w[:, None] * basis)
    x0, length = geometry["x0"], geometry["lx"]
    xi = f"((X-({x0:.17g}))/({length:.17g}))"
    hho = CA.HHO(physical)
    projected = []
    for expression in ("1.", xi, f"{xi}**2"):
        field = hho.projectOnHHOSpace(FORMULE(VALE=expression, NOM_PARA=("X", "Y")))
        values, (nn, cc) = field.getValuesWithDescription([], [])
        projected.append(dict(zip(zip(nn, cc), values)))

    coords, connectivity = mesh.getCoordinates(), mesh.getConnectivity()
    row_map = dict(zip(zip(nodes, components), rows))
    face_dofs = {}
    for key, row in row_map.items():
        if key[1].startswith("HHO_FT"):
            face_dofs.setdefault(key[0], []).append((key, row))

    def edges(group):
        return sorted(
            (
                sorted((coords.getNode(n).x(), n) for n in connectivity[cell])
                for cell in mesh.getCells(group)
            ),
            key=lambda edge: edge[0][0],
        )

    cg_edges, hho_edges = edges("LIAISON_Haut"), edges("LIAISON_Bas")
    require(len(cg_edges) == len(hho_edges) > 0, "Expected coincident interface edges.")
    faces = []
    for cg, hh in zip(cg_edges, hho_edges):
        left, right = cg[0][0], cg[-1][0]
        require(len(cg) == 4 and len(hh) == 3 and right > left, "Expected SEG4/SEG3.")
        require(
            np.allclose([left, right], [hh[0][0], hh[-1][0]], rtol=0.0, atol=1.0e-10),
            "Interface edges do not match.",
        )
        t = 2.0 * (np.asarray([x for x, _ in cg]) - left) / (right - left) - 1.0
        require(
            np.allclose(t, [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0], rtol=0.0, atol=1.0e-9),
            "Expected affine cubic CG edge.",
        )
        lagrange = np.ones((len(q), 4))
        for i in range(4):
            for j in range(4):
                if i != j:
                    lagrange[:, i] *= (q - t[j]) / (t[i] - t[j])
        cg_to_local = np.linalg.solve(mass, basis.T @ (w[:, None] * lagrange))
        local_dofs = [item for _, node in hh for item in face_dofs.get(node, ())]
        require(len(local_dofs) == 3, "Expected three HHO face coefficients.")
        native = np.array([[p[key] for p in projected] for key, _ in local_dofs])
        center = ((left - x0) + (right - x0)) / (2.0 * length)
        radius = (right - left) / (2.0 * length)
        # Convert projections of 1, xi, xi^2 to projections of 1, t, t^2.
        calibration = np.column_stack(
            (
                native[:, 0],
                (native[:, 1] - center * native[:, 0]) / radius,
                (native[:, 2] - 2.0 * center * native[:, 1] + center**2 * native[:, 0]) / radius**2,
            )
        )
        require(
            np.linalg.cond(calibration, p=np.inf) < 1.0e8, "Invalid HHO face basis calibration."
        )
        faces.append(
            (
                [row_map[node, "TEMP"] for _, node in cg],
                [row for _, row in local_dofs],
                cg_to_local,
                calibration,
            )
        )

    def evaluate(field):
        values = np.asarray(field.getValues())
        terms = []
        for cg_rows, hh_rows, cg_to_local, calibration in faces:
            mismatch = cg_to_local @ values[cg_rows] - np.linalg.solve(calibration, values[hh_rows])
            jump = basis @ mismatch
            # ds/h_F = dt/2 on each complete straight edge.
            terms.extend(0.5 * kappa_cg * w * jump**2)
        value = fsum(terms)
        require(np.isfinite(value), "Nonfinite direct jump energy.")
        return value

    return evaluate


def solve(mesh, order, gamma, kappa_cg, kappa_hho):
    geometry = check_geometry(mesh)
    mesh = MODI_MAILLAGE(reuse=mesh, MAILLAGE=mesh, ORIE_PEAU=_F(GROUP_MA_PEAU=GROUP_ORIE))
    model = AFFE_MODELE(
        MAILLAGE=mesh,
        AFFE=(
            _F(GROUP_MA=GROUP_CG, PHENOMENE="THERMIQUE", MODELISATION="PLAN"),
            _F(
                GROUP_MA=GROUP_HHO,
                PHENOMENE="THERMIQUE",
                MODELISATION="PLAN_HHO",
                FORMULATION=order,
            ),
        ),
    )
    mat_cg = DEFI_MATERIAU(THER=_F(LAMBDA=kappa_cg, RHO_CP=1.0))
    mat_hho = DEFI_MATERIAU(THER=_F(LAMBDA=kappa_hho, RHO_CP=1.0))
    material = AFFE_MATERIAU(
        MAILLAGE=mesh,
        MODELE=model,
        AFFE=(_F(GROUP_MA=GROUP_CG, MATER=mat_cg), _F(GROUP_MA=GROUP_HHO, MATER=mat_hho)),
    )
    reference_kappa = min(kappa_cg, kappa_hho)
    t_cg, f_cg = manufactured_expressions(geometry, kappa_cg, reference_kappa, "CG")
    t_hho, f_hho = manufactured_expressions(geometry, kappa_hho, reference_kappa, "HHO")
    exact_hho = FORMULE(VALE=t_hho, NOM_PARA=("X", "Y"))
    sources = (
        AFFE_CHAR_THER_F(
            MODELE=model, SOURCE=_F(GROUP_MA="Haut", SOUR=FORMULE(VALE=f_cg, NOM_PARA=("X", "Y")))
        ),
        AFFE_CHAR_THER_F(
            MODELE=model, SOURCE=_F(GROUP_MA="Bas", SOUR=FORMULE(VALE=f_hho, NOM_PARA=("X", "Y")))
        ),
    )
    dirichlet = (
        AFFE_CHAR_CINE(MODELE=model, THER_IMPO=_F(GROUP_MA=BOUNDARY_CG, TEMP=0.0)),
        AFFE_CHAR_CINE(MODELE=model, THER_IMPO=_F(GROUP_MA=BOUNDARY_HHO, TEMP=0.0)),
    )
    method = parameters.get("method", "NITSCHE")

    def problem(coefficient, active_sources=None):
        coupling = AFFE_CHAR_THER(
            MODELE=model,
            LIAISON_MASSIF=_F(
                GROUP_MA_ESCL="LIAISON_Haut",
                GROUP_MA_MAIT="LIAISON_Bas",
                METHODE=method,
                COEF_PENA=coefficient * kappa_cg,
                APPARIEMENT="MORTAR",
                TYPE_APPA="FORCEBRUTE",
                APPA_TOLE=1.0e-8,
                AIRE_TOLE=1.0e-8,
            ),
        )
        physical = CA.PhysicalProblem(model, material)
        for load in (sources if active_sources is None else active_sources) + (coupling,):
            physical.addLoad(load)
        for condition in dirichlet:
            physical.addDirichletBC(condition)
        physical.computeDOFNumbering()
        return physical

    physical = problem(gamma)
    discrete = CA.DiscreteComputation(physical)
    volume_element = discrete.getLinearStiffnessMatrix(with_dual=True, assembly=False)
    coupling_element = discrete.getThermalLinearCouplingMatrix(None)

    def assembled(terms, physical_problem=physical):
        matrix = CA.AssemblyMatrixTemperatureReal(physical_problem)
        matrix.assemble(terms, physical_problem.getListOfLoads())
        return matrix

    matrix = assembled([volume_element, coupling_element])
    volume_matrix = assembled([volume_element])
    coupling_matrix = assembled([coupling_element])
    rhs = discrete.getVolumetricForces()
    source_diagnostics = check_source_additivity(
        physical,
        rhs,
        [problem(gamma, (source,)) for source in sources],
        problem(gamma, sources[::-1]),
    )
    solver = CA.MumpsSolver()
    solver.factorize(matrix)
    numerical = solver.solve(rhs, discrete.getDirichletBC())
    (nodes, components), rows = numerical.getDescription().getDOFsWithDescription([], [], True)
    cg_nodes = set(nodes_from_groups(mesh, GROUP_CG))
    cg_rows = [r for n, c, r in zip(nodes, components, rows) if c == "TEMP" and n in cg_nodes]
    hho_rows = [r for c, r in zip(components, rows) if c.startswith("HHO_")]
    require(cg_rows and hho_rows, "Both CG TEMP and HHO DOFs must be present.")

    # Check the HHO-to-CG block.
    vector = numerical.copy()
    values = np.zeros(numerical.size())
    values[hho_rows] = np.sin(np.array(hho_rows) + 1.0)
    vector.setValues(values.tolist())
    coupling_action = np.array((coupling_matrix * vector).getValues())
    cross_norm = float(np.linalg.norm(coupling_action[cg_rows]))
    require(
        cross_norm > 1.0e-12 * max(np.linalg.norm(coupling_action), 1.0e-30),
        "The assembled HHO-to-CG block appears to be zero.",
    )

    projection = CA.HHO(physical).projectOnHHOSpace(exact_hho)
    values_hho, (nodes_hho, components_hho) = projection.getValuesWithDescription([], [])
    projection_map = {(n, c): v for n, c, v in zip(nodes_hho, components_hho, values_hho)}
    exact_reduced = numerical.copy()
    values = [0.0] * numerical.size()
    coordinates = mesh.getCoordinates()
    for node, component, row in zip(nodes, components, rows):
        # Mixed HHO fields may contain zero CG entries; use nodal CG values.
        if component == "TEMP" and node in cg_nodes:
            p = coordinates.getNode(node)
            values[row] = exact_values(p.x(), p.y(), geometry, kappa_cg, reference_kappa, "CG")[0]
        elif component.startswith("HHO_") and (node, component) in projection_map:
            values[row] = projection_map[node, component]
        else:
            raise ValueError("Unassigned exact DOF: %r" % ((node, component),))
    exact_reduced.setValues(values)
    error = exact_reduced - numerical

    bulk_error = nonnegative(
        scalar_product(error, volume_matrix * error),
        scalar_product(exact_reduced, volume_matrix * exact_reduced),
        "Bulk error",
    )
    if order == "QUADRATIQUE" and method == "NITSCHE":
        jump_measure = direct_jump_evaluator(
            mesh, physical, geometry, nodes, components, rows, kappa_cg
        )
    else:
        # C(gamma+1)-C(gamma) isolates B_Gamma, also when gamma=0.
        plus = problem(gamma + 1.0)
        plus_element = CA.DiscreteComputation(plus).getThermalLinearCouplingMatrix(None)
        # Use the same DOF numbering for both assemblies.
        plus_matrix = assembled([plus_element])

        def jump_square(field):
            action_plus = plus_matrix * field
            action = coupling_matrix * field
            value = scalar_product(field, action_plus - action)
            scale = max(abs(scalar_product(field, action_plus)), abs(scalar_product(field, action)))
            return nonnegative(value, scale, "Interface energy")

        jump_measure = jump_square
    penalty_error = gamma * jump_measure(error)
    reference = scalar_product(exact_reduced, volume_matrix * exact_reduced) + gamma * jump_measure(
        exact_reduced
    )
    require(reference > 0.0, "Nonpositive reference energy.")
    print(
        "THERMAL_DISCRETE_ENERGY "
        + json.dumps(
            dict(
                error_energy_rel=sqrt((bulk_error + penalty_error) / reference),
                error_bulk_rel=sqrt(bulk_error / reference),
                error_interface_rel=sqrt(penalty_error / reference),
            ),
            sort_keys=True,
        )
    )
    direct_grad, direct_flux = gradient_errors(
        model, material, numerical, geometry, kappa_cg, kappa_hho
    )
    return dict(
        h=mesh_size(mesh),
        error_energy_rel=sqrt((bulk_error + penalty_error) / reference),
        error_bulk_rel=sqrt(bulk_error / reference),
        error_interface_rel=sqrt(penalty_error / reference),
        error_gradient_rel=direct_grad,
        error_flux_rel=direct_flux,
        jump=sqrt(jump_measure(numerical)),
        cg_dofs=len(cg_rows),
        hho_dofs=len(hho_rows),
        coupling_cross_norm=cross_norm,
        source_additivity_rel=source_diagnostics["additivity_rel"],
        source_order_dependence_rel=source_diagnostics["order_dependence_rel"],
    )


def prepared_mesh(order, refinements):
    mesh = LIRE_MAILLAGE(UNITE=20)
    if order == "CONSTANTE":
        mesh = mesh.convertToLinear()
    elif order == "LINEAIRE":
        mesh = mesh.convertToQuadratic()
    else:
        mesh = mesh.convertToCubic()
    mesh = CREA_MAILLAGE(MAILLAGE=mesh, MODI_HHO=_F(GROUP_MA=GROUP_HHO))
    if refinements:
        mesh = mesh.refine(refinements)
    return mesh


mode = os.environ.get("THER_CG_HHO_MODE", parameters.get("mode", "convergence"))
label = os.environ.get("THER_CG_HHO_LABEL", "compiled-variant-not-labelled")
gamma_default = float(os.environ.get("THER_CG_HHO_GAMMA", parameters.get("gamma0", 10.0)))
require(mode in ("convergence", "gamma_sweep", "contrast"), "Unknown study mode.")
require(gamma_default >= 0.0, "gamma0 must be nonnegative.")
kappa_cg = float(parameters.get("kappa_cg", 1.0))
kappa_hho = float(parameters.get("kappa_hho", 1.0))
require(min(kappa_cg, kappa_hho) > 0.0, "Conductivities must be positive.")
records = []
for order in parameters.get("formulations", ["LINEAIRE"]):
    require(order in ("CONSTANTE", "LINEAIRE", "QUADRATIQUE"), "Unsupported HHO formulation.")
    levels = (
        range(int(os.environ.get("THER_CG_HHO_LEVELS", parameters.get("number_of_refinements", 5))))
        if mode == "convergence"
        else [int(parameters.get("sweep_refinement", 3))]
    )
    for level in levels:
        gammas = (
            parameters.get("gamma_values", [0.01, 0.1, 1.0, 10.0, 300.0])
            if mode == "gamma_sweep"
            else [gamma_default]
        )
        ratios = (
            parameters.get("contrast_values", [1.0, 10.0, 1000.0])
            if mode == "contrast"
            else [kappa_hho / kappa_cg]
        )
        for gamma in gammas:
            for ratio in ratios:
                gamma, ratio = float(gamma), float(ratio)
                require(gamma >= 0.0 and ratio > 0.0, "Invalid gamma or contrast.")
                row = dict(
                    mode=mode,
                    label=label,
                    formulation=order,
                    method=parameters.get("method", "NITSCHE"),
                    level=level,
                    gamma0=gamma,
                    kappa_cg=kappa_cg,
                    kappa_hho=kappa_cg * ratio,
                    contrast=ratio,
                    status="OK",
                )
                try:
                    row.update(
                        solve(prepared_mesh(order, level), order, gamma, kappa_cg, kappa_cg * ratio)
                    )
                except Exception as exc:
                    if mode == "convergence":
                        raise
                    row.update(status="FAILED", message=str(exc))
                records.append(row)
                print("THERMAL_CG_HHO " + json.dumps(row, sort_keys=True))

columns = sorted({key for record in records for key in record})
output = os.environ.get("THER_CG_HHO_CSV", "fort.80")
with open(output, "w", newline="", encoding="utf-8") as stream:
    writer = csv.DictWriter(stream, fieldnames=columns)
    writer.writeheader()
    writer.writerows(records)
print("THERMAL_CG_HHO_CSV " + os.path.abspath(output))
test.assertTrue(any(row["status"] == "OK" for row in records))
optimal_order = {"CONSTANTE": 1, "LINEAIRE": 2, "QUADRATIQUE": 3}
if mode == "convergence":
    for order in parameters.get("formulations", ["LINEAIRE"]):
        selected = [row for row in records if row["formulation"] == order]
        require(len(selected) >= 3, "At least three meshes are needed for a convergence rate.")
        hs = np.array([row["h"] for row in selected])
        test.assertTrue(bool(np.all(np.diff(hs) < 0.0)))
        target = optimal_order[order]
        for quantity in ("error_energy_rel", "error_gradient_rel"):
            errors = np.array([row[quantity] for row in selected])
            test.assertTrue(bool(np.all(np.isfinite(errors)) and np.all(errors > 0.0)))
            test.assertTrue(bool(errors[-1] < errors[0]))
            tail = min(3, len(hs))
            rate = float(np.polyfit(np.log(hs[-tail:]), np.log(errors[-tail:]), 1)[0])
            print(
                "THERMAL_RATE formulation=%s quantity=%s tail_rate=%.6f target=%d"
                % (order, quantity, rate, target)
            )
            if parameters.get("check_rates", False):
                test.assertTrue(rate >= target - float(parameters.get("rate_tolerance", 0.4)))
test.printSummary()
FIN()
