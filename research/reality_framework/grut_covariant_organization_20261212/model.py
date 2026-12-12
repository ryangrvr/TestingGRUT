"""Local constitutive action for GRUT's covariant material comparison."""

from dataclasses import dataclass

import numpy as np


# X, Y, Z; organization; availability; massless and massive probes;
# five components of a symmetric trace-free material strain record.
FIELD_COUNT = 12
ORGANIZATION = 3
AVAILABILITY = 4
PROBES = slice(4, 7)
RECORD = slice(7, 12)
EYE = np.eye(3)
STF = np.array([
    [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
    [[1, 0, 0], [0, 1, 0], [0, 0, -2]],
    [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
    [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
    [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
], dtype=float) / np.sqrt([2, 6, 2, 2, 2])[:, None, None]


@dataclass(frozen=True)
class Parameters:
    planck_mass: float = 10.0
    density: float = 1.0
    fluid_w: float = 0.125
    static_shear_fraction: float = 0.125
    record_shear_fraction: float = 0.0625
    record_gap: float = 2.0
    record_speed_squared: float = 0.25
    order_inertia: float = 0.01
    order_scale: float = 3.0
    availability_center: float = np.pi / 3


DEFAULT = Parameters()


def availability(chi):
    return (1 + np.cos(chi)**2) / 2


def order_fraction(order):
    return order**2 / (1 + order**2)


def order_minimum_squared(density):
    return (1 - density) / (1 + density)


def isotropic_energy(density, order, parameters=DEFAULT):
    fluid = parameters.density * density**(1 + parameters.fluid_w)
    separation = order**2 - order_minimum_squared(density)
    potential = parameters.order_inertia * parameters.order_scale**2 * separation**2 / 4
    return fluid + potential


def isotropic_energy_density_derivative(density, order, parameters=DEFAULT):
    fluid = (1 + parameters.fluid_w) * parameters.density * density**parameters.fluid_w
    separation = order**2 - order_minimum_squared(density)
    potential = parameters.order_inertia * parameters.order_scale**2 * separation / (1 + density)**2
    return fluid + potential


def isotropic_energy_order_derivative(density, order, parameters=DEFAULT):
    return (parameters.order_inertia * parameters.order_scale**2 *
            (order**2 - order_minimum_squared(density)) * order)


def constitutive_coefficients(density, order, parameters=DEFAULT):
    enthalpy = (1 + parameters.fluid_w) * parameters.density * density**(1 + parameters.fluid_w)
    fraction = order_fraction(order)
    static = parameters.static_shear_fraction * enthalpy * fraction
    coupling = parameters.record_shear_fraction * enthalpy
    inertia = 2 * coupling / parameters.record_gap**2
    return fraction, static, coupling, inertia


def lagrangian(fields, gradients, velocities, q_inverse, parameters=DEFAULT):
    """Matter Lagrangian per proper four-volume in a chart normal frame.

    Leading dimensions may be broadcast. The admitted branch has a positive
    three-by-three material Gram matrix and a regular velocity Legendre map.
    """
    invariants = (gradients @ q_inverse @ gradients.swapaxes(-2, -1)
                  - velocities[..., :, None] * velocities[..., None, :])
    material_gram = invariants[..., :3, :3]
    density = np.sqrt(np.linalg.det(material_gram))
    normal_shape = material_gram / density[..., None, None]**(2 / 3)
    strain = (normal_shape - np.trace(normal_shape, axis1=-2, axis2=-1)[..., None, None] * EYE / 3) / 2
    record = np.einsum("...a,aij->...ij", fields[..., RECORD], STF)
    order = fields[..., ORGANIZATION]
    fraction, static, coupling, inertia = constitutive_coefficients(density, order, parameters)
    difference = fraction[..., None, None] * strain - record

    energy = (isotropic_energy(density, order, parameters)
              + static * np.sum(strain**2, axis=(-2, -1))
              + coupling * np.sum(difference**2, axis=(-2, -1)))
    order_kinetic = -parameters.order_inertia * invariants[..., ORGANIZATION, ORGANIZATION] / 2

    projections = invariants[..., :3, 4:]
    inverse_projections = np.linalg.solve(material_gram, projections)
    spatial_norms = np.sum(projections * inverse_projections, axis=-2)
    field_norms = np.diagonal(invariants, axis1=-2, axis2=-1)[..., 4:]
    time_norms = spatial_norms - field_norms
    optical_norms = density[..., None]**(2 / 3) * np.sum(inverse_projections[..., :3]**2, axis=-2)
    shifted_probes = fields[..., PROBES] - np.array([parameters.availability_center, 0, 0])
    potentials = np.sum(shifted_probes**2 * np.array([1, 0, 1]), axis=-1)
    optical = density / 2 * (np.sum(time_norms[..., :3], axis=-1)
                              - availability(fields[..., AVAILABILITY]) * np.sum(optical_norms, axis=-1)
                              - potentials)
    memory = inertia / 2 * np.sum(
        time_norms[..., 3:] - parameters.record_speed_squared * spatial_norms[..., 3:], axis=-1
    )
    return order_kinetic + optical + memory - energy


def tensor_matrix(density, order, k_physical, parameters=DEFAULT):
    """Canonical squared-frequency matrix on a frozen isotropic background."""
    fraction, static, coupling, _ = constitutive_coefficients(density, order, parameters)
    stiffness = static + coupling * fraction**2
    matter_pole = parameters.record_gap**2 + parameters.record_speed_squared * k_physical**2
    tensor_pole = k_physical**2 + 2 * stiffness / parameters.planck_mass**2
    mixing = parameters.record_gap * np.sqrt(2 * coupling) * fraction / parameters.planck_mass
    return np.array([[tensor_pole, mixing], [mixing, matter_pole]])
