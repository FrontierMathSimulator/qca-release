"""Exact finite audits for multi-scalar Iwahori fiber products.

The all-depth family theorem is proved symbolically in
the accompanying paper.  This module provides a
fixed-rank integral model that audits its Smith profiles and contracting
residue gates.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

Chart = Literal["affine", "infinity"]


@dataclass(frozen=True)
class MultiScalarProfile:
    """Alignment and cokernel data for one chart."""

    chart: Chart
    a_multiplicity: int
    d_multiplicity: int
    contracting_multiplicity: int
    unit_multiplicity: int
    cokernel_factor_count: int


def alignment_profile(
    a_multiplicity: int, d_multiplicity: int, chart: Chart
) -> MultiScalarProfile:
    """Return the exact scalar alignment profile for a canonical chart."""

    if a_multiplicity < 0 or d_multiplicity < 0:
        raise ValueError("scalar multiplicities must be nonnegative")
    if chart == "affine":
        contracting = a_multiplicity
        unit = d_multiplicity
    elif chart == "infinity":
        contracting = d_multiplicity
        unit = a_multiplicity
    else:
        raise ValueError("chart must be 'affine' or 'infinity'")
    return MultiScalarProfile(
        chart=chart,
        a_multiplicity=a_multiplicity,
        d_multiplicity=d_multiplicity,
        contracting_multiplicity=contracting,
        unit_multiplicity=unit,
        cokernel_factor_count=2 + contracting,
    )


def _adapted_basis(prime: int, a_multiplicity: int, d_multiplicity: int) -> tuple[tuple[int, ...], ...]:
    """Return a basis of the integral multi-scalar fiber-product lattice."""

    if prime < 2:
        raise ValueError("prime must be at least two")
    rank = a_multiplicity + d_multiplicity + 4
    matrix_offset = a_multiplicity + d_multiplicity
    columns: list[tuple[int, ...]] = []

    a_anchor = [0] * rank
    for index in range(a_multiplicity):
        a_anchor[index] = 1
    a_anchor[matrix_offset] = 1
    columns.append(tuple(a_anchor))
    for index in range(a_multiplicity):
        deviation = [0] * rank
        deviation[index] = prime
        columns.append(tuple(deviation))

    d_anchor = [0] * rank
    for index in range(d_multiplicity):
        d_anchor[a_multiplicity + index] = 1
    d_anchor[matrix_offset + 3] = 1
    columns.append(tuple(d_anchor))
    for index in range(d_multiplicity):
        deviation = [0] * rank
        deviation[a_multiplicity + index] = prime
        columns.append(tuple(deviation))

    upper_right = [0] * rank
    upper_right[matrix_offset + 1] = 1
    columns.append(tuple(upper_right))
    lower_left = [0] * rank
    lower_left[matrix_offset + 2] = 1
    columns.append(tuple(lower_left))
    return tuple(columns)


def _to_adapted_coordinates(
    vector: tuple[int, ...], prime: int, a_multiplicity: int, d_multiplicity: int
) -> tuple[int, ...]:
    """Express a valid ambient fiber-product vector in the adapted basis."""

    matrix_offset = a_multiplicity + d_multiplicity
    matrix_a = vector[matrix_offset]
    matrix_d = vector[matrix_offset + 3]
    coordinates = [matrix_a]
    for index in range(a_multiplicity):
        difference = vector[index] - matrix_a
        if difference % prime:
            raise AssertionError("a-scalar fiber congruence failed")
        coordinates.append(difference // prime)
    coordinates.append(matrix_d)
    for index in range(d_multiplicity):
        difference = vector[a_multiplicity + index] - matrix_d
        if difference % prime:
            raise AssertionError("d-scalar fiber congruence failed")
        coordinates.append(difference // prime)
    coordinates.extend((vector[matrix_offset + 1], vector[matrix_offset + 2]))
    return tuple(coordinates)


def canonical_word_left_matrix(
    prime: int,
    depth: int,
    a_multiplicity: int,
    d_multiplicity: int,
    chart: Chart,
) -> sp.ImmutableMatrix:
    """Return left multiplication by a canonical depth word on the order."""

    if depth < 1:
        raise ValueError("depth must be positive")
    profile = alignment_profile(a_multiplicity, d_multiplicity, chart)
    power = prime**depth
    if chart == "affine":
        word = (power, 0, 0, 1)  # [[power,0],[prime*0,1]]
        scalar_a = (power,) * a_multiplicity
        scalar_d = (1,) * d_multiplicity
    else:
        word = (1, 0, 0, power)
        scalar_a = (1,) * a_multiplicity
        scalar_d = (power,) * d_multiplicity
    if profile.contracting_multiplicity < 0:
        raise AssertionError("unreachable negative multiplicity")

    basis = _adapted_basis(prime, a_multiplicity, d_multiplicity)
    matrix_offset = a_multiplicity + d_multiplicity
    columns: list[sp.ImmutableMatrix] = []
    word_a, word_b, word_c, word_d = word
    for basis_vector in basis:
        matrix_a, matrix_b, matrix_c, matrix_d = basis_vector[matrix_offset:]
        output = [0] * len(basis_vector)
        for index, scalar in enumerate(scalar_a):
            output[index] = scalar * basis_vector[index]
        for index, scalar in enumerate(scalar_d):
            ambient_index = a_multiplicity + index
            output[ambient_index] = scalar * basis_vector[ambient_index]
        output[matrix_offset] = word_a * matrix_a + word_b * prime * matrix_c
        output[matrix_offset + 1] = word_a * matrix_b + word_b * matrix_d
        output[matrix_offset + 2] = word_c * matrix_a + word_d * matrix_c
        output[matrix_offset + 3] = prime * word_c * matrix_b + word_d * matrix_d
        coordinates = _to_adapted_coordinates(
            tuple(output), prime, a_multiplicity, d_multiplicity
        )
        columns.append(sp.ImmutableMatrix(coordinates))
    return sp.ImmutableMatrix.hstack(*columns)


def canonical_smith_diagonal(
    prime: int,
    depth: int,
    a_multiplicity: int,
    d_multiplicity: int,
    chart: Chart,
) -> tuple[int, ...]:
    """Compute the exact Smith diagonal for one bounded canonical word."""

    matrix = canonical_word_left_matrix(
        prime, depth, a_multiplicity, d_multiplicity, chart
    )
    smith = smith_normal_form(matrix, domain=sp.ZZ)
    return tuple(abs(int(smith[index, index])) for index in range(smith.rows))


def expected_smith_diagonal(
    prime: int,
    depth: int,
    a_multiplicity: int,
    d_multiplicity: int,
    chart: Chart,
) -> tuple[int, ...]:
    """Return the family theorem's predicted Smith diagonal."""

    profile = alignment_profile(a_multiplicity, d_multiplicity, chart)
    rank = a_multiplicity + d_multiplicity + 4
    nontrivial = profile.cokernel_factor_count
    return (1,) * (rank - nontrivial) + (prime**depth,) * nontrivial


def contracting_residue_gates(
    prime: int,
    depth: int,
    exponent: int,
    beta: int,
    scalar_values: tuple[int, ...],
    scalar_word_values: tuple[int, ...],
) -> tuple[bool, ...]:
    """Check every exact contracting congruence ``r_i^N=beta^N mod pi*S_i``."""

    if prime < 2 or depth < 1 or exponent < 1:
        raise ValueError("prime, depth, and exponent must be positive")
    if len(scalar_values) != len(scalar_word_values):
        raise ValueError("each contracting scalar needs one word scalar")
    expected_valuation = prime**depth
    gates = []
    for scalar, word_scalar in zip(
        scalar_values, scalar_word_values, strict=True
    ):
        if (
            word_scalar == 0
            or word_scalar % expected_valuation
            or (word_scalar // expected_valuation) % prime == 0
        ):
            raise ValueError(
                "contracting word scalars must have exact valuation b"
            )
        modulus = abs(prime * word_scalar)
        gates.append((scalar**exponent - beta**exponent) % modulus == 0)
    return tuple(gates)


def type_c_scalar_lift_exists(a_multiplicity: int, d_multiplicity: int) -> bool:
    """Return whether scalar congruences leave type C complement lifting possible."""

    if a_multiplicity < 0 or d_multiplicity < 0:
        raise ValueError("scalar multiplicities must be nonnegative")
    return a_multiplicity + d_multiplicity == 0
