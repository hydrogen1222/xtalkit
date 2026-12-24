"""Supercells of a parent cell and their symmetry permutations.

A supercell is an integer matrix ``H`` whose *columns* are the supercell
vectors in parent fractional coordinates.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from xtalkit.disorder.model import Parent


def det3(matrix) -> int:
    return round(np.linalg.det(matrix))


def hermite_normal_forms(volume: int):
    """All lower-triangular HNFs of determinant ``volume`` (one per sublattice)."""
    for a in range(1, volume + 1):
        if volume % a:
            continue
        for b in range(1, volume // a + 1):
            if (volume // a) % b:
                continue
            c = volume // a // b
            for d in range(b):
                for e in range(c):
                    for f in range(c):
                        yield np.array([[a, 0, 0], [d, b, 0], [e, f, c]])


def _is_integer(matrix, tol=1e-6) -> bool:
    return bool(np.all(np.abs(matrix - np.rint(matrix)) < tol))


def inequivalent_shapes(parent: Parent, volume: int) -> list[np.ndarray]:
    """HNFs of one volume that no parent symmetry operation maps onto another."""
    rotations = np.unique(parent.rotations, axis=0)
    kept: list[np.ndarray] = []
    inverses: list[np.ndarray] = []
    for h in hermite_normal_forms(volume):
        images = rotations @ h
        if any(_is_integer(inv @ images[i])
               for inv in inverses for i in range(len(images))):
            continue
        kept.append(h)
        inverses.append(np.linalg.inv(h))
    return kept


def matrix_from_input(parent: Parent, scaling) -> np.ndarray:
    """Convert a scaling matrix of the *input* cell (rows) into ``H``."""
    scaling = np.array(scaling, int)
    if det3(scaling) <= 0:
        raise ValueError("scaling matrix determinant must be positive")
    return (scaling @ parent.input_matrix).T


@dataclass
class Supercell:
    parent: Parent
    matrix: np.ndarray           # H
    lattice: np.ndarray          # rows are supercell vectors (Å)
    frac: np.ndarray             # (N, 3) supercell fractional coordinates
    orbit: np.ndarray            # (N,) parent orbit of each position
    permutations: np.ndarray     # (G, N): image[i] = config[perm[i]]
    translation_permutations: np.ndarray  # pure translations, identity included

    @property
    def volume(self) -> int:
        return det3(self.matrix)

    @property
    def n_positions(self) -> int:
        return len(self.frac)


def _coset_representatives(h: np.ndarray) -> np.ndarray:
    """Parent lattice points inside the supercell, one per translation class."""
    volume = det3(h)
    inverse = np.linalg.inv(h)
    seen: dict[tuple, np.ndarray] = {}
    frontier = [np.zeros(3, int)]
    steps = np.eye(3, dtype=int)
    seen[(0, 0, 0)] = frontier[0]
    while frontier:
        point = frontier.pop()
        for step in steps:
            new = point + step
            key = tuple(int(v) for v in np.rint((inverse @ new) * volume) % volume)
            if key not in seen:
                seen[key] = new
                frontier.append(new)
    if len(seen) != volume:
        raise RuntimeError("failed to generate all supercell translations")
    return np.array(list(seen.values()))


def _match(points: np.ndarray, targets: np.ndarray, lattice: np.ndarray,
           tol: float) -> np.ndarray:
    """Index in ``targets`` of every point, modulo the supercell."""
    result = np.empty(len(points), int)
    for start in range(0, len(points), 128):
        delta = points[start:start + 128, None, :] - targets[None, :, :]
        delta -= np.rint(delta)
        distance = np.linalg.norm(delta @ lattice, axis=2)
        best = distance.argmin(axis=1)
        if np.any(distance[np.arange(len(best)), best] > tol):
            raise ValueError("a symmetry operation does not map sites onto sites; "
                             "try a larger --symprec")
        result[start:start + 128] = best
    if len(np.unique(result)) != len(targets):
        raise ValueError("symmetry mapping is not one-to-one; check the structure")
    return result


def build_supercell(parent: Parent, h: np.ndarray) -> Supercell:
    h = np.array(h, int)
    volume = det3(h)
    if volume <= 0:
        raise ValueError("supercell determinant must be positive")
    inverse = np.linalg.inv(h)
    cosets = _coset_representatives(h)
    cart_free = (parent.frac[None, :, :] + cosets[:, None, :]).reshape(-1, 3)
    frac = (cart_free @ inverse.T) % 1.0
    orbit = np.tile(parent.orbit, volume)
    lattice = h.T @ parent.lattice
    tol = max(parent.symprec * 5, 0.05)

    translations = np.array([
        _match(frac + inverse @ t, frac, lattice, tol) for t in cosets
    ])
    point = []
    for w, t in zip(parent.rotations, parent.translations):
        transformed = inverse @ w @ h
        if not _is_integer(transformed):
            continue  # this operation does not preserve the supercell lattice
        images = frac @ np.rint(transformed).T + inverse @ t
        point.append(_match(images, frac, lattice, tol))
    point = np.array(point)
    # Every space-group operation of the supercell = translation o point op.
    group = np.unique(translations[:, point].reshape(-1, len(frac)), axis=0)
    return Supercell(parent, h, lattice, frac, orbit, group,
                     np.unique(translations, axis=0))
