"""Rounded Poisson compensation for nonlocal updates of a Villain lift."""

import argparse
import itertools
from pathlib import Path

import numpy as np


CAPACITY = 1152
PLANES = list(itertools.combinations(range(4), 2))


def template(length, pair, wrap_axis=None, capacity=CAPACITY):
    time = 2*length
    shape = (time, length, length, length)
    volume = length**3*time
    domain = np.indices(shape).reshape(4, volume)[::-1]
    scale = np.array([length, length, length, time])
    values = 4*np.sum(np.sin(np.pi*domain/scale[:, None])**2, axis=0).reshape(shape)
    values.flat[0] = 1.
    a, b = PLANES[pair]

    # Apply d^T to either an elementary plaquette or a wrapped sheet.
    adjoint = np.zeros((4, *shape))
    bare = np.zeros(shape, dtype=int)
    support = [0, 0, 0, 0]
    if wrap_axis is not None:
        support[3-wrap_axis] = slice(None)
    bare[tuple(support)] = 1
    adjoint[a] = bare - np.roll(bare, 1, axis=3-b)
    adjoint[b] = np.roll(bare, 1, axis=3-a) - bare
    modes = np.fft.fftn(adjoint, axes=(1, 2, 3, 4))
    potential = np.rint(np.fft.ifftn(-capacity * modes / values,
                                    axes=(1, 2, 3, 4)).real).astype(int)
    curl = []
    for i, j in PLANES:
        curl.append(potential[i] + np.roll(potential[j], -1, axis=3-i)
                    - np.roll(potential[i], -1, axis=3-j) - potential[j])
    curl[pair] += capacity * bare
    flux = np.asarray(curl).reshape(6, -1)
    assert np.array_equal(flux.sum(axis=1), capacity * bare.sum() * (np.arange(6) == pair))
    a_dir, a_site = np.nonzero(potential.reshape(4, -1))
    f_dir, f_site = np.nonzero(flux)
    links = np.column_stack((a_site, a_dir, potential.reshape(4, -1)[a_dir, a_site]))
    faces = np.column_stack((f_site, f_dir, flux[f_dir, f_site]))
    return links, faces


def write_templates(length, file, capacity=CAPACITY):
    with file.open("w") as out:
        choices = [(pair, None) for pair in range(len(PLANES))]
        choices += [(pair, axis) for pair, plane in enumerate(PLANES) for axis in range(4) if axis not in plane]
        for pair, axis in choices:
            links, faces = template(length, pair, axis, capacity)
            out.write(f"{len(links)} {len(faces)}\n")
            np.savetxt(out, links, fmt="%d")
            np.savetxt(out, faces, fmt="%d")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument("--capacity", type=int, default=CAPACITY)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    write_templates(args.length, args.output, args.capacity)


if __name__ == "__main__":
    main()
