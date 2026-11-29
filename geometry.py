"""Static coordinate geometry adapted from the local SALAD analysis utilities."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np


def read_curve(path: Path) -> np.ndarray:
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, strict=True)
        if reader.fieldnames != ["x", "y", "z"]:
            raise ValueError("Expected the CSV columns x,y,z")
        points = []
        for row in reader:
            try:
                if None in row or None in row.values():
                    raise ValueError
                points.append([float(row[axis]) for axis in ("x", "y", "z")])
            except ValueError:
                raise ValueError(f"Expected three numbers at line {reader.line_num}") from None
    return np.asarray(points, dtype=float)


def curve_points(points: np.ndarray, minimum: int = 2) -> np.ndarray:
    curve = np.asarray(points, dtype=float)
    if curve.ndim != 2 or curve.shape[1] != 3 or len(curve) < minimum:
        raise ValueError(f"A curve must contain at least {minimum} three-dimensional points")
    if not np.isfinite(curve).all():
        raise ValueError("Coordinates must be finite")
    return curve


def terminal_distance(points: np.ndarray) -> float:
    curve = curve_points(points)
    return float(np.linalg.norm(curve[-1] - curve[0]))


def gauss_linking_estimate(first: np.ndarray, second: np.ndarray) -> float:
    """Approximate linking between two supplied disjoint closed polylines."""
    first = curve_points(first, minimum=4)
    second = curve_points(second, minimum=4)
    for curve in (first, second):
        if not np.allclose(curve[0], curve[-1], atol=1e-8, rtol=0):
            raise ValueError("Repeat the first vertex at the end of each closed curve")

    step_first = np.diff(first, axis=0)
    step_second = np.diff(second, axis=0)
    if np.any(np.linalg.norm(step_first, axis=1) == 0) or np.any(np.linalg.norm(step_second, axis=1) == 0):
        raise ValueError("Remove repeated adjacent vertices")

    midpoint_first = (first[1:] + first[:-1]) / 2
    midpoint_second = (second[1:] + second[:-1]) / 2
    displacement = midpoint_first[:, None, :] - midpoint_second[None, :, :]
    distances = np.linalg.norm(displacement, axis=-1)
    if np.any(distances <= 1e-12):
        raise ValueError("The curves have coincident segment midpoints")
    cross_steps = np.cross(step_first[:, None, :], step_second[None, :, :])
    contributions = np.sum(displacement * cross_steps, axis=-1) / (4 * np.pi * distances**3)
    return float(contributions.sum())


def synthetic_demo() -> dict[str, float]:
    parameter = np.linspace(0, 2 * np.pi, 201)
    cosine, sine = np.cos(parameter), np.sin(parameter)
    zero = np.zeros_like(parameter)
    reference = np.column_stack((cosine, sine, zero))
    linked = np.column_stack((1 + cosine, zero, sine))
    unlinked = linked + np.array([3.0, 0.0, 0.0])
    return {
        "linked_circles": gauss_linking_estimate(reference, linked),
        "unlinked_circles": gauss_linking_estimate(reference, unlinked),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("curve", type=Path, nargs="?", help="CSV coordinate path (x,y,z)")
    parser.add_argument("--second", type=Path, help="second closed curve for the linking estimate")
    args = parser.parse_args()
    if args.second and args.curve is None:
        parser.error("--second requires a first curve")
    try:
        if args.curve is None:
            result = synthetic_demo()
        else:
            first = read_curve(args.curve)
            result = {"terminal_distance": terminal_distance(first)}
            if args.second:
                result["gauss_linking_estimate"] = gauss_linking_estimate(first, read_curve(args.second))
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f"{exc}\n")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
