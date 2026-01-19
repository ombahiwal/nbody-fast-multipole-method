#!/usr/bin/env python3
"""Visualize the GR-style FMM interaction structure (uniform-level octree).

This script is meant for *explaining* the algorithm:
- builds the same kind of uniform-level tree used in src/fmm.cpp
- marks occupied leaf boxes
- highlights, for one chosen target particle, the leaf box, its 27 near neighbors,
  and its GR interaction list boxes (offsets in [-3,3]^3 excluding near neighbors)

It produces a 2D XY projection image (PNG).

Example:
  python3 tools/visualize_fmm_structure.py \
    --file data/scenario1.csv --bodies 2000 --max-leaf 100 --order 4 \
    --target-index 0 --out fmm_structure.png

Notes:
- This is a visualization/teaching tool; it does not compute forces.
- It replicates the leaf-level selection logic (roughly) from src/fmm.cpp.
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple


@dataclass(frozen=True)
class Vec3:
    x: float
    y: float
    z: float


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--file", required=True, help="Input CSV (scenario1.csv / scenario2_*.csv)")
    p.add_argument("--bodies", type=int, default=-1, help="Limit number of bodies (like --bodies in simulate)")
    p.add_argument("--max-leaf", type=int, default=100, help="Max bodies per leaf (like --fmm-leaf)")
    p.add_argument("--depth", type=int, default=-1, help="Fixed leaf depth override (like --fmm-depth)")
    p.add_argument("--order", type=int, default=4, help="FMM order p (display only)")
    p.add_argument("--target-index", type=int, default=0, help="Target particle index (0-based within loaded subset)")
    p.add_argument("--out", default="fmm_structure.png", help="Output PNG")
    p.add_argument("--projection", choices=["xy", "xz", "yz"], default="xy", help="2D projection plane")
    p.add_argument("--show-grid", action="store_true", help="Draw all grid lines (can be heavy at depth>=9)")
    return p.parse_args()


def read_positions(csv_path: Path, limit: int) -> List[Vec3]:
    positions: List[Vec3] = []
    with csv_path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise SystemExit(f"CSV has no header: {csv_path}")

        fields = set(reader.fieldnames)
        if {"x", "y", "z"}.issubset(fields):
            xk, yk, zk = "x", "y", "z"
        elif {"pos_x", "pos_y", "pos_z"}.issubset(fields):
            xk, yk, zk = "pos_x", "pos_y", "pos_z"
        else:
            raise SystemExit(
                f"CSV missing position columns. Expected either x/y/z or pos_x/pos_y/pos_z. Got: {reader.fieldnames}\n"
                f"File: {csv_path}"
            )

        for row in reader:
            positions.append(Vec3(float(row[xk]), float(row[yk]), float(row[zk])))
            if limit > 0 and len(positions) >= limit:
                break

    if not positions:
        raise SystemExit(f"No positions read from {csv_path}")
    return positions


def compute_bounds(positions: Sequence[Vec3]) -> Tuple[Vec3, float]:
    x_min = min(p.x for p in positions)
    y_min = min(p.y for p in positions)
    z_min = min(p.z for p in positions)
    x_max = max(p.x for p in positions)
    y_max = max(p.y for p in positions)
    z_max = max(p.z for p in positions)

    size = max(x_max - x_min, y_max - y_min, z_max - z_min)
    if size <= 0.0:
        size = 1e-6
    size *= 1.0001

    center = Vec3((x_min + x_max) * 0.5, (y_min + y_max) * 0.5, (z_min + z_max) * 0.5)
    return center, size


def choose_leaf_level(n: int, max_leaf: int, depth_override: int) -> int:
    if depth_override >= 0:
        return depth_override
    max_leaf = max(1, max_leaf)
    if n <= max_leaf:
        return 0
    ratio = n / max_leaf
    # In a uniform 3D octree, each level refines by 8.
    return max(0, int(math.ceil(math.log(ratio, 8.0))))


def coord_to_index(coord: float, min_coord: float, root_size: float, dim: int) -> int:
    u = (coord - min_coord) / root_size
    if u < 0.0:
        u = 0.0
    if u >= 1.0:
        # mimic nextafter(1.0, 0.0)
        u = math.nextafter(1.0, 0.0)
    idx = int(u * dim)
    if idx < 0:
        return 0
    if idx >= dim:
        return dim - 1
    return idx


def leaf_cell(pos: Vec3, min_corner: Vec3, root_size: float, leaf_level: int) -> Tuple[int, int, int]:
    dim = 1 << leaf_level
    return (
        coord_to_index(pos.x, min_corner.x, root_size, dim),
        coord_to_index(pos.y, min_corner.y, root_size, dim),
        coord_to_index(pos.z, min_corner.z, root_size, dim),
    )


def neighbors_27(ix: int, iy: int, iz: int, dim: int) -> Set[Tuple[int, int, int]]:
    out: Set[Tuple[int, int, int]] = set()
    for dx in (-1, 0, 1):
        nx = ix + dx
        if nx < 0 or nx >= dim:
            continue
        for dy in (-1, 0, 1):
            ny = iy + dy
            if ny < 0 or ny >= dim:
                continue
            for dz in (-1, 0, 1):
                nz = iz + dz
                if nz < 0 or nz >= dim:
                    continue
                out.add((nx, ny, nz))
    return out


def interaction_list_offsets(radius: int = 3) -> List[Tuple[int, int, int]]:
    offsets: List[Tuple[int, int, int]] = []
    for dx in range(-radius, radius + 1):
        for dy in range(-radius, radius + 1):
            for dz in range(-radius, radius + 1):
                if abs(dx) <= 1 and abs(dy) <= 1 and abs(dz) <= 1:
                    continue
                offsets.append((dx, dy, dz))
    return offsets


def cell_center(ix: int, iy: int, iz: int, leaf_level: int, min_corner: Vec3, root_size: float) -> Vec3:
    dim = 1 << leaf_level
    cell_size = root_size / dim
    return Vec3(
        min_corner.x + (ix + 0.5) * cell_size,
        min_corner.y + (iy + 0.5) * cell_size,
        min_corner.z + (iz + 0.5) * cell_size,
    )


def main() -> None:
    args = parse_args()

    csv_path = Path(args.file)
    positions = read_positions(csv_path, args.bodies)

    root_center, root_size = compute_bounds(positions)
    min_corner = Vec3(root_center.x - root_size * 0.5, root_center.y - root_size * 0.5, root_center.z - root_size * 0.5)

    leaf_level = choose_leaf_level(len(positions), args.max_leaf, args.depth)
    dim = 1 << leaf_level
    cell_size = root_size / dim

    if not (0 <= args.target_index < len(positions)):
        raise SystemExit(f"--target-index must be in [0, {len(positions)-1}]")

    occupied: Dict[Tuple[int, int, int], int] = {}
    for pos in positions:
        cell = leaf_cell(pos, min_corner, root_size, leaf_level)
        occupied[cell] = occupied.get(cell, 0) + 1

    tgt_pos = positions[args.target_index]
    tgt_cell = leaf_cell(tgt_pos, min_corner, root_size, leaf_level)

    near_cells = neighbors_27(*tgt_cell, dim)

    m2l_cells: Set[Tuple[int, int, int]] = set()
    for dx, dy, dz in interaction_list_offsets(3):
        cx = tgt_cell[0] + dx
        cy = tgt_cell[1] + dy
        cz = tgt_cell[2] + dz
        if cx < 0 or cx >= dim or cy < 0 or cy >= dim or cz < 0 or cz >= dim:
            continue
        m2l_cells.add((cx, cy, cz))

    # Only keep boxes that actually exist in our sparse representation (occupied boxes)
    near_occ = [c for c in near_cells if c in occupied]
    m2l_occ = [c for c in m2l_cells if c in occupied]

    # Plot (2D projection)
    try:
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
    except Exception as e:
        raise SystemExit(
            "matplotlib is required for this visualization. "
            "Install with: python3 -m pip install matplotlib"
        ) from e

    fig, ax = plt.subplots(figsize=(10, 10), dpi=160)

    def proj(v: Vec3) -> Tuple[float, float]:
        if args.projection == "xy":
            return v.x, v.y
        if args.projection == "xz":
            return v.x, v.z
        return v.y, v.z

    # Optionally draw the full grid outline (can be heavy)
    if args.show_grid and dim <= 512:
        # draw bounding box
        min_x, min_y = proj(min_corner)
        max_corner = Vec3(min_corner.x + root_size, min_corner.y + root_size, min_corner.z + root_size)
        max_x, max_y = proj(max_corner)
        ax.add_patch(Rectangle((min_x, min_y), max_x - min_x, max_y - min_y, fill=False, linewidth=1.0, edgecolor="black", alpha=0.6))

        # draw grid lines in projection plane
        for i in range(dim + 1):
            # two projected axes depend on projection
            if args.projection == "xy":
                x0 = min_corner.x + i * cell_size
                y0 = min_corner.y
                y1 = min_corner.y + root_size
                ax.plot([x0, x0], [y0, y1], color="#dddddd", linewidth=0.5)

                y = min_corner.y + i * cell_size
                x0 = min_corner.x
                x1 = min_corner.x + root_size
                ax.plot([x0, x1], [y, y], color="#dddddd", linewidth=0.5)
            elif args.projection == "xz":
                x0 = min_corner.x + i * cell_size
                z0 = min_corner.z
                z1 = min_corner.z + root_size
                ax.plot([x0, x0], [z0, z1], color="#dddddd", linewidth=0.5)

                z = min_corner.z + i * cell_size
                x0 = min_corner.x
                x1 = min_corner.x + root_size
                ax.plot([x0, x1], [z, z], color="#dddddd", linewidth=0.5)
            else:  # yz
                y0 = min_corner.y + i * cell_size
                z0 = min_corner.z
                z1 = min_corner.z + root_size
                ax.plot([y0, y0], [z0, z1], color="#dddddd", linewidth=0.5)

                z = min_corner.z + i * cell_size
                y0 = min_corner.y
                y1 = min_corner.y + root_size
                ax.plot([y0, y1], [z, z], color="#dddddd", linewidth=0.5)

    # Draw occupied boxes (projection) with different colors
    def draw_cell(cell: Tuple[int, int, int], color: str, alpha: float, linewidth: float = 0.5) -> None:
        center = cell_center(cell[0], cell[1], cell[2], leaf_level, min_corner, root_size)
        # derive projected rectangle lower-left
        if args.projection == "xy":
            ll = (min_corner.x + cell[0] * cell_size, min_corner.y + cell[1] * cell_size)
        elif args.projection == "xz":
            ll = (min_corner.x + cell[0] * cell_size, min_corner.z + cell[2] * cell_size)
        else:  # yz
            ll = (min_corner.y + cell[1] * cell_size, min_corner.z + cell[2] * cell_size)

        ax.add_patch(Rectangle(ll, cell_size, cell_size, fill=True, facecolor=color, edgecolor="black", linewidth=linewidth, alpha=alpha))

    # base layer: all occupied
    for cell in occupied.keys():
        draw_cell(cell, color="#4c78a8", alpha=0.15, linewidth=0.25)

    # near-field occupied boxes
    for cell in near_occ:
        draw_cell(cell, color="#f58518", alpha=0.35, linewidth=0.6)

    # interaction list occupied boxes
    for cell in m2l_occ:
        draw_cell(cell, color="#54a24b", alpha=0.25, linewidth=0.6)

    # target box on top
    draw_cell(tgt_cell, color="#e45756", alpha=0.55, linewidth=1.2)

    # target particle marker
    tx, ty = proj(tgt_pos)
    ax.scatter([tx], [ty], s=40, color="black", marker="x", zorder=10)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(args.projection[0])
    ax.set_ylabel(args.projection[1])

    ax.set_title(
        "FMM box structure (GR interaction list)\n"
        f"file={csv_path.name}, N={len(positions)}, p={args.order}, leaf_level={leaf_level}, max_leaf={args.max_leaf}\n"
        f"target_index={args.target_index}, occupied_boxes={len(occupied)}, near_occ={len(near_occ)}, m2l_occ={len(m2l_occ)}"
    )

    out_path = Path(args.out)
    fig.tight_layout()
    fig.savefig(out_path)
    print(f"Wrote {out_path.resolve()}")


if __name__ == "__main__":
    main()
