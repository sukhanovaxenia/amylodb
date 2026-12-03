"""Deterministic component layout for the full, offline network atlas."""

from collections import deque
from math import ceil, cos, pi, sin, sqrt

import numpy as np


def arrange_group(members, adjacent, rng):
    n = len(members)
    # A breadth-first spiral gives the relaxation a topology-aware starting point.
    root = max(members, key=lambda node: len(adjacent[node]))
    levels = {root: 0}
    queue = deque([root])
    while queue:
        node = queue.popleft()
        for other in sorted(adjacent[node]):
            if other not in levels:
                levels[other] = levels[node] + 1
                queue.append(other)
    order = list(levels)
    index = {node: i for i, node in enumerate(order)}
    links = [
        (i, index[j])
        for i, node in enumerate(order)
        for j in adjacent[node]
        if i < index[j]
    ]
    a, b = np.asarray(sorted(links)).T
    phi = np.arange(n) * (pi * (3 - sqrt(5)))
    radius = np.sqrt(np.arange(n))
    pos = np.column_stack((radius * np.cos(phi), radius * np.sin(phi)))
    # Exact edge attraction and sampled repulsion. Small components use all pairs.
    rows = np.arange(n)
    degree = np.maximum(1, np.bincount(np.concatenate([a, b]), minlength=n))
    for step in range(160 if n > 20 else 55):
        peers = rng.integers(0, n, (n, 24)) if n > 24 else np.broadcast_to(rows, (n, n))
        delta = pos[:, None, :] - pos[peers]
        square = (delta * delta).sum(axis=2) + 0.06
        repel = (delta / square[:, :, None]).mean(axis=1) * n
        spring = pos[b] - pos[a]
        force = repel - 0.09 * pos
        for axis in (0, 1):
            force[:, axis] += (
                np.bincount(a, weights=spring[:, axis], minlength=n)
                - np.bincount(b, weights=spring[:, axis], minlength=n)
            ) * 3
        force /= np.sqrt(degree[:, None])
        mag = np.maximum(1, np.linalg.norm(force, axis=1))
        pos += (
            force / mag[:, None] * (1.3 * (1 - step / (160 if n > 20 else 55)) + 0.04)
        )
    pos -= (pos.min(axis=0) + pos.max(axis=0)) / 2
    pos /= max(1e-8, np.linalg.norm(pos, axis=1).max())
    r = 2.4 * sqrt(n)
    return r, dict(zip(order, (pos * r).tolist()))


def layout(nodes, edges):
    adjacent = {i: set() for i in nodes}
    for e in edges:
        a, b = e["source"], e["target"]
        if a != b:
            adjacent[a].add(b)
            adjacent[b].add(a)
    seen = set()
    groups = []
    singles = []
    for i, neighbors in adjacent.items():
        if not neighbors:
            singles.append(i)
        elif i not in seen:
            part = [i]
            seen.add(i)
            for node in part:
                for other in sorted(adjacent[node] - seen):
                    seen.add(other)
                    part.append(other)
            groups.append(part)
    groups.sort(key=lambda g: (-len(g), g[0]))
    rng = np.random.default_rng(39)
    coords = {}
    circles = []
    for group in groups:
        r, local = arrange_group(group, adjacent, rng)
        if not circles:
            x = y = 0
        else:
            # Select the closest non-overlapping placement around previous components.
            options = []
            for j, (cx, cy, cr) in enumerate(circles):
                for i in range(12):
                    t = (i + j * 0.381966) * pi / 6
                    x = cx + (cr + r + 2) * cos(t)
                    y = cy + (cr + r + 2) * sin(t)
                    metric = (x / 1.65) ** 2 + y * y
                    options.append((metric, x, y))
            for _, x, y in sorted(options):
                if all(
                    (x - cx) ** 2 + (y - cy) ** 2 >= (r + cr + 1.5) ** 2
                    for cx, cy, cr in circles
                ):
                    break
            else:
                x = max(cx + cr for cx, cy, cr in circles) + r + 2
                y = 0
        circles.append((x, y, r))
        coords.update({i: (x + p[0], y + p[1]) for i, p in local.items()})
    minx = min((x - r for x, y, r in circles), default=0)
    maxx = max((x + r for x, y, r in circles), default=80)
    miny = min((y - r for x, y, r in circles), default=0)
    maxy = max((y + r for x, y, r in circles), default=60)
    # Keep isolated records separately identifiable and individually selectable.
    band_x = maxx + 10
    height = max(70, maxy - miny)
    columns = max(1, ceil(sqrt(len(singles) * 0.32)))
    rows = max(1, ceil(len(singles) / columns))
    gap = min(3.2, height / max(1, rows - 1))
    singles.sort(key=lambda i: (nodes[i]["level"], i))
    for k, i in enumerate(singles):
        col, row = divmod(k, rows)
        coords[i] = (band_x + col * gap, miny + row * gap)
    return (
        {i: [round(x, 4), round(y, 4)] for i, (x, y) in coords.items()},
        dict(
            isolates=len(singles),
            components=len(groups),
            band_x=band_x,
            bounds=[minx, miny, band_x + columns * gap if singles else maxx, maxy],
        ),
    )
