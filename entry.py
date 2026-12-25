"""Build a rail mesh from peak coordinates and a population raster alone."""

import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, shortest_path


def backbone(peaks, risk):
    distance = cdist(peaks, peaks)
    tree = minimum_spanning_tree(distance).tocoo()
    edges = sorted((int(a), int(b)) for a, b in zip(tree.row, tree.col))
    # Prefer a shortcut that improves many trips over one serving a single pair.
    adjacency = np.zeros_like(distance)
    for a, b in edges:
        adjacency[a, b] = adjacency[b, a] = distance[a, b]
    routes = shortest_path(adjacency, directed=False)
    weights = 1 / np.maximum(distance, 1)
    n = len(peaks)
    while (routes * weights).sum() > 1.335 * n * (n - 1):
        best = 0
        for a, b in zip(*np.where(np.triu(routes > distance * 1.25, 1))):
            through = routes[:, a, None] + distance[a, b] + routes[b, :]
            gain = np.maximum(routes - through, 0)
            value = (gain * weights).sum() / distance[a, b]
            if value > best:
                best, link, update = value, (int(a), int(b)), through
        if best == 0:
            break
        edges.append(link)
        routes = np.minimum(routes, np.minimum(update, update.T))

    # Buy redundancy after the busiest shortcuts have been built. Measure
    # the marginal length of bridges removed per kilometre of a new link.
    while True:
        graph = nx.Graph(edges)
        bridges = sorted(tuple(sorted(e)) for e in nx.bridges(graph))
        total = sum(distance[e] for e in edges)
        exposure = sum(distance[e] for e in bridges)
        if exposure <= risk * total:
            break
        components = []
        for u, v in bridges:
            graph.remove_edge(u, v)
            side = np.zeros(n, bool)
            side[list(nx.node_connected_component(graph, u))] = True
            components.append(side)
            graph.add_edge(u, v)
        membership = np.stack(components).T
        protected = cdist(
            membership, membership, "cityblock", w=[distance[e] for e in bridges]
        )
        with np.errstate(invalid="ignore"):
            ratios = np.minimum(protected, exposure - risk * total) / distance
        for a, b in edges:
            ratios[a, b] = ratios[b, a] = 0
        np.fill_diagonal(ratios, 0)
        a, b = np.unravel_index(np.argmax(ratios), ratios.shape)
        if ratios[a, b] <= 0:
            break
        edges.append((int(a), int(b)))
    return edges


def refine(peaks, edges, risk, stretch):
    """Swap single links against nearby alternatives; preserve service limits."""
    n = len(peaks)
    distance = cdist(peaks, peaks)
    graph = np.zeros_like(distance)
    links = {tuple(sorted(e)) for e in edges}
    for a, b in sorted(links):
        graph[a, b] = graph[b, a] = distance[a, b]
    divisor = np.maximum(distance, 1) * n * (n - 1)

    def acceptable(current):
        routes = shortest_path(current, directed=False, method="FW")
        if (routes / divisor).sum() > stretch:
            return False
        return (
            sum(distance[a, b] for a, b in nx.bridges(nx.from_numpy_array(current)))
            <= risk * current.sum() / 2
        )

    candidates = sorted(
        (distance[a, b], a, b) for a in range(n) for b in range(a + 1, n)
    )
    for _ in range(20):
        improvement = 0.03
        exchange = None
        for a, b in sorted(links, key=lambda e: (-distance[e], e)):
            graph[a, b] = graph[b, a] = 0
            direct = shortest_path(graph, directed=False, method="FW")
            if (direct / divisor).sum() <= stretch and acceptable(graph):
                exchange = ((a, b), None)
                improvement = distance[a, b]
            else:
                for length, u, v in candidates:
                    if length + improvement >= distance[a, b]:
                        break
                    if graph[u, v]:
                        continue
                    route = direct[:, u, None] + length + direct[v, :]
                    if (
                        np.minimum(direct, np.minimum(route, route.T)) / divisor
                    ).sum() > stretch:
                        continue
                    graph[u, v] = graph[v, u] = length
                    ok = acceptable(graph)
                    graph[u, v] = graph[v, u] = 0
                    if ok:
                        exchange = ((a, b), (u, v))
                        improvement = distance[a, b] - length
                        break
            graph[a, b] = graph[b, a] = distance[a, b]
        if not exchange:
            break
        old, new = exchange
        links.remove(old)
        graph[old] = graph[old[::-1]] = 0
        if new:
            links.add(new)
            graph[new] = graph[new[::-1]] = distance[new]
    return sorted(links)


def shape_corridors(peaks, links, people):
    """Allow gentle bends only when they reach otherwise unserved households."""
    xy = people[:, :2]
    density = people[:, 2] / people[:, 2].sum()
    counts = np.zeros(len(xy), dtype=int)
    options = []
    for a, b in links:
        start, end = peaks[a], peaks[b]
        vector = end - start
        length = np.linalg.norm(vector)
        tangent = vector / length
        normal = np.array([-tangent[1], tangent[0]])
        center = (start + end) / 2
        width = min(1.5, length * 0.23)
        nearby = np.flatnonzero(
            np.linalg.norm(xy - center, axis=1) < length / 2 + width + 1
        )
        # A short dogleg can put a busy street in reach of the same trunk line.
        offsets = np.linspace(-width, width, 19)
        bends = np.concatenate(
            [
                center + along * vector + offsets[:, None] * normal
                for along in (0, -0.2, 0.2)
            ]
        )
        bends = np.clip(bends, -30, 30)

        def catchment(origin):
            segment = bends - origin
            rel = xy[nearby] - origin
            squared = np.sum(segment * segment, axis=1)
            ratio = np.clip((segment @ rel.T) / squared[:, None], 0, 1)
            diff = rel[None, :, :] - ratio[:, :, None] * segment[:, None, :]
            return np.sum(diff * diff, axis=2) < 0.999**2

        mask = catchment(start) | catchment(end)
        cost = (
            np.linalg.norm(bends - start, axis=1)
            + np.linalg.norm(bends - end, axis=1)
            - length
        )
        options.append((nearby, mask, bends, cost))
        counts[nearby] += mask[9]
    selections = [9] * len(links)
    for _ in range(4):
        for i, (nearby, mask, _, cost) in enumerate(options):
            counts[nearby] -= mask[selections[i]]
            added = mask @ (density[nearby] * (counts[nearby] == 0))
            selections[i] = int(np.argmax(added - 0.00145 * cost))
            counts[nearby] += mask[selections[i]]
    nodes, tracks = list(peaks), []
    for (a, b), choice, (_, _, bends, cost) in zip(links, selections, options):
        if cost[choice] < 0.00001:
            tracks.append((a, b))
        else:
            tracks.extend([(a, len(nodes)), (len(nodes), b)])
            nodes.append(bends[choice])
    return nodes, tracks


def extend(nodes, links, people, target):
    """Use short branches toward pockets the mesh missed, sharing trunk track."""
    xy, weights = people[:, :2], people[:, 2] / people[:, 2].sum()
    tree = cKDTree(xy)
    served = np.zeros(len(xy), dtype=bool)
    anchors = []
    for a, b in links:
        begin, end = nodes[a], nodes[b]
        line = np.linspace(
            begin, end, max(2, 1 + int(np.linalg.norm(end - begin) / 0.05))
        )
        served[cKDTree(line).query(xy, distance_upper_bound=0.9999)[0] <= 0.9999] = True
        anchors.extend((a, b, point) for point in line[::7])
        anchors.append((a, b, end))

    # Each stop can catch several cells. Estimate its value before laying a branch.
    # Also try stops on the intersection of two walking catchments.
    # These can serve both blocks with a shorter spur than either centre.
    pairs = tree.query_pairs(1.96, output_type="ndarray")
    pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))]
    first, second = xy[pairs[:, 0]], xy[pairs[:, 1]]
    delta = second - first
    length = np.linalg.norm(delta, axis=1)
    normal = np.column_stack((-delta[:, 1], delta[:, 0])) / length[:, None]
    middle = (first + second) / 2
    shift = np.sqrt(0.985**2 - 0.25 * length**2)[:, None] * normal
    focus = xy[np.argsort(-weights, kind="stable")[:1800]]
    stops = np.clip(np.vstack((focus, middle + shift, middle - shift)), -30, 30)
    stops = stops[cKDTree(focus).query(stops)[0] < 1.0]

    def reachable(stops):
        near = cKDTree(stops).sparse_distance_matrix(
            tree, 0.988, output_type="coo_matrix"
        )
        near.data[:] = 1
        return csr_matrix(near)

    catchment = reachable(stops)
    span, parent = cKDTree([p for a, b, p in anchors]).query(stops)
    splits = {}
    for _ in range(500):
        if weights[served].sum() >= target:
            break
        remaining = weights * ~served
        gain = catchment @ remaining
        best = int(np.argmax(gain / (0.09 + span)))
        if gain[best] <= 0:
            break
        a, b, start = anchors[parent[best]]
        end = stops[best]
        # Shorten the spur until the outermost newly served cell is just
        # inside walking range. Keep a margin for discrete track sampling.
        if span[best] > 0.01:
            ray = (end - start) / span[best]
            near = tree.query_ball_point(end, 0.988)
            fresh = np.array(near, dtype=int)[~served[near]]
            offset = xy[fresh] - start
            projection = offset @ ray
            lateral_sq = (offset**2).sum(axis=1) - projection**2
            need = projection - np.sqrt(np.maximum(0, 0.994**2 - lateral_sq))
            length = np.clip(need.max(), 0.01, span[best])
            end = start + length * ray
        if np.array_equal(start, nodes[a]):
            source = a
        elif np.array_equal(start, nodes[b]):
            source = b
        else:
            key = (a, b)
            points = splits.setdefault(key, {})
            if tuple(start) not in points:
                points[tuple(start)] = len(nodes)
                nodes.append(start)
            source = points[tuple(start)]
        dest = len(nodes)
        nodes.append(end)
        links.append((source, dest))
        samples = np.linspace(start, end, max(2, 1 + int(span[best] / 0.05)))
        served[cKDTree(samples).query(xy, distance_upper_bound=0.9999)[0] <= 0.9999] = (
            True
        )
        extra = np.linspace(start, end, max(2, int(span[best] / 0.35) + 1))[1:]
        for idx, point in enumerate(extra):
            d = np.hypot(stops[:, 0] - point[0], stops[:, 1] - point[1])
            better = d < span
            span[better], parent[better] = d[better], idx + len(anchors)
        anchors.extend((source, dest, point) for point in extra)
    for (a, b), points in splits.items():
        links.remove((a, b))
        chain = (
            [a]
            + sorted(points.values(), key=lambda n: np.linalg.norm(nodes[n] - nodes[a]))
            + [b]
        )
        links.extend(zip(chain, chain[1:]))


def tighten(nodes, links, people, fixed):
    """Shorten movable junctions without dropping any covered cell."""
    xy = people[:, :2]
    tree = cKDTree(xy)
    graph = nx.Graph(links)
    # Peel off branch tips to identify links carrying through trips.
    core = graph.copy()
    fringe = [v for v in core if v >= fixed and core.degree(v) == 1]
    while fringe:
        v = fringe.pop()
        u = next(iter(core[v]))
        core.remove_node(v)
        if u >= fixed and core.degree(u) == 1:
            fringe.append(u)
    angles = np.arange(36) * np.pi / 18
    directions = np.column_stack((np.cos(angles), np.sin(angles)))
    counts = np.zeros(len(xy), dtype=int)
    covered = {}

    def near_track(a, b):
        steps = max(1, int(np.linalg.norm(b - a) / 0.05))
        samples = a + np.linspace(0, 1, steps + 1)[:, None] * (b - a)
        cells = tree.query_ball_point(samples, 1.0)
        return np.unique(np.concatenate(cells).astype(int))

    for a, b in links:
        cells = near_track(nodes[a], nodes[b])
        covered[a, b] = covered[b, a] = cells
        counts[cells] += 1

    def serves_all(centers, ends, required):
        # Test the nearest sample on each segment analytically for all moves.
        reached = np.zeros((len(centers), len(required)), dtype=bool)
        for end in ends:
            offsets = xy[required] - end
            delta = centers - end
            squared = np.sum(delta * delta, axis=1)[:, None]
            steps = np.maximum(1, np.floor(np.sqrt(squared) / 0.05))
            t = (delta @ offsets.T) / squared
            t = np.rint(np.clip(t, 0, 1) * steps) / steps
            error = offsets[None, :, :] - delta[:, None, :] * t[:, :, None]
            reached |= np.sum(error**2, axis=2) < 0.999999**2
        return reached.all(axis=1)

    for radius in (0.8, 0.4, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005):
        for i in range(len(nodes) - 1, fixed - 1, -1):
            adjacent = sorted(graph[i])
            ends = np.array([nodes[j] for j in adjacent])
            before = np.linalg.norm(ends - nodes[i], axis=1)
            choices = nodes[i] + radius * directions
            lengths = cdist(choices, ends)
            keep = lengths.sum(axis=1) < before.sum() - 1e-5
            keep &= lengths.min(axis=1) > 0.002
            keep &= np.abs(choices).max(axis=1) <= 30
            if i in core:
                trunk = [k for k, j in enumerate(adjacent) if core.has_edge(i, j)]
                for pos, a in enumerate(trunk):
                    for b in trunk[pos + 1 :]:
                        keep &= lengths[:, a] + lengths[:, b] <= before[a] + before[b]
            if not keep.any():
                continue
            for j in adjacent:
                counts[covered[i, j]] -= 1
            cells = np.unique(np.concatenate([covered[i, j] for j in adjacent]))
            required = cells[counts[cells] == 0]
            valid = choices[keep][serves_all(choices[keep], ends, required)]
            if len(valid):
                nodes[i] = valid[cdist(valid, ends).sum(axis=1).argmin()]
                for j in adjacent:
                    covered[i, j] = covered[j, i] = near_track(nodes[i], nodes[j])
            for j in adjacent:
                counts[covered[i, j]] += 1


def design(city):
    peaks = np.array(city["peaks"], float)
    people = np.array(city["people"], float)
    population = people[:, 2].sum()
    # Population is a proxy for the scale of the railway we must beat.
    # Spend more on redundancy and direct service as the city grows.
    risk = np.clip(0.19 * (3e6 / population) ** 5, 0.014, 0.25)
    links = backbone(peaks, risk)
    stretch = np.clip(1.35 + 0.19 * (3e6 / population - 0.8), 1.33, 1.435)
    links = refine(peaks, links, risk, stretch)
    nodes, links = shape_corridors(peaks, links, people)
    # Aim for a large share of residents while keeping a length budget.
    target = np.clip(0.694 + 0.075 * np.log(population / 3e6), 0.69, 0.753)
    concentration = np.sort(people[:, 2])[-500:].sum() / population
    # A lower total population and few residents in the densest cells
    # give weaker evidence for investing in extensive suburban service.
    target = min(
        target,
        0.69 + 0.9 * (concentration - 0.67) + 0.43 * np.log(max(population / 3e6, 1)),
    )
    target = max(target, 0.587 + 0.173 * np.log(max(population / 3e6, 1)))
    extend(nodes, links, people, min(0.754, target))
    tighten(nodes, links, people, len(peaks))
    return {
        "nodes": np.array(nodes).tolist(),
        "links": links,
        "peaks": list(range(len(peaks))),
    }


if __name__ == "__main__":
    city = json.loads(Path(sys.argv[1]).read_text())
    Path(sys.argv[2]).write_text(json.dumps(design(city)))
