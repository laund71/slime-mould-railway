"""Beat the slime mould: design a railway from population and peaks only.

Method
1. Backbone on the peaks: Euclidean MST, then a minimum-weight matching on the
   odd-degree vertices so the backbone is Eulerian and therefore 2-edge-connected.
2. Detour chords: add peak-to-peak edges, each time the one with the largest
   (current path length - straight distance) / sqrt(straight distance), until the
   mean peak-pair detour is at most 1.36.
3. Prune: drop the longest backbone edge whose removal keeps every peak connected,
   the mean peak-pair detour at most 1.40, and the all-peak cut-off share at most 0.02.
4. Coverage spurs: while less than 76.5% of people live within 1 km of track, attach
   the uncovered cell that covers the most uncovered population, joined by a short
   spur to the nearest point on the existing track.

Deterministic: no randomness, fixed step counts. Reads only the city file it is given.
"""
import json
import math
import sys

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import minimum_spanning_tree

CHORD_TARGET = 1.36
PRUNE_DET = 1.40
PRUNE_CUT = 0.02
COVER_TARGET = 0.765


def mst_edges(nodes):
    nodes = np.asarray(nodes, float)
    tree = minimum_spanning_tree(cdist(nodes, nodes)).tocoo()
    return [tuple(sorted((int(a), int(b)))) for a, b in zip(tree.row, tree.col)]


def matching_augment(nodes, edges):
    graph = nx.Graph()
    graph.add_nodes_from(range(len(nodes)))
    for a, b in edges:
        graph.add_edge(int(a), int(b))
    odd = [u for u in graph if graph.degree(u) % 2 == 1]
    if len(odd) < 2:
        return []
    match_graph = nx.Graph()
    match_graph.add_nodes_from(odd)
    for i, u in enumerate(odd):
        for v in odd[i + 1:]:
            match_graph.add_edge(u, v, weight=math.dist(nodes[u], nodes[v]))
    return [tuple(sorted((int(a), int(b)))) for a, b in nx.min_weight_matching(match_graph)]


def peak_paths(nodes, links, npeaks):
    graph = nx.Graph()
    graph.add_nodes_from(range(len(nodes)))
    for a, b in links:
        a, b = int(a), int(b)
        if a == b:
            continue
        dist = math.dist(nodes[a], nodes[b])
        if graph.has_edge(a, b):
            graph[a][b]["w"] = min(graph[a][b]["w"], dist)
        else:
            graph.add_edge(a, b, w=dist)
    peaks = list(range(npeaks))
    dist = {p: nx.single_source_dijkstra_path_length(graph, p, weight="w") for p in peaks}
    ratios = []
    for i, a in enumerate(peaks):
        for b in peaks[i + 1:]:
            straight = math.dist(nodes[a], nodes[b])
            if straight < 1e-9:
                continue
            ratios.append(dist[a].get(b, 1e9) / straight)
    return float(np.mean(ratios)), dist


def add_chords(nodes, links, npeaks, target=CHORD_TARGET):
    links = list(links)
    for _ in range(40):
        mean, dist = peak_paths(nodes, links, npeaks)
        if mean <= target:
            break
        have = {tuple(sorted((int(a), int(b)))) for a, b in links}
        best, best_value = None, 0.0
        for i in range(npeaks):
            for j in range(i + 1, npeaks):
                if (i, j) in have:
                    continue
                straight = math.dist(nodes[i], nodes[j])
                if straight < 0.2 or straight > 20:
                    continue
                excess = dist[i].get(j, 1e9) - straight
                value = excess / (straight ** 0.5)
                if value > best_value:
                    best_value, best = value, (i, j)
        if best is None:
            break
        links.append(best)
    return links


def all_peak_cut_share(nodes, links, npeaks):
    graph = nx.Graph()
    graph.add_nodes_from(range(len(nodes)))
    for a, b in links:
        a, b = int(a), int(b)
        if a == b:
            continue
        graph.add_edge(a, b, km=math.dist(nodes[a], nodes[b]))
    if 0 not in graph:
        return 1.0
    component = nx.node_connected_component(graph, 0)
    if any(p not in component for p in range(npeaks)):
        return 1.0
    graph = graph.subgraph(component).copy()
    length = sum(data["km"] for _, _, data in graph.edges(data=True))
    if length <= 0:
        return 1.0
    bridges = list(nx.bridges(graph))
    work = graph.copy()
    work.remove_edges_from(bridges)
    part = {u: i for i, comp in enumerate(nx.connected_components(work)) for u in comp}
    tree = nx.Graph()
    tree.add_nodes_from(set(part.values()))
    held = {i: 0 for i in tree}
    for p in range(npeaks):
        held[part[p]] += 1
    for a, b in bridges:
        tree.add_edge(part[a], part[b], km=graph[a][b]["km"])
    stranded = 0.0
    for comp in nx.connected_components(tree):
        root = next(iter(comp))
        below = {}
        total = sum(held[i] for i in comp)
        order = list(nx.dfs_postorder_nodes(tree, root))
        parent = {child: par for par, child in nx.dfs_edges(tree, root)}
        for u in order:
            below[u] = below.get(u, 0) + held[u]
            if u in parent:
                below[parent[u]] = below.get(parent[u], 0) + below[u]
                if 0 < below[u] < total:
                    stranded += tree[u][parent[u]]["km"]
    return stranded / length


def prune(nodes, links, npeaks, det_lim=PRUNE_DET, cut_lim=PRUNE_CUT):
    links = [tuple(sorted((int(a), int(b)))) for a, b in links]
    changed = True
    while changed:
        changed = False
        order = sorted(range(len(links)), key=lambda i: -math.dist(nodes[links[i][0]], nodes[links[i][1]]))
        for i in order:
            trial = links[:i] + links[i + 1:]
            mean, _ = peak_paths(nodes, trial, npeaks)
            if mean > det_lim:
                continue
            if all_peak_cut_share(nodes, trial, npeaks) > cut_lim:
                continue
            links = trial
            changed = True
            break
    return links


def track_samples(nodes, links, step=0.05):
    pts = []
    for a, b in links:
        p = np.asarray(nodes[a], float)
        q = np.asarray(nodes[b], float)
        count = max(2, int(math.dist(p, q) / step) + 1)
        pts.append(p + (q - p) * np.linspace(0, 1, count)[:, None])
    return np.vstack(pts)


def coverage(nodes, links, people):
    dist = cKDTree(track_samples(nodes, links)).query(people[:, :2])[0]
    return dist, float(people[dist <= 1.0, 2].sum() / people[:, 2].sum())


def add_spurs(nodes, links, people, target=COVER_TARGET):
    nodes = [list(map(float, p)) for p in nodes]
    links = [tuple(sorted((int(a), int(b)))) for a, b in links]
    pts = people[:, :2]
    weight = people[:, 2]
    tree = cKDTree(pts)
    neigh = tree.query_ball_point(pts, 1.0)
    for _ in range(180):
        dist, near = coverage(nodes, links, people)
        if near >= target:
            break
        uncovered = dist > 1.0
        best, best_gain = None, 0.0
        for i in np.where(uncovered)[0]:
            nb = neigh[i]
            gain = float(weight[nb][uncovered[nb]].sum())
            if gain > best_gain:
                best_gain, best = gain, int(i)
        if best is None or best_gain <= 0:
            break
        q = pts[best]
        best_proj, best_dist, best_seg = None, 1e9, None
        for a, b in links:
            p1 = np.asarray(nodes[a], float)
            p2 = np.asarray(nodes[b], float)
            vec = p2 - p1
            length2 = float(vec @ vec)
            t = 0.0 if length2 == 0 else float(np.clip((q - p1) @ vec / length2, 0.0, 1.0))
            proj = p1 + t * vec
            dd = float(np.hypot(*(q - proj)))
            if dd < best_dist:
                best_dist, best_proj, best_seg = dd, proj, (a, b, t)
        nid = len(nodes)
        nodes.append([float(q[0]), float(q[1])])
        a, b, t = best_seg
        if t <= 0.02:
            links.append(tuple(sorted((nid, a))))
        elif t >= 0.98:
            links.append(tuple(sorted((nid, b))))
        else:
            pid = len(nodes)
            nodes.append([float(best_proj[0]), float(best_proj[1])])
            links = [edge for edge in links if edge != tuple(sorted((a, b)))]
            links.append(tuple(sorted((a, pid))))
            links.append(tuple(sorted((pid, b))))
            links.append(tuple(sorted((nid, pid))))
    return np.asarray(nodes, float), links


def design(people, peaks):
    peak_xy = np.asarray(peaks, float)
    people = np.asarray(people, float)
    links = mst_edges(peak_xy)
    links = links + matching_augment(peak_xy, links)
    links = add_chords(peak_xy, links, len(peak_xy))
    links = prune(peak_xy, links, len(peak_xy))
    nodes, links = add_spurs(peak_xy, links, people)
    return nodes, links


def main():
    city = json.load(open(sys.argv[1]))
    nodes, links = design(city["people"], city["peaks"])
    out = {
        "nodes": [[float(x), float(y)] for x, y in nodes],
        "links": [[int(a), int(b)] for a, b in links],
        "peaks": list(range(len(city["peaks"]))),
    }
    json.dump(out, open(sys.argv[2], "w"))


if __name__ == "__main__":
    main()
