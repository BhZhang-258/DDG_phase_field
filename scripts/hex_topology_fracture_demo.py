#!/usr/bin/env python3
import argparse
import math
import os
from collections import defaultdict, deque

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")

import matplotlib.pyplot as plt


def edge_key(a, b):
    return tuple(sorted((a, b)))


def build_hex_center_mesh():
    vertices = [(0.0, 0.0)]
    for i in range(6):
        theta = math.pi / 3.0 * i
        vertices.append((math.cos(theta), math.sin(theta)))

    faces = []
    for i in range(6):
        v1 = i + 1
        v2 = (i + 1) % 6 + 1
        faces.append((0, v1, v2))

    return vertices, faces


def build_halfedge_mesh(vertices, faces, cracked_parent_edges=None, vertex_parent=None):
    cracked_parent_edges = cracked_parent_edges or set()
    vertex_parent = vertex_parent or list(range(len(vertices)))

    he_from = []
    he_to = []
    he_face = []
    he_next = []
    he_prev = []
    he_twin = []
    he_edge = []
    is_boundary_he = []

    face_he = [-1] * len(faces)
    vert_he = [-1] * len(vertices)
    edge_index = {}
    edge_vertices = []
    edge_halfedges = []
    directed_he = {}

    def add_halfedge(frm, to, face):
        he = len(he_from)
        he_from.append(frm)
        he_to.append(to)
        he_face.append(face)
        he_next.append(-1)
        he_prev.append(-1)
        he_twin.append(-1)
        he_edge.append(-1)
        is_boundary_he.append(face < 0)
        if vert_he[frm] < 0:
            vert_he[frm] = he
        return he

    for f, tri in enumerate(faces):
        local = []
        for j in range(3):
            frm = tri[j]
            to = tri[(j + 1) % 3]
            if (frm, to) in directed_he:
                raise ValueError(f"duplicate oriented halfedge ({frm}, {to})")

            he = add_halfedge(frm, to, f)
            directed_he[(frm, to)] = he
            local.append(he)

            key = edge_key(frm, to)
            if key not in edge_index:
                edge_index[key] = len(edge_vertices)
                edge_vertices.append(key)
                edge_halfedges.append([-1, -1])

            edge = edge_index[key]
            he_edge[he] = edge
            if edge_halfedges[edge][0] < 0:
                edge_halfedges[edge][0] = he
            elif edge_halfedges[edge][1] < 0:
                edge_halfedges[edge][1] = he
            else:
                raise ValueError(f"non-manifold edge {key}")

        for j, he in enumerate(local):
            he_next[he] = local[(j + 1) % 3]
            he_prev[he] = local[(j - 1) % 3]
        face_he[f] = local[0]

    for he, (frm, to) in enumerate(zip(he_from, he_to)):
        twin = directed_he.get((to, frm))
        if twin is not None:
            he_twin[he] = twin

    for edge, pair in enumerate(edge_halfedges):
        he0, he1 = pair
        if he0 >= 0 and he1 >= 0:
            he_twin[he0] = he1
            he_twin[he1] = he0
            continue

        interior = he0 if he0 >= 0 else he1
        boundary = add_halfedge(he_to[interior], he_from[interior], -1)
        he_edge[boundary] = edge
        he_twin[interior] = boundary
        he_twin[boundary] = interior
        if he0 < 0:
            edge_halfedges[edge][0] = boundary
        else:
            edge_halfedges[edge][1] = boundary

    boundary_outgoing = {}
    for he, is_boundary in enumerate(is_boundary_he):
        if is_boundary:
            boundary_outgoing[he_from[he]] = he
            vert_he[he_from[he]] = he

    for he, is_boundary in enumerate(is_boundary_he):
        if not is_boundary:
            continue
        next_he = boundary_outgoing.get(he_to[he])
        if next_he is not None:
            he_next[he] = next_he
            he_prev[next_he] = he

    edge_faces = []
    is_cracked_edge = []
    for edge, (he0, he1) in enumerate(edge_halfedges):
        edge_faces.append((he_face[he0], he_face[he1]))
        a, b = edge_vertices[edge]
        parent_key = edge_key(vertex_parent[a], vertex_parent[b])
        boundary = is_boundary_he[he0] or is_boundary_he[he1]
        is_cracked_edge.append(boundary and parent_key in cracked_parent_edges)

    return {
        "F": faces,
        "heFrom": he_from,
        "heTo": he_to,
        "heFace": he_face,
        "heNext": he_next,
        "hePrev": he_prev,
        "heTwin": he_twin,
        "heEdge": he_edge,
        "faceHe": face_he,
        "vertHe": vert_he,
        "edgeHe": edge_halfedges,
        "EV": edge_vertices,
        "EF": edge_faces,
        "isBoundaryHe": is_boundary_he,
        "isCrackedEdge": is_cracked_edge,
    }


def cracked_edges_from_phi(edges, phi, threshold):
    cracked = set()
    for a, b in edges:
        phi_edge = 0.5 * (phi[a] + phi[b])
        if phi_edge >= threshold:
            cracked.add(edge_key(a, b))
    return cracked


def split_topology(vertices, faces, phi, cracked_edges):
    incident_corners = defaultdict(list)
    face_local_vertex = {}
    face_edges = defaultdict(list)

    for f, tri in enumerate(faces):
        for local, v in enumerate(tri):
            incident_corners[v].append((f, local))
            face_local_vertex[(f, local)] = v
        for local, v in enumerate(tri):
            a = tri[(local + 1) % 3]
            b = tri[(local + 2) % 3]
            face_edges[f].append(edge_key(a, b))

    corner_to_new_vertex = {}
    new_vertices = []
    new_phi = []
    vertex_parent = []
    split_groups = defaultdict(list)

    for old_v in range(len(vertices)):
        corners = incident_corners[old_v]
        if not corners:
            continue

        corner_set = set(corners)
        adjacency = {corner: [] for corner in corners}

        for i, c0 in enumerate(corners):
            f0, _ = c0
            tri0 = faces[f0]
            for c1 in corners[i + 1 :]:
                f1, _ = c1
                tri1 = faces[f1]
                shared = set(tri0).intersection(tri1)
                if len(shared) != 2 or old_v not in shared:
                    continue
                other = next(v for v in shared if v != old_v)
                if edge_key(old_v, other) in cracked_edges:
                    continue
                adjacency[c0].append(c1)
                adjacency[c1].append(c0)

        visited = set()
        for start in corners:
            if start in visited:
                continue
            queue = deque([start])
            component = []
            visited.add(start)
            while queue:
                cur = queue.popleft()
                component.append(cur)
                for nxt in adjacency[cur]:
                    if nxt not in visited:
                        visited.add(nxt)
                        queue.append(nxt)

            new_id = len(new_vertices)
            new_vertices.append(vertices[old_v])
            new_phi.append(phi[old_v])
            vertex_parent.append(old_v)
            split_groups[old_v].append((new_id, component))
            for corner in component:
                corner_to_new_vertex[corner] = new_id

    new_faces = []
    for f, tri in enumerate(faces):
        new_faces.append(tuple(corner_to_new_vertex[(f, local)] for local in range(3)))

    return new_vertices, new_faces, new_phi, vertex_parent, split_groups


def prompt_phi(nverts):
    print("输入每个节点的 phi，直接回车使用 0。示例：中心点 V0 可输入 1。")
    phi = []
    for v in range(nverts):
        raw = input(f"phi[V{v}] = ").strip()
        phi.append(float(raw) if raw else 0.0)
    raw_threshold = input("裂纹边阈值 phiCritical [default 0.8] = ").strip()
    threshold = float(raw_threshold) if raw_threshold else 0.8
    return phi, threshold


def plot_mesh(vertices, faces, halfedge, phi, out_path, title):
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.set_aspect("equal", adjustable="box")

    for e, (a, b) in enumerate(halfedge["EV"]):
        xa, ya = vertices[a]
        xb, yb = vertices[b]
        color = "tab:red" if halfedge["isCrackedEdge"][e] else "black"
        width = 2.5 if halfedge["isCrackedEdge"][e] else 1.0
        ax.plot([xa, xb], [ya, yb], color=color, linewidth=width)
        mx = 0.5 * (xa + xb)
        my = 0.5 * (ya + yb)
        ax.text(mx * 1.04, my * 1.04, f"E{e}", color="tab:green", fontsize=8)

    for f, tri in enumerate(faces):
        cx = sum(vertices[i][0] for i in tri) / 3.0
        cy = sum(vertices[i][1] for i in tri) / 3.0
        ax.text(cx, cy, f"F{f}", color="tab:blue", ha="center", va="center")

    for i, (x, y) in enumerate(vertices):
        ax.scatter([x], [y], c=[phi[i]], cmap="magma", vmin=0.0, vmax=1.0, zorder=3)
        ax.text(x * 1.15, y * 1.15, f"V{i}\nphi={phi[i]:.2f}", color="tab:red", ha="center", va="center", fontsize=8)

    ax.set_title(title)
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def print_halfedge_table(name, vertices, faces, halfedge, phi, vertex_parent=None):
    vertex_parent = vertex_parent or list(range(len(vertices)))
    print(f"\n========== {name} ==========")
    print("Vertices:")
    for i, p in enumerate(vertices):
        print(f"  V{i}: parent=V{vertex_parent[i]}, phi={phi[i]:.3f}, pos=({p[0]: .6f}, {p[1]: .6f})")

    print("\nFaces:")
    for i, tri in enumerate(faces):
        print(f"  F{i}: {tri}, faceHe={halfedge['faceHe'][i]}")

    print("\nEdges:")
    for i, (ev, eh, ef, cracked) in enumerate(
        zip(halfedge["EV"], halfedge["edgeHe"], halfedge["EF"], halfedge["isCrackedEdge"])
    ):
        parent_edge = edge_key(vertex_parent[ev[0]], vertex_parent[ev[1]])
        print(f"  E{i}: EV={ev}, parentEV={parent_edge}, edgeHe={tuple(eh)}, EF={ef}, cracked={cracked}")

    print("\nHalfedges:")
    print("  he | from to | face next prev twin edge | boundary")
    print("  --------------------------------------------------")
    for he in range(len(halfedge["heFrom"])):
        print(
            f"  {he:2d} |"
            f" {halfedge['heFrom'][he]:4d} {halfedge['heTo'][he]:2d} |"
            f" {halfedge['heFace'][he]:4d}"
            f" {halfedge['heNext'][he]:4d}"
            f" {halfedge['hePrev'][he]:4d}"
            f" {halfedge['heTwin'][he]:4d}"
            f" {halfedge['heEdge'][he]:4d} |"
            f" {halfedge['isBoundaryHe'][he]}"
        )

    print("\nvertHe:")
    for v, he in enumerate(halfedge["vertHe"]):
        print(f"  V{v}: he {he}")


def print_split_groups(split_groups):
    print("\nVertex split groups:")
    for old_v, groups in split_groups.items():
        if len(groups) == 1:
            continue
        print(f"  original V{old_v} split into {[g[0] for g in groups]}")
        for new_id, component in groups:
            faces = sorted(f for f, _ in component)
            print(f"    new V{new_id}: incident faces {faces}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--phi", nargs=7, type=float, help="phi values for V0..V6")
    parser.add_argument("--threshold", type=float, default=0.8)
    parser.add_argument("--interactive", action="store_true", help="prompt for phi values")
    args = parser.parse_args()

    vertices, faces = build_hex_center_mesh()
    original_halfedge = build_halfedge_mesh(vertices, faces)

    if args.interactive or args.phi is None:
        phi, threshold = prompt_phi(len(vertices))
    else:
        phi = args.phi
        threshold = args.threshold

    cracked = cracked_edges_from_phi(original_halfedge["EV"], phi, threshold)
    new_vertices, new_faces, new_phi, vertex_parent, split_groups = split_topology(vertices, faces, phi, cracked)
    new_halfedge = build_halfedge_mesh(new_vertices, new_faces, cracked, vertex_parent)

    print(f"\nphiCritical = {threshold}")
    print(f"cracked material edges = {sorted(cracked)}")
    print_halfedge_table("before topology split", vertices, faces, original_halfedge, phi)
    print_split_groups(split_groups)
    print_halfedge_table("after topology split", new_vertices, new_faces, new_halfedge, new_phi, vertex_parent)

    plot_mesh(vertices, faces, original_halfedge, phi, "datafiles/hex_fracture_before.png", "Before topology split")
    plot_mesh(new_vertices, new_faces, new_halfedge, new_phi, "datafiles/hex_fracture_after.png", "After topology split")
    print("\nSaved figures:")
    print("  datafiles/hex_fracture_before.png")
    print("  datafiles/hex_fracture_after.png")


if __name__ == "__main__":
    main()
