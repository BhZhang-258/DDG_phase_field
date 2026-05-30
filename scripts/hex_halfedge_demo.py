#!/usr/bin/env python3
import math
import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")

import matplotlib.pyplot as plt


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


def build_halfedge_mesh(vertices, faces):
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

    def edge_key(a, b):
        return tuple(sorted((a, b)))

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
    for he0, he1 in edge_halfedges:
        edge_faces.append((he_face[he0], he_face[he1]))

    return {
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
        "isCrackedEdge": [False] * len(edge_vertices),
    }


def plot_mesh(vertices, faces, halfedge, out_path):
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.set_aspect("equal", adjustable="box")

    for f, tri in enumerate(faces):
        xy = [vertices[i] for i in tri] + [vertices[tri[0]]]
        xs, ys = zip(*xy)
        ax.plot(xs, ys, color="black", linewidth=1.2)
        cx = sum(vertices[i][0] for i in tri) / 3.0
        cy = sum(vertices[i][1] for i in tri) / 3.0
        ax.text(cx, cy, f"F{f}", color="tab:blue", ha="center", va="center")

    for i, (x, y) in enumerate(vertices):
        ax.scatter([x], [y], color="tab:red", zorder=3)
        ax.text(x * 1.12, y * 1.12, f"V{i}", color="tab:red", ha="center", va="center")

    for e, (a, b) in enumerate(halfedge["EV"]):
        mx = 0.5 * (vertices[a][0] + vertices[b][0])
        my = 0.5 * (vertices[a][1] + vertices[b][1])
        ax.text(mx * 1.04, my * 1.04, f"E{e}", color="tab:green", fontsize=8)

    ax.set_title("Hexagon + Center Vertex Triangular Mesh")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def print_halfedge_table(vertices, faces, halfedge):
    print("Vertices:")
    for i, p in enumerate(vertices):
        print(f"  V{i}: ({p[0]: .6f}, {p[1]: .6f})")

    print("\nFaces:")
    for i, tri in enumerate(faces):
        print(f"  F{i}: {tri}, faceHe={halfedge['faceHe'][i]}")

    print("\nEdges:")
    for i, (ev, eh, ef, cracked) in enumerate(
        zip(halfedge["EV"], halfedge["edgeHe"], halfedge["EF"], halfedge["isCrackedEdge"])
    ):
        print(f"  E{i}: EV={ev}, edgeHe={tuple(eh)}, EF={ef}, isCrackedEdge={cracked}")

    print("\nHalfedges:")
    header = "  he | from to | face next prev twin edge | boundary"
    print(header)
    print("  " + "-" * (len(header) - 2))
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


def main():
    vertices, faces = build_hex_center_mesh()
    halfedge = build_halfedge_mesh(vertices, faces)
    plot_mesh(vertices, faces, halfedge, "datafiles/hex_center_halfedge.png")
    print_halfedge_table(vertices, faces, halfedge)
    print("\nSaved figure: datafiles/hex_center_halfedge.png")


if __name__ == "__main__":
    main()
