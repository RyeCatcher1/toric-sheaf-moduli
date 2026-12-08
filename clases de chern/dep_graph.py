"""
dep_graph.py — Dependency graph for toric bundle computations.

Defines the mathematical dependency DAG between computation nodes.
Each node has a name, a set of input fields it depends on, and a set of
upstream nodes whose outputs it consumes.

When a field changes, we walk the DAG forward and invalidate everything
downstream. Only invalidated nodes recompute on the next request.

The graph can also be visualized as ASCII or rendered to a matplotlib figure.
"""

from __future__ import annotations
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

from dataclasses import dataclass, field


@dataclass
class Node:
    """A computation node in the dependency graph."""
    name: str
    # Which raw input fields this node directly reads
    input_fields: list[str] = field(default_factory=list)
    # Which other nodes this node depends on (upstream)
    depends_on: list[str] = field(default_factory=list)
    # Brief description of what this node computes
    description: str = ""


# ---------------------------------------------------------------------------
# The dependency graph definition
# ---------------------------------------------------------------------------

DEPENDENCY_GRAPH: list[Node] = [
    Node(
        name="rays",
        input_fields=["rays"],
        depends_on=[],
        description="Parse ray vectors from input",
    ),
    Node(
        name="cones",
        input_fields=["cones"],
        depends_on=["rays"],  # "complete" mode needs to know how many rays
        description="Maximal cones (or auto-generate from rays if complete)",
    ),
    Node(
        name="pic_basis",
        input_fields=["pic_basis"],
        depends_on=[],
        description="Picard group basis names",
    ),
    Node(
        name="ray_classes",
        input_fields=["ray_classes"],
        depends_on=["rays", "pic_basis"],
        description="Express each D_ρ in Picard basis",
    ),
    Node(
        name="intersect_matrix",
        input_fields=["intersect"],
        depends_on=["pic_basis"],
        description="Intersection pairing between basis elements",
    ),
    Node(
        name="fan",
        input_fields=[],
        depends_on=["rays", "cones", "pic_basis", "ray_classes", "intersect_matrix"],
        description="Assemble the Fan object",
    ),
    Node(
        name="rank",
        input_fields=["rank"],
        depends_on=[],
        description="Bundle rank (fibre dimension)",
    ),
    Node(
        name="filtrations",
        input_fields=["filtrations"],
        depends_on=["rays", "rank"],  # needs to know n_rays and rank
        description="Klyachko filtrations (one per ray)",
    ),
    Node(
        name="bundle",
        input_fields=[],
        depends_on=["fan", "rank", "filtrations"],
        description="Assemble KlyachkoBundle object",
    ),
    Node(
        name="chern",
        input_fields=[],
        depends_on=["bundle"],
        description="Compute Chern classes c₁, c₂",
    ),
    Node(
        name="H",
        input_fields=["H"],
        depends_on=["pic_basis"],  # needs to know how many coefficients
        description="Parse ample polarization H",
    ),
    Node(
        name="stability",
        input_fields=[],
        depends_on=["bundle", "H"],
        description="Compute μ(E), stable/semistable, destabilizing subspace",
    ),
    Node(
        name="divisor_coeffs",
        input_fields=["divisor_coeffs"],
        depends_on=[],
        description="Parse divisor ray coefficients for calculator modes",
    ),
    Node(
        name="polytope",
        input_fields=[],
        depends_on=["fan", "divisor_coeffs"],
        description="Compute polytope P_D (vertices, lattice points)",
    ),
    Node(
        name="ampleness",
        input_fields=[],
        depends_on=["polytope", "fan"],
        description="Check if normal fan of P_D recovers Σ (D ample?)",
    ),
    Node(
        name="cohomology",
        input_fields=[],
        depends_on=["fan", "divisor_coeffs"],
        description="Compute H^i(X, O(D)) via lattice point counting + RR",
    ),
]


def get_graph() -> dict[str, Node]:
    """Return the graph as a dict keyed by node name."""
    return {n.name: n for n in DEPENDENCY_GRAPH}


def get_downstream(node_name: str) -> set[str]:
    """Get all nodes downstream of (depending on) a given node, inclusive."""
    graph = get_graph()
    downstream = set()

    def _walk(name):
        if name in downstream:
            return
        downstream.add(name)
        for node in DEPENDENCY_GRAPH:
            if name in node.depends_on:
                _walk(node.name)

    _walk(node_name)
    return downstream


def get_affected_by_field(field_name: str) -> set[str]:
    """Get all nodes that need recomputation when a specific input field changes."""
    graph = get_graph()
    # Find the node(s) that directly read this field
    affected = set()
    for node in DEPENDENCY_GRAPH:
        if field_name in node.input_fields:
            affected |= get_downstream(node.name)
    return affected


def topological_order() -> list[str]:
    """Return node names in topological (dependency-respecting) order."""
    graph = get_graph()
    visited = set()
    order = []

    def _visit(name):
        if name in visited:
            return
        visited.add(name)
        for dep in graph[name].depends_on:
            _visit(dep)
        order.append(name)

    for node in DEPENDENCY_GRAPH:
        _visit(node.name)
    return order


# ---------------------------------------------------------------------------
# Visualization
# ---------------------------------------------------------------------------


def ascii_graph() -> str:
    """Render the dependency graph as ASCII art."""
    lines = []
    lines.append("DEPENDENCY GRAPH")
    lines.append("================")
    lines.append("")
    lines.append("  Fields → [Node] → downstream")
    lines.append("")

    graph = get_graph()
    for name in topological_order():
        node = graph[name]
        inputs = ", ".join(node.input_fields) if node.input_fields else "(computed)"
        deps = ", ".join(node.depends_on) if node.depends_on else "(none)"
        lines.append(f"  [{node.name}]")
        lines.append(f"    reads: {inputs}")
        lines.append(f"    after: {deps}")
        lines.append(f"    desc:  {node.description}")
        lines.append("")

    # Show what changes when each field is edited
    lines.append("IMPACT OF FIELD CHANGES")
    lines.append("-----------------------")
    all_fields = sorted(set(f for n in DEPENDENCY_GRAPH for f in n.input_fields))
    for f in all_fields:
        affected = get_affected_by_field(f)
        lines.append(f"  {f:15} → invalidates: {', '.join(sorted(affected))}")

    return "\n".join(lines)


def draw_graph_figure():
    """Render the dependency graph as a matplotlib figure."""
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches

    graph = get_graph()
    order = topological_order()

    # Assign layers by longest path from root
    layers = {}
    for name in order:
        node = graph[name]
        if not node.depends_on:
            layers[name] = 0
        else:
            layers[name] = max(layers[dep] for dep in node.depends_on) + 1

    # Group by layer
    by_layer = {}
    for name, layer in layers.items():
        by_layer.setdefault(layer, []).append(name)

    # Assign positions with generous spacing
    pos = {}
    x_spacing = 3.5
    y_spacing = 2.0
    for layer, names in by_layer.items():
        n = len(names)
        for i, name in enumerate(names):
            x = layer * x_spacing
            y = -(i - (n - 1) / 2) * y_spacing
            pos[name] = (x, y)

    fig, ax = plt.subplots(1, 1, figsize=(14, 7))
    ax.axis("off")
    ax.set_title("Computation Dependency Graph", fontsize=14, fontweight="bold", pad=15)

    # Draw edges first (behind nodes)
    for node in DEPENDENCY_GRAPH:
        x1, y1 = pos[node.name]
        for dep in node.depends_on:
            x0, y0 = pos[dep]
            ax.annotate(
                "", xy=(x1 - 0.5, y1), xytext=(x0 + 0.5, y0),
                arrowprops=dict(arrowstyle="->, head_width=0.3", color="#888",
                                lw=1.5, connectionstyle="arc3,rad=0.1")
            )

    # Draw nodes as colored boxes with readable text
    for name, (x, y) in pos.items():
        node = graph[name]
        # Blue for user-input nodes, green for computed-only nodes
        if node.input_fields:
            facecolor = "#b3d9ff"
            edgecolor = "#2266aa"
        else:
            facecolor = "#b8e6c8"
            edgecolor = "#228844"

        bbox = dict(boxstyle="round,pad=0.5", facecolor=facecolor,
                    edgecolor=edgecolor, lw=2)
        ax.text(x, y, name, fontsize=10, ha="center", va="center",
                fontweight="bold", color="#111", bbox=bbox)

        # Show input fields in smaller text below the box
        if node.input_fields:
            ax.text(x, y - 0.7, f"← {', '.join(node.input_fields)}",
                    fontsize=7, ha="center", va="top", color="#444",
                    style="italic")

    # Set axis limits with padding
    all_x = [p[0] for p in pos.values()]
    all_y = [p[1] for p in pos.values()]
    margin = 2.0
    ax.set_xlim(min(all_x) - margin, max(all_x) + margin)
    ax.set_ylim(min(all_y) - margin, max(all_y) + margin)

    # Legend
    blue_patch = mpatches.Patch(facecolor="#b3d9ff", edgecolor="#2266aa",
                                label="Reads user input")
    green_patch = mpatches.Patch(facecolor="#b8e6c8", edgecolor="#228844",
                                 label="Computed from upstream")
    ax.legend(handles=[blue_patch, green_patch], loc="lower right", fontsize=9)

    plt.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    import sys
    if "--plot" in sys.argv:
        fig = draw_graph_figure()
        import matplotlib.pyplot as plt
        plt.show()
    else:
        print(ascii_graph())
