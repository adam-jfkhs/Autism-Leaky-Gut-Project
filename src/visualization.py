"""Visualization module for autism-gut permeability analysis.

Produces publication-quality figures for:
1. Alpha diversity comparisons
2. Differential abundance (volcano plots)
3. Neurotransmitter producer abundances
4. Co-occurrence network graphs
5. PCoA / ordination plots
6. Persistence diagrams (TDA)
"""

import logging
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.spatial.distance import pdist, squareform

from utils import (
    NEUROTRANSMITTER_PRODUCERS,
    relative_abundance,
)

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Style settings
plt.rcParams.update({
    "figure.figsize": (10, 7),
    "figure.dpi": 150,
    "font.size": 12,
    "axes.titlesize": 14,
    "axes.labelsize": 12,
})

COLORS = {"ASD": "#E74C3C", "Control": "#3498DB"}


def save_figure(fig, name, output_dir=None):
    """Save a figure to the results/figures directory."""
    if output_dir is None:
        output_dir = os.path.join(BASE_DIR, "results", "figures")
    os.makedirs(output_dir, exist_ok=True)
    path = os.path.join(output_dir, name)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    logger.info("Saved figure: %s", path)


# ---------------------------------------------------------------------------
# 1. Alpha Diversity Box Plots
# ---------------------------------------------------------------------------

def plot_alpha_diversity(otu_table, metadata, group_col="group",
                         asd_label="ASD", control_label="Control"):
    """Create box plots comparing alpha diversity between groups."""
    from analysis import shannon_diversity, simpson_diversity, richness

    shared = otu_table.index.intersection(metadata.index)
    otu = otu_table.loc[shared]
    meta = metadata.loc[shared]

    fig, axes = plt.subplots(1, 3, figsize=(14, 5))

    for ax, (name, func) in zip(axes, [("Shannon Diversity", shannon_diversity),
                                         ("Simpson Diversity", simpson_diversity),
                                         ("Observed Richness", richness)]):
        values = func(otu)
        plot_df = pd.DataFrame({"value": values, "group": meta[group_col]})
        plot_df = plot_df[plot_df["group"].isin([asd_label, control_label])]

        sns.boxplot(x="group", y="value", data=plot_df, ax=ax,
                    palette=COLORS, width=0.5)
        sns.stripplot(x="group", y="value", data=plot_df, ax=ax,
                      color="black", alpha=0.4, size=4, jitter=True)
        ax.set_title(name)
        ax.set_xlabel("")
        ax.set_ylabel(name)

    fig.suptitle("Alpha Diversity: ASD vs Control", fontsize=16, y=1.02)
    fig.tight_layout()
    save_figure(fig, "alpha_diversity.png")
    return fig


# ---------------------------------------------------------------------------
# 2. Volcano Plot
# ---------------------------------------------------------------------------

def plot_volcano(diff_abundance_df, fc_threshold=1.0, q_threshold=0.05):
    """Create a volcano plot of differential abundance results.

    Highlights neurotransmitter-producing bacteria.
    """
    df = diff_abundance_df.copy()
    df["-log10(q)"] = -np.log10(df["q_value"].clip(lower=1e-50))

    fig, ax = plt.subplots(figsize=(10, 8))

    # Color by significance and fold change
    sig_up = (df["log2_fold_change"] > fc_threshold) & (df["q_value"] < q_threshold)
    sig_down = (df["log2_fold_change"] < -fc_threshold) & (df["q_value"] < q_threshold)
    ns = ~(sig_up | sig_down)

    ax.scatter(df.loc[ns, "log2_fold_change"], df.loc[ns, "-log10(q)"],
               c="gray", alpha=0.5, s=30, label="Not significant")
    ax.scatter(df.loc[sig_up, "log2_fold_change"], df.loc[sig_up, "-log10(q)"],
               c=COLORS["ASD"], alpha=0.7, s=50, label="Increased in ASD")
    ax.scatter(df.loc[sig_down, "log2_fold_change"], df.loc[sig_down, "-log10(q)"],
               c=COLORS["Control"], alpha=0.7, s=50, label="Decreased in ASD")

    # Highlight neurotransmitter producers
    nt_mask = df["neurotransmitter_roles"].str.len() > 0
    if nt_mask.any():
        nt_sig = nt_mask & (sig_up | sig_down)
        ax.scatter(df.loc[nt_sig, "log2_fold_change"], df.loc[nt_sig, "-log10(q)"],
                   facecolors="none", edgecolors="gold", s=120, linewidths=2,
                   label="Neurotransmitter producer")
        # Label the neurotransmitter producers
        for _, row in df[nt_sig].iterrows():
            ax.annotate(row["taxon"], (row["log2_fold_change"], row["-log10(q)"]),
                        fontsize=8, ha="left", va="bottom",
                        xytext=(5, 5), textcoords="offset points")

    ax.axhline(-np.log10(q_threshold), color="black", linestyle="--", alpha=0.3)
    ax.axvline(fc_threshold, color="black", linestyle="--", alpha=0.3)
    ax.axvline(-fc_threshold, color="black", linestyle="--", alpha=0.3)

    ax.set_xlabel("Log2 Fold Change (ASD / Control)")
    ax.set_ylabel("-Log10(q-value)")
    ax.set_title("Differential Abundance: ASD vs Control Microbiome")
    ax.legend(loc="upper right")

    fig.tight_layout()
    save_figure(fig, "volcano_plot.png")
    return fig


# ---------------------------------------------------------------------------
# 3. Neurotransmitter Producer Bar Chart
# ---------------------------------------------------------------------------

def plot_neurotransmitter_producers(nt_summary_df):
    """Bar chart comparing neurotransmitter-producing bacteria between groups."""
    df = nt_summary_df.copy()

    fig, ax = plt.subplots(figsize=(10, 6))

    x = np.arange(len(df))
    width = 0.35

    bars1 = ax.bar(x - width / 2, df["asd_mean_abundance"], width,
                   color=COLORS["ASD"], label="ASD", alpha=0.8)
    bars2 = ax.bar(x + width / 2, df["control_mean_abundance"], width,
                   color=COLORS["Control"], label="Control", alpha=0.8)

    # Add significance stars
    for i, row in df.iterrows():
        max_val = max(row["asd_mean_abundance"], row["control_mean_abundance"])
        if row["p_value"] < 0.001:
            ax.text(i, max_val * 1.05, "***", ha="center", fontsize=12)
        elif row["p_value"] < 0.01:
            ax.text(i, max_val * 1.05, "**", ha="center", fontsize=12)
        elif row["p_value"] < 0.05:
            ax.text(i, max_val * 1.05, "*", ha="center", fontsize=12)

    ax.set_xlabel("Neurotransmitter Category")
    ax.set_ylabel("Mean Relative Abundance")
    ax.set_title("Neurotransmitter-Producing Bacteria: ASD vs Control")
    ax.set_xticks(x)
    ax.set_xticklabels(df["neurotransmitter"], rotation=45, ha="right")
    ax.legend()

    fig.tight_layout()
    save_figure(fig, "neurotransmitter_producers.png")
    return fig


# ---------------------------------------------------------------------------
# 4. Co-occurrence Network
# ---------------------------------------------------------------------------

def plot_cooccurrence_network(edge_df, highlight_nt=True):
    """Visualize the microbial co-occurrence network.

    Colors neurotransmitter-producing bacteria differently.
    """
    import networkx as nx

    G = nx.Graph()
    for _, row in edge_df.iterrows():
        color = "#2ECC71" if row["correlation"] > 0 else "#E74C3C"
        G.add_edge(row["taxon1"], row["taxon2"],
                   weight=abs(row["correlation"]),
                   color=color)

    if G.number_of_nodes() == 0:
        logger.warning("No edges in network, skipping plot")
        return None

    fig, ax = plt.subplots(figsize=(14, 10))

    pos = nx.spring_layout(G, seed=42, k=2 / np.sqrt(G.number_of_nodes()))

    # Color nodes by neurotransmitter production
    node_colors = []
    nt_color_map = {
        "serotonin": "#F39C12",
        "gaba": "#9B59B6",
        "dopamine": "#1ABC9C",
        "scfa_butyrate": "#E67E22",
        "scfa_propionate": "#2980B9",
    }

    for node in G.nodes():
        assigned = False
        if highlight_nt:
            for nt, genera in NEUROTRANSMITTER_PRODUCERS.items():
                for genus in genera:
                    if genus.lower() in node.lower():
                        node_colors.append(nt_color_map.get(nt, "#BDC3C7"))
                        assigned = True
                        break
                if assigned:
                    break
        if not assigned:
            node_colors.append("#BDC3C7")

    edge_colors = [G[u][v]["color"] for u, v in G.edges()]
    edge_widths = [G[u][v]["weight"] * 3 for u, v in G.edges()]

    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors,
                           node_size=300, alpha=0.8)
    nx.draw_networkx_edges(G, pos, ax=ax, edge_color=edge_colors,
                           width=edge_widths, alpha=0.5)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)

    # Legend
    if highlight_nt:
        from matplotlib.patches import Patch
        legend_elements = [
            Patch(facecolor=c, label=nt.replace("_", " ").title())
            for nt, c in nt_color_map.items()
        ]
        legend_elements.append(Patch(facecolor="#BDC3C7", label="Other"))
        ax.legend(handles=legend_elements, loc="upper left", title="Produces")

    ax.set_title("Microbial Co-occurrence Network\n(Green=positive, Red=negative correlation)")
    ax.axis("off")

    fig.tight_layout()
    save_figure(fig, "cooccurrence_network.png")
    return fig


# ---------------------------------------------------------------------------
# 5. PCoA Plot
# ---------------------------------------------------------------------------

def plot_pcoa(otu_table, metadata, group_col="group", metric="braycurtis"):
    """Principal Coordinates Analysis (PCoA) plot colored by group."""
    from sklearn.manifold import MDS

    rel = relative_abundance(otu_table)
    shared = rel.index.intersection(metadata.index)
    rel = rel.loc[shared]
    meta = metadata.loc[shared]

    dist = squareform(pdist(rel.values, metric=metric))

    mds = MDS(n_components=2, dissimilarity="precomputed", random_state=42,
              normalized_stress="auto")
    coords = mds.fit_transform(dist)

    fig, ax = plt.subplots(figsize=(10, 8))

    groups = meta[group_col].unique()
    for group in groups:
        mask = meta[group_col] == group
        color = COLORS.get(group, "#95A5A6")
        ax.scatter(coords[mask, 0], coords[mask, 1],
                   c=color, label=group, s=60, alpha=0.7, edgecolors="black",
                   linewidth=0.5)

    ax.set_xlabel(f"PCoA 1 ({metric})")
    ax.set_ylabel(f"PCoA 2 ({metric})")
    ax.set_title(f"PCoA of Microbiome Composition ({metric})")
    ax.legend()

    fig.tight_layout()
    save_figure(fig, "pcoa_plot.png")
    return fig


# ---------------------------------------------------------------------------
# 6. Persistence Diagram
# ---------------------------------------------------------------------------

def plot_persistence_diagram(diagrams):
    """Plot persistence diagrams from TDA analysis."""
    try:
        from persim import plot_diagrams as persim_plot
    except ImportError:
        logger.warning("persim not installed, using basic persistence plot")
        return _plot_persistence_basic(diagrams)

    fig, ax = plt.subplots(figsize=(8, 8))
    persim_plot(diagrams, ax=ax, show=False)
    ax.set_title("Persistence Diagram of Microbiome Sample Space")

    fig.tight_layout()
    save_figure(fig, "persistence_diagram.png")
    return fig


def _plot_persistence_basic(diagrams):
    """Basic persistence diagram plot without persim."""
    fig, ax = plt.subplots(figsize=(8, 8))

    colors = ["#3498DB", "#E74C3C", "#2ECC71"]
    for dim, dgm in enumerate(diagrams):
        finite = dgm[np.isfinite(dgm[:, 1])]
        if len(finite) > 0:
            ax.scatter(finite[:, 0], finite[:, 1],
                       c=colors[dim % len(colors)], s=30, alpha=0.7,
                       label=f"H{dim}")

    max_val = max(
        dgm[np.isfinite(dgm)].max() if np.any(np.isfinite(dgm)) else 0
        for dgm in diagrams
    )
    ax.plot([0, max_val], [0, max_val], "k--", alpha=0.3)
    ax.set_xlabel("Birth")
    ax.set_ylabel("Death")
    ax.set_title("Persistence Diagram of Microbiome Sample Space")
    ax.legend()

    fig.tight_layout()
    save_figure(fig, "persistence_diagram.png")
    return fig


# ---------------------------------------------------------------------------
# 7. Hypothesis Overview Figure
# ---------------------------------------------------------------------------

def plot_hypothesis_diagram():
    """Create a conceptual diagram of the neurotransmitter-microbiome-barrier
    hypothesis.

    This is a schematic figure showing the proposed feedback loop.
    """
    fig, ax = plt.subplots(figsize=(12, 8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 8)
    ax.axis("off")

    # Boxes for key components
    boxes = {
        "ASD\nNeural\nDifferences": (1.5, 6.5),
        "Neurotransmitter\nDysregulation\n(5-HT, GABA, DA)": (5, 6.5),
        "Altered Gut-Brain\nSignaling\n(Vagus, ENS)": (8.5, 6.5),
        "Microbiome\nComposition\nShifts": (2, 3.5),
        "Bacterial\nNeurotransmitter\nProduction": (5, 3.5),
        "Tight Junction\nProtein Changes\n(Occludin, Claudins)": (8, 3.5),
        "Increased\nIntestinal\nPermeability": (5, 0.8),
    }

    for label, (x, y) in boxes.items():
        color = "#3498DB" if "Neuro" in label else (
            "#2ECC71" if "Micro" in label or "Bacter" in label else (
                "#E74C3C" if "Permeability" in label or "Tight" in label else "#F39C12"
            )
        )
        bbox = dict(boxstyle="round,pad=0.5", facecolor=color, alpha=0.3)
        ax.text(x, y, label, ha="center", va="center", fontsize=10,
                fontweight="bold", bbox=bbox)

    # Arrows
    arrows = [
        ((2.5, 6.5), (3.8, 6.5)),   # ASD -> NT dysregulation
        ((6.2, 6.5), (7.3, 6.5)),   # NT dysreg -> gut-brain
        ((8.5, 5.8), (8.2, 4.2)),   # gut-brain -> tight junctions
        ((1.5, 5.8), (1.8, 4.2)),   # ASD -> microbiome (via diet etc)
        ((3.2, 3.5), (3.8, 3.5)),   # microbiome -> bacterial NT
        ((6.2, 3.5), (6.8, 3.5)),   # bacterial NT -> tight junctions
        ((5, 5.8), (5, 4.2)),       # NT dysreg -> bacterial NT
        ((8, 2.8), (6.2, 1.2)),     # tight junction -> permeability
        ((2, 2.8), (3.8, 1.0)),     # microbiome -> permeability
        ((5, 2.8), (5, 1.5)),       # bacterial NT -> permeability
    ]

    for (x1, y1), (x2, y2) in arrows:
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                     arrowprops=dict(arrowstyle="->", lw=1.5, color="#2C3E50"))

    # Feedback loop arrow (permeability back to microbiome)
    ax.annotate("", xy=(1.5, 2.8), xytext=(3.5, 0.8),
                arrowprops=dict(arrowstyle="->", lw=1.5, color="#E74C3C",
                                connectionstyle="arc3,rad=0.3", linestyle="dashed"))
    ax.text(0.8, 1.8, "Feedback\nloop", fontsize=8, color="#E74C3C",
            fontstyle="italic", ha="center")

    fig.suptitle(
        "Proposed Mechanism: Neurotransmitter-Microbiome-Barrier Interactions in ASD",
        fontsize=14, fontweight="bold", y=0.98,
    )

    fig.tight_layout()
    save_figure(fig, "hypothesis_diagram.png")
    return fig
