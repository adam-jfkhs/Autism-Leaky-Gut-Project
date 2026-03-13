"""Core analysis pipeline for autism-gut permeability research.

Implements:
1. Differential abundance testing of neurotransmitter-producing bacteria
2. Alpha/beta diversity comparisons
3. Microbial co-occurrence network analysis
4. Topological data analysis (persistent homology)
5. Correlation of microbial features with permeability markers
"""

import argparse
import logging
import os
import warnings

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler

from utils import (
    ASD_ASSOCIATED_TAXA,
    NEUROTRANSMITTER_PRODUCERS,
    ensure_dirs,
    filter_low_abundance,
    get_neurotransmitter_taxa,
    load_metadata,
    load_otu_table,
    relative_abundance,
)

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# ---------------------------------------------------------------------------
# 1. Alpha Diversity
# ---------------------------------------------------------------------------

def shannon_diversity(otu_table):
    """Compute Shannon diversity index for each sample."""
    rel = relative_abundance(otu_table)
    # Replace zeros to avoid log(0)
    rel_nz = rel.replace(0, np.nan)
    H = -(rel_nz * np.log(rel_nz)).sum(axis=1)
    return H.fillna(0)


def simpson_diversity(otu_table):
    """Compute Simpson's diversity index (1 - D) for each sample."""
    rel = relative_abundance(otu_table)
    D = (rel ** 2).sum(axis=1)
    return 1 - D


def richness(otu_table):
    """Compute observed richness (number of non-zero taxa) per sample."""
    return (otu_table > 0).sum(axis=1)


def compare_alpha_diversity(otu_table, metadata, group_col="group",
                            asd_label="ASD", control_label="Control"):
    """Compare alpha diversity between ASD and control groups.

    Returns a DataFrame with diversity metrics and Mann-Whitney U test results.
    """
    shared = otu_table.index.intersection(metadata.index)
    otu = otu_table.loc[shared]
    meta = metadata.loc[shared]

    asd_mask = meta[group_col] == asd_label
    ctrl_mask = meta[group_col] == control_label

    results = []
    for name, func in [("Shannon", shannon_diversity),
                        ("Simpson", simpson_diversity),
                        ("Richness", richness)]:
        values = func(otu)
        asd_vals = values[asd_mask]
        ctrl_vals = values[ctrl_mask]

        stat, pval = stats.mannwhitneyu(asd_vals, ctrl_vals, alternative="two-sided")

        results.append({
            "metric": name,
            "asd_mean": asd_vals.mean(),
            "asd_std": asd_vals.std(),
            "control_mean": ctrl_vals.mean(),
            "control_std": ctrl_vals.std(),
            "U_statistic": stat,
            "p_value": pval,
        })

    return pd.DataFrame(results)


# ---------------------------------------------------------------------------
# 2. Differential Abundance of Neurotransmitter Producers
# ---------------------------------------------------------------------------

def differential_abundance(otu_table, metadata, group_col="group",
                           asd_label="ASD", control_label="Control"):
    """Test each taxon for differential abundance between groups.

    Uses Mann-Whitney U test with FDR correction (Benjamini-Hochberg).
    """
    shared = otu_table.index.intersection(metadata.index)
    rel = relative_abundance(otu_table.loc[shared])
    meta = metadata.loc[shared]

    asd_mask = meta[group_col] == asd_label
    ctrl_mask = meta[group_col] == control_label

    results = []
    for taxon in rel.columns:
        asd_vals = rel.loc[asd_mask, taxon]
        ctrl_vals = rel.loc[ctrl_mask, taxon]

        try:
            stat, pval = stats.mannwhitneyu(
                asd_vals, ctrl_vals, alternative="two-sided"
            )
        except ValueError:
            # All values identical
            stat, pval = np.nan, 1.0

        # Log2 fold change (add pseudocount)
        pseudo = 1e-6
        log2fc = np.log2(
            (asd_vals.mean() + pseudo) / (ctrl_vals.mean() + pseudo)
        )

        # Check if this is a known neurotransmitter producer
        nt_roles = []
        for nt, genera in NEUROTRANSMITTER_PRODUCERS.items():
            for genus in genera:
                if genus.lower() in taxon.lower():
                    nt_roles.append(nt)

        results.append({
            "taxon": taxon,
            "asd_mean": asd_vals.mean(),
            "control_mean": ctrl_vals.mean(),
            "log2_fold_change": log2fc,
            "U_statistic": stat,
            "p_value": pval,
            "neurotransmitter_roles": ", ".join(nt_roles) if nt_roles else "",
        })

    df = pd.DataFrame(results)

    # FDR correction (Benjamini-Hochberg)
    if len(df) > 0:
        from statsmodels.stats.multitest import multipletests
        valid = df["p_value"].notna()
        if valid.sum() > 0:
            _, fdr, _, _ = multipletests(df.loc[valid, "p_value"], method="fdr_bh")
            df.loc[valid, "q_value"] = fdr

    return df.sort_values("p_value")


def neurotransmitter_producer_summary(otu_table, metadata, group_col="group",
                                      asd_label="ASD", control_label="Control"):
    """Summarize neurotransmitter-producing bacteria abundance by category.

    Groups bacteria by which neurotransmitter they produce and compares
    total abundance between ASD and control.
    """
    shared = otu_table.index.intersection(metadata.index)
    rel = relative_abundance(otu_table.loc[shared])
    meta = metadata.loc[shared]

    asd_mask = meta[group_col] == asd_label
    ctrl_mask = meta[group_col] == control_label

    results = []
    for nt, genera in NEUROTRANSMITTER_PRODUCERS.items():
        # Find matching columns
        matching = []
        for col in rel.columns:
            for genus in genera:
                if genus.lower() in col.lower():
                    matching.append(col)
                    break

        if not matching:
            continue

        # Sum abundance of all producers for this neurotransmitter
        total = rel[matching].sum(axis=1)
        asd_total = total[asd_mask]
        ctrl_total = total[ctrl_mask]

        stat, pval = stats.mannwhitneyu(asd_total, ctrl_total, alternative="two-sided")

        results.append({
            "neurotransmitter": nt,
            "n_taxa_found": len(matching),
            "taxa": ", ".join(matching),
            "asd_mean_abundance": asd_total.mean(),
            "control_mean_abundance": ctrl_total.mean(),
            "log2_fold_change": np.log2(
                (asd_total.mean() + 1e-6) / (ctrl_total.mean() + 1e-6)
            ),
            "U_statistic": stat,
            "p_value": pval,
        })

    return pd.DataFrame(results)


# ---------------------------------------------------------------------------
# 3. Beta Diversity and Ordination
# ---------------------------------------------------------------------------

def beta_diversity(otu_table, metric="braycurtis"):
    """Compute pairwise beta diversity distance matrix."""
    rel = relative_abundance(otu_table)
    dist = pdist(rel.values, metric=metric)
    return pd.DataFrame(
        squareform(dist),
        index=otu_table.index,
        columns=otu_table.index,
    )


def permanova(dist_matrix, metadata, group_col="group", n_permutations=999):
    """Simplified PERMANOVA test for group differences in beta diversity.

    Tests whether microbiome composition differs between groups.
    """
    shared = dist_matrix.index.intersection(metadata.index)
    D = dist_matrix.loc[shared, shared].values
    groups = metadata.loc[shared, group_col].values

    unique_groups = np.unique(groups)
    if len(unique_groups) != 2:
        raise ValueError(f"Expected 2 groups, got {len(unique_groups)}")

    n = len(groups)
    group_mask = (groups == unique_groups[0])

    # Compute observed F-statistic
    def pseudo_f(D, mask):
        n = len(mask)
        a = np.sum(mask)
        b = n - a

        # Within-group sum of squares
        ss_within = 0
        for i in range(n):
            for j in range(i + 1, n):
                if mask[i] == mask[j]:
                    ss_within += D[i, j] ** 2
        # Between-group
        ss_total = 0
        for i in range(n):
            for j in range(i + 1, n):
                ss_total += D[i, j] ** 2
        ss_between = ss_total - ss_within

        f_stat = (ss_between / (len(unique_groups) - 1)) / (ss_within / (n - len(unique_groups)))
        return f_stat

    observed_f = pseudo_f(D, group_mask)

    # Permutation test
    count = 0
    for _ in range(n_permutations):
        perm_mask = np.random.permutation(group_mask)
        perm_f = pseudo_f(D, perm_mask)
        if perm_f >= observed_f:
            count += 1

    p_value = (count + 1) / (n_permutations + 1)

    return {"F_statistic": observed_f, "p_value": p_value, "n_permutations": n_permutations}


# ---------------------------------------------------------------------------
# 4. Microbial Co-occurrence Network
# ---------------------------------------------------------------------------

def build_cooccurrence_network(otu_table, method="spearman", threshold=0.3,
                                p_threshold=0.05):
    """Build a microbial co-occurrence network from abundance data.

    Parameters
    ----------
    otu_table : DataFrame
        Relative abundance table (samples x taxa).
    method : str
        Correlation method ('spearman' or 'pearson').
    threshold : float
        Minimum absolute correlation to include an edge.
    p_threshold : float
        Maximum p-value to include an edge.

    Returns
    -------
    edges : DataFrame
        Edge list with columns: taxon1, taxon2, correlation, p_value.
    """
    import networkx as nx

    rel = relative_abundance(otu_table)
    taxa = rel.columns.tolist()
    n_taxa = len(taxa)

    edges = []
    for i in range(n_taxa):
        for j in range(i + 1, n_taxa):
            x = rel.iloc[:, i].values
            y = rel.iloc[:, j].values

            if method == "spearman":
                corr, pval = stats.spearmanr(x, y)
            else:
                corr, pval = stats.pearsonr(x, y)

            if abs(corr) >= threshold and pval <= p_threshold:
                edges.append({
                    "taxon1": taxa[i],
                    "taxon2": taxa[j],
                    "correlation": corr,
                    "p_value": pval,
                    "edge_type": "positive" if corr > 0 else "negative",
                })

    edge_df = pd.DataFrame(edges)
    logger.info("Built co-occurrence network: %d edges from %d taxa", len(edges), n_taxa)
    return edge_df


def network_metrics(edge_df, taxa_list):
    """Compute graph-level metrics for a co-occurrence network."""
    import networkx as nx

    G = nx.Graph()
    G.add_nodes_from(taxa_list)
    for _, row in edge_df.iterrows():
        G.add_edge(row["taxon1"], row["taxon2"], weight=abs(row["correlation"]))

    metrics = {
        "n_nodes": G.number_of_nodes(),
        "n_edges": G.number_of_edges(),
        "density": nx.density(G),
        "clustering_coefficient": nx.average_clustering(G),
        "n_connected_components": nx.number_connected_components(G),
    }

    # Fiedler value (algebraic connectivity) for largest connected component
    if nx.is_connected(G) and G.number_of_nodes() > 1:
        metrics["fiedler_value"] = nx.algebraic_connectivity(G)
    else:
        largest_cc = max(nx.connected_components(G), key=len)
        subG = G.subgraph(largest_cc)
        if subG.number_of_nodes() > 1:
            metrics["fiedler_value"] = nx.algebraic_connectivity(subG)
        else:
            metrics["fiedler_value"] = 0.0

    return metrics


# ---------------------------------------------------------------------------
# 5. Topological Data Analysis
# ---------------------------------------------------------------------------

def compute_persistence(otu_table, metric="braycurtis", max_dim=1):
    """Compute persistent homology of the microbiome sample point cloud.

    Uses Vietoris-Rips filtration on the beta diversity distance matrix.

    Parameters
    ----------
    otu_table : DataFrame
        Relative abundance table.
    metric : str
        Distance metric for beta diversity.
    max_dim : int
        Maximum homology dimension to compute.

    Returns
    -------
    diagrams : list of arrays
        Persistence diagrams for each dimension.
    """
    try:
        from ripser import ripser
    except ImportError:
        logger.error("ripser not installed. Run: pip install ripser")
        return None

    rel = relative_abundance(otu_table)
    dist = pdist(rel.values, metric=metric)
    dist_matrix = squareform(dist)

    result = ripser(dist_matrix, maxdim=max_dim, distance_matrix=True)
    return result["dgms"]


def persistence_statistics(diagrams):
    """Extract statistical features from persistence diagrams.

    Returns summary statistics useful for comparing ASD vs control
    microbiome topology.
    """
    stats_dict = {}
    for dim, dgm in enumerate(diagrams):
        lifetimes = dgm[:, 1] - dgm[:, 0]
        # Remove infinite lifetimes
        finite = lifetimes[np.isfinite(lifetimes)]

        if len(finite) > 0:
            stats_dict[f"H{dim}_n_features"] = len(finite)
            stats_dict[f"H{dim}_mean_lifetime"] = finite.mean()
            stats_dict[f"H{dim}_max_lifetime"] = finite.max()
            stats_dict[f"H{dim}_std_lifetime"] = finite.std()
            stats_dict[f"H{dim}_total_persistence"] = finite.sum()
        else:
            stats_dict[f"H{dim}_n_features"] = 0
            stats_dict[f"H{dim}_mean_lifetime"] = 0
            stats_dict[f"H{dim}_max_lifetime"] = 0
            stats_dict[f"H{dim}_std_lifetime"] = 0
            stats_dict[f"H{dim}_total_persistence"] = 0

    return stats_dict


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def run_pipeline(otu_path, metadata_path, output_dir=None, group_col="group",
                 asd_label="ASD", control_label="Control"):
    """Run the complete analysis pipeline.

    Parameters
    ----------
    otu_path : str
        Path to OTU/genus abundance table.
    metadata_path : str
        Path to sample metadata file.
    output_dir : str
        Directory for output files.
    group_col : str
        Column name in metadata for group labels.
    asd_label, control_label : str
        Labels for ASD and control groups.
    """
    if output_dir is None:
        output_dir = os.path.join(BASE_DIR, "results")
    os.makedirs(os.path.join(output_dir, "tables"), exist_ok=True)

    logger.info("Loading data...")
    otu = load_otu_table(otu_path)
    meta = load_metadata(metadata_path)

    # Filter low-abundance taxa
    otu_filtered = filter_low_abundance(otu)

    # 1. Alpha diversity
    logger.info("Computing alpha diversity...")
    alpha = compare_alpha_diversity(otu_filtered, meta, group_col, asd_label, control_label)
    alpha.to_csv(os.path.join(output_dir, "tables", "alpha_diversity.csv"), index=False)
    print("\n--- Alpha Diversity ---")
    print(alpha.to_string(index=False))

    # 2. Differential abundance
    logger.info("Testing differential abundance...")
    diff = differential_abundance(otu_filtered, meta, group_col, asd_label, control_label)
    diff.to_csv(os.path.join(output_dir, "tables", "differential_abundance.csv"), index=False)

    sig = diff[diff["q_value"] < 0.05] if "q_value" in diff.columns else diff[diff["p_value"] < 0.05]
    print(f"\n--- Significant Taxa (q < 0.05): {len(sig)} ---")
    if len(sig) > 0:
        print(sig[["taxon", "log2_fold_change", "p_value", "neurotransmitter_roles"]].head(20).to_string(index=False))

    # 3. Neurotransmitter producer summary
    logger.info("Summarizing neurotransmitter producers...")
    nt_summary = neurotransmitter_producer_summary(otu_filtered, meta, group_col, asd_label, control_label)
    nt_summary.to_csv(os.path.join(output_dir, "tables", "neurotransmitter_producers.csv"), index=False)
    print("\n--- Neurotransmitter Producer Summary ---")
    print(nt_summary.to_string(index=False))

    # 4. Beta diversity and PERMANOVA
    logger.info("Computing beta diversity...")
    beta = beta_diversity(otu_filtered)
    perm_result = permanova(beta, meta, group_col)
    print(f"\n--- PERMANOVA ---")
    print(f"F-statistic: {perm_result['F_statistic']:.4f}")
    print(f"p-value: {perm_result['p_value']:.4f}")

    # 5. Co-occurrence network
    logger.info("Building co-occurrence network...")
    edges = build_cooccurrence_network(otu_filtered)
    if len(edges) > 0:
        edges.to_csv(os.path.join(output_dir, "tables", "cooccurrence_edges.csv"), index=False)
        metrics = network_metrics(edges, otu_filtered.columns.tolist())
        print("\n--- Network Metrics ---")
        for k, v in metrics.items():
            print(f"  {k}: {v:.4f}" if isinstance(v, float) else f"  {k}: {v}")

    # 6. TDA
    logger.info("Computing persistent homology...")
    diagrams = compute_persistence(otu_filtered)
    if diagrams is not None:
        tda_stats = persistence_statistics(diagrams)
        print("\n--- TDA (Persistent Homology) ---")
        for k, v in tda_stats.items():
            print(f"  {k}: {v:.4f}" if isinstance(v, float) else f"  {k}: {v}")

    logger.info("Pipeline complete. Results saved to %s", output_dir)


def main():
    parser = argparse.ArgumentParser(
        description="Autism-gut permeability microbiome analysis pipeline"
    )
    parser.add_argument("--input", type=str, required=True, help="Path to data directory or OTU table")
    parser.add_argument("--metadata", type=str, required=True, help="Path to metadata file")
    parser.add_argument("--output", type=str, default=None, help="Output directory")
    parser.add_argument("--group-col", type=str, default="group", help="Metadata column for group labels")
    parser.add_argument("--asd-label", type=str, default="ASD", help="Label for ASD group")
    parser.add_argument("--control-label", type=str, default="Control", help="Label for control group")

    args = parser.parse_args()
    ensure_dirs()
    run_pipeline(args.input, args.metadata, args.output, args.group_col, args.asd_label, args.control_label)


if __name__ == "__main__":
    main()
