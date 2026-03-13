"""Shared utilities for the Autism-Gut Permeability project."""

import logging
import os

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

# Bacterial genera known to produce neurotransmitters or their precursors.
# Based on literature review (Strandwitz 2018, Yano et al. 2015, etc.)
NEUROTRANSMITTER_PRODUCERS = {
    "serotonin": [
        "Enterococcus",
        "Streptococcus",
        "Escherichia",
        "Candidatus",
        "Corynebacterium",
    ],
    "gaba": [
        "Lactobacillus",
        "Bifidobacterium",
        "Bacteroides",
        "Parabacteroides",
        "Alistipes",
    ],
    "dopamine": [
        "Bacillus",
        "Serratia",
        "Staphylococcus",
        "Escherichia",
        "Hafnia",
    ],
    "scfa_butyrate": [
        "Faecalibacterium",
        "Roseburia",
        "Eubacterium",
        "Anaerostipes",
        "Coprococcus",
    ],
    "scfa_propionate": [
        "Bacteroides",
        "Dialister",
        "Veillonella",
        "Megasphaera",
        "Akkermansia",
    ],
}

# Genera commonly reported as shifted in ASD microbiome studies.
ASD_ASSOCIATED_TAXA = {
    "increased_in_asd": [
        "Clostridium",
        "Desulfovibrio",
        "Sutterella",
        "Lactobacillus",
        "Klebsiella",
    ],
    "decreased_in_asd": [
        "Bifidobacterium",
        "Faecalibacterium",
        "Prevotella",
        "Coprococcus",
        "Akkermansia",
    ],
}

# Tight junction and permeability-related genes (for gene expression analyses).
BARRIER_GENES = [
    "TJP1",       # ZO-1
    "TJP2",       # ZO-2
    "OCLN",       # Occludin
    "CLDN1",      # Claudin-1
    "CLDN2",      # Claudin-2 (pore-forming, increased = more permeable)
    "CLDN3",      # Claudin-3
    "CLDN4",      # Claudin-4
    "CLDN7",      # Claudin-7
    "MUC2",       # Mucin-2 (mucus barrier)
    "HTR3A",      # Serotonin receptor 3A (gut epithelial)
    "HTR4",       # Serotonin receptor 4
    "TPH1",       # Tryptophan hydroxylase 1 (gut serotonin synthesis)
    "SLC6A4",     # Serotonin transporter (SERT)
]


def load_otu_table(filepath):
    """Load an OTU abundance table from CSV or TSV.

    Expects rows = samples, columns = taxa (OTUs/ASVs/genera).
    The first column should be sample IDs.
    """
    sep = "\t" if filepath.endswith(".tsv") else ","
    df = pd.read_csv(filepath, sep=sep, index_col=0)
    logger.info("Loaded OTU table: %d samples x %d taxa", df.shape[0], df.shape[1])
    return df


def load_metadata(filepath):
    """Load sample metadata (group labels, clinical data, etc.)."""
    sep = "\t" if filepath.endswith(".tsv") else ","
    df = pd.read_csv(filepath, sep=sep, index_col=0)
    logger.info("Loaded metadata: %d samples, columns: %s", len(df), list(df.columns))
    return df


def relative_abundance(otu_table):
    """Convert raw counts to relative abundance (proportions per sample)."""
    row_sums = otu_table.sum(axis=1)
    row_sums = row_sums.replace(0, 1)  # avoid division by zero
    return otu_table.div(row_sums, axis=0)


def filter_low_abundance(otu_table, min_prevalence=0.1, min_mean_abundance=1e-4):
    """Remove taxa present in fewer than min_prevalence fraction of samples
    or with mean relative abundance below threshold."""
    prevalence = (otu_table > 0).mean(axis=0)
    mean_abund = otu_table.mean(axis=0)
    keep = (prevalence >= min_prevalence) & (mean_abund >= min_mean_abundance)
    filtered = otu_table.loc[:, keep]
    logger.info(
        "Filtered taxa: kept %d of %d (prevalence>=%.2f, mean>=%.1e)",
        keep.sum(), len(keep), min_prevalence, min_mean_abundance,
    )
    return filtered


def get_neurotransmitter_taxa(otu_table, neurotransmitter=None):
    """Extract columns matching known neurotransmitter-producing genera.

    Parameters
    ----------
    otu_table : DataFrame
        OTU/genus abundance table.
    neurotransmitter : str or None
        If specified, only return taxa for that neurotransmitter.
        Options: 'serotonin', 'gaba', 'dopamine', 'scfa_butyrate', 'scfa_propionate'.
        If None, return all neurotransmitter producers.

    Returns
    -------
    DataFrame with only matching taxa columns.
    """
    if neurotransmitter:
        genera = NEUROTRANSMITTER_PRODUCERS.get(neurotransmitter, [])
    else:
        genera = []
        for gen_list in NEUROTRANSMITTER_PRODUCERS.values():
            genera.extend(gen_list)
        genera = list(set(genera))

    # Match columns that contain any of the target genera
    matching_cols = []
    for col in otu_table.columns:
        for genus in genera:
            if genus.lower() in col.lower():
                matching_cols.append(col)
                break

    logger.info(
        "Found %d taxa matching neurotransmitter producers (of %d total)",
        len(matching_cols), len(otu_table.columns),
    )
    return otu_table[matching_cols]


def ensure_dirs():
    """Create project output directories if they don't exist."""
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for subdir in ["data/raw", "data/processed", "data/metadata",
                    "results/figures", "results/tables", "results/tda"]:
        os.makedirs(os.path.join(base, subdir), exist_ok=True)
