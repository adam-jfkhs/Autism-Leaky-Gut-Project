# Autism & Gut Permeability: Neurotransmitter-Microbiome-Barrier Interactions

## Core Hypothesis

Neurotransmitter dysregulation in autism spectrum disorder (ASD) alters gut-brain signaling,
which interacts with microbiome composition shifts and immune activation to increase
intestinal permeability ("leaky gut").

Specifically, we propose that:

1. ASD-associated differences in serotonin, GABA, and dopamine signaling affect
   enteric nervous system regulation of tight junction proteins
2. Altered gut environments select for different microbial communities, including
   shifts in neurotransmitter-producing bacteria
3. These microbial shifts produce metabolites that further modulate barrier function,
   creating a feedback loop

## Background

- ~30-50% of autistic individuals show increased intestinal permeability
- ~90% of serotonin is produced in the gut, not the brain
- Serotonin regulates tight junction proteins (occludin, claudins) via 5-HT receptors
  on intestinal epithelial cells
- Gut bacteria can produce serotonin, GABA, dopamine precursors, and short-chain fatty acids
- ASD microbiomes consistently show reduced diversity and shifts in Clostridium,
  Desulfovibrio, and Bacteroides

## Research Questions

1. Do neurotransmitter-producing bacterial taxa differ in abundance between ASD and
   neurotypical microbiomes?
2. Is microbial network topology (co-occurrence structure) altered in ASD samples?
3. Can topological data analysis (persistent homology) distinguish ASD microbiome
   profiles from controls?
4. Do metabolic pathway abundances (serotonin synthesis, SCFA production) correlate
   with permeability markers?

## Data Sources

| Source | Type | Access |
|--------|------|--------|
| GEO (Gene Expression Omnibus) | 16S rRNA OTU tables | Public, search "autism microbiome" |
| Qiita | Processed microbiome datasets | Public |
| American Gut Project | Large-scale microbiome + metadata | Public |
| Simons Foundation SPARK | ASD microbiome + behavioral data | Application required |
| Human Microbiome Project (NIH) | Healthy reference microbiomes | Public |

## Project Structure

```
├── README.md
├── LICENSE
├── data/                    # Downloaded and processed datasets
│   └── README.md
├── src/                     # Analysis source code
│   ├── data_acquisition.py  # Scripts to fetch public datasets
│   ├── analysis.py          # Core analysis pipeline
│   ├── visualization.py     # Plotting and network visualization
│   └── utils.py             # Shared utilities
├── notebooks/               # Jupyter notebooks for exploration
├── results/                 # Output figures and tables
│   └── README.md
└── requirements.txt         # Python dependencies
```

## Methods Overview

### 1. Data Acquisition
- Query GEO for autism microbiome 16S rRNA datasets
- Download OTU abundance tables and sample metadata
- Standardize taxonomy and merge datasets where possible

### 2. Neurotransmitter-Producing Bacteria Analysis
- Identify bacterial genera known to produce serotonin, GABA, dopamine, or their precursors
- Compare abundance of these taxa between ASD and control groups
- Statistical testing: Mann-Whitney U, FDR correction

### 3. Microbial Network Topology
- Build co-occurrence networks (SparCC or Spearman correlation)
- Compute graph metrics: clustering coefficient, modularity, Fiedler value
- Compare network structure between ASD and control groups

### 4. Topological Data Analysis
- Compute persistent homology on microbiome abundance vectors
- Generate persistence diagrams and Betti curves
- Test if topological features separate ASD from control samples

### 5. Metabolic Pathway Analysis
- Use PICRUSt2 or similar for predicted metagenome functional content
- Focus on serotonin biosynthesis, tryptophan metabolism, SCFA pathways
- Correlate pathway abundances with group labels

## Key Bacterial Taxa of Interest

### Neurotransmitter Producers
| Bacterium | Produces | Relevance |
|-----------|----------|-----------|
| Enterochromaffin cells host bacteria | Serotonin (5-HT) | Barrier regulation |
| Lactobacillus spp. | GABA, acetylcholine | Neural signaling |
| Bifidobacterium spp. | GABA | Anti-inflammatory |
| Bacillus spp. | Dopamine, norepinephrine | Motility regulation |
| Escherichia spp. | Serotonin, dopamine | Multiple pathways |
| Streptococcus spp. | Serotonin | Tryptophan metabolism |

### ASD-Associated Shifts
| Bacterium | Direction in ASD | Proposed Effect |
|-----------|-----------------|-----------------|
| Clostridium spp. | Increased | Toxin production, barrier disruption |
| Desulfovibrio spp. | Increased | H2S production, inflammation |
| Bacteroides spp. | Variable | SCFA production changes |
| Faecalibacterium | Decreased | Reduced butyrate, less barrier support |
| Bifidobacterium | Decreased | Less GABA, reduced anti-inflammatory effects |

## Getting Started

```bash
pip install -r requirements.txt
python src/data_acquisition.py --search "autism microbiome 16S"
python src/analysis.py --input data/ --output results/
```

## References

Key literature to review:
- Sharon et al. (2019) "Human Gut Microbiota from ASD Promote Behavioral Symptoms in Mice" Cell
- Vuong & Hsiao (2017) "Emerging Roles for the Gut Microbiome in ASD" Biological Psychiatry
- De Angelis et al. (2013) "Fecal Microbiota and Metabolome of Children with ASD" PLOS ONE
- Yano et al. (2015) "Indigenous Bacteria from the Gut Microbiota Regulate Host Serotonin Biosynthesis" Cell
- Fattorusso et al. (2019) "Autism Spectrum Disorders and the Gut Microbiota" Nutrients
