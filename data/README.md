# Data Directory

Place downloaded datasets here. Expected structure:

```
data/
├── raw/          # Original downloaded files
├── processed/    # Cleaned and standardized tables
└── metadata/     # Sample metadata and study information
```

## How to populate

Run `python src/data_acquisition.py` to search for and download public datasets.

Alternatively, manually download from:
- GEO: search for "autism microbiome 16S"
- Qiita: browse autism-related studies
- American Gut Project: request data access
