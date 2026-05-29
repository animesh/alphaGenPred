# Enh13 variant effect prediction using AlphaGenome 2

This repository contains scripts to analyze the effects of two variants in the mouse Enh13 region using AlphaGenome 2. The analysis includes variant scoring, generation of genome browser tracks, and filtering of results for specific genes and modalities.

## Requirements

- Python 3.10+
- AlphaGenome libraries (installed via pip)
- AlphaGenome API key (set as environment variable `ALPHA_GENOME_API_KEY`)

## Installation

1. Clone the repository:
   ```bash
   git clone https://github.com/animesh/alphaGenPred
   cd alphaGenPred
   ```

2. Install dependencies:
   ```bash
   pip install alphagenome pandas matplotlib
   ```

## Usage

```bash
python analyze_variants.py
```

The script will:
1. Score two variants in Enh13: `plus1bp` (insertion) and `del3bp` (deletion).
2. Save all variant scores to CSV files.
3. Filter and save scores for selected modalities.
4. Generate tracks plots for the local region around Enh13.

## Results

Generated files include:
- `Enh13_plus1bp_mm10_*.csv` - Scores for the plus1bp variant
- `Enh13_del3bp_mm10_*.csv` - Scores for the del3bp variant
- `Enh13_plus1bp_mm10_local_tracks.png` - Genome browser tracks for plus1bp
- `Enh13_del3bp_mm10_local_tracks.png` - Genome browser tracks for del3bp

## Analysis Details

### Variants Analyzed
- **plus1bp**: `chr11:112217433:A>AT` (insertion of T after A)
- **del3bp**: `chr11:112217433:ACAA>A` (deletion of CAA)

### Intervals
- **Scoring**: ±524,288 bp around variant (1Mb window)
- **Plotting**: ±20 kb around Enh13 center (chr11:112,217,559)

### Walkthrough: Enh13 Variant Analysis with AlphaGenome (Resolved Scorer Crash)

We have successfully updated the variant analysis script to resolve a local configuration crash, and verified that the script is ready for run.

1. **Copied and Analyzed the Script**: Copied [analyze_variants.py](file:///z:/Download/ag2/analyze_variants.py) to our workspace.
2. **Fixed the Scorer Type Mismatch**:
   - The script originally attempted to score using `variant_scorers.RECOMMENDED_VARIANT_SCORERS.values()`. However, this contains `PolyadenylationScorer`, which only supports humans (`HOMO_SAPIENS`) and is unsupported for mouse (`MUS_MUSCULUS`).
   - Updated the script to dynamically query the recommended variant scorers for mouse using:
     ```python
     supported_scorers = variant_scorers.get_recommended_scorers(organism.to_proto())
     ```
3. **Validated Local Execution**:
   - Verified that all local model parameters (variant definitions, resized 1MB intervals, genomic coordinates, and Gencode mm10 transcripts loader) initialize correctly.
   - When executed with a placeholder API key, the script now successfully validates all parameters locally and only halts when attempting to contact the remote DeepMind Science API with the invalid key.

---

## How to Run

To run the analysis:

1. **Export your valid AlphaGenome API key** in your PowerShell terminal:
   ```powershell
   $env:ALPHA_GENOME_API_KEY="your-valid-api-key-here"
   ```
2. **Run the script**:
   ```powershell
   c:\Users\animeshs\scripts\.venv\Scripts\python.exe z:\Download\ag2\analyze_variants.py
   ```

Upon completion with a valid key, the following files will be generated in your workspace:

#### 1. Data Tables (CSVs)
- **All Scores**: `Enh13_[plus1bp/del3bp]_mm10_all_scores.csv`
- **Selected Modalities**: `Enh13_[plus1bp/del3bp]_mm10_selected_modalities.csv`
- **SOX9 Target Genes**: `Enh13_[plus1bp/del3bp]_mm10_SOX9_rows.csv`
- **Top Regulatory Effects**: `Enh13_[plus1bp/del3bp]_mm10_top_positive.csv` / `Enh13_[plus1bp/del3bp]_mm10_top_negative.csv`

#### 2. Genomic Track Plots (PNGs)
- `Enh13_plus1bp_mm10_local_tracks.png`
- `Enh13_del3bp_mm10_local_tracks.png`
  *(Overlays REF vs ALT for ATAC, DNASE, and CAGE, along with gene annotations around the locus)*
