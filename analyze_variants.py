import os
import sys
import pandas as pd
import matplotlib.pyplot as plt

# Check for API key first
api_key = os.environ.get("ALPHA_GENOME_API_KEY")
if not api_key:
    print("\n[ERROR] ALPHA_GENOME_API_KEY environment variable is not set!")
    print("Please set it in your terminal before running this script.")
    print("Example (PowerShell):")
    print('  $env:ALPHA_GENOME_API_KEY="your_api_key_here"')
    print("Example (CMD):")
    print('  set ALPHA_GENOME_API_KEY=your_api_key_here')
    print("Example (Bash):")
    print('  export ALPHA_GENOME_API_KEY="your_api_key_here"\n')
    sys.exit(1)

print("Importing AlphaGenome libraries...")
from alphagenome.data import gene_annotation
from alphagenome.data import genome
from alphagenome.data import transcript as transcript_utils
from alphagenome.models import dna_client
from alphagenome.models import variant_scorers
from alphagenome.visualization import plot_components

print("Initializing DNA model client...")
dna_model = dna_client.create(api_key)
organism = dna_client.Organism.MUS_MUSCULUS

# Inferred full Enh13 interval in mm10 (557 bp)
# Coordinates: chr11:112,217,281-112,217,837 (0-based, end-exclusive)
ENH13_INTERVAL = genome.Interval("chr11", 112_217_281 - 1, 112_217_837)
print(f"Enh13 interval: {ENH13_INTERVAL} (width: {ENH13_INTERVAL.width})")

# 1. Define the two variants (using 1-based coordinates)
variant_plus1bp = genome.Variant(
    chromosome="chr11",
    position=112_217_433,
    reference_bases="A",
    alternate_bases="AT",
)

variant_del3bp = genome.Variant(
    chromosome="chr11",
    position=112_217_433,
    reference_bases="ACAA",
    alternate_bases="A",
)

variants = {
    "plus1bp": variant_plus1bp,
    "del3bp": variant_del3bp
}

sequence_length = dna_client.SEQUENCE_LENGTH_1MB

# 2. Score both variants
for name, variant in variants.items():
    print(f"\n=== Scoring variant: {name} ({variant}) ===")
    interval = variant.reference_interval.resize(sequence_length)
    print(f"Scoring interval: {interval} (width: {interval.width})")
    
    try:
        # Get recommended variant scorers for the specific organism
        supported_scorers = variant_scorers.get_recommended_scorers(organism.to_proto())
        scores = dna_model.score_variant(
            interval=interval,
            variant=variant,
            variant_scorers=supported_scorers,
            organism=organism,
        )
        
        df_scores = variant_scorers.tidy_scores(scores)
        
        # Save all scores
        all_csv = f"Enh13_{name}_mm10_all_scores.csv"
        df_scores.to_csv(all_csv, index=False)
        print(f"Saved: {all_csv} ({df_scores.shape[0]} rows)")
        
        # Filter for modalities of interest
        modalities_of_interest = ["RNA_SEQ", "CAGE", "PROCAP", "ATAC", "DNASE", "CHIP_HISTONE", "CHIP_TF"]
        df_interest = df_scores[df_scores["output_type"].isin(modalities_of_interest)].copy()
        interest_csv = f"Enh13_{name}_mm10_selected_modalities.csv"
        df_interest.to_csv(interest_csv, index=False)
        print(f"Saved: {interest_csv} ({df_interest.shape[0]} rows)")
        
        # Filter for SOX9
        if "gene_name" in df_scores.columns:
            df_sox9 = df_scores[df_scores["gene_name"].astype(str).str.upper() == "SOX9"].copy()
            sox9_csv = f"Enh13_{name}_mm10_SOX9_rows.csv"
            df_sox9.to_csv(sox9_csv, index=False)
            print(f"Saved: {sox9_csv} ({df_sox9.shape[0]} rows)")
            
        # Top positive/negative effects
        sort_col = "quantile_score" if "quantile_score" in df_scores.columns else "raw_score"
        top_pos = df_interest.sort_values(sort_col, ascending=False).head(100)
        top_neg = df_interest.sort_values(sort_col, ascending=True).head(100)
        
        top_pos.to_csv(f"Enh13_{name}_mm10_top_positive.csv", index=False)
        top_neg.to_csv(f"Enh13_{name}_mm10_top_negative.csv", index=False)
        print("Saved top 100 positive/negative effect files.")
        
        # Group summary
        summary = (
            df_scores.groupby(["output_type", "variant_scorer"])
            .size()
            .reset_index(name="n_rows")
            .sort_values(["output_type", "variant_scorer"])
        )
        summary.to_csv(f"Enh13_{name}_mm10_summary_by_output_type.csv", index=False)
        
        # Modality max-impact summary
        if "quantile_score" in df_interest.columns:
            modality_summary = (
                df_interest.assign(abs_quantile=df_interest["quantile_score"].abs())
                .groupby("output_type")["abs_quantile"]
                .max()
                .sort_values(ascending=False)
                .reset_index()
            )
            modality_summary.to_csv(f"Enh13_{name}_mm10_modality_summary.csv", index=False)
        else:
            modality_summary = (
                df_interest.assign(abs_raw=df_interest["raw_score"].abs())
                .groupby("output_type")["abs_raw"]
                .max()
                .sort_values(ascending=False)
                .reset_index()
            )
            modality_summary.to_csv(f"Enh13_{name}_mm10_modality_summary_raw.csv", index=False)
            
    except Exception as e:
        print(f"[ERROR] Failed to score variant {name}: {e}")

# 3. Load transcripts and plot tracks
print("\nLoading transcript annotation from Gencode mm10...")
MM10_GTF_FEATHER = (
    "https://storage.googleapis.com/alphagenome/reference/gencode/"
    "mm10/gencode.vM23.annotation.gtf.gz.feather"
)

try:
    gtf = pd.read_feather(MM10_GTF_FEATHER)
    gtf_transcript = gene_annotation.filter_transcript_support_level(
        gene_annotation.filter_protein_coding(gtf),
        ["1"]
    )
    gtf_longest = gene_annotation.filter_to_longest_transcript(gtf_transcript)
    transcript_extractor = transcript_utils.TranscriptExtractor(gtf_longest)
    
    # Regional plotting interval (± 20kb around Enh13 center)
    enh13_center = (112_217_281 + 112_217_837) // 2
    enh13_plot_interval = genome.Interval(
        "chr11",
        enh13_center - 20_000,
        enh13_center + 20_000,
    )
    enh13_transcripts = transcript_extractor.extract(enh13_plot_interval)
    print("Transcript annotation loaded successfully.")
    
    # 4. Generate plots
    for name, variant in variants.items():
        print(f"Generating tracks plot for {name}...")
        interval = variant.reference_interval.resize(sequence_length)
        
        try:
            output = dna_model.predict_variant(
                interval=interval,
                variant=variant,
                organism=organism,
                requested_outputs=[
                    dna_client.OutputType.RNA_SEQ,
                    dna_client.OutputType.CAGE,
                    dna_client.OutputType.PROCAP,
                    dna_client.OutputType.ATAC,
                    dna_client.OutputType.DNASE,
                    dna_client.OutputType.CHIP_HISTONE,
                    dna_client.OutputType.CHIP_TF,
                ],
                ontology_terms=[],
            )
            ref = output.reference
            alt = output.alternate
            
            components_local = [
                plot_components.TranscriptAnnotation(enh13_transcripts)
            ]
            
            if ref.atac is not None and alt.atac is not None:
                components_local.append(
                    plot_components.OverlaidTracks(
                        tdata={"REF": ref.atac, "ALT": alt.atac},
                        colors={"REF": "dimgrey", "ALT": "red"},
                        ylabel_template="ATAC: {biosample_name} ({strand})\n{name}",
                        max_num_tracks=250,
                    )
                )
            if ref.dnase is not None and alt.dnase is not None:
                components_local.append(
                    plot_components.OverlaidTracks(
                        tdata={"REF": ref.dnase, "ALT": alt.dnase},
                        colors={"REF": "dimgrey", "ALT": "red"},
                        ylabel_template="DNASE: {biosample_name} ({strand})\n{name}",
                        max_num_tracks=250,
                    )
                )
            if ref.cage is not None and alt.cage is not None:
                components_local.append(
                    plot_components.OverlaidTracks(
                        tdata={"REF": ref.cage, "ALT": alt.cage},
                        colors={"REF": "dimgrey", "ALT": "red"},
                        ylabel_template="CAGE: {biosample_name} ({strand})\n{name}",
                        max_num_tracks=250,
                    )
                )
                
            fig = plot_components.plot(
                components=components_local,
                interval=enh13_plot_interval,
                annotations=[plot_components.VariantAnnotation([variant])],
            )
            
            plot_file = f"Enh13_{name}_mm10_local_tracks.png"
            plt.savefig(plot_file, dpi=300)
            plt.close()
            print(f"Saved tracks plot to: {plot_file}")
            
        except Exception as e:
            print(f"[ERROR] Failed to plot variant {name}: {e}")

except Exception as e:
    print(f"[ERROR] Failed to load/process transcript annotations: {e}")

print("\nAnalysis pipeline finished.")
