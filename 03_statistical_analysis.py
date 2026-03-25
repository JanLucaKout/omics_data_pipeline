# Libraries
import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import logging
from pathlib import Path

# Logging Setup
logging.basicConfig(
    filename='data/03_gold_layer/analytics_audit_trail.log',
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)

# Calculate Log2-Fold-Change und p-Values between treated and control groups,
# including Benjamini-Hochberg FDR-Correction
def calculate_differential_expression(counts_path, meta_path, output_path):

    logging.info("Loading Silver Layer Data...")
    counts = pd.read_parquet(counts_path)
    meta = pd.read_parquet(meta_path)

    # Sort Metadata by Group
    control_patients = meta[meta['Condition'] == 'Control']['Patient_ID'].tolist()
    treated_patients = meta[meta['Condition'] == 'Treated']['Patient_ID'].tolist()

    # Only count Patients if they are present in the rna-seq counts
    control_patients = [p for p in control_patients if p in counts.columns]
    treated_patients = [p for p in treated_patients if p in counts.columns]

    logging.info(f"Groups: {len(control_patients)} Control vs. {len(treated_patients)} Treated")

    counts_control = counts[control_patients]
    counts_treated = counts[treated_patients]

    # Log2 Fold Change (L2FC) calculation (Pseudocount +1)
    mean_control = counts_control.mean(axis=1) + 1
    mean_treated = counts_treated.mean(axis=1) + 1
    log2_fold_change = np.log2(mean_treated / mean_control)

    # Statistical significance
    t_stats, p_values = ttest_ind(counts_treated, counts_control, axis=1, equal_var=False)

    # Multiple Testing Correction (Benjamini-Hochberg FDR) to prevent false positives
    reject, pvals_corrected, _, _ = multipletests(p_values, alpha=0.05, method='fdr_bh')

    # collect results
    results_df = pd.DataFrame({
        'Log2FoldChange': log2_fold_change,
        'p_value': p_values,
        'padj_FDR': pvals_corrected,
        'Significant': reject
    }, index=counts.index)

    # Save as csv in the gold layer
    results_df.to_csv(output_path)

    num_significant = results_df['Significant'].sum()
    logging.info(f"Analyse completed. {num_significant} significant biomarkers found.")
    logging.info(f"Results saved at: {output_path}")

    return results_df


# Extract the top n genes
def extract_top_biomarkers(results_df, top_n_path, top_n=50):

    sig_genes = results_df[results_df['Significant'] == True].copy()
    sig_genes['abs_L2FC'] = sig_genes['Log2FoldChange'].abs()

    top_genes = sig_genes.sort_values(by=['padj_FDR', 'abs_L2FC'], ascending=[True, False]).head(top_n)
    top_genes.drop(columns=['abs_L2FC']).to_csv(top_n_path)

    logging.info(f"Top {top_n} biomarkers saved at: {top_n_path}")


if __name__ == "__main__":
    print("Starting statistical analysis...")

    silver_counts = 'data/02_silver_layer/rnaseq_counts_clean.parquet'
    silver_meta = 'data/02_silver_layer/clinical_metadata_clean.parquet'

    gold_results = 'data/03_gold_layer/differential_expression_results.csv'
    gold_top_genes = 'data/03_gold_layer/top_50_biomarkers.csv'

    results = calculate_differential_expression(silver_counts, silver_meta, gold_results)

    extract_top_biomarkers(results, gold_top_genes)

    print("\nAnalysis successful!")
    print(f"{results['Significant'].sum()} significant genes found.")
