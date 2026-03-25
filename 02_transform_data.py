# Libraries
import pandas as pd
import logging

# Logging Setup
logging.basicConfig(
    filename='data/02_silver_layer/etl_audit_trail.log',
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)

# Clean the metadata by dropping duplicates and missing values. Save as parquet
def clean_metadata(bronze_path, silver_path):
    logging.info(f"Metadata transformation started: {bronze_path}")

    df = pd.read_csv(bronze_path)
    initial_shape = df.shape

    df = df.drop_duplicates(subset=['Patient_ID'])

    df = df.dropna(subset=['Age', 'Condition'])

    df.to_parquet(silver_path, engine='pyarrow', compression='snappy')

    logging.info(f"Metadata cleaned. Rows before: {initial_shape[0]}, Rows after: {df.shape[0]}")
    logging.info(f"Saved under: {silver_path}")
    return df

# Filters out low-count RNA-Sequences to reduce noise. Save as parquet
def filter_rnaseq_counts(bronze_path, silver_path, min_counts_per_gene=10, min_samples=5):
    logging.info(f"RNA-Seq transformation started: {bronze_path}")

    counts = pd.read_csv(bronze_path, index_col=0)
    initial_genes = counts.shape[0]

    mask = (counts >= min_counts_per_gene).sum(axis=1) >= min_samples
    filtered_counts = counts[mask]

    filtered_counts.to_parquet(silver_path, engine='pyarrow', compression='snappy')

    logging.info(f"RNA-Seq filtered. Genes before: {initial_genes}, Genes after: {filtered_counts.shape[0]}")
    logging.info(f"Saved under: {silver_path}")
    return filtered_counts


if __name__ == "__main__":
    print("Starting Data Transformation...")

    bronze_meta = 'data/01_bronze_layer/clinical_metadata_raw.csv'
    silver_meta = 'data/02_silver_layer/clinical_metadata_clean.parquet'

    bronze_counts = 'data/01_bronze_layer/rnaseq_counts_raw.csv'
    silver_counts = 'data/02_silver_layer/rnaseq_counts_clean.parquet'

    clean_meta_df = clean_metadata(bronze_meta, silver_meta)
    clean_counts_df = filter_rnaseq_counts(bronze_counts, silver_counts)

    print("\nTransformation Completed!")