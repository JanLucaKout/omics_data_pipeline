# Libraries
import pandas as pd
import numpy as np


# Generate Mock Data
def generate_mock_omics_data(num_patients=100, num_genes=5000):
    # Reproducability
    np.random.seed(42)

    # Generate Patient Metadata
    patient_ids = [f"PAT_{str(i).zfill(3)}" for i in range(1, num_patients + 1)]
    conditions = np.random.choice(['Control', 'Treated'], size=num_patients)
    ages = np.random.randint(25, 75, size=num_patients)

    metadata_df = pd.DataFrame({
        'Patient_ID': patient_ids,
        'Condition': conditions,
        'Age': ages,
        'Batch': np.random.choice(['A', 'B'], size=num_patients)
    })

    # Generate RNA-Sequence Counts
    gene_ids = [f"ENSG{str(i).zfill(6)}" for i in range(1, num_genes + 1)]
    counts = np.random.negative_binomial(n=10, p=0.5, size=(num_genes, num_patients)) * 100

    # Inject a mock biological signal, first 50 extra high, next 50 extra low
    treated_indices = [i for i, cond in enumerate(conditions) if cond == 'Treated']
    counts[0:50, treated_indices] = (counts[0:50, treated_indices] * np.random.uniform(3.5, 5.0)).astype(int)
    counts[50:100, treated_indices] = (counts[50:100, treated_indices] / np.random.uniform(3.5, 5.0)).astype(int)

    counts_df = pd.DataFrame(counts, index=gene_ids, columns=patient_ids)
    counts_df.index.name = 'Gene_ID'

    return metadata_df, counts_df


# Save mock data in bronze layer as .csv
if __name__ == "__main__":
    print("Data Ingestion started...\n")
    print("\nGenerating clinical data and RNA-counts...")
    metadata, raw_counts = generate_mock_omics_data()

    metadata_path = 'data/01_bronze_layer/clinical_metadata_raw.csv'
    counts_path = 'data/01_bronze_layer/rnaseq_counts_raw.csv'

    metadata.to_csv(metadata_path, index=False)
    raw_counts.to_csv(counts_path)

    print(f"Successfully saved:")
    print(f" - Metadata: {metadata_path} ({metadata.shape[0]} Patients)")
    print(f" - Count-Matrix: {counts_path} ({raw_counts.shape[0]} Genes)")