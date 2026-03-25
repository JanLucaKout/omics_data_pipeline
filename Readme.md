# Omics Data Pipeline: Differential Gene Expression Analysis

[![Python 3.11](https://img.shields.io/badge/Python-3.11-blue.svg)](https://www.python.org/)
[![Streamlit](https://img.shields.io/badge/Streamlit-Dashboard-red.svg)](https://streamlit.io/)

An end-to-end data pipeline for analyzing RNA-Seq data. This project demonstrates the extraction, transformation, and statistical analysis of omics data.
## Project Overview

This project is structured around the Medallion Architecture (Bronze, Silver, Gold layers) to ensure data integrity, reproducibility, and scalability.

### Key Features
* **Enterprise Architecture:** Implementation of a Bronze/Silver/Gold data lake structure.
* **Data Integrity (ALCOA+):** Automated audit trails and logging for all ETL processes.
* **High-Performance Storage:** Utilization of columnar `.parquet` formats with Snappy compression for large count matrices.
* **Statistical Rigor:** Implementation of Welch's t-test with **Benjamini-Hochberg FDR (False Discovery Rate) correction** to identify statistically significant biomarkers while controlling for false positives.
* **Interactive Visualization:** A dynamic Streamlit dashboard featuring an interactive Volcano Plot and Top-50 Biomarker tables.

---

## System Architecture (Medallion Pattern)

1. **Bronze Layer (`01_generate_mock_data.py`):** - Simulates API ingestion of raw clinical metadata and RNA-Seq count matrices.
   - Preserves data in its original, immutable format (`.csv`).
2. **Silver Layer (`02_transform_data.py`):** - Performs data cleaning (handling missing values, deduplication).
   - Applies biological filters (removing low-count/noisy genes).
   - Converts data to `.parquet` for optimized downstream querying.
3. **Gold Layer (`03_statistical_analysis.py`):** - Computes Log2-Fold-Change (L2FC) between Control and Treated groups.
   - Applies statistical tests and FDR correction.
   - Aggregates the top statistically significant biomarkers.
4. **Serving Layer (`04_dashboard_app.py`):** - Connects exclusively to the Gold Layer to serve insights to stakeholders via an interactive web app.

---

## Tech Stack

* **Language:** Python 3.11
* **Data Engineering:** Pandas, PyArrow (Parquet)
* **Statistical Analysis:** SciPy, Statsmodels
* **Visualization:** Plotly, Streamlit
