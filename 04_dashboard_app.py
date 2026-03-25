# Libraries
import streamlit as st
import pandas as pd
import numpy as np
import plotly.express as px

# IMPORTANT: To display the Dashboard execute: "streamlit run 04_dashboard_app.py" in the terminal

# StreamlitPage Config
st.set_page_config(page_title="Omics Analytics Dashboard", layout="wide")
st.title("Multi-Omics Pipeline: Differential Expression")
st.markdown("This Dashboard visualizes the results of the statistical analysis.")


# Load Data
@st.cache_data
def load_data():
    df = pd.read_csv('data/03_gold_layer/differential_expression_results.csv', index_col=0)

    # Calculate -log10(p-value) for the y-axis of the volcano plot and add a small constant
    df['-log10(padj)'] = -np.log10(df['padj_FDR'] + 1e-300)

    # Coloration
    l2fc_threshold = 1.0
    pval_threshold = 0.05

    conditions = [
        (df['padj_FDR'] < pval_threshold) & (df['Log2FoldChange'] > l2fc_threshold),
        (df['padj_FDR'] < pval_threshold) & (df['Log2FoldChange'] < -l2fc_threshold)
    ]
    choices = ['Upregulated', 'Downregulated']
    df['Status'] = np.select(conditions, choices, default='Not Significant')

    return df


df = load_data()

# Show Metrics
st.subheader("Analysis Summary")
col1, col2, col3 = st.columns(3)

num_total = len(df)
num_up = len(df[df['Status'] == 'Upregulated'])
num_down = len(df[df['Status'] == 'Downregulated'])

col1.metric("Analysed Gene (Total)", f"{num_total:,}")
col2.metric("Significantly Upregulated", num_up)
col3.metric("Significantly Downregulated", num_down)

st.divider()

# Volcano Plot
st.subheader("Volcano Plot")
st.markdown("Shows the statistical significance (-log10 p-value) against the biological relevance (Log2 Fold Change).")

fig = px.scatter(
    df.reset_index(),
    x='Log2FoldChange',
    y='-log10(padj)',
    color='Status',
    color_discrete_map={
        'Upregulated': 'red',
        'Downregulated': 'blue',
        'Not Significant': 'lightgrey'
    },
    hover_name='Gene_ID',
    hover_data={'Gene_ID': False, 'Status': False, '-log10(padj)': ':.2f', 'Log2FoldChange': ':.2f', 'padj_FDR': ':.2e'},
    opacity=0.7
)

fig.add_hline(y=-np.log10(0.05), line_dash="dash", line_color="black", annotation_text="FDR 0.05")
fig.add_vline(x=1.0, line_dash="dash", line_color="black")
fig.add_vline(x=-1.0, line_dash="dash", line_color="black")

fig.update_layout(height=600)
st.plotly_chart(fig, use_container_width=True)

# Display Top Biomarker Table
st.subheader("Top Biomarkers")
top_genes_df = pd.read_csv('data/03_gold_layer/top_50_biomarkers.csv', index_col=0)
st.dataframe(top_genes_df.style.highlight_max(axis=0, color='lightgreen'))