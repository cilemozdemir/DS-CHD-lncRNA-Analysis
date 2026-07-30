"""
GO (Biological Process / Molecular Function) and KEGG pathway enrichment
of mRNA target genes produced from ceRNA_network_edges.csv / mrna_target_list.txt
via the Enrichr API (wrapped by gseapy).

Install once:
    pip install gseapy pandas matplotlib --break-system-packages

Output:
    enrichment_GO_BP.csv, enrichment_GO_MF.csv, enrichment_KEGG.csv
    enrichment_barplot.png  (top terms across all three, one figure)
"""

import os
import math
import pandas as pd
import matplotlib.pyplot as plt
import gseapy as gp

EDGES_FILE = "ceRNA_network_edges.csv"
INPUT_GENE_LIST = "mrna_target_list.txt"

# Enrichr library names
LIBRARIES = {
    "GO_BP": "GO_Biological_Process_2023",
    "GO_MF": "GO_Molecular_Function_2023",
    "KEGG": "KEGG_2021_Human",
}

TOP_N = 10          # terms per category shown in the summary plot
FDR_CUTOFF = 0.05


def load_genes():
    """
    Extracts mRNA targets. Uses ceRNA_network_edges.csv if available to isolate 
    miRNA-mRNA targets, falling back to mrna_target_list.txt.
    """
    if os.path.exists(EDGES_FILE):
        df = pd.read_csv(EDGES_FILE)
        # Filter for targets where edge type indicates miRNA-mRNA interaction
        if "edge_type" in df.columns:
            mrna_df = df[df["edge_type"].str.contains("mRNA", case=False, na=False)]
            genes = mrna_df["target"].dropna().unique().tolist()
        else:
            genes = df["target"].dropna().unique().tolist()
        print(f"Loaded {len(genes)} unique mRNA target genes from {EDGES_FILE}")
    elif os.path.exists(INPUT_GENE_LIST):
        with open(INPUT_GENE_LIST) as f:
            genes = [line.strip() for line in f if line.strip() and not line.startswith("source")]
        print(f"Loaded {len(genes)} genes from {INPUT_GENE_LIST}")
    else:
        raise FileNotFoundError(f"Neither {EDGES_FILE} nor {INPUT_GENE_LIST} was found.")

    return genes


def run_enrichment(genes, library_name, out_csv):
    enr = gp.enrichr(
        gene_list=genes,
        gene_sets=library_name,
        organism="human",
        outdir=None,         # manual saving
        cutoff=1.0,          # keep all terms for custom filtering
    )
    res = enr.results.sort_values("Adjusted P-value")
    res.to_csv(out_csv, index=False)
    
    sig_count = (res["Adjusted P-value"] < FDR_CUTOFF).sum()
    print(f"  Saved {len(res)} terms -> {out_csv} ({sig_count} significant at FDR<{FDR_CUTOFF})")
    return res


def main():
    genes = load_genes()

    results = {}
    for label, lib in LIBRARIES.items():
        print(f"Running Enrichr: {label} ({lib}) ...")
        results[label] = run_enrichment(genes, lib, f"enrichment_{label}.csv")

    # ---- combined summary barplot ----
    fig, axes = plt.subplots(1, 3, figsize=(20, 7))
    
    for ax, (label, df) in zip(axes, results.items()):
        sig = df[df["Adjusted P-value"] < FDR_CUTOFF].head(TOP_N)
        
        if sig.empty:
            sig = df.head(TOP_N)  # fallback to top N unfiltered
            ax.set_title(f"{label} (top {TOP_N}, none < FDR {FDR_CUTOFF})", fontsize=11, fontweight="bold")
        else:
            ax.set_title(f"{label} (Top {len(sig)} FDR < {FDR_CUTOFF})", fontsize=11, fontweight="bold")
        
        sig = sig.iloc[::-1]  # put highest significance at top of horizontal bar chart
        
        # Calculate -log10(Adjusted P-value)
        scores = [-math.log10(p) if p > 0 else 0 for p in sig["Adjusted P-value"]]
        
        # Clean term names (truncate or format for plot readability)
        term_labels = [t.split(" (GO:")[0][:40] for t in sig["Term"]]
        
        bars = ax.barh(term_labels, scores, color="#3498db", edgecolor="#2980b9")
        ax.set_xlabel("-log10(Adjusted P-value)", fontsize=10)
        ax.grid(axis="x", linestyle="--", alpha=0.6)

    plt.tight_layout()
    plt.savefig("enrichment_barplot.png", dpi=300)
    print("\nSaved summary figure -> enrichment_barplot.png")


if __name__ == "__main__":
    main()