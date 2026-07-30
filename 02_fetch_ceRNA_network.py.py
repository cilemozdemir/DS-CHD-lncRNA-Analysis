import time
import io
import sys
import requests
import pandas as pd
import networkx as nx

BASE = "https://rnasysu.com/encori/api/miRNATarget/"
LNCRNAS = ["LIPCAR", "NEAT1", "MALAT1"]

CLIP_EXP_NUM = 1
PROGRAM_NUM = 2
DEGRA_EXP_NUM = 0
PANCANCER_NUM = 0

SLEEP_SECONDS = 2.0
MAX_RETRIES = 3

# Corrected column schema matching ENCORI's current API output
COLS = [
    "miRNAid", "miRNAname", "geneID", "geneName", "geneType",
    "chromosome", "start", "end", "strand", "clipExpNum",
    "degraExpNum", "RBP", "merClass", "miRseq", "align",
    "targetSeq", "TDMDScore", "phyloP", "pancancerNum", "cellline/tissue"
]


def query_encori(gene_type: str, target: str, mirna: str = "all", label: str = "") -> pd.DataFrame:
    """Query ENCORI miRNA-Target endpoint. Retries on empty/blocked responses
    and strips comment lines and column headers."""
    params = {
        "assembly": "hg38", "geneType": gene_type, "miRNA": mirna,
        "clipExpNum": CLIP_EXP_NUM, "degraExpNum": DEGRA_EXP_NUM,
        "pancancerNum": PANCANCER_NUM, "programNum": PROGRAM_NUM,
        "program": "None", "target": target, "cellType": "all",
    }

    for attempt in range(1, MAX_RETRIES + 1):
        try:
            r = requests.get(BASE, params=params, timeout=60)
            r.raise_for_status()
            text = r.text.strip()
        except Exception as e:
            print(f"    [{label}] Request failed: {e} (attempt {attempt}/{MAX_RETRIES})")
            time.sleep(SLEEP_SECONDS * attempt)
            continue

        if not text or text.startswith("<"):
            print(f"    [{label}] empty/HTML response (attempt {attempt}/{MAX_RETRIES}) "
                  f"-- raw preview: {text[:80]!r}")
            time.sleep(SLEEP_SECONDS * attempt)
            continue

        lines = text.split("\n")
        
        # 1. Filter out ENCORI's comment/citation lines beginning with '#'
        lines = [line for line in lines if not line.startswith("#")]

        # 2. Strip header row if present
        if lines and lines[0].startswith("miRNAid"):
            lines = lines[1:]

        if not lines or not lines[0].strip():
            print(f"    [{label}] no data rows found after filtering (attempt {attempt})")
            time.sleep(SLEEP_SECONDS * attempt)
            continue

        # Parse tab-separated values
        rows = []
        n_short = 0
        for ln in lines:
            if not ln.strip():
                continue
            fields = ln.split("\t")
            if len(fields) < len(COLS):
                n_short += 1
                continue
            rows.append(fields[:len(COLS)])

        if n_short:
            print(f"    [{label}] note: {n_short} rows had fewer than {len(COLS)} fields and were skipped")

        df = pd.DataFrame(rows, columns=COLS) if rows else pd.DataFrame()
        if df.empty:
            print(f"    [{label}] parsed to 0 valid rows (attempt {attempt})")
            time.sleep(SLEEP_SECONDS * attempt)
            continue

        return df

    print(f"    [{label}] giving up after {MAX_RETRIES} attempts -- treating as no data.")
    return pd.DataFrame()


def main():
    # ---- Step 1: lncRNA -> miRNA ----
    lnc_to_mirna = {}
    for lnc in LNCRNAS:
        print(f"Querying miRNAs targeting {lnc} ...")
        df = query_encori("lncRNA", lnc, label=lnc)
        time.sleep(SLEEP_SECONDS)
        mirnas = set(df["miRNAname"].dropna().unique()) if not df.empty else set()
        print(f"  {lnc}: {len(mirnas)} candidate miRNAs"
              + ("" if mirnas else "  <-- no data (expected for LIPCAR)"))
        lnc_to_mirna[lnc] = mirnas

    all_mirnas = set().union(*lnc_to_mirna.values())
    if not all_mirnas:
        sys.exit("No miRNAs found for ANY lncRNA -- check your internet connection "
                 "to rnasysu.com, or loosen clipExpNum/programNum and retry.")

    # ---- Step 2: filter to shared miRNAs BEFORE the expensive mRNA step ----
    shared_mirnas = {
        m for m in all_mirnas
        if sum(m in mirnas for mirnas in lnc_to_mirna.values()) >= 2
    }
    query_set = shared_mirnas if shared_mirnas else all_mirnas
    print(f"\n{len(shared_mirnas)} miRNAs shared by >=2 lncRNAs. "
          f"Querying mRNA targets for {len(query_set)} miRNAs "
          f"(this is the slow step, ~{len(query_set)*SLEEP_SECONDS/60:.1f} min minimum)...")

    # ---- Step 3: miRNA -> mRNA, only for the filtered set ----
    mirna_to_mrna = {}
    n_empty = 0
    for i, mir in enumerate(sorted(query_set), 1):
        print(f"[{i}/{len(query_set)}] mRNA targets of {mir} ...")
        df = query_encori("mRNA", "all", mirna=mir, label=mir)
        time.sleep(SLEEP_SECONDS)
        genes = set(df["geneName"].dropna().unique()) if not df.empty else set()
        if not genes:
            n_empty += 1
        mirna_to_mrna[mir] = genes

    if n_empty == len(query_set):
        print("\n*** WARNING: every single mRNA query returned empty. This is almost "
              "certainly ENCORI rate-limiting your IP, not a real biological result. "
              "Wait 15-20 min, raise SLEEP_SECONDS to 4-5, and rerun before trusting "
              "any 'no targets' conclusion. ***\n")

    # ---- Step 4: build & export network ----
    G = nx.DiGraph()
    for lnc, mirnas in lnc_to_mirna.items():
        for m in mirnas & query_set:
            G.add_edge(lnc, m, edge_type="lncRNA-miRNA")
            for gene in mirna_to_mrna.get(m, ()):
                G.add_edge(m, gene, edge_type="miRNA-mRNA")

    edges = nx.to_pandas_edgelist(G)
    edges.to_csv("ceRNA_network_edges.csv", index=False)
    print(f"Saved {len(edges)} edges -> ceRNA_network_edges.csv")

    mrna_targets = sorted({n for n, d in G.out_degree() if d == 0 and n not in all_mirnas})
    with open("mrna_target_list.txt", "w") as f:
        f.write("\n".join(mrna_targets))
    print(f"Saved {len(mrna_targets)} downstream mRNA targets -> mrna_target_list.txt")


if __name__ == "__main__":
    main()